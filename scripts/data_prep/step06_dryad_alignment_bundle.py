#!/usr/bin/env python3
"""Compact Dryad nuclear locus alignment bundling, consensus target extraction, and scoped supermatrix assembly."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import io
from pathlib import Path
import re
import tarfile
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

_ALIGN_EXTS = (".fa", ".fasta", ".fna", ".fas", ".aln", ".phy", ".phylip")
_SKIP_EXACT = frozenset({
    "18complete_packera_plastomes.fasta",
    "111mapping_packera_plastomes.fasta",
    "mo_concat_best.fasta",
    "1-to-1_concat_best.fasta",
})


def _parse_fasta_records(text: str) -> List[Tuple[str, str]]:
    recs: List[Tuple[str, str]] = []
    hdr, buf = "", []
    for ln in text.splitlines():
        s = ln.strip()
        if not s:
            continue
        if s.startswith(">"):
            if hdr and buf:
                recs.append((hdr, "".join(buf).upper()))
            hdr, buf = s[1:].strip(), []
        elif hdr:
            buf.append(re.sub(r"\s+", "", s))
    if hdr and buf:
        recs.append((hdr, "".join(buf).upper()))
    return recs


def _parse_phylip_records(text: str) -> List[Tuple[str, str]]:
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if len(lines) < 4:
        return []
    m_hdr = re.match(r"^(\d+)\s+(\d+)$", lines[0])
    if not m_hdr:
        return []
    n_tax = int(m_hdr.group(1))
    order: List[str] = []
    seqs: Dict[str, List[str]] = {}
    for ln in lines[1:]:
        parts = ln.split(None, 1)
        if len(parts) == 2 and len(order) < n_tax and re.search(r"[A-Za-z]", parts[0]):
            name, seg = parts[0].strip(), re.sub(r"\s+", "", parts[1]).upper()
            order.append(name)
            seqs[name] = [seg]
        elif order:
            idx = len([x for x in order if len(seqs[x]) == len(seqs[order[0]])]) % len(order)
            seqs[order[idx]].append(re.sub(r"\s+", "", ln).upper())
    return [(nm, "".join(seqs[nm])) for nm in order if seqs.get(nm)]


def parse_dna_alignment_text(text: str) -> List[Tuple[str, str]]:
    """Parse FASTA or PHYLIP alignment text and keep only genuine DNA matrices (`>=3` taxa, `>=40` ACGT)."""
    s = str(text or "").lstrip()
    if not s or s.startswith("("):
        return []
    recs = _parse_fasta_records(s) if s.startswith(">") else _parse_phylip_records(s)
    good: List[Tuple[str, str]] = []
    for hdr, seq in recs:
        acgt = len(re.sub(r"[^ACGT]", "", seq))
        non_dna = len(re.sub(r"[ACGTNRYMKSWBDHV\-?.]", "", seq))
        if acgt >= 40 and non_dna <= max(2, int(0.05 * len(seq))):
            good.append((hdr, seq))
    return good if len(good) >= 3 else []


def _majority_ungapped_consensus(recs: Sequence[Tuple[str, str]]) -> str:
    if not recs:
        return ""
    max_len = max(len(sq) for _, sq in recs)
    out_chars: List[str] = []
    for pos in range(max_len):
        cnt = Counter(sq[pos] for _, sq in recs if pos < len(sq) and sq[pos] in "ACGT")
        if cnt:
            out_chars.append(cnt.most_common(1)[0][0])
    return "".join(out_chars)


def _load_paraloss_status_map(genomics_dir: Path) -> Dict[str, Tuple[str, str]]:
    fname = "public_packera_paraloss1272_loci.csv"
    cand = next((p for p in (genomics_dir / "public_catalogs" / fname, genomics_dir / fname) if p.is_file()), None)
    if cand is None:
        return {}
    out: Dict[str, Tuple[str, str]] = {}
    try:
        with cand.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
            for row in csv.DictReader(fh):
                lid = str(row.get("locus_id") or "").strip()
                if lid:
                    cls = str(row.get("paralogy_class") or "single_copy").strip()
                    wt = str(row.get("locus_paralogy_weight") or "1.5").strip()
                    out[lid.lower()] = (cls, wt)
    except OSError:
        return {}
    return out


def _locus_id_from_member(fp: Path, unpack_dir: Path) -> str:
    rel = fp.relative_to(unpack_dir).as_posix()
    stem = re.sub(r"\.(?:fa|fasta|fna|fas|aln|phy|phylip)$", "", fp.name, flags=re.I)
    clean = re.sub(r"[^A-Za-z0-9_.-]+", "_", stem).strip("_")
    if clean:
        return clean
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", rel).strip("_") or "locus"


def package_dryad_nuclear_alignments(
    unpack_dir: Path,
    genomics_dir: Path,
    *,
    atomic_save_fn: Callable[..., Any],
    force: bool = False,
) -> Dict[str, int]:
    """Bundle genuine Dryad nuclear locus alignments into `public_packera_hybseq_loci.tar.gz` + consensus FASTA."""
    paraloss_map = _load_paraloss_status_map(genomics_dir)
    tar_buf = io.BytesIO()
    ref_lines: List[str] = []
    seen_arc: set[str] = set()
    n_loci = 0
    with tarfile.open(fileobj=tar_buf, mode="w:gz", compresslevel=6) as tf:
        for fp in sorted(unpack_dir.rglob("*")):
            if not fp.is_file():
                continue
            low = fp.name.lower()
            if "__macosx" in str(fp).lower() or fp.name.startswith("._"):
                continue
            if low in _SKIP_EXACT or "plastome" in low or not low.endswith(_ALIGN_EXTS):
                continue
            try:
                txt = fp.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            recs = parse_dna_alignment_text(txt)
            if not recs:
                continue
            loc_id = _locus_id_from_member(fp, unpack_dir)
            arc_name = f"loci/{loc_id}.fasta"
            if arc_name in seen_arc:
                arc_name = f"loci/{loc_id}_{n_loci}.fasta"
            seen_arc.add(arc_name)
            fa_bytes = "".join(f">{h}\n{sq}\n" for h, sq in recs).encode("utf-8")
            ti = tarfile.TarInfo(name=arc_name)
            ti.size = len(fa_bytes)
            ti.mtime = 0
            ti.mode = 0o644
            tf.addfile(ti, io.BytesIO(fa_bytes))
            cons = _majority_ungapped_consensus(recs)
            if len(cons) >= 40:
                base_k = re.split(r"[._-]", loc_id)[0].lower()
                p_cls, p_wt = paraloss_map.get(loc_id.lower()) or paraloss_map.get(base_k) or ("single_copy", "1.5")
                ref_lines.append(f">{loc_id}|n_taxa={len(recs)}|paralogy_class={p_cls}|weight={p_wt}\n{cons}\n")
            n_loci += 1

    if n_loci == 0:
        return {"n_loci_bundled": 0, "n_targets_written": 0}
    atomic_save_fn(genomics_dir, "public_packera_hybseq_loci.tar.gz", tar_buf.getvalue(), force=force)
    if ref_lines:
        atomic_save_fn(genomics_dir, "public_packera_paralog_reference.fasta", "".join(ref_lines).encode("utf-8"), force=force)
    return {"n_loci_bundled": n_loci, "n_targets_written": len(ref_lines)}


def build_scoped_hybseq_supermatrix_from_bundle(
    bundle_path: Path,
    target_taxa: Sequence[str],
    out_fasta: Path,
    *,
    norm_fn: Callable[[Any], str],
    canon_fn: Callable[[Any], str],
    min_taxa: int = 3,
    max_loci: int = 120,
    min_site_cov: float = 0.40,
) -> Dict[str, Any]:
    """Assemble a real multi-locus DNA supermatrix across `target_taxa` from `public_packera_hybseq_loci.tar.gz`."""
    empty = {"path": "", "n_loci": 0, "n_sites": 0, "n_tips": 0, "taxon_indiv_counts": {}, "min_indiv_per_taxon": 0}
    if not bundle_path.is_file():
        return empty
    tgt_canons = {canon_fn(t) for t in target_taxa if canon_fn(t)}
    if len(tgt_canons) < min_taxa:
        return empty

    selected_loci: List[Tuple[str, Dict[str, str], int]] = []
    tip_to_taxon: Dict[str, str] = {}
    try:
        with tarfile.open(bundle_path, mode="r:gz") as tf:
            members = sorted([m for m in tf.getmembers() if m.isfile()], key=lambda m: m.name)
            for m in members:
                if len(selected_loci) >= max_loci:
                    break
                fh = tf.extractfile(m)
                if fh is None:
                    continue
                recs = _parse_fasta_records(fh.read().decode("utf-8", errors="ignore"))
                if len(recs) < min_taxa:
                    continue
                by_tip: Dict[str, str] = {}
                taxa_hit: set[str] = set()
                for hdr, sq in recs:
                    tx = norm_fn(hdr)
                    tc = canon_fn(tx)
                    if not tc or tc not in tgt_canons:
                        continue
                    tip_id = re.sub(r"\s+", "_", hdr.split()[0].strip())
                    if tip_id not in by_tip:
                        by_tip[tip_id] = sq
                        tip_to_taxon[tip_id] = tx
                        taxa_hit.add(tc)
                if len(taxa_hit) < min_taxa:
                    continue
                w = max(len(sq) for sq in by_tip.values())
                padded = {k: (sq + ("-" * (w - len(sq))) if len(sq) < w else sq[:w]) for k, sq in by_tip.items()}
                keep_cols = [
                    j for j in range(w)
                    if (sum(1 for sq in padded.values() if sq[j] in "ACGT") / max(1, len(padded))) >= min_site_cov
                ]
                if len(keep_cols) < 40:
                    continue
                trimmed = {k: "".join(sq[j] for j in keep_cols) for k, sq in padded.items()}
                selected_loci.append((m.name, trimmed, len(keep_cols)))
    except (OSError, tarfile.TarError):
        return empty

    if not selected_loci:
        return empty
    all_tips = sorted(tip_to_taxon.keys())
    concat: Dict[str, List[str]] = {t: [] for t in all_tips}
    for _, trimmed, w in selected_loci:
        pad = "N" * w
        for t in all_tips:
            concat[t].append(trimmed.get(t, pad))
    lines = []
    tx_counts: Dict[str, int] = defaultdict(int)
    for t in all_tips:
        seq_full = "".join(concat[t])
        if len(re.sub(r"[^ACGT]", "", seq_full)) < 80:
            continue
        tx_counts[tip_to_taxon[t]] += 1
        lines.append(f">{t}\n{seq_full}\n")
    if len(lines) < 4 or len(tx_counts) < min_taxa:
        return empty
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_fasta.with_suffix(".fasta.tmp")
    tmp.write_text("".join(lines), encoding="utf-8")
    tmp.replace(out_fasta)
    return {
        "path": str(out_fasta),
        "n_loci": len(selected_loci),
        "n_sites": sum(w for _, _, w in selected_loci),
        "n_tips": len(lines),
        "taxon_indiv_counts": dict(sorted(tx_counts.items())),
        "min_indiv_per_taxon": min(tx_counts.values()) if tx_counts else 0,
    }
