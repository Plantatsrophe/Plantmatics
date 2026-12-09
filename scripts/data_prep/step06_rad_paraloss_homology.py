#!/usr/bin/env python3
"""Sequence-homology mapping of de novo RAD contigs onto Dryad/ParaLoss-1272 targets and shared-locus backbone placement."""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.core.io_utils import atomic_write_bytes, resolve_bio_binary
from scripts.data_prep.step06_synonym_utils import canonical_taxon_equiv_key, extract_species_from_seed_key

RAD_PARALOSS_MAP_COLS: Tuple[str, ...] = (
    "contig_id", "paraloss_locus", "paralogy_class", "locus_paralogy_weight",
    "aligned_bp", "identity", "n_target_hits", "mapping_method",
)
BACKBONE_PLACEMENT_COLS: Tuple[str, ...] = (
    "taxon_or_query", "genetic_sample_id", "n_shared_loci", "shared_bp",
    "nearest_backbone_sister", "second_backbone_sister", "nearest_genetic_dist",
    "second_genetic_dist", "placement_clade", "placement_source",
)


def _read_fasta_dict(path: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    hdr, buf = "", []
    with path.open("r", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            s = ln.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr and buf:
                    out[hdr] = "".join(buf).upper()
                hdr, buf = s[1:].strip(), []
            elif hdr:
                buf.append(s)
    if hdr and buf:
        out[hdr] = "".join(buf).upper()
    return out


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _load_target_paralogy_meta(target_fa: Path, genomics_dir: Path) -> Dict[str, Tuple[str, float]]:
    meta: Dict[str, Tuple[str, float]] = {}
    pl_csv = next((p for p in (genomics_dir / "public_catalogs" / "public_packera_paraloss1272_loci.csv", genomics_dir / "public_packera_paraloss1272_loci.csv") if p.is_file()), None)
    pl_map: Dict[str, Tuple[str, float]] = {}
    if pl_csv is not None:
        with pl_csv.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
            for row in csv.DictReader(fh):
                lid = str(row.get("locus_id") or "").strip()
                if lid:
                    cls = str(row.get("paralogy_class") or "single_copy").strip().lower()
                    wt = float(row.get("locus_paralogy_weight") or (1.5 if "single" in cls else 0.5))
                    pl_map[lid.lower()] = (cls, wt)
    with target_fa.open("r", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            if not ln.startswith(">"):
                continue
            hdr = ln[1:].strip()
            tid = hdr.split()[0]
            loc_id = tid.split("|")[0]
            m_cls = re.search(r"paralogy_class=([A-Za-z0-9_-]+)", hdr)
            m_wt = re.search(r"weight=([0-9.]+)", hdr)
            if m_cls:
                cls = m_cls.group(1).lower()
                wt = float(m_wt.group(1)) if m_wt else (1.5 if "single" in cls else (0.5 if "multi" in cls else 1.0))
            else:
                cls, wt = pl_map.get(loc_id.lower()) or pl_map.get(re.split(r"[._-]", loc_id)[0].lower()) or ("single_copy", 1.5)
            meta[tid] = (cls, wt)
            meta[loc_id] = (cls, wt)
    return meta


def _kmer_fallback_map_chunk(args: Tuple[List[Tuple[str, str]], Dict[str, Set[str]], Dict[str, Tuple[str, float]], int]) -> List[Dict[str, Any]]:
    chunk, ref_kidx, target_meta, k = args
    rows: List[Dict[str, Any]] = []
    for qname, qseq in chunk:
        clean = re.sub(r"[^ACGT]", "", qseq.upper())
        if len(clean) < k:
            continue
        rc = _revcomp(clean)
        qks = {clean[i : i + k] for i in range(len(clean) - k + 1)} | {rc[i : i + k] for i in range(len(rc) - k + 1)}
        hits: Dict[str, int] = defaultdict(int)
        for km in qks:
            if tgts := ref_kidx.get(km):
                for tid in tgts:
                    hits[tid] += 1
        if not hits:
            continue
        ranked = sorted(hits.items(), key=lambda kv: (-kv[1], kv[0]))
        best_tid, best_n = ranked[0]
        if best_n < 3:
            continue
        strong = [tid for tid, cnt in ranked if cnt >= max(3, int(0.90 * best_n))]
        loc_id = best_tid.split("|")[0]
        t_cls, t_wt = target_meta.get(best_tid) or target_meta.get(loc_id) or ("single_copy", 1.5)
        if len(strong) >= 2 or "multi" in t_cls:
            p_cls, p_wt = "multi_copy", 0.5
        else:
            p_cls, p_wt = "single_copy", max(1.5, float(t_wt)) if "single" in t_cls else float(t_wt)
        est_bp = min(len(clean), best_n + k - 1)
        rows.append({
            "contig_id": qname.split()[0], "paraloss_locus": loc_id, "paralogy_class": p_cls,
            "locus_paralogy_weight": f"{p_wt:.2f}", "aligned_bp": est_bp,
            "identity": f"{min(1.0, best_n / max(1, len(clean) - k + 1)):.4f}",
            "n_target_hits": len(strong), "mapping_method": "kmer15_fallback",
        })
    return rows


def map_rad_contigs_to_paraloss(
    genomics_dir: Path,
    *,
    rad_fasta: Optional[Path] = None,
    target_fasta: Optional[Path] = None,
    out_tsv: Optional[Path] = None,
    max_workers: Optional[int] = None,
    force: bool = False,
    use_fallback: bool = False,
) -> Dict[str, Any]:
    """Map de novo RAD contigs onto Dryad/ParaLoss-1272 exon targets via minimap2 with deterministic 15-mer fallback."""
    gdir = Path(genomics_dir)
    rad_p = Path(rad_fasta) if rad_fasta is not None else next(
        (p for p in (gdir / "snpsaurus_nextrad" / "ref_packera.fasta", gdir / "ref_packera.fasta") if p.is_file()),
        next((p for p in sorted((gdir / "snpsaurus_nextrad").glob("*.fasta")) if p.is_file()), None) if (gdir / "snpsaurus_nextrad").is_dir() else None,
    )
    tgt_p = Path(target_fasta) if target_fasta is not None else next(
        (p for p in (gdir / "public_nuclear_backbone" / "public_packera_paralog_reference.fasta", gdir / "public_packera_paralog_reference.fasta") if p.is_file()),
        None,
    )
    dst = Path(out_tsv) if out_tsv is not None else (gdir / "public_catalogs" / "public_packera_rad_paraloss_map.tsv")
    if rad_p is None or not rad_p.is_file() or tgt_p is None or not tgt_p.is_file():
        return {"status": "skipped_missing_inputs", "n_mapped": 0, "n_single_copy": 0, "n_multi_copy": 0, "out_tsv": str(dst)}
    if not force and dst.is_file() and dst.stat().st_size > 0:
        if dst.stat().st_mtime >= max(rad_p.stat().st_mtime, tgt_p.stat().st_mtime):
            with dst.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
                prev = list(csv.DictReader(fh, delimiter="\t"))
            return {
                "status": "cached", "n_mapped": len(prev),
                "n_single_copy": sum(1 for r in prev if r.get("paralogy_class") == "single_copy"),
                "n_multi_copy": sum(1 for r in prev if r.get("paralogy_class") == "multi_copy"),
                "out_tsv": str(dst),
            }

    n_w = resolve_max_workers(default=8, cap=32) if max_workers is None else max(1, min(32, int(max_workers)))
    target_meta = _load_target_paralogy_meta(tgt_p, gdir)
    mm2_bin = None if use_fallback else resolve_bio_binary("minimap2")
    rows: List[Dict[str, Any]] = []
    if mm2_bin:
        cmd = [mm2_bin, "-x", "sr", "-k", "15", "-w", "5", "--secondary=yes", "-N", "5", "-t", str(n_w), str(tgt_p), str(rad_p)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode == 0:
            by_q: Dict[str, List[Tuple[int, int, int, str]]] = defaultdict(list)
            for ln in proc.stdout.splitlines():
                parts = ln.split("\t")
                if len(parts) < 12:
                    continue
                qname, tname = parts[0].strip(), parts[5].strip()
                nmatch, blen, mapq = int(parts[9]), int(parts[10]), int(parts[11])
                if blen >= 45 and (nmatch / max(1, blen)) >= 0.80:
                    by_q[qname].append((nmatch, blen, mapq, tname))
            for qname in sorted(by_q.keys()):
                hits = sorted(by_q[qname], key=lambda h: (-h[0], -h[1], h[3]))
                best_nm, best_bl, best_mq, best_tid = hits[0]
                strong_tgts = {h[3].split("|")[0] for h in hits if h[0] >= int(0.90 * best_nm)}
                loc_id = best_tid.split("|")[0]
                t_cls, t_wt = target_meta.get(best_tid) or target_meta.get(loc_id) or ("single_copy", 1.5)
                if len(strong_tgts) >= 2 or "multi" in t_cls:
                    p_cls, p_wt = "multi_copy", 0.5
                elif best_mq >= 10 or len(strong_tgts) == 1:
                    p_cls, p_wt = "single_copy", max(1.5, float(t_wt)) if "single" in t_cls else float(t_wt)
                else:
                    p_cls, p_wt = "neutral", 1.0
                rows.append({
                    "contig_id": qname, "paraloss_locus": loc_id, "paralogy_class": p_cls,
                    "locus_paralogy_weight": f"{p_wt:.2f}", "aligned_bp": best_bl,
                    "identity": f"{best_nm / max(1, best_bl):.4f}", "n_target_hits": len(strong_tgts),
                    "mapping_method": "minimap2_sr",
                })
    else:
        tgt_seqs = _read_fasta_dict(tgt_p)
        k = 15
        ref_kidx: Dict[str, Set[str]] = defaultdict(set)
        for hdr, seq in sorted(tgt_seqs.items()):
            tid = hdr.split()[0]
            clean = re.sub(r"[^ACGT]", "", seq)
            for i in range(max(0, len(clean) - k + 1)):
                ref_kidx[clean[i : i + k]].add(tid)
        rad_items = sorted(_read_fasta_dict(rad_p).items())
        n_chunks = max(1, min(n_w, len(rad_items)))
        chunk_sz = max(1, (len(rad_items) + n_chunks - 1) // n_chunks)
        chunks = [(rad_items[i : i + chunk_sz], ref_kidx, target_meta, k) for i in range(0, len(rad_items), chunk_sz)]
        if n_w > 1 and len(chunks) > 1:
            with ThreadPoolExecutor(max_workers=n_w) as pool:
                for sub in pool.map(_kmer_fallback_map_chunk, chunks):
                    rows.extend(sub)
        else:
            for ch in chunks:
                rows.extend(_kmer_fallback_map_chunk(ch))
        rows.sort(key=lambda r: (r["contig_id"], r["paraloss_locus"]))

    buf = ["\t".join(RAD_PARALOSS_MAP_COLS) + "\n"]
    for r in rows:
        buf.append("\t".join(str(r[c]) for c in RAD_PARALOSS_MAP_COLS) + "\n")
    atomic_write_bytes(dst, "".join(buf).encode("utf-8"))
    return {
        "status": "mapped", "n_mapped": len(rows),
        "n_single_copy": sum(1 for r in rows if r["paralogy_class"] == "single_copy"),
        "n_multi_copy": sum(1 for r in rows if r["paralogy_class"] == "multi_copy"),
        "out_tsv": str(dst),
    }


def _backbone_tip_canons(genomics_dir: Path) -> Set[str]:
    mo_p = next((p for p in (genomics_dir / "public_nuclear_backbone" / "public_packera_MO_Astral_lpp.tre", genomics_dir / "public_packera_MO_Astral_lpp.tre") if p.is_file()), None)
    if mo_p is None:
        return set()
    txt = mo_p.read_text(encoding="utf-8", errors="ignore")
    out: Set[str] = set()
    for tok in re.findall(r"[(,]\s*([A-Za-z][A-Za-z0-9_.-]+)\s*(?=[,:)])", txt):
        if sp := extract_species_from_seed_key(tok):
            out.add(canonical_taxon_equiv_key(sp))
    return out


def _extract_13mers(seq: str, k: int = 13) -> frozenset[str]:
    return frozenset(
        seq[i : i + k]
        for i in range(0, max(0, len(seq) - k + 1))
        if "N" not in seq[i : i + k] and "-" not in seq[i : i + k]
    )


def _score_sample_against_refs(args: Tuple[str, str, str, Sequence[Tuple[Any, ...]], str]) -> Optional[Dict[str, Any]]:
    tx_lbl, sid, qseq, refs, source_lbl = args
    clean_q = re.sub(r"[^ACGT]", "", qseq.upper())
    if len(clean_q) < 120:
        return None
    k = 13
    contigs = [m.group(0) for m in re.finditer(r"[ACGT]{45,}", qseq.upper())]
    q_km: Set[str] = set()
    for cg in contigs:
        rc = _revcomp(cg)
        q_km.update(cg[i : i + k] for i in range(len(cg) - k + 1))
        q_km.update(rc[i : i + k] for i in range(len(rc) - k + 1))
    if len(q_km) < 40:
        return None
    tx_canon = canonical_taxon_equiv_key(tx_lbl)
    is_plastome_src = "plastome" in source_lbl.lower()
    norm_refs: List[Tuple[str, str, Any]] = []
    for ref_item in refs:
        if len(ref_item) == 3:
            sp, sp_canon, r_km = ref_item
        else:
            sp, rseq = ref_item[0], ref_item[1]
            sp_canon = canonical_taxon_equiv_key(sp)
            r_km = _extract_13mers(rseq, k) if isinstance(rseq, str) else rseq
        if sp and sp_canon != tx_canon and len(r_km) >= 40:
            norm_refs.append((sp, sp_canon, r_km))
    if is_plastome_src and any(len(r[2]) >= 80000 for r in norm_refs):
        norm_refs = [r for r in norm_refs if len(r[2]) >= 50000]
    by_taxon: Dict[str, Tuple[float, int]] = {}
    for sp, _sp_canon, r_km in norm_refs:
        sh = len(q_km & r_km)
        denom = len(q_km) if len(r_km) >= len(q_km) else min(len(q_km), len(r_km))
        if sh < 30 or denom <= 0:
            continue
        sim = sh / float(denom)
        dist = max(0.0, 1.0 - (sim ** (1.0 / float(k))))
        prev = by_taxon.get(sp)
        if prev is None or dist < prev[0] or (abs(dist - prev[0]) < 1e-9 and sh > prev[1]):
            by_taxon[sp] = (dist, sh)
    if not by_taxon:
        return None
    ranked = sorted(by_taxon.items(), key=lambda kv: (kv[1][0], -kv[1][1], kv[0]))
    s1, (d1, sh1) = ranked[0]
    s2, (d2, _) = ranked[1] if len(ranked) >= 2 else ("", (float("nan"), 0))
    pair_s = sorted([tx_lbl, s1])
    return {
        "taxon_or_query": tx_lbl, "genetic_sample_id": sid, "n_shared_loci": 1,
        "shared_bp": min(len(clean_q), sh1 + k - 1), "nearest_backbone_sister": s1,
        "second_backbone_sister": s2, "nearest_genetic_dist": f"{d1:.5f}",
        "second_genetic_dist": f"{d2:.5f}" if d2 == d2 else "",
        "placement_clade": f"Placed:{pair_s[0]}+{pair_s[1]}", "placement_source": source_lbl,
    }


def _backbone_placement_cache_path(gdir: Path, ref_fa: Path, sk_fa: Path, targets: Sequence[Tuple[str, str]]) -> Optional[Path]:
    if os.environ.get("PLANTMATICS_DISABLE_STEP06_CACHE", "").strip() == "1":
        return None
    ovr = os.environ.get("PLANTMATICS_GENOMICS_CACHE_DIR", "").strip()
    if ovr:
        cdir = Path(ovr)
    else:
        try:
            gdir.resolve().relative_to((PROJECT_ROOT / "data").resolve())
            cdir = PROJECT_ROOT / "data" / ".pipeline_cache" / "genomics_supermatrix"
        except ValueError:
            return None
    try:
        st_r, st_s = ref_fa.stat(), sk_fa.stat()
    except OSError:
        return None
    sig = f"bbp_v2|{ref_fa.resolve()}:{st_r.st_size}:{st_r.st_mtime_ns}|{sk_fa.resolve()}:{st_s.st_size}:{st_s.st_mtime_ns}|" + "|".join(f"{a}={b}" for a, b in sorted(targets))
    return cdir / f"backbone_placement_{hashlib.sha256(sig.encode('utf-8')).hexdigest()[:20]}.csv"


def place_unrepresented_nextrad_taxa_on_backbone(
    genomics_dir: Path,
    out_dir: Path,
    *,
    parsed_samples_csv: Optional[Path] = None,
    max_workers: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """Place unrepresented empirical nextRAD taxa and sp. nov. queries onto the Moore-Pollard genus backbone."""
    gdir, odir = Path(genomics_dir), Path(out_dir)
    odir.mkdir(parents=True, exist_ok=True)
    bb_canons = _backbone_tip_canons(gdir)
    targets: List[Tuple[str, str]] = []
    if parsed_samples_csv is not None and Path(parsed_samples_csv).is_file():
        with Path(parsed_samples_csv).open("r", encoding="utf-8", errors="ignore", newline="") as fh:
            for row in csv.DictReader(fh):
                if str(row.get("geno_quality_pass") or "1").strip() not in ("1", "TRUE", "True", "true"):
                    continue
                sid = str(row.get("genetic_sample_id") or "").strip()
                sp = str(row.get("species_standardized") or "").strip()
                is_q = str(row.get("is_putative_novel_or_hybrid_query") or "0").strip() in ("1", "TRUE", "True", "true")
                if not sid:
                    continue
                if is_q or (sp and canonical_taxon_equiv_key(sp) not in bb_canons and sp.lower().startswith("packera")):
                    pop = str(row.get("population_id") or "").strip()
                    lbl = f"{sp} ({pop})" if (is_q and pop) else (sp or sid)
                    targets.append((lbl, sid))
    if not targets:
        return []

    ref_fa = next((p for p in (gdir / "public_organellar_and_loci" / "public_packera_111mapping_plastomes.fasta", gdir / "public_organellar_and_loci" / "public_packera_its_ets.fasta") if p.is_file()), None)
    sk_fa = next((p for p in (gdir / "public_organellar_and_loci" / "skimmed_plastid_aligned.fasta", gdir / "public_organellar_and_loci" / "skimmed_plastid_consensus.fasta", gdir / "public_organellar_and_loci" / "skimmed_its_aligned.fasta") if p.is_file()), None)
    if ref_fa is None or sk_fa is None:
        return []
    out_csv = odir / "public_backbone_placement.csv"
    cache_csv = _backbone_placement_cache_path(gdir, ref_fa, sk_fa, targets)
    if cache_csv is not None and cache_csv.is_file() and cache_csv.stat().st_size > 0:
        try:
            raw_b = cache_csv.read_bytes()
            atomic_write_bytes(out_csv, raw_b)
            with cache_csv.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
                return list(csv.DictReader(fh))
        except OSError:
            pass
    src_lbl = "shared_plastome_111map" if "plastome" in ref_fa.name.lower() else "shared_its_reference"
    sk_seqs = {k.split("|")[0].split()[0]: v for k, v in _read_fasta_dict(sk_fa).items()}
    raw_refs = [(sp, sq) for hdr, sq in sorted(_read_fasta_dict(ref_fa).items()) if (sp := extract_species_from_seed_key(hdr)) and sp.startswith("Packera ")]
    n_w = resolve_max_workers(default=8, cap=16) if max_workers is None else max(1, min(16, int(max_workers)))
    def _prep_ref(item: Tuple[str, str]) -> Tuple[str, str, frozenset[str]]:
        return (item[0], canonical_taxon_equiv_key(item[0]), _extract_13mers(item[1], 13))
    if n_w > 1 and len(raw_refs) >= 8:
        with ThreadPoolExecutor(max_workers=min(n_w, len(raw_refs))) as pool:
            refs = list(pool.map(_prep_ref, raw_refs))
    else:
        refs = [_prep_ref(it) for it in raw_refs]
    jobs = [(lbl, sid, sk_seqs[sid], refs, src_lbl) for lbl, sid in sorted(targets) if sid in sk_seqs]
    if not jobs:
        return []
    if n_w > 1 and len(jobs) > 1:
        with ThreadPoolExecutor(max_workers=min(n_w, len(jobs))) as pool:
            raw_res = list(pool.map(_score_sample_against_refs, jobs))
    else:
        raw_res = [_score_sample_against_refs(j) for j in jobs]
    out_rows = [r for r in raw_res if r is not None]
    buf = [",".join(BACKBONE_PLACEMENT_COLS) + "\n"]
    for r in out_rows:
        buf.append(",".join(str(r[c]) for c in BACKBONE_PLACEMENT_COLS) + "\n")
    payload_b = "".join(buf).encode("utf-8")
    atomic_write_bytes(out_csv, payload_b)
    if cache_csv is not None:
        try:
            atomic_write_bytes(cache_csv, payload_b)
        except OSError:
            pass
    return out_rows


def load_rad_paraloss_map_entries(genomics_dir: Path) -> Dict[str, Tuple[int, float]]:
    """Load sequence-mapped RAD contig orthology weights, auto-mapping if targets are staged."""
    gdir = Path(genomics_dir)
    rad_map_fn = "public_packera_rad_paraloss_map.tsv"
    rad_map_p = next((p for p in (gdir / "public_catalogs" / rad_map_fn, gdir / rad_map_fn) if p.is_file() and p.stat().st_size > 0), None)
    if rad_map_p is None:
        res = map_rad_contigs_to_paraloss(gdir)
        cand = Path(res["out_tsv"])
        rad_map_p = cand if cand.is_file() and cand.stat().st_size > 0 else None
    out: Dict[str, Tuple[int, float]] = {}
    if rad_map_p is None:
        return out
    try:
        with rad_map_p.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if not (cid := str(row.get("contig_id") or "").strip()):
                    continue
                p_cls, raw_w = str(row.get("paralogy_class") or "").strip().lower(), str(row.get("locus_paralogy_weight") or "").strip()
                fb_wt = 1.5 if "single" in p_cls else (0.5 if any(k in p_cls for k in ("multi", "paralog")) else 1.0)
                try:
                    wt = float(raw_w) if raw_w else fb_wt
                except ValueError:
                    wt = fb_wt
                is_sc = 1 if ("single" in p_cls or wt > 1.05) else 0
                out[cid] = out[cid.lower()] = (is_sc, wt)
    except OSError:
        return {}
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(description="Map RAD contigs to Dryad/ParaLoss-1272 targets and place unrepresented taxa.")
    p.add_argument("--genomics-dir", type=Path, default=PROJECT_ROOT / "data" / "genomics")
    p.add_argument("--out-dir", type=Path, default=None)
    p.add_argument("--parsed-samples", type=Path, default=None)
    p.add_argument("--force", action="store_true", default=False)
    p.add_argument("-j", "--threads", type=int, default=None)
    args = p.parse_args(list(argv) if argv is not None else None)
    res = map_rad_contigs_to_paraloss(args.genomics_dir, max_workers=args.threads, force=bool(args.force))
    print(f"[INFO] RAD-to-ParaLoss mapping: {res}")
    if args.out_dir is not None and args.parsed_samples is not None:
        placed = place_unrepresented_nextrad_taxa_on_backbone(args.genomics_dir, args.out_dir, parsed_samples_csv=args.parsed_samples, max_workers=args.threads)
        print(f"[INFO] Backbone placements written: {len(placed)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
