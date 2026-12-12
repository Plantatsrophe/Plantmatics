"""Sequence alignment, GenBank/EMBL, Sanger AB1 chromatogram, and parallel MAFFT adapters (`Plantmatics 2.0`)."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
import gzip
from pathlib import Path
import re
import struct
import subprocess
import tempfile
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_text, resolve_bio_binary
from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id
from plantmatics.genomics.intake.adapters_variants import ParsedVariantMatrix
from plantmatics.genomics.intake.format_sniffer import infer_genomic_compartment

_PAIR_TO_IUPAC: Dict[Tuple[str, str], str] = {
    ("A", "G"): "R", ("G", "A"): "R", ("C", "T"): "Y", ("T", "C"): "Y",
    ("C", "G"): "S", ("G", "C"): "S", ("A", "T"): "W", ("T", "A"): "W",
    ("G", "T"): "K", ("T", "G"): "K", ("A", "C"): "M", ("C", "A"): "M",
}
_IUPAC_PAIR: Dict[str, Tuple[str, str]] = {
    "A": ("A", "A"), "C": ("C", "C"), "G": ("G", "G"), "T": ("T", "T"),
    "R": ("A", "G"), "Y": ("C", "T"), "S": ("G", "C"), "W": ("A", "T"),
    "K": ("G", "T"), "M": ("A", "C"),
}


@dataclass
class ParsedAlignment:
    """Canonical sequence locus representation (aligned or unaligned)."""

    locus_id: str
    compartment: str
    sequences: Dict[str, str]
    is_aligned: bool
    seq_length: int
    n_taxa: int
    missing_fraction: float
    partitions: Dict[str, Tuple[int, int]] = field(default_factory=dict)
    source_path: str = ""
    source_format: str = "fasta"


def _open_text_maybe_gz(path: Path) -> str:
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
        return fh.read()


def _finalize_alignment(
    locus_id: str, compartment: str, seqs: Dict[str, str],
    source_path: Path, source_format: str, partitions: Optional[Dict[str, Tuple[int, int]]] = None,
) -> ParsedAlignment:
    clean_s = {clean_sample_id(k): re.sub(r"\s+", "", v).upper() for k, v in seqs.items() if k and v}
    if not clean_s:
        return ParsedAlignment(locus_id, compartment, {}, False, 0, 0, 1.0, partitions or {}, str(source_path), source_format)
    lens = [len(s) for s in clean_s.values()]
    is_aln = len(clean_s) >= 2 and len(set(lens)) == 1
    tot_ch = sum(lens)
    miss_ch = sum(s.count("-") + s.count("N") + s.count("?") for s in clean_s.values())
    return ParsedAlignment(
        locus_id=locus_id, compartment=compartment, sequences=clean_s,
        is_aligned=is_aln, seq_length=max(lens), n_taxa=len(clean_s),
        missing_fraction=round(miss_ch / float(max(1, tot_ch)), 4),
        partitions=partitions or {}, source_path=str(source_path), source_format=source_format,
    )


def parse_fasta_alignment(path: Path, compartment: Optional[str] = None) -> ParsedAlignment:
    """Parse aligned or unaligned FASTA / `.fasta.gz` into `ParsedAlignment`."""
    seqs: Dict[str, str] = {}
    cur_id: Optional[str] = None
    buf: List[str] = []
    txt = _open_text_maybe_gz(path)
    for ln in txt.splitlines():
        s = ln.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                seqs[cur_id] = "".join(buf)
            cur_id = s[1:].split()[0]
            buf = []
        else:
            buf.append(s)
    if cur_id is not None:
        seqs[cur_id] = "".join(buf)
    comp = compartment or infer_genomic_compartment(path, txt[:400])
    return _finalize_alignment(path.stem.replace(".fasta", "").replace(".fa", ""), comp, seqs, path, "fasta")


def parse_phylip_alignment(path: Path, compartment: Optional[str] = None) -> ParsedAlignment:
    """Parse sequential or interleaved PHYLIP alignment into `ParsedAlignment`."""
    lines = [ln.rstrip("\r\n") for ln in _open_text_maybe_gz(path).splitlines() if ln.strip()]
    if len(lines) < 2:
        return _finalize_alignment(path.stem, compartment or "nuclear", {}, path, "phylip")
    m = re.match(r"^\s*(\d+)\s+(\d+)", lines[0])
    n_tx = int(m.group(1)) if m else 0
    order: List[str] = []
    seqs: Dict[str, List[str]] = {}
    body = lines[1:]
    if n_tx > 0 and len(body) >= n_tx:
        for ln in body[:n_tx]:
            parts = ln.strip().split(None, 1)
            if len(parts) == 2:
                order.append(parts[0])
                seqs[parts[0]] = [re.sub(r"\s+", "", parts[1])]
        idx = n_tx
        while idx < len(body) and order:
            for k in range(len(order)):
                if idx >= len(body):
                    break
                seqs[order[k]].append(re.sub(r"\s+", "", body[idx]))
                idx += 1
    out = {k: "".join(v) for k, v in seqs.items()}
    comp = compartment or infer_genomic_compartment(path)
    return _finalize_alignment(path.stem, comp, out, path, "phylip")


def parse_nexus_alignment(path: Path, compartment: Optional[str] = None) -> ParsedAlignment:
    """Parse NEXUS `DATA`/`CHARACTERS` matrix and optional `CHARSET` partition ranges."""
    txt = _open_text_maybe_gz(path)
    seqs: Dict[str, List[str]] = {}
    in_mat = False
    for ln in txt.splitlines():
        s = re.sub(r"\[[^\]]*\]", "", ln).strip()
        if not s:
            continue
        low = s.lower()
        if low.startswith("matrix"):
            in_mat = True
            rest = s[6:].strip()
            if rest and rest != ";":
                parts = rest.split(None, 1)
                if len(parts) == 2:
                    seqs.setdefault(parts[0], []).append(parts[1].rstrip(";"))
            continue
        if in_mat:
            if s.startswith(";") or low.startswith("end"):
                in_mat = False
                continue
            end_here = s.endswith(";")
            clean = s.rstrip(";").strip()
            parts = clean.split(None, 1)
            if len(parts) == 2:
                seqs.setdefault(parts[0].strip("'\""), []).append(re.sub(r"\s+", "", parts[1]))
            if end_here:
                in_mat = False

    partitions: Dict[str, Tuple[int, int]] = {}
    for m in re.finditer(r"charset\s+([A-Za-z0-9_.-]+)\s*=\s*(\d+)\s*-\s*(\d+)", txt, flags=re.I):
        partitions[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    out = {k: "".join(v) for k, v in seqs.items()}
    comp = compartment or infer_genomic_compartment(path, txt[:500])
    return _finalize_alignment(path.stem, comp, out, path, "nexus_alignment", partitions=partitions)


def parse_clustal_or_stockholm(path: Path, format_id: str, compartment: Optional[str] = None) -> ParsedAlignment:
    """Parse CLUSTAL or Stockholm multiple sequence alignments."""
    txt = _open_text_maybe_gz(path)
    seqs: Dict[str, List[str]] = {}
    for ln in txt.splitlines():
        s = ln.strip()
        if not s or s.startswith(("#", "//", "CLUSTAL", "MUSCLE", "*", ":", ".")):
            continue
        parts = s.split()
        if len(parts) >= 2 and not set(parts[0]) <= {"*", ":", "."}:
            seqs.setdefault(parts[0], []).append(parts[1])
    out = {k: "".join(v) for k, v in seqs.items()}
    comp = compartment or infer_genomic_compartment(path)
    return _finalize_alignment(path.stem, comp, out, path, format_id)


def parse_genbank_or_embl(path: Path, compartment: Optional[str] = None) -> List[ParsedAlignment]:
    """Extract sequence (and named plastid/ITS features when present) from GenBank/EMBL."""
    txt = _open_text_maybe_gz(path)
    comp = compartment or infer_genomic_compartment(path, txt[:800])
    acc_m = re.search(r"^(?:ACCESSION|AC)\s+([A-Za-z0-9_.-]+)", txt, flags=re.M)
    sid = clean_sample_id(acc_m.group(1) if acc_m else path.stem)
    org_m = re.search(r"^(?:\s*ORGANISM|OS)\s+(.+)$", txt, flags=re.M)
    if org_m:
        sp_tok = "_".join(org_m.group(1).strip().split()[:2])
        sid = f"{sp_tok}_{sid}"

    origin_m = re.search(r"(?:ORIGIN|SQ\s+Sequence[^\n]*)\n(.*?)\n//", txt, flags=re.S)
    full_seq = re.sub(r"[^A-Za-z]", "", origin_m.group(1)).upper() if origin_m else ""
    if not full_seq:
        return []

    out: List[ParsedAlignment] = []
    # Extract named diagnostic genes (rbcL, matK, ITS, trnL, ndhF, psbA, ycf1) when annotated
    feat_hits: Dict[str, str] = {}
    for fm in re.finditer(r"(?:gene|CDS|rRNA)\s+(?:complement\()?(\d+)\.\.(\d+)\)?(.*?)(?=\n\s{5}\S|\nORIGIN|\nSQ|\Z)", txt, flags=re.S):
        st, en, block = int(fm.group(1)), int(fm.group(2)), fm.group(3)
        gm = re.search(r'/(?:gene|product)="([^"]+)"', block)
        if gm and 1 <= st < en <= len(full_seq):
            gname = re.sub(r"[^A-Za-z0-9_]+", "_", gm.group(1).strip())[:32]
            if gname.lower() in {"rbcl", "matk", "ndhf", "psba", "ycf1", "trnl", "its1", "its2", "18s", "26s"}:
                feat_hits[gname] = full_seq[st - 1 : en]
    if feat_hits:
        for gname, gseq in feat_hits.items():
            gcomp = infer_genomic_compartment(Path(f"{gname}.fasta"), block_hint := gname)
            _ = block_hint
            out.append(_finalize_alignment(gname, gcomp, {sid: gseq}, path, "genbank"))
    else:
        out.append(_finalize_alignment(path.stem, comp, {sid: full_seq}, path, "genbank"))
    return out


def parse_ab1_chromatogram(
    path: Path,
    *,
    min_qual: int = 20,
    secondary_peak_ratio: float = 0.33,
    compartment: Optional[str] = None,
) -> ParsedAlignment:
    """Pure-Python ABIF (`.ab1`) trace parser with quality trimming and IUPAC heterozygote peak calling."""
    data = path.read_bytes()
    if len(data) < 128 or data[:4] != b"ABIF":
        raise ValueError(f"Not a valid ABIF .ab1 chromatogram: {path.name}")
    _, num_elem, _, data_offset = struct.unpack(">iiii", data[14:30])
    entries: Dict[Tuple[str, int], Tuple[int, int, int, int]] = {}
    for idx in range(max(0, num_elem)):
        pos = data_offset + idx * 28
        if pos + 28 > len(data):
            break
        tag = data[pos : pos + 4].decode("latin1", errors="replace")
        num, elem_type, elem_sz, n_el, d_sz, d_off = struct.unpack(">ihhiii", data[pos + 4 : pos + 24])
        entries[(tag, num)] = (elem_type, n_el, d_sz, d_off if d_sz > 4 else pos + 20)

    def _read_tag(tag: str, num: int) -> bytes:
        hit = entries.get((tag, num))
        if not hit:
            return b""
        _, _, d_sz, d_off = hit
        return data[d_off : d_off + d_sz]

    raw_bases = _read_tag("PBAS", 2) or _read_tag("PBAS", 1)
    bases = list(raw_bases.decode("latin1", errors="replace").upper())
    if not bases:
        return _finalize_alignment(path.stem, compartment or infer_genomic_compartment(path), {}, path, "sanger_ab1")

    raw_qual = _read_tag("PCON", 2) or _read_tag("PCON", 1)
    quals = list(raw_qual) if len(raw_qual) == len(bases) else [30] * len(bases)

    # Call heterozygous IUPAC double-peaks when trace channels DATA 9..12 + PLOC + FWO_ exist
    fwo = (_read_tag("FWO_", 1) or b"GATC").decode("latin1", errors="replace")[:4]
    ploc_b = _read_tag("PLOC", 2) or _read_tag("PLOC", 1)
    traces: Dict[str, Tuple[int, ...]] = {}
    for ch_i, base_ch in enumerate(fwo):
        tb = _read_tag("DATA", 9 + ch_i)
        if tb and len(tb) >= 2:
            traces[base_ch] = struct.unpack(f">{len(tb) // 2}h", tb[: (len(tb) // 2) * 2])

    if ploc_b and len(traces) == 4:
        plocs = struct.unpack(f">{len(ploc_b) // 2}h", ploc_b[: (len(ploc_b) // 2) * 2])
        for i in range(min(len(bases), len(plocs))):
            pk = plocs[i]
            if pk < 0:
                continue
            vals = sorted(((tr[pk] if pk < len(tr) else 0, bch) for bch, tr in traces.items()), reverse=True)
            top_v, top_b = vals[0]
            sec_v, sec_b = vals[1]
            if top_v > 0 and (sec_v / float(top_v)) >= float(secondary_peak_ratio):
                bases[i] = _PAIR_TO_IUPAC.get((top_b, sec_b), bases[i])

    # Mott-style end trimming using `min_qual`
    good = [i for i, q in enumerate(quals) if q >= int(min_qual)]
    if good:
        seq = "".join(bases[good[0] : good[-1] + 1])
    else:
        seq = "".join(bases)
    comp = compartment or infer_genomic_compartment(path)
    return _finalize_alignment(path.stem, comp, {clean_sample_id(path.stem): seq}, path, "sanger_ab1")


def parse_sequence_file(path: Path, format_id: str, compartment: Optional[str] = None) -> List[ParsedAlignment]:
    """Dispatch any supported DNA sequence/chromatogram file into `ParsedAlignment` list."""
    if format_id == "fasta":
        return [parse_fasta_alignment(path, compartment)]
    if format_id == "phylip":
        return [parse_phylip_alignment(path, compartment)]
    if format_id == "nexus_alignment":
        return [parse_nexus_alignment(path, compartment)]
    if format_id in ("clustal", "stockholm"):
        return [parse_clustal_or_stockholm(path, format_id, compartment)]
    if format_id in ("genbank", "embl"):
        return parse_genbank_or_embl(path, compartment)
    if format_id == "sanger_ab1":
        return [parse_ab1_chromatogram(path, compartment=compartment)]
    return []


def _align_single_locus(aln: ParsedAlignment, trim_gap_frac: float) -> ParsedAlignment:
    if aln.is_aligned or len(aln.sequences) < 2:
        return aln
    mafft = resolve_bio_binary("mafft")
    aligned_seqs: Dict[str, str] = {}
    if mafft:
        with tempfile.TemporaryDirectory() as td:
            in_fa = Path(td) / "in.fa"
            in_fa.write_text("".join(f">{k}\n{v}\n" for k, v in aln.sequences.items()), encoding="utf-8")
            proc = subprocess.run([mafft, "--auto", "--quiet", "--thread", "1", str(in_fa)], capture_output=True, text=True, check=False)
            if proc.returncode == 0 and proc.stdout.strip().startswith(">"):
                cur: Optional[str] = None
                buf: List[str] = []
                for ln in proc.stdout.splitlines():
                    if ln.startswith(">"):
                        if cur is not None:
                            aligned_seqs[cur] = "".join(buf).upper()
                        cur, buf = ln[1:].split()[0], []
                    else:
                        buf.append(ln.strip())
                if cur is not None:
                    aligned_seqs[cur] = "".join(buf).upper()
    if not aligned_seqs:
        # Pure-Python pad fallback preserving identical length deterministically
        max_len = max(len(v) for v in aln.sequences.values())
        aligned_seqs = {k: v.ljust(max_len, "-") for k, v in aln.sequences.items()}

    # Trim columns exceeding `trim_gap_frac`
    names = list(aligned_seqs.keys())
    w = min(len(aligned_seqs[k]) for k in names)
    keep = [j for j in range(w) if (sum(1 for k in names if aligned_seqs[k][j] in ("-", "N", "?")) / float(len(names))) <= trim_gap_frac]
    if keep:
        aligned_seqs = {k: "".join(aligned_seqs[k][j] for j in keep) for k in names}
    return _finalize_alignment(aln.locus_id, aln.compartment, aligned_seqs, Path(aln.source_path or aln.locus_id), aln.source_format, aln.partitions)


def align_sequences_parallel(
    alignments: Sequence[ParsedAlignment],
    *,
    trim_gap_frac: float = 0.50,
    max_workers: Optional[int] = None,
    stage_dir: Optional[Path] = None,
) -> List[ParsedAlignment]:
    """Align unaligned sequence loci in parallel (`mafft` + deterministic pad fallback)."""
    if not alignments:
        return []
    n_w = min(resolve_max_workers(max_workers, cap=16), len(alignments))
    if n_w <= 1 or len(alignments) < 3:
        out = [_align_single_locus(a, trim_gap_frac) for a in alignments]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            out = list(pool.map(lambda a: _align_single_locus(a, trim_gap_frac), alignments))
    if stage_dir is not None:
        stage_dir.mkdir(parents=True, exist_ok=True)
        for a in out:
            if a.sequences:
                fa_txt = "".join(f">{k}\n{v}\n" for k, v in a.sequences.items())
                atomic_write_text(stage_dir / f"{a.locus_id}.aligned.fasta", fa_txt)
    return out


def extract_snps_from_alignments(
    alignments: Sequence[ParsedAlignment],
    *,
    compartments: Tuple[str, ...] = ("nuclear", "nrDNA_ITS", "plastid", "mitochondrial"),
) -> ParsedVariantMatrix:
    """Extract biallelic SNP dosages across aligned loci so sequences feed population-genetic analyses."""
    sel = [a for a in alignments if a.is_aligned and a.compartment in compartments and a.n_taxa >= 2]
    if not sel:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), has_invariant_sites=True, source_format="alignment_snps")
    sids = sorted({sid for a in sel for sid in a.sequences})
    sid_i = {s: i for i, s in enumerate(sids)}
    lids, contigs, positions = [], [], []
    cols: List[np.ndarray] = []
    for a in sel:
        for pos in range(a.seq_length):
            counts: Dict[str, int] = {}
            for sid, seq in a.sequences.items():
                pair = _IUPAC_PAIR.get(seq[pos]) if pos < len(seq) else None
                if pair:
                    counts[pair[0]] = counts.get(pair[0], 0) + 1
                    counts[pair[1]] = counts.get(pair[1], 0) + 1
            if len(counts) < 2:
                continue
            major = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
            col = np.full(len(sids), np.nan, dtype=np.float32)
            for sid, seq in a.sequences.items():
                pair = _IUPAC_PAIR.get(seq[pos]) if pos < len(seq) else None
                if pair:
                    col[sid_i[sid]] = np.float32(((1 if pair[0] != major else 0) + (1 if pair[1] != major else 0)) / 2.0)
            cols.append(col)
            lids.append(f"{a.locus_id}_{pos + 1}")
            contigs.append(a.locus_id)
            positions.append(pos + 1)
    dos = np.column_stack(cols).astype(np.float32) if cols else np.empty((len(sids), 0), dtype=np.float32)
    return ParsedVariantMatrix(
        sample_ids=sids, locus_ids=lids, dosage_mat=dos, contigs=contigs, positions=positions,
        marker_type="snp", has_read_depths=False, has_invariant_sites=True, source_format="alignment_snps",
    )
