"""Universal variant/SNP matrix adapters into canonical polyploid-safe allele dosages (`Plantmatics 2.0`).

Supports VCF/BCF, PLINK (`.ped`/`.map` and binary `.bed`/`.bim`/`.fam`), STRUCTURE / fastSTRUCTURE,
GenePop, ipyrad `.usnps`, DArTseq (`1-row`/`2-row`/SilicoDArT), and precomputed dosage tables.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import gzip
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from plantmatics.core.runtime.io_utils import resolve_bio_binary
from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id
from plantmatics.genomics.ingest.step06_vcf_dosage_utils import _parse_dosage_table, _parse_vcf_with_depths

_IUPAC_DOSAGE: Dict[str, Tuple[str, str]] = {
    "A": ("A", "A"), "C": ("C", "C"), "G": ("G", "G"), "T": ("T", "T"),
    "R": ("A", "G"), "Y": ("C", "T"), "S": ("G", "C"), "W": ("A", "T"),
    "K": ("G", "T"), "M": ("A", "C"),
}


@dataclass
class ParsedVariantMatrix:
    """Canonical polyploid-safe variant matrix (`0..1` dosage + optional allele read depths)."""

    sample_ids: List[str]
    locus_ids: List[str]
    dosage_mat: np.ndarray
    ref_depth_mat: np.ndarray = field(default_factory=lambda: np.empty((0, 0), dtype=np.float32))
    alt_depth_mat: np.ndarray = field(default_factory=lambda: np.empty((0, 0), dtype=np.float32))
    contigs: List[str] = field(default_factory=list)
    positions: List[int] = field(default_factory=list)
    marker_type: str = "snp"
    has_read_depths: bool = False
    has_invariant_sites: bool = False
    inferred_max_ploidy: int = 2
    source_format: str = "vcf"


def _split_contig_pos(locus_ids: Sequence[str]) -> Tuple[List[str], List[int]]:
    contigs, positions = [], []
    for lid in locus_ids:
        m = re.match(r"^(.+?)[:_](\d+)(?:_\d+)?$", str(lid))
        if m:
            contigs.append(m.group(1))
            positions.append(int(m.group(2)))
        else:
            contigs.append(str(lid))
            positions.append(0)
    return contigs, positions


def parse_vcf_or_bcf(path: Path) -> ParsedVariantMatrix:
    """Parse `.vcf`, `.vcf.gz`, or `.bcf` (via `bcftools`) into `ParsedVariantMatrix`."""
    vcf_path = path
    tmp_dir_obj: Optional[tempfile.TemporaryDirectory] = None
    if path.suffix.lower() == ".bcf":
        bcftools = resolve_bio_binary("bcftools")
        if not bcftools:
            raise RuntimeError("Reading binary .bcf requires `bcftools` in PATH or bundled toolchain.")
        tmp_dir_obj = tempfile.TemporaryDirectory()
        vcf_path = Path(tmp_dir_obj.name) / f"{path.stem}.vcf"
        proc = subprocess.run([bcftools, "view", "-Ov", "-o", str(vcf_path), str(path)], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            tmp_dir_obj.cleanup()
            raise RuntimeError(f"bcftools failed decoding {path.name}: {proc.stderr.strip()}")
    try:
        sids, lids, dos, ref_m, alt_m = _parse_vcf_with_depths(vcf_path)
        has_inv = False
        max_pl = 2
        opener = gzip.open if vcf_path.name.lower().endswith(".gz") else open
        with opener(vcf_path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            checked = 0
            for ln in fh:
                if not ln or ln.startswith("#"):
                    continue
                parts = ln.split("\t")
                if len(parts) >= 10:
                    if parts[4].strip() in (".", "<NON_REF>"):
                        has_inv = True
                    gt = parts[9].split(":", 1)[0]
                    if "/" in gt or "|" in gt:
                        max_pl = max(max_pl, len(re.split(r"[/|]", gt)))
                    checked += 1
                    if checked >= 500:
                        break
        has_dp = bool(ref_m.size > 0 and np.any(np.isfinite(ref_m)) and np.any(np.isfinite(alt_m)))
        contigs, positions = _split_contig_pos(lids)
        return ParsedVariantMatrix(
            sample_ids=sids, locus_ids=lids, dosage_mat=dos,
            ref_depth_mat=ref_m, alt_depth_mat=alt_m,
            contigs=contigs, positions=positions, marker_type="snp",
            has_read_depths=has_dp, has_invariant_sites=has_inv,
            inferred_max_ploidy=max_pl, source_format=("bcf" if path.suffix.lower() == ".bcf" else "vcf"),
        )
    finally:
        if tmp_dir_obj is not None:
            tmp_dir_obj.cleanup()


def parse_plink_ped(ped_path: Path, map_path: Optional[Path] = None) -> ParsedVariantMatrix:
    """Parse PLINK `.ped` (+ optional companion `.map`) into normalized `0..1` dosage."""
    if map_path is None:
        cand = ped_path.with_suffix(".map")
        map_path = cand if cand.is_file() else None
    lids: List[str] = []
    contigs: List[str] = []
    positions: List[int] = []
    if map_path is not None and map_path.is_file():
        for ln in map_path.read_text(encoding="utf-8", errors="replace").splitlines():
            parts = ln.split()
            if len(parts) >= 4:
                contigs.append(parts[0])
                lids.append(parts[1])
                positions.append(int(parts[3]) if parts[3].isdigit() else 0)

    sids: List[str] = []
    allele_rows: List[List[Tuple[str, str]]] = []
    for ln in ped_path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = ln.split()
        if len(parts) < 8:
            continue
        sids.append(clean_sample_id(parts[1] if parts[1] != "0" else parts[0]))
        genos = parts[6:]
        n_loc = len(genos) // 2
        allele_rows.append([(genos[2 * j], genos[2 * j + 1]) for j in range(n_loc)])
    if not allele_rows:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), source_format="plink_ped")

    n_loci = len(allele_rows[0])
    if len(lids) != n_loci:
        lids = [f"snp_{j + 1}" for j in range(n_loci)]
        contigs, positions = ["1"] * n_loci, list(range(1, n_loci + 1))

    mat = np.full((len(sids), n_loci), np.nan, dtype=np.float32)
    for j in range(n_loci):
        counts: Dict[str, int] = {}
        for i in range(len(sids)):
            for a in allele_rows[i][j]:
                if a not in ("0", "N", ".", "-9"):
                    counts[a] = counts.get(a, 0) + 1
        if not counts:
            continue
        major = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
        for i in range(len(sids)):
            a1, a2 = allele_rows[i][j]
            if a1 in ("0", "N", ".", "-9") or a2 in ("0", "N", ".", "-9"):
                continue
            mat[i, j] = np.float32(((1 if a1 != major else 0) + (1 if a2 != major else 0)) / 2.0)

    return ParsedVariantMatrix(
        sample_ids=sids, locus_ids=lids, dosage_mat=mat,
        contigs=contigs, positions=positions, marker_type="snp", source_format="plink_ped",
    )


def parse_plink_bed(bed_path: Path) -> ParsedVariantMatrix:
    """Pure-Python PLINK binary `.bed` + `.bim` + `.fam` reader (SNP-major and sample-major)."""
    bim_path = bed_path.with_suffix(".bim")
    fam_path = bed_path.with_suffix(".fam")
    if not bim_path.is_file() or not fam_path.is_file():
        raise FileNotFoundError(f"PLINK .bed '{bed_path.name}' requires matching .bim and .fam files.")

    sids = [clean_sample_id(ln.split()[1]) for ln in fam_path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    lids, contigs, positions = [], [], []
    for ln in bim_path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = ln.split()
        if len(parts) >= 4:
            contigs.append(parts[0])
            lids.append(parts[1])
            positions.append(int(parts[3]) if parts[3].isdigit() else 0)

    raw = bed_path.read_bytes()
    if len(raw) < 3 or raw[:2] != b"\x6c\x1b":
        raise ValueError(f"Invalid PLINK .bed magic bytes in {bed_path.name}.")
    snp_major = raw[2] == 1
    payload = np.frombuffer(raw[3:], dtype=np.uint8)
    n_s, n_l = len(sids), len(lids)
    # PLINK 2-bit codes: 00 -> 0.0 (hom A1), 01 -> NaN, 10 -> 0.5 (het), 11 -> 1.0 (hom A2)
    lut = np.asarray([0.0, np.nan, 0.5, 1.0], dtype=np.float32)
    mat = np.full((n_s, n_l), np.nan, dtype=np.float32)

    if snp_major:
        bpr = (n_s + 3) // 4
        for j in range(n_l):
            chunk = payload[j * bpr : (j + 1) * bpr]
            codes = np.empty(bpr * 4, dtype=np.uint8)
            codes[0::4] = chunk & 3
            codes[1::4] = (chunk >> 2) & 3
            codes[2::4] = (chunk >> 4) & 3
            codes[3::4] = (chunk >> 6) & 3
            mat[:, j] = lut[codes[:n_s]]
    else:
        bpr = (n_l + 3) // 4
        for i in range(n_s):
            chunk = payload[i * bpr : (i + 1) * bpr]
            codes = np.empty(bpr * 4, dtype=np.uint8)
            codes[0::4] = chunk & 3
            codes[1::4] = (chunk >> 2) & 3
            codes[2::4] = (chunk >> 4) & 3
            codes[3::4] = (chunk >> 6) & 3
            mat[i, :] = lut[codes[:n_l]]

    return ParsedVariantMatrix(
        sample_ids=sids, locus_ids=lids, dosage_mat=mat,
        contigs=contigs, positions=positions, marker_type="snp", source_format="plink_bed",
    )


def parse_structure_file(path: Path) -> ParsedVariantMatrix:
    """Parse 1-line or multi-line (diploid/polyploid) STRUCTURE `.str`/`.stru` matrices."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if ln.strip()]
    if len(lines) < 2:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), source_format="structure")
    toks0 = lines[0].split()
    toks1 = lines[1].split()
    has_header = len(toks0) < len(toks1) or not all(t.lstrip("-").isdigit() for t in toks0[-min(4, len(toks0)):])
    data_lines = lines[1:] if has_header else lines
    rows = [ln.split() for ln in data_lines]
    n_cols = min(len(r) for r in rows)
    # Detect leading metadata columns (ID + optional PopFlag)
    n_meta = 1
    if len(rows) >= 2 and len(rows[0]) > 2:
        if has_header and len(toks0) == n_cols - 2:
            n_meta = 2
        elif not has_header and len(rows) >= 2 and rows[0][0] == rows[1][0] and rows[0][1] == rows[1][1]:
            n_meta = 2

    grouped: Dict[str, List[List[str]]] = {}
    order: List[str] = []
    for r in rows:
        sid = clean_sample_id(r[0])
        if sid not in grouped:
            grouped[sid] = []
            order.append(sid)
        grouped[sid].append(r[n_meta:n_cols])

    multi_row = max(len(v) for v in grouped.values()) >= 2
    n_data = n_cols - n_meta
    if multi_row:
        n_loci = n_data
        ploidy = max(len(v) for v in grouped.values())
        lids = toks0[:n_loci] if (has_header and len(toks0) >= n_loci) else [f"loc_{j + 1}" for j in range(n_loci)]
        per_sample_alleles = [
            [[grouped[sid][p][j] for p in range(len(grouped[sid]))] for j in range(n_loci)]
            for sid in order
        ]
    else:
        ploidy = 2
        n_loci = n_data // 2
        lids = toks0[:n_loci] if (has_header and len(toks0) >= n_loci) else [f"loc_{j + 1}" for j in range(n_loci)]
        per_sample_alleles = [
            [[grouped[sid][0][2 * j], grouped[sid][0][2 * j + 1]] for j in range(n_loci)]
            for sid in order
        ]

    mat = np.full((len(order), n_loci), np.nan, dtype=np.float32)
    for j in range(n_loci):
        counts: Dict[str, int] = {}
        for i in range(len(order)):
            for a in per_sample_alleles[i][j]:
                if a not in ("-9", "0", "NA", "."):
                    counts[a] = counts.get(a, 0) + 1
        if not counts:
            continue
        major = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
        for i in range(len(order)):
            valid = [a for a in per_sample_alleles[i][j] if a not in ("-9", "0", "NA", ".")]
            if valid:
                mat[i, j] = np.float32(sum(1 for a in valid if a != major) / float(len(valid)))

    return ParsedVariantMatrix(
        sample_ids=order, locus_ids=lids, dosage_mat=mat,
        contigs=lids, positions=[0] * n_loci, marker_type="snp",
        inferred_max_ploidy=ploidy, source_format="structure",
    )


def parse_genepop_file(path: Path) -> ParsedVariantMatrix:
    """Parse 2-digit or 3-digit GenePop `.gen` files into normalized `0..1` allele dosage."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if ln.strip()]
    if len(lines) < 3:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), source_format="genepop")
    lids: List[str] = []
    pop_start = 1
    for idx in range(1, len(lines)):
        if lines[idx].lower() == "pop":
            pop_start = idx
            break
        for tok in lines[idx].split(","):
            t = tok.strip()
            if t:
                lids.append(t)

    sids: List[str] = []
    raw_genos: List[List[Tuple[str, str]]] = []
    for ln in lines[pop_start + 1 :]:
        if ln.lower() == "pop" or "," not in ln:
            continue
        left, right = ln.split(",", 1)
        sid = clean_sample_id(left.strip())
        toks = right.strip().split()
        row_g: List[Tuple[str, str]] = []
        for tok in toks:
            if len(tok) in (4, 6) and tok.isdigit():
                h = len(tok) // 2
                row_g.append((tok[:h], tok[h:]))
            else:
                row_g.append(("00", "00"))
        if row_g:
            sids.append(sid)
            raw_genos.append(row_g)

    if not raw_genos:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), source_format="genepop")
    n_loci = min(len(r) for r in raw_genos)
    if len(lids) != n_loci:
        lids = [f"loc_{j + 1}" for j in range(n_loci)]
    mat = np.full((len(sids), n_loci), np.nan, dtype=np.float32)
    for j in range(n_loci):
        counts: Dict[str, int] = {}
        for i in range(len(sids)):
            for a in raw_genos[i][j]:
                if a not in ("00", "000"):
                    counts[a] = counts.get(a, 0) + 1
        if not counts:
            continue
        major = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
        for i in range(len(sids)):
            a1, a2 = raw_genos[i][j]
            if a1 in ("00", "000") or a2 in ("00", "000"):
                continue
            mat[i, j] = np.float32(((1 if a1 != major else 0) + (1 if a2 != major else 0)) / 2.0)

    return ParsedVariantMatrix(
        sample_ids=sids, locus_ids=lids, dosage_mat=mat,
        contigs=lids, positions=[0] * n_loci, marker_type="snp", source_format="genepop",
    )


def parse_dartseq_csv(path: Path) -> ParsedVariantMatrix:
    """Parse DArTseq 1-row, 2-row, or SilicoDArT CSV files cleanly into `0..1` dosage."""
    lines = path.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    hdr_idx = 0
    for idx, ln in enumerate(lines[:15]):
        low = ln.lower()
        if "alleleid" in low or "cloneid" in low:
            hdr_idx = idx
            break
    df = pd.read_csv(path, skiprows=hdr_idx, low_memory=False)
    if df.empty:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), source_format="dartseq_csv")

    meta_hints = {
        "alleleid", "cloneid", "clusterconsensussequence", "allelesequence", "trimmedsequence",
        "snp", "snpposition", "callrate", "oneratioRef", "oneratioref", "oneratiosnp",
        "freqhomref", "freqhomsnp", "freqhets", "picref", "picsnp", "avgpic",
        "avgcountref", "avgcountsnp", "reprate", "chrom", "chrompos",
    }
    meta_low = {m.lower() for m in meta_hints}
    sample_cols = [c for c in df.columns if str(c).strip().lower() not in meta_low and not str(c).startswith("Unnamed:")]
    id_col = next((c for c in df.columns if str(c).strip().lower() in ("alleleid", "cloneid")), df.columns[0])
    lids = [str(v) for v in df[id_col].tolist()]
    num = df[sample_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32, copy=True)
    num[num < 0] = np.nan
    # DArT 1-row uses 0=homRef, 1=homAlt, 2=het -> map 1->1.0, 2->0.5!
    fin = num[np.isfinite(num)]
    if fin.size > 0 and float(np.max(fin)) <= 2.0 + 1e-6 and np.any(np.isclose(fin, 2.0)):
        mapped = num.copy()
        mapped[np.isclose(num, 1.0)] = 1.0
        mapped[np.isclose(num, 2.0)] = 0.5
        dos = mapped.T
    else:
        dos = np.clip(num, 0.0, 1.0).T

    return ParsedVariantMatrix(
        sample_ids=[clean_sample_id(c) for c in sample_cols], locus_ids=lids, dosage_mat=dos.astype(np.float32),
        contigs=lids, positions=[0] * len(lids), marker_type="snp", source_format="dartseq_csv",
    )


def parse_ipyrad_usnps(path: Path) -> ParsedVariantMatrix:
    """Parse ipyrad PHYLIP-formatted `.usnps`/`.snps` IUPAC SNP matrix into `0..1` dosage."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if ln.strip()]
    if len(lines) < 2:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), source_format="ipyrad_usnps")
    sids: List[str] = []
    seqs: List[str] = []
    for ln in lines[1:]:
        parts = ln.split()
        if len(parts) >= 2:
            sids.append(clean_sample_id(parts[0]))
            seqs.append(parts[1].upper())
    if not seqs:
        return ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), source_format="ipyrad_usnps")
    n_sites = min(len(s) for s in seqs)
    mat = np.full((len(sids), n_sites), np.nan, dtype=np.float32)
    for j in range(n_sites):
        counts: Dict[str, int] = {}
        for i in range(len(sids)):
            pair = _IUPAC_DOSAGE.get(seqs[i][j])
            if pair:
                counts[pair[0]] = counts.get(pair[0], 0) + 1
                counts[pair[1]] = counts.get(pair[1], 0) + 1
        if not counts:
            continue
        major = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
        for i in range(len(sids)):
            pair = _IUPAC_DOSAGE.get(seqs[i][j])
            if pair:
                mat[i, j] = np.float32(((1 if pair[0] != major else 0) + (1 if pair[1] != major else 0)) / 2.0)
    lids = [f"usnp_{j + 1}" for j in range(n_sites)]
    return ParsedVariantMatrix(
        sample_ids=sids, locus_ids=lids, dosage_mat=mat,
        contigs=lids, positions=list(range(1, n_sites + 1)), marker_type="snp", source_format="ipyrad_usnps",
    )


def parse_variant_file(path: Path, format_id: str) -> ParsedVariantMatrix:
    """Dispatch any supported variant/SNP matrix format into `ParsedVariantMatrix`."""
    if format_id in ("vcf", "bcf"):
        return parse_vcf_or_bcf(path)
    if format_id == "plink_ped":
        return parse_plink_ped(path)
    if format_id == "plink_bed":
        return parse_plink_bed(path)
    if format_id == "structure":
        return parse_structure_file(path)
    if format_id == "genepop":
        return parse_genepop_file(path)
    if format_id == "dartseq_csv":
        return parse_dartseq_csv(path)
    if format_id == "ipyrad_usnps":
        return parse_ipyrad_usnps(path)
    sids, lids, mat = _parse_dosage_table(path)
    contigs, positions = _split_contig_pos(lids)
    return ParsedVariantMatrix(
        sample_ids=sids, locus_ids=lids, dosage_mat=mat,
        contigs=contigs, positions=positions, marker_type="snp", source_format="dosage_table",
    )
