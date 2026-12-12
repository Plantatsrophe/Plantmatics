"""Phylogenetic tree, microsatellite (SSR), AFLP/ISSR, ancestry Q, distance, and cytology adapters (`Plantmatics 2.0`)."""

from __future__ import annotations

from dataclasses import dataclass, field
import itertools
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id
from plantmatics.genomics.intake.adapters_variants import ParsedVariantMatrix
from plantmatics.genomics.intake.format_sniffer import infer_genomic_compartment


@dataclass
class ParsedTreeSet:
    """Validated Newick or NEXUS species/gene-tree collection."""

    tree_id: str
    compartment: str
    newick_strings: List[str]
    tip_labels: List[str]
    n_trees: int
    has_branch_lengths: bool
    has_support_values: bool
    source_path: str
    source_format: str = "newick_tree"


@dataclass
class ParsedMarkerDistance:
    """Precomputed or marker-derived pairwise distance matrix (`sample x sample`)."""

    sample_ids: List[str]
    distance_mat: np.ndarray
    metric: str
    source_path: str


def _extract_newick_tips(nwk: str) -> List[str]:
    clean = re.sub(r"\[[^\]]*\]", "", nwk)
    tips: List[str] = []
    for m in re.finditer(r"[(,]\s*('[^']+'|[^(),:;\s]+)", clean):
        tok = m.group(1).strip("'\"")
        if tok and not tok.replace(".", "", 1).isdigit():
            tips.append(clean_sample_id(tok))
    return list(dict.fromkeys(tips))


def parse_trees_file(path: Path, format_id: str = "newick_tree", compartment: Optional[str] = None) -> ParsedTreeSet:
    """Parse single or multi-tree Newick / NEXUS tree files (including NEXUS `TRANSLATE` blocks)."""
    txt = path.read_text(encoding="utf-8-sig", errors="replace")
    newicks: List[str] = []
    if format_id == "nexus_trees" or txt.lstrip().upper().startswith("#NEXUS"):
        trans: Dict[str, str] = {}
        tm = re.search(r"translate\s+(.*?);", txt, flags=re.I | re.S)
        if tm:
            for item in tm.group(1).split(","):
                parts = item.strip().split(None, 1)
                if len(parts) == 2:
                    trans[parts[0].strip()] = parts[1].strip().strip("'\"")
        for m in re.finditer(r"^\s*tree\s+[^=]+=\s*(?:\[[^\]]*\]\s*)?(\(.*?;)", txt, flags=re.I | re.M):
            nwk = m.group(1).strip()
            if trans:
                nwk = re.sub(
                    r"([(,])\s*(\d+)(?=[:),])",
                    lambda mm: f"{mm.group(1)}{trans.get(mm.group(2), mm.group(2))}",
                    nwk,
                )
            newicks.append(nwk)
    else:
        for ln in txt.splitlines():
            s = ln.strip()
            if s.startswith("(") and ");" in s:
                newicks.append(s)

    tips_all: List[str] = []
    seen_t: set = set()
    for nwk in newicks[:200]:
        for t in _extract_newick_tips(nwk):
            if t not in seen_t:
                seen_t.add(t)
                tips_all.append(t)
    sample_nwk = newicks[0] if newicks else ""
    has_bl = bool(re.search(r":\s*\d", sample_nwk))
    has_sup = bool(re.search(r"\)\s*\d+(?:\.\d+)?(?::|[,)])", sample_nwk))
    comp = compartment or infer_genomic_compartment(path)
    return ParsedTreeSet(
        tree_id=path.stem, compartment=comp, newick_strings=newicks, tip_labels=tips_all,
        n_trees=len(newicks), has_branch_lengths=has_bl, has_support_values=has_sup,
        source_path=str(path), source_format=("multi_gene_trees" if len(newicks) > 1 else format_id),
    )


def _bruvo_locus_dist(a_alleles: Sequence[float], b_alleles: Sequence[float], repeat_len: float) -> float:
    """Compute polyploid-safe Bruvo (2004) genetic distance at one microsatellite locus."""
    if not a_alleles or not b_alleles:
        return math.nan
    k = max(len(a_alleles), len(b_alleles))
    # Pad shorter allele vector with virtual alleles (`inf` -> max geometric distance 1.0)
    va = list(a_alleles) + [math.nan] * (k - len(a_alleles))
    vb = list(b_alleles) + [math.nan] * (k - len(b_alleles))
    rlen = max(1.0, float(repeat_len))

    def _pair_d(x: float, y: float) -> float:
        if not (math.isfinite(x) and math.isfinite(y)):
            return 1.0
        steps = abs(x - y) / rlen
        return 1.0 - (2.0 ** (-steps))

    if k <= 6:
        best = min(sum(_pair_d(va[i], perm[i]) for i in range(k)) / float(k) for perm in itertools.permutations(vb))
        return float(best)
    va_s = sorted(x for x in va if math.isfinite(x))
    vb_s = sorted(x for x in vb if math.isfinite(x))
    m_len = min(len(va_s), len(vb_s))
    tot = sum(_pair_d(va_s[i], vb_s[i]) for i in range(m_len)) + float(k - m_len)
    return tot / float(k)


def parse_ssr_table(
    path: Path,
    *,
    repeat_motif_len: float = 2.0,
) -> Tuple[ParsedVariantMatrix, ParsedMarkerDistance]:
    """Parse diploid/polyploid microsatellite (SSR) allele-size CSV/TSV into presence dosage + Bruvo distances."""
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    if df.empty or df.shape[1] < 2:
        empty_v = ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), marker_type="ssr", source_format="ssr_table")
        empty_d = ParsedMarkerDistance([], np.empty((0, 0), dtype=np.float64), "bruvo_ssr", str(path))
        return empty_v, empty_d

    sids = [clean_sample_id(v) for v in df[df.columns[0]].tolist()]
    cols = list(df.columns[1:])
    # Group multi-column locus aliases (e.g. Loc1_a1, Loc1_a2 or Loc1.1, Loc1.2)
    locus_groups: Dict[str, List[str]] = {}
    for c in cols:
        base = re.sub(r"(?:[._-](?:a|al|allele)?\d+)$", "", str(c).strip(), flags=re.I)
        locus_groups.setdefault(base or str(c), []).append(c)

    locus_names = list(locus_groups.keys())
    records = df.to_dict("records")
    sample_loci: List[List[List[float]]] = []
    max_pl = 2
    allele_vocab: Dict[str, List[float]] = {ln: [] for ln in locus_names}

    for rec in records:
        row_loci: List[List[float]] = []
        for ln in locus_names:
            vals: List[float] = []
            for col in locus_groups[ln]:
                raw = str(rec.get(col, "")).strip()
                if not raw or raw.lower() in ("na", "nan", ".", "-9", "0"):
                    continue
                for tok in re.split(r"[/|;, ]+", raw):
                    try:
                        fv = float(tok)
                        if fv > 0.0:
                            vals.append(fv)
                    except ValueError:
                        continue
            max_pl = max(max_pl, len(vals))
            for fv in vals:
                if fv not in allele_vocab[ln]:
                    allele_vocab[ln].append(fv)
            row_loci.append(vals)
        sample_loci.append(row_loci)

    # Encode allele-presence binary/proportional dosage columns for PCoA/Admixture compatibility
    enc_lids: List[str] = []
    enc_cols: List[np.ndarray] = []
    for j, ln in enumerate(locus_names):
        for av in sorted(allele_vocab[ln]):
            col_v = np.full(len(sids), np.nan, dtype=np.float32)
            for i in range(len(sids)):
                al = sample_loci[i][j]
                if al:
                    col_v[i] = np.float32(sum(1 for x in al if abs(x - av) < 1e-6) / float(len(al)))
            enc_lids.append(f"{ln}_{int(round(av))}")
            enc_cols.append(col_v)
    dos_mat = np.column_stack(enc_cols).astype(np.float32) if enc_cols else np.empty((len(sids), 0), dtype=np.float32)

    # Pairwise Bruvo distance matrix
    n = len(sids)
    dmat = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            ds = [_bruvo_locus_dist(sample_loci[i][L], sample_loci[j][L], repeat_motif_len) for L in range(len(locus_names))]
            fin = [d for d in ds if math.isfinite(d)]
            dij = float(sum(fin) / len(fin)) if fin else 0.5
            dmat[i, j] = dij
            dmat[j, i] = dij

    vm = ParsedVariantMatrix(
        sample_ids=sids, locus_ids=enc_lids, dosage_mat=dos_mat,
        contigs=[x.rsplit("_", 1)[0] for x in enc_lids], positions=[0] * len(enc_lids),
        marker_type="ssr", inferred_max_ploidy=max_pl, source_format="ssr_table",
    )
    return vm, ParsedMarkerDistance(sids, dmat, "bruvo_ssr", str(path))


def parse_aflp_binary_table(path: Path) -> Tuple[ParsedVariantMatrix, ParsedMarkerDistance]:
    """Parse dominant binary (`0`/`1`) AFLP/ISSR table into dosage + Jaccard genetic distance."""
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep)
    if df.empty or df.shape[1] < 2:
        return (
            ParsedVariantMatrix([], [], np.empty((0, 0), dtype=np.float32), marker_type="dominant_binary", source_format="aflp_binary"),
            ParsedMarkerDistance([], np.empty((0, 0), dtype=np.float64), "jaccard_aflp", str(path)),
        )
    sids = [clean_sample_id(v) for v in df[df.columns[0]].tolist()]
    lids = [str(c) for c in df.columns[1:]]
    mat = df[lids].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32, copy=True)
    mat[(mat < 0) | (mat > 1)] = np.nan
    n = len(sids)
    dmat = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            ok = np.isfinite(mat[i]) & np.isfinite(mat[j])
            if not np.any(ok):
                dij = 0.5
            else:
                a = mat[i, ok] > 0.5
                b = mat[j, ok] > 0.5
                union = int(np.sum(a | b))
                inter = int(np.sum(a & b))
                dij = 1.0 - (inter / float(union)) if union > 0 else 0.0
            dmat[i, j] = dij
            dmat[j, i] = dij
    vm = ParsedVariantMatrix(
        sample_ids=sids, locus_ids=lids, dosage_mat=mat,
        contigs=lids, positions=[0] * len(lids), marker_type="dominant_binary", source_format="aflp_binary",
    )
    return vm, ParsedMarkerDistance(sids, dmat, "jaccard_aflp", str(path))


def parse_precomputed_q_matrix(path: Path, sample_ids: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Parse ADMIXTURE `.Q` / fastSTRUCTURE `.meanQ` / CSV ancestry matrix cleanly."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if ln.strip()]
    if not lines:
        return pd.DataFrame()
    sep = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    rows_raw = [ln.split(sep) if sep else ln.split() for ln in lines]
    # Check if header row is non-numeric
    def _is_num(tok: str) -> bool:
        try:
            float(tok)
            return True
        except ValueError:
            return False

    has_hdr = not all(_is_num(t) for t in rows_raw[0][1:])
    body = rows_raw[1:] if has_hdr else rows_raw
    has_id_col = not _is_num(body[0][0]) if body else False
    sids: List[str] = []
    vals: List[List[float]] = []
    for idx, r in enumerate(body):
        sid = clean_sample_id(r[0]) if has_id_col else (clean_sample_id(sample_ids[idx]) if sample_ids and idx < len(sample_ids) else f"Sample_{idx + 1}")
        nums = [float(x) for x in (r[1:] if has_id_col else r) if _is_num(x)]
        if nums:
            sids.append(sid)
            vals.append(nums)
    if not vals:
        return pd.DataFrame()
    k = min(len(v) for v in vals)
    cols = [f"Ancestry_K{j + 1}" for j in range(k)]
    df = pd.DataFrame([v[:k] for v in vals], columns=cols)
    df.insert(0, "genetic_sample_id", sids)
    return df


def parse_distance_matrix(path: Path) -> ParsedMarkerDistance:
    """Parse CSV/TSV or PHYLIP square pairwise distance matrix."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if ln.strip()]
    if len(lines) >= 2 and lines[0].isdigit():
        n = int(lines[0])
        sids, rows = [], []
        for ln in lines[1 : 1 + n]:
            parts = ln.split()
            sids.append(clean_sample_id(parts[0]))
            rows.append([float(x) for x in parts[1 : 1 + n]])
        return ParsedMarkerDistance(sids, np.asarray(rows, dtype=np.float64), "precomputed_phylip", str(path))
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep)
    sids = [clean_sample_id(v) for v in df[df.columns[0]].tolist()]
    mat = df[df.columns[1:]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64, copy=True)
    return ParsedMarkerDistance(sids, mat, "precomputed_table", str(path))


def parse_cytology_table(path: Path) -> List[Dict[str, Any]]:
    """Parse chromosome count and flow-cytometry (`2n`, `x`, `ploidy`, `2C_pg`) CSV/TSV tables."""
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    if df.empty:
        return []
    col_map = {str(c).strip().lower(): c for c in df.columns}
    def _pick(*names: str) -> Optional[str]:
        for nm in names:
            if nm in col_map:
                return col_map[nm]
        return None

    c_sid = _pick("genetic_sample_id", "sample_id", "sample", "id", "catalognumber", "voucher")
    c_tax = _pick("species_standardized", "taxon", "species", "scientificname")
    c_pl = _pick("ploidy_level", "ploidy", "cytotype")
    c_2n = _pick("chromosome_number", "2n", "diploid_2n")
    c_2c = _pick("2c_pg", "c_value", "genome_size_pg", "cvalue_2c")

    out: List[Dict[str, Any]] = []
    for rec in df.to_dict("records"):
        sid = clean_sample_id(rec.get(c_sid, "")) if c_sid else ""
        tax = str(rec.get(c_tax, "")).strip() if c_tax else ""
        pl_raw = str(rec.get(c_pl, "")).strip() if c_pl else ""
        pl_m = re.search(r"(\d+)", pl_raw)
        ploidy = int(pl_m.group(1)) if pl_m else None
        n2_raw = str(rec.get(c_2n, "")).strip() if c_2n else ""
        c2_raw = str(rec.get(c_2c, "")).strip() if c_2c else ""
        if sid or tax:
            out.append({
                "genetic_sample_id": sid,
                "species_standardized": tax,
                "ploidy_level": ploidy,
                "chromosome_2n": n2_raw or None,
                "genome_size_2c_pg": float(c2_raw) if re.fullmatch(r"\d+(?:\.\d+)?", c2_raw) else None,
            })
    return out
