#!/usr/bin/env python3
"""
Module: plantmatics/genomics/ingest/step06_vcf_dosage_utils.py
Project: Plantmatics - Packera Species Delimitation & Morphometrics Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
  VCF genotype/read-depth extraction, precomputed dosage-table parsing,
  companion VCF-to-dosage depth matrix alignment, and organellar FASTA/CSV readers.
"""

from __future__ import annotations

import gzip, math, os, pickle, re
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id


def _gt_allele_ploidy(gt_token: str) -> Optional[int]:
    """Infer allele ploidy from a VCF GT string (`>= 2`); return `None` for missing/ambiguous `./.`."""
    if not gt_token or gt_token == ".":
        return None
    alleles = [a for a in re.split(r"[/|]", gt_token) if a != ""]
    if not alleles or not all(a == "." or a.isdigit() for a in alleles):
        return None
    if all(a == "." for a in alleles):
        return len(alleles) if len(alleles) > 2 else None
    return max(2, len(alleles))


def _vcf_ds_ploidy_ceiling(val: float) -> float:
    if val <= 2.0 + 1e-6:
        return 2.0
    if val <= 4.0 + 1e-6:
        return 4.0
    if val <= 6.0 + 1e-6:
        return 6.0
    return float(int(math.ceil(val)))


def _gt_to_dosage(gt_token: str) -> float:
    """Convert diploid or polyploid GT (`0/0`, `0/1`, `1/1`, `0/0/1/1`, `1|0`) to 0..1 dosage."""
    if not gt_token or "." in gt_token:
        return np.nan
    alleles = re.split(r"[/|]", gt_token)
    if not alleles:
        return np.nan
    try:
        vals = [int(a) for a in alleles]
    except ValueError:
        return np.nan
    return float(sum(1 for a in vals if a > 0)) / float(len(vals)) if vals else np.nan


def _safe_nonneg_int(tok: str) -> Optional[int]:
    if not tok or tok in (".", "./.", ".|."):
        return None
    if tok.isdigit():
        return int(tok)
    try:
        v = int(float(tok))
        return v if v >= 0 else None
    except ValueError:
        return None


def _extract_cell_depths(fields: Sequence[str], fmt_idx: Mapping[str, int], gt_dosage: float) -> Tuple[float, float]:
    """Extract `(n_ref, n_alt)` supporting FreeBayes RO/AO, GATK `ref,alt` AD, and BBMap single-int AD."""
    n_f = len(fields)
    ro_i, ao_i = fmt_idx.get("RO", -1), fmt_idx.get("AO", -1)
    if 0 <= ro_i < n_f and 0 <= ao_i < n_f:
        ro_v = _safe_nonneg_int(fields[ro_i])
        if ro_v is not None:
            ao_s = fields[ao_i]
            if ao_s.isdigit():
                return float(ro_v), float(int(ao_s))
            ao_clean = [x for t in ao_s.split(",") if (x := _safe_nonneg_int(t)) is not None]
            if ao_clean:
                return float(ro_v), float(sum(ao_clean))

    ad_i, dp_i = fmt_idx.get("AD", -1), fmt_idx.get("DP", -1)
    dp_v = _safe_nonneg_int(fields[dp_i]) if (0 <= dp_i < n_f) else None
    if 0 <= ad_i < n_f and (ad_tok := fields[ad_i].strip()) and ad_tok != ".":
        if "," in ad_tok:
            p0, rest = ad_tok.split(",", 1)
            if p0.isdigit() and rest.isdigit():
                return float(int(p0)), float(int(rest))
            ad_parts = [_safe_nonneg_int(t) for t in ad_tok.split(",")]
            if ad_parts[0] is not None and any(x is not None for x in ad_parts[1:]):
                return float(ad_parts[0]), float(sum(x for x in ad_parts[1:] if x is not None))
        elif (n_alt_i := _safe_nonneg_int(ad_tok)) is not None:
            # BBMap v38.69 records a single integer in AD equal to alt allele read count
            return (float(max(0, dp_v - n_alt_i)) if dp_v is not None else 0.0), float(n_alt_i)

    if dp_v is not None and dp_v > 0 and np.isfinite(gt_dosage):
        n_alt_f = float(round(dp_v * float(gt_dosage)))
        return float(max(0.0, float(dp_v) - n_alt_f)), n_alt_f
    return np.nan, np.nan


def _parse_vcf_with_depths(vcf_path: Path) -> Tuple[List[str], List[str], np.ndarray, np.ndarray, np.ndarray]:
    """Stream VCF / `.vcf.gz` into `(sample_ids, locus_ids, dosage_mat, ref_depth_mat, alt_depth_mat)`."""
    opener = gzip.open if vcf_path.name.lower().endswith(".gz") else open
    sample_ids: List[str] = []
    locus_ids: List[str] = []
    rows_loci: List[np.ndarray] = []
    rows_ref: List[np.ndarray] = []
    rows_alt: List[np.ndarray] = []
    sample_ds_max: List[float] = []
    raw_ds_no_gt: List[Tuple[int, int, float]] = []
    gt_cache: Dict[str, Tuple[float, Optional[int]]] = {}
    fmt_cache: Dict[str, Tuple[Dict[str, int], int, int]] = {}

    with opener(vcf_path, "rt", encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                sample_ids = [clean_sample_id(s) for s in line.rstrip("\r\n").split("\t")[9:]]
                sample_ds_max = [0.0] * len(sample_ids)
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 10 or not sample_ids:
                continue
            chrom, pos, vid = parts[0], parts[1], parts[2]
            locus_id = vid if (vid and vid != ".") else f"{chrom}_{pos}"
            if locus_ids and locus_id == locus_ids[-1]:
                locus_id = f"{chrom}_{pos}_{len(locus_ids)}"
            fmt_raw = parts[8] if len(parts) > 8 else "GT"
            if (fmt_hit := fmt_cache.get(fmt_raw)) is None:
                f_idx = {tag: i for i, tag in enumerate(fmt_raw.split(":"))}
                fmt_hit = (f_idx, f_idx.get("GT", -1), f_idx.get("DS", -1))
                fmt_cache[fmt_raw] = fmt_hit
            fmt_idx, gt_idx, dos_idx = fmt_hit
            pf_idx, ft_idx = fmt_idx.get("PF", -1), fmt_idx.get("FT", -1)

            vec = np.full(len(sample_ids), np.nan, dtype=np.float32)
            rvec = np.full(len(sample_ids), np.nan, dtype=np.float32)
            avec = np.full(len(sample_ids), np.nan, dtype=np.float32)
            loc_row_idx = len(rows_loci)
            for idx, cell in enumerate(parts[9 : 9 + len(sample_ids)]):
                fields = cell.split(":")
                if (0 <= pf_idx < len(fields) and fields[pf_idx].strip().upper() == "FAIL") or (
                    0 <= ft_idx < len(fields) and fields[ft_idx].strip().upper() not in ("", ".", "PASS")
                ):
                    continue
                gt_tok = fields[gt_idx] if 0 <= gt_idx < len(fields) else "."
                if (gt_parsed := gt_cache.get(gt_tok)) is None:
                    gt_parsed = (_gt_to_dosage(gt_tok), _gt_allele_ploidy(gt_tok))
                    gt_cache[gt_tok] = gt_parsed
                gt_d, gt_ploidy = gt_parsed
                if 0 <= dos_idx < len(fields) and fields[dos_idx] not in ("", "."):
                    try:
                        dv = float(fields[dos_idx])
                        if not math.isfinite(dv) or dv < 0.0:
                            vec[idx] = np.float32(gt_d)
                        elif dv > 1.0:
                            denom = float(gt_ploidy) if (gt_ploidy is not None and dv <= float(gt_ploidy) + 1e-6) else _vcf_ds_ploidy_ceiling(dv)
                            vec[idx] = np.float32(min(1.0, max(0.0, dv / denom)))
                        elif gt_ploidy is not None and gt_ploidy >= 2 and np.isfinite(gt_d) and abs((dv / float(gt_ploidy)) - gt_d) + 0.05 < abs(dv - gt_d):
                            vec[idx] = np.float32(min(1.0, max(0.0, dv / float(gt_ploidy))))
                        else:
                            vec[idx] = np.float32(min(1.0, max(0.0, dv)))
                        if gt_ploidy is None and math.isfinite(dv) and dv >= 0.0:
                            raw_ds_no_gt.append((loc_row_idx, idx, dv))
                            if dv > sample_ds_max[idx]:
                                sample_ds_max[idx] = dv
                    except ValueError:
                        vec[idx] = np.float32(gt_d)
                else:
                    vec[idx] = np.float32(gt_d)
                if np.isfinite(vec[idx]):
                    nr, na = _extract_cell_depths(fields, fmt_idx, float(vec[idx]))
                    rvec[idx], avec[idx] = np.float32(nr), np.float32(na)
            locus_ids.append(locus_id)
            rows_loci.append(vec); rows_ref.append(rvec); rows_alt.append(avec)

    for loc_i, s_i, dv in raw_ds_no_gt:
        if sample_ds_max[s_i] > 1.0 + 1e-6:
            denom = _vcf_ds_ploidy_ceiling(sample_ds_max[s_i])
            rows_loci[loc_i][s_i] = np.float32(min(1.0, max(0.0, dv / denom)))

    if not sample_ids or not rows_loci:
        empty = np.empty((len(sample_ids), 0), dtype=np.float32)
        return sample_ids, [], empty, empty.copy(), empty.copy()
    return (
        sample_ids, locus_ids,
        np.vstack(rows_loci).T.astype(np.float32),
        np.vstack(rows_ref).T.astype(np.float32),
        np.vstack(rows_alt).T.astype(np.float32),
    )


def _parse_dosage_table(dosage_path: Path) -> Tuple[List[str], List[str], np.ndarray]:
    sep = "\t" if dosage_path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(dosage_path, sep=sep)
    if df.empty or df.shape[1] < 2:
        return [], [], np.empty((0, 0), dtype=np.float32)
    sample_ids = [clean_sample_id(s) for s in df[df.columns[0]].tolist()]
    locus_cols = [str(c) for c in df.columns[1:]]
    mat = df[locus_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32, copy=True)
    for i in range(mat.shape[0]):
        row = mat[i, :]
        fin = row[np.isfinite(row)]
        if fin.size == 0:
            continue
        rmax = float(np.max(fin))
        if rmax > 1.0 + 1e-6:
            ceil_p = 2.0 if rmax <= 2.0 + 1e-6 else (3.0 if rmax <= 3.0 + 1e-6 else (4.0 if rmax <= 4.0 + 1e-6 else (6.0 if rmax <= 6.0 + 1e-6 else rmax)))
            mat[i, :] = np.clip(row / np.float32(ceil_p), np.float32(0.0), np.float32(1.0))
    return sample_ids, locus_cols, mat


def align_vcf_depths_to_dosage_grid(
    d_sids: Sequence[str], d_loci: Sequence[str],
    vcf_sids: Sequence[str], vcf_loci: Sequence[str],
    vcf_ref: np.ndarray, vcf_alt: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Align parsed companion VCF read depths onto precomputed dosage `(d_sids, d_loci)` coordinates."""
    empty = np.empty((0, 0), dtype=np.float32)
    if vcf_ref.size == 0 or vcf_alt.size == 0 or not d_sids or not d_loci:
        return empty, empty.copy()
    s_map = {s: i for i, s in enumerate(vcf_sids)}
    l_map = {l: j for j, l in enumerate(vcf_loci)}
    row_pairs = [(di, s_map[s]) for di, s in enumerate(d_sids) if s in s_map]
    col_pairs = [(dj, l_map[l]) for dj, l in enumerate(d_loci) if l in l_map]
    if not row_pairs or not col_pairs:
        return empty, empty.copy()
    d_ri = np.asarray([p[0] for p in row_pairs], dtype=np.intp)
    v_ri = np.asarray([p[1] for p in row_pairs], dtype=np.intp)
    d_cj = np.asarray([p[0] for p in col_pairs], dtype=np.intp)
    v_cj = np.asarray([p[1] for p in col_pairs], dtype=np.intp)
    out_ref = np.full((len(d_sids), len(d_loci)), np.nan, dtype=np.float32)
    out_alt = np.full((len(d_sids), len(d_loci)), np.nan, dtype=np.float32)
    out_ref[np.ix_(d_ri, d_cj)] = vcf_ref[np.ix_(v_ri, v_cj)]
    out_alt[np.ix_(d_ri, d_cj)] = vcf_alt[np.ix_(v_ri, v_cj)]
    return out_ref, out_alt


def _read_fasta_headers_seqs(path: Path) -> List[Tuple[str, str]]:
    entries: List[Tuple[str, str]] = []
    cur_h: Optional[str] = None
    buf: List[str] = []
    with open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not (s := line.strip()):
                continue
            if s.startswith(">"):
                if cur_h is not None: entries.append((cur_h, "".join(buf).upper()))
                cur_h, buf = s[1:].split()[0], []
            else:
                buf.append(s)
    if cur_h is not None:
        entries.append((cur_h, "".join(buf).upper()))
    return entries


def _load_organellar_metadata(organellar_files: Sequence[Path]) -> Dict[str, Dict[str, Any]]:
    """Read staged cytonuclear table and skimmed plastid/ITS consensus FASTAs."""
    meta: Dict[str, Dict[str, Any]] = {}
    for p in organellar_files:
        low = p.name.lower()
        if low.startswith("cytonuclear_discordance") and low.endswith((".csv", ".tsv")):
            try:
                df = pd.read_csv(p, sep=("\t" if low.endswith(".tsv") else ","), dtype=str, keep_default_na=False)
            except Exception:
                continue
            for row in df.to_dict("records"):
                if not (sid := clean_sample_id(row.get("genetic_sample_id", ""))):
                    continue
                rec = meta.setdefault(sid, {})
                for org_col in ("plastid_clade", "its_ribotype", "public_plastome_match", "public_its_match", "waxy_lineage_match"):
                    if row.get(org_col): rec[org_col] = str(row[org_col]).strip()
                disc = str(row.get("cytonuclear_discordant", "")).strip().lower()
                if disc in ("1", "true", "yes"): rec["cytonuclear_discordant"] = 1
                elif disc in ("0", "false", "no"): rec["cytonuclear_discordant"] = 0
        elif low.endswith((".fasta", ".fa", ".fas")):
            target_col = "plastid_clade" if "plastid" in low else ("its_ribotype" if "its" in low else None)
            if not target_col: continue
            seq_map: Dict[str, str] = {}
            for hdr, seq in _read_fasta_headers_seqs(p):
                sid = clean_sample_id(hdr.split("|")[0])
                clade_tag = next((v.strip() for tok in hdr.split("|")[1:] if "=" in tok and (k := tok.split("=", 1)[0].lower()) in ("clade", "ribotype", target_col) and (v := tok.split("=", 1)[1])), None)
                if sid:
                    rec = meta.setdefault(sid, {})
                    if not rec.get(target_col):
                        if clade_tag:
                            rec[target_col] = clade_tag
                        else:
                            if seq not in seq_map:
                                seq_map[seq] = f"{'cp' if target_col == 'plastid_clade' else 'ITS'}_H{len(seq_map) + 1}"
                            rec[target_col] = seq_map[seq]
    return meta


def load_genomic_vcf_cache_bundle(cache_p: Path) -> Optional[Dict[str, Any]]:
    """Load cached Step 06 genomic ingestion bundle (fast float32 `.npz` dosage sidecar + metadata)."""
    if not cache_p.is_file():
        return None
    try:
        npz_p = cache_p.with_suffix(".npz")
        with cache_p.open("rb") as fh:
            c_obj = pickle.load(fh)
        if c_obj.get("dos_npz") and npz_p.is_file():
            with np.load(npz_p, allow_pickle=False) as zf:
                dos_df = pd.DataFrame(zf["mat"].astype(np.float32, copy=False), columns=list(c_obj["dos_cols"]))
                dos_df.insert(0, "genetic_sample_id", list(c_obj["dos_ids"]))
        else:
            dos_df = c_obj["dos_df"]
        return {
            "records": [dict(r) for r in c_obj["records"]],
            "dos_df": dos_df,
            "hd_df": c_obj["hd_df"],
            "weights_df": c_obj["weights_df"],
            "n_loci_raw": int(c_obj["n_loci_raw"]),
            "n_loci_retained": int(c_obj["n_loci_retained"]),
        }
    except Exception:
        return None


def save_genomic_vcf_cache_bundle(
    cache_p: Path,
    *,
    records: List[Dict[str, Any]],
    dos_df: Optional[pd.DataFrame],
    hd_df: Optional[pd.DataFrame],
    weights_df: Optional[pd.DataFrame],
    n_loci_raw: int,
    n_loci_retained: int,
) -> None:
    """Persist Step 06 genomic bundle atomically using binary float32 `.npz` matrix storage."""
    try:
        cache_p.parent.mkdir(parents=True, exist_ok=True)
        use_npz = dos_df is not None and not dos_df.empty and "genetic_sample_id" in dos_df.columns
        dos_payload: Dict[str, Any] = {"dos_df": None if use_npz else dos_df, "dos_npz": use_npz}
        if use_npz and dos_df is not None:
            npz_p = cache_p.with_suffix(".npz")
            tmp_npz = cache_p.with_name(f"{cache_p.stem}.{os.getpid()}.tmp.npz")
            np.savez(tmp_npz, mat=dos_df.iloc[:, 1:].to_numpy(dtype=np.float32))
            os.replace(tmp_npz, npz_p)
            dos_payload["dos_ids"] = dos_df["genetic_sample_id"].tolist()
            dos_payload["dos_cols"] = list(dos_df.columns[1:])
        tmp_cp = cache_p.with_name(f"{cache_p.name}.{os.getpid()}.tmp")
        with tmp_cp.open("wb") as fh:
            pickle.dump(
                {
                    "records": records, "hd_df": hd_df, "weights_df": weights_df,
                    "n_loci_raw": n_loci_raw, "n_loci_retained": n_loci_retained, **dos_payload,
                },
                fh,
            )
        os.replace(tmp_cp, cache_p)
    except Exception:
        pass

