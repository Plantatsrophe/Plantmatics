#!/usr/bin/env python3
"""
Module: plantmatics/genomics/coalescent/step06_contig_split_gdi.py
Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)

Description:
  Non-circular Dual-Stream coalescent genealogical divergence index (gdi)
  engine for Step 06 intraspecific phylogenomics:
    1. Stream B (Exploratory): 2-fold deterministic odd/even contig-block split
       cross-fitting (discover K-medoids PAM partitions on half A, evaluate
       reciprocal gdi on held-out half B, repeat swapped, require cross-half
       Hubert-Arabie ARI >= 0.60, else abstain as
       `Undetermined_Unstable_Contig_Split`).
    2. Stream A (Confirmatory): Full-locus reciprocal gdi on non-genomic
       external voucher-intrinsic hypotheses (`biological_allopatry`,
       `cytotype_c1_c2`, `heterotypic_basionym`, `stage6_cross_modal_lineage`).
"""

from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import itertools, math
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple
import numpy as np, pandas as pd

from plantmatics.genomics.coalescent.step06_bidirectional_gdi_utils import (
    build_undetermined_gdi_records,
    classify_budding_aware_gdi,
)
from plantmatics.genomics.coalescent.step06_coalescent_models import _blas_thread_ctx, _resolve_max_workers

try:
    from scipy.optimize import linear_sum_assignment as _scipy_lsa
except Exception:
    _scipy_lsa = None

_STREAM_A_PRIORITY: Dict[str, int] = {
    "stage6_cross_modal_lineage": 1,
    "biological_allopatry": 2,
    "cytotype_c1_c2": 3,
    "heterotypic_basionym": 4,
}


def _comb2(x: np.ndarray) -> np.ndarray:
    xv = np.asarray(x, dtype=np.float64)
    return 0.5 * xv * (xv - 1.0)


def _adjusted_rand_index(lbl_a: Sequence[int], lbl_b: Sequence[int]) -> float:
    """Exact Hubert & Arabie (1985) Adjusted Rand Index without sklearn dependency."""
    a = np.asarray(lbl_a, dtype=np.int64)
    b = np.asarray(lbl_b, dtype=np.int64)
    n = int(a.size)
    if n < 2 or a.size != b.size:
        return 0.0
    ua, ia = np.unique(a, return_inverse=True)
    ub, ib = np.unique(b, return_inverse=True)
    if ua.size == 1 and ub.size == 1:
        return 1.0
    if ua.size == 1 or ub.size == 1:
        return 0.0
    cont = np.zeros((ua.size, ub.size), dtype=np.float64)
    np.add.at(cont, (ia, ib), 1.0)
    sum_comb_c = float(np.sum(_comb2(cont)))
    sum_comb_a = float(np.sum(_comb2(np.sum(cont, axis=1))))
    sum_comb_b = float(np.sum(_comb2(np.sum(cont, axis=0))))
    tot_pairs = 0.5 * n * (n - 1.0)
    expected = (sum_comb_a * sum_comb_b) / max(1.0, tot_pairs)
    max_idx = 0.5 * (sum_comb_a + sum_comb_b)
    denom = max_idx - expected
    if abs(denom) <= 1e-12:
        return 1.0 if abs(sum_comb_c - expected) <= 1e-12 else 0.0
    return float(max(-1.0, min(1.0, (sum_comb_c - expected) / denom)))


def _canonicalize_int_labels(raw: Sequence[int]) -> np.ndarray:
    """Relabel cluster IDs deterministically by first occurrence order `0..k-1`."""
    mapping: Dict[int, int] = {}
    out = np.empty(len(raw), dtype=np.int64)
    for i, v in enumerate(raw):
        iv = int(v)
        if iv not in mapping:
            mapping[iv] = len(mapping)
        out[i] = mapping[iv]
    return out


def _pam_deterministic(dist_mat: np.ndarray, k: int, min_cluster_size: int = 2) -> np.ndarray:
    """Deterministic K-medoids (exact search for C(n,k)<=2500, else BUILD+SWAP)."""
    d = np.asarray(dist_mat, dtype=np.float64)
    n = int(d.shape[0])
    k_eff = max(1, min(int(k), n))
    if k_eff <= 1 or n <= 1:
        return np.zeros(n, dtype=np.int64)
    d = np.where(np.isfinite(d), d, float(np.nanmedian(d[np.isfinite(d)])) if np.any(np.isfinite(d)) else 1.0)
    d = 0.5 * (d + d.T)
    np.fill_diagonal(d, 0.0)

    def _assign(meds: Tuple[int, ...]) -> Tuple[np.ndarray, float, int]:
        sub = d[:, meds]
        lbl = np.argmin(sub, axis=1)
        cost = float(np.sum(sub[np.arange(n), lbl]))
        counts = np.bincount(lbl, minlength=len(meds))
        return lbl, cost, int(np.min(counts)) if counts.size > 0 else 0

    if math.comb(n, k_eff) <= 2500:
        best_valid: Optional[Tuple[float, Tuple[int, ...], np.ndarray]] = None
        best_any: Optional[Tuple[float, Tuple[int, ...], np.ndarray]] = None
        for meds in itertools.combinations(range(n), k_eff):
            lbl, cost, min_sz = _assign(meds)
            cand = (cost, meds, lbl)
            if best_any is None or (cand[0] < best_any[0] - 1e-12):
                best_any = cand
            if min_sz >= min_cluster_size and (best_valid is None or cand[0] < best_valid[0] - 1e-12):
                best_valid = cand
        chosen = best_valid if best_valid is not None else best_any
        return _canonicalize_int_labels(chosen[2]) if chosen is not None else np.zeros(n, dtype=np.int64)

    # Deterministic BUILD + SWAP PAM (Kaufman & Rousseeuw 1990)
    meds_l = [int(np.argmin(np.sum(d, axis=1)))]
    while len(meds_l) < k_eff:
        cur_min = np.min(d[:, meds_l], axis=1)
        gains = [float(np.sum(np.maximum(0.0, cur_min - d[:, c]))) if c not in meds_l else -1.0 for c in range(n)]
        meds_l.append(int(np.argmax(gains)))
    meds_t = tuple(sorted(meds_l))
    best_lbl, best_cost, _ = _assign(meds_t)
    for _ in range(30):
        improved = False
        for pos in range(k_eff):
            for cand_m in range(n):
                if cand_m in meds_t:
                    continue
                trial = tuple(sorted(meds_t[:pos] + (cand_m,) + meds_t[pos + 1 :]))
                t_lbl, t_cost, t_min = _assign(trial)
                if t_cost < best_cost - 1e-10 and (t_min >= min_cluster_size or n < k_eff * min_cluster_size):
                    meds_t, best_lbl, best_cost, improved = trial, t_lbl, t_cost, True
        if not improved:
            break
    return _canonicalize_int_labels(best_lbl)


def _hungarian_align_to_names(cand_int: np.ndarray, ref_names: Sequence[str]) -> Tuple[List[str], Dict[int, str]]:
    """Align integer cluster IDs onto reference cluster names via maximum overlap."""
    u_int = sorted(set(int(x) for x in cand_int))
    u_ref = sorted(set(str(x) for x in ref_names))
    n_r, n_c = len(u_int), len(u_ref)
    if n_r == 0 or n_c == 0:
        return [f"Geno_Cluster_{int(x) + 1}" for x in cand_int], {int(x): f"Geno_Cluster_{int(x) + 1}" for x in u_int}
    cont = np.zeros((n_r, n_c), dtype=np.float64)
    i_map = {v: i for i, v in enumerate(u_int)}
    r_map = {v: j for j, v in enumerate(u_ref)}
    for ci, rn in zip(cand_int, ref_names):
        cont[i_map[int(ci)], r_map[str(rn)]] += 1.0
    if _scipy_lsa is not None:
        rows, cols = _scipy_lsa(-cont)
        id_to_name = {u_int[r]: u_ref[c] for r, c in zip(rows, cols)}
    else:
        id_to_name = {}
        used_c = set()
        for r in range(n_r):
            order_c = np.argsort(-cont[r])
            pick = next((int(c) for c in order_c if int(c) not in used_c), int(order_c[0]))
            used_c.add(pick)
            id_to_name[u_int[r]] = u_ref[pick]
    for v in u_int:
        id_to_name.setdefault(v, f"Geno_Cluster_{v + 1}")
    return [id_to_name[int(x)] for x in cand_int], id_to_name


def _slice_shared_ctx(shared_ctx: Optional[Dict[str, Any]], blk_idx: np.ndarray) -> Optional[Dict[str, Any]]:
    if not shared_ctx:
        return None
    out = dict(shared_ctx)
    if out.get("mode") == "alignment" and "block_slices" in out:
        out["block_slices"] = [out["block_slices"][int(i)] for i in blk_idx]
    elif out.get("mode") == "dosage" and "blk_cols" in out:
        out["blk_cols"] = [out["blk_cols"][int(i)] for i in blk_idx]
    return out


def _half_distance_matrix(diff_blk: np.ndarray, call_blk: np.ndarray, blk_idx: np.ndarray, focal_idx: Sequence[int]) -> np.ndarray:
    ix = np.ix_(focal_idx, focal_idx)
    num = np.sum(diff_blk[blk_idx][:, ix[0], ix[1]], axis=0)
    den = np.sum(call_blk[blk_idx][:, ix[0], ix[1]], axis=0)
    d = np.where(den > 0.0, num / np.maximum(1e-12, den), np.nan)
    d = 0.5 * (d + d.T)
    np.fill_diagonal(d, 0.0)
    return d


def compute_contig_split_oof_gdi(
    sample_ids: Sequence[str], taxa_labels: Sequence[str], cluster_map: Mapping[str, str],
    focal_taxon: str, diff_blk: np.ndarray, call_blk: np.ndarray, within_het: np.ndarray,
    within_call: np.ndarray, eval_gdi_fn: Callable[..., Tuple[pd.DataFrame, pd.DataFrame]],
    *, n_boot: int = 250, seed: int = 202611, substitution_model: str = "JC69",
    shared_ctx: Optional[Dict[str, Any]] = None, ari_threshold: float = 0.60,
) -> Tuple[pd.DataFrame, pd.DataFrame, float]:
    """2-fold deterministic odd/even contig-block split OOF gdi for exploratory Stream B."""
    f_low = focal_taxon.strip().lower()
    focal_idx = [i for i, tx in enumerate(taxa_labels) if str(tx).strip().lower() == f_low]
    orig_lbls = [str(cluster_map.get(sample_ids[i], focal_taxon)) for i in focal_idx]
    circ_demes = sorted({lbl for lbl in orig_lbls if lbl.startswith("Geno_Cluster_")})
    n_blk = int(diff_blk.shape[0])
    if len(circ_demes) < 2:
        return pd.DataFrame(), pd.DataFrame(), float("nan")
    if n_blk < 6 or len(focal_idx) < 4:
        rows = []
        for cd in circ_demes:
            sis = next((o for o in circ_demes if o != cd), focal_taxon)
            rec, _ = build_undetermined_gdi_records(cd, sis, sum(1 for x in orig_lbls if x == cd), n_blk, None, np.nan, "Undetermined_Insufficient_Blocks_Or_Samples", substitution_model, "contig_split_oof_insufficient")
            rec.pop("_gdi_src_override", None)
            rec.update({"gdi_source": "nextrad_msc_stream_b_contig_oof", "contig_split_ari": np.nan, "n_blocks_even": n_blk // 2, "n_blocks_odd": n_blk - n_blk // 2})
            rows.append(rec)
        s_rows = [{"genetic_sample_id": sample_ids[i], "lineage_taxon": orig_lbls[k], "geno_stream_b_contig_oof_gdi": np.nan, "geno_contig_split_ari": np.nan, "stream_b_oof_classification": "Undetermined_Insufficient_Blocks_Or_Samples"} for k, i in enumerate(focal_idx)]
        return pd.DataFrame(rows), pd.DataFrame(s_rows), float("nan")

    k_target = max(2, min(len(circ_demes), len(focal_idx) // 2))
    even_blk = np.arange(0, n_blk, 2, dtype=np.int64)
    odd_blk = np.arange(1, n_blk, 2, dtype=np.int64)
    lbl_even_int = _pam_deterministic(_half_distance_matrix(diff_blk, call_blk, even_blk, focal_idx), k_target, min_cluster_size=2)
    lbl_odd_int = _pam_deterministic(_half_distance_matrix(diff_blk, call_blk, odd_blk, focal_idx), k_target, min_cluster_size=2)
    ari = _adjusted_rand_index(lbl_even_int, lbl_odd_int)

    if (not math.isfinite(ari)) or ari < float(ari_threshold):
        rows = []
        for cd in circ_demes:
            sis = next((o for o in circ_demes if o != cd), focal_taxon)
            rec, _ = build_undetermined_gdi_records(cd, sis, sum(1 for x in orig_lbls if x == cd), n_blk, None, np.nan, "Undetermined_Unstable_Contig_Split", substitution_model, "contig_split_ari_failed")
            rec.pop("_gdi_src_override", None)
            rec.update({"gdi_source": "nextrad_msc_stream_b_contig_oof", "contig_split_ari": round(float(ari), 4), "n_blocks_even": int(even_blk.size), "n_blocks_odd": int(odd_blk.size)})
            rows.append(rec)
        s_rows = [{"genetic_sample_id": sample_ids[i], "lineage_taxon": orig_lbls[k], "geno_stream_b_contig_oof_gdi": np.nan, "geno_contig_split_ari": round(float(ari), 4), "stream_b_oof_classification": "Undetermined_Unstable_Contig_Split"} for k, i in enumerate(focal_idx)]
        return pd.DataFrame(rows), pd.DataFrame(s_rows), float(ari)

    even_names, _ = _hungarian_align_to_names(lbl_even_int, orig_lbls)
    odd_names, _ = _hungarian_align_to_names(lbl_odd_int, even_names)

    def _eval_fold(fold_spec: Tuple[List[str], np.ndarray, int]) -> pd.DataFrame:
        disc_names, eval_blks, f_seed = fold_spec
        fold_taxa = list(taxa_labels)
        for pos, fi in enumerate(focal_idx):
            fold_taxa[fi] = disc_names[pos]
        f_df, _ = eval_gdi_fn(
            sample_ids, fold_taxa, diff_blk[eval_blks], call_blk[eval_blks], within_het[eval_blks], within_call[eval_blks],
            n_boot=max(20, int(n_boot)), seed=f_seed, substitution_model=substitution_model,
            shared_ctx=_slice_shared_ctx(shared_ctx, eval_blks), n_independent_loci=int(eval_blks.size),
        )
        return f_df[f_df["taxon"].isin(set(disc_names))].copy() if not f_df.empty else pd.DataFrame()

    fold_specs = [(even_names, odd_blk, int(seed) + 101), (odd_names, even_blk, int(seed) + 202)]
    nw_f = min(2, _resolve_max_workers())
    if nw_f >= 2:
        with _blas_thread_ctx(), ThreadPoolExecutor(max_workers=2) as pool:
            f1_df, f2_df = list(pool.map(_eval_fold, fold_specs))
    else:
        f1_df, f2_df = _eval_fold(fold_specs[0]), _eval_fold(fold_specs[1])

    all_cl = sorted(set(even_names) | set(odd_names))
    oof_rows: List[Dict[str, Any]] = []
    cl_map_oof: Dict[str, Dict[str, Any]] = {}
    num_cols = ("theta_lineage", "theta_sister", "d_xy", "tau_net", "gdi_taxon", "gdi_sister", "gdi_min", "theta_ratio_min", "gdi_ci_low", "gdi_ci_high", "dosage_amova_phi_st")
    for cl in all_cl:
        r1 = f1_df[f1_df["taxon"] == cl].iloc[0] if (not f1_df.empty and cl in set(f1_df["taxon"])) else None
        r2 = f2_df[f2_df["taxon"] == cl].iloc[0] if (not f2_df.empty and cl in set(f2_df["taxon"])) else None
        both = [r for r in (r1, r2) if r is not None]
        n_s_cl = sum(1 for x in orig_lbls if x == cl)
        sis_cl = str(both[0]["nearest_sister_taxon"]) if both else next((o for o in all_cl if o != cl), focal_taxon)
        vals: Dict[str, float] = {}
        for c in num_cols:
            vs = [float(r[c]) for r in both if c in r and pd.notna(r[c]) and math.isfinite(float(r[c]))]
            vals[c] = float(np.mean(vs)) if vs else float("nan")
        if len(both) == 2 and math.isfinite(vals["gdi_taxon"]) and math.isfinite(vals["gdi_sister"]):
            g_min = min(vals["gdi_taxon"], vals["gdi_sister"])
            g_cls = classify_budding_aware_gdi(vals["gdi_taxon"], vals["gdi_sister"], vals["theta_ratio_min"], n_samples=max(2, n_s_cl), n_independent_loci=int(min(even_blk.size, odd_blk.size)))
            row = {
                "taxon": cl, "nearest_sister_taxon": sis_cl, "n_samples": int(n_s_cl), "n_loci_blocks": int(n_blk),
                "theta_lineage": round(vals["theta_lineage"], 6), "theta_sister": round(vals["theta_sister"], 6) if math.isfinite(vals["theta_sister"]) else np.nan,
                "d_xy": round(vals["d_xy"], 6), "tau_net": round(vals["tau_net"], 6),
                "coalescent_gdi": round(g_min, 4), "gdi_taxon": round(vals["gdi_taxon"], 4), "gdi_sister": round(vals["gdi_sister"], 4),
                "gdi_min": round(g_min, 4), "theta_ratio_min": round(vals["theta_ratio_min"], 4),
                "gdi_ci_low": round(vals["gdi_ci_low"], 4), "gdi_ci_high": round(vals["gdi_ci_high"], 4),
                "dosage_amova_phi_st": round(vals["dosage_amova_phi_st"], 4) if math.isfinite(vals["dosage_amova_phi_st"]) else np.nan,
                "gdi_classification": g_cls, "substitution_model": substitution_model,
                "gdi_source": "nextrad_msc_stream_b_contig_oof", "contig_split_ari": round(float(ari), 4),
                "n_blocks_even": int(even_blk.size), "n_blocks_odd": int(odd_blk.size),
            }
        else:
            rec_u, _ = build_undetermined_gdi_records(cl, sis_cl, n_s_cl, n_blk, None, vals.get("d_xy", np.nan), "Undetermined_Single_Individual", substitution_model, "contig_split_fold_singleton")
            rec_u.pop("_gdi_src_override", None)
            rec_u.update({"gdi_source": "nextrad_msc_stream_b_contig_oof", "contig_split_ari": round(float(ari), 4), "n_blocks_even": int(even_blk.size), "n_blocks_odd": int(odd_blk.size)})
            row = rec_u
        oof_rows.append(row)
        cl_map_oof[cl] = row

    s_rows = []
    for k_i, fi in enumerate(focal_idx):
        cl_i = orig_lbls[k_i] if orig_lbls[k_i] in cl_map_oof else even_names[k_i]
        info = cl_map_oof.get(cl_i, {})
        s_rows.append({
            "genetic_sample_id": sample_ids[fi], "lineage_taxon": cl_i,
            "geno_stream_b_contig_oof_gdi": info.get("coalescent_gdi", np.nan),
            "geno_contig_split_ari": round(float(ari), 4),
            "stream_b_oof_classification": info.get("gdi_classification", "Undetermined_Unstable_Contig_Split"),
        })
    return pd.DataFrame(oof_rows), pd.DataFrame(s_rows), float(ari)


def evaluate_stream_a_external_demes(
    stream_a_csv: Optional[Path], sample_ids: Sequence[str], taxa_labels: Sequence[str],
    group_members: Mapping[str, Sequence[str]], diff_blk: np.ndarray, call_blk: np.ndarray,
    within_het: np.ndarray, within_call: np.ndarray, eval_gdi_fn: Callable[..., Tuple[pd.DataFrame, pd.DataFrame]],
    *, n_boot: int = 250, seed: int = 202611, substitution_model: str = "JC69",
    bpp_out_path: Optional[Path] = None, shared_ctx: Optional[Dict[str, Any]] = None,
    n_independent_loci: Optional[int] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Confirmatory full-locus Stream A reciprocal gdi on external voucher-intrinsic hypotheses."""
    if not stream_a_csv or not stream_a_csv.is_file():
        return pd.DataFrame(), pd.DataFrame()
    raw = pd.read_csv(stream_a_csv, dtype=str, keep_default_na=False)
    req_cols = {"genetic_sample_id", "hypothesis_family", "hypothesis_group"}
    if raw.empty or not req_cols.issubset(set(raw.columns)):
        return pd.DataFrame(), pd.DataFrame()

    rep_to_sid: Dict[str, str] = {}
    for rep_sid in sample_ids:
        rep_to_sid[rep_sid] = rep_sid
        for mem in group_members.get(rep_sid, (rep_sid,)):
            rep_to_sid[str(mem)] = rep_sid

    fam_maps: Dict[str, Dict[str, str]] = defaultdict(dict)
    for rec in raw.to_dict("records"):
        sid_r = str(rec.get("genetic_sample_id") or "").strip()
        fam = str(rec.get("hypothesis_family") or "").strip()
        grp = str(rec.get("hypothesis_group") or "").strip()
        if sid_r and fam and grp and (rep_k := rep_to_sid.get(sid_r)):
            fam_maps[fam].setdefault(rep_k, grp)

    fams = sorted(fam_maps.keys(), key=lambda f: (_STREAM_A_PRIORITY.get(f, 99), f))
    if not fams:
        return pd.DataFrame(), pd.DataFrame()

    def _eval_family(fam: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
        gmap = fam_maps[fam]
        counts: Dict[str, int] = defaultdict(int)
        for sid in sample_ids:
            if (g := gmap.get(sid)):
                counts[g] += 1
        valid_grps = {g for g, c in counts.items() if c >= 2}
        if len(valid_grps) < 2:
            return pd.DataFrame(), pd.DataFrame()
        hyp_taxa = [gmap[sid] if gmap.get(sid) in valid_grps else tx for sid, tx in zip(sample_ids, taxa_labels)]
        t_df, s_df = eval_gdi_fn(
            sample_ids, hyp_taxa, diff_blk, call_blk, within_het, within_call,
            n_boot=max(20, int(n_boot)), seed=seed, substitution_model=substitution_model,
            bpp_out_path=bpp_out_path, shared_ctx=shared_ctx, n_independent_loci=n_independent_loci,
        )
        t_sub = t_df[t_df["taxon"].isin(valid_grps)].copy() if not t_df.empty else pd.DataFrame()
        s_sub = s_df[s_df["lineage_taxon"].isin(valid_grps)].copy() if not s_df.empty else pd.DataFrame()
        for df_x in (t_sub, s_sub):
            if not df_x.empty:
                df_x.attrs.clear()
                if "_gdi_src_override" in df_x.columns:
                    df_x.drop(columns=["_gdi_src_override"], inplace=True)
                df_x["hypothesis_family"] = fam
                df_x["gdi_source"] = "nextrad_msc_stream_a"
        return t_sub, s_sub

    nw = min(_resolve_max_workers(), len(fams)) if len(fams) >= 2 else 1
    if nw > 1:
        with _blas_thread_ctx(), ThreadPoolExecutor(max_workers=nw) as pool:
            outs = list(pool.map(_eval_family, fams))
    else:
        outs = [_eval_family(f) for f in fams]

    t_parts = [t for t, _ in outs if not t.empty]
    s_parts = [s for _, s in outs if not s.empty]
    tax_all = pd.concat(t_parts, ignore_index=True) if t_parts else pd.DataFrame()
    if not s_parts:
        return tax_all, pd.DataFrame()

    # Select priority Stream A gdi per biological sample in canonical family order
    best_by_sid: Dict[str, Dict[str, Any]] = {}
    for s_df in s_parts:
        for rec in s_df.to_dict("records"):
            sid = str(rec["genetic_sample_id"])
            if sid not in best_by_sid:
                best_by_sid[sid] = {
                    "genetic_sample_id": sid,
                    "stream_a_hypothesis_family": rec.get("hypothesis_family", ""),
                    "stream_a_lineage_taxon": rec.get("lineage_taxon", ""),
                    "geno_stream_a_gdi": rec.get("coalescent_gdi", np.nan),
                    "stream_a_gdi_classification": rec.get("gdi_classification", ""),
                }
    return tax_all, pd.DataFrame(list(best_by_sid.values()))
