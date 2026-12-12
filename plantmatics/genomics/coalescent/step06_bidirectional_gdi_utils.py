#!/usr/bin/env python3
"""
Module: plantmatics/genomics/coalescent/step06_bidirectional_gdi_utils.py
Project: Plantmatics - Packera Species Delimitation & Morphometrics Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
  Bottleneck-safe reciprocal coalescent genealogical divergence index (gdi)
  helpers for Step 06 phylogenomics. Uses ancestral diversity bound
  `theta_anc = max(0.5 * (theta_a + theta_b), max(theta_a, theta_b))` (or
  converged BPP MCMC `theta_anc` when ESS >= 200) so `tau = 0` founder
  bottlenecks produce `tau_net = 0.0` and `gdi = 0.0`, while genuine budding
  isolates are cleanly separated from symmetric coalescent species lineages.
"""

from __future__ import annotations

from collections import defaultdict
import math, re
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple
import numpy as np, pandas as pd

MIN_THETA_FLOOR, MIN_RATIO_DENOM = 1e-4, 1e-6

def compute_bidirectional_gdi(d_xy: float, theta_a: float, theta_b: float, theta_anc_override: Optional[float] = None) -> Dict[str, float]:
    """Compute bottleneck-safe reciprocal `(gdi_taxon, gdi_sister, gdi_min, theta_ratio_min)`."""
    ta, tb, dxy = max(MIN_THETA_FLOOR, float(theta_a)), max(MIN_THETA_FLOOR, float(theta_b)), max(0.0, float(d_xy))
    ovr_ok = theta_anc_override is not None and math.isfinite(float(theta_anc_override)) and float(theta_anc_override) > 0.0
    theta_anc = float(theta_anc_override) if ovr_ok else max(0.5 * (ta + tb), max(ta, tb))
    tau_net = max(0.0, 0.5 * (dxy - theta_anc))
    gdi_t, gdi_s = 1.0 - math.exp(-2.0 * tau_net / ta), 1.0 - math.exp(-2.0 * tau_net / tb)
    return {
        "theta_a": ta, "theta_b": tb, "theta_anc": theta_anc, "tau_net": tau_net,
        "gdi_taxon": gdi_t, "gdi_sister": gdi_s, "gdi_min": min(gdi_t, gdi_s), "gdi_max": max(gdi_t, gdi_s),
        "theta_ratio_min": min(ta, tb) / max(max(ta, tb), MIN_RATIO_DENOM),
    }

def compute_bidirectional_gdi_from_tau(tau_net: float, theta_a: float, theta_b: float) -> Dict[str, float]:
    """Compute reciprocal gdi directly from converged BPP `(tau_net, theta_a, theta_b)`."""
    ta, tb, tau = max(1e-5, float(theta_a)), max(1e-5, float(theta_b)), max(0.0, float(tau_net))
    gdi_t, gdi_s = 1.0 - math.exp(-2.0 * tau / max(ta, MIN_THETA_FLOOR)), 1.0 - math.exp(-2.0 * tau / max(tb, MIN_THETA_FLOOR))
    return {
        "theta_a": ta, "theta_b": tb, "theta_anc": max(ta, tb), "tau_net": tau,
        "gdi_taxon": gdi_t, "gdi_sister": gdi_s, "gdi_min": min(gdi_t, gdi_s), "gdi_max": max(gdi_t, gdi_s),
        "theta_ratio_min": min(ta, tb) / max(max(ta, tb), MIN_RATIO_DENOM),
    }


def compute_bidirectional_gdi_vectorized(
    d_xy: np.ndarray, theta_a: np.ndarray, theta_b: np.ndarray, theta_anc_override: Optional[float] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized bottleneck-safe bidirectional gdi returning `(gdi_taxon, gdi_sister, gdi_min)`."""
    ta = np.maximum(MIN_THETA_FLOOR, np.asarray(theta_a, dtype=np.float64))
    tb = np.maximum(MIN_THETA_FLOOR, np.asarray(theta_b, dtype=np.float64))
    dxy = np.maximum(0.0, np.asarray(d_xy, dtype=np.float64))
    if theta_anc_override is not None and math.isfinite(float(theta_anc_override)) and float(theta_anc_override) > 0.0:
        theta_anc = np.full_like(ta, float(theta_anc_override))
    else:
        theta_anc = np.maximum(0.5 * (ta + tb), np.maximum(ta, tb))
    tau_net = np.maximum(0.0, 0.5 * (dxy - theta_anc))
    gdi_taxon = 1.0 - np.exp(-2.0 * tau_net / ta)
    gdi_sister = 1.0 - np.exp(-2.0 * tau_net / tb)
    return gdi_taxon, gdi_sister, np.minimum(gdi_taxon, gdi_sister)


def classify_budding_aware_gdi(
    gdi_taxon: float, gdi_sister: float, theta_ratio_min: float, *,
    n_samples: int = 2, min_bio_samples: int = 2, n_independent_loci: Optional[int] = None,
    min_loci: int = 3, is_unphased_polyploid: bool = False, is_circular_cluster: bool = False,
) -> str:
    """Classify coalescent divergence with bottleneck-aware reciprocal gdi and abstention guards."""
    if is_circular_cluster:
        return "Undetermined_Circular_Unsupervised_Cluster"
    if int(n_samples) < max(1, int(min_bio_samples)):
        return "Undetermined_Single_Individual"
    if is_unphased_polyploid:
        return "Undetermined_Unphased_Polyploid"
    if n_independent_loci is not None and int(n_independent_loci) < max(1, int(min_loci)):
        return "Undetermined_Insufficient_Loci"
    if not (math.isfinite(gdi_taxon) and math.isfinite(gdi_sister)):
        return "Undetermined_Insufficient_Data"
    gdi_min, gdi_max = min(float(gdi_taxon), float(gdi_sister)), max(float(gdi_taxon), float(gdi_sister))
    ratio_v = float(theta_ratio_min) if math.isfinite(theta_ratio_min) else 1.0
    if gdi_min >= 0.50:
        return "Distinct_Coalescent_Lineage"
    if gdi_max >= 0.70 and (gdi_min < 0.30 or ratio_v < 0.25):
        return "Budding_or_Bottleneck_Isolate"
    if gdi_max < 0.20:
        return "Single_Lineage_Oversplit"
    return "Ambiguous_Incomplete_Sorting"


def extract_bpp_converged_override(
    bpp_a00: Optional[Mapping[str, Any]], tx: str, sister: str, min_ess: float = 200.0,
) -> Optional[Dict[str, float]]:
    """Extract converged BPP A00 `(theta_a, theta_b, theta_anc, tau_net)` when ESS >= 200."""
    if not bpp_a00 or not bpp_a00.get("thetas") or not bpp_a00.get("taus"):
        return None
    if (min_ess_raw := bpp_a00.get("min_ess")) is not None:
        try:
            if not math.isfinite(float(min_ess_raw)) or float(min_ess_raw) < float(min_ess):
                return None
        except (TypeError, ValueError):
            return None
    ta_k = re.sub(r"[^A-Za-z0-9_]+", "_", tx.strip()).strip("_") or "Taxon"
    tb_k = re.sub(r"[^A-Za-z0-9_]+", "_", sister.strip()).strip("_") or "Taxon"
    thetas, taus = bpp_a00["thetas"], bpp_a00["taus"]
    th_a = thetas.get(ta_k)
    cand_taus = [float(tv) for nk, tv in taus.items() if ta_k in nk and tb_k in nk and float(tv) >= 0.0]
    if th_a is None or float(th_a) <= 0.0 or not cand_taus:
        return None
    out: Dict[str, float] = {"theta_a": float(th_a), "tau_net": float(min(cand_taus))}
    if (th_b := thetas.get(tb_k)) is not None and float(th_b) > 0.0:
        out["theta_b"] = float(th_b)
    anc_t = [float(tv) for nk, tv in thetas.items() if nk not in (ta_k, tb_k) and ta_k in nk and tb_k in nk and float(tv) > 0.0]
    if anc_t:
        out["theta_anc"] = float(min(anc_t))
    return out


def build_undetermined_gdi_records(
    taxon: str, sister: str, n_samples: int, n_loci_blocks: int, theta_sister: Optional[float],
    d_xy: float, classification: str, substitution_model: str, bf_method: str,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Construct aligned undetermined `(taxon_row, adequacy_row)` dicts preserving diagnostic proxies."""
    th_s_ok = float(theta_sister) if (theta_sister is not None and math.isfinite(float(theta_sister))) else np.nan
    dxy_ok = float(d_xy) if math.isfinite(float(d_xy)) else np.nan
    has_p = math.isfinite(th_s_ok) and math.isfinite(dxy_ok) and dxy_ok > 0.0
    s_proxy = round(float(1.0 - math.exp(-2.0 * max(0.0, 0.5 * (dxy_ok - th_s_ok)) / max(MIN_THETA_FLOOR, th_s_ok))), 4) if has_p else np.nan
    s_ratio = round(float(dxy_ok / max(MIN_THETA_FLOOR, th_s_ok)), 4) if has_p else np.nan
    rec = {
        "taxon": taxon, "nearest_sister_taxon": sister, "n_samples": int(n_samples), "n_loci_blocks": int(n_loci_blocks),
        "theta_lineage": np.nan, "theta_sister": round(th_s_ok, 6) if math.isfinite(th_s_ok) else None,
        "d_xy": round(dxy_ok, 6) if math.isfinite(dxy_ok) else np.nan, "tau_net": np.nan,
        "coalescent_gdi": np.nan, "gdi_taxon": np.nan, "gdi_sister": np.nan, "gdi_min": np.nan, "theta_ratio_min": np.nan,
        "gdi_ci_low": np.nan, "gdi_ci_high": np.nan, "dosage_amova_phi_st": np.nan,
        "sister_theta_gdi_proxy": s_proxy, "dxy_to_sister_theta_ratio": s_ratio, "gdi_classification": classification,
        "bpp_introgression_bf": 1.0, "substitution_model": substitution_model, "bf_method": bf_method, "_gdi_src_override": "",
    }
    ad_row = {
        "taxon": taxon, "nearest_sister_taxon": sister, "substitution_model": substitution_model, "bf_method": bf_method,
        "bic_m0": np.nan, "bic_m1": np.nan, "log_bf_10": 0.0, "bf_10": 1.0, "w_introgr": np.nan,
        "tau_introgr": np.nan, "tau_sp": np.nan, "coalescent_gdi": np.nan, "gdi_classification": classification,
    }
    return rec, ad_row


def build_determined_gdi_records(
    tx: str, sister: str, n_samples: int, n_blk: int, th_a: float, th_b_eff: float, sis_single: bool,
    dxy: float, gdi_res: Mapping[str, float], ci_low: float, ci_high: float, gdi_cls: str,
    bf_info: Mapping[str, Any], substitution_model: str, src_ovr: str,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Construct aligned determined `(taxon_row, adequacy_row)` dicts with bidirectional gdi fields."""
    bpp_bf = float(bf_info["bf_10"])
    phi_st = max(0.0, min(1.0, (dxy - 0.5 * (th_a + th_b_eff)) / max(1e-6, dxy))) if dxy > 0.0 else 0.0
    th_sis_out = None if sis_single else round(th_b_eff, 6)
    has_sis = (not sis_single) and np.isfinite(th_b_eff) and dxy > 0.0
    rec = {
        "taxon": tx, "nearest_sister_taxon": sister, "n_samples": int(n_samples), "n_loci_blocks": int(n_blk),
        "theta_lineage": round(th_a, 6), "theta_sister": th_sis_out, "d_xy": round(dxy, 6), "tau_net": round(float(gdi_res["tau_net"]), 6),
        "coalescent_gdi": round(float(gdi_res["gdi_min"]), 4), "gdi_taxon": round(float(gdi_res["gdi_taxon"]), 4),
        "gdi_sister": round(float(gdi_res["gdi_sister"]), 4), "gdi_min": round(float(gdi_res["gdi_min"]), 4),
        "theta_ratio_min": round(float(gdi_res["theta_ratio_min"]), 4), "gdi_ci_low": round(ci_low, 4), "gdi_ci_high": round(ci_high, 4),
        "dosage_amova_phi_st": round(phi_st, 4), "sister_theta_gdi_proxy": round(float(gdi_res["gdi_sister"]), 4) if has_sis else np.nan,
        "dxy_to_sister_theta_ratio": round(float(dxy / max(MIN_THETA_FLOOR, th_b_eff)), 4) if has_sis else np.nan,
        "gdi_classification": gdi_cls, "bpp_introgression_bf": bpp_bf, "substitution_model": substitution_model,
        "bf_method": bf_info["bf_method"], "_gdi_src_override": src_ovr,
    }
    ad_row = {
        "taxon": tx, "nearest_sister_taxon": sister, "substitution_model": substitution_model, "bf_method": bf_info["bf_method"],
        "bic_m0": bf_info["bic_m0"], "bic_m1": bf_info["bic_m1"], "log_bf_10": bf_info["log_bf_10"], "bf_10": bf_info["bf_10"],
        "w_introgr": bf_info["w_introgr"], "tau_introgr": bf_info["tau_introgr"], "tau_sp": bf_info["tau_sp"],
        "coalescent_gdi": rec["coalescent_gdi"], "gdi_classification": gdi_cls,
    }
    return rec, ad_row


def build_sample_gdi_rows(
    sample_ids: Sequence[str], taxa_labels: Sequence[str], taxon_gdi_map: Mapping[str, Mapping[str, Any]],
) -> List[Dict[str, Any]]:
    """Expand per-taxon reciprocal gdi summaries into sample-level rows."""
    return [
        {
            "genetic_sample_id": sid, "lineage_taxon": tx, "nearest_sister_taxon": info.get("nearest_sister_taxon"),
            "coalescent_gdi": info.get("coalescent_gdi"), "gdi_taxon": info.get("gdi_taxon"),
            "gdi_sister": info.get("gdi_sister"), "gdi_min": info.get("gdi_min"), "theta_ratio_min": info.get("theta_ratio_min"),
            "gdi_ci_low": info.get("gdi_ci_low"), "gdi_ci_high": info.get("gdi_ci_high"),
            "sister_theta_gdi_proxy": info.get("sister_theta_gdi_proxy"),
            "dxy_to_sister_theta_ratio": info.get("dxy_to_sister_theta_ratio"), "gdi_classification": info.get("gdi_classification"),
            "bpp_introgression_bf": info.get("bpp_introgression_bf"), "_gdi_src_override": info.get("_gdi_src_override", ""),
        }
        for sid, tx in zip(sample_ids, taxa_labels)
        for info in (taxon_gdi_map.get(tx, {}),)
    ]


def augment_query_taxa_and_clusters(
    parsed_samples_csv: Optional[Path], cluster_csv: Optional[Path], sample_taxon_map: Dict[str, str],
    project_root: Path, load_queries_fn: Callable[[Path], Any], resolve_override_fn: Callable[[Any, Any], str],
) -> Tuple[Set[str], Dict[str, str]]:
    """Populate novel-query entity overrides in `sample_taxon_map` and load cluster labels."""
    query_taxa: Set[str] = {tx for tx in sample_taxon_map.values() if tx.startswith("Packera sp. nov.")}
    if parsed_samples_csv and parsed_samples_csv.is_file():
        uq_map, ps_df = load_queries_fn(project_root), pd.read_csv(parsed_samples_csv, dtype=str, keep_default_na=False)
        pop_pref: Dict[str, Set[str]] = defaultdict(set)
        q_rows = []
        for _, r_q in ps_df.iterrows():
            sid_q, sp_q = str(r_q.get("genetic_sample_id") or "").strip(), str(r_q.get("species_standardized") or r_q.get("taxon_raw") or "").strip()
            if str(r_q.get("is_putative_novel_or_hybrid_query", "0")).strip().lower() in ("1", "true", "t", "yes") or sp_q.lower() == "packera sp. nov.":
                q_rows.append((sid_q, sp_q, r_q))
                if pop_q := str(r_q.get("population_id") or "").strip():
                    m_p = re.match(r"^(PAC[A-Z]{3}[A-Z0-9]+?)[MP]?$", sid_q.upper())
                    pop_pref[pop_q].add(m_p.group(1) if m_p else (str(r_q.get("catalogNumber") or "").strip() or pop_q))
        for sid_q, sp_q, r_q in q_rows:
            if not sid_q: continue
            pop_q = str(r_q.get("population_id") or "").strip()
            ent_ovr = str(r_q.get("novel_entity_id") or "").strip() or resolve_override_fn(r_q.get("catalogNumber"), uq_map)
            if not ent_ovr and pop_q and len(pop_pref.get(pop_q, ())) > 1:
                m_p = re.match(r"^(PAC[A-Z]{3}[A-Z0-9]+?)[MP]?$", sid_q.upper())
                ent_ovr = m_p.group(1) if m_p else (str(r_q.get("replicate_pair_id") or "").strip() or pop_q)
            eff_pop = ent_ovr or pop_q
            tx_q = f"{sp_q}_{eff_pop}" if (sp_q and eff_pop) else (sp_q or sid_q)
            sample_taxon_map[sid_q] = tx_q; query_taxa.add(tx_q)
    cluster_map: Dict[str, str] = {}
    cl_src = cluster_csv if (cluster_csv and cluster_csv.is_file()) else parsed_samples_csv
    if cl_src and cl_src.is_file():
        for _, r in pd.read_csv(cl_src, dtype=str, keep_default_na=False).iterrows():
            if (sid_c := str(r.get("genetic_sample_id") or "").strip()) and (gc := str(r.get("genetic_cluster") or "").strip()):
                cluster_map[sid_c] = gc
    return query_taxa, cluster_map
