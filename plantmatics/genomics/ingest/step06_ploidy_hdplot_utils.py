#!/usr/bin/env python3
"""
Module: plantmatics/genomics/ingest/step06_ploidy_hdplot_utils.py
Project: Plantmatics - Packera Species Delimitation & Morphometrics Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
  nQuire Gaussian-plus-uniform-noise EM cytotype inference (`2x`/`3x`/`4x`/`6x`/
  `8x` prior support and signed BIC scores), HDplot paralog filtering with
  Compositae-ParaLoss-1272 weights, and taxon-stratified Empirical Bayes polyRAD
  dosage estimation.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import csv, logging, math, re
from math import comb
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.special import betaln, gammaln

from plantmatics.core.config.config import resolve_genomics_config, resolve_max_workers
from plantmatics.genomics.ingest.step06_voucher_linker_utils import _parse_int_ploidy

logger = logging.getLogger("plantmatics.genomics.ingest")

_CYTO_TO_PLOIDY = {"2x": 2, "3x": 3, "4x": 4, "6x": 6, "8x": 8}


def _bb_logpmf(na: np.ndarray, nr: np.ndarray, p: np.ndarray, tau: float) -> np.ndarray:
    """Exact Beta-Binomial log-PMF for `(na, nr)` with allele prob `p` and overdispersion `tau`."""
    n = na + nr
    t = max(1e-4, min(0.35, float(tau)))
    conc = (1.0 - t) / t
    pc = np.clip(p, 1e-5, 1.0 - 1e-5)
    a_par, b_par = pc * conc, (1.0 - pc) * conc
    return gammaln(n + 1.0) - gammaln(na + 1.0) - gammaln(nr + 1.0) + betaln(na + a_par, nr + b_par) - betaln(a_par, b_par)


def _fit_betabinom_ploidy_models(
    ref_v: np.ndarray, alt_v: np.ndarray, *, eps: float = 0.005, max_iter: int = 20,
) -> Dict[str, Any]:
    """Fit updog-style Beta-Binomial read-bias (`h`) + overdispersion (`tau`) ploidy models (`2x/3x/4x/6x`)."""
    n_tot = max(2, int(ref_v.size))
    log_n = math.log(n_tot)
    nr, na = ref_v.astype(np.float64), alt_v.astype(np.float64)
    dp = nr + na
    k_lo, k_hi = np.ceil(0.10 * dp).astype(np.int64), np.floor(0.90 * dp).astype(np.int64)
    log_u_col = -np.log(np.maximum(1.0, (k_hi - k_lo + 1).astype(np.float64)))
    u_dp, inv_dp = np.unique(np.round(dp).astype(np.int64), return_inverse=True)

    def _biased_p(f_vec: np.ndarray, h_bias: float) -> np.ndarray:
        fp = (1.0 - eps) * f_vec + eps * (1.0 - f_vec)
        return np.clip(fp / np.maximum(1e-9, fp + h_bias * (1.0 - fp)), 1e-5, 1.0 - 1e-5)

    def _trunc_logz(p_vec: np.ndarray, tau_v: float) -> np.ndarray:
        lz = np.zeros((u_dp.size, p_vec.size), dtype=np.float64)
        for ui, d_i in enumerate(u_dp):
            lo, hi = int(math.ceil(0.10 * d_i)), int(math.floor(0.90 * d_i))
            if hi < lo: continue
            ks = np.arange(lo, hi + 1, dtype=np.float64)
            lp = _bb_logpmf(ks[:, None], (float(d_i) - ks)[:, None], p_vec[None, :], tau_v)
            m0 = np.max(lp, axis=0)
            lz[ui] = np.minimum(0.0, m0 + np.log(np.maximum(1e-300, np.sum(np.exp(lp - m0[None, :]), axis=0))))
        return lz[inv_dp]

    tau_grid = (0.005, 0.015, 0.035, 0.065, 0.10)

    def _fit_one(fracs: Sequence[float], h_grid: Sequence[float]) -> Tuple[float, float, float]:
        f_arr = np.asarray(fracs, dtype=np.float64)
        c_num = f_arr.size
        best_reg, best_ll, best_h, best_tau = -math.inf, -math.inf, 1.0, 0.015
        for h_b in h_grid:
            p_vec = _biased_p(f_arr, h_b)
            for tau_v in tau_grid:
                bb_mat = _bb_logpmf(na[:, None], nr[:, None], p_vec[None, :], tau_v) - _trunc_logz(p_vec, tau_v)
                pi0, pic = 0.03, np.full(c_num, 0.97 / c_num, dtype=np.float64)
                prev = -math.inf
                for _ in range(max_iter):
                    lj = np.hstack([(math.log(max(1e-9, pi0)) + log_u_col)[:, None], bb_mat + np.log(np.maximum(1e-9, pic))[None, :]])
                    m = np.max(lj, axis=1)
                    lse = m + np.log(np.sum(np.exp(lj - m[:, None]), axis=1))
                    ll = float(np.sum(lse))
                    if abs(ll - prev) < 1e-5:
                        break
                    prev = ll
                    resp = np.exp(lj - lse[:, None])
                    pi0 = float(min(0.45, max(0.03, np.mean(resp[:, 0]))))
                    nkc = np.maximum(1e-4, np.sum(resp[:, 1:], axis=0))
                    pic = (1.0 - pi0) * (nkc / float(np.sum(nkc)))
                reg_ll = prev - 0.25 * float(n_tot) * ((tau_v / 0.10) ** 2)
                if reg_ll > best_reg:
                    best_reg, best_ll, best_h, best_tau = reg_ll, reg_ll, float(h_b), float(tau_v)
        return best_ll, best_h, best_tau

    # Estimate mapping bias h & free overdispersion tau across 2x/3x/4x/6x with >=3% uniform error floor
    h_full = (0.75, 0.85, 0.95, 1.0, 1.08, 1.20)
    ll_2x, h_2x, tau_2x = _fit_one([0.50], h_full)
    h_poly = sorted({round(h_2x, 3), 0.95, 1.0, 1.05})
    specs = [("2x", [0.50], 3), ("3x", [1.0 / 3.0, 2.0 / 3.0], 4), ("4x", [0.25, 0.50, 0.75], 5), ("6x", [1.0 / 6.0, 2.0 / 6.0, 0.50, 4.0 / 6.0, 5.0 / 6.0], 7)]
    logl_map: Dict[str, float] = {"2x": float(ll_2x)}
    bic_map: Dict[str, float] = {"2x": float(-2.0 * ll_2x + 3.0 * log_n)}
    for label, fracs, k_par in specs[1:]:
        ll_k, _, _ = _fit_one(fracs, h_poly)
        logl_map[label] = float(ll_k)
        bic_map[label] = float(-2.0 * ll_k + float(k_par) * log_n)

    best_label = min(("2x", "3x", "4x", "6x"), key=lambda lbl: bic_map[lbl])
    delta_bic_vs_2x = float(max(0.0, bic_map["2x"] - bic_map[best_label]))
    bic_gap_2x_vs_poly = float(min(bic_map["3x"], bic_map["4x"], bic_map["6x"]) - bic_map["2x"])
    return {
        "best_label": best_label, "logL_map": logl_map, "bic_map": bic_map,
        "bias_2x": h_2x, "tau_2x": tau_2x,
        "delta_bic_vs_2x": delta_bic_vs_2x, "bic_gap_2x_vs_poly": bic_gap_2x_vs_poly,
    }


def _em_nquire_component(
    ratios: np.ndarray, centers: Sequence[float], *, update_means: bool = False, max_iter: int = 25,
) -> Tuple[float, float, float, np.ndarray, np.ndarray]:
    """Fit Gaussian + U(0.10, 0.90) noise EM mixture for allele balance ratios."""
    n, c_num = int(ratios.size), len(centers)
    mu = np.asarray(centers, dtype=np.float64).copy()
    pi_0 = 0.05
    pi_c = np.full(c_num, (1.0 - pi_0) / max(1, c_num), dtype=np.float64)
    sigma = 0.07
    log_u_dens = math.log(1.25)

    def _eval_log_joint(cur_pi0: float, cur_pic: np.ndarray, cur_mu: np.ndarray, cur_sig: float) -> Tuple[np.ndarray, np.ndarray, float]:
        log_u_col = np.full((n, 1), math.log(max(1e-9, cur_pi0)) + log_u_dens, dtype=np.float64)
        diffs = ratios[:, None] - cur_mu[None, :]
        inv_var = 1.0 / (2.0 * cur_sig * cur_sig)
        log_norm = -0.5 * math.log(2.0 * math.pi * cur_sig * cur_sig) - (diffs * diffs) * inv_var + np.log(np.maximum(1e-9, cur_pic))[None, :]
        log_joint = np.hstack([log_u_col, log_norm])
        m = np.max(log_joint, axis=1)
        lse = m + np.log(np.sum(np.exp(log_joint - m[:, None]), axis=1))
        return log_joint, lse, float(np.sum(lse))

    prev_logl = -math.inf
    for it in range(max_iter):
        log_joint, lse, logl = _eval_log_joint(pi_0, pi_c, mu, sigma)
        if it > 0 and abs(logl - prev_logl) < 1e-6:
            break
        prev_logl = logl
        resp = np.exp(log_joint - lse[:, None])
        r0, rc = resp[:, 0], resp[:, 1:]
        nkc = np.sum(rc, axis=0)
        pi_0 = float(min(0.50, max(0.01, float(np.sum(r0)) / max(1, n))))
        w_raw = np.maximum(1e-4, nkc / max(1e-9, float(np.sum(nkc))))
        pi_c = (1.0 - pi_0) * (w_raw / max(1e-12, float(np.sum(w_raw))))
        if update_means:
            mu = np.clip(np.sum(rc * ratios[:, None], axis=0) / np.maximum(1e-9, nkc), 0.12, 0.88)
        diffs = ratios[:, None] - mu[None, :]
        sigma = float(min(0.16, max(0.03, math.sqrt(max(1e-12, float(np.sum(rc * (diffs * diffs))) / max(1e-9, float(np.sum(rc))))))))

    _, _, final_logl = _eval_log_joint(pi_0, pi_c, mu, sigma)
    return final_logl, sigma, pi_0, pi_c, mu


def _fit_nquire_em_models(ratios: np.ndarray, max_iter: int = 25) -> Dict[str, Any]:
    """Fit Weiß et al. (2018) EM Gaussian-plus-uniform-noise ploidy models (`2x/3x/4x/6x`)."""
    n = max(2, int(ratios.size))
    log_n = math.log(n)
    specs: List[Tuple[str, Sequence[float], int, bool]] = [("2x", [0.50], 2, False), ("3x", [1.0 / 3.0, 2.0 / 3.0], 3, False), ("4x", [0.25, 0.50, 0.75], 4, False), ("6x", [1.0 / 6.0, 2.0 / 6.0, 0.50, 4.0 / 6.0, 5.0 / 6.0], 6, False)]
    logl_map, bic_map, sigma_map, pi0_map = {}, {}, {}, {}
    for label, centers, k_params, upd_means in specs:
        logl, sig, p0, _, _ = _em_nquire_component(ratios, centers, update_means=upd_means, max_iter=max_iter)
        logl_map[label], bic_map[label], sigma_map[label], pi0_map[label] = float(logl), float(-2.0 * logl + k_params * log_n), float(sig), float(p0)

    best_label = min(("2x", "3x", "4x", "6x"), key=lambda lbl: bic_map[lbl])
    delta_bic_vs_2x = float(max(0.0, bic_map["2x"] - bic_map[best_label]))
    bic_gap_2x_vs_poly = float(min(bic_map["3x"], bic_map["4x"], bic_map["6x"]) - bic_map["2x"])
    return {
        "best_label": best_label, "logL_map": logl_map, "bic_map": bic_map,
        "sigma_map": sigma_map, "pi0_map": pi0_map,
        "delta_bic_vs_2x": delta_bic_vs_2x, "bic_gap_2x_vs_poly": bic_gap_2x_vs_poly,
    }


def _infer_sample_cytotype(
    ref_vec: np.ndarray, alt_vec: np.ndarray, dosage_vec: np.ndarray, user_ploidy: Optional[int],
    species_modal_ploidy: Optional[int] = None, is_multi_cytotype: bool = False,
    min_het_loci: Optional[int] = None, strong_delta_bic: Optional[float] = None,
    min_delta_logl_per_locus: Optional[float] = None, is_query: bool = False,
) -> Tuple[str, Optional[float]]:
    """Infer cytotype (`2x`/`3x`/`4x`/`6x`/`8x`/`mixed/uncertain`) and signed nQuire EM BIC score."""
    gcfg: Dict[str, Any] = {}
    if min_het_loci is None or strong_delta_bic is None or min_delta_logl_per_locus is None:
        try: gcfg = dict(resolve_genomics_config() or {})
        except Exception: gcfg = {}
    eff_min_het = int(min_het_loci if min_het_loci is not None else gcfg.get("nquire_min_het_loci", 60))
    eff_strong_bic = float(strong_delta_bic if strong_delta_bic is not None else gcfg.get("nquire_strong_delta_bic", 25.0))
    eff_min_logl_per_locus = float(min_delta_logl_per_locus if min_delta_logl_per_locus is not None else gcfg.get("nquire_min_delta_logl_per_locus", 0.15))

    valid = np.isfinite(ref_vec) & np.isfinite(alt_vec) & np.isfinite(dosage_vec)
    dp = ref_vec + alt_vec
    het_base = valid & (dosage_vec > 0.05) & (dosage_vec < 0.95)
    ratios_all = np.divide(alt_vec, np.maximum(1.0, dp))
    het_hi = het_base & (dp >= 20.0) & (ratios_all >= 0.10) & (ratios_all <= 0.90)
    het_lo = het_base & (dp >= 10.0) & (ratios_all >= 0.10) & (ratios_all <= 0.90)
    use_mask = het_hi if int(np.sum(het_hi)) >= 30 else het_lo
    nr_use, na_use = ref_vec[use_mask].astype(np.float64), alt_vec[use_mask].astype(np.float64)
    if nr_use.size < 15:
        if user_ploidy in (2, 3, 4, 6, 8):
            return f"{int(user_ploidy)}x", 0.0
        if (not is_query) and species_modal_ploidy in (2, 3, 4, 6, 8) and not is_multi_cytotype:
            return f"{int(species_modal_ploidy)}x", 0.0
        return "mixed/uncertain", None

    fit = _fit_betabinom_ploidy_models(nr_use, na_use)
    best_label = str(fit["best_label"])
    delta_bic_vs_2x = float(fit["delta_bic_vs_2x"])
    bic_gap_2x_vs_poly = float(fit["bic_gap_2x_vs_poly"])
    has_user_ploidy = user_ploidy in (2, 3, 4, 6, 8)
    prior_p: Optional[int] = (
        int(user_ploidy) if has_user_ploidy
        else (int(species_modal_ploidy) if ((not is_query) and species_modal_ploidy in (2, 3, 4, 6, 8) and not is_multi_cytotype) else None)
    )

    if best_label == "2x":
        if prior_p in (3, 4, 6, 8) and abs(bic_gap_2x_vs_poly) < 4.0:
            return f"{prior_p}x", 0.0
        if is_query and not has_user_ploidy and (int(nr_use.size) < max(20, eff_min_het // 2) or abs(bic_gap_2x_vs_poly) < 4.0):
            return "mixed/uncertain", None
        return "2x", round(-bic_gap_2x_vs_poly, 4)

    n_het = int(nr_use.size)
    med_het_dp = float(np.median(nr_use + na_use))
    logl_map = fit.get("logL_map", {})
    delta_logl_per_locus = (float(logl_map.get(best_label, 0.0)) - float(logl_map.get("2x", 0.0))) / float(max(1, n_het))
    enforce_diploid_baseline = (not has_user_ploidy) and ((species_modal_ploidy == 2 and not is_multi_cytotype) or species_modal_ploidy is None or bool(is_query))
    if enforce_diploid_baseline:
        req_het = eff_min_het if (species_modal_ploidy == 2 or int(dosage_vec.size) >= eff_min_het or best_label == "3x") else max(15, int(0.80 * dosage_vec.size))
        if n_het >= req_het and med_het_dp >= 18.0 and delta_bic_vs_2x >= eff_strong_bic and delta_logl_per_locus >= eff_min_logl_per_locus:
            return best_label, round(delta_bic_vs_2x, 4)
        if is_query:
            return "mixed/uncertain", None
        return "2x", 0.0

    strong_thresh = 6.0 if n_het < 40 else 4.0
    if delta_bic_vs_2x >= strong_thresh:
        return best_label, round(delta_bic_vs_2x, 4)
    if prior_p == 2:
        return "2x", 0.0
    if prior_p in (3, 4, 6, 8):
        return (best_label, round(delta_bic_vs_2x, 4)) if delta_bic_vs_2x >= 4.0 else (f"{prior_p}x", 0.0)
    return "mixed/uncertain", round(delta_bic_vs_2x, 4)


def _load_paraloss1272_catalog(genomics_dir: Optional[Path]) -> Dict[str, Tuple[int, float]]:
    """Load staged `public_packera_paraloss1272_loci.csv` locus weights when available."""
    if genomics_dir is None:
        return {}
    gdir, fname = Path(genomics_dir), "public_packera_paraloss1272_loci.csv"
    cat_path = next((p for p in (gdir / "public_catalogs" / fname, gdir / fname) if p.is_file() and p.stat().st_size > 0), next((p for p in sorted(gdir.rglob(fname)) if p.is_file() and p.stat().st_size > 0), None))
    catalog: Dict[str, Tuple[int, float]] = {}
    if cat_path is not None:
        try:
            with open(cat_path, encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh):
                    if not (lid := str(row.get("locus_id") or "").strip()): continue
                    p_cls, raw_w = str(row.get("paralogy_class") or "").strip().lower(), str(row.get("locus_paralogy_weight") or "").strip()
                    fb_wt = 1.5 if "single" in p_cls else (0.5 if any(k in p_cls for k in ("multi", "paralog")) else 1.0)
                    try: wt = float(raw_w) if raw_w else fb_wt
                    except ValueError: wt = fb_wt
                    catalog[lid] = catalog[lid.lower()] = (1 if ("single" in p_cls or wt > 1.05) else 0, wt)
        except Exception as exc:
            logger.warning("Could not parse ParaLoss-1272 catalog %s: %s", cat_path, exc)
    try:
        from plantmatics.genomics.ingest.step06_rad_paraloss_homology import load_rad_paraloss_map_entries
        catalog.update(load_rad_paraloss_map_entries(gdir))
    except Exception as exc:
        logger.warning("Could not load RAD-ParaLoss homology map: %s", exc)
    return catalog


def _lookup_paraloss1272_locus(locus_id: str, catalog: Mapping[str, Tuple[int, float]]) -> Tuple[bool, int, float]:
    """Match locus ID or stripped SNP suffix against `public_packera_paraloss1272_loci.csv`."""
    if not (raw := str(locus_id or "").strip()) or not catalog:
        return False, 0, 1.0
    cands: List[str] = [raw] + [raw.split(sep, 1)[0] for sep in (":", ".") if sep in raw]
    if (no_pos := re.split(r"(?i)_pos(?:[\d_:-].*)?$", raw, maxsplit=1)[0]) and no_pos != raw:
        cands.append(no_pos)
    if base := re.split(r"(?i)(?::|_pos|\.)", raw, maxsplit=1)[0]: cands.append(base)
    if "_" in raw and (pu := raw.split("_"))[0]:
        if len(pu) >= 3 and pu[-1].isdigit(): cands.append("_".join(pu[:-1]))
        cands.append(pu[0])
    for cand in cands:
        if (hit := catalog.get(cand) or catalog.get(cand.lower())) is not None:
            return True, int(hit[0]), float(hit[1])
    return False, 0, 1.0


def _evaluate_hdplot_loci(
    sub_pass: np.ndarray, sub_ref: np.ndarray, ref_d_ref: np.ndarray, alt_d_ref: np.ndarray,
    locus_ids: Sequence[str], h_max: float = 0.60, d_max: float = 4.0,
    paraloss_catalog: Optional[Mapping[str, Tuple[int, float]]] = None, genomics_dir: Optional[Path] = None,
    ref_cytotypes: Optional[Sequence[Optional[str]]] = None,
    ref_ploidies: Optional[Sequence[Optional[int]]] = None,
    ref_taxa: Optional[Sequence[Optional[str]]] = None,
) -> Tuple[np.ndarray, pd.DataFrame]:
    """Apply McKinney et al. (2017) diploid-anchored + per-species HDplot filter (`H <= 0.60`, `|D| <= 4.0`)."""
    cat = paraloss_catalog if paraloss_catalog is not None else _load_paraloss1272_catalog(genomics_dir)
    n_loci = len(locus_ids)
    keep_mask = np.ones(n_loci, dtype=bool)
    diag_rows: List[Dict[str, Any]] = []

    n_ref = int(sub_ref.shape[0]) if sub_ref.ndim == 2 else 0
    diploid_ref_idx: List[int] = []
    if ref_cytotypes is not None or ref_ploidies is not None:
        for i in range(n_ref):
            cy = str(ref_cytotypes[i] or "").strip().lower() if (ref_cytotypes is not None and i < len(ref_cytotypes)) else ""
            pl = _parse_int_ploidy(ref_ploidies[i]) if (ref_ploidies is not None and i < len(ref_ploidies)) else None
            if cy == "2x" or (cy in ("", "mixed/uncertain") and pl == 2):
                diploid_ref_idx.append(i)
    use_diploid_subset = len(diploid_ref_idx) >= 4
    eval_idx = diploid_ref_idx if use_diploid_subset else list(range(n_ref))
    if use_diploid_subset:
        eval_ref = sub_ref[diploid_ref_idx, :]
        eval_rd = ref_d_ref[diploid_ref_idx, :] if ref_d_ref.size > 0 else ref_d_ref
        eval_ad = alt_d_ref[diploid_ref_idx, :] if alt_d_ref.size > 0 else alt_d_ref
    else:
        eval_ref, eval_rd, eval_ad = sub_ref, ref_d_ref, alt_d_ref
    has_ref_depths = eval_rd.size > 0 and eval_ad.size > 0
    if n_loci == 0:
        return keep_mask, pd.DataFrame(diag_rows)

    fin_mask_p = np.isfinite(sub_pass)
    n_fin_p_l = np.sum(fin_mask_p, axis=0).tolist()
    p64 = np.where(fin_mask_p, sub_pass.astype(np.float64), np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        std_p_arr = np.nanstd(p64, axis=0)
    std_p_l = np.where(np.isfinite(std_p_arr), std_p_arr, 0.0).tolist()

    fin_mask_r = np.isfinite(eval_ref)
    n_called_l = np.sum(fin_mask_r, axis=0).tolist()
    with np.errstate(invalid="ignore"):
        het_mask_r = fin_mask_r & (eval_ref > 0.05) & (eval_ref < 0.95)
    n_hets_arr = np.sum(het_mask_r, axis=0)
    n_hets_l = n_hets_arr.tolist()
    h_obs_arr = np.where(np.sum(fin_mask_r, axis=0) > 0, n_hets_arr / np.maximum(1, np.sum(fin_mask_r, axis=0)).astype(np.float64), 0.0)

    if has_ref_depths:
        ok_d = het_mask_r & np.isfinite(eval_rd) & np.isfinite(eval_ad)
        na_arr = np.sum(np.where(ok_d, eval_rd.astype(np.float64), 0.0), axis=0)
        nb_arr = np.sum(np.where(ok_d, eval_ad.astype(np.float64), 0.0), axis=0)
        ntot_arr = na_arr + nb_arr
        d_arr = np.where(ntot_arr >= 10.0, (na_arr - 0.5 * ntot_arr) / np.sqrt(np.maximum(1.0, 0.25 * ntot_arr)), 0.0)
    else:
        na_arr = nb_arr = d_arr = np.zeros(n_loci, dtype=np.float64)

    # Per-species HDplot worst-case screen (small-n guard avoids false positives on n=4..9 diploid species)
    sp_h_flag = np.zeros(n_loci, dtype=bool)
    sp_d_max = np.zeros(n_loci, dtype=np.float64)
    if ref_taxa is not None and len(eval_idx) >= 4:
        eval_taxa = [str(ref_taxa[i] or "").strip() if i < len(ref_taxa) else "" for i in eval_idx]
        for tx in sorted({t for t in eval_taxa if t}):
            rows_t = [ri for ri, t in enumerate(eval_taxa) if t == tx]
            if len(rows_t) < 4:
                continue
            nc_t = np.sum(fin_mask_r[rows_t, :], axis=0)
            nh_t = np.sum(het_mask_r[rows_t, :], axis=0)
            ht = np.where(nc_t >= 4, nh_t / np.maximum(1, nc_t).astype(np.float64), 0.0)
            sp_h_flag |= ((nc_t >= 10) & (ht > float(h_max))) | ((nc_t >= 4) & (nc_t < 10) & (ht >= max(float(h_max), 0.80)))
            if has_ref_depths:
                ok_t = het_mask_r[rows_t, :] & np.isfinite(eval_rd[rows_t, :]) & np.isfinite(eval_ad[rows_t, :])
                ra_t = np.sum(np.where(ok_t, eval_rd[rows_t, :].astype(np.float64), 0.0), axis=0)
                rb_t = np.sum(np.where(ok_t, eval_ad[rows_t, :].astype(np.float64), 0.0), axis=0)
                nt_t = ra_t + rb_t
                dt = np.where(nt_t >= 20.0, np.abs(ra_t - 0.5 * nt_t) / np.sqrt(np.maximum(1.0, 0.25 * nt_t)), 0.0)
                sp_d_max = np.maximum(sp_d_max, dt)

    h_obs_l, na_l, nb_l, d_l = h_obs_arr.tolist(), na_arr.tolist(), nb_arr.tolist(), d_arr.tolist()
    f_h_max, f_d_max = float(h_max), float(d_max)
    for j in range(n_loci):
        n_called_r, n_hets_r, h_obs = int(n_called_l[j]), int(n_hets_l[j]), float(h_obs_l[j])
        na_sum, nb_sum, d_stat = float(na_l[j]), float(nb_l[j]), float(d_l[j])
        matched_pl, is_sc, p_wt = _lookup_paraloss1272_locus(locus_ids[j], cat)
        pl_status = ("single_copy" if (is_sc == 1 or p_wt >= 1.25) else ("multi_copy" if p_wt <= 0.75 else "neutral")) if matched_pl else "unannotated"
        eff_h_max = max(f_h_max, 0.65) if (not use_diploid_subset and matched_pl and is_sc == 1) else f_h_max
        reason = "PASS"
        if n_fin_p_l[j] < 2: keep_mask[j] = False; reason = "monomorphic_or_sparse"
        elif (n_called_r >= 4 and h_obs > eff_h_max) or bool(sp_h_flag[j]): keep_mask[j] = False; reason = f"HDplot_H>{eff_h_max:.2f}"
        elif ((na_sum + nb_sum) >= 10.0 and abs(d_stat) > f_d_max) or float(sp_d_max[j]) > f_d_max: keep_mask[j] = False; reason = f"HDplot_|D|>{f_d_max:.1f}"
        elif float(std_p_l[j]) <= 1e-8: keep_mask[j] = False; reason = "monomorphic_or_sparse"
        diag_rows.append({
            "locus_id": locus_ids[j], "n_called_ref": n_called_r, "n_hets_ref": n_hets_r,
            "H_obs": round(h_obs, 4) if n_called_r > 0 else np.nan,
            "het_ref_reads": round(na_sum, 1), "het_alt_reads": round(nb_sum, 1),
            "het_total_reads": round(na_sum + nb_sum, 1), "D_read_ratio": round(d_stat, 4),
            "hdplot_keep": 1 if keep_mask[j] else 0, "filter_reason": reason,
            "paraloss_status": pl_status, "is_paraloss1272_single_copy": int(is_sc),
            "locus_paralogy_weight": round(float(p_wt if matched_pl else 1.0), 3),
        })
    return keep_mask, pd.DataFrame(diag_rows)


def _compute_eb_polyrad_dosage(
    dosage_sub: np.ndarray, ref_sub: np.ndarray, alt_sub: np.ndarray, cytotypes: Sequence[str],
    fallback_ploidies: Optional[Sequence[Optional[int]]] = None, eps: float = 0.005,
    taxa_labels: Optional[Sequence[Optional[str]]] = None, overdispersion_tau: float = 0.015,
) -> np.ndarray:
    """Estimate unsupervised polyRAD-style Iterative-PopStruct Beta-Binomial posterior dosage in `[0, 1]` (zero taxon leakage)."""
    _ = taxa_labels  # Explicitly ignored: allele-frequency priors must stay strictly unsupervised
    out = dosage_sub.copy().astype(np.float32)
    if ref_sub.size == 0 or alt_sub.size == 0 or out.size == 0:
        return out

    n_s, n_l = out.shape
    p_hat = np.nanmean(dosage_sub, axis=0)
    p_global = np.where(np.isfinite(p_hat), np.clip(p_hat, 0.01, 0.99), 0.5).astype(np.float64)
    # Unsupervised low-rank population-structure prior (Clark et al. 2019 IteratePopStruct SVD)
    p_prior_mat = np.broadcast_to(p_global[None, :], (n_s, n_l)).copy()
    if n_s >= 6 and n_l >= 10:
        centered = np.where(np.isfinite(dosage_sub), dosage_sub.astype(np.float64) - p_global[None, :], 0.0)
        try:
            u, s, vt = np.linalg.svd(centered, full_matrices=False)
            k_pc = max(1, min(4, n_s - 2, int(np.sum(s > 1e-6))))
            recon = (u[:, :k_pc] * s[:k_pc]) @ vt[:k_pc, :]
            p_prior_mat = np.clip(0.70 * (p_global[None, :] + recon) + 0.30 * p_global[None, :], 0.01, 0.99)
        except np.linalg.LinAlgError:
            pass

    def _eval_row(i: int) -> Optional[Tuple[int, np.ndarray, np.ndarray]]:
        cy = cytotypes[i]
        ploidy_p = _CYTO_TO_PLOIDY.get(str(cy or "").strip().lower())
        if ploidy_p is None and fallback_ploidies is not None and i < len(fallback_ploidies):
            if (fb := _parse_int_ploidy(fallback_ploidies[i])) in (2, 3, 4, 6, 8): ploidy_p = int(fb)
        ploidy_p = ploidy_p or 2
        ks = np.arange(ploidy_p + 1, dtype=np.float64); ratios_k = ks / float(ploidy_p)
        ek = np.clip((1.0 - eps) * ratios_k + eps * (1.0 - ratios_k), 1e-5, 1.0 - 1e-5)
        log_comb = np.log(np.asarray([comb(ploidy_p, int(k)) for k in ks], dtype=np.float64))
        nr, na = ref_sub[i, :].astype(np.float64), alt_sub[i, :].astype(np.float64)
        called = np.isfinite(dosage_sub[i, :]) & np.isfinite(nr) & np.isfinite(na) & ((nr + na) > 0.0)
        if not np.any(called): return None
        p_c = p_prior_mat[i, called][:, None]
        log_post = log_comb[None, :] + ks[None, :] * np.log(p_c) + (ploidy_p - ks[None, :]) * np.log(1.0 - p_c) + _bb_logpmf(na[called][:, None], nr[called][:, None], ek[None, :], overdispersion_tau)
        log_post -= np.max(log_post, axis=1, keepdims=True); w = np.exp(log_post); w /= np.sum(w, axis=1, keepdims=True)
        return i, called, np.sum(w * ratios_k[None, :], axis=1).astype(np.float32)

    n_w = min(resolve_max_workers(), n_s) if (n_s >= 16 and n_l >= 5000) else 1
    if n_w > 1:
        with ThreadPoolExecutor(max_workers=n_w) as pool: row_res = list(pool.map(_eval_row, range(len(cytotypes))))
    else: row_res = [_eval_row(i) for i in range(len(cytotypes))]
    for item in row_res:
        if item is not None: out[item[0], item[1]] = item[2]

    return np.clip(out, 0.0, 1.0)

