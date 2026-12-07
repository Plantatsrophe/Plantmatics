#!/usr/bin/env python3
"""Prior-free OOF calibration, Bayes factor likelihood removal, and OAS rare-taxon alerts for Step 04."""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp


def _fit_temperature(P: np.ndarray, y: np.ndarray, class_balanced: bool = False) -> float:
    """Fit scalar softmax temperature minimizing empirical NLL on training folds (Guo et al. 2017)."""
    if len(y) < 10:
        return 1.0
    lp = np.log(np.clip(P, 1e-12, 1.0))
    idx = np.arange(len(y))
    if class_balanced:
        counts = np.bincount(y, minlength=P.shape[1]).astype(np.float64)
        sw = 1.0 / np.maximum(counts[y], 1.0)
        sw *= float(len(y)) / max(float(np.sum(sw)), 1e-12)
    else:
        sw = np.ones(len(y), dtype=np.float64)

    def _nll(t: float) -> float:
        z = lp / t
        z -= logsumexp(z, axis=1, keepdims=True)
        return float(-np.sum(sw * z[idx, y]) / max(float(np.sum(sw)), 1e-12))

    res = minimize_scalar(_nll, bounds=(0.25, 4.0), method="bounded")
    return float(res.x) if res.success and math.isfinite(res.x) else 1.0


def _apply_temperature(P: np.ndarray, temp: float) -> np.ndarray:
    """Apply positive temperature scaling to a probability matrix."""
    z = np.log(np.clip(P, 1e-12, 1.0)) / max(float(temp), 1e-3)
    z -= logsumexp(z, axis=1, keepdims=True)
    return np.exp(z)


def _calibrate_oof_and_all(
    P_oof: np.ndarray,
    P_all: np.ndarray,
    act_idx: np.ndarray,
    y_act: np.ndarray,
    splits: List[Tuple[np.ndarray, np.ndarray]],
    valid_mask: Optional[np.ndarray] = None,
    class_balanced: bool = False,
) -> Tuple[np.ndarray, np.ndarray]:
    """Apply strictly leave-one-fold-out temperature scaling to active OOF and full scaling to passive rows."""
    P_oof_c, P_all_c = P_oof.copy(), P_all.copy()
    v_oof = np.all(np.isfinite(P_oof), axis=1) if valid_mask is None else valid_mask[act_idx]
    v_all = np.all(np.isfinite(P_all), axis=1) if valid_mask is None else valid_mask
    for tr, te in splits:
        tr_v, te_v = tr[v_oof[tr]], te[v_oof[te]]
        if len(te_v) > 0:
            P_oof_c[te_v] = _apply_temperature(P_oof[te_v], _fit_temperature(P_oof[tr_v], y_act[tr_v], class_balanced=class_balanced))
    if np.any(v_all):
        P_all_c[v_all] = _apply_temperature(P_all[v_all], _fit_temperature(P_oof[v_oof], y_act[v_oof], class_balanced=class_balanced))
    P_all_c[act_idx[v_oof]] = P_oof_c[v_oof]
    return P_oof_c, P_all_c


def compute_class_priors(y_act: np.ndarray, n_classes: int, alpha: float) -> np.ndarray:
    """Compute tempered class prior pi_k proportional to n_k^alpha (uniform when alpha <= 0)."""
    counts = np.bincount(y_act, minlength=int(n_classes)).astype(np.float64)
    present = counts > 0.0
    if not np.any(present):
        return np.full(int(n_classes), 1.0 / max(int(n_classes), 1), dtype=np.float64)
    if not math.isfinite(float(alpha)) or float(alpha) <= 0.0:
        pi = np.where(present, 1.0, 0.0)
    else:
        pi = np.where(present, np.power(np.maximum(counts, 1.0), float(alpha)), 0.0)
    s = float(np.sum(pi))
    return pi / max(s, 1e-12)


def remove_class_prior(P: np.ndarray, priors: np.ndarray) -> np.ndarray:
    """Divide posterior rows by training prior pi_k and renormalize to obtain prior-free likelihood shares."""
    out = np.full_like(P, np.nan, dtype=np.float64)
    valid = np.all(np.isfinite(P), axis=1) & (np.sum(P, axis=1) > 1e-9)
    if not np.any(valid):
        return out
    p_pos = priors > 1e-12
    inv_pi = np.where(p_pos, 1.0 / np.maximum(priors, 1e-12), 0.0)
    raw = np.clip(P[valid], 1e-12, 1.0) * inv_pi[None, :]
    if not np.any(p_pos):
        raw = np.clip(P[valid], 1e-12, 1.0)
    row_s = np.sum(raw, axis=1, keepdims=True)
    ok_s = row_s[:, 0] > 1e-15
    normed = np.where(ok_s[:, None], raw / np.maximum(row_s, 1e-15), 1.0 / max(P.shape[1], 1))
    out[valid] = normed
    return out


def build_prior_free_ensemble(
    P_hgb_all: np.ndarray,
    P_lda_all: Optional[np.ndarray],
    valid_lda: Optional[np.ndarray],
    act_idx: np.ndarray,
    y_act: np.ndarray,
    n_classes: int,
    hgb_alpha: float = 0.50,
    lda_active_alpha: float = 0.0,
    lda_passive_alpha: float = 0.50,
    blend_w: float = 0.65,
    P_hgb_oof: Optional[np.ndarray] = None,
    splits: Optional[List[Tuple[np.ndarray, np.ndarray]]] = None,
) -> Dict[str, np.ndarray]:
    """Strip exact raw training priors FIRST, then temperature-calibrate prior-free likelihoods before blending."""
    n_all = P_hgb_all.shape[0]
    pi_hgb = compute_class_priors(y_act, n_classes, hgb_alpha)
    P_hgb_pf = remove_class_prior(P_hgb_all, pi_hgb)
    bad_hgb = ~np.all(np.isfinite(P_hgb_pf), axis=1)
    if np.any(bad_hgb):
        P_hgb_pf[bad_hgb] = 1.0 / max(int(n_classes), 1)
    if P_hgb_oof is not None and splits:
        P_hgb_oof_pf = remove_class_prior(P_hgb_oof, pi_hgb)
        bad_oof = ~np.all(np.isfinite(P_hgb_oof_pf), axis=1)
        if np.any(bad_oof):
            P_hgb_oof_pf[bad_oof] = 1.0 / max(int(n_classes), 1)
        _, P_hgb_pf = _calibrate_oof_and_all(P_hgb_oof_pf, P_hgb_pf, act_idx, y_act, splits, class_balanced=False)

    P_lda_pf = np.full((n_all, int(n_classes)), np.nan, dtype=np.float64)
    has_lda = P_lda_all is not None and valid_lda is not None and bool(np.any(valid_lda))
    if has_lda:
        assert P_lda_all is not None and valid_lda is not None
        is_act = np.zeros(n_all, dtype=bool)
        is_act[act_idx] = True
        act_v = valid_lda & is_act
        pas_v = valid_lda & ~is_act
        if np.any(act_v):
            P_lda_pf[act_v] = remove_class_prior(P_lda_all[act_v], compute_class_priors(y_act, n_classes, lda_active_alpha))
        if np.any(pas_v):
            P_lda_pf[pas_v] = remove_class_prior(P_lda_all[pas_v], compute_class_priors(y_act, n_classes, lda_passive_alpha))
        if splits and int(np.sum(valid_lda[act_idx])) >= 10:
            _, P_lda_pf = _calibrate_oof_and_all(P_lda_pf[act_idx], P_lda_pf, act_idx, y_act, splits, valid_mask=valid_lda, class_balanced=False)
        ok_lda_pf = np.all(np.isfinite(P_lda_pf), axis=1)
        P_pf_all = np.where(ok_lda_pf[:, None], float(blend_w) * P_hgb_pf + (1.0 - float(blend_w)) * np.nan_to_num(P_lda_pf, nan=0.0), P_hgb_pf)
    else:
        P_pf_all = P_hgb_pf.copy()

    P_pf_all = np.clip(P_pf_all, 1e-12, 1.0)
    P_pf_all /= np.sum(P_pf_all, axis=1, keepdims=True)
    return {"P_pf_all": P_pf_all, "P_hgb_pf": P_hgb_pf, "P_lda_pf": P_lda_pf}


def compute_rare_taxon_lr_alerts(
    P_rda_all: np.ndarray,
    ens_top: np.ndarray,
    y_act: np.ndarray,
    act_idx: np.ndarray,
    rare_cls_idx: Sequence[int],
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute calibrated OAS-Shrinkage Rare-Taxon Likelihood Ratio alerts bounded to empirical OOF FPR <= 0.05."""
    n_all = P_rda_all.shape[0]
    rare_alert = np.zeros(n_all, dtype=np.int32)
    rare_lr = np.ones(n_all, dtype=np.float64)
    rare_list = list(rare_cls_idx)
    if not rare_list:
        return rare_alert, rare_lr
    r_mat = P_rda_all[:, rare_list]
    best_r_loc = np.argmax(r_mat, axis=1)
    best_r_cls = np.array([rare_list[j] for j in best_r_loc], dtype=np.int32)
    p_r_all = r_mat[np.arange(n_all), best_r_loc]
    p_prim_all = P_rda_all[np.arange(n_all), ens_top]
    lr_raw = np.minimum(p_r_all / np.maximum(p_prim_all, 1e-6), 9999.0)
    rare_lr = np.round(lr_raw, 4)
    non_rare_a = ~np.isin(y_act, rare_list)
    lr_thr, p_thr = 15.0, 0.80
    if int(np.sum(non_rare_a)) >= 20:
        nr_idx = act_idx[non_rare_a]
        nr_cand = best_r_cls[nr_idx] != ens_top[nr_idx]
        if float(np.mean(nr_cand & (p_r_all[nr_idx] >= p_thr) & (lr_raw[nr_idx] >= lr_thr))) > 0.05:
            lr_thr = max(lr_thr, float(np.quantile(lr_raw[nr_idx], 0.96)))
            p_thr = max(p_thr, float(np.quantile(p_r_all[nr_idx], 0.96)))
    rare_alert = ((best_r_cls != ens_top) & (p_r_all >= p_thr) & (lr_raw >= lr_thr)).astype(np.int32)
    return rare_alert, rare_lr


__all__ = (
    "_fit_temperature",
    "_apply_temperature",
    "_calibrate_oof_and_all",
    "compute_class_priors",
    "remove_class_prior",
    "build_prior_free_ensemble",
    "compute_rare_taxon_lr_alerts",
)
