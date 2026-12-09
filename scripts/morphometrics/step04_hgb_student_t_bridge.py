#!/usr/bin/env python3
"""Step 04 Hybrid Python Companion: Native-NaN HGB + FriedmanRDA + Student-t ECM."""

from __future__ import annotations

import argparse, json, math, warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from sklearn.covariance import OAS
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from scripts.morphometrics.step04_hgb_parallel_utils import _fit_hgb_model, dispatch_step04_classify_tasks
from scripts.morphometrics.step04_prior_free_bf_utils import (
    _apply_temperature,
    _calibrate_oof_and_all,
    _fit_temperature,
    build_prior_free_ensemble,
    compute_rare_taxon_lr_alerts,
)
from scripts.morphometrics.step04_student_t_gmm import run_student_t_ecm_file


def _cramers_v_inst_eco(inst_v: np.ndarray, eco_v: np.ndarray) -> float:
    ok = np.array([bool(i) and bool(e) and e.lower() not in ("na", "unknown", "unassigned") for i, e in zip(inst_v, eco_v)], dtype=bool)
    if int(np.sum(ok)) < 12:
        return 0.0
    tab = pd.crosstab(inst_v[ok], eco_v[ok]).to_numpy(dtype=np.float64)
    tab = tab[tab.sum(axis=1) >= 2]
    tab = tab[:, tab.sum(axis=0) >= 1] if tab.shape[0] >= 2 else tab
    if tab.shape[0] < 2 or tab.shape[1] < 2:
        return 0.0
    n_t = float(tab.sum())
    exp_t = np.outer(tab.sum(axis=1), tab.sum(axis=0)) / max(n_t, 1.0)
    chi2 = float(np.sum(np.where(exp_t > 1e-9, ((tab - exp_t) ** 2) / np.maximum(exp_t, 1e-9), 0.0)))
    return math.sqrt(chi2 / max(1.0, n_t * float(min(tab.shape[0], tab.shape[1]) - 1)))


def _fit_eb_visual_offsets(
    X_tr: np.ndarray, y_tr: np.ndarray, inst_tr: np.ndarray, vis_idx: Sequence[int],
    min_inst_n: int = 8, ecoregion_tr: Optional[np.ndarray] = None,
) -> Dict[int, Dict[str, float]]:
    """Estimate fold-internal Empirical Bayes institutional offsets stratified by (ecoregion, institutionCode) when cramers_v < 0.45."""
    offsets: Dict[int, Dict[str, float]] = {}
    if not vis_idx or X_tr.shape[0] < 15:
        return offsets
    valid_inst = np.array([isinstance(s, str) and len(s.strip()) > 0 for s in inst_tr], dtype=bool)
    if int(np.sum(valid_inst)) < 12 or len(np.unique(inst_tr[valid_inst])) < 2:
        return offsets
    eco_clean = np.array([str(e).strip() if e is not None else "" for e in ecoregion_tr], dtype=object) if ecoregion_tr is not None else np.full(len(inst_tr), "", dtype=object)
    if _cramers_v_inst_eco(inst_tr[valid_inst], eco_clean[valid_inst]) >= 0.45:
        return offsets
    u_inst, u_sp = np.unique(inst_tr[valid_inst]), np.unique(y_tr[valid_inst])
    for j in vis_idx:
        col = X_tr[:, j]
        ok = valid_inst & np.isfinite(col)
        if int(np.sum(ok)) < 12 or float(np.nanvar(col[ok])) <= 1e-10:
            continue
        yi, si, ii, ei = col[ok], y_tr[ok], inst_tr[ok], eco_clean[ok]
        sp_mu = {sp: float(np.mean(yi[si == sp])) for sp in u_sp if np.any(si == sp)}
        st_keys = np.array([f"{s}||{e}" if (e and e.lower() not in ("na", "unknown", "unassigned")) else "" for s, e in zip(si, ei)], dtype=object)
        st_mu = {sk: float(np.mean(yi[st_keys == sk])) for sk in np.unique(st_keys) if sk and int(np.sum(st_keys == sk)) >= 3 and len(np.unique(ii[st_keys == sk])) >= 2}
        resid = np.array([yi[k] - st_mu.get(st_keys[k], sp_mu.get(si[k], 0.0)) for k in range(len(yi))], dtype=np.float64)
        d_raw = {str(ik): float(np.mean(resid[ii == ik])) for ik in u_inst if int(np.sum(ii == ik)) >= 2}
        n_map = {str(ik): int(np.sum(ii == ik)) for ik in u_inst if int(np.sum(ii == ik)) >= 2}
        if len(d_raw) < 2:
            continue
        s2 = float(np.var(resid))
        elig = [k for k, nk in n_map.items() if nk >= min_inst_n] or list(d_raw.keys())
        tau2 = max(0.0, float(np.var([d_raw[k] for k in elig])) - float(np.mean([s2 / max(n_map[k], 1) for k in elig])))
        if tau2 <= 1e-9 or not math.isfinite(tau2):
            continue
        eb_map = {k: float(v * (tau2 / (tau2 + s2 / max(n_map[k], 1))) * min(1.0, n_map[k] / float(min_inst_n))) for k, v in d_raw.items()}
        mean_off = float(np.mean(list(eb_map.values())))
        offsets[j] = {k: v - mean_off for k, v in eb_map.items()}
    return offsets


def _apply_eb_visual_offsets(X: np.ndarray, inst: np.ndarray, offsets: Dict[int, Dict[str, float]]) -> np.ndarray:
    """Apply pre-fitted fold-internal EB visual offsets to a matrix copy."""
    X_out = X.copy()
    for j, off_map in offsets.items():
        col = X_out[:, j]
        for i in range(len(col)):
            if math.isfinite(col[i]) and inst[i] in off_map:
                col[i] -= off_map[inst[i]]
    return X_out


def _tempered_sample_weights(y_int: np.ndarray, base_w: np.ndarray, n_classes: int, alpha: float = 0.25) -> np.ndarray:
    """Scale sample weights so class total mass follows bounded n_k^alpha (max 5:1 class-mass ratio)."""
    w = np.where(np.isfinite(base_w) & (base_w > 0.0), base_w, 1.0).astype(np.float64)
    out = w.copy()
    counts = np.bincount(y_int, minlength=n_classes).astype(np.float64)
    w_sums = np.array([float(np.sum(w[y_int == k])) for k in range(n_classes)], dtype=np.float64)
    pos = counts > 0
    if int(np.sum(pos)) < 2:
        return out
    tgt = np.where(pos, np.power(np.maximum(counts, 1.0), float(alpha)), 0.0)
    if float(alpha) > 0.0 and float(np.max(tgt)) > 0.0:
        tgt = np.where(pos, np.maximum(tgt, float(np.max(tgt)) / 5.0), 0.0)
    tgt *= float(np.sum(w)) / max(float(np.sum(tgt)), 1e-12)
    for k in range(n_classes):
        if counts[k] > 0 and w_sums[k] > 1e-12:
            out[y_int == k] *= tgt[k] / w_sums[k]
    return out


class FriedmanRDA:
    """OAS-regularized shrunk discriminant analysis with uniform prior for calibrated rare-taxon scoring."""

    def __init__(self, lam: float = 0.85, gamma: float = 0.20) -> None:
        self.lam, self.gamma, self.n_classes_ = float(lam), float(gamma), 0
        self.mu_: Optional[np.ndarray] = None
        self.col_med_: Optional[np.ndarray] = None
        self.col_sd_: Optional[np.ndarray] = None
        self.inv_cov_: List[np.ndarray] = []
        self.logdet_, self.present_ = np.array([]), np.array([], dtype=bool)

    def _prep(self, X: np.ndarray, fit: bool = False) -> np.ndarray:
        Xm = X.astype(np.float64, copy=True)
        if fit:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med = np.nanmedian(Xm, axis=0)
            self.col_med_ = np.where(np.isfinite(med), med, 0.0)
        assert self.col_med_ is not None
        Xm = np.where(np.isfinite(Xm), Xm, self.col_med_)
        if fit:
            sd = np.std(Xm, axis=0)
            self.col_sd_ = np.where(np.isfinite(sd) & (sd > 1e-6), sd, 1.0)
        assert self.col_sd_ is not None
        return (Xm - self.col_med_) / self.col_sd_

    def fit(self, X: np.ndarray, y: np.ndarray, n_classes: int) -> "FriedmanRDA":
        Xs = self._prep(X, fit=True)
        n, p = Xs.shape
        self.n_classes_, self.mu_ = int(n_classes), np.zeros((n_classes, p), dtype=np.float64)
        self.present_, n_ks = np.zeros(n_classes, dtype=bool), np.zeros(n_classes, dtype=np.float64)
        S_list: List[Optional[np.ndarray]] = [None] * n_classes
        xc_parts: List[np.ndarray] = []
        for k in range(n_classes):
            Xk = Xs[y == k]
            n_ks[k] = float(Xk.shape[0])
            if Xk.shape[0] == 0:
                continue
            self.present_[k], self.mu_[k] = True, np.mean(Xk, axis=0)
            dx = Xk - self.mu_[k]
            xc_parts.append(dx)
            if Xk.shape[0] >= max(8, p + 2):
                S_list[k] = (dx.T @ dx) / float(max(1, Xk.shape[0] - 1))
        X_cent = np.vstack(xc_parts) if xc_parts else Xs
        try:
            S_pool = OAS(assume_centered=True).fit(X_cent).covariance_
        except Exception:
            S_pool = (X_cent.T @ X_cent) / float(max(1, n - n_classes))
        tr_pool, I_p = float(np.trace(S_pool)) / max(p, 1), np.eye(p, dtype=np.float64)
        self.inv_cov_, self.logdet_ = [], np.zeros(n_classes, dtype=np.float64)
        for k in range(n_classes):
            Sk = S_list[k] if S_list[k] is not None else S_pool
            lam_k = max(self.lam, float(p + 10) / float(p + 10 + max(n_ks[k], 1.0)))
            S_l = (1.0 - lam_k) * Sk + lam_k * S_pool
            S_reg = 0.5 * ((1.0 - self.gamma) * (S_l + S_l.T) + 2.0 * self.gamma * max(float(np.trace(S_l)) / max(p, 1), tr_pool, 1e-4) * I_p) + 1e-5 * I_p
            sign, ld = np.linalg.slogdet(S_reg)
            if sign <= 0 or not math.isfinite(ld):
                S_reg = np.diag(np.maximum(np.diag(S_reg), 1e-3))
                _, ld = np.linalg.slogdet(S_reg)
            self.inv_cov_.append(np.linalg.pinv(S_reg))
            self.logdet_[k] = float(ld)
        return self

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        assert self.mu_ is not None
        Xs = self._prep(X, fit=False)
        ll = np.full((Xs.shape[0], self.n_classes_), -1e9, dtype=np.float64)
        for k in range(self.n_classes_):
            if self.present_[k]:
                dx = Xs - self.mu_[k]
                ll[:, k] = -0.5 * (self.logdet_[k] + np.maximum(np.sum((dx @ self.inv_cov_[k]) * dx, axis=1), 0.0))
        ll -= logsumexp(ll, axis=1, keepdims=True)
        return np.exp(ll)


def _build_group_splits(
    y_int: np.ndarray, groups: np.ndarray, n_splits: int = 5, seed: int = 42,
    gathering_groups: Optional[np.ndarray] = None,
) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Build decoupled k=5 block splits: multi-block species keep whole-block holdouts; single-block endemics split by gathering."""
    n_obs = len(y_int)
    u_grp = np.unique(groups)
    k_eff = min(int(n_splits), max(2, len(u_grp)))
    if n_obs < 4 or k_eff < 2:
        skf = StratifiedKFold(n_splits=2, shuffle=True, random_state=seed)
        return list(skf.split(np.zeros_like(y_int), y_int))
    rng = np.random.default_rng(int(seed))
    fold_id = np.full(n_obs, -1, dtype=np.int32)
    if len(u_grp) >= k_eff:
        try:
            sgkf = StratifiedGroupKFold(n_splits=k_eff, shuffle=True, random_state=seed)
            for fi, (_, te) in enumerate(sgkf.split(np.zeros_like(y_int), y_int, groups)):
                fold_id[te] = fi
        except Exception:
            fold_id[:] = -1
    if np.any(fold_id < 0):
        ord_g = sorted(u_grp, key=lambda g: int(np.sum(groups == g)), reverse=True)
        for gi, gval in enumerate(ord_g):
            fold_id[groups == gval] = gi % k_eff
    for c in np.unique(y_int):
        c_idx = np.where(y_int == c)[0]
        if len(c_idx) >= 2 and len(np.unique(fold_id[c_idx])) < 2:
            if gathering_groups is not None:
                g_c = gathering_groups[c_idx]; u_gc = np.unique(g_c)
                if len(u_gc) >= 2:
                    perm_g = rng.permutation(u_gc); k_c = min(k_eff, len(perm_g))
                    for j, g_key in enumerate(perm_g):
                        fold_id[c_idx[g_c == g_key]] = j % k_c
                    continue
            perm = rng.permutation(c_idx); k_c = min(k_eff, len(perm))
            for j, r_i in enumerate(perm):
                fold_id[r_i] = j % k_c
    splits = [(tr, te) for fi in range(k_eff) for tr, te in [(np.where(fold_id != fi)[0], np.where(fold_id == fi)[0])] if len(tr) > 0 and len(te) > 0]
    if len(splits) >= 2:
        return splits
    return list(StratifiedKFold(n_splits=max(2, min(int(n_splits), int(np.max(np.bincount(y_int))))), shuffle=True, random_state=seed).split(np.zeros_like(y_int), y_int))


def run_classify_mode(args: argparse.Namespace) -> None:
    """Run hybrid HGB + FriedmanRDA + LOIO benchmark companion for Step 04."""
    meta = json.loads(Path(args.meta_json).read_text(encoding="utf-8"))
    df = pd.read_csv(args.input_csv, low_memory=False)
    n_all = len(df)
    classes: List[str] = list(meta["classes"])
    g_cnt = len(classes)
    cls_to_i = {c: i for i, c in enumerate(classes)}
    feat_cols: List[str] = [c for c in meta["hgb_cols"] if c in df.columns]
    core_cols: List[str] = [c for c in meta["core_cols"] if c in df.columns]
    raw_vc = meta.get("vis_cols", [])
    vis_cols_set = {raw_vc} if isinstance(raw_vc, str) else set(raw_vc or [])
    eb_already_applied = bool(meta.get("eb_already_applied", False))
    vis_idx = [] if eb_already_applied else [i for i, c in enumerate(feat_cols) if c in vis_cols_set]
    core_vis_idx = [] if eb_already_applied else [i for i, c in enumerate(core_cols) if c in vis_cols_set]
    alpha = min(float(meta.get("prior_alpha", 0.25)), 0.25)
    seed = int(meta.get("seed", 42))
    blend_w = float(meta.get("hgb_blend_weight", 0.65))
    rare_n_max = int(meta.get("rare_taxon_n_max", 100))

    act_mask = df["is_active"].fillna(False).astype(bool).to_numpy()
    y_str = df["species_standardized"].astype(str).to_numpy()
    w_all = pd.to_numeric(df["eff_weight"], errors="coerce").fillna(1.0).to_numpy(dtype=np.float64)
    inst_all = df["institutionCode"].fillna("").astype(str).str.strip().to_numpy()
    grp_spatial = df["spatial_block_id"].fillna("UNK").astype(str).to_numpy()
    eco_all = df["regional_group"].fillna("").astype(str).str.strip().to_numpy() if "regional_group" in df.columns else None
    grp_gathering: Optional[np.ndarray] = None
    if "exsiccatae_key" in df.columns or "catalogNumber" in df.columns:
        ex_s = df["exsiccatae_key"].fillna("").astype(str).str.strip() if "exsiccatae_key" in df.columns else pd.Series("", index=df.index)
        cat_s = df["catalogNumber"].fillna("").astype(str).str.strip() if "catalogNumber" in df.columns else pd.Series("", index=df.index)
        bad_ex = ex_s.str.lower().isin({"", "na", "nan", "none", "null", "unknown"})
        grp_gathering = np.where(~bad_ex, "EXS__" + ex_s.to_numpy(), np.where(cat_s != "", "CAT__" + cat_s.to_numpy(), np.array([f"ROW__{i}" for i in range(n_all)]))).astype(object)

    X_full = df[feat_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    X_core = df[core_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64) if core_cols else X_full
    act_idx = np.where(act_mask & np.isin(y_str, classes))[0]
    y_act = np.array([cls_to_i[s] for s in y_str[act_idx]], dtype=np.int32)
    counts_cls = np.bincount(y_act, minlength=g_cnt)
    rare_cls_idx = [k for k in range(g_cnt) if 0 < counts_cls[k] < rare_n_max]

    # 1. Exact R spatial-deme fold alignment when fold_id is supplied; fallback to decoupled 5-fold block CV
    sp_splits: List[Tuple[np.ndarray, np.ndarray]] = []
    if "fold_id" in df.columns:
        f_raw = pd.to_numeric(df["fold_id"], errors="coerce").fillna(-1).to_numpy(dtype=np.int32)[act_idx]
        u_f = sorted(int(v) for v in np.unique(f_raw) if v >= 0)
        cand_sp = [(np.where(f_raw != fi)[0], np.where(f_raw == fi)[0]) for fi in u_f]
        cand_sp = [(tr, te) for tr, te in cand_sp if len(tr) >= g_cnt and len(te) > 0]
        if len(cand_sp) >= 2:
            sp_splits = cand_sp
    if not sp_splits:
        sp_splits = _build_group_splits(y_act, grp_spatial[act_idx], n_splits=5, seed=seed, gathering_groups=grp_gathering[act_idx] if grp_gathering is not None else None)
    P_hgb_oof = np.full((len(act_idx), g_cnt), 1.0 / g_cnt, dtype=np.float64)
    P_rda_oof = np.full((len(act_idx), g_cnt), 1.0 / g_cnt, dtype=np.float64)
    tasks: List[Tuple[Any, ...]] = []
    for fi, (tr, te) in enumerate(sp_splits):
        tr_g, te_g = act_idx[tr], act_idx[te]
        eco_tr = eco_all[tr_g] if eco_all is not None else None
        tasks.append((
            "spatial", te, X_full[tr_g], X_full[te_g], X_core[tr_g], X_core[te_g],
            y_str[tr_g], y_act[tr], w_all[tr_g], inst_all[tr_g], inst_all[te_g],
            eco_tr, vis_idx, core_vis_idx, g_cnt, alpha, seed + fi,
        ))

    # 2. 5-fold Leave-One-Institution-Group-Out (LOIO) CV
    loio_acc, loio_bal, loio_f1, loio_k = float("nan"), float("nan"), float("nan"), 0
    inst_ok = np.array([len(s) > 0 for s in inst_all[act_idx]], dtype=bool)
    sub_i: Optional[np.ndarray] = None
    P_loio: Optional[np.ndarray] = None
    if len(np.unique(inst_all[act_idx[inst_ok]])) >= 5 and int(np.sum(inst_ok)) >= 40:
        sub_i = np.where(inst_ok)[0]
        loio_splits = _build_group_splits(y_act[sub_i], inst_all[act_idx[sub_i]], n_splits=5, seed=seed + 101, gathering_groups=grp_gathering[act_idx[sub_i]] if grp_gathering is not None else None)
        loio_k = len(loio_splits)
        P_loio = np.full((len(sub_i), g_cnt), 1.0 / g_cnt, dtype=np.float64)
        for fi, (tr_s, te_s) in enumerate(loio_splits):
            tr_g, te_g = act_idx[sub_i[tr_s]], act_idx[sub_i[te_s]]
            eco_tr = eco_all[tr_g] if eco_all is not None else None
            tasks.append((
                "loio", te_s, X_full[tr_g], X_full[te_g], y_str[tr_g], y_act[sub_i[tr_s]],
                w_all[tr_g], inst_all[tr_g], inst_all[te_g], eco_tr, vis_idx, g_cnt, alpha, seed + 101 + fi,
            ))

    # 3. Dispatch all spatial CV, LOIO CV, and full active fits in one bounded parallel wave
    eco_act = eco_all[act_idx] if eco_all is not None else None
    tasks.append(("full_hgb", act_idx, X_full, y_str[act_idx], y_act, w_all[act_idx], inst_all, eco_act, vis_idx, g_cnt, alpha, seed + 777))
    tasks.append(("full_rda", act_idx, X_core, y_str[act_idx], y_act, inst_all, eco_act, core_vis_idx, g_cnt))
    P_hgb_all = np.zeros((n_all, g_cnt), dtype=np.float64)
    P_rda_all = np.zeros((n_all, g_cnt), dtype=np.float64)
    for kind, idx_out, p1, p2 in dispatch_step04_classify_tasks(tasks, n_active=len(act_idx), cli_threads=getattr(args, "threads", None)):
        if kind == "spatial":
            P_hgb_oof[idx_out] = p1
            P_rda_oof[idx_out] = p2
        elif kind == "loio" and P_loio is not None:
            P_loio[idx_out] = p1
        elif kind == "full_hgb":
            P_hgb_all = p1
        elif kind == "full_rda":
            P_rda_all = p1

    pred_sp = np.argmax(P_hgb_oof, axis=1)
    sp_acc, sp_bal = float(accuracy_score(y_act, pred_sp)), float(balanced_accuracy_score(y_act, pred_sp))
    sp_f1 = float(f1_score(y_act, pred_sp, average="macro", zero_division=0))
    if sub_i is not None and P_loio is not None:
        pred_loio = np.argmax(P_loio, axis=1)
        loio_acc, loio_bal = float(accuracy_score(y_act[sub_i], pred_loio)), float(balanced_accuracy_score(y_act[sub_i], pred_loio))
        loio_f1 = float(f1_score(y_act[sub_i], pred_loio, average="macro", zero_division=0))
    P_hgb_oof_raw, P_hgb_all_raw = P_hgb_oof.copy(), P_hgb_all.copy()
    P_hgb_oof, P_hgb_all = _calibrate_oof_and_all(P_hgb_oof, P_hgb_all, act_idx, y_act, sp_splits)
    P_rda_oof, P_rda_all = _calibrate_oof_and_all(P_rda_oof, P_rda_all, act_idx, y_act, sp_splits)

    lda_cols = [f"lda_p_{k}" for k in range(g_cnt)]
    P_lda_raw: Optional[np.ndarray] = None
    P_lda: Optional[np.ndarray] = None
    valid_lda: Optional[np.ndarray] = None
    if all(c in df.columns for c in lda_cols):
        P_lda_raw = df[lda_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
        P_lda = P_lda_raw.copy()
        valid_lda = np.all(np.isfinite(P_lda), axis=1) & (np.sum(P_lda, axis=1) > 0.5)
        if int(np.sum(valid_lda[act_idx])) >= 10:
            _, P_lda = _calibrate_oof_and_all(P_lda[act_idx], P_lda, act_idx, y_act, sp_splits, valid_mask=valid_lda)
        P_ens = np.where(valid_lda[:, None], blend_w * P_hgb_all + (1.0 - blend_w) * np.nan_to_num(P_lda, nan=0.0), P_hgb_all)
    else:
        P_ens = P_hgb_all.copy()
    P_ens = np.clip(P_ens, 1e-12, 1.0)
    P_ens /= np.sum(P_ens, axis=1, keepdims=True)
    is_oof_cal = np.zeros(n_all, dtype=np.int32)
    is_oof_cal[act_idx] = 1

    lda_act_alpha = float(meta.get("lda_active_alpha", 0.0))
    lda_pas_alpha = float(meta.get("lda_passive_alpha", alpha))
    pf_res = build_prior_free_ensemble(
        P_hgb_all_raw, P_lda_raw, valid_lda, act_idx, y_act, g_cnt,
        hgb_alpha=alpha, lda_active_alpha=lda_act_alpha, lda_passive_alpha=lda_pas_alpha, blend_w=blend_w,
        P_hgb_oof=P_hgb_oof_raw, splits=sp_splits,
    )
    P_pf_all, P_hgb_pf, P_lda_pf = pf_res["P_pf_all"], pf_res["P_hgb_pf"], pf_res["P_lda_pf"]

    ens_top = np.argmax(P_ens, axis=1)
    hgb_top = np.argmax(P_hgb_all, axis=1)
    rda_top = np.argmax(P_rda_all, axis=1)
    pf_hgb_top = np.argmax(P_hgb_pf, axis=1)
    ok_lda_pf = np.all(np.isfinite(P_lda_pf), axis=1)
    pf_lda_top = np.where(ok_lda_pf, np.argmax(np.nan_to_num(P_lda_pf, nan=-1.0), axis=1), -1)
    pf_lda_tx = [classes[i] if i >= 0 else "" for i in pf_lda_top]
    pf_lda_pr = np.where(ok_lda_pf, P_lda_pf[np.arange(n_all), np.maximum(pf_lda_top, 0)], np.nan)
    rare_alert, rare_lr = compute_rare_taxon_lr_alerts(P_rda_all, ens_top, y_act, act_idx, rare_cls_idx)

    P_ens_oof = np.full((n_all, g_cnt), np.nan, dtype=np.float64)
    P_ens_oof[act_idx] = P_ens[act_idx]
    out_dict: Dict[str, Any] = {
        "hgb_predicted_taxon": [classes[i] for i in hgb_top], "hgb_posterior_prob": np.round(P_hgb_all[np.arange(n_all), hgb_top], 5),
        "pf_hgb_predicted_taxon": [classes[i] for i in pf_hgb_top], "pf_hgb_posterior_prob": np.round(P_hgb_pf[np.arange(n_all), pf_hgb_top], 5),
        "pf_lda_predicted_taxon": pf_lda_tx, "pf_lda_posterior_prob": np.round(pf_lda_pr, 5),
        "ens_predicted_taxon": [classes[i] for i in ens_top], "ens_posterior_prob": np.round(P_ens[np.arange(n_all), ens_top], 5),
        "complex_local_taxon": [classes[i] for i in rda_top], "rare_taxon_lr_alert": rare_alert, "rare_taxon_lr_score": np.round(rare_lr, 4),
        "is_oof_calibrated": is_oof_cal,
    }
    for k in range(g_cnt):
        out_dict[f"ens_p_{k}"] = np.round(P_ens[:, k], 6)
        out_dict[f"oof_ens_p_{k}"] = np.round(P_ens_oof[:, k], 6)
        out_dict[f"pf_p_{k}"] = np.round(P_pf_all[:, k], 6)
    pd.DataFrame(out_dict).to_csv(args.output_csv, index=False)

    summary = {
        "morph_spatial_cv_acc": round(sp_acc, 4), "morph_spatial_bal_acc": round(sp_bal, 4), "morph_spatial_macro_f1": round(sp_f1, 4),
        "morph_loio_cv_acc": round(loio_acc, 4) if math.isfinite(loio_acc) else None, "morph_loio_bal_acc": round(loio_bal, 4) if math.isfinite(loio_bal) else None,
        "morph_loio_macro_f1": round(loio_f1, 4) if math.isfinite(loio_f1) else None, "n_active": int(len(act_idx)), "n_hgb_features": int(len(feat_cols)),
        "n_rare_alerts": int(np.sum(rare_alert)), "n_spatial_folds": int(len(sp_splits)), "n_loio_folds": int(loio_k),
    }
    if args.summary_json:
        Path(args.summary_json).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if args.benchmark_csv:
        bench_rows = [
            {"cv_scheme": f"Spatial_Block_0.5deg_{len(sp_splits)}fold", "overall_acc": round(sp_acc, 4), "balanced_acc": round(sp_bal, 4), "macro_f1": round(sp_f1, 4), "n_eval": int(len(act_idx)), "n_features": int(len(feat_cols))},
            {"cv_scheme": f"Leave_One_Institution_Group_Out_{loio_k or 5}fold", "overall_acc": round(loio_acc, 4) if math.isfinite(loio_acc) else np.nan, "balanced_acc": round(loio_bal, 4) if math.isfinite(loio_bal) else np.nan, "macro_f1": round(loio_f1, 4) if math.isfinite(loio_f1) else np.nan, "n_eval": int(np.sum(inst_ok)), "n_features": int(len(feat_cols))},
        ]
        pd.DataFrame(bench_rows).to_csv(args.benchmark_csv, index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description="Step 04 Hybrid HGB/OAS-RDA & Student-t ECM Companion")
    sub = parser.add_subparsers(dest="cmd", required=True)
    p_cls = sub.add_parser("classify")
    for flag, req in (("--input-csv", True), ("--meta-json", True), ("--output-csv", True), ("--summary-json", False), ("--benchmark-csv", False)):
        p_cls.add_argument(flag, required=req, default="" if not req else None)
    p_cls.add_argument("-j", "--threads", type=int, default=None)
    p_st = sub.add_parser("student_t")
    p_st.add_argument("--input-csv", required=True); p_st.add_argument("--output-json", required=True)
    p_st.add_argument("--max-k", type=int, default=6); p_st.add_argument("--seed", type=int, default=42)
    p_st.add_argument("-j", "--threads", type=int, default=None)
    args = parser.parse_args()
    if args.cmd == "classify":
        run_classify_mode(args)
    else:
        run_student_t_ecm_file(args.input_csv, args.output_json, max_k=int(args.max_k), seed=int(args.seed), threads=args.threads)


if __name__ == "__main__":
    main()
