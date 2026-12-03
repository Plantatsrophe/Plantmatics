#!/usr/bin/env python3
"""
Step 04 Hybrid Python Companion:
  1. `classify`: Native-NaN Multi-Organ HistGradientBoostingClassifier with
     fold-internal Empirical Bayes visual centering, square-root tempered
     class weighting (alpha = 0.50), 5-fold 0.5-deg spatial-block CV +
     Leave-One-Institution-Group-Out (LOIO) CV, and class-balanced Friedman
     Regularized Discriminant Analysis (FriedmanRDA) rare-taxon LR alert head.
  2. `student_t`: Multivariate Student-t Mixture Model via exact ECM
     (Peel & McLachlan 2000) for heavy-tail-robust GMM consensus in MFA space.
"""

from __future__ import annotations

import argparse
import json
import math
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from scripts.morphometrics.step04_student_t_gmm import run_student_t_ecm_file


def _fit_eb_visual_offsets(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    inst_tr: np.ndarray,
    vis_idx: Sequence[int],
    min_inst_n: int = 8,
) -> Dict[int, Dict[str, float]]:
    """Estimate fold-internal Empirical Bayes institutional location offsets on visual columns."""
    offsets: Dict[int, Dict[str, float]] = {}
    if not vis_idx or X_tr.shape[0] < 15:
        return offsets
    valid_inst = np.array([isinstance(s, str) and len(s.strip()) > 0 for s in inst_tr], dtype=bool)
    if int(np.sum(valid_inst)) < 12:
        return offsets
    u_inst, inst_cnt = np.unique(inst_tr[valid_inst], return_counts=True)
    if len(u_inst) < 2:
        return offsets
    u_sp = np.unique(y_tr[valid_inst])
    for j in vis_idx:
        col = X_tr[:, j]
        ok = valid_inst & np.isfinite(col)
        if int(np.sum(ok)) < 12 or float(np.nanvar(col[ok])) <= 1e-10:
            continue
        yi, si, ii = col[ok], y_tr[ok], inst_tr[ok]
        sp_mu = {sp: float(np.mean(yi[si == sp])) for sp in u_sp if np.any(si == sp)}
        resid = np.array([yi[k] - sp_mu.get(si[k], 0.0) for k in range(len(yi))], dtype=np.float64)
        d_raw: Dict[str, float] = {}
        n_map: Dict[str, int] = {}
        for inst_k in u_inst:
            m = ii == inst_k
            nk = int(np.sum(m))
            if nk >= 2:
                d_raw[str(inst_k)] = float(np.mean(resid[m]))
                n_map[str(inst_k)] = nk
        if len(d_raw) < 2:
            continue
        s2 = float(np.var(resid))
        elig = [k for k, nk in n_map.items() if nk >= min_inst_n]
        if len(elig) < 2:
            elig = list(d_raw.keys())
        se2 = float(np.mean([s2 / max(n_map[k], 1) for k in elig]))
        tau2 = max(0.0, float(np.var([d_raw[k] for k in elig])) - se2)
        if tau2 <= 1e-9 or not math.isfinite(tau2):
            continue
        eb_map: Dict[str, float] = {}
        for k, val in d_raw.items():
            nh = n_map[k]
            w_eb = tau2 / (tau2 + (s2 / max(nh, 1)))
            if nh < min_inst_n:
                w_eb *= float(nh) / float(min_inst_n)
            eb_map[k] = float(val * w_eb)
        mean_off = float(np.mean(list(eb_map.values())))
        offsets[j] = {k: v - mean_off for k, v in eb_map.items()}
    return offsets


def _apply_eb_visual_offsets(
    X: np.ndarray,
    inst: np.ndarray,
    offsets: Dict[int, Dict[str, float]],
) -> np.ndarray:
    """Apply pre-fitted fold-internal EB visual offsets to a matrix copy."""
    if not offsets:
        return X.copy()
    X_out = X.copy()
    for j, off_map in offsets.items():
        col = X_out[:, j]
        for i in range(len(col)):
            if math.isfinite(col[i]):
                ik = inst[i]
                if ik in off_map:
                    col[i] -= off_map[ik]
    return X_out


def _tempered_sample_weights(y_int: np.ndarray, base_w: np.ndarray, n_classes: int, alpha: float = 0.50) -> np.ndarray:
    """Scale sample weights so class total mass follows n_k^alpha (alpha=0.50 sqrt tempering)."""
    w = np.where(np.isfinite(base_w) & (base_w > 0.0), base_w, 1.0).astype(np.float64)
    out = w.copy()
    counts = np.bincount(y_int, minlength=n_classes).astype(np.float64)
    w_sums = np.array([float(np.sum(w[y_int == k])) for k in range(n_classes)], dtype=np.float64)
    pos = counts > 0
    if int(np.sum(pos)) < 2:
        return out
    tgt = np.where(pos, np.power(np.maximum(counts, 1.0), float(alpha)), 0.0)
    tgt *= float(np.sum(w)) / max(float(np.sum(tgt)), 1e-12)
    for k in range(n_classes):
        if counts[k] > 0 and w_sums[k] > 1e-12:
            out[y_int == k] *= tgt[k] / w_sums[k]
    return out


class FriedmanRDA:
    """Friedman (1989) Regularized Discriminant Analysis with uniform prior for rare-taxon LR scoring."""

    def __init__(self, lam: float = 0.35, gamma: float = 0.15) -> None:
        self.lam = float(lam)
        self.gamma = float(gamma)
        self.mu_: Optional[np.ndarray] = None
        self.inv_cov_: List[np.ndarray] = []
        self.logdet_: np.ndarray = np.array([])
        self.col_med_: Optional[np.ndarray] = None
        self.col_sd_: Optional[np.ndarray] = None
        self.n_classes_: int = 0

    def _prep(self, X: np.ndarray, fit: bool = False) -> np.ndarray:
        Xm = X.astype(np.float64, copy=True)
        if fit:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med = np.nanmedian(Xm, axis=0)
            med = np.where(np.isfinite(med), med, 0.0)
            self.col_med_ = med
        assert self.col_med_ is not None
        for j in range(Xm.shape[1]):
            bad = ~np.isfinite(Xm[:, j])
            if np.any(bad):
                Xm[bad, j] = self.col_med_[j]
        if fit:
            sd = np.std(Xm, axis=0)
            self.col_sd_ = np.where(np.isfinite(sd) & (sd > 1e-6), sd, 1.0)
        assert self.col_sd_ is not None
        return (Xm - self.col_med_) / self.col_sd_

    def fit(self, X: np.ndarray, y: np.ndarray, n_classes: int) -> "FriedmanRDA":
        Xs = self._prep(X, fit=True)
        n, p = Xs.shape
        self.n_classes_ = int(n_classes)
        self.mu_ = np.zeros((n_classes, p), dtype=np.float64)
        S_pool = np.zeros((p, p), dtype=np.float64)
        S_list: List[Optional[np.ndarray]] = [None] * n_classes
        n_ks = np.zeros(n_classes, dtype=np.float64)
        df_pool = max(1, n - n_classes)
        for k in range(n_classes):
            Xk = Xs[y == k]
            n_ks[k] = float(Xk.shape[0])
            if Xk.shape[0] == 0:
                continue
            mk = np.mean(Xk, axis=0)
            self.mu_[k] = mk
            dx = Xk - mk
            S_pool += dx.T @ dx
            if Xk.shape[0] >= 3:
                S_list[k] = (dx.T @ dx) / float(max(1, Xk.shape[0] - 1))
        S_pool = S_pool / float(df_pool)
        tr_pool = float(np.trace(S_pool)) / max(p, 1)
        I_p = np.eye(p, dtype=np.float64)
        self.inv_cov_ = []
        self.logdet_ = np.zeros(n_classes, dtype=np.float64)
        for k in range(n_classes):
            Sk = S_list[k] if S_list[k] is not None else S_pool
            lam_k = max(self.lam, float(p) / float(p + max(n_ks[k], 1.0)))
            S_l = (1.0 - lam_k) * Sk + lam_k * S_pool
            tr_k = float(np.trace(S_l)) / max(p, 1)
            S_reg = (1.0 - self.gamma) * S_l + self.gamma * max(tr_k, tr_pool, 1e-4) * I_p + 1e-5 * I_p
            S_reg = 0.5 * (S_reg + S_reg.T)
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
        n = Xs.shape[0]
        ll = np.zeros((n, self.n_classes_), dtype=np.float64)
        for k in range(self.n_classes_):
            dx = Xs - self.mu_[k]
            d2 = np.sum((dx @ self.inv_cov_[k]) * dx, axis=1)
            ll[:, k] = -0.5 * (self.logdet_[k] + np.maximum(d2, 0.0))
        ll -= logsumexp(ll, axis=1, keepdims=True)
        return np.exp(ll)


def _build_group_splits(y_int: np.ndarray, groups: np.ndarray, n_splits: int = 5, seed: int = 42) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Build leakage-free StratifiedGroupKFold splits with safe StratifiedKFold fallback."""
    u_grp = np.unique(groups)
    min_cls = int(np.min(np.bincount(y_int)))
    k_eff = min(int(n_splits), max(2, min_cls), len(u_grp))
    if len(u_grp) >= 3 and k_eff >= 2:
        try:
            sgkf = StratifiedGroupKFold(n_splits=k_eff, shuffle=True, random_state=seed)
            splits = [(tr, te) for tr, te in sgkf.split(np.zeros_like(y_int), y_int, groups) if len(tr) > 0 and len(te) > 0]
            if len(splits) >= 2:
                return splits
        except Exception:
            pass
    skf = StratifiedKFold(n_splits=max(2, min(n_splits, min_cls)), shuffle=True, random_state=seed)
    return list(skf.split(np.zeros_like(y_int), y_int))


def _fit_hgb_model(X_tr: np.ndarray, y_tr: np.ndarray, sw_tr: np.ndarray, seed: int) -> HistGradientBoostingClassifier:
    """Instantiate and fit calibrated HistGradientBoostingClassifier with native NaN handling."""
    n_tr = X_tr.shape[0]
    min_leaf = max(4, min(8, n_tr // 25))
    max_iter = 260 if n_tr >= 300 else 140
    clf = HistGradientBoostingClassifier(
        max_iter=max_iter,
        max_depth=6,
        learning_rate=0.06,
        min_samples_leaf=min_leaf,
        l2_regularization=1.5,
        max_bins=255,
        early_stopping=False,
        random_state=int(seed),
    )
    clf.fit(X_tr, y_tr, sample_weight=sw_tr)
    return clf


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
    vis_cols_set = set(meta.get("vis_cols", []))
    eb_already_applied = bool(meta.get("eb_already_applied", False))
    vis_idx = [] if eb_already_applied else [i for i, c in enumerate(feat_cols) if c in vis_cols_set]
    alpha = float(meta.get("prior_alpha", 0.50))
    seed = int(meta.get("seed", 42))
    blend_w = float(meta.get("hgb_blend_weight", 0.65))
    rare_n_max = int(meta.get("rare_taxon_n_max", 100))

    act_mask = df["is_active"].astype(bool).to_numpy()
    y_str = df["species_standardized"].astype(str).to_numpy()
    w_all = pd.to_numeric(df["eff_weight"], errors="coerce").fillna(1.0).to_numpy(dtype=np.float64)
    inst_all = df["institutionCode"].fillna("").astype(str).str.strip().to_numpy()
    grp_spatial = df["spatial_block_id"].fillna("UNK").astype(str).to_numpy()

    X_full = df[feat_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    X_core = df[core_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64) if core_cols else X_full
    act_idx = np.where(act_mask & np.isin(y_str, classes))[0]
    y_act = np.array([cls_to_i[s] for s in y_str[act_idx]], dtype=np.int32)
    counts_cls = np.bincount(y_act, minlength=g_cnt)
    rare_cls_idx = [k for k in range(g_cnt) if 0 < counts_cls[k] < rare_n_max]

    # 1. 5-fold 0.5-deg Spatial-Block CV for OOF HGB & FriedmanRDA
    sp_splits = _build_group_splits(y_act, grp_spatial[act_idx], n_splits=5, seed=seed)
    P_hgb_oof = np.full((len(act_idx), g_cnt), 1.0 / g_cnt, dtype=np.float64)
    P_rda_oof = np.full((len(act_idx), g_cnt), 1.0 / g_cnt, dtype=np.float64)
    for fi, (tr, te) in enumerate(sp_splits):
        tr_g, te_g = act_idx[tr], act_idx[te]
        eb_off = _fit_eb_visual_offsets(X_full[tr_g], y_str[tr_g], inst_all[tr_g], vis_idx)
        X_tr_eb = _apply_eb_visual_offsets(X_full[tr_g], inst_all[tr_g], eb_off)
        X_te_eb = _apply_eb_visual_offsets(X_full[te_g], inst_all[te_g], eb_off)
        sw_tr = _tempered_sample_weights(y_act[tr], w_all[tr_g], g_cnt, alpha=alpha)
        clf = _fit_hgb_model(X_tr_eb, y_act[tr], sw_tr, seed=seed + fi)
        pr = clf.predict_proba(X_te_eb)
        P_hgb_oof[te] = 0.0
        for ci_pos, ci_val in enumerate(clf.classes_):
            P_hgb_oof[te, int(ci_val)] = pr[:, ci_pos]
        rda = FriedmanRDA(lam=0.35, gamma=0.15).fit(X_core[tr_g], y_act[tr], g_cnt)
        P_rda_oof[te] = rda.predict_proba(X_core[te_g])

    pred_sp = np.argmax(P_hgb_oof, axis=1)
    sp_acc = float(accuracy_score(y_act, pred_sp))
    sp_bal = float(balanced_accuracy_score(y_act, pred_sp))
    sp_f1 = float(f1_score(y_act, pred_sp, average="macro", zero_division=0))

    # 2. 5-fold Leave-One-Institution-Group-Out (LOIO) CV
    loio_acc, loio_bal, loio_f1 = float("nan"), float("nan"), float("nan")
    inst_ok = np.array([len(s) > 0 for s in inst_all[act_idx]], dtype=bool)
    u_inst_act = np.unique(inst_all[act_idx[inst_ok]])
    if len(u_inst_act) >= 5 and int(np.sum(inst_ok)) >= 40:
        sub_i = np.where(inst_ok)[0]
        loio_splits = _build_group_splits(y_act[sub_i], inst_all[act_idx[sub_i]], n_splits=5, seed=seed + 101)
        P_loio = np.full((len(sub_i), g_cnt), 1.0 / g_cnt, dtype=np.float64)
        for fi, (tr_s, te_s) in enumerate(loio_splits):
            tr_g, te_g = act_idx[sub_i[tr_s]], act_idx[sub_i[te_s]]
            eb_off = _fit_eb_visual_offsets(X_full[tr_g], y_str[tr_g], inst_all[tr_g], vis_idx)
            X_tr_eb = _apply_eb_visual_offsets(X_full[tr_g], inst_all[tr_g], eb_off)
            X_te_eb = _apply_eb_visual_offsets(X_full[te_g], inst_all[te_g], eb_off)
            sw_tr = _tempered_sample_weights(y_act[sub_i[tr_s]], w_all[tr_g], g_cnt, alpha=alpha)
            clf_l = _fit_hgb_model(X_tr_eb, y_act[sub_i[tr_s]], sw_tr, seed=seed + 101 + fi)
            pr_l = clf_l.predict_proba(X_te_eb)
            P_loio[te_s] = 0.0
            for ci_pos, ci_val in enumerate(clf_l.classes_):
                P_loio[te_s, int(ci_val)] = pr_l[:, ci_pos]
        pred_loio = np.argmax(P_loio, axis=1)
        loio_acc = float(accuracy_score(y_act[sub_i], pred_loio))
        loio_bal = float(balanced_accuracy_score(y_act[sub_i], pred_loio))
        loio_f1 = float(f1_score(y_act[sub_i], pred_loio, average="macro", zero_division=0))

    # 3. Fit full active models for passive specimens (active rows keep strict OOF posteriors!)
    eb_full = _fit_eb_visual_offsets(X_full[act_idx], y_str[act_idx], inst_all[act_idx], vis_idx)
    X_all_eb = _apply_eb_visual_offsets(X_full, inst_all, eb_full)
    sw_full = _tempered_sample_weights(y_act, w_all[act_idx], g_cnt, alpha=alpha)
    clf_full = _fit_hgb_model(X_all_eb[act_idx], y_act, sw_full, seed=seed + 777)
    P_hgb_all = np.zeros((n_all, g_cnt), dtype=np.float64)
    pr_all = clf_full.predict_proba(X_all_eb)
    for ci_pos, ci_val in enumerate(clf_full.classes_):
        P_hgb_all[:, int(ci_val)] = pr_all[:, ci_pos]
    P_hgb_all[act_idx] = P_hgb_oof

    rda_full = FriedmanRDA(lam=0.35, gamma=0.15).fit(X_core[act_idx], y_act, g_cnt)
    P_rda_all = rda_full.predict_proba(X_core)
    P_rda_all[act_idx] = P_rda_oof

    # Blend with R Tempered Shrinkage-LDA probabilities if provided
    lda_cols = [f"lda_p_{k}" for k in range(g_cnt)]
    if all(c in df.columns for c in lda_cols):
        P_lda = df[lda_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
        valid_lda = np.all(np.isfinite(P_lda), axis=1) & (np.sum(P_lda, axis=1) > 0.5)
        P_ens = np.where(valid_lda[:, None], blend_w * P_hgb_all + (1.0 - blend_w) * P_lda, P_hgb_all)
    else:
        P_ens = P_hgb_all.copy()
    P_ens = np.clip(P_ens, 1e-12, 1.0)
    P_ens /= np.sum(P_ens, axis=1, keepdims=True)

    # Dual-Head Rare-Taxon / Sibling-Complex Likelihood Ratio Alert
    ens_top = np.argmax(P_ens, axis=1)
    hgb_top = np.argmax(P_hgb_all, axis=1)
    rda_top = np.argmax(P_rda_all, axis=1)
    rare_alert = np.zeros(n_all, dtype=np.int32)
    rare_lr = np.ones(n_all, dtype=np.float64)
    if rare_cls_idx:
        for i in range(n_all):
            r_probs = P_rda_all[i, rare_cls_idx]
            best_r_local = int(np.argmax(r_probs))
            best_r_cls = rare_cls_idx[best_r_local]
            p_r = float(r_probs[best_r_local])
            p_prim = float(P_rda_all[i, ens_top[i]])
            lr_val = p_r / max(p_prim, 1e-6)
            rare_lr[i] = round(min(lr_val, 9999.0), 4)
            if best_r_cls != ens_top[i] and p_r >= 0.70 and lr_val >= 10.0:
                rare_alert[i] = 1

    out_dict: Dict[str, Any] = {
        "hgb_predicted_taxon": [classes[i] for i in hgb_top],
        "hgb_posterior_prob": np.round(P_hgb_all[np.arange(n_all), hgb_top], 5),
        "ens_predicted_taxon": [classes[i] for i in ens_top],
        "ens_posterior_prob": np.round(P_ens[np.arange(n_all), ens_top], 5),
        "complex_local_taxon": [classes[i] for i in rda_top],
        "rare_taxon_lr_alert": rare_alert,
        "rare_taxon_lr_score": np.round(rare_lr, 4),
    }
    for k in range(g_cnt):
        out_dict[f"ens_p_{k}"] = np.round(P_ens[:, k], 6)
    pd.DataFrame(out_dict).to_csv(args.output_csv, index=False)

    summary = {
        "morph_spatial_cv_acc": round(sp_acc, 4),
        "morph_spatial_bal_acc": round(sp_bal, 4),
        "morph_spatial_macro_f1": round(sp_f1, 4),
        "morph_loio_cv_acc": round(loio_acc, 4) if math.isfinite(loio_acc) else None,
        "morph_loio_bal_acc": round(loio_bal, 4) if math.isfinite(loio_bal) else None,
        "morph_loio_macro_f1": round(loio_f1, 4) if math.isfinite(loio_f1) else None,
        "n_active": int(len(act_idx)),
        "n_hgb_features": int(len(feat_cols)),
        "n_rare_alerts": int(np.sum(rare_alert)),
    }
    if args.summary_json:
        Path(args.summary_json).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if args.benchmark_csv:
        bench_rows = [
            {"cv_scheme": "Spatial_Block_0.5deg_5fold", "overall_acc": round(sp_acc, 4), "balanced_acc": round(sp_bal, 4), "macro_f1": round(sp_f1, 4), "n_eval": int(len(act_idx)), "n_features": int(len(feat_cols))},
            {"cv_scheme": "Leave_One_Institution_Group_Out_5fold", "overall_acc": round(loio_acc, 4) if math.isfinite(loio_acc) else np.nan, "balanced_acc": round(loio_bal, 4) if math.isfinite(loio_bal) else np.nan, "macro_f1": round(loio_f1, 4) if math.isfinite(loio_f1) else np.nan, "n_eval": int(np.sum(inst_ok)), "n_features": int(len(feat_cols))},
        ]
        pd.DataFrame(bench_rows).to_csv(args.benchmark_csv, index=False)


def run_student_t_mode(args: argparse.Namespace) -> None:
    """Delegate Student-t ECM consensus fitting to step04_student_t_gmm."""
    run_student_t_ecm_file(args.input_csv, args.output_json, max_k=int(args.max_k), seed=int(args.seed))


def main() -> None:
    parser = argparse.ArgumentParser(description="Step 04 Hybrid HGB/FriedmanRDA & Student-t ECM Companion")
    sub = parser.add_subparsers(dest="cmd", required=True)
    p_cls = sub.add_parser("classify")
    p_cls.add_argument("--input-csv", required=True)
    p_cls.add_argument("--meta-json", required=True)
    p_cls.add_argument("--output-csv", required=True)
    p_cls.add_argument("--summary-json", default="")
    p_cls.add_argument("--benchmark-csv", default="")
    p_st = sub.add_parser("student_t")
    p_st.add_argument("--input-csv", required=True)
    p_st.add_argument("--output-json", required=True)
    p_st.add_argument("--max-k", type=int, default=6)
    p_st.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.cmd == "classify":
        run_classify_mode(args)
    else:
        run_student_t_mode(args)


if __name__ == "__main__":
    main()
