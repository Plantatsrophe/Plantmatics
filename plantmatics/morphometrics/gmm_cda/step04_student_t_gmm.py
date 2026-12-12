#!/usr/bin/env python3
"""Multivariate Student-t Mixture Model via exact ECM (Peel & McLachlan 2000) for Step 04 GMM consensus."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json, math
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import digamma, gammaln, logsumexp
from sklearn.cluster import KMeans

from plantmatics.morphometrics.gmm_cda.step04_hgb_parallel_utils import _init_step04_py_worker, _single_thread_ctx, resolve_step04_workers


def _mvt_logpdf(X: np.ndarray, mu: np.ndarray, cov: np.ndarray, nu: float) -> Tuple[np.ndarray, np.ndarray]:
    """Compute multivariate Student-t log-density and squared Mahalanobis distance."""
    p = X.shape[1]
    cov_s = 0.5 * (cov + cov.T) + 1e-5 * np.eye(p)
    sign, ld = np.linalg.slogdet(cov_s)
    if sign <= 0 or not math.isfinite(ld):
        cov_s = np.diag(np.maximum(np.diag(cov_s), 1e-3))
        _, ld = np.linalg.slogdet(cov_s)
    inv_c = np.linalg.pinv(cov_s)
    dx = X - mu
    d2 = np.maximum(0.0, np.sum((dx @ inv_c) * dx, axis=1))
    c0 = gammaln(0.5 * (nu + p)) - gammaln(0.5 * nu) - 0.5 * p * math.log(nu * math.pi) - 0.5 * ld
    return c0 - 0.5 * (nu + p) * np.log1p(d2 / nu), d2


def _solve_nu_ecm(rhs_val: float) -> float:
    """Solve -digamma(nu/2) + log(nu/2) + 1 + rhs_val = 0 for nu in [3, 60]."""
    def f(nu: float) -> float:
        return -float(digamma(0.5 * nu)) + math.log(0.5 * nu) + 1.0 + rhs_val
    fa, fb = f(3.0), f(60.0)
    if fa * fb <= 0.0:
        try:
            return float(brentq(f, 3.0, 60.0, xtol=1e-3, maxiter=40))
        except Exception:
            pass
    return 3.0 if abs(fa) < abs(fb) else 60.0


def _fit_student_t_ecm_k(X: np.ndarray, k: int, cov_mode: str, seed: int, max_iter: int = 80) -> Dict[str, Any]:
    """Fit a K-component Multivariate Student-t mixture via exact ECM (diag, vve, or full)."""
    n, p = X.shape
    diag_only = cov_mode in ("diag", "vve")
    rot_q = np.eye(p, dtype=np.float64)
    if cov_mode == "vve" and p > 1:
        c_pool = np.atleast_2d(np.cov(X.T)) + 1e-5 * np.eye(p)
        _, rot_q = np.linalg.eigh(0.5 * (c_pool + c_pool.T))
    Xr = X @ rot_q if cov_mode == "vve" and p > 1 else X
    cov0 = np.cov(Xr.T) if p > 1 else np.array([[float(np.var(Xr))]])
    cov0 = np.atleast_2d(cov0) + 1e-4 * np.eye(p)
    if diag_only:
        cov0 = np.diag(np.maximum(np.diag(cov0), 1e-4))
    if k == 1:
        mus = np.mean(Xr, axis=0, keepdims=True)
        covs = [cov0.copy()]
        pis = np.array([1.0], dtype=np.float64)
        nus = np.array([12.0], dtype=np.float64)
    else:
        km = KMeans(n_clusters=k, n_init=8, random_state=int(seed + k)).fit(Xr)
        mus = km.cluster_centers_.astype(np.float64)
        pis = np.maximum(np.bincount(km.labels_, minlength=k).astype(np.float64) / float(n), 1e-3)
        pis /= np.sum(pis)
        covs = []
        for j in range(k):
            Xj = Xr[km.labels_ == j]
            if Xj.shape[0] > p + 2:
                cj = np.atleast_2d(np.cov(Xj.T)) + 1e-4 * np.eye(p)
                covs.append(np.diag(np.maximum(np.diag(cj), 1e-4)) if diag_only else cj)
            else:
                covs.append(cov0.copy())
        nus = np.full(k, 12.0, dtype=np.float64)

    prev_ll = -1e18
    tau = np.full((n, k), 1.0 / k, dtype=np.float64)
    for _ in range(max_iter):
        log_comp = np.zeros((n, k), dtype=np.float64)
        d2_mat = np.zeros((n, k), dtype=np.float64)
        for j in range(k):
            lp, d2 = _mvt_logpdf(Xr, mus[j], covs[j], float(nus[j]))
            log_comp[:, j] = math.log(max(float(pis[j]), 1e-12)) + lp
            d2_mat[:, j] = d2
        lse = logsumexp(log_comp, axis=1)
        ll = float(np.sum(lse))
        tau = np.exp(log_comp - lse[:, None])
        if abs(ll - prev_ll) < 1e-4 * (1.0 + abs(prev_ll)):
            prev_ll = ll
            break
        prev_ll = ll
        nk = np.maximum(np.sum(tau, axis=0), 1e-6)
        pis = nk / float(n)
        for j in range(k):
            nu_j = float(nus[j])
            u_j = (nu_j + p) / (nu_j + d2_mat[:, j])
            w_j = tau[:, j] * u_j
            sw_j = max(float(np.sum(w_j)), 1e-8)
            mus[j] = np.sum(w_j[:, None] * Xr, axis=0) / sw_j
            dx = Xr - mus[j]
            Sc = ((dx * w_j[:, None]).T @ dx) / nk[j] + 1e-4 * np.eye(p)
            covs[j] = np.diag(np.maximum(np.diag(Sc), 1e-4)) if diag_only else 0.5 * (Sc + Sc.T)
            rhs = (
                float(np.sum(tau[:, j] * (np.log(np.maximum(u_j, 1e-12)) - u_j))) / nk[j]
                + float(digamma(0.5 * (nu_j + p)))
                - math.log(0.5 * (nu_j + p))
            )
            nus[j] = _solve_nu_ecm(rhs)

    cov_params = (k * p) if cov_mode == "diag" else (((p * (p - 1) // 2) + k * p) if cov_mode == "vve" else (k * (p * (p + 1) // 2)))
    n_params = (k - 1) + k * p + cov_params + k
    bic = 2.0 * prev_ll - float(n_params) * math.log(max(n, 2))
    return {"k": int(k), "bic": float(bic), "loglik": float(prev_ll), "nus": [round(float(v), 2) for v in nus]}


def _fit_student_t_ecm_task(task: Tuple[np.ndarray, int, str, int]) -> Dict[str, Any]:
    """Top-level picklable Student-t ECM worker pinned to 1 BLAS/OpenMP thread."""
    Xs, k, cov_mode, seed = task
    with _single_thread_ctx():
        return _fit_student_t_ecm_k(Xs, k, cov_mode=cov_mode, seed=seed)


def run_student_t_ecm_file(input_csv: str, output_json: str, max_k: int = 6, seed: int = 42, threads: Optional[int] = None) -> Dict[str, Any]:
    """Fit K=1..max_k Multivariate Student-t ECM models and serialize consensus summary."""
    X = pd.read_csv(input_csv).apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    X = X[np.all(np.isfinite(X), axis=1)]
    n, p = X.shape
    eff_max_k = min(int(max_k), 6, max(1, n // max(12, p + 2)))
    if n < max(24, p + 5) or p < 1 or eff_max_k < 2:
        out = {
            "student_t_gmm_k": 1, "student_t_2dbic": 0.0, "delta_bic_vs_1": 0.0,
            "delta_bic_prev": 0.0, "delta_bic_prev_by_k": {"1": 0.0},
            "nu1": 60.0, "bic_by_k": {"1": 0.0}, "nu_best": [60.0],
        }
        Path(output_json).write_text(json.dumps(out, indent=2), encoding="utf-8")
        return out
    mu_x = np.mean(X, axis=0)
    sd_x = np.where(np.std(X, axis=0) > 1e-6, np.std(X, axis=0), 1.0)
    Xs = (X - mu_x) / sd_x
    np_ratio = float(n) / float(max(p, 1))
    cov_mode = "diag" if np_ratio < 5.0 else ("vve" if (n <= 250 or np_ratio < 15.0) else "full")
    tasks = [(Xs, k, cov_mode, int(seed)) for k in range(1, eff_max_k + 1)]
    n_w = resolve_step04_workers(cli_threads=threads, n_tasks=eff_max_k)
    if n >= 200 and eff_max_k >= 2 and n_w > 1:
        with ProcessPoolExecutor(max_workers=n_w, initializer=_init_step04_py_worker) as pool:
            fits = list(pool.map(_fit_student_t_ecm_task, tasks))
    else:
        fits = [_fit_student_t_ecm_task(t) for t in tasks]
    bic_1 = fits[0]["bic"]
    nu1 = float(fits[0]["nus"][0]) if fits[0]["nus"] else 60.0
    delta_prev_map = {"1": 0.0}
    for i in range(1, len(fits)):
        delta_prev_map[str(fits[i]["k"])] = round(float(fits[i]["bic"] - fits[i - 1]["bic"]), 3)
    best_idx = int(np.argmax([f["bic"] for f in fits]))
    best_fit = fits[best_idx]
    delta_bic_vs_1 = float(best_fit["bic"] - bic_1)
    prev_bic = fits[best_idx - 1]["bic"] if best_idx >= 1 else bic_1
    delta_bic_prev = float(best_fit["bic"] - prev_bic)
    best_k = int(best_fit["k"]) if delta_bic_vs_1 >= 10.0 else 1
    out = {
        "student_t_gmm_k": int(best_k), "student_t_2dbic": round(delta_bic_vs_1, 3),
        "delta_bic_vs_1": round(delta_bic_vs_1, 3), "delta_bic_prev": round(delta_bic_prev, 3),
        "delta_bic_prev_by_k": delta_prev_map, "cov_mode": cov_mode, "nu1": round(nu1, 2),
        "bic_by_k": {str(f["k"]): round(f["bic"], 3) for f in fits}, "nu_best": best_fit["nus"],
    }
    Path(output_json).write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


__all__ = ("run_student_t_ecm_file",)
