#!/usr/bin/env python3
"""Picklable worker helpers and single-thread BLAS/OpenMP guards for Step 04 Python companions."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
import os
from typing import Any, Iterator, List, Optional, Tuple

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier

from plantmatics.core.config.config import resolve_max_workers

_STEP04_THREAD_ENV_KEYS: Tuple[str, ...] = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)
_WORKER_INITIALIZED: bool = False
_WORKER_TPL_GUARD: Any = None


def _init_step04_py_worker() -> None:
    """Pin BLAS/OpenMP/numexpr threads to 1 and mark fork worker for 0.0 ULP determinism."""
    global _WORKER_INITIALIZED, _WORKER_TPL_GUARD
    for key in _STEP04_THREAD_ENV_KEYS:
        os.environ[key] = "1"
    os.environ["PLANTMATICS_IN_FORK_WORKER"] = "1"
    try:
        from threadpoolctl import threadpool_limits  # type: ignore[import-not-found]
        _WORKER_TPL_GUARD = threadpool_limits(limits=1)
    except Exception:
        _WORKER_TPL_GUARD = None
    _WORKER_INITIALIZED = True


@contextmanager
def _single_thread_ctx() -> Iterator[None]:
    """Ensure exact 1-thread OpenMP/BLAS execution in serial mode matching forked workers."""
    if _WORKER_INITIALIZED:
        yield
        return
    prev = {k: os.environ.get(k) for k in _STEP04_THREAD_ENV_KEYS}
    for key in _STEP04_THREAD_ENV_KEYS:
        os.environ[key] = "1"
    tpl_cm: Any = None
    try:
        from threadpoolctl import threadpool_limits  # type: ignore[import-not-found]
        tpl_cm = threadpool_limits(limits=1)
    except Exception:
        tpl_cm = None
    try:
        if tpl_cm is not None:
            with tpl_cm:
                yield
        else:
            yield
    finally:
        for key, old_v in prev.items():
            if old_v is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = old_v


def resolve_step04_workers(cli_threads: Optional[int] = None, n_tasks: int = 1) -> int:
    """Resolve bounded worker count via CLI override or resolve_max_workers()."""
    if os.environ.get("PLANTMATICS_IN_FORK_WORKER", "").strip() == "1":
        return 1
    w = int(cli_threads) if (cli_threads is not None and int(cli_threads) >= 1) else resolve_max_workers()
    return max(1, min(w, max(1, int(n_tasks))))


def _fit_hgb_model(X_tr: np.ndarray, y_tr: np.ndarray, sw_tr: np.ndarray, seed: int) -> HistGradientBoostingClassifier:
    """Instantiate and fit calibrated HistGradientBoostingClassifier with native NaN handling."""
    n_tr = X_tr.shape[0]
    clf = HistGradientBoostingClassifier(
        max_iter=260 if n_tr >= 300 else 140,
        max_depth=6,
        learning_rate=0.06,
        min_samples_leaf=max(4, min(8, n_tr // 25)),
        l2_regularization=1.5,
        max_bins=255,
        early_stopping=False,
        random_state=int(seed),
    )
    clf.fit(X_tr, y_tr, sample_weight=sw_tr)
    return clf


def _run_step04_classify_task(task: Tuple[Any, ...]) -> Tuple[Any, ...]:
    """Execute one picklable Step 04 HGB/FriedmanRDA fold or full-fit task under 1-thread BLAS/OMP."""
    from plantmatics.morphometrics.gmm_cda.step04_hgb_student_t_bridge import (
        FriedmanRDA,
        _apply_eb_visual_offsets,
        _fit_eb_visual_offsets,
        _tempered_sample_weights,
    )

    kind = task[0]
    with _single_thread_ctx():
        if kind == "spatial":
            _, te_idx, X_tr_f, X_te_f, X_tr_c, X_te_c, y_str_tr, y_act_tr, w_tr, inst_tr, inst_te, eco_tr, vis_idx, core_vis_idx, g_cnt, alpha, seed_i = task
            eb_off = _fit_eb_visual_offsets(X_tr_f, y_str_tr, inst_tr, vis_idx, ecoregion_tr=eco_tr)
            clf = _fit_hgb_model(_apply_eb_visual_offsets(X_tr_f, inst_tr, eb_off), y_act_tr, _tempered_sample_weights(y_act_tr, w_tr, g_cnt, alpha=alpha), seed=seed_i)
            pr = clf.predict_proba(_apply_eb_visual_offsets(X_te_f, inst_te, eb_off))
            p_hgb = np.zeros((X_te_f.shape[0], g_cnt), dtype=np.float64)
            for ci_pos, ci_val in enumerate(clf.classes_):
                p_hgb[:, int(ci_val)] = pr[:, ci_pos]
            eb_c = _fit_eb_visual_offsets(X_tr_c, y_str_tr, inst_tr, core_vis_idx, ecoregion_tr=eco_tr) if core_vis_idx else {}
            rda = FriedmanRDA(lam=0.85, gamma=0.20).fit(_apply_eb_visual_offsets(X_tr_c, inst_tr, eb_c) if eb_c else X_tr_c, y_act_tr, g_cnt)
            p_rda = rda.predict_proba(_apply_eb_visual_offsets(X_te_c, inst_te, eb_c) if eb_c else X_te_c)
            return ("spatial", te_idx, p_hgb, p_rda)
        if kind == "loio":
            _, te_s, X_tr_f, X_te_f, y_str_tr, y_act_tr, w_tr, inst_tr, inst_te, eco_tr, vis_idx, g_cnt, alpha, seed_i = task
            eb_off = _fit_eb_visual_offsets(X_tr_f, y_str_tr, inst_tr, vis_idx, ecoregion_tr=eco_tr)
            clf_l = _fit_hgb_model(_apply_eb_visual_offsets(X_tr_f, inst_tr, eb_off), y_act_tr, _tempered_sample_weights(y_act_tr, w_tr, g_cnt, alpha=alpha), seed=seed_i)
            pr_l = clf_l.predict_proba(_apply_eb_visual_offsets(X_te_f, inst_te, eb_off))
            p_loio = np.zeros((X_te_f.shape[0], g_cnt), dtype=np.float64)
            for ci_pos, ci_val in enumerate(clf_l.classes_):
                p_loio[:, int(ci_val)] = pr_l[:, ci_pos]
            return ("loio", te_s, p_loio, None)
        if kind == "full_hgb":
            _, act_idx, X_full, y_str_act, y_act, w_act, inst_all, eco_act, vis_idx, g_cnt, alpha, seed_i = task
            eb_full = _fit_eb_visual_offsets(X_full[act_idx], y_str_act, inst_all[act_idx], vis_idx, ecoregion_tr=eco_act)
            X_all_eb = _apply_eb_visual_offsets(X_full, inst_all, eb_full)
            clf_full = _fit_hgb_model(X_all_eb[act_idx], y_act, _tempered_sample_weights(y_act, w_act, g_cnt, alpha=alpha), seed=seed_i)
            pr_all = clf_full.predict_proba(X_all_eb)
            p_all = np.zeros((X_full.shape[0], g_cnt), dtype=np.float64)
            for ci_pos, ci_val in enumerate(clf_full.classes_):
                p_all[:, int(ci_val)] = pr_all[:, ci_pos]
            return ("full_hgb", None, p_all, None)
        _, act_idx, X_core, y_str_act, y_act, inst_all, eco_act, core_vis_idx, g_cnt = task
        eb_cf = _fit_eb_visual_offsets(X_core[act_idx], y_str_act, inst_all[act_idx], core_vis_idx, ecoregion_tr=eco_act) if core_vis_idx else {}
        X_core_eb = _apply_eb_visual_offsets(X_core, inst_all, eb_cf) if eb_cf else X_core
        return ("full_rda", None, FriedmanRDA(lam=0.85, gamma=0.20).fit(X_core_eb[act_idx], y_act, g_cnt).predict_proba(X_core_eb), None)


def dispatch_step04_classify_tasks(
    tasks: List[Tuple[Any, ...]],
    n_active: int,
    cli_threads: Optional[int] = None,
) -> List[Tuple[Any, ...]]:
    """Run Step 04 classify tasks in bounded ProcessPoolExecutor or deterministic serial fallback."""
    max_w = resolve_step04_workers(cli_threads=cli_threads, n_tasks=len(tasks))
    if max_w > 1 and int(n_active) >= 40 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=max_w, initializer=_init_step04_py_worker) as pool:
            return list(pool.map(_run_step04_classify_task, tasks))
    return [_run_step04_classify_task(t) for t in tasks]


__all__ = (
    "_init_step04_py_worker",
    "_single_thread_ctx",
    "resolve_step04_workers",
    "_fit_hgb_model",
    "_run_step04_classify_task",
    "dispatch_step04_classify_tasks",
)
