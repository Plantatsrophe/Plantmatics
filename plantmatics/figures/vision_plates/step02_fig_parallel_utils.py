#!/usr/bin/env python3
"""
Parallel CPU worker helpers for Step 02 figure generation:
  1. Deduplicated Closed-Mask Validation (`batch_screen_smooth_closed_masks`)
  2. Per-Taxon Radial ECT + Silhouette Card Export (`render_ect_exemplar_tasks`)
  3. Capped Whole-Sheet Diagnostic Overlay Export (`render_sheet_overlay_tasks`)

Automatically falls back to deterministic in-process execution whenever
monkeypatch hooks on `step02_figures` or `cv2` are active in unit tests.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import multiprocessing as mp
import os
from pathlib import Path
import sys
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import cv2

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.figures.vision_plates.step02_fig_style_assets import _is_valid_smooth_closed_mask


def _init_step02_fig_worker() -> None:
    """Clamp OpenCV and BLAS/OMP thread pools to 1 inside spawned figure workers."""
    cv2.setNumThreads(1)
    for env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ.setdefault(env_k, "1")


def resolve_fig_workers(cap: int = 32) -> int:
    """Resolve bounded Step 02 figure worker count (collapsing to 1 inside fork workers)."""
    return resolve_max_workers(default=os.cpu_count() or 8, cap=cap)


def _can_use_spawn_pool() -> bool:
    """Return True when `__main__` is backed by a real script file safe for `spawn`."""
    main_mod = sys.modules.get("__main__")
    main_file = getattr(main_mod, "__file__", None)
    return bool(main_file and os.path.isfile(str(main_file)))


def _check_mask_worker(item: Tuple[str, str]) -> Tuple[str, bool]:
    m_path_str, out_dir_str = item
    return m_path_str, bool(_is_valid_smooth_closed_mask(m_path_str, Path(out_dir_str)))


def batch_screen_smooth_closed_masks(
    mask_paths: Sequence[Any],
    out_dir: Path,
    is_valid_fn: Callable[[Any, Path], bool],
    orig_is_valid_fn: Callable[[Any, Path], bool],
    resolve_fn: Any = None,
    orig_resolve_fn: Any = None,
) -> Dict[str, bool]:
    """Evaluate closed-mask QC once per unique `mask_path`, parallelizing unpatched batches."""
    unique_paths = list(dict.fromkeys("" if p is None else str(p).strip() for p in mask_paths))
    if not unique_paths:
        return {}
    unpatched = (is_valid_fn is orig_is_valid_fn) and (resolve_fn is orig_resolve_fn)
    n_workers = resolve_fig_workers(cap=32) if unpatched else 1
    if not unpatched or len(unique_paths) < 24 or n_workers <= 1:
        return {mp: bool(is_valid_fn(mp, out_dir)) for mp in unique_paths}

    out_str = str(out_dir)
    items = [(mp, out_str) for mp in unique_paths]
    if len(items) >= 192 and _can_use_spawn_pool():
        try:
            chunk = max(1, min(32, len(items) // (n_workers * 2) or 1))
            with ProcessPoolExecutor(
                max_workers=min(n_workers, 32),
                mp_context=mp.get_context("spawn"),
                initializer=_init_step02_fig_worker,
            ) as pool:
                return dict(pool.map(_check_mask_worker, items, chunksize=chunk))
        except (PermissionError, OSError, RuntimeError):
            pass

    prev_cv_threads = cv2.getNumThreads()
    try:
        cv2.setNumThreads(1)
        with ThreadPoolExecutor(max_workers=min(n_workers, 16)) as tpool:
            return dict(tpool.map(_check_mask_worker, items))
    finally:
        if prev_cv_threads > 0:
            cv2.setNumThreads(prev_cv_threads)


def render_ect_exemplar_tasks(
    tasks: Sequence[Any],
    worker_fn: Callable[[Any], Optional[Tuple[str, Dict[str, Any]]]],
    hooks_unpatched: bool,
) -> List[Optional[Tuple[str, Dict[str, Any]]]]:
    """Render per-taxon radial ECT + silhouette cards across isolated worker processes."""
    if not tasks:
        return []
    n_workers = resolve_fig_workers(cap=32) if hooks_unpatched else 1
    if not hooks_unpatched or len(tasks) < 2 or n_workers <= 1 or not _can_use_spawn_pool():
        return [worker_fn(t) for t in tasks]
    try:
        with ProcessPoolExecutor(
            max_workers=min(n_workers, len(tasks), 32),
            mp_context=mp.get_context("spawn"),
            initializer=_init_step02_fig_worker,
        ) as pool:
            return list(pool.map(worker_fn, tasks, chunksize=1))
    except (PermissionError, OSError, RuntimeError):
        return [worker_fn(t) for t in tasks]


def cv2_hooks_unpatched() -> bool:
    """Return True when OpenCV I/O and drawing primitives are not wrapped by unittest.mock."""
    return not any(
        hasattr(getattr(cv2, attr, None), "assert_called")
        or str(getattr(getattr(cv2, attr, None), "__module__", None) or "").startswith("unittest")
        for attr in ("putText", "imread", "imwrite", "rectangle")
    )


def render_sheet_overlay_tasks(
    tasks: Sequence[Any],
    worker_fn: Callable[[Any], Optional[Path]],
    hooks_unpatched: bool,
) -> List[Optional[Path]]:
    """Render up to 24 whole-sheet 300-DPI diagnostic overlays concurrently."""
    if not tasks:
        return []
    eff_unpatched = bool(hooks_unpatched and cv2_hooks_unpatched())
    n_workers = resolve_fig_workers(cap=24) if eff_unpatched else 1
    if not eff_unpatched or len(tasks) < 2 or n_workers <= 1:
        return [worker_fn(t) for t in tasks]
    prev_cv_threads = cv2.getNumThreads()
    try:
        cv2.setNumThreads(1)
        with ThreadPoolExecutor(max_workers=min(n_workers, len(tasks), 16)) as tpool:
            return list(tpool.map(worker_fn, tasks))
    finally:
        if prev_cv_threads > 0:
            cv2.setNumThreads(prev_cv_threads)


def prepare_plate02a_tile_cards(
    tasks: Sequence[Any],
    worker_fn: Callable[[Any], Any],
    hooks_unpatched: bool,
) -> List[Any]:
    """Decode and composite Plate 02A taxon tile RGB cards concurrently before serial Matplotlib drawing."""
    if not tasks:
        return []
    eff_unpatched = bool(hooks_unpatched and cv2_hooks_unpatched())
    n_workers = resolve_fig_workers(cap=16) if eff_unpatched else 1
    if not eff_unpatched or len(tasks) < 2 or n_workers <= 1:
        return [worker_fn(t) for t in tasks]
    prev_cv_threads = cv2.getNumThreads()
    try:
        cv2.setNumThreads(1)
        with ThreadPoolExecutor(max_workers=min(n_workers, len(tasks), 16)) as tpool:
            return list(tpool.map(worker_fn, tasks))
    finally:
        if prev_cv_threads > 0:
            cv2.setNumThreads(prev_cv_threads)


__all__ = [
    "batch_screen_smooth_closed_masks",
    "cv2_hooks_unpatched",
    "prepare_plate02a_tile_cards",
    "render_ect_exemplar_tasks",
    "render_sheet_overlay_tasks",
    "resolve_fig_workers",
]
