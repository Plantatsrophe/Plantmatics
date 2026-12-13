#!/usr/bin/env python3
"""Multi-process Phase 2B/2C LeafMachine3 SQLite parceler and Packera readout engine with RAM backpressure."""

from __future__ import annotations

import logging
import os
import sqlite3
from concurrent.futures import FIRST_COMPLETED, Future, ProcessPoolExecutor, wait
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Tuple

import cv2

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.hardware_profiler import get_available_ram_gib, get_memory_snapshot_gib
from plantmatics.core.runtime.io_utils import open_sqlite_readonly
from plantmatics.vision.lm3.step02_lm3_db_parceler import parcel_lm3_specimen_sheet
from plantmatics.vision.morphology.step02_rosette_organismal_readout import assemble_packera_voucher_readout

logger = logging.getLogger("SegmentAndExtract")


@dataclass
class _WorkerPipeCtx:
    config: Any
    save_debug_crops: bool
    capitula_patches_dir: Path


_W_STATE: Dict[str, Any] = {}
_COW_SPEC_BY_STEM: Dict[str, Dict[str, Any]] = {}
_COW_SPEC_DB_KEY: str = ""


def _preload_cow_specimens(lm3_db_str: str) -> None:
    """Load LM3 `specimen` rows once on parent before POSIX `fork()` for OS copy-on-write sharing."""
    global _COW_SPEC_BY_STEM, _COW_SPEC_DB_KEY
    if os.name == "nt":
        _COW_SPEC_BY_STEM = {}
        _COW_SPEC_DB_KEY = ""
        return
    conn = open_sqlite_readonly(lm3_db_str, row_factory=sqlite3.Row)
    try:
        _COW_SPEC_BY_STEM = {str(r["image_stem"]): dict(r) for r in conn.execute("SELECT * FROM specimen").fetchall()}
        _COW_SPEC_DB_KEY = str(Path(lm3_db_str).resolve())
    finally:
        conn.close()


def _mem_available_gib() -> float:
    """Return cross-OS available system RAM in GiB (Linux, Windows, macOS)."""
    return get_available_ram_gib()


def _init_parcel_worker(
    lm3_db_str: str, reports_dir_str: str, output_dir_str: str, ect_enabled: bool,
    ect_num_dirs: int, ect_num_thetas: int, ruler_calibrations: Any, pipe_cfg: Any,
    save_debug_crops: bool, cap_patches_str: str, is_worker: bool = True,
) -> None:
    if is_worker:
        cv2.setNumThreads(1)
        for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "PLANTMATICS_IN_FORK_WORKER"):
            os.environ[_k] = "1"
    conn = open_sqlite_readonly(lm3_db_str, row_factory=sqlite3.Row)
    resolved_db = str(Path(lm3_db_str).resolve())
    use_cow = bool(_COW_SPEC_BY_STEM and _COW_SPEC_DB_KEY == resolved_db)
    spec_by_stem: Optional[Dict[str, Any]] = _COW_SPEC_BY_STEM if use_cow else None
    if not is_worker and spec_by_stem is None:
        spec_by_stem = {str(r["image_stem"]): dict(r) for r in conn.execute("SELECT * FROM specimen").fetchall()}
    _W_STATE.clear()
    _W_STATE.update({
        "conn": conn,
        "spec_by_stem": spec_by_stem,
        "invalid_dir": Path(lm3_db_str).resolve().parent / "INVALID",
        "reports_dir": Path(reports_dir_str),
        "output_dir": Path(output_dir_str),
        "ect_enabled": bool(ect_enabled),
        "ect_num_dirs": int(ect_num_dirs),
        "ect_num_thetas": int(ect_num_thetas),
        "ruler_cals": ruler_calibrations,
        "r_sources": getattr(ruler_calibrations, "sources", {}) if ruler_calibrations is not None else {},
        "pipe_ctx": _WorkerPipeCtx(pipe_cfg, bool(save_debug_crops), Path(cap_patches_str)),
    })


def _parcel_and_readout_worker(item: Tuple[str, Dict[str, str]]) -> Tuple[str, str, Any, Optional[Dict[str, Any]]]:
    stem, meta = item
    cat = str(meta["catalogNumber"])
    img_s = str(meta["image_path"])
    taxon = str(meta.get("taxon", ""))
    spec_map = _W_STATE.get("spec_by_stem")
    if spec_map is not None:
        s_row = spec_map.get(stem)
    else:
        r_pt = _W_STATE["conn"].execute("SELECT * FROM specimen WHERE image_stem = ? LIMIT 1", (stem,)).fetchone()
        s_row = dict(r_pt) if r_pt is not None else None
    if s_row is None:
        inv_d: Path = _W_STATE["invalid_dir"]
        q_files = list(inv_d.glob(f"{stem}_*.txt")) if inv_d.is_dir() else []
        q_detail = q_files[0].read_text(encoding="utf-8").strip() if q_files else "Quarantined or skipped during LeafMachine3 ingest."
        return cat, img_s, None, {"catalogNumber": cat, "image_path": img_s, "failure_reason": "CORRUPT_IMAGE", "details": q_detail}
    rc = _W_STATE["ruler_cals"]
    rs = _W_STATE["r_sources"]
    ov_px = rc.get(cat) if isinstance(rc, Mapping) else None
    ov_src = rs.get(cat) if isinstance(rs, Mapping) else None
    try:
        sheet_parcel = parcel_lm3_specimen_sheet(
            _W_STATE["conn"], s_row, catalog_number=cat, image_path=Path(img_s), taxon=taxon,
            reports_dir=_W_STATE["reports_dir"], output_dir=_W_STATE["output_dir"],
            ect_enabled=_W_STATE["ect_enabled"], ect_num_dirs=_W_STATE["ect_num_dirs"],
            ect_num_thetas=_W_STATE["ect_num_thetas"], ruler_override_px_mm=ov_px, ruler_override_source=ov_src,
        )
        bnd = assemble_packera_voucher_readout(_W_STATE["pipe_ctx"], sheet_parcel)
        del sheet_parcel
        return cat, img_s, bnd, None
    except Exception as exc:
        return cat, img_s, None, {
            "catalogNumber": cat, "image_path": img_s,
            "failure_reason": "SEGMENTATION_RUNTIME_ERROR",
            "details": f"Runtime exception ({type(exc).__name__}) during voucher parceling: {exc}",
        }


def run_parallel_lm3_parcel_and_readout(
    pipe: Any,
    lm3_db_p: Path,
    rep_dir: Path,
    active_map: Mapping[str, Dict[str, str]],
    db_conn: Any,
    state: Dict[str, Any],
    all_extracted_records: List[Dict[str, Any]],
    all_failed_records: List[Dict[str, Any]],
    commit_fn: Callable[..., None],
    processed_count: int,
    skipped_count: int,
    total_vouchers: int,
) -> int:
    """Parcel all `active_map` sheets across CPU workers with `>= 16 GiB` free-RAM guard (~250 GB budget)."""
    items = list(active_map.items())
    pw_ov = getattr(pipe, "post_workers_override", None)
    t_req = int(pw_ov) if (pw_ov is not None and int(pw_ov) >= 1) else getattr(pipe, "threads", None)
    max_w = resolve_max_workers() if not t_req else (1 if os.environ.get("PLANTMATICS_IN_FORK_WORKER") == "1" else int(t_req))
    n_workers = max(1, min(max_w, len(items)))
    total_ram_gib, _, _ = get_memory_snapshot_gib()
    default_min_free = round(max(1.25, min(16.0, total_ram_gib * 0.15)), 2)
    min_free_gib = float(os.environ.get("PLANTMATICS_MIN_FREE_RAM_GIB", "") or default_min_free)
    default_inflight = 16 if total_ram_gib <= 10.0 else (max(16, n_workers * 2) if total_ram_gib <= 20.0 else (max(32, n_workers * 4) if total_ram_gib <= 48.0 else max(n_workers * 8, 256)))
    max_inflight = max(n_workers, int(os.environ.get("PLANTMATICS_PARCELER_MAX_INFLIGHT", "") or default_inflight))
    default_flush = 50 if total_ram_gib <= 12.0 else (150 if total_ram_gib <= 32.0 else 500)
    sql_flush_sz = max(10, int(os.environ.get("PLANTMATICS_PARCELER_FLUSH_SIZE", "") or default_flush))
    pending_batch: List[Tuple[str, str, List[Dict[str, Any]], Optional[Dict[str, Any]]]] = []

    def _flush_sql_batch() -> None:
        if not pending_batch:
            return
        if db_conn is not None:
            with db_conn:
                for c_b, im_b, ex_b, fl_b in pending_batch:
                    commit_fn(pipe, db_conn, c_b, im_b, ex_b, fl_b, commit=False)
        else:
            for c_b, im_b, ex_b, fl_b in pending_batch:
                commit_fn(pipe, None, c_b, im_b, ex_b, fl_b, commit=False)
        pending_batch.clear()

    def _consume(res: Tuple[str, str, Any, Optional[Dict[str, Any]]]) -> None:
        nonlocal processed_count
        cat_m, img_s, bnd, qf = res
        processed_count += 1
        if qf is not None:
            extracted, failure = [], qf
        else:
            pipe._apply_finalize_bundle(bnd)
            extracted, failure = bnd.extracted_records, bnd.failure_record
        if extracted:
            state["completed_on_disk"].add(cat_m)
        all_extracted_records.extend(extracted)
        if failure:
            all_failed_records.append(failure)
        pending_batch.append((cat_m, img_s, extracted, failure))
        if len(pending_batch) >= sql_flush_sz:
            _flush_sql_batch()
            logger.info(
                f"Parceling Progress: [Processed: {processed_count} | Skipped: {skipped_count} | Total: {total_vouchers} | FreeRAM: {_mem_available_gib():.1f} GiB]"
            )

    if len(items) < 16 or n_workers <= 1:
        _init_parcel_worker(
            str(lm3_db_p), str(rep_dir), str(pipe.output_dir), bool(pipe.ect_enabled),
            int(pipe.ect_num_dirs), int(pipe.ect_num_thetas), pipe.ruler_calibrations,
            pipe.config, bool(pipe.save_debug_crops), str(pipe.capitula_patches_dir),
            is_worker=False,
        )
        try:
            for it in items:
                _consume(_parcel_and_readout_worker(it))
        finally:
            if "conn" in _W_STATE:
                _W_STATE["conn"].close()
            _W_STATE.clear()
        _flush_sql_batch()
        return processed_count

    _preload_cow_specimens(str(lm3_db_p))
    logger.info(f"Launching {n_workers}-worker parallel LM3 parceler across {len(items)} sheets (min_free_ram={min_free_gib:.1f} GiB)...")
    try:
        with ProcessPoolExecutor(
            max_workers=n_workers,
            initializer=_init_parcel_worker,
            initargs=(
                str(lm3_db_p), str(rep_dir), str(pipe.output_dir), bool(pipe.ect_enabled),
                int(pipe.ect_num_dirs), int(pipe.ect_num_thetas), pipe.ruler_calibrations,
                pipe.config, bool(pipe.save_debug_crops), str(pipe.capitula_patches_dir),
            ),
        ) as pool:
            inflight: Dict[Future[Any], int] = {}
            ready: Dict[int, Any] = {}
            idx = next_emit = 0
            while idx < len(items) or inflight:
                while idx < len(items) and (len(inflight) + len(ready)) < max_inflight and (_mem_available_gib() >= min_free_gib or len(inflight) < n_workers):
                    inflight[pool.submit(_parcel_and_readout_worker, items[idx])] = idx
                    idx += 1
                if inflight:
                    done, _ = wait(inflight, return_when=FIRST_COMPLETED)
                    for fut in done:
                        ready[inflight.pop(fut)] = fut.result()
                    while next_emit in ready:
                        _consume(ready.pop(next_emit))
                        next_emit += 1
    finally:
        _COW_SPEC_BY_STEM.clear()
    _flush_sql_batch()
    return processed_count


__all__ = ["run_parallel_lm3_parcel_and_readout"]
