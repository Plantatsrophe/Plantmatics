"""Step 02 Producer-Consumer GPU/CPU Micro-Batch Streaming Orchestrator.

Overlaps native `LeafMachine3` GPU segmentation on micro-batch `k + 1` with CPU
mask parceling, ONNX sidecar scoring, and single-writer SQLite WAL commits on
micro-batch `k` without modifying any file inside `LeafMachine3/`. Preserves
strict deterministic commit ordering and drops seamlessly to single-shot mode
when a cohort fits within one micro-batch.
"""

from __future__ import annotations

from concurrent.futures import Future, ThreadPoolExecutor
import logging
import os
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.runtime.hardware_profiler import get_memory_snapshot_gib
from plantmatics.pipeline.dag.progress_estimator import emit_progress_marker
from plantmatics.vision.lm3.step02_lm3_native_runner import (
    stage_voucher_inputs_for_lm3,
    write_plantmatics_lm3_settings_yaml,
)
from plantmatics.vision.lm3.step02_lm3_parallel_parceler import run_parallel_lm3_parcel_and_readout

logger = logging.getLogger("SegmentAndExtract")


def resolve_step02_microbatch_size(pipe: Any) -> int:
    """Resolve hardware-adaptive Step 02 micro-batch size (`64` laptop to `128` workstation)."""
    env_raw = os.environ.get("PLANTMATICS_STEP02_MICROBATCH_SIZE", "").strip()
    if env_raw.isdigit() and int(env_raw) > 0:
        return max(8, int(env_raw))
    wave_ov = getattr(pipe, "wave_size", None)
    if wave_ov is not None and int(wave_ov) > 0:
        return max(8, int(wave_ov))
    total_ram_gib, _, _ = get_memory_snapshot_gib()
    return 64 if total_ram_gib <= 20.0 else 128


def partition_microbatches(rows: Sequence[Dict[str, Any]], batch_size: int) -> List[List[Dict[str, Any]]]:
    """Deterministically slice `rows` into ordered fixed-size micro-batches."""
    bs = max(1, int(batch_size))
    return [list(rows[i : i + bs]) for i in range(0, len(rows), bs)]


def run_microbatch_lm3_and_parcel(
    *,
    pipe: Any,
    unskipped_rows: Sequence[Dict[str, Any]],
    full_restart: bool,
    exec_fn: Callable[..., Tuple[Path, Path]],
    project_root: Path,
    db_conn: Any,
    state: Dict[str, Any],
    all_extracted_records: List[Dict[str, Any]],
    all_failed_records: List[Dict[str, Any]],
    commit_fn: Callable[..., None],
    processed_count: int,
    skipped_count: int,
    total_vouchers: int,
) -> int:
    """Run LeafMachine3 + parallel parceling with GPU/CPU micro-batch overlap for large cohorts."""
    mb_size = resolve_step02_microbatch_size(pipe)
    disable_mb = os.environ.get("PLANTMATICS_DISABLE_STEP02_MICROBATCH", "0").strip() == "1"
    if disable_mb or len(unskipped_rows) <= mb_size:
        input_dir, active_map, pre_fails = stage_voucher_inputs_for_lm3(
            unskipped_rows,
            pipe.lm3_work_root,
            project_root=project_root,
            output_dir=pipe.output_dir,
            prune_unlisted=full_restart,
        )
        for pf in pre_fails:
            processed_count += 1
            all_failed_records.append(pf)
            commit_fn(pipe, db_conn, str(pf["catalogNumber"]), str(pf.get("image_path", "")), [], pf)
        if not active_map:
            return processed_count
        settings_yaml = write_plantmatics_lm3_settings_yaml(
            pipe.lm3_work_root,
            input_dir,
            run_name=pipe.lm3_run_name,
            device=pipe.device,
            overwrite=full_restart,
            include_partial=bool(getattr(pipe.config.segmentation, "segment_partial_leaves", False)),
            use_cf_predicted_by_mp=bool(pipe.use_cf_predicted_by_mp),
            ect_enabled=bool(pipe.ect_enabled),
            ect_num_dirs=int(pipe.ect_num_dirs),
            threads=pipe.threads,
        )
        lm3_db_p, rep_dir = exec_fn(
            settings_yaml,
            input_dir,
            pipe.lm3_work_root,
            run_name=pipe.lm3_run_name,
            overwrite=full_restart,
            project_root=project_root,
        )
        return run_parallel_lm3_parcel_and_readout(
            pipe=pipe,
            lm3_db_p=lm3_db_p,
            rep_dir=rep_dir,
            active_map=active_map,
            db_conn=db_conn,
            state=state,
            all_extracted_records=all_extracted_records,
            all_failed_records=all_failed_records,
            commit_fn=commit_fn,
            processed_count=processed_count,
            skipped_count=skipped_count,
            total_vouchers=total_vouchers,
        )

    batches = partition_microbatches(unskipped_rows, mb_size)
    logger.info(
        f"Enabling Step 02 GPU/CPU micro-batch streaming: {len(batches)} batches of <= {mb_size} sheets "
        f"({len(unskipped_rows)} total unskipped)."
    )

    pending_parcel: Optional[Future[int]] = None

    def _parcel_one(
        lm3_db_p: Path,
        rep_dir: Path,
        active_map: Mapping[str, Dict[str, str]],
        cur_proc: int,
    ) -> int:
        return run_parallel_lm3_parcel_and_readout(
            pipe=pipe,
            lm3_db_p=lm3_db_p,
            rep_dir=rep_dir,
            active_map=active_map,
            db_conn=db_conn,
            state=state,
            all_extracted_records=all_extracted_records,
            all_failed_records=all_failed_records,
            commit_fn=commit_fn,
            processed_count=cur_proc,
            skipped_count=skipped_count,
            total_vouchers=total_vouchers,
        )

    with ThreadPoolExecutor(max_workers=1, thread_name_prefix="step02_parcel") as consumer_pool:
        for b_idx, b_rows in enumerate(batches):
            mb_root = pipe.lm3_work_root / f"microbatch_{b_idx:04d}"
            input_dir, active_map, pre_fails = stage_voucher_inputs_for_lm3(
                b_rows,
                mb_root,
                project_root=project_root,
                output_dir=pipe.output_dir,
                prune_unlisted=full_restart,
            )
            if pre_fails:
                if pending_parcel is not None:
                    processed_count = pending_parcel.result()
                    pending_parcel = None
                for pf in pre_fails:
                    processed_count += 1
                    all_failed_records.append(pf)
                    commit_fn(pipe, db_conn, str(pf["catalogNumber"]), str(pf.get("image_path", "")), [], pf)
            if not active_map:
                continue

            settings_yaml = write_plantmatics_lm3_settings_yaml(
                mb_root,
                input_dir,
                run_name=f"{pipe.lm3_run_name}_mb{b_idx:04d}",
                device=pipe.device,
                overwrite=full_restart,
                include_partial=bool(getattr(pipe.config.segmentation, "segment_partial_leaves", False)),
                use_cf_predicted_by_mp=bool(pipe.use_cf_predicted_by_mp),
                ect_enabled=bool(pipe.ect_enabled),
                ect_num_dirs=int(pipe.ect_num_dirs),
                threads=pipe.threads,
            )
            # GPU executes batch k while consumer_pool parcels & commits batch k-1 concurrently
            lm3_db_p, rep_dir = exec_fn(
                settings_yaml,
                input_dir,
                mb_root,
                run_name=f"{pipe.lm3_run_name}_mb{b_idx:04d}",
                overwrite=full_restart,
                project_root=project_root,
            )
            if pending_parcel is not None:
                processed_count = pending_parcel.result()
            emit_progress_marker(2, processed_count + skipped_count, max(1, total_vouchers), "sheets", f"batch {b_idx + 1}/{len(batches)}")
            pending_parcel = consumer_pool.submit(_parcel_one, lm3_db_p, rep_dir, active_map, processed_count)

        if pending_parcel is not None:
            processed_count = pending_parcel.result()

    return processed_count
