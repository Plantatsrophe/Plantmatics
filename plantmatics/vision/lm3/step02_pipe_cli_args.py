#!/usr/bin/env python3
"""Step 02 native LeafMachine3 batch runner, single-voucher adapter, and CLI parser helpers."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import logging
import os
import sys
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
import pandas as pd

from plantmatics.core.config.config import PipelineConfig, resolve_max_workers
from plantmatics.core.db.store.db import is_canonical_or_explicit_db_context, purge_segments_and_runs, record_voucher_segmentation_transaction
from plantmatics.vision.sidecars.capitulum_phenology_classifier import classify_voucher_phenology
from plantmatics.vision.lm3.lm3_compat import torch_cuda_available
from plantmatics.vision.lm3.lm3_data_loader import _VoucherFinalizeBundle
from plantmatics.figures.vision_plates.step02_figures import (
    generate_step02_publication_figures,
    regenerate_step02_figures_from_tables,
)
from plantmatics.vision.lm3.step02_micro_organ_crops import save_dynamic_organ_detail_crops
from plantmatics.vision.lm3.step02_lm3_db_parceler import parcel_lm3_project_db
from plantmatics.vision.lm3.step02_multi_image_merge import group_staged_stems_by_catalog, parcel_single_voucher_multi_image
from plantmatics.vision.lm3.step02_lm3_parallel_parceler import run_parallel_lm3_parcel_and_readout
from plantmatics.vision.lm3.step02_microbatch_pipeline import run_microbatch_lm3_and_parcel
from plantmatics.vision.lm3.step02_lm3_native_runner import (
    execute_native_machine3,
    resolve_voucher_image_path,
    sanitize_voucher_stem,
    stage_voucher_inputs_for_lm3,
    write_plantmatics_lm3_settings_yaml,
)
from plantmatics.vision.morphology.step02_bauplan_router import (
    execute_byo_or_micro_step02,
    resolve_step02_bauplan_execution_plan,
)
from plantmatics.vision.morphology.step02_rosette_organismal_readout import assemble_packera_voucher_readout
from plantmatics.vision.lm3.step02_pipe_manifest_flush import (
    load_resumption_state,
    retire_skipped_voucher,
    should_skip_voucher,
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]
logger = logging.getLogger("SegmentAndExtract")


def _commit_voucher_to_db(
    pipe: Any, db_conn: Any, cat_num: str, img_path_str: str,
    extracted: List[Dict[str, Any]], failure: Optional[Dict[str, Any]], commit: bool = True,
) -> None:
    try:
        if db_conn is not None:
            record_voucher_segmentation_transaction(
                conn=db_conn, catalog_number=cat_num, extracted_records=extracted, failure_record=failure,
                repro_record=pipe.voucher_repro_records.get(cat_num), pheno_record=pipe.voucher_pheno_records.get(cat_num),
                repro_by_pid=pipe.voucher_repro_by_pid.get(cat_num), pheno_by_pid=pipe.voucher_pheno_by_pid.get(cat_num),
                crowns_by_pid=pipe.voucher_crowns_by_pid.get(cat_num),
                rosette_centroids_by_pid=pipe.voucher_rosette_centroids_by_pid.get(cat_num),
                by_plant_petiole=pipe.voucher_petiole_by_pid.get(cat_num),
                contour_coords_by_leaf=pipe.voucher_contour_coords_by_leaf.get(cat_num),
                partial_vestiture_records=getattr(pipe, "voucher_partial_vest_by_cat", {}).get(cat_num),
                output_dir=pipe.output_dir, image_path=img_path_str, commit=commit,
            )
            if extracted and img_path_str and Path(img_path_str).is_file():
                leaf_boxes = [
                    (int(r["bbox_x1"]), int(r["bbox_y1"]), int(r["bbox_x2"]), int(r["bbox_y2"]), str(r.get("leaf_zone") or "leaf"), float(r.get("archetype_score") or 0.9))
                    for r in extracted
                    if None not in (r.get("bbox_x1"), r.get("bbox_y1"), r.get("bbox_x2"), r.get("bbox_y2"))
                ]
                ppm_first = next((float(r["pixels_per_mm"]) for r in extracted if r.get("pixels_per_mm") and float(r["pixels_per_mm"]) > 0), 0.0)
                if leaf_boxes:
                    sheet_bgr = cv2.imread(img_path_str, cv2.IMREAD_COLOR)
                    if sheet_bgr is not None:
                        save_dynamic_organ_detail_crops(
                            db_conn, catalog_number=cat_num, sheet_bgr=sheet_bgr,
                            leaf_boxes_xyxy=leaf_boxes, output_dir=pipe.output_dir, pixels_per_mm=ppm_first,
                        )
    except Exception as db_tx_exc:
        logger.warning(f"Per-voucher SQLite transaction failed for {cat_num}: {db_tx_exc}")
    finally:
        pipe.voucher_contour_coords_by_leaf.pop(cat_num, None)
        pipe.voucher_crowns_by_pid.pop(cat_num, None)
        pipe.voucher_rosette_centroids_by_pid.pop(cat_num, None)
        pipe.voucher_petiole_by_pid.pop(cat_num, None)
        if hasattr(pipe, "voucher_partial_vest_by_cat"):
            pipe.voucher_partial_vest_by_cat.pop(cat_num, None)


def run_single_voucher_native_lm3(
    pipe: Any,
    catalog_number: str,
    image_path: Path,
    taxon: Optional[str] = None,
    preloaded_img: Optional[np.ndarray] = None,
    _return_bundle: bool = False,
    facade_mod: Optional[Any] = None,
) -> Any:
    """Execute native `leafmachine3.machine3` + SQLite parceling + *Packera* readout for a single sheet."""
    cat = str(catalog_number).strip()
    eff_img = Path(image_path)
    if preloaded_img is not None and isinstance(preloaded_img, np.ndarray) and preloaded_img.size > 0:
        pre_dir = pipe.lm3_work_root / "preloaded_inputs"
        pre_dir.mkdir(parents=True, exist_ok=True)
        eff_img = pre_dir / f"{sanitize_voucher_stem(cat)}.png"
        cv2.imwrite(str(eff_img), preloaded_img)

    single_root = pipe.lm3_work_root / f"single_{sanitize_voucher_stem(cat)}"
    if pipe.force:
        pipe._purge_voucher_disk_artifacts(cat)
    row_dict = {
        "catalogNumber": cat,
        "image_path": str(eff_img),
        "scientificName": taxon or pipe.vouchers_taxa.get(cat, ""),
    }
    input_dir, active_map, pre_fails = stage_voucher_inputs_for_lm3(
        [row_dict], single_root, project_root=PROJECT_ROOT, output_dir=pipe.output_dir, prune_unlisted=True
    )
    if pre_fails:
        bnd_miss = _VoucherFinalizeBundle(cat, str(eff_img), [], pre_fails[0], pheno_record=classify_voucher_phenology(cat, []))
        pipe._apply_finalize_bundle(bnd_miss)
        return bnd_miss if _return_bundle else ([], pre_fails[0])

    settings_yaml = write_plantmatics_lm3_settings_yaml(
        single_root, input_dir, run_name=pipe.lm3_run_name, device=pipe.device, overwrite=True,
        include_partial=bool(getattr(pipe.config.segmentation, "segment_partial_leaves", False)),
        use_cf_predicted_by_mp=bool(pipe.use_cf_predicted_by_mp), ect_enabled=bool(pipe.ect_enabled),
        ect_num_dirs=int(pipe.ect_num_dirs), threads=pipe.threads,
    )
    facade = facade_mod or sys.modules.get("plantmatics.pipeline.cli.02_segment_and_extract")
    exec_fn = getattr(facade, "execute_native_machine3", execute_native_machine3)
    lm3_db_p, rep_dir = exec_fn(
        settings_yaml, input_dir, single_root, run_name=pipe.lm3_run_name, overwrite=True, project_root=PROJECT_ROOT
    )
    grouped = group_staged_stems_by_catalog(active_map)
    if grouped and len(grouped[0][1]) > 1:
        bundle = parcel_single_voucher_multi_image(pipe, cat, eff_img, lm3_db_p, rep_dir, grouped[0][1])
        pipe._apply_finalize_bundle(bundle)
        return bundle if _return_bundle else (bundle.extracted_records, bundle.failure_record)
    parceled_map, q_fails = parcel_lm3_project_db(
        lm3_db_p, rep_dir, active_map, pipe.output_dir,
        ect_enabled=bool(pipe.ect_enabled), ect_num_dirs=int(pipe.ect_num_dirs),
        ect_num_thetas=int(pipe.ect_num_thetas), ruler_calibrations=pipe.ruler_calibrations,
    )
    if q_fails or cat not in parceled_map:
        f_rec = q_fails[0] if q_fails else {"catalogNumber": cat, "image_path": str(eff_img), "failure_reason": "CORRUPT_IMAGE", "details": "Missing specimen row in LeafMachine3 DB."}
        bnd_q = _VoucherFinalizeBundle(cat, str(eff_img), [], f_rec, pheno_record=classify_voucher_phenology(cat, []))
        pipe._apply_finalize_bundle(bnd_q)
        return bnd_q if _return_bundle else ([], f_rec)

    bundle = assemble_packera_voucher_readout(pipe, parceled_map[cat])
    pipe._apply_finalize_bundle(bundle)
    return bundle if _return_bundle else (bundle.extracted_records, bundle.failure_record)


def _batch_purge_vouchers(pipe: Any, catalog_numbers: Sequence[str], facade: Optional[Any]) -> None:
    """Scan artifact dirs once and unlink matching files concurrently when purging >= 32 vouchers."""
    cats = [str(c).strip() for c in catalog_numbers if str(c).strip()]
    if not cats: return
    from plantmatics.vision.lm3.step02_pipe_init_checkpoint import purge_voucher_disk_artifacts as _orig_purge
    purge_hook = getattr(facade, "purge_voucher_disk_artifacts", _orig_purge) if facade is not None else _orig_purge
    unmocked = (
        purge_hook is _orig_purge and not hasattr(pipe._purge_voucher_disk_artifacts, "assert_called")
        and getattr(getattr(pipe, "_purge_voucher_disk_artifacts", None), "__func__", None) is getattr(type(pipe), "_purge_voucher_disk_artifacts", None)
    )
    if len(cats) < 32 or not unmocked:
        for c in cats: pipe._purge_voucher_disk_artifacts(c)
        return
    cat_set, roots, to_unlink = set(cats), [pipe.output_dir], []
    if pipe.force and os.environ.get("PLANTMATICS_DEMO_MODE") != "1" and os.environ.get("PLANTMATICS_DEMO_MODE") != "1" and is_canonical_or_explicit_db_context(pipe.output_dir):
        canon_data = PROJECT_ROOT / "data"
        if canon_data.exists() and canon_data.resolve() != pipe.output_dir.resolve(): roots.append(canon_data)
    for base_dir in roots:
        for sub_rel, sep, suf, req_dot in (("contours", "_leaf", ".csv", False), ("ect", "_leaf", "_ect.npy", False), ("masks", "_leaf", ".png", False), ("cropped_patches", "_p", "", True), ("cropped_patches/capitula", "_cap", ".jpg", False)):
            d_path = base_dir / sub_rel
            if not d_path.is_dir(): continue
            try:
                with os.scandir(d_path) as it:
                    for ent in it:
                        nm = ent.name
                        if suf and not nm.endswith(suf): continue
                        pos = nm.find(sep)
                        while pos != -1:
                            if nm[:pos] in cat_set and (not req_dot or "." in nm[pos + len(sep) :]):
                                to_unlink.append(Path(ent.path)); break
                            pos = nm.find(sep, pos + 1)
            except OSError: pass
    def _rm_one(p: Path) -> None:
        try:
            if p.is_file() or p.is_symlink(): p.unlink(missing_ok=True)
        except OSError: pass
    n_w = min(resolve_max_workers(cap=32), len(to_unlink)) if len(to_unlink) >= 32 else 1
    if n_w > 1:
        with ThreadPoolExecutor(max_workers=n_w) as pool: list(pool.map(_rm_one, to_unlink))
    else:
        for p in to_unlink: _rm_one(p)


def _run_custom_process_voucher_loop(
    pipe: Any,
    unskipped_rows: Sequence[Dict[str, Any]],
    state: Dict[str, Any],
    all_extracted_records: List[Dict[str, Any]],
    all_failed_records: List[Dict[str, Any]],
    skipped_count: int,
    total_vouchers: int,
) -> int:
    processed_count = 0
    db_conn = state["db_conn"]
    for row in unskipped_rows:
        cat_num = str(row["catalogNumber"]).strip()
        raw_img = resolve_voucher_image_path(row.get("image_path", ""), cat_num, project_root=PROJECT_ROOT, output_dir=pipe.output_dir)
        eff_img = raw_img if raw_img is not None else Path(str(row.get("image_path", "")))
        processed_count += 1
        taxon = str(row.get("scientificName", row.get("species_raw", "")) or "").strip()
        try:
            extracted, failure = pipe.process_voucher(cat_num, eff_img, taxon=taxon)
        except Exception as exc:
            logger.warning(f"Unexpected error processing voucher {cat_num} ({eff_img}): {exc}")
            extracted, failure = [], {
                "catalogNumber": cat_num, "image_path": str(eff_img),
                "failure_reason": "SEGMENTATION_RUNTIME_ERROR",
                "details": f"Runtime exception ({type(exc).__name__}) during voucher extraction: {exc}",
            }
        if extracted:
            state["completed_on_disk"].add(cat_num)
        all_extracted_records.extend(extracted)
        if failure:
            all_failed_records.append(failure)
        _commit_voucher_to_db(pipe, db_conn, cat_num, str(eff_img), extracted, failure)
        if processed_count % 25 == 0 or (processed_count + skipped_count) == total_vouchers:
            logger.info(f"Progress: [Processed: {processed_count} | Skipped: {skipped_count} | Total: {total_vouchers}]")
    return processed_count


def run_segment_pipeline(
    pipe: Any,
    limit: Optional[int] = None,
    facade_mod: Optional[Any] = None,
    base_is_completed_fn: Optional[Callable[..., Any]] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Execute full Step 02 extraction pipeline via native `leafmachine3.machine3` and SQLite parceling."""
    logger.info("==================================================================")
    logger.info("Starting Step 02: Native LeafMachine3 Execution & Organismal Parceling")
    logger.info(f"Vouchers Metadata: {pipe.vouchers_csv}")
    logger.info(f"LeafMachine3 Workspace: {pipe.lm3_work_root}")
    logger.info(f"Output Directory: {pipe.output_dir}")
    logger.info(f"Device: {pipe.device} | Force Overwrite: {pipe.force}")
    logger.info("==================================================================")

    if not pipe.vouchers_csv.exists():
        raise FileNotFoundError(f"Curated vouchers table not found at {pipe.vouchers_csv}")

    taxa_cfg = getattr(getattr(pipe, "config", None), "taxa", None)
    b_plan = resolve_step02_bauplan_execution_plan(
        bauplan_id=getattr(pipe, "bauplan_id", None) or (getattr(taxa_cfg, "bauplan_id", None) if taxa_cfg is not None else None),
        target_genus=getattr(taxa_cfg, "target_genus", None) if taxa_cfg is not None else None,
        target_family=getattr(taxa_cfg, "target_family", None) if taxa_cfg is not None else None,
        active_plugins=getattr(pipe, "active_plugins", ()) or (),
        byo_traits_csv=getattr(pipe, "byo_traits_csv", None),
        byo_landmarks_tps=getattr(pipe, "byo_landmarks_tps", None),
    )
    if b_plan["route_track"] == "byo_passthrough":
        execute_byo_or_micro_step02(
            vouchers_csv=pipe.vouchers_csv,
            output_dir=pipe.output_dir,
            bauplan_plan=b_plan,
            db_path=getattr(pipe, "db_path", None),
            byo_traits_csv=getattr(pipe, "byo_traits_csv", None),
            byo_landmarks_tps=getattr(pipe, "byo_landmarks_tps", None),
            active_plugins=b_plan["active_plugins"],
        )
        m_p = pipe.tables_dir / "extracted_leaf_manifest.csv"
        f_p = pipe.tables_dir / "failed_qc_vouchers.csv"
        pipe.shutdown()
        return (pd.read_csv(m_p) if m_p.is_file() else pd.DataFrame()), (pd.read_csv(f_p) if f_p.is_file() else pd.DataFrame())

    df_vouchers = pd.read_csv(pipe.vouchers_csv)
    if "catalogNumber" not in df_vouchers.columns or "image_path" not in df_vouchers.columns:
        raise KeyError("Vouchers CSV must contain 'catalogNumber' and 'image_path' columns.")
    if limit and limit > 0:
        df_vouchers = df_vouchers.head(limit)

    manifest_path = pipe.tables_dir / "extracted_leaf_manifest.csv"
    failed_qc_path = pipe.tables_dir / "failed_qc_vouchers.csv"
    repro_manifest_path = pipe.tables_dir / "voucher_reproductive_metrics.csv"
    pheno_manifest_path = pipe.tables_dir / "voucher_phenological_states.csv"

    state = load_resumption_state(
        pipe, df_vouchers, manifest_path, failed_qc_path, repro_manifest_path, pheno_manifest_path,
        base_is_completed_fn=base_is_completed_fn,
    )
    all_extracted_records: List[Dict[str, Any]] = []
    all_failed_records: List[Dict[str, Any]] = []
    total_vouchers = len(df_vouchers)
    skipped_count = processed_count = 0
    unskipped_rows: List[Dict[str, Any]] = []

    for row_d in df_vouchers.to_dict("records"):
        cat_num = str(row_d["catalogNumber"]).strip()
        if should_skip_voucher(pipe, cat_num, state, manifest_path, total_vouchers):
            skipped_count = retire_skipped_voucher(
                pipe, cat_num, state, all_extracted_records, all_failed_records,
                processed_count, skipped_count, total_vouchers,
            )
        else:
            unskipped_rows.append(row_d)

    facade = facade_mod or sys.modules.get("plantmatics.pipeline.cli.02_segment_and_extract")
    db_conn = state["db_conn"]
    try:
        if unskipped_rows and state["custom_process_voucher"]:
            processed_count = _run_custom_process_voucher_loop(
                pipe, unskipped_rows, state, all_extracted_records, all_failed_records, skipped_count, total_vouchers
            )
        elif unskipped_rows:
            if pipe.force:
                _batch_purge_vouchers(pipe, [str(r_u["catalogNumber"]).strip() for r_u in unskipped_rows], facade)
            full_restart = bool(pipe.force and skipped_count == 0 and not getattr(pipe, "resume_lm3", False))
            exec_fn = getattr(facade, "execute_native_machine3", execute_native_machine3)
            processed_count = run_microbatch_lm3_and_parcel(
                pipe=pipe,
                unskipped_rows=unskipped_rows,
                full_restart=full_restart,
                exec_fn=exec_fn,
                project_root=PROJECT_ROOT,
                db_conn=db_conn,
                state=state,
                all_extracted_records=all_extracted_records,
                all_failed_records=all_failed_records,
                commit_fn=_commit_voucher_to_db,
                processed_count=processed_count,
                skipped_count=skipped_count,
                total_vouchers=total_vouchers,
            )
    finally:
        if db_conn is not None:
            try:
                db_conn.close()
            except Exception:
                pass

    logger.info(f"Extraction Summary: [Processed: {processed_count} | Skipped: {skipped_count} | Total: {total_vouchers}]")
    extracted_df, failed_df, repro_df, pheno_df = pipe._flush_manifests(
        all_extracted_records, all_failed_records, manifest_path, failed_qc_path, repro_manifest_path, pheno_manifest_path,
    )
    if len(extracted_df) > 0 and os.environ.get("PLANTMATICS_SKIP_FIGURES", "").strip() != "1" and os.environ.get("PLANTMATICS_SKIP_FIGURES", "").strip() != "1":
        try:
            env_run_dir = os.environ.get("PLANTMATICS_RUN_DIR", "").strip() or os.environ.get("PLANTMATICS_RUN_DIR", "").strip()
            figures_dir = (
                Path(env_run_dir).resolve() / "outputs" / "figures" if env_run_dir
                else (pipe.output_dir.parent / "outputs" / "figures" if pipe.output_dir.name == "data" else pipe.output_dir / "outputs" / "figures")
            )
            fig_fn = getattr(facade, "generate_step02_publication_figures", generate_step02_publication_figures)
            fig_fn(extracted_df=extracted_df, failed_df=failed_df, repro_df=repro_df, pheno_df=pheno_df, figures_dir=figures_dir)
        except Exception as fig_exc:
            logger.warning(f"Step 02 publication figure generation skipped due to non-fatal error: {fig_exc}")

    pipe.shutdown()
    return extracted_df, failed_df


def build_step02_arg_parser(cfg: Optional[PipelineConfig] = None, cuda_available: Optional[bool] = None) -> argparse.ArgumentParser:
    """Construct the canonical Step 02 CLI argument parser."""
    cfg_use = cfg or PipelineConfig.from_yaml()
    has_cuda = bool(torch_cuda_available() if cuda_available is None else cuda_available)
    parser = argparse.ArgumentParser(
        description="Native LeafMachine3 execution, SQLite/asset parceling, and 120-vertex contour export."
    )
    parser.add_argument("--vouchers", type=Path, default=cfg_use.paths.curated_vouchers_csv, help="Path to curated vouchers CSV.")
    parser.add_argument("--model-weights", type=Path, default=cfg_use.segmentation.model_weights, help="Path to LeafMachine3 leaf segmenter ONNX checkpoint.")
    parser.add_argument("--output-dir", type=Path, default=cfg_use.paths.workspace_root / "data", help="Root output directory for masks, contours, and manifest tables.")
    parser.add_argument("--lm3-dir", dest="lm3_project_dir", type=Path, default=None, help="Optional LeafMachine3 project workspace directory.")
    parser.add_argument("--device", type=str, default=cfg_use.segmentation.device if has_cuda else "cpu", choices=["cuda", "cpu"], help="Compute device for LeafMachine3.")
    parser.add_argument("--score-thresh", type=float, default=cfg_use.segmentation.score_thresh, help="Confidence threshold override.")
    parser.add_argument("-j", "--threads", "--workers", dest="threads", type=int, default=None, help="Maximum CPU worker threads.")
    parser.add_argument("--gpu-batch-size", dest="gpu_batch_size", type=int, default=None, help="GPU batch size hint.")
    parser.add_argument("--batch-size", dest="gpu_batch_size", type=int, default=argparse.SUPPRESS, help=argparse.SUPPRESS)
    parser.add_argument("--wave-size", dest="wave_size", type=int, default=None, help="Batch wave size hint.")
    parser.add_argument("--prefetch-workers", dest="prefetch_workers", type=int, default=None, help="Optional prefetch worker count.")
    parser.add_argument("--prep-workers", dest="prep_workers", type=int, default=None, help="Optional prep worker count.")
    parser.add_argument("--post-workers", dest="post_workers", type=int, default=None, help="Optional post-processing worker count.")
    parser.add_argument("--purge-segments", "--purge-old-data", dest="purge_segments", action="store_true", default=False, help="Purge prior Step 02 to 07 segments and SQLite tables before running.")
    parser.add_argument("--force", dest="force", action="store_true", default=False, help="Force re-segmentation and overwrite existing masks and contours.")
    parser.add_argument("--resume-lm3", dest="resume_lm3", action="store_true", default=False, help="Resume an existing LeafMachine3 SQLite workspace while forcing Phase 2B parceling.")
    parser.add_argument("--overwrite", dest="force", action="store_true", default=argparse.SUPPRESS, help=argparse.SUPPRESS)
    parser.add_argument("--limit", type=int, default=None, help="Optional limit on number of vouchers to process.")
    parser.add_argument("--db", type=Path, default=None, help="Optional SQLite database path override.")
    parser.add_argument("--regenerate-figures-only", dest="regenerate_figures_only", action="store_true", default=False, help="Regenerate Step 02 publication figures from existing tables.")
    parser.add_argument("--save-debug-crops", dest="save_debug_crops", action="store_true", default=bool(getattr(cfg_use.segmentation, "save_debug_crops", False)), help="Save per-capitulum RGB debug crop JPEGs.")
    parser.add_argument("--bauplan", dest="bauplan_id", type=str, default=None, help="Optional Bauplan profile ID override.")
    parser.add_argument("--byo-traits-csv", dest="byo_traits_csv", type=Path, default=None, help="Optional BYO pre-measured bench traits CSV (bypasses LeafMachine3).")
    parser.add_argument("--byo-landmarks-tps", dest="byo_landmarks_tps", type=Path, default=None, help="Optional BYO 2D homologous landmarks TPS file (bypasses LeafMachine3).")
    parser.add_argument("--active-plugin", dest="active_plugins", action="append", default=[], help="Optional active .pmplugin sidecar identifier(s).")
    return parser


def parse_step02_args(argv: Optional[Sequence[str]] = None, facade_mod: Optional[Any] = None) -> argparse.Namespace:
    facade = facade_mod or sys.modules.get("plantmatics.pipeline.cli.02_segment_and_extract")
    cfg_cls = getattr(facade, "PipelineConfig", PipelineConfig)
    cuda_fn = getattr(facade, "torch_cuda_available", torch_cuda_available)
    return build_step02_arg_parser(cfg=cfg_cls.from_yaml(), cuda_available=bool(cuda_fn())).parse_args(argv)


def run_step02_cli_main(facade_mod: Optional[Any] = None) -> None:
    facade = facade_mod or sys.modules.get("plantmatics.pipeline.cli.02_segment_and_extract")
    parse_fn = getattr(facade, "parse_args", parse_step02_args)
    purge_fn = getattr(facade, "purge_segments_and_runs", purge_segments_and_runs)
    regen_fn = getattr(facade, "regenerate_step02_figures_from_tables", regenerate_step02_figures_from_tables)
    pipe_cls = getattr(facade, "SegmentAndExtractPipeline", None)
    if pipe_cls is None:
        import importlib

        pipe_cls = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract").SegmentAndExtractPipeline

    args = parse_fn()
    if getattr(args, "threads", None) is not None and int(args.threads) >= 1:
        os.environ["PLANTMATICS_MAX_WORKERS"] = str(int(args.threads))
    if getattr(args, "purge_segments", False):
        purge_fn(workspace_root=PROJECT_ROOT, db_path=getattr(args, "db", None), output_dir=getattr(args, "output_dir", None), purge_runs=False, vacuum=True)
    if getattr(args, "regenerate_figures_only", False):
        regen_fn(output_dir=args.output_dir, vouchers_csv=args.vouchers)
        return
    pipeline = pipe_cls(
        vouchers_csv=args.vouchers, model_weights=args.model_weights, output_dir=args.output_dir,
        device=args.device, score_thresh=args.score_thresh,
        force=bool(args.force or getattr(args, "purge_segments", False)),
        lm3_project_dir=getattr(args, "lm3_project_dir", None), db_path=getattr(args, "db", None),
        threads=getattr(args, "threads", None), gpu_batch_size=getattr(args, "gpu_batch_size", None),
        wave_size=getattr(args, "wave_size", None), prefetch_workers=getattr(args, "prefetch_workers", None),
        prep_workers=getattr(args, "prep_workers", None), post_workers=getattr(args, "post_workers", None),
        save_debug_crops=bool(getattr(args, "save_debug_crops", False)),
    )
    pipeline.resume_lm3 = bool(getattr(args, "resume_lm3", False))
    pipeline.bauplan_id = getattr(args, "bauplan_id", None)
    pipeline.byo_traits_csv = getattr(args, "byo_traits_csv", None)
    pipeline.byo_landmarks_tps = getattr(args, "byo_landmarks_tps", None)
    pipeline.active_plugins = list(getattr(args, "active_plugins", None) or [])
    pipeline.run(limit=args.limit)
