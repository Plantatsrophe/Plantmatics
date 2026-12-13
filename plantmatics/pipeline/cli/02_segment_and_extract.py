#!/usr/bin/env python3
"""
===============================================================================
Script: 02_segment_and_extract.py
Project: Plantmatics: Integrative Taxonomic Delimitation Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
    Production Runner for Step 02:
    Native `LeafMachine3` (`leafmachine3.machine3`) execution and read-only
    `<run_name>.sqlite` + `Leaf_Oriented` asset parceler for *Packera*
    morphometrics and taxonomic synthesis.

    Key Capabilities:
      1. Zero-Copy Input Staging: Stages curated voucher scans into
         `<lm3_project>/input_vouchers/` via symlinks (with hard-link fallback
         when distinct catalogNumbers share an image file) and synthesizes
         `LM3_settings.plantmatics.yaml` with 100% untouched LeafMachine3 ML
         and geometric thresholds.
      2. Native 19-Stage LeafMachine3 Execution: Runs `leafmachine3.machine3`
         inside `.venv_LM3` with crash-resumable `image_status` tracking,
         `UNet++ v9` + `LLR_Hyst_KeepBlobs` paper removal, `DINOv3` ruler
         verification + lattice scale solving, 31-keypoint pose landmarking,
         petiole width, bilateral symmetry, `Leaf_Oriented` masks, and `.h5` ECT.
      3. Working-Frame Unscaling & *Packera* Organismal Readout: Unscales
         working-frame SQLite measurements by `work_scale`, partitions multi-ramet
         sheets (`plant_individual_id`), classifies `basal` vs. `cauline` shoot
         zones (`< 6.0 mm` bractlet guard), computes `UNet++`-masked CIELAB wool
         deltas and *Packera* margin/base traits, and counts per-ramet corymb
         capitula into `data/plantmatics.sqlite` and canonical CSV manifests.
===============================================================================
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import PipelineConfig  # noqa: E402
from plantmatics.core.db.store.db import purge_segments_and_runs  # noqa: E402
from plantmatics.vision.sidecars.capitulum_phenology_classifier import (  # noqa: E402
    classify_single_capitulum,
    classify_voucher_phenology,
)
from plantmatics.vision.morphology.leaf_geometry_utils import (  # noqa: E402
    approximate_petiole_and_scape_metrics,
    cluster_plant_individuals,
    compute_lm3_shape_metrics,
    estimate_rosette_crown_point,
    export_standardized_contour,
    save_leaf_mask_png,
)
from plantmatics.vision.lm3.lm3_compat import (  # noqa: E402
    DBSCAN,
    compute_leaf_ect_descriptor,
    normalize_lm3_keypoints_dict,
    torch_cuda_available,
)
from plantmatics.vision.lm3.lm3_data_loader import (  # noqa: E402
    DetectedInstance,
    _VoucherFinalizeBundle,
    _resolve_scale_source,
)
from plantmatics.vision.morphology.organ_crown_metrics import classify_leaf_zone_anatomical  # noqa: E402
from plantmatics.vision.sidecars.step02_capitulum_biomarkers_late import compute_capitulum_metrics  # noqa: E402
from plantmatics.figures.vision_plates.step02_figures import (  # noqa: E402
    _atomic_save_matplotlib_fig,
    generate_step02_publication_figures,
    regenerate_step02_figures_from_tables,
)
from plantmatics.vision.morphology.step02_leaf_traits_utils import evaluate_leaf_damage_and_fold_qc  # noqa: E402
from plantmatics.vision.lm3.step02_lm3_db_parceler import (  # noqa: E402
    parcel_lm3_project_db,
    parcel_lm3_specimen_sheet,
)
from plantmatics.vision.lm3.step02_lm3_native_runner import (  # noqa: E402
    build_lm3_subprocess_env,
    execute_native_machine3,
    resolve_lm3_python_executable,
    resolve_voucher_image_path,
    sanitize_voucher_stem,
    stage_voucher_inputs_for_lm3,
    write_plantmatics_lm3_settings_yaml,
)
from plantmatics.vision.morphology.step02_rosette_organismal_readout import (  # noqa: E402
    assemble_packera_voucher_readout,
)
from plantmatics.vision.morphology.step02_photometry_corymb_utils import (  # noqa: E402
    estimate_sheet_paper_cie_l_ref,
)
from plantmatics.vision.lm3.step02_pipe_cli_args import (  # noqa: E402
    build_step02_arg_parser,
    parse_step02_args,
    run_segment_pipeline,
    run_single_voucher_native_lm3,
    run_step02_cli_main,
)
from plantmatics.vision.lm3.step02_pipe_init_checkpoint import (  # noqa: E402
    apply_finalize_bundle,
    atomic_save_csv,
    check_voucher_completed,
    index_completed_vouchers,
    init_segment_pipeline_state,
    purge_voucher_disk_artifacts,
)
from plantmatics.vision.lm3.step02_pipe_manifest_flush import flush_pipeline_manifests  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("SegmentAndExtract")


class SegmentAndExtractPipeline:
    """Native LeafMachine3 execution and SQLite/asset organismal parceling orchestrator."""

    def __init__(
        self,
        vouchers_csv: Union[str, Path],
        model_weights: Union[str, Path],
        output_dir: Union[str, Path],
        device: str = "cuda",
        score_thresh: float = 0.35,
        force: bool = False,
        config: Optional[PipelineConfig] = None,
        lm3_project_dir: Optional[Union[str, Path]] = None,
        stage1_weights: Optional[Union[str, Path]] = None,
        ruler_confidence_thresh: float = 0.50,
        db_path: Optional[Union[str, Path]] = None,
        threads: Optional[int] = None,
        gpu_batch_size: Optional[int] = None,
        wave_size: Optional[int] = None,
        prefetch_workers: Optional[int] = None,
        prep_workers: Optional[int] = None,
        post_workers: Optional[int] = None,
        save_debug_crops: Optional[bool] = None,
        bauplan_id: Optional[str] = None,
        byo_traits_csv: Optional[Union[str, Path]] = None,
        byo_landmarks_tps: Optional[Union[str, Path]] = None,
        active_plugins: Optional[List[str]] = None,
    ) -> None:
        self.bauplan_id = bauplan_id
        self.byo_traits_csv = Path(byo_traits_csv) if byo_traits_csv else None
        self.byo_landmarks_tps = Path(byo_landmarks_tps) if byo_landmarks_tps else None
        self.active_plugins = list(active_plugins or [])
        init_segment_pipeline_state(
            self,
            vouchers_csv=vouchers_csv,
            model_weights=model_weights,
            output_dir=output_dir,
            device=device,
            score_thresh=score_thresh,
            force=force,
            config=config,
            lm3_project_dir=lm3_project_dir,
            stage1_weights=stage1_weights,
            ruler_confidence_thresh=ruler_confidence_thresh,
            db_path=db_path,
            threads=threads,
            gpu_batch_size=gpu_batch_size,
            wave_size=wave_size,
            prefetch_workers=prefetch_workers,
            prep_workers=prep_workers,
            post_workers=post_workers,
            save_debug_crops=save_debug_crops,
        )

    def _apply_finalize_bundle(self, bundle: _VoucherFinalizeBundle) -> None:
        apply_finalize_bundle(self, bundle)

    def shutdown(self) -> None:
        pass

    def _index_completed_vouchers(self) -> Set[str]:
        return index_completed_vouchers(self)

    def is_voucher_completed(self, catalog_number: str) -> bool:
        return check_voucher_completed(self, catalog_number)

    def _purge_voucher_disk_artifacts(self, catalog_number: str) -> None:
        purge_voucher_disk_artifacts(self, catalog_number)

    @staticmethod
    def _atomic_save_csv(df: pd.DataFrame, target_path: Path) -> None:
        atomic_save_csv(df, target_path)

    def process_voucher(
        self,
        catalog_number: str,
        image_path: Path,
        taxon: Optional[str] = None,
        preloaded_img: Optional[np.ndarray] = None,
        _return_bundle: bool = False,
        **_kwargs: Any,
    ) -> Any:
        """Process a single herbarium voucher sheet via native LeafMachine3 and organismal parceling."""
        return run_single_voucher_native_lm3(
            self,
            catalog_number=catalog_number,
            image_path=image_path,
            taxon=taxon,
            preloaded_img=preloaded_img,
            _return_bundle=_return_bundle,
            facade_mod=sys.modules.get(__name__),
        )

    def _flush_manifests(
        self,
        all_extracted_records: List[Dict[str, Any]],
        all_failed_records: List[Dict[str, Any]],
        manifest_path: Path,
        failed_qc_path: Path,
        repro_manifest_path: Path,
        pheno_manifest_path: Path,
    ) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
        return flush_pipeline_manifests(
            self,
            all_extracted_records=all_extracted_records,
            all_failed_records=all_failed_records,
            manifest_path=manifest_path,
            failed_qc_path=failed_qc_path,
            repro_manifest_path=repro_manifest_path,
            pheno_manifest_path=pheno_manifest_path,
        )

    def run(self, limit: Optional[int] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
        return run_segment_pipeline(
            self,
            limit=limit,
            facade_mod=sys.modules.get(__name__),
            base_is_completed_fn=SegmentAndExtractPipeline.is_voucher_completed,
        )


Step02SegmentAndExtract = SegmentAndExtractPipeline


def parse_args() -> argparse.Namespace:
    return parse_step02_args(facade_mod=sys.modules.get(__name__))


def main() -> None:
    run_step02_cli_main(facade_mod=sys.modules.get(__name__))


__all__ = [
    "PROJECT_ROOT",
    "PipelineConfig",
    "DBSCAN",
    "logger",
    "DetectedInstance",
    "_VoucherFinalizeBundle",
    "_resolve_scale_source",
    "cluster_plant_individuals",
    "compute_lm3_shape_metrics",
    "estimate_rosette_crown_point",
    "approximate_petiole_and_scape_metrics",
    "classify_leaf_zone_anatomical",
    "classify_single_capitulum",
    "classify_voucher_phenology",
    "export_standardized_contour",
    "save_leaf_mask_png",
    "compute_capitulum_metrics",
    "compute_leaf_ect_descriptor",
    "evaluate_leaf_damage_and_fold_qc",
    "normalize_lm3_keypoints_dict",
    "estimate_sheet_paper_cie_l_ref",
    "torch_cuda_available",
    "sanitize_voucher_stem",
    "resolve_voucher_image_path",
    "stage_voucher_inputs_for_lm3",
    "write_plantmatics_lm3_settings_yaml",
    "resolve_lm3_python_executable",
    "build_lm3_subprocess_env",
    "execute_native_machine3",
    "parcel_lm3_specimen_sheet",
    "parcel_lm3_project_db",
    "assemble_packera_voucher_readout",
    "generate_step02_publication_figures",
    "regenerate_step02_figures_from_tables",
    "_atomic_save_matplotlib_fig",
    "purge_segments_and_runs",
    "SegmentAndExtractPipeline",
    "Step02SegmentAndExtract",
    "build_step02_arg_parser",
    "parse_args",
    "main",
]

if __name__ == "__main__":
    main()
