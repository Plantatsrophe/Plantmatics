#!/usr/bin/env python3
"""
plantmatics/vision/lm3/lm3_data_loader.py
=================================
Scale calibration ingestion, working-frame coordinate unscaling, precomputed
plant label loading, and shared Step 02 data structures (`DetectedInstance` and
`_VoucherFinalizeBundle`) for LeafMachine3 (LM3).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import logging
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np

logger = logging.getLogger("LM3_PostProcessing")

LM3_PLANT_CLASSES: Dict[int, str] = {
    0: "Leaf_WHOLE",
    1: "Leaf_PARTIAL",
    2: "Seed_Fruit_ONE",
    3: "Seed_Fruit_MANY",
    4: "Flower_ONE",
    5: "Flower_MANY",
    6: "Bud",
    7: "Roots",
    8: "Wood",
}
LM3_LEAF_CLASS_IDS: Tuple[int, ...] = (0, 1)
LM3_REPRODUCTIVE_CLASS_IDS: Tuple[int, ...] = (2, 3, 4, 5, 6)
LM3_SINGLE_CAPITULUM_CLASS_IDS: Tuple[int, ...] = (2, 4, 6)

DEFAULT_HERBARIUM_DPI: float = 600.0
DEFAULT_PX_PER_CM: float = DEFAULT_HERBARIUM_DPI / 2.54
DEFAULT_PX_PER_MM: float = DEFAULT_PX_PER_CM / 10.0
_CALIBRATED_SCALE_SOURCES: Tuple[str, ...] = (
    "ruler_calibrated",
    "measured_from_ruler",
    "measured_from_fieldprism",
    "manual_landmark_calibrated",
)


@dataclass
class DetectedInstance:
    """Represents a segmented botanical instance on a herbarium sheet."""

    catalog_number: str
    leaf_id: int
    bbox: Tuple[int, int, int, int]
    mask: np.ndarray
    score: float
    class_id: int
    plant_individual_id: int = 0
    solidity: float = 0.0
    midrib_angle_deg: float = 0.0
    pixels_per_mm: Optional[float] = None
    is_calibrated_mm: bool = False
    crop_offset: Tuple[int, int] = (0, 0)
    mask_origin: Tuple[int, int] = (0, 0)
    trim_meta: Optional[Dict[str, Any]] = None
    pcd_bbox: Optional[Tuple[int, int, int, int]] = None
    circularity: float = 0.0
    extent: float = 0.0
    aspect_ratio: float = 0.0
    area_mm2: float = np.nan
    mask_path: Optional[str] = None
    contour_path: Optional[str] = None
    petiole_mask: Optional[np.ndarray] = None
    hole_mask: Optional[np.ndarray] = None
    keypoints_31: Optional[Dict[str, Tuple[float, float, float]]] = None
    work_scale: float = 1.0
    cf_source: str = "measured_from_ruler"
    archetype_score: float = 0.0
    petiole_width_px: Optional[float] = None
    petiole_width_mm: Optional[float] = None
    blade_length_px: Optional[float] = None
    blade_width_px: Optional[float] = None
    ect_path: Optional[str] = None
    blade_cie_l_norm: float = np.nan
    blade_cie_l_sd: float = np.nan
    blade_cie_l_sheet_delta: float = np.nan
    blade_cie_a_delta: float = np.nan
    blade_cie_b_delta: float = np.nan
    base_angle_deg: float = float("nan")
    apex_angle_deg: float = float("nan")
    lamina_curvature: float = float("nan")
    lamina_trace_length_px: float = float("nan")
    bbox_x1: Optional[int] = None
    bbox_y1: Optional[int] = None
    bbox_x2: Optional[int] = None
    bbox_y2: Optional[int] = None
    blade_cie_l_q85_sheet_delta: float = float("nan")
    basal_zone_cie_l_delta: float = float("nan")
    is_abaxial_pressed_leaf: bool = False
    abaxial_cie_l_sheet_delta: float = float("nan")
    has_native_petiole_mask: bool = False


@dataclass
class _VoucherFinalizeBundle:
    """Per-voucher organismal post-processing bundle for SQLite and CSV persistence."""

    catalog_number: str
    image_path: str
    extracted_records: List[Dict[str, Any]]
    failure_record: Optional[Dict[str, Any]]
    repro_record: Optional[Dict[str, Any]] = None
    pheno_record: Optional[Dict[str, Any]] = None
    repro_by_pid: Dict[int, Dict[str, Any]] = field(default_factory=dict)
    pheno_by_pid: Dict[int, Dict[str, Any]] = field(default_factory=dict)
    crowns_by_pid: Dict[int, Tuple[float, float]] = field(default_factory=dict)
    rosette_centroids_by_pid: Dict[int, Tuple[float, float]] = field(default_factory=dict)
    by_plant_petiole: Dict[int, Dict[str, Any]] = field(default_factory=dict)
    contour_coords_by_leaf: Dict[int, List[List[float]]] = field(default_factory=dict)
    partial_vestiture_records: List[Dict[str, Any]] = field(default_factory=list)


def _resolve_scale_source(
    pixels_per_mm: Optional[float], is_calibrated_mm: bool, cf_source: str = ""
) -> str:
    """Map `(pixels_per_mm, is_calibrated_mm, cf_source)` onto canonical Step 02 `scale_source`."""
    cf_low = str(cf_source or "").strip().lower()
    if cf_low == "tick_lattice_unboxed":
        return "tick_lattice_unboxed"
    if is_calibrated_mm and pixels_per_mm is not None and np.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0:
        return "measured_from_fieldprism" if cf_low == "measured_from_fieldprism" else "ruler_calibrated"
    if pixels_per_mm is not None and np.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0:
        return "mp_estimated"
    return "uncalibrated"


def compute_lm3_work_scale(
    sheet_shape: Any,
    sheet_w: Optional[int] = None,
    max_working_dim: int = 3200,
) -> float:
    """Compute LeafMachine3 working-frame downscale factor `work_scale`."""
    if isinstance(sheet_shape, (tuple, list, np.ndarray)):
        if len(sheet_shape) < 2:
            return 1.0
        h, w = int(sheet_shape[0]), int(sheet_shape[1])
        if sheet_w is not None and max_working_dim == 3200:
            max_working_dim = int(sheet_w)
    elif isinstance(sheet_shape, (int, float, np.number)) and sheet_w is not None:
        h, w = int(sheet_shape), int(sheet_w)
    else:
        return 1.0
    if max_working_dim <= 0:
        return 1.0
    max_dim = max(h, w)
    if max_dim <= 0 or max_dim <= int(max_working_dim):
        return 1.0
    return float(max_working_dim) / float(max_dim)


def unscale_working_bbox_to_sheet(
    bbox_work: Tuple[Union[int, float], Union[int, float], Union[int, float], Union[int, float]],
    work_scale: float,
    sheet_shape: Optional[Tuple[int, int]] = None,
) -> Tuple[int, int, int, int]:
    """Divide working-frame `(ymin, xmin, ymax, xmax)` by `work_scale` and clamp to `sheet_shape`."""
    eff_scale = float(work_scale) if (work_scale is not None and float(work_scale) > 0.0) else 1.0
    y1 = int(round(float(bbox_work[0]) / eff_scale))
    x1 = int(round(float(bbox_work[1]) / eff_scale))
    y2 = int(round(float(bbox_work[2]) / eff_scale))
    x2 = int(round(float(bbox_work[3]) / eff_scale))
    if sheet_shape is not None and len(sheet_shape) >= 2:
        h, w = int(sheet_shape[0]), int(sheet_shape[1])
        if h > 0 and w > 0:
            y1, y2 = max(0, min(h, y1)), max(0, min(h, y2))
            x1, x2 = max(0, min(w, x1)), max(0, min(w, x2))
    return y1, x1, y2, x2


def normalize_pixels_per_mm(pixels_per_mm: Optional[float]) -> Optional[float]:
    """Normalize a positive linear scale factor to `pixels_per_mm`."""
    if pixels_per_mm is None:
        return None
    try:
        val = float(pixels_per_mm)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(val) or val <= 0.0:
        return None
    return float(1.0 / val) if val < 0.25 else val


def resolve_px_per_cm(
    pixels_per_mm: Optional[float] = None,
    px_per_cm: Optional[float] = None,
    default_dpi: float = DEFAULT_HERBARIUM_DPI,
    sheet_shape: Optional[Tuple[int, int]] = None,
) -> float:
    """Resolve empirical ruler conversion factor in pixels per centimeter (`px_per_cm`)."""
    if px_per_cm is not None and not np.isnan(px_per_cm) and float(px_per_cm) > 0.0:
        return float(px_per_cm)
    ppm = normalize_pixels_per_mm(pixels_per_mm)
    if ppm is not None:
        return ppm * 10.0
    fallback_px_cm = float(default_dpi) / 2.54 if float(default_dpi) > 0.0 else DEFAULT_PX_PER_CM
    if sheet_shape is not None and max(sheet_shape) <= 500:
        return max(40.0, fallback_px_cm * (float(max(sheet_shape)) / 2400.0))
    return fallback_px_cm


from plantmatics.vision.lm3.step02_ruler_calibration_io import (  # noqa: E402
    RulerCalibrationMap,
    _extract_catalog_number,
    _parse_calibration_row,
    _resolve_scale_provenance,
    load_ruler_calibration_records,
    load_ruler_calibrations,
)

__all__ = [
    "LM3_PLANT_CLASSES", "LM3_LEAF_CLASS_IDS", "LM3_REPRODUCTIVE_CLASS_IDS",
    "LM3_SINGLE_CAPITULUM_CLASS_IDS", "DEFAULT_HERBARIUM_DPI", "DEFAULT_PX_PER_CM",
    "DEFAULT_PX_PER_MM", "_CALIBRATED_SCALE_SOURCES", "DetectedInstance",
    "_VoucherFinalizeBundle", "_resolve_scale_source", "compute_lm3_work_scale",
    "unscale_working_bbox_to_sheet", "normalize_pixels_per_mm", "resolve_px_per_cm",
    "RulerCalibrationMap", "load_ruler_calibration_records",
    "load_ruler_calibrations",
]
