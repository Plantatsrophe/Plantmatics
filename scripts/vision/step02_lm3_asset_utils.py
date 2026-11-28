#!/usr/bin/env python3
"""
===============================================================================
Module: step02_lm3_asset_utils.py
Project: Plantmatics: Integrative Taxonomic Delimitation Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
    Low-level polygon rasterization, oriented-mask hard-linking, and `.h5` to
    `32 x 360` `.npy` ECT extraction helpers for `step02_lm3_db_parceler.py`.
===============================================================================
"""

from __future__ import annotations

import json
import logging
import math
import os
import shutil
from pathlib import Path
from typing import Any, List, Optional, Tuple

import cv2
import numpy as np

from scripts.vision.leaf_geometry_utils import save_leaf_mask_png
from scripts.vision.lm3_compat import compute_leaf_ect_descriptor, polygon_mask
from scripts.vision.lm3_data_loader import unscale_working_bbox_to_sheet

logger = logging.getLogger("SegmentAndExtract")


def _safe_float(val: Any) -> Optional[float]:
    if val is None:
        return None
    try:
        f = float(val)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def _decode_working_polys_to_native_crop(
    polys_json: List[str],
    crop_box_work: Tuple[float, float, float, float],
    work_scale: float,
    sheet_hw: Tuple[int, int],
) -> Tuple[np.ndarray, Tuple[int, int], Tuple[int, int, int, int]]:
    """Rasterize working-frame polygon rings into a native-sheet-resolution local binary mask."""
    sh, sw = int(sheet_hw[0]), int(sheet_hw[1])
    ws = float(work_scale) if (work_scale and float(work_scale) > 0.0) else 1.0
    wx1, wy1, wx2, wy2 = crop_box_work
    ymin, xmin, ymax, xmax = unscale_working_bbox_to_sheet((wy1, wx1, wy2, wx2), ws, (sh, sw))
    ch, cw = max(1, ymax - ymin), max(1, xmax - xmin)
    acc = np.zeros((ch, cw), dtype=np.uint8)
    for raw_js in polys_json:
        if not raw_js:
            continue
        try:
            pts = np.asarray(json.loads(raw_js), dtype=np.float64).reshape(-1, 2)
        except Exception:
            continue
        if len(pts) < 3:
            continue
        pts_native = (pts / ws) - np.array([float(xmin), float(ymin)], dtype=np.float64)
        acc |= (polygon_mask(pts_native, (ch, cw)).astype(np.uint8) * 255)
    return acc, (xmin, ymin), (ymin, xmin, ymax, xmax)


def _oriented_mask_filename(
    stem: str, det_box_work: Tuple[float, float, float, float], friendly: str = "lamina"
) -> str:
    x1, y1, x2, y2 = (int(round(float(v))) for v in det_box_work)
    return f"{stem}__or-SEG-{friendly}__{x1}_{y1}_{x2}_{y2}.png"


def _extract_ect_npy_from_h5(
    h5_path: Optional[str],
    fallback_mask_u8: np.ndarray,
    ect_out_path: Path,
    num_thresh: int = 32,
    num_dirs: int = 360,
    already_oriented: bool = True,
) -> Optional[str]:
    """Read raw `ect_data/matrix` from LM3 `.h5`, roll to tip-up `phi = 0`, resize to `32 x 360`, and save `.npy`."""
    ect_out_path.parent.mkdir(parents=True, exist_ok=True)
    ext_cnts, _ = cv2.findContours(((fallback_mask_u8 > 0).astype(np.uint8)) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    n_islands = sum(1 for c in ext_cnts if len(c) >= 3 and cv2.contourArea(c) >= 8.0)
    if n_islands <= 1 and h5_path and Path(h5_path).is_file():
        try:
            import h5py

            with h5py.File(str(h5_path), "r") as hf:
                ect_grp = hf["ect_data"]
                mat = np.asarray(ect_grp["matrix"][:], dtype=np.float32)
                k_up = int(ect_grp.attrs.get("theta_up_index", 0) or 0)
                if k_up != 0 and mat.ndim == 2 and mat.shape[1] > 0:
                    mat = np.roll(mat, -k_up, axis=1)
                if mat.shape != (int(num_thresh), int(num_dirs)):
                    mat = cv2.resize(
                        mat, (int(num_dirs), int(num_thresh)), interpolation=cv2.INTER_LINEAR
                    ).astype(np.float32)
                np.save(str(ect_out_path), mat)
                return str(ect_out_path)
        except Exception as exc:
            logger.debug("ECT .h5 read fallback for %s: %s", h5_path, exc)

    mat_fb = compute_leaf_ect_descriptor(
        fallback_mask_u8,
        num_dirs=int(num_dirs),
        num_thresh=int(num_thresh),
        output_path=ect_out_path,
        already_oriented=already_oriented,
    )
    return str(ect_out_path) if mat_fb is not None else None


def _materialize_mask_asset(
    oriented_png: Optional[Path],
    fallback_mask_u8: np.ndarray,
    catalog_number: str,
    leaf_idx: int,
    output_dir: Path,
) -> Tuple[str, np.ndarray, bool]:
    """Materialize `data/masks/<cat>_leaf<k>.png` from LM3 `Leaf_Oriented/Lamina_Mask` (or unoriented fallback)."""
    masks_dir = output_dir / "masks"
    masks_dir.mkdir(parents=True, exist_ok=True)
    dst_png = masks_dir / f"{catalog_number}_leaf{leaf_idx}.png"
    if oriented_png is not None and oriented_png.is_file():
        m_ori = cv2.imread(str(oriented_png), cv2.IMREAD_GRAYSCALE)
        if m_ori is not None and int(np.count_nonzero(m_ori)) > 0:
            m_u8 = np.where(m_ori > 0, 255, 0).astype(np.uint8)
            dst_png.unlink(missing_ok=True)
            try:
                os.link(oriented_png, dst_png)
            except OSError:
                shutil.copy2(oriented_png, dst_png)
            return str(dst_png), m_u8, True
    saved_p = save_leaf_mask_png(fallback_mask_u8, catalog_number, leaf_idx, output_dir)
    return saved_p, np.where(fallback_mask_u8 > 0, 255, 0).astype(np.uint8), False


__all__ = [
    "_safe_float",
    "_decode_working_polys_to_native_crop",
    "_oriented_mask_filename",
    "_extract_ect_npy_from_h5",
    "_materialize_mask_asset",
]

