#!/usr/bin/env python3
"""
Native LeafMachine3 petiole & blade reconciliation (`step02_lm3_petiole_reconcile.py`).

Uses LeafMachine3's own `leaf_petiole`, `leaf_segmentation` (`Petiole` polygons),
and `leaf_landmark` / `leaf_landmark_measurement` outputs without heuristic
crown-gap fabrication, while fixing three empirical LM3 edge cases:
  1. Slipped `lamina_base` (~15% of petiolate leaves): when `landmark_detector`
     places `lamina_base` partway down a segmented `Petiole` polygon, recover
     the true petiole length from the `Petiole` polygon's geodesic centerline
     and true blade length from the `Leaf` lamina mask span.
  2. Swallowed-petiole `Leaf` masks (~4%): when `leaf_segmenter` emits no
     separate `Petiole` polygon and includes the petiole inside `Leaf`, honor
     `lamina_tip_base_length` instead of double-counting the petiole in `blade_length`.
  3. Border-clipped short stubs: when a basal leaf has no `Petiole` polygon and
     a short landmark trace whose `petiole_tip` hits the `Leaf_WHOLE` YOLO bbox
     border (chopping off a long petiole), mask petiole length to `None`/`NaN`.
"""

from __future__ import annotations

import json
import math
from typing import Any, Dict, Optional, Sequence, Tuple

import cv2
import numpy as np


def _finite_pos(val: Any) -> Optional[float]:
    if val is None:
        return None
    try:
        fv = float(val)
        return fv if (math.isfinite(fv) and fv > 0.0) else None
    except (TypeError, ValueError):
        return None


def _bfs_farthest_mask_pt(mask_u8: np.ndarray, sy: int, sx: int) -> Tuple[int, int, float]:
    """Return `(y, x, geodesic_px)` of the pixel farthest from `(sy, sx)` inside binary `mask_u8`."""
    mh, mw = mask_u8.shape[:2]
    dist = np.full((mh, mw), -1.0, dtype=np.float32)
    dist[sy, sx] = 0.0
    q_y, q_x = [sy], [sx]
    head = 0
    best_y, best_x, best_d = sy, sx, 0.0
    nbrs = (
        (-1, 0, 1.0), (1, 0, 1.0), (0, -1, 1.0), (0, 1, 1.0),
        (-1, -1, 1.4142), (-1, 1, 1.4142), (1, -1, 1.4142), (1, 1, 1.4142),
    )
    while head < len(q_y):
        cy, cx = q_y[head], q_x[head]
        head += 1
        cd = float(dist[cy, cx])
        if cd > best_d:
            best_d, best_y, best_x = cd, cy, cx
        for dy, dx, st in nbrs:
            ny, nx = cy + dy, cx + dx
            if 0 <= ny < mh and 0 <= nx < mw and mask_u8[ny, nx] > 0 and dist[ny, nx] < 0.0:
                dist[ny, nx] = cd + st
                q_y.append(ny)
                q_x.append(nx)
    return best_y, best_x, best_d


def measure_petiole_polygon_arc_px(
    pet_polys_work: Sequence[str],
    work_scale: float = 1.0,
    max_raster_side: int = 256,
) -> float:
    """Compute curved centerline geodesic length (native full-sheet px) of LM3 `Petiole` polygon(s)."""
    ws = float(work_scale) if (math.isfinite(float(work_scale)) and float(work_scale) > 0.0) else 1.0
    total_work_px = 0.0
    for raw_poly in pet_polys_work:
        if not raw_poly:
            continue
        try:
            pts = np.asarray(json.loads(raw_poly), dtype=np.float64)
        except Exception:
            continue
        if pts.ndim != 2 or pts.shape[1] != 2 or len(pts) < 3:
            continue
        xmin, ymin = float(pts[:, 0].min()), float(pts[:, 1].min())
        xmax, ymax = float(pts[:, 0].max()), float(pts[:, 1].max())
        diag_w = math.hypot(xmax - xmin, ymax - ymin)
        if diag_w < 2.0:
            continue
        w_box, h_box = int(math.ceil(xmax - xmin)) + 5, int(math.ceil(ymax - ymin)) + 5
        sc = min(1.0, float(max_raster_side) / float(max(w_box, h_box, 1)))
        mw, mh = max(4, int(round(w_box * sc))), max(4, int(round(h_box * sc)))
        pts_s = np.round((pts - np.array([[xmin - 2.0, ymin - 2.0]])) * sc).astype(np.int32)
        m = np.zeros((mh, mw), dtype=np.uint8)
        cv2.fillPoly(m, [pts_s], 255)
        ys, xs = np.where(m > 0)
        if ys.size < 4:
            total_work_px += diag_w
            continue
        y1, x1, _ = _bfs_farthest_mask_pt(m, int(ys[0]), int(xs[0]))
        _, _, diam_s = _bfs_farthest_mask_pt(m, y1, x1)
        # Octagonal 8-neighbor BFS overestimates straight diagonal spans by ~5%
        arc_w = max(diag_w * 0.92, (diam_s * 0.95) / max(sc, 1e-6))
        total_work_px += arc_w
    return float(total_work_px / ws)


def reconcile_lm3_native_petiole_and_blade(
    *,
    lp_len_work: Optional[float] = None,
    lp_touches_leaf: Optional[int] = 1,
    lm_pet_trace_work: Optional[float] = None,
    lm_blade_len_work: Optional[float] = None,
    pose7_px_native: Optional[float] = None,
    pet_poly_px_native: float = 0.0,
    leaf_mask_span_px_native: Optional[float] = None,
    det_bbox_work: Optional[Tuple[float, float, float, float]] = None,
    pet_tip_work: Optional[Tuple[float, float]] = None,
    work_scale: float = 1.0,
    is_cauline: bool = False,
) -> Dict[str, Any]:
    """
    Reconcile native LM3 petiole length and blade length (in native full-sheet px).

    Returns a dict with:
      - `petiole_length_px`: Optional[float] (native px; None if absent or border-clipped stub)
      - `blade_length_px`: Optional[float] (native px)
      - `petiole_source`: str
      - `slipped_base_recovered`: bool
      - `is_petiole_border_clipped`: bool
      - `has_native_petiole_mask`: bool
    """
    ws = float(work_scale) if (math.isfinite(float(work_scale)) and float(work_scale) > 0.0) else 1.0
    lp_w = _finite_pos(lp_len_work)
    lm_p_w = _finite_pos(lm_pet_trace_work)
    lm_b_w = _finite_pos(lm_blade_len_work)
    pose7_nat = _finite_pos(pose7_px_native)
    poly_nat = _finite_pos(pet_poly_px_native) or 0.0
    span_nat = _finite_pos(leaf_mask_span_px_native)
    lm_b_nat = (lm_b_w / ws) if lm_b_w is not None else None

    lp_ok = lp_w is not None and (lp_touches_leaf is None or int(lp_touches_leaf) != 0)
    base_pet_px: Optional[float] = None
    pet_source = "none"
    if lp_ok and lp_w is not None:
        base_pet_px, pet_source = lp_w / ws, "lm3_leaf_petiole"
    elif lm_p_w is not None:
        base_pet_px, pet_source = lm_p_w / ws, "lm3_landmark_trace"
    elif pose7_nat is not None:
        base_pet_px, pet_source = pose7_nat, "lm3_pose7_polyline"

    has_poly = poly_nat > 0.0
    slipped_recovered = False
    pet_px = base_pet_px
    blade_px: Optional[float] = None

    if has_poly and (base_pet_px is None or poly_nat > 1.35 * max(base_pet_px, 1.0)):
        # LM3 landmark_detector slipped `lamina_base` partway down the Petiole polygon:
        # recover full petiole from LM3's Petiole polygon and blade from LM3's Leaf mask span.
        pet_px = poly_nat
        pet_source = "lm3_petiole_poly_reconciled"
        slipped_recovered = True
        blade_px = span_nat if span_nat is not None else lm_b_nat
    else:
        if has_poly:
            # Cleanly separated Leaf + Petiole polygons: preserve full cordate blade span.
            blade_px = max(lm_b_nat or 0.0, span_nat or 0.0) or None
        else:
            # No separate Petiole polygon: avoid double-counting swallowed petiole inside Leaf span.
            if (
                lm_b_nat is not None
                and span_nat is not None
                and span_nat > 1.25 * lm_b_nat
                and pet_px is not None
                and pet_px > 0.20 * lm_b_nat
            ):
                blade_px = lm_b_nat
            else:
                blade_px = max(lm_b_nat or 0.0, span_nat or 0.0) or None

    border_clipped = False
    if (
        not has_poly
        and not is_cauline
        and pet_px is not None
        and blade_px is not None
        and blade_px > 1.0
        and (pet_px / blade_px) < 0.35
        and pet_tip_work is not None
        and det_bbox_work is not None
        and len(det_bbox_work) == 4
    ):
        bx1, by1, bx2, by2 = (float(v) for v in det_bbox_work)
        ptx, pty = float(pet_tip_work[0]), float(pet_tip_work[1])
        margin_w = min(abs(ptx - bx1), abs(bx2 - ptx), abs(pty - by1), abs(by2 - pty))
        if margin_w <= 6.0:
            border_clipped = True
            pet_px = None
            pet_source = "border_clipped_masked"

    if pet_px is not None and blade_px is not None and blade_px > 1.0:
        if (pet_px / blade_px) > 6.5 and not has_poly:
            pet_px = None
            pet_source = "extreme_unmasked_ratio_masked"

    return {
        "petiole_length_px": round(float(pet_px), 4) if pet_px is not None else None,
        "blade_length_px": round(float(blade_px), 4) if blade_px is not None else None,
        "petiole_source": pet_source,
        "slipped_base_recovered": bool(slipped_recovered),
        "is_petiole_border_clipped": bool(border_clipped),
        "has_native_petiole_mask": bool(lp_ok or has_poly),
    }


__all__ = ["measure_petiole_polygon_arc_px", "reconcile_lm3_native_petiole_and_blade"]
