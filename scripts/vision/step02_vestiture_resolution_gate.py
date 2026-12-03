#!/usr/bin/env python3
"""
Step 02 image-resolution, plant-independent optical focus acuity, and calibrated
physical-scale interior-lamina gating for hair/vestiture texture extractors.

Enforces three strict prerequisites before any foliar vestiture, stem-axil wool,
or phyllary surface-texture metric is computed:
  1. Verified ruler calibration (`is_calibrated_mm == True`) and native physical
     spatial resolution `pixels_per_mm >= min_px_per_mm` (never upsampled;
     higher-DPI scans are downsampled strictly to `target_px_per_mm`).
  2. Plant-independent sheet optical focus acuity (`sheet_acuity >= min_sheet_acuity`),
     measured as tile-P90 Laplacian variance on non-blank sheet tiles at the
     standardized physical sampling scale (labels, rulers, barcodes, outlines),
     rejecting blurry or upscaled soft scans without biasing against lanate leaves.
  3. Strict physical interior erosion (`interior_erode_mm` via L2 distance transform)
     plus optional midrib-corridor exclusion, with ZERO fallback to uneroded edges.
"""

from __future__ import annotations

import json
import math
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

import cv2
import numpy as np

from scripts.vision.lm3_compat import polygon_mask


@dataclass(frozen=True)
class VestitureResolutionGate:
    """Physical resolution, focus acuity, and interior-lamina gate thresholds."""

    min_px_per_mm: float = 15.0
    target_px_per_mm: float = 15.0
    min_sheet_acuity: float = 150.0
    interior_erode_mm: float = 1.2
    midrib_exclude_mm: float = 0.35
    min_interior_px: int = 400
    require_calibrated_mm: bool = True


DEFAULT_VESTITURE_GATE = VestitureResolutionGate()


def compute_sheet_optical_acuity(
    sheet_bgr: Optional[np.ndarray],
    pixels_per_mm: Optional[float],
    target_px_per_mm: float = DEFAULT_VESTITURE_GATE.target_px_per_mm,
    tile_px: int = 128,
    grid_n: int = 10,
) -> float:
    """Measure plant-independent optical focus acuity (tile-P90 Laplacian variance) at standardized physical scale."""
    if sheet_bgr is None or not isinstance(sheet_bgr, np.ndarray) or sheet_bgr.size == 0 or sheet_bgr.ndim < 2:
        return float("nan")
    try:
        ppm = float(pixels_per_mm) if pixels_per_mm is not None else float("nan")
    except (TypeError, ValueError):
        ppm = float("nan")
    if not math.isfinite(ppm) or ppm <= 0.0:
        return float("nan")

    sh, sw = sheet_bgr.shape[:2]
    if sh < tile_px or sw < tile_px:
        return float("nan")

    # Never upsample soft low-DPI scans; only downsample ultra-high-DPI tiles to target_px_per_mm
    scale = min(1.0, float(target_px_per_mm) / ppm)
    src_tile = max(tile_px, int(round(float(tile_px) / max(scale, 0.1))))
    if src_tile > min(sh, sw):
        src_tile = min(sh, sw)

    ys = np.linspace(int(0.05 * sh), max(int(0.05 * sh), sh - src_tile - int(0.05 * sh)), grid_n, dtype=int)
    xs = np.linspace(int(0.05 * sw), max(int(0.05 * sw), sw - src_tile - int(0.05 * sw)), grid_n, dtype=int)
    lap_vars = []
    for y0 in ys:
        y1 = min(sh, int(y0) + src_tile)
        for x0 in xs:
            x1 = min(sw, int(x0) + src_tile)
            crop = sheet_bgr[int(y0) : y1, int(x0) : x1]
            if crop.shape[0] < 32 or crop.shape[1] < 32:
                continue
            gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY) if crop.ndim == 3 else crop
            if float(np.std(gray)) < 10.0:
                continue
            if scale < 0.995:
                nh = max(32, int(round(gray.shape[0] * scale)))
                nw = max(32, int(round(gray.shape[1] * scale)))
                gray = cv2.resize(gray, (nw, nh), interpolation=cv2.INTER_AREA)
            lv = float(cv2.Laplacian(gray, cv2.CV_64F, ksize=3).var())
            if math.isfinite(lv):
                lap_vars.append(lv)
    if len(lap_vars) < 3:
        return float("nan")
    return round(float(np.percentile(lap_vars, 90.0)), 2)


def sheet_passes_vestiture_resolution_gate(
    pixels_per_mm: Optional[float],
    is_calibrated_mm: bool,
    sheet_acuity: Optional[float] = None,
    gate: VestitureResolutionGate = DEFAULT_VESTITURE_GATE,
) -> bool:
    """Return True strictly when physical resolution, calibration, and optical acuity meet the vestiture gate."""
    if gate.require_calibrated_mm and not bool(is_calibrated_mm):
        return False
    if pixels_per_mm is None:
        return False
    try:
        ppm = float(pixels_per_mm)
    except (TypeError, ValueError):
        return False
    if not math.isfinite(ppm) or ppm < float(gate.min_px_per_mm):
        return False
    if gate.min_sheet_acuity > 0.0:
        if sheet_acuity is None:
            return False
        try:
            ac = float(sheet_acuity)
        except (TypeError, ValueError):
            return False
        if not math.isfinite(ac) or ac < float(gate.min_sheet_acuity):
            return False
    return True


def _parse_midvein_pts_local(
    keypoints_31: Optional[Mapping[str, Any]],
    origin_xy: Tuple[int, int],
) -> Optional[np.ndarray]:
    if not isinstance(keypoints_31, Mapping):
        return None
    ox, oy = float(origin_xy[0]), float(origin_xy[1])
    pts = []
    for k, v in keypoints_31.items():
        ks = str(k)
        if not (ks.startswith("midvein_") and ks[8:].isdigit()):
            continue
        try:
            if isinstance(v, Mapping):
                conf = v.get("conf", v.get("confidence"))
                x, y = float(v["x"]), float(v["y"])
            elif isinstance(v, (tuple, list, np.ndarray)) and len(v) >= 2:
                conf = v[2] if len(v) >= 3 else None
                x, y = float(v[0]), float(v[1])
            else:
                continue
            if conf is not None and float(conf) < 0.25:
                continue
            if math.isfinite(x) and math.isfinite(y):
                pts.append((int(ks[8:]), x - ox, y - oy))
        except (KeyError, TypeError, ValueError):
            continue
    if len(pts) < 2:
        return None
    pts.sort(key=lambda t: t[0])
    return np.array([[p[1], p[2]] for p in pts], dtype=np.float64)


def _bordered_distance_transform(mask_bool_or_u8: np.ndarray) -> np.ndarray:
    """Compute L2 distance transform treating image borders strictly as exterior background."""
    padded = cv2.copyMakeBorder((mask_bool_or_u8 > 0).astype(np.uint8), 1, 1, 1, 1, cv2.BORDER_CONSTANT, value=0)
    return cv2.distanceTransform(padded, cv2.DIST_L2, 5)[1:-1, 1:-1]


def prepare_physical_scale_interior_patch(
    rgb_patch: Optional[np.ndarray],
    mask_u8: Optional[np.ndarray],
    pixels_per_mm: Optional[float],
    is_calibrated_mm: bool = True,
    sheet_acuity: Optional[float] = None,
    keypoints_31: Optional[Mapping[str, Any]] = None,
    patch_origin_xy: Tuple[int, int] = (0, 0),
    gate: VestitureResolutionGate = DEFAULT_VESTITURE_GATE,
    max_patch_dim: int = 768,
) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """
    Validate resolution & optical focus gates, downsample strictly to `gate.target_px_per_mm`
    (never upsampling), apply physical-mm interior distance-transform erosion with optional
    midrib exclusion, and return `(rgb_phys, fg_interior_bool)` or `None` if gated out.
    """
    if not sheet_passes_vestiture_resolution_gate(pixels_per_mm, is_calibrated_mm, sheet_acuity, gate):
        return None
    if rgb_patch is None or not isinstance(rgb_patch, np.ndarray) or rgb_patch.size == 0 or rgb_patch.ndim != 3:
        return None

    ppm = float(pixels_per_mm)  # type: ignore[arg-type]
    if mask_u8 is not None and mask_u8.size > 0:
        ys, xs = np.where(mask_u8 > 0)
        if ys.size < gate.min_interior_px:
            return None
        y0_m, y1_m, x0_m, x1_m = int(ys.min()), int(ys.max()) + 1, int(xs.min()), int(xs.max()) + 1
        if rgb_patch.shape[:2] == mask_u8.shape[:2]:
            rgb_sub = rgb_patch[y0_m:y1_m, x0_m:x1_m]
            eff_orig = (int(patch_origin_xy[0]) + x0_m, int(patch_origin_xy[1]) + y0_m)
        else:
            rgb_sub = rgb_patch
            eff_orig = patch_origin_xy
        fg_m = ((mask_u8[y0_m:y1_m, x0_m:x1_m] > 0).astype(np.uint8)) * 255
        if rgb_sub.shape[:2] != fg_m.shape[:2]:
            return None
    else:
        rgb_sub = rgb_patch
        fg_m = np.full(rgb_patch.shape[:2], 255, dtype=np.uint8)
        eff_orig = patch_origin_xy

    # Standardized physical scale (strictly <= 1.0, never upsampling)
    scale = min(1.0, float(gate.target_px_per_mm) / ppm)
    h, w = fg_m.shape[:2]
    if max(h, w) * scale > float(max_patch_dim):
        # Cap giant leaves by cropping around the deepest interior lamina region at exact physical scale
        dist_raw = _bordered_distance_transform(fg_m)
        cy_r, cx_r = np.unravel_index(int(np.argmax(dist_raw)), dist_raw.shape)
        half_raw = int(round(0.5 * float(max_patch_dim) / max(scale, 0.05)))
        ry0, ry1 = max(0, int(cy_r) - half_raw), min(h, int(cy_r) + half_raw)
        rx0, rx1 = max(0, int(cx_r) - half_raw), min(w, int(cx_r) + half_raw)
        rgb_sub = rgb_sub[ry0:ry1, rx0:rx1]
        fg_m = fg_m[ry0:ry1, rx0:rx1]
        eff_orig = (eff_orig[0] + rx0, eff_orig[1] + ry0)
        h, w = fg_m.shape[:2]

    nh, nw = max(16, int(round(h * scale))), max(16, int(round(w * scale)))
    if scale < 0.995:
        rgb_s = cv2.resize(rgb_sub, (nw, nh), interpolation=cv2.INTER_AREA)
        m_s = cv2.resize(fg_m, (nw, nh), interpolation=cv2.INTER_NEAREST)
    else:
        rgb_s = rgb_sub
        m_s = fg_m

    eff_ppm = ppm * scale
    erode_px = max(3.0, float(gate.interior_erode_mm) * eff_ppm)
    dist = _bordered_distance_transform(m_s)
    fg_bool = (dist >= erode_px) & (rgb_s.max(axis=2) > 5)

    # Exclude central midrib vein corridor when LM3 midvein keypoints are present
    mv_pts = _parse_midvein_pts_local(keypoints_31, eff_orig)
    if mv_pts is not None and gate.midrib_exclude_mm > 0.0:
        pts_sc = np.round(mv_pts * scale).astype(np.int32).reshape(-1, 1, 2)
        mid_u8 = np.zeros(m_s.shape[:2], dtype=np.uint8)
        thick = max(2, int(round(float(gate.midrib_exclude_mm) * eff_ppm)))
        cv2.polylines(mid_u8, [pts_sc], False, 255, thickness=thick)
        fg_no_mid = fg_bool & (mid_u8 == 0)
        if int(np.count_nonzero(fg_no_mid)) >= gate.min_interior_px:
            fg_bool = fg_no_mid

    if int(np.count_nonzero(fg_bool)) < gate.min_interior_px:
        return None
    return (rgb_s, fg_bool)


def extract_calibrated_interior_cutout(
    sheet_bgr: Optional[np.ndarray],
    mask_u8: Optional[np.ndarray],
    mask_origin_xy: Tuple[int, int],
    pixels_per_mm: float,
    box_mm: float = 6.0,
) -> Optional[np.ndarray]:
    """Crop a calibrated `box_mm x box_mm` RGB window centered strictly at the deepest interior lamina pixel."""
    if sheet_bgr is None or mask_u8 is None or sheet_bgr.size == 0 or mask_u8.size == 0:
        return None
    if not math.isfinite(float(pixels_per_mm)) or float(pixels_per_mm) <= 0.0:
        return None
    dist = _bordered_distance_transform(mask_u8)
    max_d = float(dist.max())
    if max_d < max(8.0, 1.0 * float(pixels_per_mm)):
        return None
    cy_l, cx_l = np.unravel_index(int(np.argmax(dist)), dist.shape)
    sh, sw = sheet_bgr.shape[:2]
    cy_s, cx_s = int(mask_origin_xy[1]) + int(cy_l), int(mask_origin_xy[0]) + int(cx_l)
    half_px = max(24, min(int(round(0.5 * float(box_mm) * float(pixels_per_mm))), int(round(0.85 * max_d))))
    y0, y1 = max(0, cy_s - half_px), min(sh, cy_s + half_px)
    x0, x1 = max(0, cx_s - half_px), min(sw, cx_s + half_px)
    if (y1 - y0) < 24 or (x1 - x0) < 24:
        return None
    return cv2.cvtColor(sheet_bgr[y0:y1, x0:x1], cv2.COLOR_BGR2RGB)


def _build_gabor_bank() -> List[np.ndarray]:
    kernels: List[np.ndarray] = []
    for sigma, lambd in ((1.5, 4.0), (3.0, 8.0)):
        for theta in (0.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0):
            k = cv2.getGaborKernel((11, 11), sigma, theta, lambd, 0.5, 0.0, ktype=cv2.CV_32F)
            k = k - float(k.mean())
            nrm = float(np.linalg.norm(k))
            if nrm > 1e-6:
                k = k / nrm
            kernels.append(k)
    return kernels


GABOR_BANK: List[np.ndarray] = _build_gabor_bank()
_LBP_R3_OFFSETS: Tuple[Tuple[float, float], ...] = tuple(
    (3.0 * math.sin(2.0 * math.pi * i / 16.0), 3.0 * math.cos(2.0 * math.pi * i / 16.0))
    for i in range(16)
)


def fast_glcm_props_32(q32: np.ndarray) -> Tuple[float, float, float]:
    """Vectorized 32-level symmetric GLCM (distances 1 & 3, 4 angles): dissim, contrast, homog."""
    h, w = q32.shape[:2]
    if h < 6 or w < 6:
        return (float("nan"), float("nan"), float("nan"))
    offsets = ((0, 1), (1, 1), (1, 0), (1, -1), (0, 3), (3, 3), (3, 0), (3, -3))
    dissims, contrasts, homogs = [], [], []
    q_i = q32.astype(np.int32)
    for dy, dx in offsets:
        y0_a, y1_a, x0_a, x1_a = max(0, -dy), min(h, h - dy), max(0, -dx), min(w, w - dx)
        if (y1_a - y0_a) < 2 or (x1_a - x0_a) < 2:
            continue
        diff = np.abs(q_i[y0_a:y1_a, x0_a:x1_a] - q_i[y0_a + dy : y1_a + dy, x0_a + dx : x1_a + dx]).astype(np.float64)
        dissims.append(float(np.mean(diff)))
        contrasts.append(float(np.mean(diff * diff)))
        homogs.append(float(np.mean(1.0 / (1.0 + diff * diff))))
    if not dissims:
        return (float("nan"), float("nan"), float("nan"))
    return (float(np.mean(dissims)), float(np.mean(contrasts)), float(np.mean(homogs)))


def fast_uniform_lbp_r3_entropy(gray_u8: np.ndarray, fg_bool: np.ndarray) -> float:
    """Rotation-invariant uniform LBP (P=16, R=3) Shannon entropy over foreground pixels."""
    h, w = gray_u8.shape[:2]
    if h < 10 or w < 10:
        return float("nan")
    inner = np.zeros_like(fg_bool, dtype=bool)
    inner[3 : h - 3, 3 : w - 3] = fg_bool[3 : h - 3, 3 : w - 3]
    ys, xs = np.where(inner)
    if ys.size < 40:
        return float("nan")
    center = gray_u8[ys, xs].astype(np.float32)
    bits = np.empty((16, ys.size), dtype=np.uint8)
    g_f = gray_u8.astype(np.float32)
    for idx, (dy, dx) in enumerate(_LBP_R3_OFFSETS):
        ry = np.clip(np.rint(ys + dy).astype(np.int32), 0, h - 1)
        rx = np.clip(np.rint(xs + dx).astype(np.int32), 0, w - 1)
        bits[idx] = (g_f[ry, rx] >= center).astype(np.uint8)
    transitions = np.sum(bits != np.roll(bits, -1, axis=0), axis=0)
    codes = np.where(transitions <= 2, np.sum(bits, axis=0), 17)
    hist = np.bincount(codes, minlength=18).astype(np.float64)
    tot = float(hist.sum())
    if tot <= 0.0:
        return float("nan")
    p = hist[hist > 0] / tot
    return float(-np.sum(p * np.log2(p)))


_RO_SQLITE_CONNS: Dict[str, sqlite3.Connection] = {}


def get_cached_ro_sqlite_conn(db_path_str: Optional[str]) -> Optional[sqlite3.Connection]:
    if not db_path_str:
        return None
    c = _RO_SQLITE_CONNS.get(db_path_str)
    if c is not None:
        return c
    p = Path(db_path_str)
    if not p.is_file():
        return None
    c = sqlite3.connect(f"file:{p.resolve()}?mode=ro", uri=True)
    _RO_SQLITE_CONNS[db_path_str] = c
    return c


def load_native_leaf_polys_and_midveins(
    lm3_conn: Optional[sqlite3.Connection],
    specimen_id: Optional[int],
    work_scale: float,
) -> Tuple[List[Tuple[Tuple[int, int, int, int], List[str], int]], Dict[int, Dict[str, Tuple[float, float, float]]]]:
    """Load native-unscaled Leaf polygon records and midvein keypoints for one LM3 specimen_id."""
    if lm3_conn is None or specimen_id is None:
        return [], {}
    ws = float(work_scale) if (work_scale and float(work_scale) > 0.0) else 1.0
    inv_ws = 1.0 / ws
    by_det: Dict[int, Tuple[List[int], List[str]]] = {}
    for r in lm3_conn.execute(
        "SELECT detection_id, bbox_x1, bbox_y1, bbox_x2, bbox_y2, mask_data FROM leaf_segmentation WHERE specimen_id = ? AND cls_name = 'Leaf' AND mask_data IS NOT NULL",
        (int(specimen_id),),
    ).fetchall():
        did = int(r[0])
        bx = [int(round(float(r[1] or 0.0) * inv_ws)), int(round(float(r[2] or 0.0) * inv_ws)),
              int(round(float(r[3] or 0.0) * inv_ws)), int(round(float(r[4] or 0.0) * inv_ws))]
        if did not in by_det:
            by_det[did] = (bx, [str(r[5])])
        else:
            by_det[did][1].append(str(r[5]))
    polys_out = [((v[0][0], v[0][1], v[0][2], v[0][3]), v[1], did) for did, v in by_det.items()]
    mid_by_det: Dict[int, Dict[str, Tuple[float, float, float]]] = {}
    for r in lm3_conn.execute(
        "SELECT detection_id, kpt_name, x, y, conf FROM leaf_landmark WHERE specimen_id = ? AND kpt_name LIKE 'midvein_%'",
        (int(specimen_id),),
    ).fetchall():
        if r[2] is not None and r[3] is not None:
            mid_by_det.setdefault(int(r[0]), {})[str(r[1])] = (float(r[2]) * inv_ws, float(r[3]) * inv_ws, float(r[4] or 0.0))
    return polys_out, mid_by_det


def rasterize_matched_native_leaf_mask(
    bbox_xyxy: Tuple[int, int, int, int],
    polys_list: List[Tuple[Tuple[int, int, int, int], List[str], int]],
    mid_by_det: Dict[int, Dict[str, Tuple[float, float, float]]],
    work_scale: float,
    spec_mask_crop: Optional[np.ndarray],
) -> Tuple[Optional[np.ndarray], Optional[Dict[str, Tuple[float, float, float]]]]:
    """Match a leaf bbox to its native LM3 polygon, rasterize at full scan resolution, and intersect with UNet++ specimen_mask."""
    x1, y1, x2, y2 = bbox_xyxy
    cw, ch = x2 - x1, y2 - y1
    if cw < 16 or ch < 16:
        return None, None
    best_iou, best_item = 0.0, None
    a_q = float(cw * ch)
    for pb, pjs, did in polys_list:
        ix = max(0, min(x2, pb[2]) - max(x1, pb[0]))
        iy = max(0, min(y2, pb[3]) - max(y1, pb[1]))
        inter = float(ix * iy)
        if inter <= 0.0:
            continue
        union = a_q + float(max(1, pb[2] - pb[0]) * max(1, pb[3] - pb[1])) - inter
        iou = inter / max(union, 1.0)
        if iou > best_iou:
            best_iou, best_item = iou, (pjs, did)
    if best_item is None or best_iou < 0.35:
        return spec_mask_crop, None
    pjs, did = best_item
    ws = float(work_scale) if (work_scale and float(work_scale) > 0.0) else 1.0
    acc = np.zeros((ch, cw), dtype=np.uint8)
    for raw_js in pjs:
        try:
            pts = np.asarray(json.loads(raw_js), dtype=np.float64).reshape(-1, 2)
        except Exception:
            continue
        if len(pts) < 3:
            continue
        pts_loc = (pts / ws) - np.array([float(x1), float(y1)], dtype=np.float64)
        acc |= (polygon_mask(pts_loc, (ch, cw)).astype(np.uint8) * 255)
    if spec_mask_crop is not None and spec_mask_crop.shape[:2] == (ch, cw) and int(np.count_nonzero(spec_mask_crop)) > 0:
        inter_m = np.where((acc > 0) & (spec_mask_crop > 0), 255, 0).astype(np.uint8)
        if int(np.count_nonzero(inter_m)) >= 64:
            acc = inter_m
    return (acc if int(np.count_nonzero(acc)) >= 64 else spec_mask_crop), mid_by_det.get(did)


__all__ = (
    "VestitureResolutionGate",
    "DEFAULT_VESTITURE_GATE",
    "GABOR_BANK",
    "fast_glcm_props_32",
    "fast_uniform_lbp_r3_entropy",
    "compute_sheet_optical_acuity",
    "sheet_passes_vestiture_resolution_gate",
    "prepare_physical_scale_interior_patch",
    "extract_calibrated_interior_cutout",
    "load_native_leaf_polys_and_midveins",
    "rasterize_matched_native_leaf_mask",
    "get_cached_ro_sqlite_conn",
)
