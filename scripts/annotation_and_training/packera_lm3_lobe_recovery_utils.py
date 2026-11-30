#!/usr/bin/env python3
"""
CIELAB-guided lower-lobe recovery and 31-keypoint / polygon harmonization for
generating native LeafMachine3 YOLO-det, YOLO-seg, and YOLO-pose fine-tuning datasets
on lyrate-pinnatifid and heteroblastic Eastern North American Packera specimens.
"""

from __future__ import annotations

import json
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np

LM3_PLANT_CLASSES: Tuple[str, ...] = (
    "Leaf_WHOLE", "Leaf_PARTIAL", "Seed_Fruit_ONE", "Seed_Fruit_MANY",
    "Flower_ONE", "Flower_MANY", "Bud", "Roots", "Wood",
)
LM3_SEG_CLASSES: Tuple[str, ...] = ("Leaf", "Petiole", "Hole")
LM3_KPT_NAMES: Tuple[str, ...] = (
    "lamina_tip", "apex_left", "apex_center", "apex_right",
    *(f"midvein_{i}" for i in range(15)),
    "base_left", "base_center", "base_right", "lamina_base",
    *(f"petiole_{i}" for i in range(5)),
    "petiole_tip", "width_left", "width_right",
)
LM3_FLIP_IDX: Tuple[int, ...] = (
    0, 3, 2, 1, *range(4, 19), 21, 20, 19, 22, *range(23, 29), 30, 29,
)
LM3_WHITE_PAD_FRAC: float = 0.10


def parse_poly_json(raw_json: Optional[str]) -> Optional[np.ndarray]:
    """Parse a LeafMachine3 JSON polygon ring into an (N, 2) float64 array."""
    if not raw_json:
        return None
    try:
        arr = np.asarray(json.loads(raw_json), dtype=np.float64)
        if arr.ndim == 2 and arr.shape[0] >= 3 and arr.shape[1] >= 2:
            return arr[:, :2]
    except Exception:
        return None
    return None


def rasterize_polygons(polys: Sequence[np.ndarray], hw: Tuple[int, int], ox: float = 0.0, oy: float = 0.0) -> np.ndarray:
    """Rasterize one or more sheet/working-frame polygons into a local binary uint8 mask (0/255)."""
    h, w = int(hw[0]), int(hw[1])
    mask = np.zeros((h, w), dtype=np.uint8)
    for p in polys:
        if p is None or len(p) < 3:
            continue
        pts = np.round(np.asarray(p, dtype=np.float64) - np.array([ox, oy])).astype(np.int32)
        cv2.fillPoly(mask, [pts.reshape(-1, 1, 2)], 255)
    return mask


def mask_largest_contour_xy(mask_u8: np.ndarray, approx_eps_frac: float = 0.0012) -> Optional[np.ndarray]:
    """Return simplified outer contour (N, 2) of the largest connected component in a binary mask."""
    if mask_u8 is None or int(np.count_nonzero(mask_u8)) < 16:
        return None
    n_cc, labels, stats, _ = cv2.connectedComponentsWithStats((mask_u8 > 0).astype(np.uint8), 8)
    if n_cc <= 1:
        return None
    best_i = 1 + int(np.argmax(stats[1:, cv2.CC_STAT_AREA]))
    comp = ((labels == best_i).astype(np.uint8)) * 255
    cnts, _ = cv2.findContours(comp, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return None
    cnt = max(cnts, key=cv2.contourArea)
    if cv2.contourArea(cnt) < 16.0:
        return None
    peri = cv2.arcLength(cnt, True)
    eps = max(0.75, float(approx_eps_frac) * peri)
    simp = cv2.approxPolyDP(cnt, eps, True).reshape(-1, 2).astype(np.float64)
    return simp if len(simp) >= 3 else cnt.reshape(-1, 2).astype(np.float64)


def mask_all_contours_xy(mask_u8: np.ndarray, min_area: float = 20.0, approx_eps_frac: float = 0.002) -> List[np.ndarray]:
    """Return outer contours (each >= min_area) for Hole polygons."""
    if mask_u8 is None or int(np.count_nonzero(mask_u8)) < int(min_area):
        return []
    cnts, _ = cv2.findContours((mask_u8 > 0).astype(np.uint8) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    out: List[np.ndarray] = []
    for c in cnts:
        if cv2.contourArea(c) < min_area:
            continue
        eps = max(0.5, float(approx_eps_frac) * cv2.arcLength(c, True))
        s = cv2.approxPolyDP(c, eps, True).reshape(-1, 2).astype(np.float64)
        if len(s) >= 3:
            out.append(s)
    return out


def resample_polyline(pts: Sequence[Tuple[float, float]], n_out: int) -> List[Tuple[float, float]]:
    """Resample a 2D polyline to exactly `n_out` arc-length-uniform points preserving endpoints."""
    arr = np.asarray(pts, dtype=np.float64)
    if len(arr) == 0 or n_out <= 0:
        return []
    if len(arr) == 1 or n_out == 1:
        return [(float(arr[0, 0]), float(arr[0, 1])) for _ in range(n_out)]
    clean = [arr[0]]
    for row in arr[1:]:
        if float(np.hypot(row[0] - clean[-1][0], row[1] - clean[-1][1])) > 1e-4:
            clean.append(row)
    arr = np.asarray(clean, dtype=np.float64)
    if len(arr) == 1:
        return [(float(arr[0, 0]), float(arr[0, 1])) for _ in range(n_out)]
    seg = np.hypot(np.diff(arr[:, 0]), np.diff(arr[:, 1]))
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    total = float(cum[-1])
    if total <= 1e-6:
        return [(float(arr[0, 0]), float(arr[0, 1])) for _ in range(n_out)]
    targets = np.linspace(0.0, total, n_out)
    xs = np.interp(targets, cum, arr[:, 0])
    ys = np.interp(targets, cum, arr[:, 1])
    return [(float(x), float(y)) for x, y in zip(xs, ys)]


def _extract_petiole_polyline_local(kps_local: Dict[str, Tuple[float, float, float]]) -> List[Tuple[float, float]]:
    """Extract ordered (lamina_base -> petiole_0..4 -> petiole_tip) polyline in local crop coordinates."""
    order = ("lamina_base", "petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip")
    pts: List[Tuple[float, float]] = []
    for name in order:
        kp = kps_local.get(name)
        if kp is not None and kp[2] >= 0.20:
            pt = (float(kp[0]), float(kp[1]))
            if not pts or math.hypot(pt[0] - pts[-1][0], pt[1] - pts[-1][1]) > 0.5:
                pts.append(pt)
    return pts


def _project_points_onto_polyline(
    xs: np.ndarray, ys: np.ndarray, poly: Sequence[Tuple[float, float]]
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute nearest arc-length parameter `t_along` and perpendicular distance `d_perp` for (xs, ys)."""
    p_arr = np.asarray(poly, dtype=np.float64)
    best_d2 = np.full(xs.shape, np.inf, dtype=np.float64)
    best_t = np.zeros(xs.shape, dtype=np.float64)
    cum = 0.0
    for i in range(len(p_arr) - 1):
        ax, ay = p_arr[i]
        bx, by = p_arr[i + 1]
        dx, dy = bx - ax, by - ay
        l2 = dx * dx + dy * dy
        seg_len = math.sqrt(l2)
        if seg_len <= 1e-6:
            continue
        u = np.clip(((xs - ax) * dx + (ys - ay) * dy) / l2, 0.0, 1.0)
        px, py = ax + u * dx, ay + u * dy
        d2 = (xs - px) ** 2 + (ys - py) ** 2
        better = d2 < best_d2
        best_d2[better] = d2[better]
        best_t[better] = cum + u[better] * seg_len
        cum += seg_len
    return best_t, np.sqrt(best_d2)


def _polyline_point_at_arc(poly: Sequence[Tuple[float, float]], s_target: float) -> Tuple[float, float]:
    """Evaluate point along `poly` at arc length `s_target`."""
    p_arr = np.asarray(poly, dtype=np.float64)
    if len(p_arr) == 1:
        return (float(p_arr[0, 0]), float(p_arr[0, 1]))
    seg = np.hypot(np.diff(p_arr[:, 0]), np.diff(p_arr[:, 1]))
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    s_c = float(np.clip(s_target, 0.0, float(cum[-1])))
    return (float(np.interp(s_c, cum, p_arr[:, 0])), float(np.interp(s_c, cum, p_arr[:, 1])))


def _slice_polyline_by_arc(poly: Sequence[Tuple[float, float]], s0: float, s1: float) -> List[Tuple[float, float]]:
    """Slice `poly` between arc-length bounds [s0, s1]."""
    p_arr = np.asarray(poly, dtype=np.float64)
    seg = np.hypot(np.diff(p_arr[:, 0]), np.diff(p_arr[:, 1]))
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    total = float(cum[-1])
    a, b = float(np.clip(s0, 0.0, total)), float(np.clip(s1, 0.0, total))
    if b <= a + 1e-3:
        return [_polyline_point_at_arc(poly, a)]
    out = [_polyline_point_at_arc(poly, a)]
    for pt, c_val in zip(p_arr, cum):
        if a + 1e-3 < float(c_val) < b - 1e-3:
            out.append((float(pt[0]), float(pt[1])))
    out.append(_polyline_point_at_arc(poly, b))
    return out


def _compute_width_and_base_anchors(
    leaf_mask_u8: np.ndarray,
    tip_xy: Tuple[float, float],
    base_xy: Tuple[float, float],
    native_kps: Dict[str, Tuple[float, float, float]],
) -> Tuple[Tuple[float, float], Tuple[float, float], Tuple[float, float], Tuple[float, float]]:
    """Recompute (width_left, width_right, base_left, base_right) matching native LM3 left/right handedness."""
    tx, ty = tip_xy
    bx, by = base_xy
    vx, vy = bx - tx, by - ty
    v_len = max(math.hypot(vx, vy), 1e-6)
    ux, uy = vx / v_len, vy / v_len
    px, py = -uy, ux

    # Match native handedness using width_left -> width_right (or apex_left -> apex_right)
    for l_nm, r_nm in (("width_left", "width_right"), ("apex_left", "apex_right"), ("base_left", "base_right")):
        kl, kr = native_kps.get(l_nm), native_kps.get(r_nm)
        if kl is not None and kr is not None and kl[2] >= 0.25 and kr[2] >= 0.25:
            if ((kr[0] - kl[0]) * px + (kr[1] - kl[1]) * py) < 0.0:
                px, py = -px, -py
            break

    ys, xs = np.where(leaf_mask_u8 > 0)
    if ys.size < 20:
        return (bx - 5.0 * px, by - 5.0 * py), (bx + 5.0 * px, by + 5.0 * py), (bx - 4.0 * px, by - 4.0 * py), (bx + 4.0 * px, by + 4.0 * py)

    dx, dy = xs.astype(np.float64) - tx, ys.astype(np.float64) - ty
    s_proj = dx * ux + dy * uy
    w_proj = dx * px + dy * py

    # Maximum perpendicular width across 24 longitudinal bins
    best_span, best_wl, best_wr = -1.0, (bx, by), (bx, by)
    s_lo, s_hi = float(np.percentile(s_proj, 4)), float(np.percentile(s_proj, 96))
    for i in range(24):
        b0 = s_lo + (s_hi - s_lo) * (i / 24.0)
        b1 = s_lo + (s_hi - s_lo) * ((i + 1) / 24.0)
        sel = (s_proj >= b0) & (s_proj <= b1)
        if int(np.count_nonzero(sel)) < 4:
            continue
        w_s = w_proj[sel]
        i_min, i_max = int(np.argmin(w_s)), int(np.argmax(w_s))
        span = float(w_s[i_max] - w_s[i_min])
        if span > best_span:
            best_span = span
            xs_s, ys_s = xs[sel], ys[sel]
            best_wl = (float(xs_s[i_min]), float(ys_s[i_min]))
            best_wr = (float(xs_s[i_max]), float(ys_s[i_max]))

    # Base left / right at 6%-16% above lamina_base along longitudinal axis
    base_band = (s_proj >= v_len * 0.84) & (s_proj <= v_len * 0.96)
    if int(np.count_nonzero(base_band)) >= 6:
        w_b = w_proj[base_band]
        xs_b, ys_b = xs[base_band], ys[base_band]
        bl_pt = (float(xs_b[int(np.argmin(w_b))]), float(ys_b[int(np.argmin(w_b))]))
        br_pt = (float(xs_b[int(np.argmax(w_b))]), float(ys_b[int(np.argmax(w_b))]))
    else:
        off = max(6.0, 0.12 * best_span)
        bl_pt = (bx - off * px - 0.08 * v_len * ux, by - off * py - 0.08 * v_len * uy)
        br_pt = (bx + off * px - 0.08 * v_len * ux, by + off * py - 0.08 * v_len * uy)
    return best_wl, best_wr, bl_pt, br_pt


def recover_lyrate_lower_lobes(
    crop_bgr: np.ndarray,
    spec_mask_crop: np.ndarray,
    leaf_mask_orig: np.ndarray,
    pet_mask_orig: Optional[np.ndarray],
    other_organs_mask: np.ndarray,
    kps_local: Dict[str, Tuple[float, float, float]],
    *,
    pixel_de_max: float = 22.0,
    comp_de_max: float = 16.5,
    min_added_area_frac: float = 0.055,
    max_added_area_frac: float = 1.60,
) -> Optional[Dict[str, Any]]:
    """
    Recover CIELAB-matched UNet++ lower lateral lobes flanking a basal Packera leaf's
    petiole/rachis while blocking neighboring-leaf overlaps and corridor wall bleed.
    Returns updated masks + 31-keypoint dict + diagnostics, or None if no clean recovery.
    """
    h, w = crop_bgr.shape[:2]
    orig_area = int(np.count_nonzero(leaf_mask_orig))
    if orig_area < 250 or int(np.count_nonzero(spec_mask_crop)) < 250:
        return None
    lt, lb = kps_local.get("lamina_tip"), kps_local.get("lamina_base")
    if lt is None or lb is None or lt[2] < 0.35 or lb[2] < 0.35:
        return None
    blade_len = math.hypot(lt[0] - lb[0], lt[1] - lb[1])
    if blade_len < 28.0:
        return None

    pet_poly = _extract_petiole_polyline_local(kps_local)
    if len(pet_poly) < 2:
        return None
    pet_seg_lens = [math.hypot(pet_poly[i + 1][0] - pet_poly[i][0], pet_poly[i + 1][1] - pet_poly[i][1]) for i in range(len(pet_poly) - 1)]
    pet_len = float(sum(pet_seg_lens))
    if pet_len < max(18.0, 0.22 * blade_len):
        return None

    # Terminal lamina CIELAB signature from eroded interior
    er = cv2.erode((leaf_mask_orig > 0).astype(np.uint8) * 255, np.ones((3, 3), dtype=np.uint8), iterations=1)
    lam_core = er if int(np.count_nonzero(er)) >= 80 else leaf_mask_orig
    lab = cv2.cvtColor(crop_bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
    core_lab = lab[lam_core > 0]
    med_lab = np.median(core_lab, axis=0)

    # Estimate terminal blade half-width and petiole stalk radius
    ys_l, xs_l = np.where(leaf_mask_orig > 0)
    blade_w = max(16.0, float(np.percentile(xs_l, 95) - np.percentile(xs_l, 5)), float(np.percentile(ys_l, 95) - np.percentile(ys_l, 5)) * 0.45)
    wl_kp, wr_kp = kps_local.get("width_left"), kps_local.get("width_right")
    if wl_kp is not None and wr_kp is not None and wl_kp[2] >= 0.25 and wr_kp[2] >= 0.25:
        blade_w = max(16.0, math.hypot(wr_kp[0] - wl_kp[0], wr_kp[1] - wl_kp[1]))

    has_pet_m = pet_mask_orig is not None and int(np.count_nonzero(pet_mask_orig)) >= 20
    pet_w_est = max(4.0, min(18.0, (float(np.count_nonzero(pet_mask_orig)) / max(pet_len, 1.0)) if has_pet_m else 7.0))
    max_reach = min(0.88 * pet_len, 1.15 * blade_len)
    corridor_half_w = min(0.85 * blade_w, 0.72 * blade_len)

    # Candidate foreground pixels strictly outside original leaf & outside neighboring leaves/organs
    cand_fg = (spec_mask_crop > 0) & (leaf_mask_orig == 0) & (other_organs_mask == 0)
    if not np.any(cand_fg):
        return None
    cy, cx = np.where(cand_fg)
    t_all, d_all = _project_points_onto_polyline(cx.astype(np.float64), cy.astype(np.float64), pet_poly)

    in_corr = (t_all >= -0.05 * blade_len) & (t_all <= max_reach) & (d_all <= corridor_half_w)
    if int(np.count_nonzero(in_corr)) < 35:
        return None

    # Weighted CIELAB DeltaE match to terminal blade
    cy_c, cx_c, t_c, d_c = cy[in_corr], cx[in_corr], t_all[in_corr], d_all[in_corr]
    dL = lab[cy_c, cx_c, 0] - med_lab[0]
    da = lab[cy_c, cx_c, 1] - med_lab[1]
    db = lab[cy_c, cx_c, 2] - med_lab[2]
    de = np.sqrt(0.45 * dL * dL + da * da + db * db)
    good_col = de <= float(pixel_de_max)
    if int(np.count_nonzero(good_col)) < 35:
        return None

    # Strip thin bare petiole core so true flanking pinnae emerge as distinct lateral lobes
    lobe_cand_mask = np.zeros((h, w), dtype=np.uint8)
    pet_strip = (d_c <= max(0.70 * pet_w_est, 4.5))
    if has_pet_m:
        pet_strip = pet_strip | (pet_mask_orig[cy_c, cx_c] > 0)
    keep_lat = good_col & (~pet_strip)
    lobe_cand_mask[cy_c[keep_lat], cx_c[keep_lat]] = 255
    if int(np.count_nonzero(lobe_cand_mask)) < 30:
        return None

    # Distance map to rachis polyline & corridor outer wall mask for bleed rejection
    rachis_line = np.zeros((h, w), dtype=np.uint8)
    p_int = np.round(np.asarray(pet_poly, dtype=np.float64)).astype(np.int32).reshape(-1, 1, 2)
    cv2.polylines(rachis_line, [p_int], False, 255, thickness=max(3, int(round(pet_w_est))))
    dist_to_rachis = cv2.distanceTransform(((rachis_line == 0).astype(np.uint8)), cv2.DIST_L2, 3)

    corr_mask = np.zeros((h, w), dtype=np.uint8)
    corr_mask[cy_c, cx_c] = 255
    wall_mask = np.zeros((h, w), dtype=np.uint8)
    wall_sel = (d_c >= 0.90 * corridor_half_w) | (t_c >= 0.94 * max_reach)
    wall_mask[cy_c[wall_sel], cx_c[wall_sel]] = 255
    other_dil = cv2.dilate((other_organs_mask > 0).astype(np.uint8) * 255, np.ones((5, 5), dtype=np.uint8), iterations=1)

    n_cc, labels, stats, _ = cv2.connectedComponentsWithStats((lobe_cand_mask > 0).astype(np.uint8), 8)
    min_comp_area = max(35, int(round(0.014 * orig_area)))
    max_comp_area = int(round(0.70 * orig_area))
    accepted = np.zeros((h, w), dtype=np.uint8)
    accepted_t_max = 0.0
    n_lobes = 0

    for cid in range(1, n_cc):
        area_c = int(stats[cid, cv2.CC_STAT_AREA])
        if area_c < min_comp_area or area_c > max_comp_area:
            continue
        cm = labels == cid
        # Must attach close to rachis, avoid corridor wall bleed, and avoid touching another organ
        if float(np.min(dist_to_rachis[cm])) > max(12.0, 1.4 * pet_w_est):
            continue
        if float(np.mean(wall_mask[cm] > 0)) > 0.08:
            continue
        if int(np.count_nonzero(other_dil[cm])) > max(4, int(0.02 * area_c)):
            continue
        c_lab = lab[cm]
        c_de = float(np.median(np.sqrt(0.45 * (c_lab[:, 0] - med_lab[0]) ** 2 + (c_lab[:, 1] - med_lab[1]) ** 2 + (c_lab[:, 2] - med_lab[2]) ** 2)))
        if c_de > float(comp_de_max):
            continue
        ys_k, xs_k = np.where(cm)
        tk, _ = _project_points_onto_polyline(xs_k.astype(np.float64), ys_k.astype(np.float64), pet_poly)
        t_hi = float(np.percentile(tk, 92))
        if t_hi < max(8.0, 0.06 * blade_len):
            continue
        accepted[cm] = 255
        accepted_t_max = max(accepted_t_max, t_hi)
        n_lobes += 1

    added_area = int(np.count_nonzero(accepted))
    added_frac = added_area / max(float(orig_area), 1.0)
    if n_lobes == 0 or added_frac < min_added_area_frac or added_frac > max_added_area_frac:
        return None

    # Build continuous single-component restored Leaf mask (terminal lobe + rachis segment + accepted lateral lobes)
    rachis_sub = _slice_polyline_by_arc(pet_poly, 0.0, accepted_t_max)
    rachis_seg_mask = np.zeros((h, w), dtype=np.uint8)
    if len(rachis_sub) >= 2:
        r_int = np.round(np.asarray(rachis_sub, dtype=np.float64)).astype(np.int32).reshape(-1, 1, 2)
        cv2.polylines(rachis_seg_mask, [r_int], False, 255, thickness=max(4, int(round(pet_w_est * 1.15))))
    if has_pet_m:
        py_p, px_p = np.where(pet_mask_orig > 0)
        tp, _ = _project_points_onto_polyline(px_p.astype(np.float64), py_p.astype(np.float64), pet_poly)
        keep_rp = tp <= (accepted_t_max + 2.0)
        rachis_seg_mask[py_p[keep_rp], px_p[keep_rp]] = 255

    # Bridge micro-gaps between lateral lobes and rachis segment strictly inside specimen_mask + spine
    leaf_union = ((leaf_mask_orig > 0) | (accepted > 0) | (rachis_seg_mask > 0)).astype(np.uint8) * 255
    bridge_k = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
    leaf_closed = cv2.morphologyEx(leaf_union, cv2.MORPH_CLOSE, bridge_k)
    leaf_new = (((leaf_closed > 0) & ((spec_mask_crop > 0) | (leaf_union > 0))).astype(np.uint8)) * 255
    # Keep single largest component (matching LM3 build_instances() invariant!)
    n_f, lab_f, st_f, _ = cv2.connectedComponentsWithStats((leaf_new > 0).astype(np.uint8), 8)
    if n_f <= 1:
        return None
    best_f = 1 + int(np.argmax(st_f[1:, cv2.CC_STAT_AREA]))
    leaf_new = ((lab_f == best_f).astype(np.uint8)) * 255
    final_added_frac = (int(np.count_nonzero(leaf_new)) - orig_area) / max(float(orig_area), 1.0)
    if final_added_frac < min_added_area_frac or final_added_frac > max_added_area_frac * 1.35:
        return None

    # Trim Petiole strictly below new lamina_base (t > accepted_t_max)
    pet_new = np.zeros((h, w), dtype=np.uint8)
    rem_pet_len = max(0.0, pet_len - accepted_t_max)
    if has_pet_m and rem_pet_len >= 10.0:
        py_p, px_p = np.where((pet_mask_orig > 0) & (leaf_new == 0))
        if py_p.size >= 25:
            tp, _ = _project_points_onto_polyline(px_p.astype(np.float64), py_p.astype(np.float64), pet_poly)
            below = tp > (accepted_t_max - 1.0)
            pet_new[py_p[below], px_p[below]] = 255
            n_p, lp, sp, _ = cv2.connectedComponentsWithStats((pet_new > 0).astype(np.uint8), 8)
            if n_p > 1:
                bp = 1 + int(np.argmax(sp[1:, cv2.CC_STAT_AREA]))
                if int(sp[bp, cv2.CC_STAT_AREA]) >= 30:
                    pet_new = ((lp == bp).astype(np.uint8)) * 255
                else:
                    pet_new[:] = 0
            else:
                pet_new[:] = 0

    # Harmonize 31 keypoints: shift lamina_base to rachis at accepted_t_max, resample midvein_0..14 & petiole_0..4
    new_lb = _polyline_point_at_arc(pet_poly, accepted_t_max)
    kps_new: Dict[str, Tuple[float, float, float]] = dict(kps_local)
    kps_new["lamina_base"] = (new_lb[0], new_lb[1], 1.0)
    kps_new["base_center"] = (new_lb[0], new_lb[1], 1.0)

    # Midvein trace: tip -> native midvein_0..14 -> rachis_sub -> new_lb
    mv_pts: List[Tuple[float, float]] = [(float(lt[0]), float(lt[1]))]
    for i in range(15):
        mk = kps_local.get(f"midvein_{i}")
        if mk is not None and mk[2] >= 0.20:
            mv_pts.append((float(mk[0]), float(mk[1])))
    mv_pts.extend(rachis_sub)
    mv_pts.append(new_lb)
    mv_resamp = resample_polyline(mv_pts, 15)
    for i, (mx, my) in enumerate(mv_resamp):
        kps_new[f"midvein_{i}"] = (mx, my, 1.0)

    # Width & base left/right on restored lamina
    wl_new, wr_new, bl_new, br_new = _compute_width_and_base_anchors(leaf_new, (float(lt[0]), float(lt[1])), new_lb, kps_local)
    kps_new["width_left"] = (wl_new[0], wl_new[1], 1.0)
    kps_new["width_right"] = (wr_new[0], wr_new[1], 1.0)
    kps_new["base_left"] = (bl_new[0], bl_new[1], 1.0)
    kps_new["base_right"] = (br_new[0], br_new[1], 1.0)

    # Petiole trace below new_lb (or invisible if lower pinnae reach petiole tip)
    if rem_pet_len >= 10.0:
        pet_sub = _slice_polyline_by_arc(pet_poly, accepted_t_max, pet_len)
        pet_resamp = resample_polyline(pet_sub, 5)
        for i, (px_i, py_i) in enumerate(pet_resamp):
            kps_new[f"petiole_{i}"] = (px_i, py_i, 1.0)
        kps_new["petiole_tip"] = (pet_resamp[-1][0], pet_resamp[-1][1], 1.0)
    else:
        for i in range(5):
            kps_new[f"petiole_{i}"] = (0.0, 0.0, 0.0)
        kps_new["petiole_tip"] = (0.0, 0.0, 0.0)

    return {
        "leaf_mask_new": leaf_new,
        "pet_mask_new": pet_new if int(np.count_nonzero(pet_new)) >= 30 else None,
        "added_lobes_mask": accepted,
        "kps_new": kps_new,
        "n_lobes": n_lobes,
        "added_area_frac": round(float(final_added_frac), 4),
        "old_petiole_px": round(pet_len, 2),
        "new_petiole_px": round(rem_pet_len if rem_pet_len >= 10.0 else 0.0, 2),
        "old_blade_px": round(blade_len, 2),
        "new_blade_px": round(math.hypot(lt[0] - new_lb[0], lt[1] - new_lb[1]), 2),
    }

