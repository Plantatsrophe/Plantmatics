#!/usr/bin/env python3
"""Read-only Step 02 leaf traits and EFA/ECT QC gates (voids, Packera margins, fold/damage, abaxial flags)."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Mapping, MutableMapping, Optional, Sequence, Tuple

import cv2
import numpy as np

from plantmatics.core.runtime.io_utils import safe_finite_float as _safe_finite_float
from plantmatics.vision.lm3.lm3_compat import normalize_lm3_keypoints_dict


def _parse_point_xy(points: Optional[Mapping[str, Any]], key: str) -> Optional[Tuple[float, float]]:
    if not isinstance(points, Mapping) or key not in points:
        return None
    raw = points.get(key)
    if isinstance(raw, Mapping):
        conf, x, y = _safe_finite_float(raw.get("conf", raw.get("confidence"))), _safe_finite_float(raw.get("x")), _safe_finite_float(raw.get("y"))
    elif isinstance(raw, (tuple, list, np.ndarray)) and len(raw) >= 2:
        conf, x, y = (_safe_finite_float(raw[2]) if len(raw) >= 3 else None), _safe_finite_float(raw[0]), _safe_finite_float(raw[1])
    else:
        return None
    return (x, y) if ((conf is None or conf >= 0.25) and x is not None and y is not None) else None


def measure_enclosed_interlobe_void_frac(mask_u8: Optional[np.ndarray], hole_mask: Optional[np.ndarray] = None) -> float:
    """Measure enclosed non-hole background void area relative to lamina area without mutating `mask_u8`."""
    if mask_u8 is None or not isinstance(mask_u8, np.ndarray) or mask_u8.ndim < 2 or mask_u8.size == 0:
        return 0.0
    fg = (mask_u8[:, :, 0] > 0) if mask_u8.ndim == 3 else (mask_u8 > 0)
    fg_area = int(np.count_nonzero(fg))
    if fg_area < 16:
        return 0.0
    h, w = fg.shape[:2]
    num_bg, bg_labels, bg_stats, _ = cv2.connectedComponentsWithStats((~fg).astype(np.uint8), connectivity=8)
    if num_bg <= 1:
        return 0.0
    min_void_px = max(16, int(round(0.003 * float(fg_area))))
    hm_bool = ((hole_mask[:, :, 0] > 0) if hole_mask.ndim == 3 else (hole_mask > 0)) if (hole_mask is not None and isinstance(hole_mask, np.ndarray) and hole_mask.ndim >= 2 and hole_mask.shape[:2] == (h, w)) else None
    unopened_void_px = 0
    for lbl in range(1, num_bg):
        x, y, cw, ch, comp_area = (int(bg_stats[lbl, k]) for k in (cv2.CC_STAT_LEFT, cv2.CC_STAT_TOP, cv2.CC_STAT_WIDTH, cv2.CC_STAT_HEIGHT, cv2.CC_STAT_AREA))
        if x == 0 or y == 0 or (x + cw) >= w or (y + ch) >= h or comp_area < min_void_px:
            continue
        if hm_bool is not None and float(np.count_nonzero((bg_labels == lbl) & hm_bool)) / float(max(comp_area, 1)) > 0.30:
            continue
        unopened_void_px += comp_area
    return round(float(unopened_void_px) / float(max(fg_area, 1)), 4)


def _savgol_quadratic_baseline(vals: np.ndarray, win: int) -> np.ndarray:
    """Compute a degree-2 Savitzky-Golay macro-outline baseline with polynomial edge interpolation."""
    n = int(vals.size)
    if n < 5:
        return vals.astype(np.float64, copy=True)
    w = min(max(5, int(win)), n)
    w = (w - 1 if w > 5 else min(n, 5)) if (w % 2 == 0) else w
    if w < 5 or w > n:
        return vals.astype(np.float64, copy=True)
    half = w // 2
    t = np.arange(-half, half + 1, dtype=np.float64)
    kernel = np.linalg.pinv(np.column_stack([np.ones_like(t), t, t * t]))[0]
    out = np.empty(n, dtype=np.float64)
    out[half : n - half] = np.convolve(vals, kernel, mode="valid")
    idx_w = np.arange(w, dtype=np.float64)
    out[:half] = np.polyval(np.polyfit(idx_w, vals[:w], 2), np.arange(half, dtype=np.float64))
    out[n - half :] = np.polyval(np.polyfit(idx_w, vals[n - w :], 2), np.arange(w - half, w, dtype=np.float64))
    return out


def _crossing_distance(res: np.ndarray, peak_idx: int, level: float, direction: int, max_steps: int) -> float:
    n, prev_val, idx = int(res.size), float(res[peak_idx]), peak_idx
    for steps in range(max_steps):
        nxt = idx + direction
        if nxt < 0 or nxt >= n:
            return float(steps)
        cur_val = float(res[nxt])
        if cur_val <= level:
            denom = prev_val - cur_val
            frac = (prev_val - level) / denom if abs(denom) > 1e-9 else 0.0
            return float(steps) + float(np.clip(frac, 0.0, 1.0))
        prev_val, idx = cur_val, nxt
    return float(max_steps)


def _side_trough(res: np.ndarray, peak_idx: int, peak_val: float, direction: int, span: int) -> float:
    n, low = int(res.size), peak_val
    stop = max(-1, peak_idx - span - 1) if direction < 0 else min(n, peak_idx + span + 1)
    for k in range(peak_idx + direction, stop, direction):
        v = float(res[k])
        if v < low:
            low = v
        if v > peak_val:
            break
    return low


def _measure_side_tooth_acuteness(res: np.ndarray, prom_thresh: float, search_span: int) -> List[float]:
    n = int(res.size)
    if n < 5:
        return []
    raw_peaks = [
        (i + j) // 2
        for i in range(1, n - 1)
        if res[i] > res[i - 1]
        for j in (next((k for k in range(i, n - 1) if res[k + 1] != res[i]), n - 2),)
        if (i == 1 or res[i] != res[i - 1]) and res[j + 1] < res[i]
    ]
    peaks: List[int] = []
    for p in raw_peaks:
        if peaks and (p - peaks[-1]) <= 2:
            peaks[-1] = p if res[p] > res[peaks[-1]] else peaks[-1]
        else:
            peaks.append(p)
    scores, span = [], max(4, int(search_span))
    for p in peaks:
        peak_val = float(res[p])
        if peak_val < prom_thresh:
            continue
        trough = max(_side_trough(res, p, peak_val, -1, span), _side_trough(res, p, peak_val, +1, span))
        prom = peak_val - trough
        if prom < (1.25 * prom_thresh):
            continue
        lvl_50, lvl_80 = trough + 0.50 * prom, trough + 0.80 * prom
        w_50 = max(1.0, _crossing_distance(res, p, lvl_50, -1, span) + _crossing_distance(res, p, lvl_50, +1, span))
        w_80 = max(0.5, _crossing_distance(res, p, lvl_80, -1, span) + _crossing_distance(res, p, lvl_80, +1, span))
        k_q = max(1, int(round(0.25 * w_50)))
        d_q = max(0.0, peak_val - 0.5 * (float(res[max(0, p - k_q)]) + float(res[min(n - 1, p + k_q)]))) / max(prom, 1e-6)
        scores.append(float(np.clip(4.0 * d_q * max(0.0, (w_50 / w_80) - 1.0), 0.0, 5.0)))
    return scores


def extract_packera_leaf_margin_and_base_traits(upright_mask_u8: Optional[np.ndarray], oriented_points: Optional[Mapping[str, Tuple[float, float]]] = None) -> Dict[str, float]:
    """Extract read-only Packera lamina base, margin serration/acuteness, and terminal-lobe traits."""
    nan_out = {"basal_cordate_index": np.nan, "margin_serration_index": np.nan, "margin_tooth_acuteness": np.nan, "terminal_lobe_area_frac": np.nan}
    if upright_mask_u8 is None or not isinstance(upright_mask_u8, np.ndarray) or upright_mask_u8.ndim < 2 or upright_mask_u8.size == 0:
        return nan_out
    fg = (upright_mask_u8[:, :, 0] > 0) if upright_mask_u8.ndim == 3 else (upright_mask_u8 > 0)
    fg_area = int(np.count_nonzero(fg))
    if fg_area < 32:
        return nan_out

    ys, xs = np.where(fg)
    y_min, y_max, x_min, x_max = int(ys.min()), int(ys.max()), int(xs.min()), int(xs.max())
    blade_l, blade_w = max(float(y_max - y_min), 1.0), max(float(x_max - x_min), 1.0)
    sub = fg[y_min : y_max + 1, x_min : x_max + 1]
    bh, bw = sub.shape

    pt_base = _parse_point_xy(oriented_points, "lamina_base") or _parse_point_xy(oriented_points, "base_center")
    low_ys, low_xs = np.where(sub[min(bh - 1, int(math.floor(0.65 * blade_l))) :, :])
    x_low_med = float(x_min) + float(np.median(low_xs)) if low_xs.size > 0 else (0.5 * (float(x_min) + float(x_max)))
    has_kp_base = bool(pt_base is not None and (x_min - 0.5 * blade_w) <= pt_base[0] <= (x_max + 0.5 * blade_w) and (y_min - 0.5 * blade_l) <= pt_base[1] <= (y_max + 0.5 * blade_l))
    x_base = float(pt_base[0]) if has_kp_base else x_low_med
    half_band, r_floor = max(1.0, 0.06 * blade_w), int(math.floor(0.35 * blade_l))
    bot_rows = [float(y_min + int(nz_r[-1])) for c in range(bw) if abs(float(x_min + c) - x_base) <= half_band for nz_r in (np.flatnonzero(sub[:, c]),) if nz_r.size > 0 and int(nz_r[-1]) >= r_floor]
    y_center_bot = float(np.median(bot_rows)) if bot_rows else float(y_max)
    y_base = max(float(pt_base[1]), y_center_bot) if has_kp_base else y_center_bot

    r_start_45 = min(bh - 1, max(0, int(math.floor(0.55 * blade_l))))
    col_xs = np.arange(bw, dtype=np.float64) + float(x_min)
    l_cols, r_cols = col_xs <= (x_base - 0.10 * blade_w), col_xs >= (x_base + 0.10 * blade_w)
    l_ys = np.where(sub[r_start_45:, :][:, l_cols])[0] if np.any(l_cols) else np.empty(0, dtype=int)
    r_ys = np.where(sub[r_start_45:, :][:, r_cols])[0] if np.any(r_cols) else np.empty(0, dtype=int)
    l_max_y = float(y_min + r_start_45 + int(l_ys.max())) if l_ys.size > 0 else None
    r_max_y = float(y_min + r_start_45 + int(r_ys.max())) if r_ys.size > 0 else None
    if l_max_y is not None and r_max_y is not None and l_max_y > (y_base + 1.0) and r_max_y > (y_base + 1.0):
        bci_raw = (0.5 * (l_max_y + r_max_y) - y_base) / blade_l
    else:
        y_at_25 = next((float(y_min + r) for r in range(bh - 1, -1, -1) if (nz_c := np.flatnonzero(sub[r])).size > 0 and float(int(nz_c[-1]) - int(nz_c[0])) >= 0.25 * blade_w), float(y_max))
        bci_raw = (y_at_25 - float(y_max)) / blade_l
    basal_cordate_index = round(float(np.clip(bci_raw, -0.50, 0.50)), 4)

    r0 = min(bh - 1, max(0, int(math.ceil(0.15 * blade_l))))
    r1 = max(r0, min(bh - 1, int(math.floor(0.85 * blade_l))))
    n_span = r1 - r0 + 1
    x_left, x_right = np.full(n_span, np.nan, dtype=np.float64), np.full(n_span, np.nan, dtype=np.float64)
    for idx, r in enumerate(range(r0, r1 + 1)):
        if (nz_c := np.flatnonzero(sub[r])).size > 0:
            x_left[idx], x_right[idx] = float(nz_c[0]), float(nz_c[-1])

    valid_idx = np.flatnonzero(np.isfinite(x_left))
    margin_serration_index, margin_tooth_acuteness = np.nan, np.nan
    if valid_idx.size >= 12:
        if valid_idx.size < n_span:
            all_idx = np.arange(n_span, dtype=np.float64)
            x_left, x_right = np.interp(all_idx, valid_idx.astype(np.float64), x_left[valid_idx]), np.interp(all_idx, valid_idx.astype(np.float64), x_right[valid_idx])
        win = max(9, int(round(0.18 * n_span))) | 1
        win = (n_span if (n_span % 2 == 1) else (n_span - 1)) if win > n_span else win
        res_left, res_right = (-x_left) - _savgol_quadratic_baseline(-x_left, win), x_right - _savgol_quadratic_baseline(x_right, win)
        all_res = np.concatenate([res_left, res_right])
        margin_serration_index = round(float(np.sqrt(np.mean(all_res * all_res)) / blade_w), 4)
        prom_thresh = max(0.75, 0.006 * blade_w)
        tooth_scores = _measure_side_tooth_acuteness(res_left, prom_thresh, win) + _measure_side_tooth_acuteness(res_right, prom_thresh, win)
        margin_tooth_acuteness = round(float(np.median(tooth_scores)), 4) if tooth_scores else 0.0

    w_row = np.count_nonzero(sub, axis=1).astype(np.float64)
    r_lo = min(bh - 1, max(1, int(math.floor(0.25 * blade_l))))
    r_hi = min(bh - 2, max(r_lo, int(math.ceil(0.75 * blade_l))))
    cands_r = [(float(w_row[r]), r) for r in range(r_lo, r_hi + 1) if float(np.max(w_row[:r])) >= max(3.0, 1.35 * float(w_row[r])) and float(np.max(w_row[r + 1 :])) >= max(3.0, 1.25 * float(w_row[r]))] if (r_hi >= r_lo and bh >= 6) else []
    terminal_lobe_area_frac = round(float(np.clip(float(np.count_nonzero(sub[: min(cands_r)[1] + 1, :])) / float(fg_area), 0.0, 1.0)), 4) if cands_r else 1.0

    return {"basal_cordate_index": basal_cordate_index, "margin_serration_index": margin_serration_index, "margin_tooth_acuteness": margin_tooth_acuteness, "terminal_lobe_area_frac": terminal_lobe_area_frac}


def _count_half_width_lobes(half_widths: np.ndarray, max_hw: float) -> int:
    """Count prominent lateral lobe maxima along a smoothed 1D margin half-width profile."""
    if half_widths.size < 9 or max_hw <= 3.0:
        return 0
    k_win = max(3, min(9, (int(half_widths.size // 12) * 2) + 1))
    sm = np.convolve(half_widths, np.ones(k_win, dtype=np.float64) / float(k_win), mode="same")
    prom_min = max(2.5, 0.24 * float(max_hw))
    peaks: List[int] = []
    for i in range(2, len(sm) - 2):
        if sm[i] >= sm[i - 1] and sm[i] >= sm[i + 1] and (sm[i] > sm[i - 2] or sm[i] > sm[i + 2]):
            l_tr = float(np.min(sm[max(0, i - max(4, len(sm) // 6)) : i + 1]))
            r_tr = float(np.min(sm[i : min(len(sm), i + max(5, len(sm) // 6))]))
            if (float(sm[i]) - max(l_tr, r_tr)) >= prom_min or ((float(sm[i]) - min(l_tr, r_tr)) >= 1.35 * prom_min):
                if not peaks or (i - peaks[-1]) >= max(3, len(sm) // 14):
                    peaks.append(i)
    return len(peaks)


def _has_2d_bent_stalk_bleed(fg_sub: np.ndarray, solidity: float) -> bool:
    """Detect straight, curved J-hook, or 90-degree L-hook thin petiole/stem tails attached to a blade mask."""
    if float(solidity) >= 0.72 or fg_sub.size < 64:
        return False
    fg_u8 = (fg_sub.astype(np.uint8)) * 255
    padded = cv2.copyMakeBorder(fg_u8, 1, 1, 1, 1, cv2.BORDER_CONSTANT, value=0)
    r_max = float(cv2.distanceTransform(padded, cv2.DIST_L2, 5).max())
    if r_max < 6.0:
        return False
    r_open = max(2, int(round(0.18 * r_max)))
    kern = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * r_open + 1, 2 * r_open + 1))
    core = cv2.morphologyEx(fg_u8, cv2.MORPH_OPEN, kern)
    fg_area, core_area = int(np.count_nonzero(fg_u8)), int(np.count_nonzero(core))
    if fg_area < 32 or core_area < 16 or (float(core_area) / float(fg_area)) < 0.76:
        return False
    ys_c, xs_c = np.where(core > 0)
    core_diag = math.hypot(float(ys_c.max() - ys_c.min() + 1), float(xs_c.max() - xs_c.min() + 1))
    full_diag = math.hypot(float(fg_sub.shape[0]), float(fg_sub.shape[1]))
    return core_diag > 1.0 and (full_diag / core_diag) >= 1.38


def _count_hull_deep_sinuses(fg_sub: np.ndarray, blade_w: float) -> int:
    """Count deep convex-hull indentation defects confirming multi-lobed lamina dissection."""
    cnts, _ = cv2.findContours((fg_sub.astype(np.uint8)) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts or len(c_main := max(cnts, key=cv2.contourArea)) < 12:
        return 0
    hull_idx = cv2.convexHull(c_main, returnPoints=False)
    if hull_idx is None or len(hull_idx) < 4:
        return 0
    try:
        defects = cv2.convexityDefects(c_main, hull_idx)
    except cv2.error:
        return 0
    min_depth_px = max(3.5, 0.14 * float(blade_w))
    return 0 if (defects is None or defects.size < 4) else int(sum(1 for d in defects.reshape(-1, 4) if (float(d[3]) / 256.0) >= min_depth_px))


def _interlobe_sinus_ratio(hw: np.ndarray) -> float:
    """Measure deepest true inter-lobe sinus indentation bounded by tissue maxima on both sides."""
    if hw.size < 12 or (mx := float(np.max(hw))) < 4.0:
        return 0.0
    k = max(3, int(round(hw.size * 0.04)) | 1)
    sm = np.convolve(hw, np.ones(k, dtype=np.float64) / float(k), mode="same")
    best_ind = 0.0
    for i in range(2, len(sm) - 2):
        if sm[i] <= sm[i - 1] and sm[i] <= sm[i + 1]:
            flank = min(float(np.max(sm[:i])), float(np.max(sm[i + 1 :])))
            if flank >= 0.24 * mx and (flank - float(sm[i])) >= 0.16 * mx:
                best_ind = max(best_ind, 1.0 - float(sm[i]) / max(flank, 1e-6))
    return round(float(np.clip(best_ind, 0.0, 1.0)), 4)


def evaluate_leaf_damage_and_fold_qc(
    oriented_mask_u8: Optional[np.ndarray], solidity: float = 1.0, bilateral_dice: float = 1.0,
    si_a: float = 0.0, lm3_gates_pass: bool = True, n_lamina_components: int = 1,
    detector_class_id: int = 0, segment_partial_leaves: bool = False, is_crop_clipped: bool = False,
    hole_area_frac: float = 0.0, enclosed_void_frac: float = 0.0,
    oriented_points: Optional[Dict[str, Tuple[float, float]]] = None,
    keypoints_31: Optional[Dict[str, Tuple[float, float, float]]] = None,
    is_geometric_fallback_pose: bool = False, archetype_score: Optional[float] = None,
    lamina_curvature: Optional[float] = None, sinuosity: Optional[float] = None,
    used_frac: Optional[float] = None, boundary_roughness: Optional[float] = None,
    blade_cie_l_sd: Optional[float] = None, blade_length_mm: Optional[float] = None,
    is_calibrated_mm: bool = False, lateral_lobe_count: Optional[int] = None,
    sinus_indentation_ratio: Optional[float] = None, aspect_ratio: Optional[float] = None,
) -> Dict[str, Any]:
    """Evaluate read-only morphological and anatomical EFA QC gates on an upright lamina mask."""
    reasons: List[str] = []
    bilateral_lobe_sym, has_stalk_bleed, lyrate_bal = False, False, False
    min_margin_rms_norm, crease_rms_ratio, mask_extent = np.nan, 1.0, np.nan
    eff_lobes = int(lateral_lobe_count) if (lateral_lobe_count is not None and _safe_finite_float(lateral_lobe_count) is not None) else 0
    eff_sinus = float(sinus_indentation_ratio) if (sinus_indentation_ratio is not None and np.isfinite(sinus_indentation_ratio)) else 0.0
    eff_ar = float(aspect_ratio) if (aspect_ratio is not None and np.isfinite(aspect_ratio)) else 0.0
    n_hull_sinuses = 0

    if int(detector_class_id) == 1 and not bool(segment_partial_leaves):
        reasons.append("LEAF_PARTIAL_FRAGMENT")
    if bool(is_crop_clipped):
        reasons.append("CROP_BORDER_CLIPPED")
    if np.isfinite(hole_area_frac) and float(hole_area_frac) > 0.035:
        reasons.append("SEVERE_HERBIVORY_HOLES")
    if bool(is_calibrated_mm) and blade_length_mm is not None and np.isfinite(blade_length_mm):
        if 0.0 < float(blade_length_mm) < 6.0:
            reasons.append("MICRO_BRACT_OR_FRAGMENT")
        elif float(blade_length_mm) > 260.0:
            reasons.append("DEGRADED_OR_TATTERED_BLADE")

    if oriented_mask_u8 is not None and oriented_mask_u8.size > 0 and int(np.count_nonzero(oriented_mask_u8)) >= 32:
        fg = oriented_mask_u8 > 0
        ys_all, xs_all = np.where(fg)
        if ys_all.size >= 16:
            y_min, y_max, x_min, x_max = int(ys_all.min()), int(ys_all.max()), int(xs_all.min()), int(xs_all.max())
            blade_l, blade_w = float(max(y_max - y_min, 1)), float(max(x_max - x_min, 1))
            if eff_ar <= 0.0:
                eff_ar = blade_l / max(blade_w, 1.0)
            mask_extent = float(ys_all.size) / max(float((y_max - y_min + 1) * (x_max - x_min + 1)), 1.0)
            if float(solidity) >= 0.985:
                cnts_r, _ = cv2.findContours(fg.astype(np.uint8) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
                if cnts_r:
                    (_, _), (rw_r, rh_r), _ = cv2.minAreaRect(max(cnts_r, key=cv2.contourArea))
                    if rw_r * rh_r > 1.0 and (float(ys_all.size) / float(rw_r * rh_r)) >= 0.92:
                        reasons.append("PAPER_OR_TAPE_MASK_BLEED")
            pts_map = oriented_points or {}
            mid_xs = [float(pts_map[k][0]) for k in ("lamina_tip", "lamina_base", *[f"midvein_{i}" for i in range(15)]) if k in pts_map and pts_map[k] is not None]
            x_axis = float(np.median(mid_xs)) if mid_xs else float(np.mean(xs_all))
            y0_s, y1_s = int(round(y_min + 0.15 * blade_l)), int(round(y_min + 0.85 * blade_l))
            if (y1_s - y0_s) >= 12 and blade_w >= 10.0:
                rows_ok = [(float(yc), float(rx[0]), float(rx[-1])) for yc in range(y0_s, y1_s + 1) if (rx := np.where(fg[yc, :])[0]).size >= 2]
                if len(rows_ok) >= 12:
                    sy_a, lx_a, rx_a = (np.asarray([t[k] for t in rows_ok], dtype=np.float64) for k in (0, 1, 2))
                    rms_l = float(np.sqrt(np.mean((lx_a - np.polyval(np.polyfit(sy_a, lx_a, 1), sy_a)) ** 2))) / blade_w
                    rms_r = float(np.sqrt(np.mean((rx_a - np.polyval(np.polyfit(sy_a, rx_a, 1), sy_a)) ** 2))) / blade_w
                    min_margin_rms_norm, max_rms = min(rms_l, rms_r), max(rms_l, rms_r)
                    crease_rms_ratio = max_rms / max(min_margin_rms_norm, 1e-4)
                    if blade_l >= 28.0 and min_margin_rms_norm < 0.016 and max_rms >= 0.045 and crease_rms_ratio >= 3.2:
                        reasons.append("LONGITUDINAL_MARGIN_CREASE")
                    fg_sub = fg[y_min : y_max + 1, x_min : x_max + 1]
                    if float(solidity) < 0.72:
                        n_hull_sinuses = _count_hull_deep_sinuses(fg_sub, blade_w)
                    row_w = np.count_nonzero(fg_sub, axis=1)
                    nz_wide = np.flatnonzero(row_w > (0.16 * (float(row_w.max()) if row_w.size else 1.0)))
                    stalk_len = max(int(nz_wide[0]), int(len(row_w) - 1 - int(nz_wide[-1]))) if nz_wide.size else len(row_w)
                    hw_l, hw_r = np.maximum(0.0, x_axis - lx_a), np.maximum(0.0, rx_a - x_axis)
                    ml, mr = (float(np.max(hw_l)) if hw_l.size else 0.0), (float(np.max(hw_r)) if hw_r.size else 0.0)
                    bal, nl_p, nr_p = min(ml, mr) / max(ml, mr, 1e-6), _count_half_width_lobes(hw_l, ml), _count_half_width_lobes(hw_r, mr)
                    eff_lobes = max(eff_lobes, int(nl_p + nr_p))
                    eff_sinus = max(eff_sinus if eff_lobes >= 3 else 0.0, _interlobe_sinus_ratio(hw_l), _interlobe_sinus_ratio(hw_r))
                    multi_lobe_rachis = (eff_lobes >= 3 or eff_sinus >= 0.30) and ((stalk_len / blade_l) < 0.45 or (nl_p >= 2 and nr_p >= 2))
                    raw_bleed = ((float(solidity) < 0.72) and (blade_l >= 40.0) and ((stalk_len / blade_l) >= 0.32)) or _has_2d_bent_stalk_bleed(fg_sub, float(solidity))
                    has_stalk_bleed = bool(raw_bleed and not multi_lobe_rachis)
                    is_thin_twig = (eff_ar > 6.5 and eff_lobes < 2) or ((float(solidity) < 0.55) and eff_lobes < 2 and ((blade_l / max(blade_w, 1.0)) > 8.5 or float(np.median(row_w)) < 8.0))
                    dis_cand = eff_lobes >= 4 or eff_sinus >= 0.35 or float(enclosed_void_frac) > 0.005 or (float(solidity) < 0.72 and n_hull_sinuses >= 2)
                    sol_floor_in = 0.12 if (dis_cand and not is_thin_twig) else 0.38
                    if not has_stalk_bleed and not is_thin_twig and float(solidity) >= sol_floor_in:
                        if (
                            (nl_p >= 2 and nr_p >= 2 and min(nl_p, nr_p) >= 0.35 * max(nl_p, nr_p) and bal >= 0.58 and abs(float(si_a)) <= 0.34 and float(bilateral_dice) >= 0.60)
                            or (int(n_lamina_components) > 1 and bal >= 0.58 and abs(float(si_a)) <= 0.34)
                            or (float(solidity) < 0.72 and not is_crop_clipped and (nl_p >= 2 or nr_p >= 2) and (nl_p + nr_p) >= 3 and eff_sinus >= 0.25 and bal >= 0.48 and abs(float(si_a)) <= 0.34 and float(bilateral_dice) >= 0.60)
                        ):
                            bilateral_lobe_sym = True
                        if bool(lm3_gates_pass) and bal >= 0.65 and float(bilateral_dice) >= 0.72:
                            lyrate_bal = True

            if keypoints_31 and isinstance(keypoints_31, dict):
                norm_kps = normalize_lm3_keypoints_dict(keypoints_31)
                lt_kp, lb_kp = norm_kps.get("lamina_tip"), norm_kps.get("lamina_base")
                mv_confs = [float(norm_kps[f"midvein_{i}"][2]) for i in range(15) if f"midvein_{i}" in norm_kps and len(norm_kps[f"midvein_{i}"]) >= 3]
                if not is_geometric_fallback_pose:
                    tc = float(lt_kp[2]) if (lt_kp is not None and len(lt_kp) >= 3) else 1.0
                    bc = float(lb_kp[2]) if (lb_kp is not None and len(lb_kp) >= 3) else 1.0
                    mc = float(np.median(mv_confs)) if mv_confs else 1.0
                    if tc < 0.30 or bc < 0.30 or mc < 0.30:
                        reasons.append("LOW_LANDMARK_CONFIDENCE")
                chain: List[Tuple[float, float]] = []
                for kp_c in ([lt_kp] + [norm_kps.get(f"midvein_{i}") for i in range(15)] + [lb_kp]):
                    if kp_c is not None and len(kp_c) >= 3 and float(kp_c[2]) >= 0.25:
                        pt_c = (float(kp_c[0]), float(kp_c[1]))
                        if not chain or math.hypot(pt_c[0] - chain[-1][0], pt_c[1] - chain[-1][1]) > 1e-3:
                            chain.append(pt_c)
                if len(chain) >= 4:
                    ch_px = math.hypot(chain[-1][0] - chain[0][0], chain[-1][1] - chain[0][1])
                    if ch_px >= 20.0:
                        tr_px = sum(math.hypot(chain[j + 1][0] - chain[j][0], chain[j + 1][1] - chain[j][1]) for j in range(len(chain) - 1))
                        ux, uy = (chain[-1][0] - chain[0][0]) / ch_px, (chain[-1][1] - chain[0][1]) / ch_px
                        max_lat = max(abs((px_i - chain[0][0]) * (-uy) + (py_i - chain[0][1]) * ux) for px_i, py_i in chain[1:-1])
                        if (tr_px / ch_px) > 1.22 or (max_lat / ch_px) > 0.22:
                            reasons.append("FOLDED_MIDVEIN_TRACE")
                if not is_geometric_fallback_pose and oriented_points and "lamina_tip" in oriented_points and lt_kp is not None and len(lt_kp) >= 3 and float(lt_kp[2]) >= 0.35 and blade_l >= 28.0:
                    if (float(oriented_points["lamina_tip"][1]) - float(y_min)) > 0.14 * blade_l and (float(bilateral_dice) < 0.84 or abs(float(si_a)) >= 0.14):
                        reasons.append("APICAL_TIP_FOLD")

    is_linear_sliver = (eff_ar > 12.0) or (eff_ar > 6.5 and eff_lobes < 2)
    has_genuine_dis = (not is_linear_sliver) and (
        bilateral_lobe_sym or (eff_lobes >= 4 and eff_sinus >= 0.20) or (eff_sinus >= 0.35 and eff_lobes >= 2)
        or float(enclosed_void_frac) > 0.005 or (float(solidity) < 0.72 and n_hull_sinuses >= 2 and eff_sinus >= 0.25)
    )
    is_dissected = (float(solidity) < 0.72 and (bilateral_lobe_sym or (has_genuine_dis and float(bilateral_dice) >= 0.60 and abs(float(si_a)) <= 0.34 and not has_stalk_bleed))) or (int(n_lamina_components) > 1 and bilateral_lobe_sym)
    min_used_frac = 0.72 if is_dissected else 0.82
    if used_frac is not None and np.isfinite(used_frac) and float(used_frac) < min_used_frac:
        reasons.append("PAPER_OR_TAPE_MASK_BLEED")
    if lamina_curvature is not None and np.isfinite(lamina_curvature):
        curv_f = float(lamina_curvature)
        if curv_f > 40.0 or (curv_f > 25.0 and (float(bilateral_dice) < 0.85 or abs(float(si_a)) > 0.20)):
            reasons.append("FOLDED_MIDVEIN_TRACE")
    elif sinuosity is not None and np.isfinite(sinuosity) and float(sinuosity) > 1.18:
        reasons.append("FOLDED_MIDVEIN_TRACE")
    sol_floor_out = 0.12 if has_genuine_dis else 0.38
    ext_floor_out = 0.08 if has_genuine_dis else 0.32
    if is_linear_sliver or float(solidity) < sol_floor_out or (np.isfinite(mask_extent) and float(mask_extent) < ext_floor_out):
        reasons.append("DEGRADED_OR_TATTERED_BLADE")
    intact_curved_base = bool(lm3_gates_pass) and not is_crop_clipped and int(n_lamina_components) == 1 and float(bilateral_dice) >= 0.78 and abs(float(si_a)) <= 0.27
    if archetype_score is not None and np.isfinite(archetype_score) and int(n_lamina_components) == 1:
        simple_arch_min = 0.55 if (not is_crop_clipped and float(bilateral_dice) >= 0.72 and abs(float(si_a)) <= 0.20) else (0.58 if intact_curved_base else 0.70)
        if (not is_dissected and float(archetype_score) < simple_arch_min) or (is_dissected and 0.0 < float(archetype_score) < 0.15):
            reasons.append("DEGRADED_OR_TATTERED_BLADE")
    max_br = 2.40 if (is_dissected and (used_frac is None or float(used_frac) >= 0.72)) else 1.40
    if boundary_roughness is not None and np.isfinite(boundary_roughness) and float(boundary_roughness) > max_br:
        reasons.append("DEGRADED_OR_TATTERED_BLADE")
    if blade_cie_l_sd is not None and np.isfinite(blade_cie_l_sd) and float(blade_cie_l_sd) >= 6.0 and not is_dissected and ((archetype_score is not None and np.isfinite(archetype_score) and float(archetype_score) < 0.84) or (np.isfinite(min_margin_rms_norm) and float(min_margin_rms_norm) < 0.026)):
        reasons.append("LONGITUDINAL_MARGIN_CREASE")

    min_bd = 0.60 if is_dissected else (0.72 if (not is_crop_clipped and abs(float(si_a)) <= 0.20) else 0.78)
    max_sia = 0.34 if is_dissected else (0.28 if (float(solidity) < 0.72 and lyrate_bal) else (0.27 if intact_curved_base else 0.22))
    lm3_gate_fail = (not bool(lm3_gates_pass)) and (not (is_dissected and float(bilateral_dice) >= 0.72 and abs(float(si_a)) <= 0.20))
    if has_stalk_bleed or float(bilateral_dice) < min_bd or abs(float(si_a)) >= max_sia or lm3_gate_fail:
        reasons.append("UNILATERAL_ASYMMETRY_OR_TEAR" if (has_stalk_bleed or (float(solidity) < 0.72 and not bilateral_lobe_sym)) else "UNRESOLVED_CLUMP")
    if np.isfinite(enclosed_void_frac) and float(enclosed_void_frac) > 0.020:
        reasons.append("ENCLOSED_INTERLOBE_VOID")
    if int(n_lamina_components) > 1:
        reasons.append("MULTI_COMPONENT_PINNAE")

    dedup = list(dict.fromkeys(reasons))
    ok_qc = len(dedup) == 0
    ect_hard_block = {"NON_PLANT_ARCHIVAL_ARTIFACT", "PAPER_OR_TAPE_MASK_BLEED", "CROP_BORDER_CLIPPED", "LEAF_PARTIAL_FRAGMENT", "SEVERE_HERBIVORY_HOLES", "MICRO_BRACT_OR_FRAGMENT", "LOW_LANDMARK_CONFIDENCE", "FOLDED_MIDVEIN_TRACE", "APICAL_TIP_FOLD"}
    is_bipinn_ect_ok = (
        has_genuine_dis and not is_linear_sliver and not has_stalk_bleed and int(detector_class_id) == 0
        and eff_lobes >= 3 and eff_sinus >= 0.70 and 0.14 <= float(solidity) < 0.72 and abs(float(si_a)) <= 0.42
        and (used_frac is None or float(used_frac) >= 0.65) and not any(r in ect_hard_block for r in dedup)
    )
    ect_exempt = {"MULTI_COMPONENT_PINNAE", "ENCLOSED_INTERLOBE_VOID"} | ({"DEGRADED_OR_TATTERED_BLADE", "UNILATERAL_ASYMMETRY_OR_TEAR", "LONGITUDINAL_MARGIN_CREASE"} if is_bipinn_ect_ok else set())
    ect_blocking = [r for r in dedup if r not in ect_exempt]
    if not is_bipinn_ect_ok and np.isfinite(enclosed_void_frac) and float(enclosed_void_frac) > 0.080:
        ect_blocking.append("ENCLOSED_INTERLOBE_VOID_SEVERE")
    return {"bilateral_lobe_symmetry": bool(bilateral_lobe_sym), "efa_qc_pass": bool(ok_qc), "ect_qc_pass": len(ect_blocking) == 0, "qc_flag_reason": "PASS" if ok_qc else ";".join(dedup), "min_margin_rms_norm": round(float(min_margin_rms_norm), 5) if np.isfinite(min_margin_rms_norm) else np.nan, "crease_rms_ratio": round(float(crease_rms_ratio), 3)}


def evaluate_rosette_abaxial_leaf_flags(records: Sequence[MutableMapping[str, Any]]) -> None:
    """Flag flipped abaxial-pressed basal leaves within each `(catalogNumber, plant_individual_id)` rosette."""
    groups: Dict[Tuple[str, int], List[MutableMapping[str, Any]]] = {}
    for rec in records:
        rec["is_abaxial_pressed_leaf"], rec["abaxial_cie_l_sheet_delta"] = False, np.nan
        pid = int(rec.get("plant_individual_id", 0) or 0) if str(rec.get("plant_individual_id", "")).lstrip("-").isdigit() else 0
        if str(rec.get("leaf_zone", "")).strip().lower() == "basal" and _safe_finite_float(rec.get("blade_cie_l_sheet_delta")) is not None:
            groups.setdefault((str(rec.get("catalogNumber", "")), pid), []).append(rec)
    for basal_finite in (g for g in groups.values() if len(g) >= 3):
        sibling_median = float(np.median([float(r["blade_cie_l_sheet_delta"]) for r in basal_finite]))
        for rec in basal_finite:
            l_delta, a_delta, b_delta = float(rec["blade_cie_l_sheet_delta"]), _safe_finite_float(rec.get("blade_cie_a_delta")), _safe_finite_float(rec.get("blade_cie_b_delta"))
            if a_delta is not None and b_delta is not None and math.hypot(a_delta, b_delta) <= 18.0 and l_delta >= (sibling_median + 15.0):
                rec["is_abaxial_pressed_leaf"], rec["abaxial_cie_l_sheet_delta"], rec["blade_cie_l_norm"], rec["blade_cie_l_sheet_delta"] = True, round(l_delta, 4), np.nan, np.nan


__all__ = ["measure_enclosed_interlobe_void_frac", "extract_packera_leaf_margin_and_base_traits", "evaluate_leaf_damage_and_fold_qc", "evaluate_rosette_abaxial_leaf_flags"]
