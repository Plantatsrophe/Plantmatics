#!/usr/bin/env python3
"""
Step 02 late capitulum phenology biomarkers and lateral involucre metrics:
oxidized aged-ochre/amber corolla detection, peripheral radiate ray-ligule
discrimination, and single-head lateral involucre height (`involucre_height_mm`).
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Tuple

import cv2
import numpy as np


def extract_biomarker_aged_ochre_corollas(
    crop_rgb: np.ndarray,
    h_min_deg: float = 10.0,
    h_max_deg: float = 48.0,
    s_min: float = 0.18,
    s_max: float = 0.32,
    v_min: float = 0.28,
    min_b_star_excess: float = 8.0,
    ochre_threshold: float = 0.10,
) -> Tuple[bool, float, Dict[str, float]]:
    """Detect oxidized ochre/amber corollas in the upper capitulum dome while excluding pappus plumes."""
    if crop_rgb is None or not isinstance(crop_rgb, np.ndarray) or crop_rgb.size == 0 or crop_rgb.ndim < 3 or crop_rgb.shape[2] < 3:
        return False, 0.0, {"ochre_ratio": 0.0, "ochre_pixel_count": 0, "paper_b_star": 0.0}
    h, w = crop_rgb.shape[:2]
    if h < 3 or w < 3:
        return False, 0.0, {"ochre_ratio": 0.0, "ochre_pixel_count": 0, "paper_b_star": 0.0}

    rgb3 = crop_rgb[:, :, :3]
    crop_lab = cv2.cvtColor(rgb3, cv2.COLOR_RGB2LAB)
    crop_hsv = cv2.cvtColor(rgb3, cv2.COLOR_RGB2HSV)
    l_full = crop_lab[:, :, 0].astype(np.float32) * (100.0 / 255.0)
    b_full = crop_lab[:, :, 2].astype(np.float32) - 128.0
    h_full = crop_hsv[:, :, 0].astype(np.float32) * 2.0
    s_full = crop_hsv[:, :, 1].astype(np.float32) / 255.0
    v_full = crop_hsv[:, :, 2].astype(np.float32) / 255.0

    border_mask = np.zeros((h, w), dtype=bool)
    bw = min(3, max(1, h // 4), max(1, w // 4))
    border_mask[:bw, :] = border_mask[-bw:, :] = border_mask[:, :bw] = border_mask[:, -bw:] = True
    paper_border = border_mask & (l_full >= 65.0) & (s_full <= 0.22)
    b_paper = float(np.median(b_full[paper_border])) if np.any(paper_border) else 0.0

    upper_h = max(1, int(round(h * 0.58)))
    l_star, b_star = l_full[:upper_h, :], b_full[:upper_h, :]
    h_deg, s_norm, v_norm = h_full[:upper_h, :], s_full[:upper_h, :], v_full[:upper_h, :]
    is_pappus = (l_star >= 75.0) & (s_norm <= 0.18)
    ochre_mask = (
        (h_deg >= h_min_deg) & (h_deg <= h_max_deg)
        & (s_norm >= s_min) & (s_norm < max(s_max, s_min + 1e-4))
        & (v_norm >= v_min) & ((b_star - b_paper) >= min_b_star_excess) & (~is_pappus)
    )
    ochre_pixels = int(np.count_nonzero(ochre_mask))
    ochre_ratio = float(ochre_pixels / max(1, upper_h * w))
    return bool(ochre_ratio >= ochre_threshold), float(round(ochre_ratio, 4)), {
        "ochre_ratio": round(ochre_ratio, 4), "ochre_pixel_count": ochre_pixels, "paper_b_star": round(b_paper, 2),
    }


def extract_biomarker_radiate_ligules(
    oriented_rgb: np.ndarray,
    min_floret_yellow_saturation: float = 0.32,
) -> Tuple[bool, Dict[str, float]]:
    """Detect peripheral yellow or aged-ochre ray ligules extending outside the disc/involucre core."""
    if oriented_rgb is None or not isinstance(oriented_rgb, np.ndarray) or oriented_rgb.size == 0 or oriented_rgb.ndim < 3 or oriented_rgb.shape[2] < 3:
        return False, {"outer_corolla_frac": 0.0, "corolla_to_cup_width_ratio": 0.0}
    h, w = oriented_rgb.shape[:2]
    if h < 8 or w < 8:
        return False, {"outer_corolla_frac": 0.0, "corolla_to_cup_width_ratio": 0.0}

    rgb3 = oriented_rgb[:, :, :3]
    lab = cv2.cvtColor(rgb3, cv2.COLOR_RGB2LAB)
    hsv = cv2.cvtColor(rgb3, cv2.COLOR_RGB2HSV)
    l_star = lab[:, :, 0].astype(np.float32) * (100.0 / 255.0)
    b_star = lab[:, :, 2].astype(np.float32) - 128.0
    h_deg = hsv[:, :, 0].astype(np.float32) * 2.0
    s_norm = hsv[:, :, 1].astype(np.float32) / 255.0
    v_norm = hsv[:, :, 2].astype(np.float32) / 255.0

    border_mask = np.zeros((h, w), dtype=bool)
    bw = min(3, max(1, h // 4), max(1, w // 4))
    border_mask[:bw, :] = border_mask[-bw:, :] = border_mask[:, :bw] = border_mask[:, -bw:] = True
    paper_border = border_mask & (l_star >= 65.0) & (s_norm <= 0.22)
    b_paper = float(np.median(b_star[paper_border])) if np.any(paper_border) else 0.0

    is_paper = (l_star >= 75.0) & (s_norm <= 0.20)
    is_pappus = (l_star >= 75.0) & (s_norm <= 0.18)
    non_paper = ~is_paper
    if int(np.count_nonzero(non_paper)) < 24:
        return False, {"outer_corolla_frac": 0.0, "corolla_to_cup_width_ratio": 0.0}

    fresh_yellow = (h_deg >= 18.0) & (h_deg <= 52.0) & (s_norm >= max(0.28, float(min_floret_yellow_saturation) - 0.02)) & (v_norm >= 0.35)
    aged_ochre = (h_deg >= 10.0) & (h_deg <= 48.0) & (s_norm >= 0.18) & (s_norm < max(float(min_floret_yellow_saturation), 0.19)) & (v_norm >= 0.28) & ((b_star - b_paper) >= 8.0) & (~is_pappus)
    corolla_mask = non_paper & (fresh_yellow | aged_ochre)
    n_cor = int(np.count_nonzero(corolla_mask))
    if n_cor < 16:
        return False, {"outer_corolla_frac": 0.0, "corolla_to_cup_width_ratio": 0.0}

    fg_ys, fg_xs = np.where(non_paper)
    fg_w = max(1.0, float(int(fg_xs.max()) - int(fg_xs.min()) + 1))
    fg_h = max(1.0, float(int(fg_ys.max()) - int(fg_ys.min()) + 1))
    fg_cx, fg_cy = 0.5 * float(int(fg_xs.min()) + int(fg_xs.max())), 0.5 * float(int(fg_ys.min()) + int(fg_ys.max()))
    cor_ys, cor_xs = np.where(corolla_mask)
    cor_cy = float(np.mean(cor_ys))
    inv_tissue = non_paper & (~corolla_mask) & (~is_pappus)
    lower_y = int(round(h * 0.48))
    inv_lower = inv_tissue[lower_y:, :]

    yy_grid, xx_grid = np.ogrid[:h, :w]
    has_lateral_rays = has_radial_rays = is_lateral_cup = False
    outer_cor_frac = width_ratio = 0.0
    if int(np.count_nonzero(inv_lower)) >= 12:
        il_y, il_x = np.where(inv_lower)
        cup_x0, cup_x1 = float(np.percentile(il_x, 5)), float(np.percentile(il_x, 95))
        cup_w = max(1.0, cup_x1 - cup_x0)
        cup_cx, cup_cy = 0.5 * (cup_x0 + cup_x1), float(lower_y) + float(np.mean(il_y))
        if cup_w >= 4.0 and (cup_cy - cor_cy) >= 0.12 * fg_h:
            is_lateral_cup = True
            cor_w = max(1.0, float(np.percentile(cor_xs, 98) - np.percentile(cor_xs, 2)))
            width_ratio = cor_w / cup_w
            flank_r = max(0.60 * cup_w, min(0.30 * float(w), 0.28 * fg_w))
            flank_px = int(np.count_nonzero(corolla_mask & (np.abs(xx_grid.astype(np.float32) - cup_cx) >= flank_r)))
            outer_cor_frac = float(flank_px) / float(n_cor)
            has_lateral_rays = bool(width_ratio >= 1.45 and flank_px >= 12 and outer_cor_frac >= 0.14)

    if not is_lateral_cup:
        r_map = np.hypot(xx_grid.astype(np.float32) - fg_cx, yy_grid.astype(np.float32) - fg_cy)
        r_head = max(1.0, float(np.percentile(r_map[non_paper], 98)))
        outer_cor_px = int(np.count_nonzero(corolla_mask & (r_map >= 0.55 * r_head)))
        outer_cor_frac = float(outer_cor_px) / float(n_cor)
        all_cor_pts = np.column_stack([cor_xs, cor_ys]).astype(np.int32)
        hull_area = float(cv2.contourArea(cv2.convexHull(all_cor_pts))) if len(all_cor_pts) >= 3 else float(n_cor)
        cor_solidity = float(n_cor) / max(hull_area, 1.0)
        inner_fg = non_paper & (r_map < 0.45 * r_head)
        inner_fg_n = int(np.count_nonzero(inner_fg))
        inner_non_cor_frac = (float(np.count_nonzero(inner_fg & (~corolla_mask))) / float(inner_fg_n)) if inner_fg_n > 0 else 0.0
        has_radial_rays = bool(outer_cor_px >= 16 and outer_cor_frac >= 0.20 and (cor_solidity < 0.88 or inner_non_cor_frac >= 0.20))

    return bool(has_lateral_rays or has_radial_rays), {
        "outer_corolla_frac": round(float(outer_cor_frac), 4),
        "corolla_to_cup_width_ratio": round(float(width_ratio), 4),
    }


def compute_capitulum_metrics(
    mask: Optional[np.ndarray],
    bbox: Tuple[int, int, int, int],
    pixels_per_mm: Optional[float] = None,
    min_ar: float = 0.25,
    max_ar: float = 4.5,
    crop_bgr: Optional[np.ndarray] = None,
    class_id: Optional[int] = None,
    peduncle_dir_xy: Optional[Tuple[float, float]] = None,
    is_calibrated_mm: bool = True,
) -> Optional[Dict[str, Any]]:
    """Compute lateral herbaceous involucre height (`involucre_height_mm`), width, and `AR_inv` on single heads (`2, 4, 6`)."""
    if class_id is not None and int(class_id) not in (2, 4, 6):
        return None
    eff_mask: Optional[np.ndarray] = ((mask > 0).astype(np.uint8) * 255) if (mask is not None and isinstance(mask, np.ndarray) and mask.size > 0) else None
    axis_ux, axis_uy, has_anatomical_axis = 0.0, -1.0, False
    if peduncle_dir_xy is not None and len(peduncle_dir_xy) >= 2:
        p_norm = float(np.hypot(float(peduncle_dir_xy[0]), float(peduncle_dir_xy[1])))
        if np.isfinite(p_norm) and p_norm > 1e-6:
            axis_ux, axis_uy, has_anatomical_axis = float(peduncle_dir_xy[0]) / p_norm, float(peduncle_dir_xy[1]) / p_norm, True

    topdown_radial_4q = topdown_radial_3q = False
    if crop_bgr is not None and isinstance(crop_bgr, np.ndarray) and crop_bgr.ndim == 3 and crop_bgr.shape[0] >= 5 and crop_bgr.shape[1] >= 5:
        ch, cw = crop_bgr.shape[:2]
        hsv = cv2.cvtColor(crop_bgr, cv2.COLOR_BGR2HSV)
        H_ch, S_ch, V_ch = hsv[:, :, 0], hsv[:, :, 1], hsv[:, :, 2]
        border_pts = np.concatenate([crop_bgr[0, :, :], crop_bgr[-1, :, :], crop_bgr[:, 0, :], crop_bgr[:, -1, :]], axis=0).astype(np.float32)
        bg_dist = np.linalg.norm(crop_bgr.astype(np.float32) - np.median(border_pts, axis=0)[None, None, :], axis=2)
        fg_plant = ~((bg_dist < 18.0) & (S_ch <= 42))
        if eff_mask is not None and eff_mask.shape[:2] == (ch, cw) and np.any(eff_mask > 0):
            fg_plant = fg_plant & (eff_mask > 0)

        floret_mask = fg_plant & (H_ch >= 10) & (H_ch <= 36) & (S_ch >= 76) & (V_ch >= 85)
        pappus_mask = fg_plant & (~floret_mask) & (V_ch >= 158) & (S_ch <= 48)
        fg_ys_all, fg_xs_all = np.where(fg_plant)
        if fg_xs_all.size > 0 and (class_id is None or int(class_id) in (2, 4)):
            prelim_distal = floret_mask | pappus_mask
            prelim_cup = fg_plant & (~prelim_distal) & (V_ch <= 198)
            dist_ax_ux, dist_ax_uy = axis_ux, axis_uy
            if not has_anatomical_axis and int(np.count_nonzero(prelim_distal)) >= 8 and int(np.count_nonzero(prelim_cup)) >= 12:
                py_c, px_c = np.where(prelim_cup)
                py_d, px_d = np.where(prelim_distal)
                dx_p, dy_p = float(np.mean(px_d) - np.mean(px_c)), float(np.mean(py_d) - np.mean(py_c))
                dn_p = float(np.hypot(dx_p, dy_p))
                if dn_p >= 2.0:
                    dist_ax_ux, dist_ax_uy = dx_p / dn_p, dy_p / dn_p
            proj_fg = fg_xs_all.astype(np.float32) * dist_ax_ux + fg_ys_all.astype(np.float32) * dist_ax_uy
            proj_mid = 0.5 * (float(np.min(proj_fg)) + float(np.max(proj_fg)))
            yy_g, xx_g = np.ogrid[:ch, :cw]
            distal_half = (xx_g.astype(np.float32) * dist_ax_ux + yy_g.astype(np.float32) * dist_ax_uy) >= proj_mid
            aged_ochre = fg_plant & distal_half & (H_ch >= 8) & (H_ch <= 36) & (S_ch >= 38) & (S_ch <= 75) & (V_ch >= 75)
            floret_mask = floret_mask | aged_ochre
            pappus_mask = fg_plant & (~floret_mask) & (V_ch >= 158) & (S_ch <= 48)

        involucre_cand = fg_plant & (~floret_mask) & (~pappus_mask) & (V_ch <= 198)
        if int(np.count_nonzero(involucre_cand)) >= max(12, int(0.04 * ch * cw)):
            eff_mask = involucre_cand.astype(np.uint8) * 255
            distal_mask = floret_mask | pappus_mask
            if int(np.count_nonzero(distal_mask)) >= 8:
                iy_inv, ix_inv = np.where(involucre_cand)
                iy_dst, ix_dst = np.where(distal_mask)
                dx_a, dy_a = float(np.mean(ix_dst) - np.mean(ix_inv)), float(np.mean(iy_dst) - np.mean(iy_inv))
                d_norm = float(np.hypot(dx_a, dy_a))
                if d_norm >= 2.0:
                    axis_ux, axis_uy, has_anatomical_axis = dx_a / d_norm, dy_a / d_norm, True

        n_fl, n_iv = int(np.count_nonzero(floret_mask)), int(np.count_nonzero(involucre_cand))
        if fg_xs_all.size >= 24 and n_fl >= 12 and n_iv >= 12:
            fg_cx, fg_cy = float(np.mean(fg_xs_all)), float(np.mean(fg_ys_all))
            fg_w, fg_h = float(int(fg_xs_all.max()) - int(fg_xs_all.min()) + 1), float(int(fg_ys_all.max()) - int(fg_ys_all.min()) + 1)
            head_diam = max(fg_w, fg_h, 1.0)
            fl_y, fl_x = np.where(floret_mask)
            inv_y, inv_x = np.where(involucre_cand)
            fl_cx, fl_cy, inv_cx, inv_cy = float(np.mean(fl_x)), float(np.mean(fl_y)), float(np.mean(inv_x)), float(np.mean(inv_y))
            fl_off = float(np.hypot(fl_cx - fg_cx, fl_cy - fg_cy)) / head_diam
            iv_off = float(np.hypot(fl_cx - inv_cx, fl_cy - inv_cy)) / head_diam

            def _quads(xa: np.ndarray, ya: np.ndarray, rx: float, ry: float) -> int:
                dx_q, dy_q, mq = xa.astype(np.float32) - rx, ya.astype(np.float32) - ry, max(4, int(0.06 * xa.size))
                return sum(int(np.count_nonzero(c)) >= mq for c in ((dx_q >= 0) & (dy_q >= 0), (dx_q < 0) & (dy_q >= 0), (dx_q >= 0) & (dy_q < 0), (dx_q < 0) & (dy_q < 0)))

            n_iq, n_fq = _quads(inv_x, inv_y, fl_cx, fl_cy), _quads(fl_x, fl_y, inv_cx, inv_cy)
            r_fl = float(np.percentile(np.hypot(fl_x - fg_cx, fl_y - fg_cy), 75))
            r_iv = float(np.percentile(np.hypot(inv_x - fg_cx, inv_y - fg_cy), 75))
            if (min(fg_w, fg_h) / head_diam) >= 0.72 and fl_off <= 0.18 and iv_off <= 0.18 and (n_iq == 4 or (n_fq == 4 and r_fl > 1.15 * max(r_iv, 1.0))):
                topdown_radial_4q = True
            if fl_off <= 0.22 and (n_iq >= 3 or (n_fq >= 3 and r_fl > 1.15 * max(r_iv, 1.0))):
                topdown_radial_3q = True

    contours = cv2.findContours(eff_mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)[0] if (eff_mask is not None and eff_mask.size > 0) else []
    if contours and cv2.contourArea(max(contours, key=cv2.contourArea)) >= 10:
        box = cv2.boxPoints(cv2.minAreaRect(max(contours, key=cv2.contourArea)))
        v1, v2 = box[1] - box[0], box[2] - box[1]
        l1, l2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
        p1 = abs(float(v1[0]) * axis_ux + float(v1[1]) * axis_uy) / max(l1, 1e-6)
        p2 = abs(float(v2[0]) * axis_ux + float(v2[1]) * axis_uy) / max(l2, 1e-6)
        h_inv_px, w_inv_px = (l1, l2) if p1 >= p2 else (l2, l1)
    else:
        ymin, xmin, ymax, xmax = bbox
        dy_b, dx_b = float(max(ymax - ymin, 1)), float(max(xmax - xmin, 1))
        h_inv_px, w_inv_px = (dx_b, dy_b) if (has_anatomical_axis and abs(axis_ux) > abs(axis_uy)) else (dy_b, dx_b)
    if w_inv_px <= 1e-6:
        return None
    ar = h_inv_px / w_inv_px
    if topdown_radial_4q or (topdown_radial_3q and ar < 0.52):
        return {"involucre_height_px": np.nan, "involucre_width_px": np.nan, "involucre_height_mm": np.nan, "involucre_width_mm": np.nan, "AR_inv": np.nan, "is_lateral_profile": False}
    if not (min_ar <= ar <= max_ar):
        return None
    use_cal = bool(is_calibrated_mm and pixels_per_mm is not None and not np.isnan(pixels_per_mm) and float(pixels_per_mm) > 0.0)
    return {
        "involucre_height_px": round(h_inv_px, 2),
        "involucre_width_px": round(w_inv_px, 2),
        "involucre_height_mm": round(h_inv_px / float(pixels_per_mm), 3) if use_cal else np.nan,
        "involucre_width_mm": round(w_inv_px / float(pixels_per_mm), 3) if use_cal else np.nan,
        "AR_inv": round(ar, 4),
        "is_lateral_profile": True,
    }


__all__ = [
    "extract_biomarker_aged_ochre_corollas",
    "extract_biomarker_radiate_ligules",
    "compute_capitulum_metrics",
]
