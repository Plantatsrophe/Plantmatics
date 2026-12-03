#!/usr/bin/env python3
"""
Step 02 interpretable botanical computer-vision extractors (CPU, OpenCV/NumPy):
  1. Illumination-invariant leaf vestiture & trichome texture (CLAHE GLCM,
     rotation-invariant uniform LBP, 2-scale Gabor anisotropy, Laplacian HF,
     and chroma-deficit white-wool descriptors).
  2. Fine leaf margin sinus indentation, lateral lobe count, and tooth frequency.
  3. Ray-corona vs. discoid capitulum geometry & within-head phyllary melanism.
  4. Underground root/rhizome/stolon habit, stem-axil wool, and corymb architecture.
Works cleanly in both `.venv` and `.venv_LM3` with zero scikit-image dependency.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import cv2
import numpy as np

from scripts.vision.step02_vestiture_resolution_gate import (
    DEFAULT_VESTITURE_GATE,
    GABOR_BANK as _GABOR_BANK,
    VestitureResolutionGate,
    fast_glcm_props_32 as _fast_glcm_props_32,
    fast_uniform_lbp_r3_entropy as _fast_uniform_lbp_r3_entropy,
    prepare_physical_scale_interior_patch,
    sheet_passes_vestiture_resolution_gate,
)


def estimate_sheet_border_paper_lab(sheet_bgr: Optional[np.ndarray]) -> Tuple[float, float, float]:
    """Estimate bright mounting-paper CIE L*a*b* reference from top/bottom sheet margins."""
    if sheet_bgr is None or sheet_bgr.size == 0:
        return (92.0, 0.0, 0.0)
    sh = int(sheet_bgr.shape[0])
    band = max(8, int(0.05 * sh))
    strip = np.vstack([sheet_bgr[:band, :, :], sheet_bgr[max(0, sh - band) :, :, :]])
    b_lab = cv2.cvtColor(strip, cv2.COLOR_BGR2LAB).astype(np.float32)
    b_l = b_lab[:, :, 0] * (100.0 / 255.0)
    ok = b_l >= float(np.percentile(b_l, 70))
    if int(np.count_nonzero(ok)) < 30:
        return (92.0, 0.0, 0.0)
    return (
        float(np.median(b_l[ok])),
        float(np.median(b_lab[:, :, 1][ok] - 128.0)),
        float(np.median(b_lab[:, :, 2][ok] - 128.0)),
    )


def extract_leaf_vestiture_texture(
    rgb_patch: Optional[np.ndarray],
    mask_u8: Optional[np.ndarray],
    paper_lab: Optional[Tuple[float, float, float]] = None,
    *,
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
    sheet_acuity: Optional[float] = None,
    keypoints_31: Optional[Mapping[str, Any]] = None,
    patch_origin_xy: Tuple[int, int] = (0, 0),
    gate: VestitureResolutionGate = DEFAULT_VESTITURE_GATE,
) -> Dict[str, float]:
    """Extract resolution- and optical-acuity-gated interior vestiture texture & chroma descriptors."""
    nan_out = {
        "vest_gabor_aniso": float("nan"), "vest_gabor_fine": float("nan"),
        "vest_glcm_dissim": float("nan"), "vest_glcm_contrast": float("nan"),
        "vest_glcm_homog": float("nan"), "vest_lbp3_entropy": float("nan"),
        "vest_lap_hf_energy": float("nan"), "vest_chroma_med": float("nan"),
        "vest_white_wool_frac": float("nan"), "vest_wool_whiteness_idx": float("nan"),
    }
    prep = prepare_physical_scale_interior_patch(
        rgb_patch, mask_u8, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm,
        sheet_acuity=sheet_acuity, keypoints_31=keypoints_31, patch_origin_xy=patch_origin_xy, gate=gate,
    )
    if prep is None:
        return nan_out
    rgb_s, fg_bool = prep

    lab = cv2.cvtColor(rgb_s, cv2.COLOR_RGB2LAB).astype(np.float32)
    L = lab[:, :, 0] * (100.0 / 255.0)
    A = lab[:, :, 1] - 128.0
    B = lab[:, :, 2] - 128.0
    chroma = np.sqrt(A * A + B * B)
    L_fg, C_fg = L[fg_bool], chroma[fg_bool]
    paper_l = float(paper_lab[0]) if paper_lab is not None else 92.0
    L_rel = L_fg - paper_l
    chroma_med = float(np.median(C_fg))
    chroma_q25 = float(np.percentile(C_fg, 25))
    white_wool_frac = float(np.mean((C_fg < 14.0) & (L_rel > -38.0)))
    wool_white_idx = float(np.percentile(L_rel, 85) / (chroma_q25 + 6.0))

    gray_u8 = np.clip(L * 2.55, 0.0, 255.0).astype(np.uint8)
    gray_fill = gray_u8.copy()
    gray_fill[~fg_bool] = int(np.clip(np.median(gray_u8[fg_bool]), 0, 255))
    gray_eq = cv2.createCLAHE(clipLimit=2.0, tileGridSize=(4, 4)).apply(gray_fill)

    q32 = (gray_eq // 8).astype(np.uint8)
    ys_i, xs_i = np.where(fg_bool)
    q_sub = q32[ys_i.min() : ys_i.max() + 1, xs_i.min() : xs_i.max() + 1]
    glcm_dissim, glcm_contrast, glcm_homog = _fast_glcm_props_32(q_sub)
    lbp3_ent = _fast_uniform_lbp_r3_entropy(gray_eq, fg_bool)

    g_f32 = gray_eq.astype(np.float32) / 255.0
    g_fine = [float(np.mean(np.abs(cv2.filter2D(g_f32, cv2.CV_32F, kern))[fg_bool])) for kern in _GABOR_BANK[:4]]
    gabor_fine_mean = float(np.mean(g_fine))
    gabor_aniso = float((max(g_fine) - min(g_fine)) / (gabor_fine_mean + 1e-5))
    lap = cv2.Laplacian(g_f32, cv2.CV_32F, ksize=3)
    lap_hf = float(np.mean(np.abs(lap[fg_bool])))

    return {
        "vest_gabor_aniso": round(gabor_aniso, 5),
        "vest_gabor_fine": round(gabor_fine_mean, 5),
        "vest_glcm_dissim": round(glcm_dissim, 4) if math.isfinite(glcm_dissim) else float("nan"),
        "vest_glcm_contrast": round(glcm_contrast, 4) if math.isfinite(glcm_contrast) else float("nan"),
        "vest_glcm_homog": round(glcm_homog, 5) if math.isfinite(glcm_homog) else float("nan"),
        "vest_lbp3_entropy": round(lbp3_ent, 5) if math.isfinite(lbp3_ent) else float("nan"),
        "vest_lap_hf_energy": round(lap_hf, 5),
        "vest_chroma_med": round(chroma_med, 4),
        "vest_white_wool_frac": round(white_wool_frac, 5),
        "vest_wool_whiteness_idx": round(wool_white_idx, 5),
    }


def extract_leaf_sinus_and_lobe_traits(
    mask_u8: Optional[np.ndarray],
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
) -> Dict[str, Any]:
    """Compute deepest lateral sinus indentation ratio, lateral lobe count, and tooth spatial frequency."""
    out: Dict[str, Any] = {
        "sinus_indentation_ratio": float("nan"),
        "lateral_lobe_count": None,
        "tooth_freq_per_cm": float("nan"),
    }
    if mask_u8 is None or mask_u8.size == 0:
        return out
    fg = mask_u8 > 0
    ys, xs = np.where(fg)
    if ys.size < 100:
        return out
    y_min, y_max = int(ys.min()), int(ys.max())
    x_min, x_max = int(xs.min()), int(xs.max())
    bl, bw = float(y_max - y_min + 1), float(x_max - x_min + 1)
    if bl < 16.0 or bw < 10.0:
        return out

    x_mid = 0.5 * (x_min + x_max)
    y0, y1 = int(round(y_min + 0.12 * bl)), int(round(y_min + 0.88 * bl))
    hw_l, hw_r = [], []
    for yr in range(y0, y1 + 1):
        rxs = np.flatnonzero(fg[yr, :])
        if rxs.size >= 2:
            hw_l.append(max(0.0, x_mid - float(rxs[0])))
            hw_r.append(max(0.0, float(rxs[-1]) - x_mid))
    if len(hw_l) < 12:
        return out

    hl_a = np.asarray(hw_l, dtype=np.float64)
    hr_a = np.asarray(hw_r, dtype=np.float64)
    k_sm = max(3, int(round(len(hl_a) * 0.04)) | 1)
    ker = np.ones(k_sm, dtype=np.float64) / float(k_sm)

    def _side_lobes_and_sinus(arr: np.ndarray) -> Tuple[int, float, int]:
        mx = float(np.max(arr))
        if mx < 4.0:
            return (0, 1.0, 0)
        sm = np.convolve(arr, ker, mode="same")
        # Macro lobes (>18% prominence) vs fine margin teeth (>4% prominence)
        lobe_cnt = 0
        tooth_cnt = 0
        sinus_min = mx
        for i in range(1, len(sm) - 1):
            if sm[i] > sm[i - 1] and sm[i] >= sm[i + 1]:
                w_lo = max(0, i - max(3, len(sm) // 10))
                w_hi = min(len(sm), i + max(3, len(sm) // 10) + 1)
                prom = sm[i] - max(float(np.min(sm[w_lo:i])) if i > w_lo else sm[i], float(np.min(sm[i + 1 : w_hi])) if i + 1 < w_hi else sm[i])
                if prom >= 0.16 * mx:
                    lobe_cnt += 1
                if prom >= 0.04 * mx:
                    tooth_cnt += 1
            elif sm[i] < sm[i - 1] and sm[i] <= sm[i + 1] and i > int(0.10 * len(sm)) and i < int(0.90 * len(sm)):
                if sm[i] < sinus_min:
                    sinus_min = float(sm[i])
        return (lobe_cnt, float(np.clip(sinus_min / mx, 0.0, 1.0)), tooth_cnt)

    nl, sl, tl = _side_lobes_and_sinus(hl_a)
    nr, sr, tr = _side_lobes_and_sinus(hr_a)
    out["sinus_indentation_ratio"] = round(1.0 - min(sl, sr), 4)
    out["lateral_lobe_count"] = int(nl + nr)
    if is_calibrated_mm and pixels_per_mm and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0.0:
        cnts, _ = cv2.findContours(((fg).astype(np.uint8)) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        perim_px = float(max((cv2.arcLength(c, True) for c in cnts), default=0.0))
        perim_cm = (perim_px / float(pixels_per_mm)) / 10.0
        if perim_cm >= 0.5:
            out["tooth_freq_per_cm"] = round(float(tl + tr) / perim_cm, 4)
    return out


def extract_capitulum_ray_and_phyllary_metrics(
    crop_bgr: Optional[np.ndarray],
    *,
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
    sheet_acuity: Optional[float] = None,
    gate: VestitureResolutionGate = DEFAULT_VESTITURE_GATE,
) -> Dict[str, float]:
    """Illumination-invariant ray-corona geometry, within-head phyllary melanism, and bract texture."""
    nan_out = {
        "ray_corona_protrusion": float("nan"), "ray_fourier_power": float("nan"),
        "phyllary_tip_melanism_l": float("nan"), "phyllary_tip_melanism_a": float("nan"),
        "phyllary_glcm_contrast": float("nan"),
    }
    if crop_bgr is None or crop_bgr.size == 0 or crop_bgr.ndim != 3:
        return nan_out
    ch, cw = crop_bgr.shape[:2]
    if ch < 20 or cw < 20:
        return nan_out
    # Standardize to 128 px max dimension for consistent Fourier & GLCM frequency bands
    sc = 128.0 / float(max(ch, cw))
    nh, nw = max(20, int(round(ch * sc))), max(20, int(round(cw * sc)))
    bgr_s = cv2.resize(crop_bgr, (nw, nh), interpolation=cv2.INTER_AREA)
    lab = cv2.cvtColor(bgr_s, cv2.COLOR_BGR2LAB).astype(np.float32)
    L = lab[:, :, 0] * (100.0 / 255.0)
    A = lab[:, :, 1] - 128.0
    B = lab[:, :, 2] - 128.0
    chroma = np.sqrt(A * A + B * B)

    # Foreground plant tissue separates from bright achromatic mounting paper
    border_l = float(np.percentile(np.concatenate([L[0, :], L[-1, :], L[:, 0], L[:, -1]]), 75))
    fg = ((L < (border_l - 8.0)) | (chroma > 14.0)).astype(np.uint8) * 255
    fg = cv2.morphologyEx(fg, cv2.MORPH_OPEN, np.ones((3, 3), dtype=np.uint8))
    fg = cv2.morphologyEx(fg, cv2.MORPH_CLOSE, np.ones((3, 3), dtype=np.uint8))
    cnts, _ = cv2.findContours(fg, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return nan_out
    main_c = max(cnts, key=cv2.contourArea)
    if cv2.contourArea(main_c) < 60.0:
        return nan_out
    mask_main = np.zeros((nh, nw), dtype=np.uint8)
    cv2.drawContours(mask_main, [main_c], -1, 255, thickness=-1)
    fg_b = mask_main > 0
    ys, xs = np.where(fg_b)
    if ys.size < 60:
        return nan_out

    # 1. Ray-corona radial star-silhouette protrusion & high-frequency radial Fourier power (k=5..15)
    cy, cx = float(np.mean(ys)), float(np.mean(xs))
    pts = main_c.reshape(-1, 2).astype(np.float64)
    dx, dy = pts[:, 0] - cx, pts[:, 1] - cy
    radii = np.hypot(dx, dy)
    ang = np.arctan2(dy, dx)
    n_bins = 72
    bins = np.clip(((ang + math.pi) / (2.0 * math.pi) * n_bins).astype(np.int32), 0, n_bins - 1)
    r_prof = np.zeros(n_bins, dtype=np.float64)
    for b_i in range(n_bins):
        rb = radii[bins == b_i]
        r_prof[b_i] = float(np.max(rb)) if rb.size > 0 else float("nan")
    fin = np.isfinite(r_prof)
    if int(np.sum(fin)) >= 36:
        idx_all = np.arange(n_bins)
        r_interp = np.interp(idx_all, idx_all[fin], r_prof[fin], period=n_bins)
        r_med = float(np.median(r_interp))
        if r_med > 1e-3:
            nan_out["ray_corona_protrusion"] = round(float(np.percentile(r_interp, 95) / r_med), 4)
            fft_mag = np.abs(np.fft.rfft(r_interp))
            dc = float(fft_mag[0]) if fft_mag.size > 0 else 1.0
            if dc > 1e-6 and fft_mag.size >= 16:
                nan_out["ray_fourier_power"] = round(float(np.sum(fft_mag[5:16]) / dc), 5)

    # 2. Within-head normalized phyllary tip melanism (lower-middle cup vs upper-tip band in lateral/cup zone)
    y0, y1 = int(ys.min()), int(ys.max())
    span_y = max(1, y1 - y0 + 1)
    tip_band = fg_b & (np.arange(nh)[:, None] >= y0 + int(0.30 * span_y)) & (np.arange(nh)[:, None] <= y0 + int(0.55 * span_y))
    cup_band = fg_b & (np.arange(nh)[:, None] >= y0 + int(0.58 * span_y)) & (np.arange(nh)[:, None] <= y0 + int(0.90 * span_y))
    if int(np.count_nonzero(tip_band)) >= 15 and int(np.count_nonzero(cup_band)) >= 15:
        # Darkest 20% of tip pixels vs median cup pixels captures black/purple phyllary apices regardless of scanner exposure
        tip_l_q20 = float(np.percentile(L[tip_band], 20))
        cup_l_med = float(np.median(L[cup_band]))
        tip_a_q80 = float(np.percentile(A[tip_band], 80))
        cup_a_med = float(np.median(A[cup_band]))
        nan_out["phyllary_tip_melanism_l"] = round(cup_l_med - tip_l_q20, 4)
        nan_out["phyllary_tip_melanism_a"] = round(tip_a_q80 - cup_a_med, 4)

    # 3. Involucre bract surface texture (strictly gated by physical resolution + optical acuity)
    if sheet_passes_vestiture_resolution_gate(pixels_per_mm, is_calibrated_mm, sheet_acuity, gate):
        cup_use = cup_band if int(np.count_nonzero(cup_band)) >= 25 else fg_b
        g_u8 = np.clip(L * 2.55, 0.0, 255.0).astype(np.uint8)
        g_fill = g_u8.copy()
        g_fill[~cup_use] = int(np.clip(np.median(g_u8[cup_use]), 0, 255))
        g_eq = cv2.createCLAHE(clipLimit=2.0, tileGridSize=(4, 4)).apply(g_fill)
        yc, xc = np.where(cup_use)
        if yc.size >= 25:
            q_c = (g_eq[yc.min() : yc.max() + 1, xc.min() : xc.max() + 1] // 8).astype(np.uint8)
            _, c_con, _ = _fast_glcm_props_32(q_c)
            if math.isfinite(c_con):
                nan_out["phyllary_glcm_contrast"] = round(c_con, 4)
    return nan_out


def extract_root_habit_and_corymb_geometry(
    root_boxes_yxyx: Sequence[Tuple[int, int, int, int]],
    flower_boxes_yxyx: Sequence[Tuple[int, int, int, int]],
    crown_xy: Optional[Tuple[float, float]],
    pixels_per_mm: Optional[float],
    is_calibrated_mm: bool,
    sheet_bgr: Optional[np.ndarray] = None,
    spec_mask: Optional[np.ndarray] = None,
    n_rosette_shoots: int = 1,
    sheet_acuity: Optional[float] = None,
    gate: VestitureResolutionGate = DEFAULT_VESTITURE_GATE,
) -> Dict[str, float]:
    """Extract underground root/rhizome/stolon habit, corymb architecture, and stem-axil wool."""
    out: Dict[str, float] = {
        "root_spread_ar": float("nan"), "stolon_bridge_score": float("nan"),
        "root_crown_width_mm": float("nan"), "root_branching_density": float("nan"),
        "axil_wool_gabor_aniso": float("nan"), "axil_wool_glcm_contrast": float("nan"),
        "corymb_span_mm": float("nan"), "corymb_flatness_ratio": float("nan"),
        "corymb_peduncle_spacing_mm": float("nan"),
    }
    cal_ok = bool(is_calibrated_mm and pixels_per_mm and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0.0)
    ppm = float(pixels_per_mm) if cal_ok else 0.0

    # 1. Underground root/rhizome/stolon geometry from class-7 Roots detections
    if root_boxes_yxyx:
        ry1 = min(int(b[0]) for b in root_boxes_yxyx)
        rx1 = min(int(b[1]) for b in root_boxes_yxyx)
        ry2 = max(int(b[2]) for b in root_boxes_yxyx)
        rx2 = max(int(b[3]) for b in root_boxes_yxyx)
        rw_px, rh_px = max(1.0, float(rx2 - rx1)), max(1.0, float(ry2 - ry1))
        out["root_spread_ar"] = round(rw_px / rh_px, 4)
        out["stolon_bridge_score"] = round(float(max(0, n_rosette_shoots - 1)) + float(len(root_boxes_yxyx) > 1) * (rw_px / max(rh_px, 1.0)) * 0.25, 4)
        if cal_ok:
            out["root_crown_width_mm"] = round(rw_px / ppm, 3)
        if spec_mask is not None and spec_mask.size > 0:
            sh, sw = spec_mask.shape[:2]
            rc = spec_mask[max(0, ry1) : min(sh, ry2), max(0, rx1) : min(sw, rx2)]
            if rc.size >= 40:
                fg_r = (rc > 0).astype(np.uint8) * 255
                area_r = float(np.count_nonzero(fg_r))
                if area_r >= 20.0:
                    cnts, _ = cv2.findContours(fg_r, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
                    perim_r = float(sum(cv2.arcLength(c, True) for c in cnts))
                    out["root_branching_density"] = round(perim_r / max(math.sqrt(area_r), 1.0), 4)

    # 2. Stem-axil collar wool texture around crown_xy (strictly gated by physical resolution + optical acuity)
    if sheet_bgr is not None and sheet_bgr.size > 0 and crown_xy is not None and all(math.isfinite(v) for v in crown_xy) and sheet_passes_vestiture_resolution_gate(pixels_per_mm, is_calibrated_mm, sheet_acuity, gate):
        sh, sw = sheet_bgr.shape[:2]
        rad = max(24, min(int(round(15.0 * ppm)), min(sh, sw) // 4))
        cx, cy = int(round(crown_xy[0])), int(round(crown_xy[1]))
        x0, x1, y0, y1 = max(0, cx - rad), min(sw, cx + rad), max(0, cy - rad), min(sh, cy + rad)
        if (x1 - x0) >= 24 and (y1 - y0) >= 24:
            patch_rgb = cv2.cvtColor(sheet_bgr[y0:y1, x0:x1], cv2.COLOR_BGR2RGB)
            pm = spec_mask[y0:y1, x0:x1] if (spec_mask is not None and spec_mask.shape[:2] == (sh, sw)) else None
            ax_gate = VestitureResolutionGate(
                min_px_per_mm=gate.min_px_per_mm, target_px_per_mm=gate.target_px_per_mm,
                min_sheet_acuity=gate.min_sheet_acuity, interior_erode_mm=0.5, midrib_exclude_mm=0.0,
                min_interior_px=250, require_calibrated_mm=gate.require_calibrated_mm,
            )
            vt = extract_leaf_vestiture_texture(patch_rgb, pm, paper_lab=None, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm, sheet_acuity=sheet_acuity, gate=ax_gate)
            out["axil_wool_gabor_aniso"] = vt["vest_gabor_aniso"]
            out["axil_wool_glcm_contrast"] = vt["vest_glcm_contrast"]

    # 3. Corymb spatial architecture from Flower/Capitulum centroids
    if len(flower_boxes_yxyx) >= 2:
        pts = np.array(
            [[0.5 * (float(b[1]) + float(b[3])), 0.5 * (float(b[0]) + float(b[2]))] for b in flower_boxes_yxyx],
            dtype=np.float64,
        )
        x_span = float(np.max(pts[:, 0]) - np.min(pts[:, 0]))
        y_iqr = float(np.percentile(pts[:, 1], 75) - np.percentile(pts[:, 1], 25))
        hull_span_px = float(np.hypot(x_span, float(np.max(pts[:, 1]) - np.min(pts[:, 1]))))
        if x_span > 5.0:
            out["corymb_flatness_ratio"] = round(y_iqr / x_span, 4)
        if cal_ok:
            out["corymb_span_mm"] = round(hull_span_px / ppm, 3)
            # Mean nearest-neighbor peduncle spacing across heads in mm
            dmat = np.hypot(pts[:, 0:1] - pts[:, 0:1].T, pts[:, 1:2] - pts[:, 1:2].T)
            np.fill_diagonal(dmat, np.inf)
            nn_px = np.min(dmat, axis=1)
            fin_nn = nn_px[np.isfinite(nn_px)]
            if fin_nn.size > 0:
                out["corymb_peduncle_spacing_mm"] = round(float(np.median(fin_nn)) / ppm, 3)
    return out


def attach_leaf_tier2_attrs(
    inst: Any, pmask_u8: np.ndarray, img_bgr: np.ndarray, sheet_h: int, sheet_w: int,
    paper_lab: Optional[Tuple[float, float, float]], pixels_per_mm: Optional[float], is_calibrated_mm: bool,
    sheet_acuity: Optional[float] = None,
) -> None:
    """Attach Tier 2 sinus/lobe geometry and resolution-gated native-sheet vestiture attributes to a DetectedInstance."""
    sl_tr = extract_leaf_sinus_and_lobe_traits(pmask_u8, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm)
    for sk, sv in sl_tr.items():
        setattr(inst, sk, sv)
    ox, oy = getattr(inst, "mask_origin", (int(inst.bbox[1]), int(inst.bbox[0])))
    mh, mw = inst.mask.shape[:2] if isinstance(inst.mask, np.ndarray) else (0, 0)
    x0, y0, x1, y1 = max(0, int(ox)), max(0, int(oy)), min(sheet_w, int(ox) + mw), min(sheet_h, int(oy) + mh)
    l_crop = img_bgr[y0:y1, x0:x1] if (x1 > x0 and y1 > y0) else None
    m_aligned = inst.mask[(y0 - int(oy)) : (y1 - int(oy)), (x0 - int(ox)) : (x1 - int(ox))] if (l_crop is not None and mh > 0 and mw > 0) else None
    v_tex = extract_leaf_vestiture_texture(
        cv2.cvtColor(l_crop, cv2.COLOR_BGR2RGB) if (l_crop is not None and l_crop.size > 0) else None,
        m_aligned, paper_lab=paper_lab, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm,
        sheet_acuity=sheet_acuity, keypoints_31=getattr(inst, "keypoints_31", None), patch_origin_xy=(x0, y0),
    )
    for vk, vv in v_tex.items():
        setattr(inst, vk, vv)


def attach_ramet_tier2_organs(
    sheet_parcel: Dict[str, Any], cap_boxes: Sequence[Tuple[int, int, int, int]], crown_pt: Any, n_shoots: int,
    pixels_per_mm: Optional[float], is_calibrated_mm: bool, img_bgr: np.ndarray, spec_mask: Optional[np.ndarray],
    p_sub_mut: Dict[str, Any], r_sub: Dict[str, Any], ph_sub: Dict[str, Any], sheet_acuity: Optional[float] = None,
) -> None:
    """Populate Tier 2 root habit, resolution-gated stem-axil wool, corymb geometry, ray-corona, and phyllary melanism on a ramet."""
    sh, sw = img_bgr.shape[:2]
    rh = extract_root_habit_and_corymb_geometry(sheet_parcel["root_detections"], cap_boxes, crown_pt, pixels_per_mm, is_calibrated_mm, sheet_bgr=img_bgr, spec_mask=spec_mask, n_rosette_shoots=max(1, int(n_shoots)), sheet_acuity=sheet_acuity)
    for rk in ("root_spread_ar", "stolon_bridge_score", "root_crown_width_mm", "root_branching_density", "axil_wool_gabor_aniso", "axil_wool_glcm_contrast"):
        p_sub_mut[rk] = rh[rk]
    for ck in ("corymb_span_mm", "corymb_flatness_ratio", "corymb_peduncle_spacing_mm"):
        r_sub[ck] = rh[ck]; ph_sub[ck] = rh[ck]
    rc_list = [extract_capitulum_ray_and_phyllary_metrics(img_bgr[max(0, int(b[0])) : min(sh, int(b[2])), max(0, int(b[1])) : min(sw, int(b[3]))], pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm, sheet_acuity=sheet_acuity) for b in list(cap_boxes)[:8]]
    for mk in ("ray_corona_protrusion", "ray_fourier_power", "phyllary_tip_melanism_l", "phyllary_tip_melanism_a", "phyllary_glcm_contrast"):
        vals_m = [d[mk] for d in rc_list if np.isfinite(d[mk])]
        med_m = round(float(np.median(vals_m)), 4) if vals_m else np.nan
        r_sub[mk] = med_m; ph_sub[mk] = med_m


def tier2_leaf_record_fields(inst: Any, lz_info: Dict[str, Any]) -> Dict[str, Any]:
    """Serialize Tier 2 leaf attributes into the Step 02 extracted_leaves record dictionary."""
    acs = lz_info.get("auriculate_clasping_score")
    out: Dict[str, Any] = {
        "ect_qc_pass": bool(getattr(inst, "ect_qc_pass", True)),
        "work_scale": round(float(getattr(inst, "work_scale", 1.0) or 1.0), 6),
        "auriculate_clasping_score": round(float(acs), 4) if (acs is not None and np.isfinite(acs)) else np.nan,
        "sinus_indentation_ratio": getattr(inst, "sinus_indentation_ratio", np.nan),
        "lateral_lobe_count": getattr(inst, "lateral_lobe_count", None),
        "tooth_freq_per_cm": getattr(inst, "tooth_freq_per_cm", np.nan),
    }
    for vk in ("vest_gabor_aniso", "vest_gabor_fine", "vest_glcm_dissim", "vest_glcm_contrast", "vest_glcm_homog", "vest_lbp3_entropy", "vest_lap_hf_energy", "vest_chroma_med", "vest_white_wool_frac", "vest_wool_whiteness_idx"):
        out[vk] = getattr(inst, vk, np.nan)
    return out


__all__ = (
    "estimate_sheet_border_paper_lab", "extract_leaf_vestiture_texture", "extract_leaf_sinus_and_lobe_traits",
    "extract_capitulum_ray_and_phyllary_metrics", "extract_root_habit_and_corymb_geometry",
    "attach_leaf_tier2_attrs", "attach_ramet_tier2_organs", "tier2_leaf_record_fields",
)
