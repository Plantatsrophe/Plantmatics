#!/usr/bin/env python3
"""
Shared architecture, coordinate/letterbox transforms, and 2D DSNT soft-argmax
heatmap decoder for Packera Floral Model B (5-point involucre cup + optional
ray-tip landmark pose model).
"""

from __future__ import annotations

import math
from typing import Dict, Optional, Tuple

import cv2
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torchvision import models

LANDMARK_IDS: Tuple[str, ...] = (
    "receptacle_base",
    "involucre_left_rim",
    "involucre_right_rim",
    "phyllary_tip_center",
    "ray_tip",
)
IMAGENET_MEAN = np.asarray([0.485, 0.456, 0.406], dtype=np.float32).reshape(3, 1, 1)
IMAGENET_STD = np.asarray([0.229, 0.224, 0.225], dtype=np.float32).reshape(3, 1, 1)


def letterbox_crop_and_points(
    bgr: np.ndarray,
    pts_xyv: Optional[np.ndarray],
    size: int = 256,
) -> Tuple[np.ndarray, Optional[np.ndarray], Tuple[float, int, int]]:
    """Letterbox BGR crop to size x size RGB using border median fill; map (5,3) xyv into [0, size]."""
    rgb = cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)
    h, w = rgb.shape[:2]
    sc = float(size) / float(max(h, w, 1))
    nh, nw = max(1, int(round(h * sc))), max(1, int(round(w * sc)))
    res = cv2.resize(rgb, (nw, nh), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    borders = np.concatenate([res[0, :], res[-1, :], res[:, 0], res[:, -1]], axis=0)
    fill = np.median(borders, axis=0).astype(np.uint8)
    out = np.empty((size, size, 3), dtype=np.uint8)
    out[:, :] = fill
    y0, x0 = (size - nh) // 2, (size - nw) // 2
    out[y0 : y0 + nh, x0 : x0 + nw] = res

    if pts_xyv is None:
        return out, None, (sc, x0, y0)
    mapped = pts_xyv.astype(np.float32).copy()
    vis = mapped[:, 2] > 0.5
    mapped[vis, 0] = mapped[vis, 0] * sc + float(x0)
    mapped[vis, 1] = mapped[vis, 1] * sc + float(y0)
    return out, mapped, (sc, x0, y0)


def unmap_points_from_letterbox(
    pts_norm_xy: np.ndarray,
    size: int,
    sc: float,
    x0: int,
    y0: int,
) -> np.ndarray:
    """Invert normalized [0,1] square predictions back to native crop pixel coordinates."""
    px = pts_norm_xy.astype(np.float32).copy() * float(size)
    px[:, 0] = (px[:, 0] - float(x0)) / max(sc, 1e-6)
    px[:, 1] = (px[:, 1] - float(y0)) / max(sc, 1e-6)
    return px


def rgb_to_norm_chw(rgb_u8: np.ndarray) -> np.ndarray:
    arr = rgb_u8.astype(np.float32).transpose(2, 0, 1) * (1.0 / 255.0)
    return (arr - IMAGENET_MEAN) / IMAGENET_STD


def canonicalize_involucre_chirality(pts_xyv: np.ndarray) -> np.ndarray:
    """
    Guarantee left_rim[1] lies on the anatomical-left side of the receptacle_base[0] ->
    phyllary_tip_center[3] axis (signed cross product <= 0 in image coords with +y down).
    Eliminates human left/right rim swaps on nodding or upside-down heads.
    """
    pts = pts_xyv.astype(np.float32).copy()
    if pts.shape[0] < 4 or (pts[:4, 2] <= 0.5).any():
        return pts
    bx, by = float(pts[0, 0]), float(pts[0, 1])
    lx, ly = float(pts[1, 0]), float(pts[1, 1])
    tx, ty = float(pts[3, 0]), float(pts[3, 1])
    cross = (tx - bx) * (ly - by) - (ty - by) * (lx - bx)
    if cross > 0.0:
        pts[[1, 2]] = pts[[2, 1]]
    return pts


def extract_canonical_involucre_phyllary_traits(
    crop_bgr: np.ndarray,
    pts_xy: np.ndarray,
    pixels_per_mm: Optional[float],
    warp_w: int = 48,
    warp_h: int = 64,
    return_patch: bool = False,
) -> Tuple[Dict[str, float], Optional[np.ndarray]]:
    """
    Warp the involucre quad defined by Model B's 4 core landmarks into a canonical
    upright rectangle (top = phyllary tips, bottom = receptacle base) and compute
    internally self-calibrated CIELAB tip melanism, basal wool contrast, and
    experimental mid-involucre vertical ridge frequency.
    """
    nan_out: Dict[str, float] = {
        "phyllary_tip_melanism_l": float("nan"),
        "phyllary_tip_melanism_a": float("nan"),
        "involucre_base_wool_l": float("nan"),
        "involucre_base_wool_c": float("nan"),
        "phyllary_apex_acuteness": float("nan"),
        "phyllary_ridge_freq_per_mm": float("nan"),
    }
    if crop_bgr is None or crop_bgr.size == 0 or pts_xy.shape[0] < 4:
        return nan_out, None
    ch, cw = crop_bgr.shape[:2]
    p_base, p_left, p_right, p_tip = pts_xy[0], pts_xy[1], pts_xy[2], pts_xy[3]
    # Enforce canonical left/right ordering before warping
    cross = (p_tip[0] - p_base[0]) * (p_left[1] - p_base[1]) - (p_tip[1] - p_base[1]) * (p_left[0] - p_base[0])
    if cross > 0.0:
        p_left, p_right = p_right, p_left

    h_px = float(np.hypot(p_tip[0] - p_base[0], p_tip[1] - p_base[1]))
    w_px = float(np.hypot(p_right[0] - p_left[0], p_right[1] - p_left[1]))
    if h_px < 12.0 or w_px < 10.0:
        return nan_out, None

    # Build anatomical trapezoid [top_left, top_right, bot_right, bot_left]
    # Top corners extend cleanly +8% past phyllary tip center so obtuse vs acuminate apices stay unclipped.
    rim_mid = 0.5 * (p_left + p_right)
    tip_shift = p_tip - rim_mid
    axis_vec = p_tip - p_base
    axis_u = axis_vec / max(h_px, 1e-6)
    proj_shift = float(np.clip(np.dot(tip_shift, axis_u), -0.25 * h_px, 0.35 * h_px)) * axis_u
    apex_pad = 0.08 * h_px * axis_u
    tl = p_left + proj_shift + apex_pad
    tr = p_right + proj_shift + apex_pad
    half_rim = 0.5 * (p_right - p_left)
    bl = p_base - 0.70 * half_rim
    br = p_base + 0.70 * half_rim
    src_quad = np.asarray([tl, tr, br, bl], dtype=np.float32)
    if (
        (src_quad[:, 0] < -0.25 * cw).any() or (src_quad[:, 0] > 1.25 * cw).any()
        or (src_quad[:, 1] < -0.25 * ch).any() or (src_quad[:, 1] > 1.25 * ch).any()
    ):
        return nan_out, None

    dst_quad = np.asarray([[0, 0], [warp_w - 1, 0], [warp_w - 1, warp_h - 1], [0, warp_h - 1]], dtype=np.float32)
    M = cv2.getPerspectiveTransform(src_quad, dst_quad)
    patch_bgr = cv2.warpPerspective(crop_bgr, M, (warp_w, warp_h), flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_REFLECT_101)
    lab = cv2.cvtColor(patch_bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
    # Standard CIE L* in [0, 100], a* and b* centered at 0
    L = lab[:, :, 0] * (100.0 / 255.0)
    a = lab[:, :, 1] - 128.0
    b = lab[:, :, 2] - 128.0
    C = np.hypot(a, b)

    # Inset 14% horizontally from left/right rims to exclude background mounting paper
    x0, x1 = max(2, int(round(0.14 * warp_w))), min(warp_w - 2, int(round(0.86 * warp_w)))
    tip_L, tip_a = L[5:21, x0:x1], a[5:21, x0:x1]
    mid_L, mid_a, mid_C = L[24:45, x0:x1], a[24:45, x0:x1], C[24:45, x0:x1]
    base_L, base_C = L[47:61, x0:x1], C[47:61, x0:x1]

    tip_mel_l = float(np.median(mid_L) - np.percentile(tip_L, 25.0))
    tip_mel_a = float(np.percentile(tip_a, 75.0) - np.median(mid_a))
    base_wool_l = float(np.median(base_L) - np.median(mid_L))
    base_wool_c = float(np.median(mid_C) - np.median(base_C))

    # Experimental zero-label phyllary apex acuteness proxy (0=blunt/obtuse flat rim, 1=steep acuminate V-tips):
    # Compares steep oblique apex-boundary gradient energy (|tangent| 42..78 deg) vs flat/shallow rim edges (<=35 deg)
    # on the upper apex band (rows 2..20) in Lab luminance + chroma contrast space.
    gx_l = cv2.Sobel(L, cv2.CV_32F, 1, 0, ksize=3)
    gy_l = cv2.Sobel(L, cv2.CV_32F, 0, 1, ksize=3)
    gx_b = cv2.Sobel(b, cv2.CV_32F, 1, 0, ksize=3)
    gy_b = cv2.Sobel(b, cv2.CV_32F, 0, 1, ksize=3)
    # Combine luminance & yellow-blue (phyllary green vs yellow floret) gradient tensors
    gx_u = gx_l[2:20, x0:x1]
    gy_u = gy_l[2:20, x0:x1]
    mag_l = np.hypot(gx_u, gy_u)
    mag_b = np.hypot(gx_b[2:20, x0:x1], gy_b[2:20, x0:x1])
    use_b = mag_b > mag_l
    gx_e = np.where(use_b, gx_b[2:20, x0:x1], gx_u)
    gy_e = np.where(use_b, gy_b[2:20, x0:x1], gy_u)
    mag_e = np.hypot(gx_e, gy_e)
    # Edge tangent angle relative to horizontal: horizontal rim has |gx| << |gy| (small tan_ang);
    # steep acuminate V-sides have |gx| >= |gy| (large tan_ang in 45..80 deg).
    tan_deg = np.degrees(np.arctan2(np.abs(gx_e), np.abs(gy_e) + 1e-5))
    strong = mag_e >= max(float(np.percentile(mag_e, 75.0)), 6.0)
    if np.count_nonzero(strong) >= 12:
        w_s = mag_e[strong]
        ang_s = tan_deg[strong]
        e_acute = float(np.sum(w_s[(ang_s >= 42.0) & (ang_s <= 80.0)]))
        e_obtuse = float(np.sum(w_s[ang_s <= 35.0]))
        apex_acute = e_acute / max(e_acute + e_obtuse, 1e-5)
    else:
        apex_acute = float("nan")

    # Experimental zero-label vertical phyllary ridge frequency across mid-involucre
    ridge_freq = float("nan")
    if pixels_per_mm is not None and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0.0:
        w_mm = w_px / float(pixels_per_mm)
        if w_mm > 0.8:
            mid_prof = np.mean(L[24:45, x0:x1], axis=0)
            mid_prof = mid_prof - cv2.GaussianBlur(mid_prof.reshape(1, -1).astype(np.float32), (1, 9), 0).ravel()
            dx = np.diff(mid_prof)
            sd = max(float(np.std(mid_prof)), 0.5)
            peaks = int(np.sum((dx[:-1] > 0) & (dx[1:] <= 0) & (mid_prof[1:-1] > 0.35 * sd)))
            eff_w_mm = w_mm * float(x1 - x0) / float(warp_w)
            ridge_freq = float(peaks) / max(eff_w_mm, 0.5)

    out = {
        "phyllary_tip_melanism_l": round(tip_mel_l, 4),
        "phyllary_tip_melanism_a": round(tip_mel_a, 4),
        "involucre_base_wool_l": round(base_wool_l, 4),
        "involucre_base_wool_c": round(base_wool_c, 4),
        "phyllary_apex_acuteness": round(apex_acute, 4) if math.isfinite(apex_acute) else float("nan"),
        "phyllary_ridge_freq_per_mm": round(ridge_freq, 4) if math.isfinite(ridge_freq) else float("nan"),
    }
    patch_rgb = cv2.cvtColor(patch_bgr, cv2.COLOR_BGR2RGB) if return_patch else None
    return out, patch_rgb


def compute_floral_geometry_mm(
    pts_xy: np.ndarray,
    has_ray: bool,
    pixels_per_mm: Optional[float],
) -> Dict[str, float]:
    """Compute physical involucre_height_mm, involucre_width_mm, AR_inv, and ray_length_mm from 5 landmarks."""
    p_base, p_left, p_right, p_tip, p_ray = pts_xy[0], pts_xy[1], pts_xy[2], pts_xy[3], pts_xy[4]
    h_px = float(np.hypot(p_tip[0] - p_base[0], p_tip[1] - p_base[1]))
    w_px = float(np.hypot(p_right[0] - p_left[0], p_right[1] - p_left[1]))
    r_px = float(np.hypot(p_ray[0] - p_tip[0], p_ray[1] - p_tip[1])) if has_ray else float("nan")
    ar = (h_px / w_px) if (w_px > 1.0) else float("nan")
    if pixels_per_mm is not None and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0.0:
        ppm = float(pixels_per_mm)
        h_mm = h_px / ppm
        w_mm = w_px / ppm
        r_mm = (r_px / ppm) if has_ray else float("nan")
    else:
        h_mm = w_mm = r_mm = float("nan")
    return {
        "involucre_height_px": h_px,
        "involucre_width_px": w_px,
        "involucre_height_mm": h_mm,
        "involucre_width_mm": w_mm,
        "AR_inv": ar,
        "ray_length_mm": r_mm,
    }


class _UpBlock(nn.Module):
    def __init__(self, in_ch: int, skip_ch: int, out_ch: int) -> None:
        super().__init__()
        self.conv = nn.Sequential(
            nn.Conv2d(in_ch + skip_ch, out_ch, kernel_size=3, padding=1, bias=False),
            nn.GroupNorm(8, out_ch),
            nn.GELU(),
            nn.Conv2d(out_ch, out_ch, kernel_size=3, padding=1, bias=False),
            nn.GroupNorm(8, out_ch),
            nn.GELU(),
        )

    def forward(self, x: torch.Tensor, skip: torch.Tensor) -> torch.Tensor:
        x = F.interpolate(x, size=skip.shape[-2:], mode="bilinear", align_corners=False)
        return self.conv(torch.cat([x, skip], dim=1))


class ConvNeXtFloralPoseNet(nn.Module):
    """
    ConvNeXt-Small FPN/UNet 64x64 heatmap + DSNT soft-argmax 5-keypoint localizer
    with a dedicated binary ray_present classifier head.
    """

    def __init__(self, num_kpts: int = 5, pretrained: bool = True) -> None:
        super().__init__()
        self.num_kpts = num_kpts
        weights = models.ConvNeXt_Small_Weights.IMAGENET1K_V1 if pretrained else None
        base = models.convnext_small(weights=weights)
        # ConvNeXt features stages:
        # [0..1] stride 4 (96 ch, 64x64 for 256px input)
        # [2..3] stride 8 (192 ch, 32x32)
        # [4..5] stride 16 (384 ch, 16x16)
        # [6..7] stride 32 (768 ch, 8x8)
        self.s1 = nn.Sequential(base.features[0], base.features[1])
        self.s2 = nn.Sequential(base.features[2], base.features[3])
        self.s3 = nn.Sequential(base.features[4], base.features[5])
        self.s4 = nn.Sequential(base.features[6], base.features[7])

        self.up3 = _UpBlock(768, 384, 256)
        self.up2 = _UpBlock(256, 192, 128)
        self.up1 = _UpBlock(128, 96, 96)
        self.hm_head = nn.Conv2d(96, num_kpts, kernel_size=1)

        self.ray_head = nn.Sequential(
            nn.AdaptiveAvgPool2d(1),
            nn.Flatten(1),
            nn.LayerNorm(768),
            nn.Dropout(p=0.30),
            nn.Linear(768, 128),
            nn.GELU(),
            nn.Linear(128, 1),
        )

    def backbone_parameters(self):
        return list(self.s1.parameters()) + list(self.s2.parameters()) + list(self.s3.parameters()) + list(self.s4.parameters())

    def head_parameters(self):
        return (
            list(self.up3.parameters())
            + list(self.up2.parameters())
            + list(self.up1.parameters())
            + list(self.hm_head.parameters())
            + list(self.ray_head.parameters())
        )

    def set_backbone_trainable(self, trainable: bool) -> None:
        for p in self.backbone_parameters():
            p.requires_grad = trainable

    @staticmethod
    def soft_argmax_2d(hm_logits: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """Convert (B, K, H, W) heatmap logits to spatial probabilities and normalized [0,1] (B, K, 2) xy."""
        B, K, H, W = hm_logits.shape
        probs = torch.softmax(hm_logits.view(B, K, -1), dim=-1).view(B, K, H, W)
        xs = torch.linspace(0.5 / W, 1.0 - 0.5 / W, W, device=hm_logits.device, dtype=probs.dtype)
        ys = torch.linspace(0.5 / H, 1.0 - 0.5 / H, H, device=hm_logits.device, dtype=probs.dtype)
        ex = (probs.sum(dim=2) * xs.view(1, 1, W)).sum(dim=-1)
        ey = (probs.sum(dim=3) * ys.view(1, 1, H)).sum(dim=-1)
        return probs, torch.stack([ex, ey], dim=-1)

    def forward(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        f1 = self.s1(x)
        f2 = self.s2(f1)
        f3 = self.s3(f2)
        f4 = self.s4(f3)
        d3 = self.up3(f4, f3)
        d2 = self.up2(d3, f2)
        d1 = self.up1(d2, f1)
        hm_logits = self.hm_head(d1)
        probs, coords_xy = self.soft_argmax_2d(hm_logits)
        ray_logit = self.ray_head(f4).squeeze(-1)
        return coords_xy, probs, ray_logit


def _heatmap_peak_concentration(probs: torch.Tensor, radius: int = 2) -> np.ndarray:
    """Measure unimodal sharpness: probability mass in a (2r+1)x(2r+1) box around peak argmax (B, K)."""
    B, K, H, W = probs.shape
    flat_idx = probs.view(B, K, -1).argmax(dim=-1)
    py = (flat_idx // W).clamp(0, H - 1)
    px = (flat_idx % W).clamp(0, W - 1)
    # Fast vectorized local sum via avg_pool2d * area
    ks = 2 * radius + 1
    win_sum = F.avg_pool2d(probs, kernel_size=ks, stride=1, padding=radius) * float(ks * ks)
    b_idx = torch.arange(B, device=probs.device).view(B, 1).expand(B, K)
    k_idx = torch.arange(K, device=probs.device).view(1, K).expand(B, K)
    return win_sum[b_idx, k_idx, py, px].float().cpu().numpy()


def predict_pose_tta4_with_conf(
    model: ConvNeXtFloralPoseNet,
    x: torch.Tensor,
    device: torch.device,
    n_tta: int = 4,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    2x or 4x geometric TTA returning normalized [0,1] (B, 5, 2) coordinates,
    (B,) ray_present probabilities, and (B, 5) heatmap peak concentration scores.
    """
    B = x.shape[0]
    coords_acc = np.zeros((B, 5, 2), dtype=np.float32)
    ray_acc = np.zeros((B,), dtype=np.float32)
    conf_acc = np.zeros((B, 5), dtype=np.float32)
    n_views = 2 if n_tta <= 2 else 4
    with torch.inference_mode(), torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
        # 1) Original
        c0, p0, rl0 = model(x)
        coords_acc += c0.float().cpu().numpy()
        ray_acc += torch.sigmoid(rl0).float().cpu().numpy()
        conf_acc += _heatmap_peak_concentration(p0)

        # 2) Horizontal flip (x -> 1 - x, swap left_rim[1] <-> right_rim[2])
        c1, p1, rl1 = model(torch.flip(x, dims=[3]))
        c1n = c1.float().cpu().numpy()
        c1n[:, :, 0] = 1.0 - c1n[:, :, 0]
        c1n[:, [1, 2], :] = c1n[:, [2, 1], :]
        coords_acc += c1n
        ray_acc += torch.sigmoid(rl1).float().cpu().numpy()
        cf1 = _heatmap_peak_concentration(p1)
        cf1[:, [1, 2]] = cf1[:, [2, 1]]
        conf_acc += cf1

        if n_views == 4:
            # 3) Vertical flip (y -> 1 - y, swap left_rim[1] <-> right_rim[2])
            c2, p2, rl2 = model(torch.flip(x, dims=[2]))
            c2n = c2.float().cpu().numpy()
            c2n[:, :, 1] = 1.0 - c2n[:, :, 1]
            c2n[:, [1, 2], :] = c2n[:, [2, 1], :]
            coords_acc += c2n
            ray_acc += torch.sigmoid(rl2).float().cpu().numpy()
            cf2 = _heatmap_peak_concentration(p2)
            cf2[:, [1, 2]] = cf2[:, [2, 1]]
            conf_acc += cf2

            # 4) 180-degree rotation (x -> 1 - x, y -> 1 - y; proper rotation preserves chirality!)
            c3, p3, rl3 = model(torch.rot90(x, k=2, dims=[2, 3]))
            c3n = c3.float().cpu().numpy()
            c3n[:, :, 0] = 1.0 - c3n[:, :, 0]
            c3n[:, :, 1] = 1.0 - c3n[:, :, 1]
            coords_acc += c3n
            ray_acc += torch.sigmoid(rl3).float().cpu().numpy()
            conf_acc += _heatmap_peak_concentration(p3)

    return coords_acc / float(n_views), ray_acc / float(n_views), conf_acc / float(n_views)


def predict_pose_tta4(
    model: ConvNeXtFloralPoseNet,
    x: torch.Tensor,
    device: torch.device,
) -> Tuple[np.ndarray, np.ndarray]:
    """4x geometric TTA returning normalized [0,1] (B, 5, 2) coords and (B,) ray_present probs."""
    coords, ray_p, _ = predict_pose_tta4_with_conf(model, x, device, n_tta=4)
    return coords, ray_p
