#!/usr/bin/env python3
"""
Dual-Stream Scanner-Invariant Architecture for Priority 3 Model D
(`packera_vestiture_model_d_arch.py`).

Shared visual backbone (`convnext_tiny`, `convnext_small`, or `resnet50`)
processes TWO aligned inputs per specimen organ:
  1. `full` (`224x224`): full leaf crop (or 5.0x5.0 cm basal collar crop)
     capturing overall patchy floccose distribution, folding, and obscuration.
  2. `macro` (`224x224`): native-resolution interior lamina patch (or 2.2x2.2 cm
     petiole-axil collar center) capturing fine arachnoid threads, trichome
     felting, and raised abaxial vs. impressed adaxial venation.

Tasks:
  - `leaf`: 4-class surface/usability (`adaxial`, `abaxial`, `both_folded`, `unusable`)
            + 3-threshold CORAL ordinal vestiture (`>=1`, `>=2`, `>=3` -> `E[V] in [0, 3]`).
  - `axil`: binary usability (`unusable` vs usable)
            + 2-threshold CORAL ordinal axil wool (`>=1`, `>=2` -> `E[A] in [0, 2]`).
"""

from __future__ import annotations

import math
import random
from typing import Dict, Optional, Sequence, Tuple

import cv2
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torchvision.models import (
    ConvNeXt_Small_Weights,
    ConvNeXt_Tiny_Weights,
    ResNet50_Weights,
    convnext_small,
    convnext_tiny,
    resnet50,
)

IMAGENET_MEAN = np.array([0.485, 0.456, 0.406], dtype=np.float32).reshape(3, 1, 1)
IMAGENET_STD = np.array([0.229, 0.224, 0.225], dtype=np.float32).reshape(3, 1, 1)
CROP_SZ = 224

LEAF_SURFACES: Tuple[str, ...] = ("adaxial", "abaxial", "both_folded", "unusable")
AXIL_CLASSES: Tuple[str, ...] = ("glabrous_axil", "sparse_axil_wool", "dense_woolly_tufts", "unusable")


def extract_dual_stream_rgb(
    crop_bgr: np.ndarray,
    *,
    task_type: str = "leaf_lamina",
    rel_target_box: Optional[Sequence[float]] = None,
    pixels_per_mm: Optional[float] = None,
    jitter: bool = False,
    rng: Optional[random.Random] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build aligned `(full_224_rgb, macro_224_rgb)` from a raw unannotated crop."""
    ch, cw = crop_bgr.shape[:2]
    # Full view: slight random scale/crop jitter during training
    fx1, fy1, fx2, fy2 = 0, 0, cw, ch
    if jitter and rng is not None and min(ch, cw) >= 96:
        jx = int(round(cw * rng.uniform(0.0, 0.08)))
        jy = int(round(ch * rng.uniform(0.0, 0.08)))
        fx1, fy1 = rng.randint(0, jx), rng.randint(0, jy)
        fx2, fy2 = cw - rng.randint(0, jx), ch - rng.randint(0, jy)
        if (fx2 - fx1) < 48 or (fy2 - fy1) < 48:
            fx1, fy1, fx2, fy2 = 0, 0, cw, ch
    full_bgr = crop_bgr[fy1:fy2, fx1:fx2]

    # Macro native-resolution interior view
    if rel_target_box is not None and len(rel_target_box) == 4:
        tx1 = float(np.clip(rel_target_box[0], 0.0, 1.0)) * cw
        ty1 = float(np.clip(rel_target_box[1], 0.0, 1.0)) * ch
        tx2 = float(np.clip(rel_target_box[2], 0.0, 1.0)) * cw
        ty2 = float(np.clip(rel_target_box[3], 0.0, 1.0)) * ch
        cx, cy = 0.5 * (tx1 + tx2), 0.5 * (ty1 + ty2)
        tw, th = max(32.0, tx2 - tx1), max(32.0, ty2 - ty1)
    else:
        cx, cy = 0.5 * cw, 0.5 * ch
        tw, th = 0.72 * cw, 0.72 * ch

    if task_type == "leaf_lamina":
        if pixels_per_mm is not None and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 2.0:
            # ~14 mm physical interior patch, bounded to leaf interior
            half = float(np.clip(7.0 * float(pixels_per_mm), 64.0, max(64.0, 0.45 * min(tw, th))))
        else:
            half = float(np.clip(0.38 * min(tw, th), 64.0, 224.0))
    else:
        # Center ~2.25 x 2.25 cm axil collar inside 5.0 x 5.0 cm crop
        half = float(np.clip(0.24 * min(cw, ch), 72.0, 260.0))

    if jitter and rng is not None:
        cx += rng.uniform(-0.14, 0.14) * half
        cy += rng.uniform(-0.14, 0.14) * half
        half *= rng.uniform(0.85, 1.18)

    mx1 = int(round(np.clip(cx - half, 0.0, max(0.0, cw - 32.0))))
    my1 = int(round(np.clip(cy - half, 0.0, max(0.0, ch - 32.0))))
    mx2 = int(round(np.clip(cx + half, min(cw, mx1 + 32.0), cw)))
    my2 = int(round(np.clip(cy + half, min(ch, my1 + 32.0), ch)))
    macro_bgr = crop_bgr[my1:my2, mx1:mx2]
    if macro_bgr.size == 0:
        macro_bgr = full_bgr

    def _to_224(sub: np.ndarray) -> np.ndarray:
        interp = cv2.INTER_AREA if max(sub.shape[:2]) > CROP_SZ else cv2.INTER_LINEAR
        return cv2.cvtColor(cv2.resize(sub, (CROP_SZ, CROP_SZ), interpolation=interp), cv2.COLOR_BGR2RGB)

    return _to_224(full_bgr), _to_224(macro_bgr)


def apply_scanner_invariant_aug(
    full_rgb: np.ndarray,
    macro_rgb: np.ndarray,
    rng: random.Random,
) -> Tuple[np.ndarray, np.ndarray]:
    """Synchronized photometric, exposure (+-18 L*), white-balance, DPI-downsample, and dihedral aug."""
    # 1. Exact dihedral invariance (all 8 symmetries)
    k_rot = rng.randint(0, 3)
    hflip = rng.random() < 0.5
    vflip = rng.random() < 0.5

    def _geo(im: np.ndarray) -> np.ndarray:
        out = np.rot90(im, k_rot) if k_rot else im
        if hflip:
            out = out[:, ::-1, :]
        if vflip:
            out = out[::-1, :, :]
        return out.copy()

    f_im, m_im = _geo(full_rgb), _geo(macro_rgb)

    # 2. Scanner exposure, contrast, gamma, & paper white-balance shift (destroys institution bias!)
    gain = rng.uniform(0.80, 1.22)
    bias = rng.uniform(-22.0, 22.0)
    gamma = rng.uniform(0.78, 1.28)
    ch_wb = np.array([rng.uniform(0.90, 1.10), rng.uniform(0.94, 1.06), rng.uniform(0.88, 1.12)], dtype=np.float32)

    # 3. Simulated lower-DPI scan (0.55x..0.85x downsample-upsample) for Gate 3 DPI invariance
    do_dpi = rng.random() < 0.45
    dpi_scale = rng.uniform(0.55, 0.85) if do_dpi else 1.0
    do_blur = rng.random() < 0.25

    def _photo(im: np.ndarray) -> np.ndarray:
        x = im.astype(np.float32)
        if do_dpi:
            ns = max(64, int(round(CROP_SZ * dpi_scale)))
            x = cv2.resize(cv2.resize(x, (ns, ns), interpolation=cv2.INTER_AREA), (CROP_SZ, CROP_SZ), interpolation=cv2.INTER_LINEAR)
        if do_blur:
            x = cv2.GaussianBlur(x, (3, 3), sigmaX=0.65)
        x = np.clip(x * gain + bias, 0.0, 255.0)
        x = ((x / 255.0) ** gamma) * 255.0
        x = x * ch_wb[None, None, :]
        return np.clip(x, 0.0, 255.0).astype(np.uint8)

    return _photo(f_im), _photo(m_im)


def rgb_to_tensor_np(rgb: np.ndarray) -> np.ndarray:
    return ((rgb.astype(np.float32).transpose(2, 0, 1) / 255.0) - IMAGENET_MEAN) / IMAGENET_STD


class DualStreamVestitureNet(nn.Module):
    """Shared-backbone Dual-Stream (`full` + `macro`) classifier with CORAL ordinal vestiture head."""

    def __init__(
        self,
        backbone: str = "convnext_tiny",
        task: str = "leaf",
        pretrained: bool = True,
        dropout: float = 0.30,
    ) -> None:
        super().__init__()
        self.backbone_name = backbone
        self.task = task
        if backbone == "convnext_tiny":
            m = convnext_tiny(weights=ConvNeXt_Tiny_Weights.DEFAULT if pretrained else None)
            self.encoder = m.features
            self.pool = nn.AdaptiveAvgPool2d(1)
            self.norm = nn.LayerNorm(768)
            dim = 768
        elif backbone == "convnext_small":
            m = convnext_small(weights=ConvNeXt_Small_Weights.DEFAULT if pretrained else None)
            self.encoder = m.features
            self.pool = nn.AdaptiveAvgPool2d(1)
            self.norm = nn.LayerNorm(768)
            dim = 768
        elif backbone == "resnet50":
            m = resnet50(weights=ResNet50_Weights.DEFAULT if pretrained else None)
            self.encoder = nn.Sequential(*list(m.children())[:-2])
            self.pool = nn.AdaptiveAvgPool2d(1)
            self.norm = nn.LayerNorm(2048)
            dim = 2048
        else:
            raise ValueError(f"Unsupported backbone: {backbone}")

        fused = dim * 3
        self.proj = nn.Sequential(
            nn.Linear(fused, 384),
            nn.LayerNorm(384),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        # Leaf outputs: [4 surface logits | 3 CORAL vestiture logits] -> 7 logits
        # Axil outputs: [1 unusable logit | 2 CORAL axil-wool logits] -> 3 logits
        out_dim = 7 if task == "leaf" else 3
        self.head = nn.Linear(384, out_dim)

    def _encode(self, x: torch.Tensor) -> torch.Tensor:
        f = self.pool(self.encoder(x)).flatten(1)
        return self.norm(f)

    def forward(self, x_full: torch.Tensor, x_macro: torch.Tensor) -> torch.Tensor:
        ff = self._encode(x_full)
        fm = self._encode(x_macro)
        h = self.proj(torch.cat([ff, fm, torch.abs(ff - fm)], dim=1))
        return self.head(h)


def decode_leaf_logits(logits: np.ndarray) -> Dict[str, float]:
    """Decode 7-element leaf logits into calibrated surface probs & continuous vestiture score [0, 3]."""
    s_lg = logits[:4].astype(np.float64)
    s_lg = s_lg - np.max(s_lg)
    s_pr = np.exp(s_lg) / np.sum(np.exp(s_lg))
    v_pr = 1.0 / (1.0 + np.exp(-np.clip(logits[4:7].astype(np.float64), -20.0, 20.0)))
    # Enforce monotonic survival probabilities P(V>=1) >= P(V>=2) >= P(V>=3)
    p1 = float(v_pr[0])
    p2 = min(p1, float(v_pr[1]))
    p3 = min(p2, float(v_pr[2]))
    v_score = p1 + p2 + p3
    return {
        "p_adaxial": float(s_pr[0]),
        "p_abaxial": float(s_pr[1]),
        "p_both_folded": float(s_pr[2]),
        "p_unusable": float(s_pr[3]),
        "surface_idx": int(np.argmax(s_pr)),
        "p_vest_ge1": p1,
        "p_vest_ge2": p2,
        "p_vest_ge3": p3,
        "vestiture_score": float(v_score),
    }


def decode_axil_logits(logits: np.ndarray) -> Dict[str, float]:
    """Decode 3-element axil logits into usability prob & continuous axil wool score [0, 2]."""
    sig = lambda z: float(1.0 / (1.0 + math.exp(-float(np.clip(z, -20.0, 20.0)))))
    p_un = sig(logits[0])
    p1 = sig(logits[1])
    p2 = min(p1, sig(logits[2]))
    return {
        "p_unusable": p_un,
        "p_axil_ge1": p1,
        "p_axil_ge2": p2,
        "axil_wool_score": float(p1 + p2),
    }


@torch.no_grad()
def predict_dihedral_tta_torch(
    model: nn.Module,
    x_full: torch.Tensor,
    x_macro: torch.Tensor,
) -> torch.Tensor:
    """Exact 4x dihedral TTA (`id`, `hflip`, `vflip`, `rot180`) guaranteeing Gate 3 180-deg invariance."""
    l0 = model(x_full, x_macro)
    l1 = model(torch.flip(x_full, dims=[3]), torch.flip(x_macro, dims=[3]))
    l2 = model(torch.flip(x_full, dims=[2]), torch.flip(x_macro, dims=[2]))
    l3 = model(torch.flip(x_full, dims=[2, 3]), torch.flip(x_macro, dims=[2, 3]))
    return 0.25 * (l0 + l1 + l2 + l3)
