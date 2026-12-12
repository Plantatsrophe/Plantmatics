#!/usr/bin/env python3
"""
Shared model architectures, image preprocessing, physical/detector tabular
feature extraction, and 4x dihedral TTA helpers for Packera Floral Model A v2
(Dual-View ConvNeXt-Small + DINOv2-ViT-B/14-reg4 with physical scale fusion).
"""

from __future__ import annotations

import math
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
import torch
import torch.nn as nn
from torchvision import models

CLASS_ORDER: Tuple[str, ...] = (
    "bud",
    "anthesis_lateral",
    "late_anthesis_senescent",
    "fruiting_pappus",
    "not_single_head",
)
IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)
_MEAN_CHW = np.asarray(IMAGENET_MEAN, dtype=np.float32).reshape(3, 1, 1)
_STD_CHW = np.asarray(IMAGENET_STD, dtype=np.float32).reshape(3, 1, 1)
TAB_DIM = 9

DINOV2_LOCAL_HUB = Path(os.path.expanduser("~/.cache/torch/hub/facebookresearch_dinov2_main"))


def pad_square_rgb(bgr: np.ndarray, size: int = 288) -> np.ndarray:
    """Letterbox-resize BGR crop to RGB square using natural border median fill."""
    rgb = cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)
    h, w = rgb.shape[:2]
    sc = float(size) / float(max(h, w, 1))
    nh, nw = max(1, int(round(h * sc))), max(1, int(round(w * sc)))
    interp = cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR
    res = cv2.resize(rgb, (nw, nh), interpolation=interp)
    # Sample border pixels so herbarium parchment blends seamlessly
    borders = np.concatenate([res[0, :], res[-1, :], res[:, 0], res[:, -1]], axis=0)
    fill = np.median(borders, axis=0).astype(np.uint8)
    out = np.empty((size, size, 3), dtype=np.uint8)
    out[:, :] = fill
    y0, x0 = (size - nh) // 2, (size - nw) // 2
    out[y0 : y0 + nh, x0 : x0 + nw] = res
    return out


def rgb_to_norm_chw(rgb_u8: np.ndarray) -> np.ndarray:
    """Convert HxWx3 uint8 RGB to ImageNet-normalized CxHxW float32."""
    arr = rgb_u8.astype(np.float32).transpose(2, 0, 1) * (1.0 / 255.0)
    return (arr - _MEAN_CHW) / _STD_CHW


def extract_raw_tab_vector(
    ow_px: float,
    oh_px: float,
    pixels_per_mm: Optional[float],
    is_calibrated_mm: int,
    det_conf: float,
    cls_name: str,
) -> np.ndarray:
    """Build 9-dim physical-scale + LM3 detector prior vector (NaN for uncalibrated mm)."""
    bw = max(1.0, float(ow_px))
    bh = max(1.0, float(oh_px))
    px_mm = float(pixels_per_mm) if (pixels_per_mm is not None and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0.0) else float("nan")
    cal = 1.0 if (int(is_calibrated_mm or 0) == 1 and math.isfinite(px_mm)) else 0.0
    if cal > 0.5:
        w_mm = bw / px_mm
        h_mm = bh / px_mm
        lw, lh = math.log1p(w_mm), math.log1p(h_mm)
        lmax, lmin = math.log1p(max(w_mm, h_mm)), math.log1p(min(w_mm, h_mm))
    else:
        lw = lh = lmax = lmin = float("nan")
    log_ar = float(np.clip(math.log(bw / bh), -2.0, 2.0))
    conf_v = float(np.clip(det_conf if math.isfinite(float(det_conf)) else 0.5, 0.0, 1.0))
    is_sf = 1.0 if str(cls_name) == "Seed_Fruit_ONE" else 0.0
    is_bud = 1.0 if str(cls_name) == "Bud" else 0.0
    return np.asarray([cal, lw, lh, lmax, lmin, log_ar, conf_v, is_sf, is_bud], dtype=np.float32)


def record_to_raw_tab(rec: Dict[str, Any]) -> np.ndarray:
    """Extract raw 9-dim tabular vector from a manifest item or corpus dataframe row."""
    if "bbox_orig_xyxy" in rec and rec["bbox_orig_xyxy"] is not None:
        x1, y1, x2, y2 = rec["bbox_orig_xyxy"]
        ow_px, oh_px = float(x2) - float(x1), float(y2) - float(y1)
    else:
        ow_px = float(rec.get("ow_px", float(rec.get("ox2", 1.0)) - float(rec.get("ox1", 0.0))))
        oh_px = float(rec.get("oh_px", float(rec.get("oy2", 1.0)) - float(rec.get("oy1", 0.0))))
    px_mm = rec.get("pixels_per_mm")
    cal = int(rec.get("is_calibrated_mm") or 0)
    conf = float(rec.get("conf", rec.get("det_conf", 0.5)) or 0.5)
    cls_nm = str(rec.get("cls_name", "Flower_ONE"))
    return extract_raw_tab_vector(ow_px, oh_px, px_mm, cal, conf, cls_nm)


def fit_tab_scaler(raw_tabs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute fold-internal NaN-aware mean/std for physical tabular features."""
    mean = np.nanmean(raw_tabs, axis=0).astype(np.float32)
    mean = np.where(np.isfinite(mean), mean, 0.0).astype(np.float32)
    filled = np.where(np.isfinite(raw_tabs), raw_tabs, mean[None, :])
    std = np.std(filled, axis=0).astype(np.float32)
    std = np.where(std > 1e-4, std, 1.0).astype(np.float32)
    return mean, std


def transform_tab_vector(raw_tab: np.ndarray, mean: np.ndarray, std: np.ndarray) -> np.ndarray:
    """Impute uncalibrated NaN mm features with training fold mean (z=0) and standardize."""
    filled = np.where(np.isfinite(raw_tab), raw_tab, mean)
    z = (filled - mean) / std
    return np.clip(z, -5.0, 5.0).astype(np.float32)


class TabularEncoder(nn.Module):
    """Compact regularized MLP projecting 9-dim physical/detector priors to 48-dim."""

    def __init__(self, in_dim: int = TAB_DIM, out_dim: int = 48) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, out_dim),
            nn.LayerNorm(out_dim),
            nn.GELU(),
            nn.Dropout(p=0.15),
            nn.Linear(out_dim, out_dim),
            nn.LayerNorm(out_dim),
            nn.GELU(),
        )

    def forward(self, x_tab: torch.Tensor) -> torch.Tensor:
        return self.net(x_tab)


class DualViewConvNeXtSmallTab(nn.Module):
    """Shared ConvNeXt-Small backbone fusing Tight + 2.6x Context crops + physical tabular vector."""

    def __init__(self, num_classes: int = 5, tab_dim: int = TAB_DIM, pretrained: bool = True) -> None:
        super().__init__()
        weights = models.ConvNeXt_Small_Weights.IMAGENET1K_V1 if pretrained else None
        base = models.convnext_small(weights=weights)
        self.features = base.features
        self.avgpool = base.avgpool
        self.vis_norm = nn.LayerNorm(768)
        self.tab_enc = TabularEncoder(tab_dim, 48)
        self.head = nn.Sequential(
            nn.Dropout(p=0.35),
            nn.Linear(768 * 2 + 48, 320),
            nn.LayerNorm(320),
            nn.GELU(),
            nn.Dropout(p=0.25),
            nn.Linear(320, num_classes),
        )

    def backbone_parameters(self) -> List[nn.Parameter]:
        return list(self.features.parameters())

    def head_parameters(self) -> List[nn.Parameter]:
        return list(self.vis_norm.parameters()) + list(self.tab_enc.parameters()) + list(self.head.parameters())

    def set_backbone_trainable(self, trainable: bool) -> None:
        for p in self.features.parameters():
            p.requires_grad = trainable

    def _encode(self, x: torch.Tensor) -> torch.Tensor:
        return self.vis_norm(self.avgpool(self.features(x)).flatten(1))

    def forward(self, x_tight: torch.Tensor, x_ctx: torch.Tensor, x_tab: torch.Tensor) -> torch.Tensor:
        ft = self._encode(x_tight)
        fc = self._encode(x_ctx)
        fp = self.tab_enc(x_tab)
        return self.head(torch.cat([ft, fc, fp], dim=1))


class DualViewDINOv2RegTab(nn.Module):
    """Shared DINOv2 ViT-B/14-reg4 (top-4 blocks tunable) fusing Tight + Context + physical scale."""

    def __init__(self, num_classes: int = 5, tab_dim: int = TAB_DIM, pretrained: bool = True, unfreeze_blocks: int = 4) -> None:
        super().__init__()
        self.unfreeze_blocks = int(unfreeze_blocks)
        if DINOV2_LOCAL_HUB.is_dir():
            self.backbone = torch.hub.load(str(DINOV2_LOCAL_HUB), "dinov2_vitb14_reg", source="local", pretrained=pretrained)
        else:
            self.backbone = torch.hub.load("facebookresearch/dinov2", "dinov2_vitb14_reg", pretrained=pretrained)
        # Always keep lower blocks frozen to prevent small-N overfitting
        for p in self.backbone.parameters():
            p.requires_grad = False
        self.vis_norm = nn.LayerNorm(768 * 2)
        self.tab_enc = TabularEncoder(tab_dim, 48)
        self.head = nn.Sequential(
            nn.Dropout(p=0.40),
            nn.Linear(768 * 4 + 48, 384),
            nn.LayerNorm(384),
            nn.GELU(),
            nn.Dropout(p=0.25),
            nn.Linear(384, num_classes),
        )

    def _tunable_backbone_params(self) -> List[nn.Parameter]:
        params: List[nn.Parameter] = []
        n_blk = len(self.backbone.blocks)
        for blk in self.backbone.blocks[max(0, n_blk - self.unfreeze_blocks) :]:
            params.extend(list(blk.parameters()))
        params.extend(list(self.backbone.norm.parameters()))
        return params

    def backbone_parameters(self) -> List[nn.Parameter]:
        return self._tunable_backbone_params()

    def head_parameters(self) -> List[nn.Parameter]:
        return list(self.vis_norm.parameters()) + list(self.tab_enc.parameters()) + list(self.head.parameters())

    def set_backbone_trainable(self, trainable: bool) -> None:
        for p in self.backbone.parameters():
            p.requires_grad = False
        if trainable:
            for p in self._tunable_backbone_params():
                p.requires_grad = True

    def _encode(self, x: torch.Tensor) -> torch.Tensor:
        out = self.backbone.forward_features(x)
        cls_t = out["x_norm_clstoken"]
        mean_p = out["x_norm_patchtokens"].mean(dim=1)
        return self.vis_norm(torch.cat([cls_t, mean_p], dim=1))

    def forward(self, x_tight: torch.Tensor, x_ctx: torch.Tensor, x_tab: torch.Tensor) -> torch.Tensor:
        ft = self._encode(x_tight)
        fc = self._encode(x_ctx)
        fp = self.tab_enc(x_tab)
        return self.head(torch.cat([ft, fc, fp], dim=1))


def build_model_a(arch: str, num_classes: int = 5, pretrained: bool = True) -> nn.Module:
    if arch == "convnext_small_tab":
        return DualViewConvNeXtSmallTab(num_classes=num_classes, pretrained=pretrained)
    if arch == "dinov2_vitb14_reg_tab":
        return DualViewDINOv2RegTab(num_classes=num_classes, pretrained=pretrained)
    raise ValueError(f"Unsupported Model A v2 architecture: {arch}")


def predict_batch_tta4(
    model: nn.Module,
    xt: torch.Tensor,
    xc: torch.Tensor,
    xtab: torch.Tensor,
    device: torch.device,
    use_tta: bool = True,
) -> np.ndarray:
    """Run 4x dihedral TTA (orig, hflip, vflip, rot90) on a batch and return mean softmax probs."""
    views = [(xt, xc)]
    if use_tta:
        views.extend([
            (torch.flip(xt, dims=[3]), torch.flip(xc, dims=[3])),
            (torch.flip(xt, dims=[2]), torch.flip(xc, dims=[2])),
            (torch.rot90(xt, k=1, dims=[2, 3]), torch.rot90(xc, k=1, dims=[2, 3])),
        ])
    prob_sum: Optional[torch.Tensor] = None
    with torch.no_grad():
        for vt, vc in views:
            with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
                pr = torch.softmax(model(vt, vc, xtab), dim=1)
            prob_sum = pr if prob_sum is None else (prob_sum + pr)
    assert prob_sum is not None
    return (prob_sum / float(len(views))).float().cpu().numpy()
