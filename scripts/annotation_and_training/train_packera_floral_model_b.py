#!/usr/bin/env python3
"""
Train Packera Floral Model B (5-point involucre cup + optional ray-tip landmark
localizer using ConvNeXt-Small FPN 64x64 heatmaps + DSNT soft-argmax + dedicated
has_ray classifier) with 5-fold voucher-grouped CV, millimeter MAE evaluation,
and OOF visual geometry verification plate.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from torch.utils.data import DataLoader, Dataset

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_floral_model_b_arch import (
    ConvNeXtFloralPoseNet,
    LANDMARK_IDS,
    canonicalize_involucre_chirality,
    compute_floral_geometry_mm,
    letterbox_crop_and_points,
    predict_pose_tta4,
    rgb_to_norm_chw,
    unmap_points_from_letterbox,
)

DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_b"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_b" / "trained"
SCRATCH_AUDIT = Path("/home/brandon/.gemini/antigravity/brain/df0d32c6-fefd-433d-8f45-fcb1ccb73392/scratch/model_b_validation_audit.png")


def _seed_all(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _aug_image_and_kpts(rgb: np.ndarray, kpts: np.ndarray, size: int) -> Tuple[np.ndarray, np.ndarray]:
    """Synchronized full-360 botanical pose augmentation with exact landmark transforms."""
    img = rgb.copy()
    pts = kpts.copy()

    # Horizontal flip (reflection swaps left_rim[1] <-> right_rim[2])
    if random.random() < 0.5:
        img = np.ascontiguousarray(img[:, ::-1])
        vis = pts[:, 2] > 0.5
        pts[vis, 0] = (size - 1.0) - pts[vis, 0]
        pts[[1, 2]] = pts[[2, 1]]

    # Vertical flip (reflection swaps left_rim[1] <-> right_rim[2])
    if random.random() < 0.5:
        img = np.ascontiguousarray(img[::-1, :])
        vis = pts[:, 2] > 0.5
        pts[vis, 1] = (size - 1.0) - pts[vis, 1]
        pts[[1, 2]] = pts[[2, 1]]

    # Full continuous rotation + gentle zoom + translation (proper rotation preserves chirality)
    ang = random.uniform(-180.0, 180.0)
    sc = random.uniform(0.86, 1.14)
    tx = random.uniform(-0.07, 0.07) * size
    ty = random.uniform(-0.07, 0.07) * size
    mat = cv2.getRotationMatrix2D((size * 0.5, size * 0.5), ang, sc)
    mat[0, 2] += tx
    mat[1, 2] += ty

    vis = pts[:, 2] > 0.5
    if vis.any():
        ones = np.ones((int(vis.sum()), 1), dtype=np.float32)
        cand = (mat @ np.hstack([pts[vis, :2], ones]).T).T
        # Only accept affine warp if all visible core landmarks stay inside image bounds
        if (cand[:, 0] >= 2.0).all() and (cand[:, 0] <= size - 3.0).all() and (cand[:, 1] >= 2.0).all() and (cand[:, 1] <= size - 3.0).all():
            img = cv2.warpAffine(img, mat, (size, size), borderMode=cv2.BORDER_REFLECT_101)
            pts[vis, :2] = cand

    # Mild scanner brightness / contrast / saturation jitter
    if random.random() < 0.65:
        alpha = random.uniform(0.88, 1.12)
        beta = random.uniform(-12.0, 12.0)
        img = np.clip(img.astype(np.float32) * alpha + beta, 0, 255).astype(np.uint8)
    if random.random() < 0.45:
        hsv = cv2.cvtColor(img, cv2.COLOR_RGB2HSV).astype(np.int16)
        hsv[:, :, 0] = (hsv[:, :, 0] + random.randint(-3, 3)) % 180
        hsv[:, :, 1] = np.clip(hsv[:, :, 1].astype(np.float32) * random.uniform(0.85, 1.15), 0, 255).astype(np.int16)
        img = cv2.cvtColor(hsv.astype(np.uint8), cv2.COLOR_HSV2RGB)
    return img, pts


def _make_gaussian_targets(coords_norm: torch.Tensor, hm_size: int = 64, sigma: float = 2.2) -> torch.Tensor:
    """Build normalized 2D Gaussian probability maps (B, K, H, W) centered at normalized xy coords."""
    B, K, _ = coords_norm.shape
    dev = coords_norm.device
    g = torch.linspace(0.5 / hm_size, 1.0 - 0.5 / hm_size, hm_size, device=dev)
    yy, xx = torch.meshgrid(g, g, indexing="ij")
    sig_n = sigma / float(hm_size)
    dx = xx.view(1, 1, hm_size, hm_size) - coords_norm[:, :, 0].view(B, K, 1, 1)
    dy = yy.view(1, 1, hm_size, hm_size) - coords_norm[:, :, 1].view(B, K, 1, 1)
    hm = torch.exp(-(dx * dx + dy * dy) / (2.0 * sig_n * sig_n))
    return hm / hm.sum(dim=(2, 3), keepdim=True).clamp(min=1e-8)


class FloralPoseDataset(Dataset):
    def __init__(self, records: List[Dict[str, Any]], pool_dir: Path, img_size: int = 256, train: bool = False) -> None:
        self.records = records
        self.crop_dir = pool_dir / "crops"
        self.img_size = img_size
        self.train = train

    def __len__(self) -> int:
        return len(self.records)

    def __getitem__(self, idx: int) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        rec = self.records[idx]
        bgr = cv2.imread(str(self.crop_dir / f"{rec['item_id']}.jpg"), cv2.IMREAD_COLOR)
        pts_raw = np.asarray(rec["pts_xyv"], dtype=np.float32)
        rgb, pts_lb, _ = letterbox_crop_and_points(bgr, pts_raw, size=self.img_size)
        assert pts_lb is not None
        if self.train:
            rgb, pts_lb = _aug_image_and_kpts(rgb, pts_lb, self.img_size)
        x_t = torch.from_numpy(rgb_to_norm_chw(rgb))
        coords_norm = torch.from_numpy(np.clip(pts_lb[:, :2] / float(self.img_size), 0.0, 1.0).astype(np.float32))
        vis_mask = torch.from_numpy((pts_lb[:, 2] > 0.5).astype(np.float32))
        has_ray = torch.tensor(1.0 if pts_lb[4, 2] > 0.5 else 0.0, dtype=torch.float32)
        return x_t, coords_norm, vis_mask, has_ray


def _pose_loss(
    pred_xy: torch.Tensor,
    pred_hm: torch.Tensor,
    ray_logit: torch.Tensor,
    gt_xy: torch.Tensor,
    vis_mask: torch.Tensor,
    gt_has_ray: torch.Tensor,
) -> torch.Tensor:
    # Coordinate SmoothL1 loss (heavier weight on involucre core landmarks 0..3)
    kpt_w = torch.tensor([1.2, 1.1, 1.1, 1.2, 0.9], device=pred_xy.device).view(1, 5) * vis_mask
    l1_per = F.smooth_l1_loss(pred_xy, gt_xy, beta=0.02, reduction="none").sum(dim=-1)
    coord_loss = (l1_per * kpt_w).sum() / kpt_w.sum().clamp(min=1.0)

    # Regularized KL Gaussian heatmap supervision (keeps 64x64 probability mass sharply unimodal!)
    gt_hm = _make_gaussian_targets(gt_xy, hm_size=pred_hm.shape[-1], sigma=2.2)
    kl_per = (gt_hm * (torch.log(gt_hm.clamp(min=1e-7)) - torch.log(pred_hm.clamp(min=1e-7)))).sum(dim=(2, 3))
    hm_loss = (kl_per * kpt_w).sum() / kpt_w.sum().clamp(min=1.0)

    ray_loss = F.binary_cross_entropy_with_logits(ray_logit, gt_has_ray)
    return 10.0 * coord_loss + 0.15 * hm_loss + 0.45 * ray_loss


def _train_one_fold(
    tr_recs: List[Dict[str, Any]],
    va_recs: List[Dict[str, Any]],
    pool_dir: Path,
    img_size: int,
    warmup_epochs: int,
    ft_epochs: int,
    batch_size: int,
    device: torch.device,
) -> Tuple[ConvNeXtFloralPoseNet, np.ndarray, np.ndarray, float]:
    tr_ld = DataLoader(FloralPoseDataset(tr_recs, pool_dir, img_size, train=True), batch_size=batch_size, shuffle=True, num_workers=4, pin_memory=True)
    va_ld = DataLoader(FloralPoseDataset(va_recs, pool_dir, img_size, train=False), batch_size=batch_size, shuffle=False, num_workers=4, pin_memory=True)

    model = ConvNeXtFloralPoseNet(num_kpts=5, pretrained=True).to(device)
    scaler = torch.amp.GradScaler("cuda", enabled=(device.type == "cuda"))

    # Phase 1: Warmup decoder + ray head
    model.set_backbone_trainable(False)
    opt_w = torch.optim.AdamW(model.head_parameters(), lr=1.2e-3, weight_decay=1e-2)
    for _ in range(warmup_epochs):
        model.train()
        for xb, yb, vm, hr in tr_ld:
            xb, yb, vm, hr = xb.to(device, non_blocking=True), yb.to(device, non_blocking=True), vm.to(device, non_blocking=True), hr.to(device, non_blocking=True)
            opt_w.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
                pxy, phm, rlog = model(xb)
                loss = _pose_loss(pxy, phm, rlog, yb, vm, hr)
            scaler.scale(loss).backward()
            scaler.step(opt_w)
            scaler.update()

    # Phase 2: Full fine-tuning
    model.set_backbone_trainable(True)
    opt = torch.optim.AdamW([
        {"params": model.backbone_parameters(), "lr": 8.0e-5, "weight_decay": 2e-2},
        {"params": model.head_parameters(), "lr": 5.0e-4, "weight_decay": 1e-2},
    ])
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=ft_epochs, eta_min=2e-6)

    best_err, best_state = 1e9, None
    best_xy = np.zeros((len(va_recs), 5, 2), dtype=np.float32)
    best_ray = np.zeros((len(va_recs),), dtype=np.float32)

    for ep in range(ft_epochs):
        model.train()
        for xb, yb, vm, hr in tr_ld:
            xb, yb, vm, hr = xb.to(device, non_blocking=True), yb.to(device, non_blocking=True), vm.to(device, non_blocking=True), hr.to(device, non_blocking=True)
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
                pxy, phm, rlog = model(xb)
                loss = _pose_loss(pxy, phm, rlog, yb, vm, hr)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=1.0)
            scaler.step(opt)
            scaler.update()
        sched.step()

        if ep >= max(6, ft_epochs // 3) or ep == ft_epochs - 1:
            model.eval()
            xy_l, ray_l = [], []
            for xb, _, _, _ in va_ld:
                c_p, r_p = predict_pose_tta4(model, xb.to(device, non_blocking=True), device)
                xy_l.append(c_p)
                ray_l.append(r_p)
            xy_all = np.concatenate(xy_l, axis=0)
            ray_all = np.concatenate(ray_l, axis=0)
            # Evaluate involucre core normalized distance error
            errs = []
            for i, rec in enumerate(va_recs):
                sc, x0, y0 = rec["lb_meta"]
                p_px = unmap_points_from_letterbox(xy_all[i], img_size, sc, x0, y0)
                gt_px = np.asarray(rec["pts_xyv"], dtype=np.float32)
                ppm = float(rec.get("pixels_per_mm_crop") or 10.0)
                d_core = np.hypot(p_px[:4, 0] - gt_px[:4, 0], p_px[:4, 1] - gt_px[:4, 1]) / max(ppm, 1e-3)
                errs.append(float(d_core.mean()))
            mean_mm = float(np.mean(errs))
            if mean_mm < best_err:
                best_err = mean_mm
                best_xy = xy_all
                best_ray = ray_all
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

    if best_state is not None:
        model.load_state_dict(best_state)
    return model, best_xy, best_ray, best_err


def _render_validation_plate(
    records: List[Dict[str, Any]],
    oof_px: np.ndarray,
    oof_ray_p: np.ndarray,
    pool_dir: Path,
    out_png: Path,
    summary_title: str,
) -> None:
    rng = np.random.default_rng(2026)
    # Show 16 diverse species/heads: 12 random + 4 largest height errors
    h_errs = []
    for i, r in enumerate(records):
        gt_g = compute_floral_geometry_mm(np.asarray(r["pts_xyv"])[:, :2], bool(r["pts_xyv"][4][2] > 0.5), r.get("pixels_per_mm_crop"))
        pr_g = compute_floral_geometry_mm(oof_px[i], bool(oof_ray_p[i] >= 0.5), r.get("pixels_per_mm_crop"))
        h_errs.append(abs(gt_g["involucre_height_mm"] - pr_g["involucre_height_mm"]))
    worst4 = list(np.argsort(h_errs)[-4:][::-1])
    rem = [i for i in range(len(records)) if i not in worst4]
    pick = list(rng.choice(rem, size=min(12, len(rem)), replace=False)) + worst4

    fig, axes = plt.subplots(4, 4, figsize=(16.5, 16.0), dpi=180, layout="constrained")
    for ax, idx in zip(axes.flat, pick):
        r = records[int(idx)]
        bgr = cv2.imread(str(pool_dir / "crops" / f"{r['item_id']}.jpg"), cv2.IMREAD_COLOR)
        rgb = cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)
        ax.imshow(rgb)
        gt = np.asarray(r["pts_xyv"], dtype=np.float32)
        pr = oof_px[int(idx)]
        gt_ray = bool(gt[4, 2] > 0.5)
        pr_ray = bool(oof_ray_p[int(idx)] >= 0.5)

        # Ground truth in dashed white/cyan; Prediction in vivid green/yellow/magenta
        ax.plot([gt[0, 0], gt[1, 0], gt[2, 0], gt[0, 0]], [gt[0, 1], gt[1, 1], gt[2, 1], gt[0, 1]], "--", color="white", lw=1.4, alpha=0.85)
        ax.plot([gt[0, 0], gt[3, 0]], [gt[0, 1], gt[3, 1]], "--", color="#38bdf8", lw=1.5, alpha=0.9)
        if gt_ray:
            ax.plot([gt[3, 0], gt[4, 0]], [gt[3, 1], gt[4, 1]], "--", color="#f9a8d4", lw=1.4, alpha=0.9)

        ax.plot([pr[0, 0], pr[1, 0], pr[2, 0], pr[0, 0]], [pr[0, 1], pr[1, 1], pr[2, 1], pr[0, 1]], "-", color="#22c55e", lw=2.0)
        ax.plot([pr[0, 0], pr[3, 0]], [pr[0, 1], pr[3, 1]], "-", color="#facc15", lw=2.2)
        if pr_ray:
            ax.plot([pr[3, 0], pr[4, 0]], [pr[3, 1], pr[4, 1]], "-", color="#ec4899", lw=2.2)
            ax.scatter([pr[4, 0]], [pr[4, 1]], s=28, color="#ec4899", edgecolors="black", linewidths=0.7, zorder=6)
        ax.scatter(pr[:4, 0], pr[:4, 1], s=26, color=["#22d3ee", "#4ade80", "#86efac", "#facc15"], edgecolors="black", linewidths=0.7, zorder=6)

        gt_g = compute_floral_geometry_mm(gt[:, :2], gt_ray, r.get("pixels_per_mm_crop"))
        pr_g = compute_floral_geometry_mm(pr, pr_ray, r.get("pixels_per_mm_crop"))
        tag = "[WORST ERR] " if int(idx) in worst4 else ""
        r_str = f"Ray {gt_g['ray_length_mm']:.1f}->{pr_g['ray_length_mm']:.1f}" if (gt_ray and pr_ray) else f"Ray {'Y' if gt_ray else 'N'}->{'Y' if pr_ray else 'N'} ({100*oof_ray_p[int(idx)]:.0f}%)"
        ax.set_title(
            f"{tag}{r['species_standardized'].replace('Packera ', 'P. ')} | {r['catalogNumber']}\n"
            f"H:{gt_g['involucre_height_mm']:.1f}->{pr_g['involucre_height_mm']:.1f}mm | W:{gt_g['involucre_width_mm']:.1f}->{pr_g['involucre_width_mm']:.1f}mm | {r_str}",
            fontsize=7.6, color=("#991b1b" if int(idx) in worst4 else "#111111"), fontweight="bold",
        )
        ax.set(xticks=[], yticks=[])

    fig.suptitle(summary_title, fontsize=11.5, fontweight="bold")
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Train Packera Floral Model B 5-point involucre & ray pose model.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--img-size", type=int, default=256)
    ap.add_argument("--warmup-epochs", type=int, default=3)
    ap.add_argument("--ft-epochs", type=int, default=42)
    ap.add_argument("--batch-size", type=int, default=24)
    ap.add_argument("--n-folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    t0 = time.time()
    _seed_all(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    man = json.loads((args.pool_dir / "manifest.json").read_text(encoding="utf-8"))
    ann = json.loads((args.pool_dir / "annotations.json").read_text(encoding="utf-8"))

    records: List[Dict[str, Any]] = []
    n_chiral_swapped = 0
    for it in man["items"]:
        iid = it["item_id"]
        a = ann.get(iid)
        if not a or a.get("skip"):
            continue
        pts_d = a.get("points", {})
        if not all(k in pts_d for k in LANDMARK_IDS[:4]):
            continue
        pts_arr = np.zeros((5, 3), dtype=np.float32)
        for ki, kid in enumerate(LANDMARK_IDS):
            p = pts_d.get(kid)
            if p and float(p.get("v", 2)) > 0:
                pts_arr[ki] = [float(p["x"]), float(p["y"]), 2.0]
            else:
                pts_arr[ki] = [0.0, 0.0, 0.0]
        pts_canon = canonicalize_involucre_chirality(pts_arr)
        if not np.allclose(pts_canon[1, :2], pts_arr[1, :2]):
            n_chiral_swapped += 1
        pts_arr = pts_canon
        bgr = cv2.imread(str(args.pool_dir / "crops" / f"{iid}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        _, _, lb_meta = letterbox_crop_and_points(bgr, None, size=args.img_size)
        r = dict(it)
        r["pts_xyv"] = pts_arr.tolist()
        r["lb_meta"] = lb_meta
        records.append(r)

    print(f"Training Model B ConvNeXt-Small FPN-DSNT on {len(records)} annotated lateral heads (chiral-canonicalized L/R rims on {n_chiral_swapped} nodding heads) across {args.n_folds} folds on {device}...", flush=True)
    sp_labels = np.array([r["species_standardized"] for r in records])
    groups = np.array([r["catalogNumber"] for r in records])
    sgkf = StratifiedGroupKFold(n_splits=args.n_folds, shuffle=True, random_state=args.seed)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    oof_px = np.zeros((len(records), 5, 2), dtype=np.float32)
    oof_ray_p = np.zeros((len(records),), dtype=np.float32)
    fold_ckpts: List[str] = []

    for fi, (tr_idx, va_idx) in enumerate(sgkf.split(np.zeros(len(records)), sp_labels, groups), 1):
        tf = time.time()
        tr_r = [records[i] for i in tr_idx]
        va_r = [records[i] for i in va_idx]
        m_f, va_xy_norm, va_ray_p, best_mm = _train_one_fold(
            tr_r, va_r, args.pool_dir, args.img_size, args.warmup_epochs, args.ft_epochs, args.batch_size, device,
        )
        for local_i, glob_i in enumerate(va_idx):
            sc, x0, y0 = records[glob_i]["lb_meta"]
            oof_px[glob_i] = unmap_points_from_letterbox(va_xy_norm[local_i], args.img_size, sc, x0, y0)
            oof_ray_p[glob_i] = va_ray_p[local_i]
        ck_p = args.out_dir / f"model_b_fold{fi}.pt"
        torch.save({"img_size": args.img_size, "landmarks": list(LANDMARK_IDS), "state_dict": m_f.state_dict()}, ck_p)
        fold_ckpts.append(str(ck_p))
        print(f"  Fold {fi}/{args.n_folds} ({time.time()-tf:.1f}s): val_n={len(va_idx)} | core 4-pt mean error = {best_mm:.3f} mm", flush=True)

    # Full OOF physical metric audit
    h_err, w_err, ar_err, r_err, kpt_errs_mm = [], [], [], [], [[] for _ in range(5)]
    gt_rays, pr_rays = [], []
    for i, r in enumerate(records):
        gt = np.asarray(r["pts_xyv"], dtype=np.float32)
        pr = oof_px[i]
        ppm = float(r.get("pixels_per_mm_crop") or 0.0)
        gt_has_r = bool(gt[4, 2] > 0.5)
        pr_has_r = bool(oof_ray_p[i] >= 0.5)
        gt_rays.append(int(gt_has_r))
        pr_rays.append(float(oof_ray_p[i]))
        gt_g = compute_floral_geometry_mm(gt[:, :2], gt_has_r, ppm)
        pr_g = compute_floral_geometry_mm(pr, pr_has_r, ppm)
        if math.isfinite(gt_g["involucre_height_mm"]) and math.isfinite(pr_g["involucre_height_mm"]):
            h_err.append(abs(gt_g["involucre_height_mm"] - pr_g["involucre_height_mm"]))
            w_err.append(abs(gt_g["involucre_width_mm"] - pr_g["involucre_width_mm"]))
        if math.isfinite(gt_g["AR_inv"]) and math.isfinite(pr_g["AR_inv"]):
            ar_err.append(abs(gt_g["AR_inv"] - pr_g["AR_inv"]))
        if gt_has_r and math.isfinite(gt_g["ray_length_mm"]) and math.isfinite(pr_g["ray_length_mm"]):
            r_err.append(abs(gt_g["ray_length_mm"] - pr_g["ray_length_mm"]))
        if ppm > 0:
            for ki in range(5):
                if gt[ki, 2] > 0.5:
                    kpt_errs_mm[ki].append(float(np.hypot(pr[ki, 0] - gt[ki, 0], pr[ki, 1] - gt[ki, 1]) / ppm))

    ray_auc = float(roc_auc_score(gt_rays, pr_rays)) if len(set(gt_rays)) > 1 else 1.0
    ray_f1 = float(f1_score(gt_rays, [1 if p >= 0.5 else 0 for p in pr_rays]))
    h_mae, w_mae = float(np.mean(h_err)), float(np.mean(w_err))
    h_med, w_med = float(np.median(h_err)), float(np.median(w_err))
    ar_mae = float(np.mean(ar_err))
    r_mae = float(np.mean(r_err)) if r_err else float("nan")

    print(f"\n=== MODEL B 5-FOLD VOUCHER-GROUPED OOF SUMMARY (n={len(records)}, {time.time()-t0:.0f}s) ===")
    print(f"Involucre Height MAE / Median : {h_mae:.3f} mm / {h_med:.3f} mm")
    print(f"Involucre Width  MAE / Median : {w_mae:.3f} mm / {w_med:.3f} mm")
    print(f"Involucre AR     MAE          : {ar_mae:.3f}")
    print(f"Ray Length       MAE (n={len(r_err)}) : {r_mae:.3f} mm")
    print(f"Has-Ray Gate     ROC-AUC / F1 : {ray_auc:.3f} / {ray_f1:.3f}")
    for ki, kid in enumerate(LANDMARK_IDS):
        print(f"  Landmark {ki+1} ({kid:20s}): MAE={np.mean(kpt_errs_mm[ki]):.3f} mm | Median={np.median(kpt_errs_mm[ki]):.3f} mm")

    meta = {
        "schema_version": "packera_floral_model_b_v1",
        "backbone": "convnext_small_fpn_dsnt64",
        "img_size": args.img_size,
        "n_annotated": len(records),
        "involucre_height_mae_mm": round(h_mae, 4),
        "involucre_height_median_err_mm": round(h_med, 4),
        "involucre_width_mae_mm": round(w_mae, 4),
        "involucre_width_median_err_mm": round(w_med, 4),
        "ar_inv_mae": round(ar_mae, 4),
        "ray_length_mae_mm": round(r_mae, 4) if math.isfinite(r_mae) else None,
        "has_ray_roc_auc": round(ray_auc, 4),
        "has_ray_f1": round(ray_f1, 4),
        "fold_ckpts": fold_ckpts,
    }
    (args.out_dir / "model_b_metrics.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    title = (
        f"Packera Floral Model B (ConvNeXt-Small FPN-DSNT 5-Pt) — 5-Fold OOF Validation (n={len(records)})\n"
        f"Involucre H MAE={h_mae:.2f}mm (med {h_med:.2f}) | W MAE={w_mae:.2f}mm | Ray MAE={r_mae:.2f}mm | Has-Ray AUC={ray_auc:.3f} "
        f"(Dashed=GT, Solid=Pred)"
    )
    _render_validation_plate(records, oof_px, oof_ray_p, args.pool_dir, args.out_dir / "model_b_validation_audit.png", title)
    _render_validation_plate(records, oof_px, oof_ray_p, args.pool_dir, SCRATCH_AUDIT, title)
    print(f"Saved Model B metrics & OOF audit plate: {SCRATCH_AUDIT}")


if __name__ == "__main__":
    main()
