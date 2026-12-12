#!/usr/bin/env python3
"""
Train Packera Floral Model A v2: 5-fold voucher-grouped dual-architecture
ensemble (Dual-View ConvNeXt-Small-288 + DINOv2-ViT-B/14-reg4-280) with
fold-internal physical scale & LM3 detector fusion, frozen-head warmup,
4x dihedral TTA, confidence-threshold calibration readout, and OOF audit plate.
"""

from __future__ import annotations

import argparse
import json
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
from sklearn.metrics import accuracy_score, classification_report, confusion_matrix, f1_score
from sklearn.model_selection import StratifiedGroupKFold
from torch.utils.data import DataLoader, Dataset

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_floral_model_a_arch import (
    CLASS_ORDER,
    TAB_DIM,
    build_model_a,
    fit_tab_scaler,
    pad_square_rgb,
    predict_batch_tta4,
    record_to_raw_tab,
    rgb_to_norm_chw,
    transform_tab_vector,
)

DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "trained_v2"
SCRATCH_AUDIT = Path("/home/brandon/.gemini/antigravity/brain/df0d32c6-fefd-433d-8f45-fcb1ccb73392/scratch/model_a_validation_audit.png")


def _seed_all(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _aug_rgb_pair(t_rgb: np.ndarray, c_rgb: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Synchronized botanical orientation + mild scanner color/brightness jitter."""
    if random.random() < 0.5:
        t_rgb, c_rgb = np.ascontiguousarray(t_rgb[:, ::-1]), np.ascontiguousarray(c_rgb[:, ::-1])
    if random.random() < 0.5:
        t_rgb, c_rgb = np.ascontiguousarray(t_rgb[::-1, :]), np.ascontiguousarray(c_rgb[::-1, :])
    k_rot = random.randint(0, 3)
    if k_rot > 0:
        t_rgb, c_rgb = np.ascontiguousarray(np.rot90(t_rgb, k_rot)), np.ascontiguousarray(np.rot90(c_rgb, k_rot))
    if random.random() < 0.70:
        ang = random.uniform(-25.0, 25.0)
        sc_z = random.uniform(0.90, 1.10)
        h, w = t_rgb.shape[:2]
        mat = cv2.getRotationMatrix2D((w * 0.5, h * 0.5), ang, sc_z)
        t_rgb = cv2.warpAffine(t_rgb, mat, (w, h), borderMode=cv2.BORDER_REFLECT_101)
        c_rgb = cv2.warpAffine(c_rgb, mat, (w, h), borderMode=cv2.BORDER_REFLECT_101)
    if random.random() < 0.65:
        alpha = random.uniform(0.88, 1.12)
        beta = random.uniform(-12.0, 12.0)
        t_rgb = np.clip(t_rgb.astype(np.float32) * alpha + beta, 0, 255).astype(np.uint8)
        c_rgb = np.clip(c_rgb.astype(np.float32) * alpha + beta, 0, 255).astype(np.uint8)
    if random.random() < 0.50:
        sat_s = random.uniform(0.85, 1.15)
        hue_d = random.randint(-3, 3)
        out_pair = []
        for arr in (t_rgb, c_rgb):
            hsv = cv2.cvtColor(arr, cv2.COLOR_RGB2HSV).astype(np.int16)
            hsv[:, :, 0] = (hsv[:, :, 0] + hue_d) % 180
            hsv[:, :, 1] = np.clip((hsv[:, :, 1].astype(np.float32) * sat_s), 0, 255).astype(np.int16)
            out_pair.append(cv2.cvtColor(hsv.astype(np.uint8), cv2.COLOR_HSV2RGB))
        t_rgb, c_rgb = out_pair[0], out_pair[1]
    return t_rgb, c_rgb


class DualViewTabDataset(Dataset):
    """Loads paired tight+context crops and standardized physical/detector tabular vectors."""

    def __init__(
        self,
        records: List[Dict[str, Any]],
        raw_tabs: np.ndarray,
        tab_mean: np.ndarray,
        tab_std: np.ndarray,
        pool_dir: Path,
        img_size: int,
        train: bool = False,
    ) -> None:
        self.records = records
        self.tabs = np.stack([transform_tab_vector(rt, tab_mean, tab_std) for rt in raw_tabs], axis=0)
        self.tight_dir = pool_dir / "crops_tight"
        self.ctx_dir = pool_dir / "crops_context"
        self.img_size = img_size
        self.train = train

    def __len__(self) -> int:
        return len(self.records)

    def __getitem__(self, idx: int) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, int]:
        rec = self.records[idx]
        iid = rec["item_id"]
        tb = cv2.imread(str(self.tight_dir / f"{iid}.jpg"), cv2.IMREAD_COLOR)
        cb = cv2.imread(str(self.ctx_dir / f"{iid}.jpg"), cv2.IMREAD_COLOR)
        t_rgb = pad_square_rgb(tb, self.img_size)
        c_rgb = pad_square_rgb(cb, self.img_size)
        if self.train:
            t_rgb, c_rgb = _aug_rgb_pair(t_rgb, c_rgb)
        t_t = torch.from_numpy(rgb_to_norm_chw(t_rgb))
        c_t = torch.from_numpy(rgb_to_norm_chw(c_rgb))
        tab_t = torch.from_numpy(self.tabs[idx].copy())
        if self.train and random.random() < 0.4:
            tab_t = tab_t + torch.randn_like(tab_t) * 0.04
        return t_t, c_t, tab_t, int(rec["y"])


def _train_one_fold(
    arch: str,
    img_size: int,
    tr_recs: List[Dict[str, Any]],
    va_recs: List[Dict[str, Any]],
    tr_raw_tab: np.ndarray,
    va_raw_tab: np.ndarray,
    pool_dir: Path,
    num_classes: int,
    warmup_epochs: int,
    ft_epochs: int,
    batch_size: int,
    lr_backbone: float,
    lr_head: float,
    weight_decay: float,
    device: torch.device,
) -> Tuple[nn.Module, np.ndarray, np.ndarray, np.ndarray, float]:
    tab_mean, tab_std = fit_tab_scaler(tr_raw_tab)
    tr_ds = DualViewTabDataset(tr_recs, tr_raw_tab, tab_mean, tab_std, pool_dir, img_size, train=True)
    va_ds = DualViewTabDataset(va_recs, va_raw_tab, tab_mean, tab_std, pool_dir, img_size, train=False)
    tr_ld = DataLoader(tr_ds, batch_size=batch_size, shuffle=True, num_workers=4, pin_memory=True)
    va_ld = DataLoader(va_ds, batch_size=batch_size, shuffle=False, num_workers=4, pin_memory=True)

    model = build_model_a(arch, num_classes=num_classes, pretrained=True).to(device)
    ys_tr = np.array([r["y"] for r in tr_recs], dtype=np.int64)
    counts = np.bincount(ys_tr, minlength=num_classes).astype(np.float32)
    # Gentle ^0.25 weighting avoids flooding minority transitional class while protecting recall
    cls_w = (counts.sum() / np.maximum(counts, 1.0)) ** 0.25
    cls_w = cls_w / cls_w.mean()
    criterion = nn.CrossEntropyLoss(weight=torch.tensor(cls_w, device=device), label_smoothing=0.05)
    scaler = torch.amp.GradScaler("cuda", enabled=(device.type == "cuda"))

    # Phase 1: Frozen-backbone head + tabular warmup
    model.set_backbone_trainable(False)
    opt_w = torch.optim.AdamW(model.head_parameters(), lr=1.0e-3, weight_decay=weight_decay)
    for _ in range(warmup_epochs):
        model.train()
        for xt, xc, xtab, yb in tr_ld:
            xt, xc, xtab, yb = xt.to(device, non_blocking=True), xc.to(device, non_blocking=True), xtab.to(device, non_blocking=True), yb.to(device, non_blocking=True)
            opt_w.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
                loss = criterion(model(xt, xc, xtab), yb)
            scaler.scale(loss).backward()
            scaler.step(opt_w)
            scaler.update()

    # Phase 2: Partial/Full fine-tuning with differential LR + cosine schedule
    model.set_backbone_trainable(True)
    opt = torch.optim.AdamW([
        {"params": model.backbone_parameters(), "lr": lr_backbone, "weight_decay": weight_decay},
        {"params": model.head_parameters(), "lr": lr_head, "weight_decay": weight_decay},
    ])
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=ft_epochs, eta_min=1e-6)

    best_score, best_state, best_probs = -1.0, None, np.zeros((len(va_recs), num_classes), dtype=np.float32)
    for ep in range(ft_epochs):
        model.train()
        for xt, xc, xtab, yb in tr_ld:
            xt, xc, xtab, yb = xt.to(device, non_blocking=True), xc.to(device, non_blocking=True), xtab.to(device, non_blocking=True), yb.to(device, non_blocking=True)
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
                loss = criterion(model(xt, xc, xtab), yb)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=1.0)
            scaler.step(opt)
            scaler.update()
        sched.step()

        if ep >= max(3, ft_epochs // 4) or ep == ft_epochs - 1:
            model.eval()
            probs_list, ys_list = [], []
            for xt, xc, xtab, yb in va_ld:
                xt, xc, xtab = xt.to(device, non_blocking=True), xc.to(device, non_blocking=True), xtab.to(device, non_blocking=True)
                pr = predict_batch_tta4(model, xt, xc, xtab, device, use_tta=True)
                probs_list.append(pr)
                ys_list.append(yb.numpy())
            probs = np.vstack(probs_list)
            y_true = np.concatenate(ys_list)
            pred = probs.argmax(axis=1)
            score = 0.5 * float(f1_score(y_true, pred, average="macro")) + 0.5 * float(accuracy_score(y_true, pred))
            if score > best_score:
                best_score = score
                best_probs = probs
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

    if best_state is not None:
        model.load_state_dict(best_state)
    return model, best_probs, tab_mean, tab_std, best_score


def _render_validation_plate(
    records: List[Dict[str, Any]],
    oof_probs: np.ndarray,
    classes: List[str],
    pool_dir: Path,
    out_png: Path,
    subtitle: str,
) -> None:
    y_true = np.array([r["y"] for r in records], dtype=np.int64)
    y_pred = oof_probs.argmax(axis=1)
    max_p = oof_probs.max(axis=1)
    cm = confusion_matrix(y_true, y_pred, labels=list(range(len(classes))))
    cm_norm = cm.astype(np.float64) / np.maximum(cm.sum(axis=1, keepdims=True), 1.0)
    short_cls = [
        c.replace("anthesis_lateral", "anthesis")
        .replace("late_anthesis_senescent", "late_sen")
        .replace("fruiting_pappus", "fruiting")
        .replace("not_single_head", "not_head")
        for c in classes
    ]

    fig = plt.figure(figsize=(18.5, 10.8), dpi=200, layout="constrained")
    gs = fig.add_gridspec(3, 6, width_ratios=[1.85, 1.0, 1.0, 1.0, 1.0, 1.0])

    ax_cm = fig.add_subplot(gs[:, 0])
    ax_cm.imshow(cm_norm, cmap="Blues", vmin=0.0, vmax=1.0)
    ax_cm.set_xticks(range(len(classes)))
    ax_cm.set_yticks(range(len(classes)))
    ax_cm.set_xticklabels(short_cls, rotation=30, ha="right", fontsize=8.5, fontweight="bold")
    ax_cm.set_yticklabels(short_cls, fontsize=8.5, fontweight="bold")
    ax_cm.set_xlabel("Model A v2 Predicted Class", fontsize=9.5, fontweight="bold")
    ax_cm.set_ylabel("Brandon Ground-Truth Label", fontsize=9.5, fontweight="bold")
    acc = float(accuracy_score(y_true, y_pred))
    mf1 = float(f1_score(y_true, y_pred, average="macro"))
    m70 = max_p >= 0.70
    acc70 = float(accuracy_score(y_true[m70], y_pred[m70])) if m70.any() else 0.0
    ax_cm.set_title(
        f"5-Fold Voucher-Grouped OOF (n={len(records)})\n"
        f"All: Acc={100*acc:.1f}% | Macro-F1={100*mf1:.1f}%\n"
        f"Conf>=0.70 ({100*m70.mean():.0f}% cov): Acc={100*acc70:.1f}%",
        fontsize=9.5, fontweight="bold",
    )
    for i in range(len(classes)):
        for j in range(len(classes)):
            val = cm_norm[i, j]
            ax_cm.text(
                j, i, f"{cm[i, j]}\n({100*val:.0f}%)", ha="center", va="center", fontsize=8.0,
                color=("white" if val > 0.55 else "#111111"), fontweight=("bold" if i == j else "normal"),
            )

    wrong_idx = [i for i in range(len(records)) if y_pred[i] != y_true[i]]
    wrong_idx.sort(key=lambda i: float(oof_probs[i, y_pred[i]]), reverse=True)
    for k in range(15):
        r_i, c_i = k // 5, 1 + (k % 5)
        ax = fig.add_subplot(gs[r_i, c_i])
        ax.set(xticks=[], yticks=[])
        if k < len(wrong_idx):
            idx = wrong_idx[k]
            rec = records[idx]
            tb = cv2.imread(str(pool_dir / "crops_tight" / f"{rec['item_id']}.jpg"), cv2.IMREAD_COLOR)
            cb = cv2.imread(str(pool_dir / "crops_context" / f"{rec['item_id']}.jpg"), cv2.IMREAD_COLOR)
            if tb is not None and cb is not None:
                tile = np.concatenate([pad_square_rgb(tb, 160), np.full((160, 2, 3), 180, dtype=np.uint8), pad_square_rgb(cb, 160)], axis=1)
                ax.imshow(tile)
            p_conf = float(oof_probs[idx, y_pred[idx]])
            wmm = rec.get("box_w_mm")
            sz_s = f"{float(wmm):.1f}mm" if wmm is not None else "uncal"
            ax.set_title(
                f"T:{short_cls[y_true[idx]]} | P:{short_cls[y_pred[idx]]} ({100*p_conf:.0f}%)\n"
                f"{rec['species_standardized'].replace('Packera ', 'P. ')} | {sz_s} | {rec['catalogNumber']}",
                fontsize=6.3, color="#8b1a1a", pad=2.0,
            )
        else:
            ax.axis("off")

    fig.suptitle(subtitle, fontsize=11.5, fontweight="bold")
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Train Packera Floral Model A v2 dual-architecture ensemble.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--n-folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    t0 = time.time()
    _seed_all(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    man = json.loads((args.pool_dir / "manifest.json").read_text(encoding="utf-8"))
    labels = json.loads((args.pool_dir / "labels.json").read_text(encoding="utf-8"))

    classes = [c for c in CLASS_ORDER if any(v.get("label") == c for v in labels.values())]
    c2i = {c: i for i, c in enumerate(classes)}
    records: List[Dict[str, Any]] = []
    for it in man["items"]:
        iid = it["item_id"]
        if iid in labels and labels[iid].get("label") in c2i:
            r = dict(it)
            r["label"] = labels[iid]["label"]
            r["y"] = c2i[r["label"]]
            records.append(r)

    raw_tabs = np.stack([record_to_raw_tab(r) for r in records], axis=0)
    ys = np.array([r["y"] for r in records], dtype=np.int64)
    groups = np.array([r["catalogNumber"] for r in records])
    sgkf = StratifiedGroupKFold(n_splits=args.n_folds, shuffle=True, random_state=args.seed)
    splits = list(sgkf.split(np.zeros(len(records)), ys, groups))
    args.out_dir.mkdir(parents=True, exist_ok=True)

    family_specs = [
        {
            "arch": "convnext_small_tab",
            "img_size": 288,
            "warmup_epochs": 2,
            "ft_epochs": 22,
            "batch_size": 24,
            "lr_backbone": 6.0e-5,
            "lr_head": 4.0e-4,
            "weight_decay": 2.0e-2,
        },
        {
            "arch": "dinov2_vitb14_reg_tab",
            "img_size": 280,
            "warmup_epochs": 3,
            "ft_epochs": 17,
            "batch_size": 24,
            "lr_backbone": 2.5e-5,
            "lr_head": 4.0e-4,
            "weight_decay": 4.0e-2,
        },
    ]

    oof_by_arch: Dict[str, np.ndarray] = {}
    ckpts_by_arch: Dict[str, List[str]] = {}
    for spec in family_specs:
        arch = spec["arch"]
        print(f"\n=== Training {arch} (img={spec['img_size']}, 4x TTA, 9-dim physical scale fusion) ===", flush=True)
        oof_a = np.zeros((len(records), len(classes)), dtype=np.float32)
        ckpts_a: List[str] = []
        for fold_i, (tr_idx, va_idx) in enumerate(splits, 1):
            tf = time.time()
            model_f, va_probs, t_mean, t_std, _ = _train_one_fold(
                arch=arch,
                img_size=spec["img_size"],
                tr_recs=[records[i] for i in tr_idx],
                va_recs=[records[i] for i in va_idx],
                tr_raw_tab=raw_tabs[tr_idx],
                va_raw_tab=raw_tabs[va_idx],
                pool_dir=args.pool_dir,
                num_classes=len(classes),
                warmup_epochs=spec["warmup_epochs"],
                ft_epochs=spec["ft_epochs"],
                batch_size=spec["batch_size"],
                lr_backbone=spec["lr_backbone"],
                lr_head=spec["lr_head"],
                weight_decay=spec["weight_decay"],
                device=device,
            )
            oof_a[va_idx] = va_probs
            ck_p = args.out_dir / f"{arch}_fold{fold_i}.pt"
            torch.save(
                {
                    "arch": arch,
                    "img_size": spec["img_size"],
                    "classes": classes,
                    "tab_mean": t_mean,
                    "tab_std": t_std,
                    "state_dict": model_f.state_dict(),
                },
                ck_p,
            )
            ckpts_a.append(str(ck_p))
            f_acc = float(accuracy_score(ys[va_idx], va_probs.argmax(1)))
            f_f1 = float(f1_score(ys[va_idx], va_probs.argmax(1), average="macro"))
            print(f"  [{arch}] Fold {fold_i}/{args.n_folds} ({time.time()-tf:.1f}s): Acc={100*f_acc:.2f}% | Macro-F1={100*f_f1:.2f}%", flush=True)
        oof_by_arch[arch] = oof_a
        ckpts_by_arch[arch] = ckpts_a
        a_acc = float(accuracy_score(ys, oof_a.argmax(1)))
        a_f1 = float(f1_score(ys, oof_a.argmax(1), average="macro"))
        print(f"--> {arch} 5-Fold OOF: Acc={100*a_acc:.2f}% | Macro-F1={100*a_f1:.2f}%", flush=True)

    # Optimize blend weight cleanly on OOF in 0.05 grid (regularized towards 0.50)
    p_cnn = oof_by_arch["convnext_small_tab"]
    p_vit = oof_by_arch["dinov2_vitb14_reg_tab"]
    best_w, best_combo, oof_ens = 0.50, -1.0, 0.5 * p_cnn + 0.5 * p_vit
    for w in (0.0, 0.25, 0.35, 0.45, 0.50, 0.55, 0.65, 0.75, 1.0):
        pr = w * p_cnn + (1.0 - w) * p_vit
        sc = 0.5 * float(f1_score(ys, pr.argmax(1), average="macro")) + 0.5 * float(accuracy_score(ys, pr.argmax(1)))
        print(f"  Blend w_convnext={w:.2f}: Acc={100*accuracy_score(ys, pr.argmax(1)):.2f}% | Macro-F1={100*f1_score(ys, pr.argmax(1), average='macro'):.2f}%")
        if sc > best_combo:
            best_combo, best_w, oof_ens = sc, w, pr

    pred = oof_ens.argmax(axis=1)
    max_p = oof_ens.max(axis=1)
    ens_acc = float(accuracy_score(ys, pred))
    ens_f1 = float(f1_score(ys, pred, average="macro"))
    print(f"\n=== MODEL A v2 DUAL-ARCHITECTURE ENSEMBLE OOF (w_cnn={best_w:.2f}, total {time.time()-t0:.0f}s) ===")
    print(f"5-Class Overall OOF Accuracy : {100*ens_acc:.2f}%")
    print(f"5-Class Overall OOF Macro-F1 : {100*ens_f1:.2f}%")
    print(classification_report(ys, pred, target_names=classes, digits=3))
    print("Confusion Matrix (rows=true, cols=pred):")
    print(confusion_matrix(ys, pred))

    # Confidence-thresholded precision & coverage (critical for Model B staging & Hopkins phenology!)
    conf_stats: Dict[str, Any] = {}
    print("\nConfidence-thresholded OOF accuracy & coverage:")
    for thr in (0.55, 0.65, 0.70, 0.75, 0.80):
        m = max_p >= thr
        if m.any():
            acc_t = float(accuracy_score(ys[m], pred[m]))
            f1_t = float(f1_score(ys[m], pred[m], average="macro"))
            cov_t = float(m.mean())
            # Also precision specifically for anthesis_lateral at this threshold
            ai = c2i["anthesis_lateral"]
            am = m & (pred == ai)
            aprec = float((ys[am] == ai).mean()) if am.any() else 0.0
            conf_stats[f"ge_{thr:.2f}"] = {"coverage": round(cov_t, 4), "accuracy": round(acc_t, 4), "macro_f1": round(f1_t, 4), "anthesis_precision": round(aprec, 4), "anthesis_n": int(am.sum())}
            print(f"  conf>={thr:.2f}: cov={100*cov_t:5.1f}% (n={int(m.sum()):3d}) | Acc={100*acc_t:5.1f}% | Macro-F1={100*f1_t:5.1f}% | anthesis_prec={100*aprec:5.1f}% (n={int(am.sum())})")

    # Binary single-head gate & 4-class collapsed open-flower check
    ni = c2i["not_single_head"]
    bin_acc = float(accuracy_score(ys != ni, pred != ni))
    li = c2i["late_anthesis_senescent"]
    ai = c2i["anthesis_lateral"]
    y4_true = np.where(ys == li, ai, ys)
    y4_pred = np.where(pred == li, ai, pred)
    acc4 = float(accuracy_score(y4_true, y4_pred))
    f1_4 = float(f1_score(y4_true, y4_pred, average="macro"))
    print(f"\nBinary Single-Head Gate Accuracy        : {100*bin_acc:.2f}%")
    print(f"4-Class Collapsed (open_flower merged)  : Acc={100*acc4:.2f}% | Macro-F1={100*f1_4:.2f}%")

    np.save(args.out_dir / "oof_probs_convnext.npy", p_cnn)
    np.save(args.out_dir / "oof_probs_dinov2.npy", p_vit)
    np.save(args.out_dir / "oof_probs_ensemble.npy", oof_ens)

    meta = {
        "schema_version": "packera_floral_model_a_v2",
        "classes": classes,
        "n_labeled": len(records),
        "blend_weights": {"convnext_small_tab": round(best_w, 3), "dinov2_vitb14_reg_tab": round(1.0 - best_w, 3)},
        "use_tta4": True,
        "tab_dim": TAB_DIM,
        "oof_accuracy": round(ens_acc, 4),
        "oof_macro_f1": round(ens_f1, 4),
        "oof_binary_single_head_acc": round(bin_acc, 4),
        "oof_4class_acc": round(acc4, 4),
        "oof_4class_macro_f1": round(f1_4, 4),
        "per_arch": {
            arch: {
                "img_size": next(s["img_size"] for s in family_specs if s["arch"] == arch),
                "oof_accuracy": round(float(accuracy_score(ys, oof_by_arch[arch].argmax(1))), 4),
                "oof_macro_f1": round(float(f1_score(ys, oof_by_arch[arch].argmax(1), average="macro")), 4),
                "fold_ckpts": ckpts_by_arch[arch],
            }
            for arch in oof_by_arch
        },
        "confidence_thresholds": conf_stats,
    }
    (args.out_dir / "model_a_metrics.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    subtitle = (
        f"Packera Floral Model A v2 (ConvNeXt-Small-288 [{best_w:.2f}] + DINOv2-ViT-B/14-reg4-280 [{1-best_w:.2f}] "
        f"+ Physical Scale + 4x TTA) — OOF Validation & Top Errors"
    )
    _render_validation_plate(records, oof_ens, classes, args.pool_dir, args.out_dir / "model_a_validation_audit.png", subtitle)
    _render_validation_plate(records, oof_ens, classes, args.pool_dir, SCRATCH_AUDIT, subtitle)
    print(f"Saved v2 metrics & OOF audit plate: {SCRATCH_AUDIT}")


if __name__ == "__main__":
    main()
