#!/usr/bin/env python3
"""
Train, 5-Fold Cross-Validate, Gate-3 Benchmark, and Export Priority 4 Model C
Underground Habit ONNX Sidecars (`train_packera_roots_model_c.py`).

Dual-stream scanner-invariant (`ConvNeXt-Tiny` + `ResNet50`) 5-class classifier:
  0: `stoloniferous`        (surface runners / stolons connecting rosettes)
  1: `creeping_rhizome`     (horizontal / ascending subterranean rhizome)
  2: `erect_caudex_fibrous` (short vertical caudex + fibrous root tuft)
  3: `annual_taproot`       (slender annual/biennial taproot)
  4: `cut_absent`           (cut off above ground / rootless / obscured)

Inputs:
  - `wide` (`224x224`): ~14x14 cm underground ROI around R5 Roots / BASE.
  - `closeup` (`224x224`): ~5.5x5.5 cm root-crown / rhizome center close-up.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import random
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import kruskal
from sklearn.metrics import confusion_matrix, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset
from torchvision.models import ConvNeXt_Tiny_Weights, ResNet50_Weights, convnext_tiny, resnet50

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_vestiture_model_d_arch import (
    CROP_SZ,
    apply_scanner_invariant_aug,
    predict_dihedral_tta_torch,
    rgb_to_tensor_np,
)
from scripts.annotation_and_training.train_packera_vestiture_model_d import _lin_ccc

ROOT_HABIT_CLASSES: Tuple[str, ...] = (
    "stoloniferous", "creeping_rhizome", "erect_caudex_fibrous", "annual_taproot", "cut_absent",
)
DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_roots_model_c_batch1"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_roots_model_c_models"
DEFAULT_DEPLOY = PROJECT_ROOT / "models" / "packera_roots"


def extract_root_dual_rgb(
    crop_bgr: np.ndarray,
    *,
    jitter: bool = False,
    rng: Optional[random.Random] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Extract aligned `(wide_224_rgb, closeup_224_rgb)` from a raw underground ROI crop."""
    ch, cw = crop_bgr.shape[:2]
    fx1, fy1, fx2, fy2 = 0, 0, cw, ch
    if jitter and rng is not None and min(ch, cw) >= 96:
        jx, jy = int(round(cw * rng.uniform(0.0, 0.08))), int(round(ch * rng.uniform(0.0, 0.08)))
        fx1, fy1, fx2, fy2 = rng.randint(0, jx), rng.randint(0, jy), cw - rng.randint(0, jx), ch - rng.randint(0, jy)
        if (fx2 - fx1) < 64 or (fy2 - fy1) < 64:
            fx1, fy1, fx2, fy2 = 0, 0, cw, ch
    wide_bgr = crop_bgr[fy1:fy2, fx1:fx2]

    cx, cy = 0.5 * cw, 0.5 * ch
    half = float(np.clip(0.24 * min(cw, ch), 64.0, 0.40 * min(cw, ch)))
    if jitter and rng is not None:
        cx += rng.uniform(-0.15, 0.15) * half
        cy += rng.uniform(-0.15, 0.15) * half
        half *= rng.uniform(0.85, 1.18)
    mx1, my1 = int(round(max(0.0, cx - half))), int(round(max(0.0, cy - half)))
    mx2, my2 = int(round(min(float(cw), cx + half))), int(round(min(float(ch), cy + half)))
    close_bgr = crop_bgr[my1:my2, mx1:mx2]
    if close_bgr.size == 0:
        close_bgr = wide_bgr

    def _to_224(sub: np.ndarray) -> np.ndarray:
        interp = cv2.INTER_AREA if max(sub.shape[:2]) > CROP_SZ else cv2.INTER_LINEAR
        return cv2.cvtColor(cv2.resize(sub, (CROP_SZ, CROP_SZ), interpolation=interp), cv2.COLOR_BGR2RGB)

    return _to_224(wide_bgr), _to_224(close_bgr)


class DualStreamRootHabitNet(nn.Module):
    """Shared-backbone Dual-Stream (`wide` + `closeup`) 5-class underground habit classifier."""

    def __init__(self, backbone: str = "convnext_tiny", pretrained: bool = True, dropout: float = 0.30) -> None:
        super().__init__()
        self.backbone_name = backbone
        if backbone == "convnext_tiny":
            m = convnext_tiny(weights=ConvNeXt_Tiny_Weights.DEFAULT if pretrained else None)
            self.encoder = m.features; self.pool = nn.AdaptiveAvgPool2d(1); self.norm = nn.LayerNorm(768); dim = 768
        elif backbone == "resnet50":
            m = resnet50(weights=ResNet50_Weights.DEFAULT if pretrained else None)
            self.encoder = nn.Sequential(*list(m.children())[:-2]); self.pool = nn.AdaptiveAvgPool2d(1); self.norm = nn.LayerNorm(2048); dim = 2048
        else:
            raise ValueError(f"Unsupported backbone: {backbone}")
        self.proj = nn.Sequential(nn.Linear(dim * 3, 384), nn.LayerNorm(384), nn.GELU(), nn.Dropout(dropout))
        self.head = nn.Linear(384, len(ROOT_HABIT_CLASSES))

    def _encode(self, x: torch.Tensor) -> torch.Tensor:
        return self.norm(self.pool(self.encoder(x)).flatten(1))

    def forward(self, x_wide: torch.Tensor, x_close: torch.Tensor) -> torch.Tensor:
        fw, fc = self._encode(x_wide), self._encode(x_close)
        return self.head(self.proj(torch.cat([fw, fc, torch.abs(fw - fc)], dim=1)))


def decode_root_logits(logits: np.ndarray, *, cut_thresh: float = 0.55) -> Dict[str, Any]:
    """Decode 5-class underground habit logits into probabilities and continuous clonality indices."""
    z = logits.astype(np.float64) - float(np.max(logits))
    pr = np.exp(z) / float(np.sum(np.exp(z)))
    idx = int(np.argmax(pr))
    p_stol, p_rhiz, p_caud, p_tap, p_cut = [float(pr[i]) for i in range(5)]
    is_cut = bool(idx == 4 or p_cut >= cut_thresh)
    denom = max(1.0 - p_cut, 1e-4)
    stolon_idx = float("nan") if is_cut else float((p_stol + 0.65 * p_rhiz) / denom)
    clonality = float("nan") if is_cut else float((2.0 * p_stol + 1.0 * p_rhiz - 1.0 * p_tap) / denom)
    return {
        "habit_idx": idx, "habit_label": ROOT_HABIT_CLASSES[idx], "is_cut_absent": is_cut,
        "p_stoloniferous": round(p_stol, 4), "p_creeping_rhizome": round(p_rhiz, 4),
        "p_erect_caudex_fibrous": round(p_caud, 4), "p_annual_taproot": round(p_tap, 4), "p_cut_absent": round(p_cut, 4),
        "stolon_bridge_score": round(stolon_idx, 4) if math.isfinite(stolon_idx) else float("nan"),
        "underground_clonality_index": round(clonality, 4) if math.isfinite(clonality) else float("nan"),
    }


class RootHabitDataset(Dataset):
    def __init__(self, items: Sequence[Dict[str, Any]], augment: bool = False) -> None:
        self.items = list(items); self.augment = augment
        self.img_cache = {it["raw_path"]: cv2.imread(it["raw_path"], cv2.IMREAD_COLOR) for it in self.items}

    def __len__(self) -> int:
        return len(self.items)

    def __getitem__(self, idx: int) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        it = self.items[idx]
        bgr = self.img_cache[it["raw_path"]]
        rng = random.Random(torch.randint(0, 2**31 - 1, (1,)).item()) if self.augment else None
        wr, cr = extract_root_dual_rgb(bgr, jitter=self.augment, rng=rng)
        if self.augment and rng is not None:
            wr, cr = apply_scanner_invariant_aug(wr, cr, rng)
        return torch.from_numpy(rgb_to_tensor_np(wr)), torch.from_numpy(rgb_to_tensor_np(cr)), torch.tensor(int(it["y"]), dtype=torch.long)


def _train_one(
    tr_items: Sequence[Dict[str, Any]], va_items: Optional[Sequence[Dict[str, Any]]], *,
    backbone: str, epochs: int, batch_size: int, device: torch.device, seed: int,
) -> Tuple[DualStreamRootHabitNet, Optional[np.ndarray]]:
    torch.manual_seed(seed); np.random.seed(seed); random.seed(seed)
    dl_tr = DataLoader(RootHabitDataset(tr_items, augment=True), batch_size=batch_size, shuffle=True, num_workers=0)
    cnt = Counter(int(it["y"]) for it in tr_items); tot = sum(cnt.values())
    w_raw = [math.sqrt(tot / max(cnt.get(i, 1), 1)) for i in range(5)]
    cls_w = torch.tensor([w / (sum(w_raw) / 5.0) for w in w_raw], dtype=torch.float32, device=device)

    model = DualStreamRootHabitNet(backbone=backbone, pretrained=True).to(device)
    h_params = list(model.proj.parameters()) + list(model.head.parameters()) + list(model.norm.parameters())
    h_ids = {id(p) for p in h_params}
    enc_params = [p for p in model.parameters() if id(p) not in h_ids]
    opt = torch.optim.AdamW([{"params": enc_params, "lr": 1.2e-4, "weight_decay": 2e-2}, {"params": h_params, "lr": 9.0e-4, "weight_decay": 1e-2}])
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs, eta_min=5e-6)
    scaler = torch.amp.GradScaler("cuda", enabled=(device.type == "cuda"))

    dl_va = DataLoader(RootHabitDataset(va_items, augment=False), batch_size=batch_size, shuffle=False, num_workers=0) if va_items else None
    best_sc, best_st, best_lg = -1e9, None, None
    for ep in range(1, epochs + 1):
        model.train()
        for xw, xc, yb in dl_tr:
            xw, xc, yb = xw.to(device, non_blocking=True), xc.to(device, non_blocking=True), yb.to(device, non_blocking=True)
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                loss = F.cross_entropy(model(xw, xc), yb, weight=cls_w, label_smoothing=0.06)
            scaler.scale(loss).backward(); scaler.unscale_(opt); torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0); scaler.step(opt); scaler.update()
        sched.step()
        if dl_va is not None and (ep >= max(8, epochs // 2) or ep == epochs):
            model.eval(); lgs = []
            with torch.no_grad():
                for xw, xc, _ in dl_va:
                    with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                        lgs.append(predict_dihedral_tta_torch(model, xw.to(device), xc.to(device)).float().cpu().numpy())
            arr = np.concatenate(lgs, axis=0)
            yt = np.array([int(it["y"]) for it in va_items])
            yp = np.argmax(arr, axis=1)
            sc = float(f1_score(yt, yp, average="macro", zero_division=0)) + 0.35 * float(np.mean(yt == yp))
            if sc > best_sc:
                best_sc = sc; best_st = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}; best_lg = arr.copy()
    if best_st is not None:
        model.load_state_dict(best_st)
    model.eval()
    return model, best_lg


def _eval_oof(items: Sequence[Dict[str, Any]], lg: np.ndarray) -> Dict[str, Any]:
    yt = np.array([int(it["y"]) for it in items])
    dec = [decode_root_logits(lg[i]) for i in range(len(items))]
    yp = np.array([d["habit_idx"] for d in dec])
    probs = np.array([[d["p_stoloniferous"], d["p_creeping_rhizome"], d["p_erect_caudex_fibrous"], d["p_annual_taproot"], d["p_cut_absent"]] for d in dec])

    # Spreading (stolon + rhizome) vs compact/annual (caudex + taproot) on non-cut
    nc = yt < 4
    y_spr = np.isin(yt[nc], [0, 1]).astype(int)
    p_spr = (probs[nc, 0] + probs[nc, 1]) / np.maximum(1.0 - probs[nc, 4], 1e-4)
    spr_auc = float(roc_auc_score(y_spr, p_spr))
    spr_f1 = float(f1_score(y_spr, (p_spr >= 0.5).astype(int)))
    tap_auc = float(roc_auc_score((yt[nc] == 3).astype(int), probs[nc, 3] / np.maximum(1.0 - probs[nc, 4], 1e-4)))
    cut_auc = float(roc_auc_score((yt == 4).astype(int), probs[:, 4]))
    cut_f1 = float(f1_score((yt == 4).astype(int), (yp == 4).astype(int)))

    # OOF Species vs Institution KW eta2 on continuous stolon_bridge_score
    sv = np.array([d["stolon_bridge_score"] for d in dec])
    ok = np.isfinite(sv)
    sps = np.array([str(items[i]["species"]) for i in range(len(items))])[ok]
    ins = np.array([str(items[i]["institutionCode"]) for i in range(len(items))])[ok]
    sv_ok = sv[ok]
    sp_g = [sv_ok[sps == s] for s in sorted(set(sps)) if int(np.sum(sps == s)) >= 3]
    in_g = [sv_ok[ins == s] for s in sorted(set(ins)) if int(np.sum(ins == s)) >= 3]
    eta_sp = max(0.0, (float(kruskal(*sp_g).statistic) - len(sp_g) + 1) / max(sum(len(g) for g in sp_g) - len(sp_g), 1)) if len(sp_g) >= 2 else 0.0
    eta_in = max(0.0, (float(kruskal(*in_g).statistic) - len(in_g) + 1) / max(sum(len(g) for g in in_g) - len(in_g), 1)) if len(in_g) >= 2 else 0.0

    per_cls = {ROOT_HABIT_CLASSES[c]: round(float(f1_score((yt == c).astype(int), (yp == c).astype(int), zero_division=0)), 4) for c in range(5)}
    return {
        "n_total": len(items), "acc_5cls": round(float(np.mean(yt == yp)), 4),
        "macro_f1_5cls": round(float(f1_score(yt, yp, average="macro", zero_division=0)), 4),
        "per_class_f1": per_cls,
        "spreading_vs_caudex_auroc": round(spr_auc, 4), "spreading_vs_caudex_f1": round(spr_f1, 4),
        "annual_taproot_auroc": round(tap_auc, 4), "cut_absent_auroc": round(cut_auc, 4), "cut_absent_f1": round(cut_f1, 4),
        "oof_kw_eta2_species": round(eta_sp, 4), "oof_kw_eta2_institution": round(eta_in, 4),
    }


@torch.no_grad()
def _gate3_check(m_cns: Sequence[nn.Module], m_rns: Sequence[nn.Module], items: Sequence[Dict[str, Any]], fold_of: np.ndarray, device: torch.device) -> Dict[str, float]:
    base_v, exp_v, ds_v, rot_v = [], [], [], []
    for i, it in enumerate(items):
        bgr = cv2.imread(it["raw_path"], cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        mc, mr = m_cns[int(fold_of[i])], m_rns[int(fold_of[i])]

        def _score(im: np.ndarray) -> float:
            wr, cr = extract_root_dual_rgb(im, jitter=False)
            xw, xc = torch.from_numpy(rgb_to_tensor_np(wr))[None].to(device), torch.from_numpy(rgb_to_tensor_np(cr))[None].to(device)
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                lg = (0.55 * predict_dihedral_tta_torch(mc, xw, xc) + 0.45 * predict_dihedral_tta_torch(mr, xw, xc))[0].float().cpu().numpy()
            z = lg - float(np.max(lg)); pr = np.exp(z) / float(np.sum(np.exp(z)))
            return float((pr[0] + 0.65 * pr[1]) / max(1.0 - pr[4], 1e-4))

        base_v.append(_score(bgr))
        lab = cv2.cvtColor(bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
        lab[:, :, 0] = np.clip(lab[:, :, 0] + 8.0 * 2.55, 0.0, 255.0); lab[:, :, 2] = np.clip(lab[:, :, 2] + 3.0, 0.0, 255.0)
        exp_v.append(_score(cv2.cvtColor(lab.astype(np.uint8), cv2.COLOR_LAB2BGR)))
        h, w = bgr.shape[:2]
        ds_v.append(_score(cv2.resize(bgr, (max(48, int(round(w * 0.65))), max(48, int(round(h * 0.65)))), interpolation=cv2.INTER_AREA)))
        rot_v.append(_score(cv2.rotate(bgr, cv2.ROTATE_180)))
    ba = np.asarray(base_v)
    return {
        "ccc_exposure_plus8L": round(_lin_ccc(ba, np.asarray(exp_v)), 4),
        "ccc_downsample_065x": round(_lin_ccc(ba, np.asarray(ds_v)), 4),
        "ccc_rotate_180": round(_lin_ccc(ba, np.asarray(rot_v)), 4),
    }


def _export_onnx(model: nn.Module, out_path: Path) -> str:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    m_cpu = model.to("cpu").eval()
    d = torch.zeros((1, 3, 224, 224), dtype=torch.float32)
    torch.onnx.export(
        m_cpu, (d, d), str(out_path), input_names=["wide", "closeup"], output_names=["logits"],
        dynamic_axes={"wide": {0: "batch"}, "closeup": {0: "batch"}, "logits": {0: "batch"}}, opset_version=17,
    )
    h = hashlib.sha256()
    with out_path.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def _render_plate(items: Sequence[Dict[str, Any]], oof_lg: np.ndarray, metrics: Dict[str, Any], out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=300)
    yt = np.array([int(it["y"]) for it in items]); yp = np.argmax(oof_lg, axis=1)
    cm = confusion_matrix(yt, yp, labels=list(range(5)))
    cm_n = cm / np.maximum(cm.sum(axis=1, keepdims=True), 1)
    ax = axes[0]
    ax.imshow(cm_n, cmap="Blues", vmin=0, vmax=1)
    short = ["Stolon", "Rhizome", "Caudex", "Taproot", "Cut"]
    ax.set_xticks(range(5)); ax.set_xticklabels(short, fontsize=8.5, rotation=20)
    ax.set_yticks(range(5)); ax.set_yticklabels(short, fontsize=8.5)
    for r in range(5):
        for c in range(5):
            ax.text(c, r, f"{cm[r, c]}\n({100*cm_n[r,c]:.0f}%)", ha="center", va="center", fontsize=7.5, color=("white" if cm_n[r, c] > 0.55 else "black"))
    m = metrics["ens55_45"]
    ax.set_xlabel("Predicted Habit"); ax.set_ylabel("Human Ground Truth")
    ax.set_title(f"A. Model C 5-Fold OOF Confusion (n={len(items)})\nAcc={100*m['acc_5cls']:.1f}% | Macro F1={m['macro_f1_5cls']:.3f} | Spread AUC={m['spreading_vs_caudex_auroc']:.3f}", fontsize=9.2, fontweight="bold")

    ax = axes[1]
    dec = [decode_root_logits(oof_lg[i]) for i in range(len(items))]
    by_sp: Dict[str, List[float]] = {}
    for it, d in zip(items, dec):
        if math.isfinite(d["stolon_bridge_score"]):
            by_sp.setdefault(it["species"], []).append(d["stolon_bridge_score"])
    sp_ord = sorted(by_sp.keys(), key=lambda s: float(np.mean(by_sp[s])))
    means = [float(np.mean(by_sp[s])) for s in sp_ord]
    cols = ["#dc2626" if m0 < 0.25 else ("#d97706" if m0 < 0.50 else "#16a34a") for m0 in means]
    ax.barh([s.replace("Packera ", "P. ") for s in sp_ord], means, color=cols, edgecolor="black", linewidth=0.6)
    ax.set_xlim(0.0, 1.0); ax.set_xlabel("Mean OOF Spreading Score (Stolon/Rhizome Probability)"); ax.grid(axis="x", alpha=0.25)
    ax.set_title(f"B. Blind OOF Underground Habit by Species\nSpecies KW eta2={m['oof_kw_eta2_species']:.2f} vs Inst={m['oof_kw_eta2_institution']:.2f} | Taproot AUC={m['annual_taproot_auroc']:.3f}", fontsize=9.2, fontweight="bold")
    fig.tight_layout(); fig.savefig(out_png, dpi=300); plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Train, benchmark, and export Priority 4 Model C ONNX sidecars.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--deploy-dir", type=Path, default=DEFAULT_DEPLOY)
    ap.add_argument("--epochs", type=int, default=26)
    ap.add_argument("--batch", type=int, default=16)
    args = ap.parse_args()

    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    args.out_dir.mkdir(parents=True, exist_ok=True); args.deploy_dir.mkdir(parents=True, exist_ok=True)
    man = json.loads((args.pool_dir / "manifest.json").read_text(encoding="utf-8"))
    items = []
    for it in man["items"]:
        vp = args.pool_dir / "labels_verified" / f"{it['item_id']}.json"
        rp = args.pool_dir / it["crop_raw_img"]
        if vp.is_file() and rp.is_file():
            lab = json.loads(vp.read_text(encoding="utf-8"))
            items.append({**it, "raw_path": str(rp), "y": ROOT_HABIT_CLASSES.index(str(lab["habit"]))})
    print(f"[Model C] Loaded {len(items)} verified underground habit items | Device={device}", flush=True)

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    y_all = np.array([int(it["y"]) for it in items])
    oof_cn = np.zeros((len(items), 5), dtype=np.float32)
    oof_rn = np.zeros((len(items), 5), dtype=np.float32)
    fold_of = np.zeros(len(items), dtype=np.int32)
    m_cns, m_rns = [], []
    for fi, (tr_i, va_i) in enumerate(skf.split(np.zeros(len(items)), y_all)):
        fold_of[va_i] = fi
        mc, lc = _train_one([items[i] for i in tr_i], [items[i] for i in va_i], backbone="convnext_tiny", epochs=args.epochs, batch_size=args.batch, device=device, seed=300 + fi)
        mr, lr = _train_one([items[i] for i in tr_i], [items[i] for i in va_i], backbone="resnet50", epochs=args.epochs, batch_size=args.batch, device=device, seed=400 + fi)
        oof_cn[va_i] = lc; oof_rn[va_i] = lr; m_cns.append(mc); m_rns.append(mr)
        print(f"  [roots] Fold {fi + 1}/5 complete (n_val={len(va_i)})", flush=True)
    oof_ens = 0.55 * oof_cn + 0.45 * oof_rn
    metrics = {
        "convnext_tiny": _eval_oof(items, oof_cn),
        "resnet50": _eval_oof(items, oof_rn),
        "ens55_45": _eval_oof(items, oof_ens),
        "gate3_perturbation": _gate3_check(m_cns, m_rns, items, fold_of, device),
    }
    print("\n=== MODEL C 5-FOLD OOF & GATE 3 BENCHMARK ===", flush=True)
    print(json.dumps(metrics, indent=2), flush=True)
    (args.out_dir / "benchmark_model_c_oof.json").write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    _render_plate(items, oof_ens, metrics, args.out_dir / "plate_model_c_oof_benchmark.png")

    print("\n[Model C] Training final full-pool ensemble (ConvNeXt-Tiny + ResNet50) for ONNX deployment...", flush=True)
    full_ep = max(20, args.epochs - 2)
    fc_cn, _ = _train_one(items, None, backbone="convnext_tiny", epochs=full_ep, batch_size=args.batch, device=device, seed=901)
    fc_rn, _ = _train_one(items, None, backbone="resnet50", epochs=full_ep, batch_size=args.batch, device=device, seed=902)
    torch.save({"backbone": "convnext_tiny", "model": fc_cn.state_dict()}, args.out_dir / "roots_convnext_tiny.pt")
    torch.save({"backbone": "resnet50", "model": fc_rn.state_dict()}, args.out_dir / "roots_resnet50.pt")
    shas = {
        "roots_habit_convnext.onnx": _export_onnx(fc_cn, args.deploy_dir / "roots_habit_convnext.onnx"),
        "roots_habit_resnet50.onnx": _export_onnx(fc_rn, args.deploy_dir / "roots_habit_resnet50.onnx"),
    }
    cfg = {
        "model_name": "PackeraRootsModelC_v1_DualStream_Ens55_45",
        "crop_size": 224, "weight_convnext": 0.55, "cut_thresh": 0.55,
        "classes": list(ROOT_HABIT_CLASSES), "sha256": shas, "oof_benchmark": metrics,
    }
    (args.deploy_dir / "sidecar_config.json").write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")
    print(f"[Model C] Exported 2 ONNX sidecars -> {args.deploy_dir} in {(time.time() - t0) / 60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
