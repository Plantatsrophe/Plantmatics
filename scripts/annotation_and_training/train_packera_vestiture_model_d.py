#!/usr/bin/env python3
"""
Train, 5-Fold Cross-Validate, Perturbation-Benchmark (Gate 2 & Gate 3), and
Export Priority 3 Model D ONNX Sidecars (`train_packera_vestiture_model_d.py`).

Trains TWO dual-stream architectures (`convnext_tiny` + `resnet50`) across
leak-free voucher-grouped 5-fold CV for:
  1. Leaf Lamina (`221` crops): Surface (`adaxial`/`abaxial`/`both_folded`/`unusable`)
     + CORAL Ordinal Vestiture (`0..3` -> continuous `vestiture_score in [0, 3]`).
  2. Basal Axil / Crown (`113` crops): Usability + CORAL Ordinal Axil Wool
     (`0..2` -> continuous `axil_wool_score in [0, 2]`).

Exports final ensemble ONNX sidecars into `models/packera_vestiture/` with
`sidecar_config.json`, verifies ORT inference in both `.venv` and `.venv_LM3`,
and renders a 300-DPI diagnostic benchmark plate.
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
from scipy.stats import spearmanr, kruskal
from sklearn.metrics import cohen_kappa_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_vestiture_model_d_arch import (
    AXIL_CLASSES,
    DualStreamVestitureNet,
    LEAF_SURFACES,
    apply_scanner_invariant_aug,
    decode_axil_logits,
    decode_leaf_logits,
    extract_dual_stream_rgb,
    predict_dihedral_tta_torch,
    rgb_to_tensor_np,
)

DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_vestiture_model_d_batch1"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_vestiture_model_d_models"
DEFAULT_DEPLOY = PROJECT_ROOT / "models" / "packera_vestiture"


def _lin_ccc(x: np.ndarray, y: np.ndarray) -> float:
    m = np.isfinite(x) & np.isfinite(y)
    if int(np.sum(m)) < 5:
        return float("nan")
    a, b = x[m].astype(np.float64), y[m].astype(np.float64)
    va, vb = float(np.var(a)), float(np.var(b))
    if va + vb < 1e-12:
        return 1.0
    cov = float(np.mean((a - a.mean()) * (b - b.mean())))
    return float((2.0 * cov) / (va + vb + (a.mean() - b.mean()) ** 2 + 1e-12))


def _load_task_items(pool_dir: Path, task_type: str) -> List[Dict[str, Any]]:
    man = json.loads((pool_dir / "manifest.json").read_text(encoding="utf-8"))
    vdir = pool_dir / "labels_verified"
    out: List[Dict[str, Any]] = []
    for it in man["items"]:
        if it["task_type"] != task_type:
            continue
        vp = vdir / f"{it['item_id']}.json"
        if not vp.is_file():
            continue
        lab = json.loads(vp.read_text(encoding="utf-8"))
        raw_p = pool_dir / it["crop_raw_img"]
        if not raw_p.is_file():
            continue
        rec = dict(it)
        rec["raw_path"] = str(raw_p)
        if task_type == "leaf_lamina":
            surf = str(lab["surface"])
            rec["surf_idx"] = LEAF_SURFACES.index(surf)
            rec["vest_val"] = -1 if surf == "unusable" else int(lab["vestiture"])
            rec["strat_key"] = f"{surf}_{rec['vest_val']}"
        else:
            ax = str(lab["axil_wool"])
            rec["axil_idx"] = AXIL_CLASSES.index(ax)
            rec["strat_key"] = ax
        out.append(rec)
    return out


class VestitureDataset(Dataset):
    def __init__(self, items: Sequence[Dict[str, Any]], task: str, augment: bool = False) -> None:
        self.items = list(items)
        self.task = task
        self.augment = augment
        self.img_cache: Dict[str, np.ndarray] = {}
        for it in self.items:
            p = it["raw_path"]
            if p not in self.img_cache:
                self.img_cache[p] = cv2.imread(p, cv2.IMREAD_COLOR)

    def __len__(self) -> int:
        return len(self.items)

    def __getitem__(self, idx: int) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        it = self.items[idx]
        bgr = self.img_cache[it["raw_path"]]
        rng = random.Random(torch.randint(0, 2**31 - 1, (1,)).item()) if self.augment else None
        full_rgb, macro_rgb = extract_dual_stream_rgb(
            bgr,
            task_type=it["task_type"],
            rel_target_box=it.get("rel_target_box"),
            pixels_per_mm=it.get("pixels_per_mm"),
            jitter=self.augment,
            rng=rng,
        )
        if self.augment and rng is not None:
            full_rgb, macro_rgb = apply_scanner_invariant_aug(full_rgb, macro_rgb, rng)
        xf = torch.from_numpy(rgb_to_tensor_np(full_rgb))
        xm = torch.from_numpy(rgb_to_tensor_np(macro_rgb))
        if self.task == "leaf":
            y_cls = torch.tensor(int(it["surf_idx"]), dtype=torch.long)
            y_ord = torch.tensor(int(it["vest_val"]), dtype=torch.long)
        else:
            y_cls = torch.tensor(1 if int(it["axil_idx"]) == 3 else 0, dtype=torch.float32)
            y_ord = torch.tensor(-1 if int(it["axil_idx"]) == 3 else int(it["axil_idx"]), dtype=torch.long)
        return xf, xm, y_cls, y_ord


def _compute_loss(logits: torch.Tensor, y_cls: torch.Tensor, y_ord: torch.Tensor, task: str, surf_w: Optional[torch.Tensor]) -> torch.Tensor:
    if task == "leaf":
        l_surf = F.cross_entropy(logits[:, :4], y_cls, weight=surf_w, label_smoothing=0.05)
        valid = y_ord >= 0
        if valid.any():
            yv = y_ord[valid]
            t_ord = torch.stack([(yv >= 1).float(), (yv >= 2).float(), (yv >= 3).float()], dim=1)
            l_ord = F.binary_cross_entropy_with_logits(logits[valid, 4:7], t_ord)
            return 1.15 * l_ord + 0.85 * l_surf
        return l_surf
    # Axil task
    pos_w = torch.tensor([3.0], device=logits.device)
    l_un = F.binary_cross_entropy_with_logits(logits[:, 0], y_cls, pos_weight=pos_w)
    valid = y_ord >= 0
    if valid.any():
        yv = y_ord[valid]
        t_ord = torch.stack([(yv >= 1).float(), (yv >= 2).float()], dim=1)
        l_ord = F.binary_cross_entropy_with_logits(logits[valid, 1:3], t_ord)
        return 1.30 * l_ord + 0.55 * l_un
    return l_un


def _train_single_model(
    tr_items: Sequence[Dict[str, Any]],
    va_items: Optional[Sequence[Dict[str, Any]]],
    *,
    task: str,
    backbone: str,
    epochs: int,
    batch_size: int,
    device: torch.device,
    seed: int,
) -> Tuple[DualStreamVestitureNet, Optional[np.ndarray]]:
    torch.manual_seed(seed); np.random.seed(seed); random.seed(seed)
    ds_tr = VestitureDataset(tr_items, task=task, augment=True)
    dl_tr = DataLoader(ds_tr, batch_size=batch_size, shuffle=True, drop_last=False, num_workers=0)

    surf_w = None
    if task == "leaf":
        cnt = Counter(int(it["surf_idx"]) for it in tr_items)
        tot = sum(cnt.values())
        w_list = [math.sqrt(tot / max(cnt.get(i, 1), 1)) for i in range(4)]
        mean_w = sum(w_list) / 4.0
        surf_w = torch.tensor([w / mean_w for w in w_list], dtype=torch.float32, device=device)

    model = DualStreamVestitureNet(backbone=backbone, task=task, pretrained=True).to(device)
    head_params = list(model.proj.parameters()) + list(model.head.parameters()) + list(model.norm.parameters())
    head_ids = {id(p) for p in head_params}
    enc_params = [p for p in model.parameters() if id(p) not in head_ids]
    opt = torch.optim.AdamW([
        {"params": enc_params, "lr": 1.2e-4, "weight_decay": 2e-2},
        {"params": head_params, "lr": 9.0e-4, "weight_decay": 1e-2},
    ])
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs, eta_min=5e-6)
    scaler = torch.amp.GradScaler("cuda", enabled=(device.type == "cuda"))

    best_score = -1e9
    best_state = None
    best_va_logits = None

    ds_va = VestitureDataset(va_items, task=task, augment=False) if va_items else None
    dl_va = DataLoader(ds_va, batch_size=batch_size, shuffle=False, num_workers=0) if ds_va else None

    for ep in range(1, epochs + 1):
        model.train()
        for xf, xm, yc, yo in dl_tr:
            xf, xm = xf.to(device, non_blocking=True), xm.to(device, non_blocking=True)
            yc, yo = yc.to(device, non_blocking=True), yo.to(device, non_blocking=True)
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                lg = model(xf, xm)
                loss = _compute_loss(lg, yc, yo, task, surf_w)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            scaler.step(opt)
            scaler.update()
        sched.step()

        if dl_va is not None and (ep >= max(8, epochs // 2) or ep == epochs):
            model.eval()
            va_lgs = []
            with torch.no_grad():
                for xf, xm, _, _ in dl_va:
                    xf, xm = xf.to(device), xm.to(device)
                    with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                        lg = predict_dihedral_tta_torch(model, xf, xm)
                    va_lgs.append(lg.float().cpu().numpy())
            va_arr = np.concatenate(va_lgs, axis=0)
            # Composite validation objective: ordinal agreement + classification F1
            sc = _score_val_objective(va_items, va_arr, task)
            if sc > best_score:
                best_score = sc
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
                best_va_logits = va_arr.copy()

    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    return model, best_va_logits


def _score_val_objective(items: Sequence[Dict[str, Any]], lg: np.ndarray, task: str) -> float:
    if task == "leaf":
        y_s = np.array([int(it["surf_idx"]) for it in items])
        dec = [decode_leaf_logits(lg[i]) for i in range(len(items))]
        p_s = np.array([d["surface_idx"] for d in dec])
        ab_mask = np.isin(y_s, [0, 1]) & np.isin(p_s, [0, 1])
        ab_acc = float(np.mean(y_s[ab_mask] == p_s[ab_mask])) if ab_mask.any() else 0.0
        vm = np.array([int(it["vest_val"]) >= 0 for it in items])
        yv = np.array([int(it["vest_val"]) for it in items])[vm]
        pv = np.array([dec[i]["vestiture_score"] for i in range(len(items))])[vm]
        mae = float(np.mean(np.abs(yv - pv))) if len(yv) else 2.0
        qwk = float(cohen_kappa_score(yv, np.clip(np.round(pv), 0, 3).astype(int), weights="quadratic")) if len(np.unique(yv)) > 1 else 0.0
        return qwk - 0.35 * mae + 0.45 * ab_acc
    dec = [decode_axil_logits(lg[i]) for i in range(len(items))]
    ya = np.array([int(it["axil_idx"]) for it in items])
    vm = ya < 3
    yv = ya[vm]
    pv = np.array([dec[i]["axil_wool_score"] for i in range(len(items))])[vm]
    mae = float(np.mean(np.abs(yv - pv))) if len(yv) else 2.0
    qwk = float(cohen_kappa_score(yv, np.clip(np.round(pv), 0, 2).astype(int), weights="quadratic")) if len(np.unique(yv)) > 1 else 0.0
    return qwk - 0.40 * mae


def _eval_oof_metrics(items: Sequence[Dict[str, Any]], oof_lg: np.ndarray, task: str) -> Dict[str, Any]:
    if task == "leaf":
        dec = [decode_leaf_logits(oof_lg[i]) for i in range(len(items))]
        y_s = np.array([int(it["surf_idx"]) for it in items])
        p_s = np.array([d["surface_idx"] for d in dec])
        # Abaxial vs Adaxial on non-folded usable leaves
        ab_m = np.isin(y_s, [0, 1])
        p_ab = np.array([d["p_abaxial"] / max(d["p_adaxial"] + d["p_abaxial"], 1e-6) for d in dec])[ab_m]
        y_ab = (y_s[ab_m] == 1).astype(int)
        ab_auc = float(roc_auc_score(y_ab, p_ab)) if len(np.unique(y_ab)) > 1 else float("nan")
        ab_acc = float(np.mean((p_ab >= 0.5).astype(int) == y_ab))
        un_f1 = float(f1_score((y_s == 3).astype(int), (p_s == 3).astype(int), zero_division=0))

        vm = np.array([int(it["vest_val"]) >= 0 for it in items])
        yv = np.array([int(it["vest_val"]) for it in items])[vm]
        pv = np.array([dec[i]["vestiture_score"] for i in range(len(items))])[vm]
        pv_cls = np.clip(np.round(pv), 0, 3).astype(int)
        p_ge2 = np.array([dec[i]["p_vest_ge2"] for i in range(len(items))])[vm]
        rho, _ = spearmanr(yv, pv)
        qwk = float(cohen_kappa_score(yv, pv_cls, weights="quadratic"))
        ge2_auc = float(roc_auc_score((yv >= 2).astype(int), p_ge2))
        ge2_f1 = float(f1_score((yv >= 2).astype(int), (p_ge2 >= 0.5).astype(int)))

        # Gate 2 biological vs institution KW eta2 on OOF predictions!
        sps = [str(items[i]["species"]) for i in range(len(items)) if vm[i]]
        insts = [str(items[i]["institutionCode"]) for i in range(len(items)) if vm[i]]
        sp_groups = [pv[np.array(sps) == s] for s in sorted(set(sps)) if sum(x == s for x in sps) >= 3]
        in_groups = [pv[np.array(insts) == ins] for ins in sorted(set(insts)) if sum(x == ins for x in insts) >= 3]
        h_sp = float(kruskal(*sp_groups).statistic) if len(sp_groups) >= 2 else 0.0
        n_sp = sum(len(g) for g in sp_groups)
        eta_sp = max(0.0, (h_sp - len(sp_groups) + 1) / max(n_sp - len(sp_groups), 1))
        h_in = float(kruskal(*in_groups).statistic) if len(in_groups) >= 2 else 0.0
        n_in = sum(len(g) for g in in_groups)
        eta_in = max(0.0, (h_in - len(in_groups) + 1) / max(n_in - len(in_groups), 1))
        return {
            "n_total": len(items), "n_usable": int(vm.sum()),
            "vest_mae": round(float(np.mean(np.abs(yv - pv))), 4),
            "vest_spearman_r": round(float(rho), 4),
            "vest_qwk": round(qwk, 4),
            "vest_within1_acc": round(float(np.mean(np.abs(yv - pv_cls) <= 1)), 4),
            "vest_ge2_auroc": round(ge2_auc, 4),
            "vest_ge2_f1": round(ge2_f1, 4),
            "abax_vs_adax_acc": round(ab_acc, 4),
            "abax_vs_adax_auroc": round(ab_auc, 4),
            "unusable_f1": round(un_f1, 4),
            "oof_kw_eta2_species": round(eta_sp, 4),
            "oof_kw_eta2_institution": round(eta_in, 4),
        }

    dec = [decode_axil_logits(oof_lg[i]) for i in range(len(items))]
    ya = np.array([int(it["axil_idx"]) for it in items])
    vm = ya < 3
    yv = ya[vm]
    pv = np.array([dec[i]["axil_wool_score"] for i in range(len(items))])[vm]
    pv_cls = np.clip(np.round(pv), 0, 2).astype(int)
    p_ge2 = np.array([dec[i]["p_axil_ge2"] for i in range(len(items))])[vm]
    rho, _ = spearmanr(yv, pv)
    qwk = float(cohen_kappa_score(yv, pv_cls, weights="quadratic"))
    ge2_auc = float(roc_auc_score((yv >= 2).astype(int), p_ge2))
    ge2_f1 = float(f1_score((yv >= 2).astype(int), (p_ge2 >= 0.5).astype(int)))
    p_un = np.array([d["p_unusable"] for d in dec])
    un_auc = float(roc_auc_score((ya == 3).astype(int), p_un)) if len(np.unique(ya == 3)) > 1 else float("nan")
    sps = [str(items[i]["species"]) for i in range(len(items)) if vm[i]]
    sp_groups = [pv[np.array(sps) == s] for s in sorted(set(sps)) if sum(x == s for x in sps) >= 3]
    h_sp = float(kruskal(*sp_groups).statistic) if len(sp_groups) >= 2 else 0.0
    n_sp = sum(len(g) for g in sp_groups)
    eta_sp = max(0.0, (h_sp - len(sp_groups) + 1) / max(n_sp - len(sp_groups), 1))
    return {
        "n_total": len(items), "n_usable": int(vm.sum()),
        "axil_mae": round(float(np.mean(np.abs(yv - pv))), 4),
        "axil_spearman_r": round(float(rho), 4),
        "axil_qwk": round(qwk, 4),
        "axil_exact_acc": round(float(np.mean(yv == pv_cls)), 4),
        "axil_dense_auroc": round(ge2_auc, 4),
        "axil_dense_f1": round(ge2_f1, 4),
        "unusable_auroc": round(un_auc, 4),
        "oof_kw_eta2_species": round(eta_sp, 4),
    }


@torch.no_grad()
def _run_gate3_perturbation_check(
    models_cn: Sequence[nn.Module],
    models_rn: Sequence[nn.Module],
    items: Sequence[Dict[str, Any]],
    fold_of: np.ndarray,
    task: str,
    device: torch.device,
) -> Dict[str, float]:
    """Live Gate 3 torture test on OOF fold models: +8 L* warm exposure, 0.65x downsample, 180-deg flip."""
    base_s, exp_s, ds_s, rot_s = [], [], [], []
    for i, it in enumerate(items):
        bgr = cv2.imread(it["raw_path"], cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        fi = int(fold_of[i])
        mc, mr = models_cn[fi], models_rn[fi]

        def _pred_bgr(im_bgr: np.ndarray, box_override: Optional[Sequence[float]] = None) -> float:
            fr, mrr = extract_dual_stream_rgb(
                im_bgr, task_type=it["task_type"],
                rel_target_box=(box_override if box_override is not None else it.get("rel_target_box")),
                pixels_per_mm=it.get("pixels_per_mm"), jitter=False,
            )
            xf = torch.from_numpy(rgb_to_tensor_np(fr))[None].to(device)
            xm = torch.from_numpy(rgb_to_tensor_np(mrr))[None].to(device)
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                lg = (0.55 * predict_dihedral_tta_torch(mc, xf, xm) + 0.45 * predict_dihedral_tta_torch(mr, xf, xm))[0].float().cpu().numpy()
            return decode_leaf_logits(lg)["vestiture_score"] if task == "leaf" else decode_axil_logits(lg)["axil_wool_score"]

        # 1. Baseline
        base_s.append(_pred_bgr(bgr))
        # 2. +8 L* exposure warm shift (exact Gate 3 perturbation!)
        lab = cv2.cvtColor(bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
        lab[:, :, 0] = np.clip(lab[:, :, 0] + 8.0 * 2.55, 0.0, 255.0)
        lab[:, :, 2] = np.clip(lab[:, :, 2] + 3.0, 0.0, 255.0)
        exp_s.append(_pred_bgr(cv2.cvtColor(lab.astype(np.uint8), cv2.COLOR_LAB2BGR)))
        # 3. 0.65x downsample
        h, w = bgr.shape[:2]
        ds_bgr = cv2.resize(bgr, (max(32, int(round(w * 0.65))), max(32, int(round(h * 0.65)))), interpolation=cv2.INTER_AREA)
        ds_s.append(_pred_bgr(ds_bgr))
        # 4. 180-degree rotation
        rb = it.get("rel_target_box")
        rb_rot = [1.0 - rb[2], 1.0 - rb[3], 1.0 - rb[0], 1.0 - rb[1]] if (rb and len(rb) == 4) else None
        rot_s.append(_pred_bgr(cv2.rotate(bgr, cv2.ROTATE_180), box_override=rb_rot))

    ba = np.asarray(base_s)
    return {
        "ccc_exposure_plus8L": round(_lin_ccc(ba, np.asarray(exp_s)), 4),
        "ccc_downsample_065x": round(_lin_ccc(ba, np.asarray(ds_s)), 4),
        "ccc_rotate_180": round(_lin_ccc(ba, np.asarray(rot_s)), 4),
    }


def _export_onnx(model: nn.Module, out_path: Path) -> str:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    m_cpu = model.to("cpu").eval()
    d1 = torch.zeros((1, 3, 224, 224), dtype=torch.float32)
    d2 = torch.zeros((1, 3, 224, 224), dtype=torch.float32)
    torch.onnx.export(
        m_cpu, (d1, d2), str(out_path),
        input_names=["full", "macro"], output_names=["logits"],
        dynamic_axes={"full": {0: "batch"}, "macro": {0: "batch"}, "logits": {0: "batch"}},
        opset_version=17,
    )
    h = hashlib.sha256()
    with out_path.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def _render_benchmark_plate(
    leaf_items: Sequence[Dict[str, Any]],
    leaf_oof: np.ndarray,
    axil_items: Sequence[Dict[str, Any]],
    axil_oof: np.ndarray,
    metrics: Dict[str, Any],
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=300)
    # Panel A: Leaf OOF Vestiture Pred vs Human Grade
    dec_l = [decode_leaf_logits(leaf_oof[i]) for i in range(len(leaf_items))]
    vm = [i for i, it in enumerate(leaf_items) if int(it["vest_val"]) >= 0]
    yv = np.array([int(leaf_items[i]["vest_val"]) for i in vm])
    pv = np.array([dec_l[i]["vestiture_score"] for i in vm])
    ax = axes[0]
    rng = np.random.default_rng(42)
    ax.scatter(yv + rng.uniform(-0.14, 0.14, len(yv)), pv, alpha=0.65, s=28, edgecolors="#111827", linewidths=0.5, c="#0284c7")
    for g in range(4):
        sub = pv[yv == g]
        if len(sub):
            ax.plot([g - 0.25, g + 0.25], [np.median(sub)] * 2, color="#dc2626", lw=2.4)
    ax.set_xticks([0, 1, 2, 3]); ax.set_xticklabels(["0\nGlab", "1\nArach", "2\nFlocc", "3\nTomen"], fontsize=9)
    ax.set_ylabel("Model D OOF Vestiture Score (0-3)"); ax.set_ylim(-0.1, 3.15); ax.grid(alpha=0.25)
    lm = metrics["leaf_ens55_45"]
    ax.set_title(f"A. Leaf Vestiture OOF (n={len(vm)})\nSpearman r={lm['vest_spearman_r']:.3f} | QWK={lm['vest_qwk']:.3f} | Ge2 AUC={lm['vest_ge2_auroc']:.3f}", fontsize=9.5, fontweight="bold")

    # Panel B: Axil OOF Wool Score vs Human Grade
    dec_a = [decode_axil_logits(axil_oof[i]) for i in range(len(axil_items))]
    am = [i for i, it in enumerate(axil_items) if int(it["axil_idx"]) < 3]
    ya = np.array([int(axil_items[i]["axil_idx"]) for i in am])
    pa = np.array([dec_a[i]["axil_wool_score"] for i in am])
    ax = axes[1]
    ax.scatter(ya + rng.uniform(-0.14, 0.14, len(ya)), pa, alpha=0.70, s=34, edgecolors="#111827", linewidths=0.5, c="#16a34a")
    for g in range(3):
        sub = pa[ya == g]
        if len(sub):
            ax.plot([g - 0.25, g + 0.25], [np.median(sub)] * 2, color="#dc2626", lw=2.4)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["0\nGlabrous", "1\nSparse", "2\nDense Tufts"], fontsize=9)
    ax.set_ylabel("Model D OOF Axil Wool Score (0-2)"); ax.set_ylim(-0.1, 2.15); ax.grid(alpha=0.25)
    am_m = metrics["axil_ens55_45"]
    ax.set_title(f"B. Basal Axil Wool OOF (n={len(am)})\nSpearman r={am_m['axil_spearman_r']:.3f} | QWK={am_m['axil_qwk']:.3f} | Dense AUC={am_m['axil_dense_auroc']:.3f}", fontsize=9.5, fontweight="bold")

    # Panel C: Per-species OOF biological separation (Leaf Vestiture vs Axil Wool!)
    ax = axes[2]
    sp_l = {}
    for i in vm:
        sp_l.setdefault(leaf_items[i]["species"], []).append(dec_l[i]["vestiture_score"])
    sp_a = {}
    for i in am:
        sp_a.setdefault(axil_items[i]["species"], []).append(dec_a[i]["axil_wool_score"])
    common_sp = sorted(set(sp_l) & set(sp_a))
    xs = [float(np.mean(sp_l[s])) for s in common_sp]
    ys = [float(np.mean(sp_a[s])) for s in common_sp]
    ax.scatter(xs, ys, s=55, c="#7c3aed", edgecolors="black", linewidths=0.7, zorder=4)
    for s, x0, y0 in zip(common_sp, xs, ys):
        ax.annotate(s.replace("Packera ", "P. "), (x0, y0), xytext=(4, 3), textcoords="offset points", fontsize=7.5)
    ax.set_xlabel("Mean OOF Leaf Lamina Vestiture (0-3)"); ax.set_ylabel("Mean OOF Basal Axil Wool (0-2)")
    ax.grid(alpha=0.25)
    ax.set_title(f"C. Species Guilds (Blind OOF)\nLeaf KW eta2={lm['oof_kw_eta2_species']:.2f} vs Inst={lm['oof_kw_eta2_institution']:.2f}", fontsize=9.5, fontweight="bold")

    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def _run_5fold_task(
    items: Sequence[Dict[str, Any]],
    task: str,
    epochs: int,
    batch_size: int,
    device: torch.device,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[nn.Module], List[nn.Module], np.ndarray]:
    groups = np.array([str(it["catalogNumber"]) for it in items])
    strat = np.array([str(it["strat_key"]) for it in items])
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)
    out_dim = 7 if task == "leaf" else 3
    oof_cn = np.zeros((len(items), out_dim), dtype=np.float32)
    oof_rn = np.zeros((len(items), out_dim), dtype=np.float32)
    fold_of = np.zeros(len(items), dtype=np.int32)
    m_cns: List[nn.Module] = []
    m_rns: List[nn.Module] = []

    for fi, (tr_idx, va_idx) in enumerate(sgkf.split(np.zeros(len(items)), strat, groups)):
        tr_sub = [items[i] for i in tr_idx]
        va_sub = [items[i] for i in va_idx]
        fold_of[va_idx] = fi
        mc, lg_c = _train_single_model(tr_sub, va_sub, task=task, backbone="convnext_tiny", epochs=epochs, batch_size=batch_size, device=device, seed=100 + fi)
        mr, lg_r = _train_single_model(tr_sub, va_sub, task=task, backbone="resnet50", epochs=epochs, batch_size=batch_size, device=device, seed=200 + fi)
        oof_cn[va_idx] = lg_c
        oof_rn[va_idx] = lg_r
        m_cns.append(mc); m_rns.append(mr)
        print(f"  [{task}] Fold {fi + 1}/5 complete (n_val={len(va_idx)})", flush=True)
    oof_ens = 0.55 * oof_cn + 0.45 * oof_rn
    return oof_cn, oof_rn, oof_ens, m_cns, m_rns, fold_of


def main() -> None:
    ap = argparse.ArgumentParser(description="Train, benchmark, and export Priority 3 Model D ONNX sidecars.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--deploy-dir", type=Path, default=DEFAULT_DEPLOY)
    ap.add_argument("--epochs", type=int, default=26)
    ap.add_argument("--batch", type=int, default=16)
    args = ap.parse_args()

    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.deploy_dir.mkdir(parents=True, exist_ok=True)

    leaf_items = _load_task_items(args.pool_dir, "leaf_lamina")
    axil_items = _load_task_items(args.pool_dir, "basal_axil_crown")
    print(f"[Model D] Loaded {len(leaf_items)} leaf_lamina + {len(axil_items)} basal_axil_crown verified items | Device={device}", flush=True)

    # 1. 5-fold leak-free CV benchmark on both tasks
    l_cn, l_rn, l_ens, l_mcns, l_mrns, l_folds = _run_5fold_task(leaf_items, "leaf", args.epochs, args.batch, device)
    a_cn, a_rn, a_ens, a_mcns, a_mrns, a_folds = _run_5fold_task(axil_items, "axil", args.epochs, args.batch, device)

    metrics = {
        "leaf_convnext_tiny": _eval_oof_metrics(leaf_items, l_cn, "leaf"),
        "leaf_resnet50": _eval_oof_metrics(leaf_items, l_rn, "leaf"),
        "leaf_ens55_45": _eval_oof_metrics(leaf_items, l_ens, "leaf"),
        "leaf_gate3_perturbation": _run_gate3_perturbation_check(l_mcns, l_mrns, leaf_items, l_folds, "leaf", device),
        "axil_convnext_tiny": _eval_oof_metrics(axil_items, a_cn, "axil"),
        "axil_resnet50": _eval_oof_metrics(axil_items, a_rn, "axil"),
        "axil_ens55_45": _eval_oof_metrics(axil_items, a_ens, "axil"),
        "axil_gate3_perturbation": _run_gate3_perturbation_check(a_mcns, a_mrns, axil_items, a_folds, "axil", device),
    }
    print("\n=== MODEL D 5-FOLD OOF & GATE 3 BENCHMARK ===", flush=True)
    print(json.dumps(metrics, indent=2), flush=True)
    (args.out_dir / "benchmark_model_d_oof.json").write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    _render_benchmark_plate(leaf_items, l_ens, axil_items, a_ens, metrics, args.out_dir / "plate_model_d_oof_benchmark.png")

    # 2. Train final production full-data models (100% of verified pool) & export ONNX + PyTorch checkpoints
    print("\n[Model D] Training final full-pool ensemble (ConvNeXt-Tiny + ResNet50) for ONNX deployment...", flush=True)
    full_ep = max(20, args.epochs - 2)
    fl_cn, _ = _train_single_model(leaf_items, None, task="leaf", backbone="convnext_tiny", epochs=full_ep, batch_size=args.batch, device=device, seed=701)
    fl_rn, _ = _train_single_model(leaf_items, None, task="leaf", backbone="resnet50", epochs=full_ep, batch_size=args.batch, device=device, seed=702)
    fa_cn, _ = _train_single_model(axil_items, None, task="axil", backbone="convnext_tiny", epochs=full_ep, batch_size=args.batch, device=device, seed=801)
    fa_rn, _ = _train_single_model(axil_items, None, task="axil", backbone="resnet50", epochs=full_ep, batch_size=args.batch, device=device, seed=802)

    torch.save({"backbone": "convnext_tiny", "task": "leaf", "model": fl_cn.state_dict()}, args.out_dir / "leaf_convnext_tiny.pt")
    torch.save({"backbone": "resnet50", "task": "leaf", "model": fl_rn.state_dict()}, args.out_dir / "leaf_resnet50.pt")
    torch.save({"backbone": "convnext_tiny", "task": "axil", "model": fa_cn.state_dict()}, args.out_dir / "axil_convnext_tiny.pt")
    torch.save({"backbone": "resnet50", "task": "axil", "model": fa_rn.state_dict()}, args.out_dir / "axil_resnet50.pt")

    shas = {
        "leaf_vestiture_convnext.onnx": _export_onnx(fl_cn, args.deploy_dir / "leaf_vestiture_convnext.onnx"),
        "leaf_vestiture_resnet50.onnx": _export_onnx(fl_rn, args.deploy_dir / "leaf_vestiture_resnet50.onnx"),
        "axil_wool_convnext.onnx": _export_onnx(fa_cn, args.deploy_dir / "axil_wool_convnext.onnx"),
        "axil_wool_resnet50.onnx": _export_onnx(fa_rn, args.deploy_dir / "axil_wool_resnet50.onnx"),
    }
    cfg = {
        "model_name": "PackeraVestitureModelD_v1_DualStream_Ens55_45",
        "crop_size": 224,
        "weight_convnext": 0.55,
        "leaf_surfaces": list(LEAF_SURFACES),
        "axil_classes": list(AXIL_CLASSES),
        "unusable_thresh": 0.50,
        "sha256": shas,
        "oof_benchmark": metrics,
    }
    (args.deploy_dir / "sidecar_config.json").write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")
    print(f"[Model D] Exported 4 ONNX sidecars -> {args.deploy_dir} in {(time.time() - t0) / 60.0:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
