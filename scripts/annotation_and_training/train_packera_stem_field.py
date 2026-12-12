#!/usr/bin/env python3
"""
Train `PackeraStemFieldNet` v1 (7-channel dense centerline + `base_intact` /
`base_cut` + apical-meristem heatmap + directed tangent field UNet) with either
`convnext_small`, `resnet50`, or `resnet34` backbone, evaluate physical cm MAE
and per-class F1 on the stratified held-out human val split, and export ONNX.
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
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_stem_field_arch import (
    PackeraStemFieldNet,
    letterbox_rgb_and_polylines,
    render_stem_field_targets,
    trace_stems_from_field,
)
from scripts.core.io_utils import atomic_write_text

DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_batch1"
DEFAULT_RESERVE = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1" / "unseen_test_reserve.json"
DEFAULT_WORK = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_models" / "v1_convnext_small"
IMAGENET_MEAN = np.array([0.485, 0.456, 0.406], dtype=np.float32).reshape(3, 1, 1)
IMAGENET_STD = np.array([0.229, 0.224, 0.225], dtype=np.float32).reshape(3, 1, 1)


def _stable_hash(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


def _augment_pair(rgb: np.ndarray, stems_lb: List[Dict[str, Any]], rng: random.Random) -> Tuple[np.ndarray, List[Dict[str, Any]]]:
    h, w = rgb.shape[:2]
    img = rgb.copy()
    stems_out = [{"cls": int(s["cls"]), "pts": [[float(p[0]), float(p[1])] for p in s["pts"]]} for s in stems_lb]

    if rng.random() < 0.5:
        img = img[:, ::-1, :].copy()
        for s in stems_out:
            s["pts"] = [[1.0 - x, y] for x, y in s["pts"]]

    angle = rng.uniform(-14.0, 14.0)
    scale = rng.uniform(0.84, 1.16)
    tx = rng.uniform(-0.07, 0.07) * w
    ty = rng.uniform(-0.07, 0.07) * h
    mat = cv2.getRotationMatrix2D((w * 0.5, h * 0.5), angle, scale)
    mat[0, 2] += tx
    mat[1, 2] += ty
    img = cv2.warpAffine(img, mat, (w, h), flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=(235, 235, 235))

    kept: List[Dict[str, Any]] = []
    for s in stems_out:
        pts_px = np.array([[x * w, y * h, 1.0] for x, y in s["pts"]], dtype=np.float64)
        xf = pts_px @ mat.T
        pts_n = [[float(xf[i, 0] / w), float(xf[i, 1] / h)] for i in range(len(xf))]
        if 0.0 <= pts_n[0][0] <= 1.0 and 0.0 <= pts_n[0][1] <= 1.0 and 0.0 <= pts_n[-1][0] <= 1.0 and 0.0 <= pts_n[-1][1] <= 1.0:
            kept.append({"cls": s["cls"], "pts": [[max(0.0, min(1.0, x)), max(0.0, min(1.0, y))] for x, y in pts_n]})

    if rng.random() < 0.75:
        alpha = rng.uniform(0.86, 1.14)
        beta = rng.uniform(-16.0, 16.0)
        img = np.clip(img.astype(np.float32) * alpha + beta, 0, 255).astype(np.uint8)
    return img, kept


class StemFieldDataset(Dataset):
    def __init__(self, items: List[Dict[str, Any]], in_h: int = 960, in_w: int = 640, augment: bool = False) -> None:
        self.in_h, self.in_w, self.augment = in_h, in_w, augment
        self.cache: List[Tuple[np.ndarray, List[Dict[str, Any]], Dict[str, float]]] = []
        for it in items:
            bgr = cv2.imread(it["img_jpg"], cv2.IMREAD_COLOR)
            self.cache.append(letterbox_rgb_and_polylines(bgr, it["stems"], in_h=in_h, in_w=in_w))
        self.items = items

    def __len__(self) -> int:
        return len(self.cache)

    def __getitem__(self, idx: int) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        rgb, st_lb, _ = self.cache[idx]
        if self.augment:
            rng = random.Random(torch.randint(0, 2**31 - 1, (1,)).item())
            rgb, st_lb = _augment_pair(rgb, st_lb, rng)
        tgt, pos_m = render_stem_field_targets(st_lb, out_h=self.in_h // 2, out_w=self.in_w // 2)
        x = (rgb.astype(np.float32).transpose(2, 0, 1) / 255.0 - IMAGENET_MEAN) / IMAGENET_STD
        return torch.from_numpy(x), torch.from_numpy(tgt), torch.from_numpy(pos_m)


def _hm_focal(logits: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
    probs = torch.sigmoid(logits).clamp(1e-3, 1.0 - 1e-3)
    pos_w = (target >= 0.85).float()
    neg_w = ((1.0 - target) ** 4) * (1.0 - pos_w)
    pos_l = -((1.0 - probs) ** 2) * torch.log(probs) * pos_w
    neg_l = -(probs ** 2) * torch.log(1.0 - probs) * neg_w
    return (pos_l.sum() + neg_l.sum()) / pos_w.sum().clamp(min=8.0)


def _stem_field_loss_v1(pred: torch.Tensor, tgt: torch.Tensor, pos_m: torch.Tensor) -> Tuple[torch.Tensor, Dict[str, float]]:
    p_stem, t_stem = torch.sigmoid(pred[:, 0]), tgt[:, 0]
    l_stem_bce = (F.binary_cross_entropy_with_logits(pred[:, 0], t_stem, reduction="none") * (1.0 + 10.0 * t_stem)).mean()
    inter = (p_stem * t_stem).sum(dim=(1, 2))
    l_stem_dice = 1.0 - ((2.0 * inter + 1.0) / (p_stem.sum(dim=(1, 2)) + t_stem.sum(dim=(1, 2)) + 1.0)).mean()

    l_bi = _hm_focal(pred[:, 1], tgt[:, 1])
    l_bc = _hm_focal(pred[:, 2], tgt[:, 2])
    l_ap = _hm_focal(pred[:, 3], tgt[:, 3])

    m = pos_m[:, 0]
    m_den = m.sum().clamp(min=1.0)
    w_cls = torch.where(tgt[:, 4] < 0.5, 3.0, 1.0)
    l_intact = (F.binary_cross_entropy_with_logits(pred[:, 4], tgt[:, 4], reduction="none") * m * w_cls).sum() / m_den

    ptx, pty, ttx, tty = pred[:, 5], pred[:, 6], tgt[:, 5], tgt[:, 6]
    l_tan_l1 = ((ptx - ttx).abs() + (pty - tty).abs()) * m
    cos_sim = (ptx * ttx + pty * tty) / torch.sqrt(ptx * ptx + pty * pty + 1e-6)
    l_tan = (l_tan_l1.sum() + ((1.0 - cos_sim) * m).sum()) / m_den

    total = 2.0 * l_stem_bce + 1.5 * l_stem_dice + 1.2 * l_bi + 1.4 * l_bc + 1.2 * l_ap + 0.8 * l_intact + 1.5 * l_tan
    return total, {
        "stem": float((l_stem_bce + l_stem_dice).detach()),
        "bi": float(l_bi.detach()), "bc": float(l_bc.detach()), "ap": float(l_ap.detach()), "tan": float(l_tan.detach()),
    }


def load_verified_split(pool_dir: Path, reserve_path: Path, val_frac: float = 0.20, seed_tag: str = "stem_v1_split") -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    manifest = json.loads((pool_dir / "manifest.json").read_text(encoding="utf-8"))
    ver_dir, img_dir = pool_dir / "labels_verified", pool_dir / "images"
    res_cats = set()
    if reserve_path.is_file():
        res_cats = {str(it["catalogNumber"]).strip() for items in json.loads(reserve_path.read_text(encoding="utf-8")).values() for it in items}

    verified: List[Dict[str, Any]] = []
    for s in manifest.get("sheets", []):
        if s.get("status") != "verified":
            continue
        vj, ip = ver_dir / f"{s['stem']}.json", img_dir / f"{s['stem']}.jpg"
        if not (vj.is_file() and ip.is_file()):
            continue
        assert str(s["catalogNumber"]).strip() not in res_cats, f"Reserve leak: {s['catalogNumber']}"
        rec = json.loads(vj.read_text(encoding="utf-8"))
        stems = rec.get("stems", [])
        if stems:
            verified.append({**s, "img_jpg": str(ip.resolve()), "stems": stems, "has_cut": any(int(st["cls"]) == 1 for st in stems)})

    groups: Dict[Tuple[str, bool], List[Dict[str, Any]]] = {}
    for it in verified:
        groups.setdefault((str(it["bucket"]), bool(it["has_cut"])), []).append(it)
    tr, va = [], []
    for gk in sorted(groups.keys()):
        gl = sorted(groups[gk], key=lambda x: _stable_hash(f"{seed_tag}|{x['stem']}"))
        nv = max(1, int(round(len(gl) * val_frac))) if len(gl) >= 4 else (1 if len(gl) >= 3 else 0)
        va.extend(gl[:nv])
        tr.extend(gl[nv:])
    return tr, va


@torch.no_grad()
def predict_field_logits(
    models: Sequence[nn.Module], img_path: str, device: torch.device,
    in_h: int = 960, in_w: int = 640, tta_flip: bool = True,
) -> Tuple[np.ndarray, Dict[str, float]]:
    bgr = cv2.imread(img_path, cv2.IMREAD_COLOR)
    rgb, _, meta = letterbox_rgb_and_polylines(bgr, [], in_h=in_h, in_w=in_w)
    x_np = (rgb.astype(np.float32).transpose(2, 0, 1) / 255.0 - IMAGENET_MEAN) / IMAGENET_STD
    xt = torch.from_numpy(x_np[None]).to(device)
    xf = torch.flip(xt, dims=[3]) if tta_flip else None
    acc: Optional[np.ndarray] = None
    for m in models:
        with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
            p0 = m(xt)[0].float().cpu().numpy()
            if xf is not None:
                pf = torch.flip(m(xf), dims=[3])[0].float().cpu().numpy()
                pf[5] = -pf[5]
                p0 = 0.5 * (p0 + pf)
        acc = p0 if acc is None else (acc + p0)
    assert acc is not None
    return acc / float(len(models)), meta


def score_predictions_on_val(
    val_items: Sequence[Dict[str, Any]],
    preds_by_stem: Dict[str, List[Dict[str, Any]]],
) -> Dict[str, Any]:
    tp = fp = fn = cls_ok = bent_ok = 0
    cls_tp, cls_fp, cls_fn = Counter(), Counter(), Counter()
    len_errs, base_errs, apex_errs, gt_ls, pr_ls = [], [], [], [], []
    by_bucket: Dict[str, Dict[str, Any]] = {}

    for it in val_items:
        bk = str(it.get("bucket") or "unknown")
        bstat = by_bucket.setdefault(bk, {"n_sheets": 0, "tp": 0, "fp": 0, "fn": 0, "errs": []})
        bstat["n_sheets"] += 1
        sw, sh = float(it.get("sheet_w_cm") or 29.0), float(it.get("sheet_h_cm") or 42.0)
        gts, prs = it["stems"], preds_by_stem.get(it["stem"], [])
        pairs = []
        for gi, g in enumerate(gts):
            kg = np.asarray(g["kpts16"], dtype=np.float64)
            for pi, p in enumerate(prs):
                kp = np.asarray(p["kpts16"], dtype=np.float64)
                pairs.append((float(np.mean(np.hypot(kg[:, 0] - kp[:, 0], kg[:, 1] - kp[:, 1]))), gi, pi))
        pairs.sort(key=lambda t: t[0])
        mg, mp = set(), set()
        for d, gi, pi in pairs:
            if d > 0.14 or gi in mg or pi in mp:
                continue
            mg.add(gi); mp.add(pi); tp += 1; bstat["tp"] += 1
            g, p = gts[gi], prs[pi]
            gc, pc = int(g["cls"]), int(p["cls"])
            if gc == pc:
                cls_ok += 1; cls_tp[gc] += 1
            else:
                cls_fn[gc] += 1; cls_fp[pc] += 1
            bent_ok += int(bool(g.get("is_bent_stem")) == bool(p.get("is_bent_stem")))
            kg, kp = np.asarray(g["kpts16"]), np.asarray(p["kpts16"])
            base_errs.append(float(math.hypot((kg[0, 0] - kp[0, 0]) * sw, (kg[0, 1] - kp[0, 1]) * sh)))
            apex_errs.append(float(math.hypot((kg[-1, 0] - kp[-1, 0]) * sw, (kg[-1, 1] - kp[-1, 1]) * sh)))
            if g.get("arc_cm") is not None and p.get("arc_cm") is not None:
                gl, pl = float(g["arc_cm"]), float(p["arc_cm"])
                gt_ls.append(gl); pr_ls.append(pl)
                err = abs(pl - gl)
                len_errs.append(err); bstat["errs"].append(err)
        for gi, g in enumerate(gts):
            if gi not in mg:
                fn += 1; bstat["fn"] += 1; cls_fn[int(g["cls"])] += 1
        for pi, p in enumerate(prs):
            if pi not in mp:
                fp += 1; bstat["fp"] += 1; cls_fp[int(p["cls"])] += 1

    def _f1(t_v: int, f_p: int, f_n: int) -> Dict[str, Any]:
        pr = t_v / max(t_v + f_p, 1)
        rc = t_v / max(t_v + f_n, 1)
        return {"tp": t_v, "fp": f_p, "fn": f_n, "precision": round(pr, 4), "recall": round(rc, 4), "f1": round(2 * pr * rc / max(pr + rc, 1e-9), 4)}

    all_m = _f1(tp, fp, fn)
    corr = float(np.corrcoef(gt_ls, pr_ls)[0, 1]) if len(gt_ls) >= 3 else float("nan")
    bk_summary = {}
    for bk, bs in sorted(by_bucket.items()):
        bm = _f1(bs["tp"], bs["fp"], bs["fn"])
        bm["n_sheets"] = bs["n_sheets"]
        bm["mae_cm"] = round(float(np.mean(bs["errs"])), 2) if bs["errs"] else None
        bk_summary[bk] = bm
    return {
        "n_val_sheets": len(val_items),
        "stem_det": all_m,
        "stem_intact": _f1(cls_tp[0], cls_fp[0], cls_fn[0]),
        "stem_cut": _f1(cls_tp[1], cls_fp[1], cls_fn[1]),
        "matched_cls_acc": round(cls_ok / max(tp, 1), 4),
        "bent_stem_acc": round(bent_ok / max(tp, 1), 4),
        "length_mae_cm": round(float(np.mean(len_errs)), 2) if len_errs else None,
        "length_median_ae_cm": round(float(np.median(len_errs)), 2) if len_errs else None,
        "length_pearson_r": round(corr, 4) if math.isfinite(corr) else None,
        "base_err_med_cm": round(float(np.median(base_errs)), 2) if base_errs else None,
        "apex_err_med_cm": round(float(np.median(apex_errs)), 2) if apex_errs else None,
        "by_bucket": bk_summary,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Train PackeraStemFieldNet v1 (7-ch dual-base UNet).")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--reserve-json", type=Path, default=DEFAULT_RESERVE)
    ap.add_argument("--work-dir", type=Path, default=DEFAULT_WORK)
    ap.add_argument("--backbone", type=str, default="convnext_small", choices=("convnext_small", "resnet50", "resnet34"))
    ap.add_argument("--epochs", type=int, default=180)
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--lr", type=float, default=2.5e-4)
    ap.add_argument("--in-h", type=int, default=960)
    ap.add_argument("--in-w", type=int, default=640)
    ap.add_argument("--val-frac", type=float, default=0.20)
    ap.add_argument("--export-onnx", action="store_true")
    args = ap.parse_args()

    torch.manual_seed(42)
    np.random.seed(42)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    tr_items, va_items = load_verified_split(args.pool_dir, args.reserve_json, val_frac=args.val_frac)
    tr_s = sum(len(x["stems"]) for x in tr_items)
    va_s = sum(len(x["stems"]) for x in va_items)
    tr_c = sum(1 for x in tr_items for st in x["stems"] if int(st["cls"]) == 1)
    va_c = sum(1 for x in va_items for st in x["stems"] if int(st["cls"]) == 1)
    print(f"[{args.backbone}] Split: {len(tr_items)} train ({tr_s} stems, {tr_c} cut) | {len(va_items)} val ({va_s} stems, {va_c} cut)", flush=True)

    ds_tr = StemFieldDataset(tr_items, in_h=args.in_h, in_w=args.in_w, augment=True)
    ds_va = StemFieldDataset(va_items, in_h=args.in_h, in_w=args.in_w, augment=False)
    dl_tr = DataLoader(ds_tr, batch_size=args.batch, shuffle=True, num_workers=4, pin_memory=True)
    dl_va = DataLoader(ds_va, batch_size=args.batch, shuffle=False, num_workers=2, pin_memory=True)

    model = PackeraStemFieldNet(backbone=args.backbone, pretrained=True).to(device)
    # Differential LR: gentler on pretrained backbone, faster on UNet decoder & 7-ch head
    dec_params, enc_params = [], []
    for n, p in model.named_parameters():
        (dec_params if n.startswith(("up", "head", "hi_stem")) else enc_params).append(p)
    opt = torch.optim.AdamW([{"params": enc_params, "lr": args.lr * 0.4}, {"params": dec_params, "lr": args.lr}], weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=1e-5)
    scaler = torch.amp.GradScaler("cuda", enabled=(device.type == "cuda"))

    best_score, best_vl, best_pt = -1.0, float("inf"), args.work_dir / "best_stemfield.pt"
    t0 = time.time()
    for ep in range(1, args.epochs + 1):
        model.train()
        tr_l = 0.0
        for xb, tb, mb in dl_tr:
            xb, tb, mb = xb.to(device, non_blocking=True), tb.to(device, non_blocking=True), mb.to(device, non_blocking=True)
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
                loss, _ = _stem_field_loss_v1(model(xb), tb, mb)
            scaler.scale(loss).backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            scaler.step(opt)
            scaler.update()
            tr_l += float(loss.detach()) * xb.size(0)
        sched.step()
        tr_l /= max(len(ds_tr), 1)

        if ep % 15 == 0 or ep == args.epochs:
            model.eval()
            vl, comps = 0.0, Counter()
            with torch.no_grad():
                for xb, tb, mb in dl_va:
                    xb, tb, mb = xb.to(device), tb.to(device), mb.to(device)
                    with torch.amp.autocast("cuda", enabled=(device.type == "cuda")):
                        lv, parts = _stem_field_loss_v1(model(xb), tb, mb)
                    vl += float(lv) * xb.size(0)
                    for k, v in parts.items():
                        comps[k] += v * xb.size(0)
            vl /= max(len(ds_va), 1)
            # Select best checkpoint directly by physical Val Stem F1 + Cut F1 (not noisy sparse focal loss!)
            pmap_ep = {}
            for it in va_items:
                lg_e, mt_e = predict_field_logits([model], it["img_jpg"], device, in_h=args.in_h, in_w=args.in_w, tta_flip=False)
                pmap_ep[it["stem"]] = trace_stems_from_field(lg_e, mt_e, it.get("sheet_w_cm"), it.get("sheet_h_cm"), base_thresh=0.28, apex_thresh=0.28)
            ev_ep = score_predictions_on_val(va_items, pmap_ep)
            ep_score = ev_ep["stem_det"]["f1"] + 0.25 * ev_ep["stem_cut"]["f1"]
            if ep_score > best_score or (ep_score == best_score and vl < best_vl):
                best_score, best_vl = ep_score, vl
                torch.save({"model": model.state_dict(), "backbone": args.backbone, "epoch": ep, "val_loss": vl, "val_f1": ev_ep["stem_det"]["f1"], "val_cut_f1": ev_ep["stem_cut"]["f1"], "in_h": args.in_h, "in_w": args.in_w}, best_pt)
            n_v = max(len(ds_va), 1)
            print(f"Ep {ep:3d}/{args.epochs} ({time.time()-t0:5.1f}s) | tr={tr_l:.3f} val={vl:.3f} | F1={ev_ep['stem_det']['f1']:.3f} CutF1={ev_ep['stem_cut']['f1']:.3f} MAE={ev_ep['length_mae_cm']}cm (bestSc={best_score:.3f}) | stem={comps['stem']/n_v:.3f} tan={comps['tan']/n_v:.3f}", flush=True)

    ckpt = torch.load(best_pt, map_location=device, weights_only=True)
    model.load_state_dict(ckpt["model"])
    model.eval()

    # Precompute TTA logits once on val, then sweep thresholds cleanly
    val_logits = {it["stem"]: predict_field_logits([model], it["img_jpg"], device, in_h=args.in_h, in_w=args.in_w, tta_flip=True) for it in va_items}
    best_ev, best_cfg = None, (0.30, 0.30)
    for bth in (0.24, 0.30, 0.36):
        for ath in (0.24, 0.30, 0.36):
            pmap = {
                it["stem"]: trace_stems_from_field(val_logits[it["stem"]][0], val_logits[it["stem"]][1], it.get("sheet_w_cm"), it.get("sheet_h_cm"), base_thresh=bth, apex_thresh=ath)
                for it in va_items
            }
            ev = score_predictions_on_val(va_items, pmap)
            sc = ev["stem_det"]["f1"] + 0.15 * ev["stem_cut"]["f1"]
            if best_ev is None or sc > (best_ev["stem_det"]["f1"] + 0.15 * best_ev["stem_cut"]["f1"]):
                best_ev, best_cfg = ev, (bth, ath)

    assert best_ev is not None
    best_ev["backbone"] = args.backbone
    best_ev["best_epoch"] = int(ckpt["epoch"])
    best_ev["best_val_loss"] = round(float(ckpt["val_loss"]), 4)
    best_ev["best_base_thresh"], best_ev["best_apex_thresh"] = best_cfg
    atomic_write_text(args.work_dir / "eval_val.json", json.dumps(best_ev, indent=2))
    print(f"[{args.backbone}] Best Val Summary (bth={best_cfg[0]}, ath={best_cfg[1]}):", json.dumps(best_ev, indent=2), flush=True)

    if args.export_onnx:
        model_cpu = PackeraStemFieldNet(backbone=args.backbone, pretrained=False).cpu().eval()
        model_cpu.load_state_dict(ckpt["model"])
        dummy = torch.randn(1, 3, args.in_h, args.in_w)
        onnx_p = args.work_dir / "model.onnx"
        torch.onnx.export(
            model_cpu, dummy, str(onnx_p),
            input_names=["images"], output_names=["stem_field"],
            dynamic_axes={"images": {0: "batch"}, "stem_field": {0: "batch"}},
            opset_version=17,
        )
        print(f"Exported ONNX -> {onnx_p} ({onnx_p.stat().st_size / 1e6:.1f} MB)", flush=True)


if __name__ == "__main__":
    main()
