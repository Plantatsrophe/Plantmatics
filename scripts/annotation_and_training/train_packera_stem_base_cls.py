#!/usr/bin/env python3
"""
Stage 2 Full-Resolution `BASE` Intact-vs-Cut Classifier (`PackeraStemBaseClassifier`):
7 x 7 cm (`224 x 224`) full-res BASE crop ResNet-34 + 3 R5-`Roots` features,
ONNX export, and end-to-end Stage 1 + Stage 2 val & 114-sheet unseen benchmark.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import random
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader, Dataset, WeightedRandomSampler
from torchvision.models import ResNet34_Weights, resnet34

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_stem_field_arch import (
    PackeraStemFieldNet,
    trace_stems_from_field,
)
from scripts.annotation_and_training.train_packera_stem_field import (
    DEFAULT_POOL,
    DEFAULT_RESERVE,
    IMAGENET_MEAN,
    IMAGENET_STD,
    load_verified_split,
    predict_field_logits,
    score_predictions_on_val,
)
from scripts.annotation_and_training.evaluate_packera_stem_field_v1 import (
    DEFAULT_DB,
    DEFAULT_LM3_DB,
    DEFAULT_MODELS,
    DEFAULT_STEM_MAP,
    _draw_stems_on_ax,
    _load_model,
    _render_val_plate,
)
from scripts.core.io_utils import atomic_write_text, open_sqlite_readonly
from scripts.vision.lm3_data_loader import _CALIBRATED_SCALE_SOURCES

DEFAULT_R5_PT = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5" / "exported_r5_soup_5050" / "plant_detector" / "best.pt"
CROP_SIZE = 224
PHYS_HALF_CM = 3.5  # 7.0 x 7.0 cm physical crop window around BASE


def crop_base_patch(
    bgr: np.ndarray,
    bx_norm: float,
    by_norm: float,
    sheet_w_cm: Optional[float],
    sheet_h_cm: Optional[float],
    *,
    jitter_cm: float = 0.0,
    rng: Optional[random.Random] = None,
) -> np.ndarray:
    """Extract a calibrated 7 x 7 cm full-res RGB `224 x 224` crop centered on BASE."""
    oh, ow = bgr.shape[:2]
    sw = float(sheet_w_cm) if (sheet_w_cm and sheet_w_cm > 0) else 29.0
    sh = float(sheet_h_cm) if (sheet_h_cm and sheet_h_cm > 0) else 42.0
    px_per_cm = 0.5 * (ow / sw + oh / sh)
    jx = (rng.uniform(-jitter_cm, jitter_cm) * px_per_cm) if (rng and jitter_cm > 0) else 0.0
    jy = (rng.uniform(-jitter_cm, jitter_cm) * px_per_cm) if (rng and jitter_cm > 0) else 0.0
    cx = float(bx_norm) * ow + jx
    cy = float(by_norm) * oh + jy
    half_px = max(32.0, PHYS_HALF_CM * px_per_cm)
    if rng is not None and jitter_cm > 0:
        half_px *= rng.uniform(0.85, 1.18)

    x1, y1 = int(round(cx - half_px)), int(round(cy - half_px))
    x2, y2 = int(round(cx + half_px)), int(round(cy + half_px))
    pad_l, pad_t = max(0, -x1), max(0, -y1)
    pad_r, pad_b = max(0, x2 - ow), max(0, y2 - oh)
    sub = bgr[max(0, y1) : min(oh, y2), max(0, x1) : min(ow, x2)]
    if pad_l or pad_t or pad_r or pad_b:
        sub = cv2.copyMakeBorder(sub, pad_t, pad_b, pad_l, pad_r, cv2.BORDER_CONSTANT, value=(235, 235, 235))
    rgb = cv2.cvtColor(cv2.resize(sub, (CROP_SIZE, CROP_SIZE), interpolation=cv2.INTER_AREA), cv2.COLOR_BGR2RGB)
    return rgb


def compute_base_aux_feats(
    bx_norm: float,
    by_norm: float,
    root_boxes_norm: Sequence[Dict[str, Any]],
    sheet_w_cm: Optional[float],
    sheet_h_cm: Optional[float],
) -> np.ndarray:
    """Compute 3 normalized auxiliary features: `[r5_root_dist_norm, inside_r5_root, base_y_norm]`."""
    sw = float(sheet_w_cm) if (sheet_w_cm and sheet_w_cm > 0) else 29.0
    sh = float(sheet_h_cm) if (sheet_h_cm and sheet_h_cm > 0) else 42.0
    min_d_cm = 15.0
    inside = 0.0
    for rb in root_boxes_norm:
        x1, y1, x2, y2 = float(rb["x1"]), float(rb["y1"]), float(rb["x2"]), float(rb["y2"])
        # Expand root box slightly by 1.2 cm to cover root-collar transition
        ex, ey = 1.2 / sw, 1.2 / sh
        if (x1 - ex) <= bx_norm <= (x2 + ex) and (y1 - ey) <= by_norm <= (y2 + ey):
            inside = 1.0
        # Distance to nearest point on root box in cm
        dx = max(0.0, max(x1 - bx_norm, bx_norm - x2)) * sw
        dy = max(0.0, max(y1 - by_norm, by_norm - y2)) * sh
        d = math.hypot(dx, dy)
        if d < min_d_cm:
            min_d_cm = d
    return np.array([min(min_d_cm, 15.0) / 15.0, inside, float(np.clip(by_norm, 0.0, 1.0))], dtype=np.float32)


class PackeraStemBaseClassifier(nn.Module):
    """Full-res 224x224 BASE crop ResNet-34 + 3-feature R5-Roots fusion -> `is_cut` logit."""

    def __init__(self, pretrained: bool = True) -> None:
        super().__init__()
        enc = resnet34(weights=ResNet34_Weights.DEFAULT if pretrained else None)
        self.backbone = nn.Sequential(*list(enc.children())[:-1])  # -> (B, 512, 1, 1)
        self.aux_mlp = nn.Sequential(nn.Linear(3, 32), nn.SiLU(inplace=True), nn.Linear(32, 32), nn.SiLU(inplace=True))
        self.head = nn.Sequential(nn.Dropout(0.30), nn.Linear(512 + 32, 1))

    def forward(self, img: torch.Tensor, aux: torch.Tensor) -> torch.Tensor:
        feat = self.backbone(img).flatten(1)
        af = self.aux_mlp(aux)
        return self.head(torch.cat([feat, af], dim=1)).squeeze(-1)


class BaseCropDataset(Dataset):
    def __init__(self, samples: List[Dict[str, Any]], augment: bool = False) -> None:
        self.samples = samples
        self.augment = augment
        self._img_cache: Dict[str, np.ndarray] = {}
        for s in samples:
            p = s["img_path"]
            if p not in self._img_cache:
                self._img_cache[p] = cv2.imread(p, cv2.IMREAD_COLOR)

    def __len__(self) -> int:
        return len(self.samples)

    def __getitem__(self, idx: int) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        s = self.samples[idx]
        bgr = self._img_cache[s["img_path"]]
        rng = random.Random(torch.randint(0, 2**31 - 1, (1,)).item()) if self.augment else None
        rgb = crop_base_patch(
            bgr, s["bx"], s["by"], s["sw"], s["sh"],
            jitter_cm=(0.8 if self.augment else 0.0), rng=rng,
        )
        if self.augment and rng is not None:
            if rng.random() < 0.5:
                rgb = rgb[:, ::-1, :].copy()
            if rng.random() < 0.25:
                rgb = rgb[::-1, :, :].copy()
            k_rot = rng.choice([0, 0, 1, 3])
            if k_rot:
                rgb = np.rot90(rgb, k_rot).copy()
            if rng.random() < 0.7:
                rgb = np.clip(rgb.astype(np.float32) * rng.uniform(0.85, 1.15) + rng.uniform(-15, 15), 0, 255).astype(np.uint8)
        x = (rgb.astype(np.float32).transpose(2, 0, 1) / 255.0 - IMAGENET_MEAN) / IMAGENET_STD
        aux = s["aux"].copy()
        if self.augment and rng is not None:
            aux[0] = float(np.clip(aux[0] + rng.uniform(-0.05, 0.05), 0.0, 1.0))
        return torch.from_numpy(x), torch.from_numpy(aux), torch.tensor(float(s["is_cut"]), dtype=torch.float32)


def _load_r5_roots_for_pool(pool_dir: Path, items: Sequence[Dict[str, Any]]) -> Dict[str, List[Dict[str, Any]]]:
    meta_dir = pool_dir / "labels_meta"
    out: Dict[str, List[Dict[str, Any]]] = {}
    for it in items:
        mp = meta_dir / f"{it['stem']}.json"
        if mp.is_file():
            refs = json.loads(mp.read_text(encoding="utf-8")).get("ref_boxes", [])
            out[it["stem"]] = [b for b in refs if int(b["cls"]) == 7]
        else:
            out[it["stem"]] = []
    return out


def _predict_r5_roots_batch(img_paths: Sequence[str], r5_pt: Path) -> Dict[str, List[Dict[str, Any]]]:
    from ultralytics import YOLO

    model = YOLO(str(r5_pt))
    out: Dict[str, List[Dict[str, Any]]] = {}
    for i in range(0, len(img_paths), 8):
        chunk = list(img_paths[i : i + 8])
        preds = model.predict(chunk, imgsz=1280, conf=0.28, iou=0.60, verbose=False, device=0)
        for p_s, r in zip(chunk, preds):
            h_i, w_i = r.orig_shape[:2]
            rts = []
            if r.boxes is not None and len(r.boxes) > 0:
                for (x1, y1, x2, y2), c, cf in zip(r.boxes.xyxy.cpu().numpy(), r.boxes.cls.cpu().numpy().astype(int), r.boxes.conf.cpu().numpy()):
                    if c == 7:
                        rts.append({"x1": float(x1 / w_i), "y1": float(y1 / h_i), "x2": float(x2 / w_i), "y2": float(y2 / h_i), "conf": float(cf)})
            out[p_s] = rts
    return out


@torch.no_grad()
def apply_base_classifier(
    base_cls: PackeraStemBaseClassifier,
    img_path: str,
    stems: List[Dict[str, Any]],
    r5_roots: Sequence[Dict[str, Any]],
    sw_cm: Optional[float],
    sh_cm: Optional[float],
    device: torch.device,
    *,
    cut_thresh: float = 0.50,
) -> List[Dict[str, Any]]:
    """Re-classify each traced stem (`stem_intact` vs `stem_cut`) using full-res BASE crop + R5 roots."""
    if not stems:
        return stems
    bgr = cv2.imread(img_path, cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0:
        return stems
    xs, auxs = [], []
    for st in stems:
        bx, by = float(st["pts"][0][0]), float(st["pts"][0][1])
        rgb = crop_base_patch(bgr, bx, by, sw_cm, sh_cm)
        x = (rgb.astype(np.float32).transpose(2, 0, 1) / 255.0 - IMAGENET_MEAN) / IMAGENET_STD
        xs.append(x)
        auxs.append(compute_base_aux_feats(bx, by, r5_roots, sw_cm, sh_cm))
    xt = torch.from_numpy(np.stack(xs)).to(device)
    at = torch.from_numpy(np.stack(auxs)).to(device)
    # 2x flip TTA on crop
    p0 = torch.sigmoid(base_cls(xt, at))
    p1 = torch.sigmoid(base_cls(torch.flip(xt, dims=[3]), at))
    probs_cut = (0.5 * (p0 + p1)).cpu().numpy().tolist()

    out = []
    for st, pc in zip(stems, probs_cut):
        st2 = dict(st)
        st2["cut_prob_stage2"] = round(float(pc), 4)
        st2["cls"] = 1 if float(pc) >= cut_thresh else 0
        out.append(st2)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description="Train Stage 2 full-res BASE intact-vs-cut classifier & evaluate end-to-end.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--reserve-json", type=Path, default=DEFAULT_RESERVE)
    ap.add_argument("--models-dir", type=Path, default=DEFAULT_MODELS)
    ap.add_argument("--r5-pt", type=Path, default=DEFAULT_R5_PT)
    ap.add_argument("--epochs", type=int, default=35)
    ap.add_argument("--batch", type=int, default=24)
    args = ap.parse_args()

    torch.manual_seed(42); np.random.seed(42); random.seed(42)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    out_dir = args.models_dir / "v1_base_cls"
    out_dir.mkdir(parents=True, exist_ok=True)

    tr_items, va_items = load_verified_split(args.pool_dir, args.reserve_json, val_frac=0.20)
    r5_map = _load_r5_roots_for_pool(args.pool_dir, tr_items + va_items)

    def _to_samples(items: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
        out = []
        for it in items:
            rts = r5_map.get(it["stem"], [])
            sw, sh = it.get("sheet_w_cm"), it.get("sheet_h_cm")
            for st in it["stems"]:
                bx, by = float(st["pts"][0][0]), float(st["pts"][0][1])
                out.append({
                    "stem": it["stem"], "img_path": it["img_jpg"], "sw": sw, "sh": sh,
                    "bx": bx, "by": by, "is_cut": 1 if int(st["cls"]) == 1 else 0,
                    "aux": compute_base_aux_feats(bx, by, rts, sw, sh),
                })
        return out

    tr_s, va_s = _to_samples(tr_items), _to_samples(va_items)
    n_tr_cut = sum(s["is_cut"] for s in tr_s)
    n_va_cut = sum(s["is_cut"] for s in va_s)
    print(f"Stage 2 BaseCls samples: train={len(tr_s)} (cut={n_tr_cut}) | val={len(va_s)} (cut={n_va_cut})", flush=True)

    # Balanced sampling so cut bases are seen 40% of the time without overwhelming intact
    w_s = [4.0 if s["is_cut"] else 1.0 for s in tr_s]
    sampler = WeightedRandomSampler(w_s, num_samples=len(tr_s) * 2, replacement=True)
    dl_tr = DataLoader(BaseCropDataset(tr_s, augment=True), batch_size=args.batch, sampler=sampler, num_workers=4, pin_memory=True)
    dl_va = DataLoader(BaseCropDataset(va_s, augment=False), batch_size=args.batch, shuffle=False, num_workers=2, pin_memory=True)

    cls_m = PackeraStemBaseClassifier(pretrained=True).to(device)
    opt = torch.optim.AdamW([
        {"params": cls_m.backbone.parameters(), "lr": 1.5e-4},
        {"params": list(cls_m.aux_mlp.parameters()) + list(cls_m.head.parameters()), "lr": 1e-3},
    ], weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=args.epochs, eta_min=1e-5)

    best_f1, best_th_gt, best_pt = -1.0, 0.5, out_dir / "best_base_cls.pt"
    t0 = time.time()
    for ep in range(1, args.epochs + 1):
        cls_m.train()
        for xb, ab, yb in dl_tr:
            xb, ab, yb = xb.to(device), ab.to(device), yb.to(device)
            opt.zero_grad(set_to_none=True)
            loss = F.binary_cross_entropy_with_logits(cls_m(xb, ab), yb)
            loss.backward()
            opt.step()
        sched.step()

        cls_m.eval()
        ys_true, ys_prob = [], []
        with torch.no_grad():
            for xb, ab, yb in dl_va:
                p = 0.5 * (torch.sigmoid(cls_m(xb.to(device), ab.to(device))) + torch.sigmoid(cls_m(torch.flip(xb.to(device), dims=[3]), ab.to(device))))
                ys_prob.extend(p.cpu().numpy().tolist())
                ys_true.extend(yb.numpy().tolist())
        y_t, y_p = np.asarray(ys_true), np.asarray(ys_prob)
        ep_best_f1, ep_best_th = -1.0, 0.5
        for th in (0.35, 0.45, 0.55, 0.65, 0.75):
            pr = (y_p >= th).astype(int)
            tp = int(((pr == 1) & (y_t == 1)).sum()); fp = int(((pr == 1) & (y_t == 0)).sum()); fn = int(((pr == 0) & (y_t == 1)).sum())
            f1 = (2 * tp) / max(2 * tp + fp + fn, 1)
            if f1 > ep_best_f1:
                ep_best_f1, ep_best_th = f1, th
        if ep_best_f1 >= best_f1:
            best_f1, best_th_gt = ep_best_f1, ep_best_th
            torch.save({"model": cls_m.state_dict(), "epoch": ep, "gt_val_cut_f1": best_f1, "cut_thresh": best_th_gt}, best_pt)
        if ep % 10 == 0 or ep == args.epochs:
            print(f"  BaseCls Ep {ep:2d}/{args.epochs} ({time.time()-t0:4.1f}s) | GT-base Val Cut F1={ep_best_f1:.3f} (best={best_f1:.3f} @th={best_th_gt:.2f})", flush=True)

    ck = torch.load(best_pt, map_location=device, weights_only=True)
    cls_m.load_state_dict(ck["model"])
    cls_m.eval()

    # Export Stage 2 ONNX
    m_cpu = PackeraStemBaseClassifier(pretrained=False).cpu().eval()
    m_cpu.load_state_dict(ck["model"])
    onnx_p = out_dir / "base_cls.onnx"
    torch.onnx.export(
        m_cpu, (torch.randn(1, 3, CROP_SIZE, CROP_SIZE), torch.randn(1, 3)), str(onnx_p),
        input_names=["crop", "aux"], output_names=["cut_logit"],
        dynamic_axes={"crop": {0: "batch"}, "aux": {0: "batch"}, "cut_logit": {0: "batch"}}, opset_version=17,
    )
    print(f"Exported Stage 2 ONNX -> {onnx_p} ({onnx_p.stat().st_size / 1e6:.1f} MB)", flush=True)

    # End-to-end Stage 1 + Stage 2 Evaluation on 24 held-out val sheets!
    cn_m, cn_ck = _load_model(args.models_dir / "v1_convnext_small" / "best_stemfield.pt", device)
    rn_m, _ = _load_model(args.models_dir / "v1_resnet50" / "best_stemfield.pt", device)
    in_h, in_w = int(cn_ck["in_h"]), int(cn_ck["in_w"])

    cn_lg = {it["stem"]: predict_field_logits([cn_m], it["img_jpg"], device, in_h=in_h, in_w=in_w, tta_flip=True) for it in va_items}
    rn_lg = {it["stem"]: predict_field_logits([rn_m], it["img_jpg"], device, in_h=in_h, in_w=in_w, tta_flip=True) for it in va_items}
    ens_lg = {st: (0.65 * cn_lg[st][0] + 0.35 * rn_lg[st][0], cn_lg[st][1]) for st in cn_lg}

    e2e_res: Dict[str, Any] = {}
    e2e_pmaps: Dict[str, Dict[str, List[Dict[str, Any]]]] = {}
    e2e_cfgs: Dict[str, Dict[str, float]] = {}
    for name, lmap in (("v1_convnext_small+basecls", cn_lg), ("v1_ens65_35+basecls", ens_lg)):
        best_ev, best_pm, best_cfg, best_obj = None, {}, {}, -1.0
        for bth in (0.20, 0.24, 0.28):
            for ath in (0.22, 0.26, 0.30):
                raw_pm = {
                    it["stem"]: trace_stems_from_field(lmap[it["stem"]][0], lmap[it["stem"]][1], it.get("sheet_w_cm"), it.get("sheet_h_cm"), base_thresh=bth, apex_thresh=ath)
                    for it in va_items
                }
                for cth in (0.45, 0.55, 0.65):
                    pm2 = {
                        it["stem"]: apply_base_classifier(cls_m, it["img_jpg"], raw_pm[it["stem"]], r5_map.get(it["stem"], []), it.get("sheet_w_cm"), it.get("sheet_h_cm"), device, cut_thresh=cth)
                        for it in va_items
                    }
                    ev = score_predictions_on_val(va_items, pm2)
                    obj = ev["stem_det"]["f1"] + 0.35 * ev["stem_cut"]["f1"] + 0.20 * ev["stem_intact"]["f1"]
                    if obj > best_obj:
                        best_obj, best_ev, best_pm, best_cfg = obj, ev, pm2, {"base_thresh": bth, "apex_thresh": ath, "cut_thresh": cth}
        assert best_ev is not None
        best_ev["decode_cfg"] = best_cfg
        e2e_res[name], e2e_pmaps[name], e2e_cfgs[name] = best_ev, best_pm, best_cfg
        print(
            f"  {name:<26} | Det F1={best_ev['stem_det']['f1']:.4f} (P={best_ev['stem_det']['precision']:.3f} R={best_ev['stem_det']['recall']:.3f}) | "
            f"Intact F1={best_ev['stem_intact']['f1']:.4f} Cut F1={best_ev['stem_cut']['f1']:.4f} ClsAcc={best_ev['matched_cls_acc']:.3f} | "
            f"MAE={best_ev['length_mae_cm']}cm Med={best_ev['length_median_ae_cm']}cm r={best_ev['length_pearson_r']} | "
            f"Base={best_ev['base_err_med_cm']}cm Apex={best_ev['apex_err_med_cm']}cm Bent={best_ev['bent_stem_acc']:.3f}",
            flush=True,
        )

    winner = max(e2e_res.keys(), key=lambda k: e2e_res[k]["stem_det"]["f1"] + 0.35 * e2e_res[k]["stem_cut"]["f1"] + 0.20 * e2e_res[k]["stem_intact"]["f1"])
    _render_val_plate(va_items, e2e_pmaps[winner], e2e_res[winner], winner, args.models_dir / "plate_val_stemfield_v1.png")

    # Re-run untouched 114-sheet unseen reserve with winning Stage 1 + Stage 2!
    reserve = json.loads(args.reserve_json.read_text(encoding="utf-8"))
    s2c_raw = json.loads(DEFAULT_STEM_MAP.read_text(encoding="utf-8")) if DEFAULT_STEM_MAP.is_file() else {}
    c2s = {(v if isinstance(v, str) else str(v.get("catalogNumber") or k)).strip(): k for k, v in s2c_raw.items()}
    lcon = open_sqlite_readonly(DEFAULT_LM3_DB)
    lm3_by_stem = {str(r[0]): r[1:] for r in lcon.execute("SELECT image_stem, working_path, original_path, width, height, cf_px_per_cm, cf_source FROM specimen;").fetchall()}
    lcon.close()
    pcon = open_sqlite_readonly(DEFAULT_DB)
    old_ht = {str(c).strip(): float(h) for c, h in pcon.execute("SELECT catalogNumber, MAX(plant_height_cm) FROM plant_individuals WHERE plant_height_cm IS NOT NULL GROUP BY catalogNumber;").fetchall()}
    pcon.close()
    cal_set = {s.lower() for s in _CALIBRATED_SCALE_SOURCES}

    unseen_list = []
    for sp in sorted(reserve.keys()):
        for it in reserve[sp]:
            cat = str(it["catalogNumber"]).strip()
            row = lm3_by_stem.get(c2s.get(cat, cat))
            img_p, sw_cm, sh_cm = None, None, None
            if row is not None:
                wp, op, w, h, cf, cf_src = row
                for cand in (wp, op, it.get("image_path")):
                    if cand and Path(str(cand)).is_file():
                        img_p = Path(str(cand)); break
                if cf and float(cf) > 0 and str(cf_src or "").lower() in cal_set and w and h:
                    sw_c, sh_c = float(w) / float(cf), float(h) / float(cf)
                    if 15.0 <= sw_c <= 55.0 and 22.0 <= sh_c <= 70.0:
                        sw_cm, sh_cm = sw_c, sh_c
            if img_p is None and it.get("image_path") and Path(str(it["image_path"])).is_file():
                img_p = Path(str(it["image_path"]))
            if img_p is not None and cv2.imread(str(img_p), cv2.IMREAD_COLOR) is not None:
                unseen_list.append((sp, cat, str(img_p), sw_cm, sh_cm))

    r5_unseen = _predict_r5_roots_batch([x[2] for x in unseen_list], args.r5_pt)
    w_cfg = e2e_cfgs[winner]
    by_sp_new, by_sp_old, by_sp_cnt = {}, {}, {}
    n_int = n_cut = n_bent = n_multi = 0
    sample_vis = []
    for sp, cat, ip_s, sw_cm, sh_cm in unseen_list:
        if "ens" in winner:
            lc, mt = predict_field_logits([cn_m], ip_s, device, in_h=in_h, in_w=in_w, tta_flip=True)
            lr, _ = predict_field_logits([rn_m], ip_s, device, in_h=in_h, in_w=in_w, tta_flip=True)
            lg = 0.65 * lc + 0.35 * lr
        else:
            lg, mt = predict_field_logits([cn_m], ip_s, device, in_h=in_h, in_w=in_w, tta_flip=True)
        prs_raw = trace_stems_from_field(lg, mt, sw_cm, sh_cm, base_thresh=w_cfg["base_thresh"], apex_thresh=w_cfg["apex_thresh"])
        prs = apply_base_classifier(cls_m, ip_s, prs_raw, r5_unseen.get(ip_s, []), sw_cm, sh_cm, device, cut_thresh=w_cfg["cut_thresh"])
        c_sp = by_sp_cnt.setdefault(sp, Counter())
        c_sp["sheets"] += 1
        if len(prs) >= 2:
            n_multi += 1; c_sp["multi_sheets"] += 1
        int_cm = []
        for p in prs:
            if int(p["cls"]) == 0:
                n_int += 1; c_sp["intact"] += 1
                if p.get("arc_cm") is not None:
                    int_cm.append(float(p["arc_cm"]))
            else:
                n_cut += 1; c_sp["cut"] += 1
            if p.get("is_bent_stem"):
                n_bent += 1
        if int_cm:
            by_sp_new.setdefault(sp, []).append(max(int_cm))
        if cat in old_ht:
            by_sp_old.setdefault(sp, []).append(old_ht[cat])
        if len(sample_vis) < 12 and sum(1 for x in sample_vis if x[0] == sp) == 0 and prs:
            sample_vis.append((sp, cat, ip_s, prs))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 4, figsize=(16, 15.5), dpi=300)
    for i, ax in enumerate(axes.ravel()):
        if i >= len(sample_vis):
            ax.axis("off"); continue
        sp, cat, ip_s, prs = sample_vis[i]
        rgb = cv2.cvtColor(cv2.imread(ip_s, cv2.IMREAD_COLOR), cv2.COLOR_BGR2RGB)
        ni = sum(1 for s in prs if int(s["cls"]) == 0)
        _draw_stems_on_ax(ax, rgb, prs, f"{sp.replace('Packera ', 'P. ')} {cat} (I:{ni} C:{len(prs) - ni})")
    fig.suptitle(f"Untouched 114-Sheet Unseen Reserve ({winner}): {n_int} intact, {n_cut} cut, {n_bent} bent, {n_multi}/{len(unseen_list)} multi-stem", fontsize=10.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.985)); fig.savefig(args.models_dir / "plate_unseen_stemfield_v1.png", dpi=300); plt.close(fig)

    sp_table = {
        sp: {
            **dict(by_sp_cnt[sp]),
            "new_max_stem_med_cm": round(float(np.median(by_sp_new[sp])), 1) if sp in by_sp_new else None,
            "new_max_stem_mean_cm": round(float(np.mean(by_sp_new[sp])), 1) if sp in by_sp_new else None,
            "old_geodesic_med_cm": round(float(np.median(by_sp_old[sp])), 1) if sp in by_sp_old else None,
        }
        for sp in sorted(by_sp_cnt.keys())
    }
    summary = {
        "winner": winner,
        "gt_base_cls_val_cut_f1": round(float(best_f1), 4),
        "val_e2e_comparison": e2e_res,
        "unseen_114_reserve": {
            "n_readable_unseen_sheets": len(unseen_list), "total_intact_stems": n_int, "total_cut_stems": n_cut,
            "total_bent_stems": n_bent, "multi_stem_sheets": n_multi, "by_species": sp_table,
        },
    }
    atomic_write_text(args.models_dir / "benchmark_stemfield_v1_e2e.json", json.dumps(summary, indent=2))
    print("Saved Stage1+Stage2 benchmark ->", args.models_dir / "benchmark_stemfield_v1_e2e.json", flush=True)


if __name__ == "__main__":
    main()
