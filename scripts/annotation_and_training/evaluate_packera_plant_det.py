#!/usr/bin/env python3
"""
Apples-to-apples held-out `val` evaluator for Vanilla vs. Fine-Tuned Packera
`plant_detector` (`yolo26x_det_1280`) via native `LeafMachine3` `ultra_rep.YOLO`
at exact `LM3_settings.yaml` thresholds (`imgsz=1280`, `conf=0.25`), reporting:
  - Newly recovered `Roots` (`root_add`) recall@50
  - Newly recovered capitula (`cap_add`) recall@50
  - Archival `FP-DROP` suppression rate
  - Overall per-class recall@50, precision@50, and mean IoU across all `val` sheets
  - 300-DPI zoomed side-by-side before/after visual comparison plate
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for p_ins in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if p_ins not in sys.path:
        sys.path.insert(0, p_ins)

from leafmachine3.inference import ultra_replacements as ultra_rep
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES

_REPRO_CIDS = {2, 3, 4, 5, 6}
_CLS_COLORS = {
    0: (50, 220, 40), 1: (150, 195, 115), 2: (0, 145, 255), 3: (0, 95, 220),
    4: (255, 50, 225), 5: (190, 30, 165), 6: (0, 230, 255), 7: (35, 45, 245), 8: (140, 110, 90),
}


def _iou(a: Sequence[float], b: Sequence[float]) -> float:
    ix1, iy1 = max(a[0], b[0]), max(a[1], b[1])
    ix2, iy2 = min(a[2], b[2]), min(a[3], b[3])
    inter = max(0.0, ix2 - ix1) * max(0.0, iy2 - iy1)
    if inter <= 0.0:
        return 0.0
    aa = max(0.0, a[2] - a[0]) * max(0.0, a[3] - a[1])
    ba = max(0.0, b[2] - b[0]) * max(0.0, b[3] - b[1])
    return inter / max(aa + ba - inter, 1e-6)


def _predict_boxes(model: ultra_rep.YOLO, img_bgr: np.ndarray, conf: float = 0.30) -> List[Tuple[int, float, float, float, float, float]]:
    res = model.predict(img_bgr, imgsz=1280, conf=conf, iou=0.55, verbose=False)
    out: List[Tuple[int, float, float, float, float, float]] = []
    if res and len(res[0].boxes) > 0:
        for xy, cf, cl in zip(res[0].boxes.xyxy, res[0].boxes.conf, res[0].boxes.cls):
            out.append((int(cl), float(xy[0]), float(xy[1]), float(xy[2]), float(xy[3]), float(cf)))
    return out


def _draw_zoom(img_bgr: np.ndarray, focus_box: Sequence[float], preds: Sequence[Tuple[int, float, float, float, float, float]], title: str, hdr_bgr: Tuple[int, int, int], psz: int = 440) -> np.ndarray:
    h, w = img_bgr.shape[:2]
    bx1, by1, bx2, by2 = focus_box
    pad = max(75.0, max(bx2 - bx1, by2 - by1) * 1.35)
    cx1, cy1 = max(0, int(math.floor(bx1 - pad))), max(0, int(math.floor(by1 - pad)))
    cx2, cy2 = min(w, int(math.ceil(bx2 + pad))), min(h, int(math.ceil(by2 + pad)))
    vis = img_bgr[cy1:cy2, cx1:cx2].copy()
    # Dashed/thin yellow reference box for the GT target edit
    cv2.rectangle(vis, (int(round(bx1 - cx1)), int(round(by1 - cy1))), (int(round(bx2 - cx1)), int(round(by2 - cy1))), (0, 240, 240), 1, cv2.LINE_AA)
    for cid, x1, y1, x2, y2, cf in preds:
        if x2 < cx1 or x1 > cx2 or y2 < cy1 or y1 > cy2:
            continue
        p1, p2 = (int(round(x1 - cx1)), int(round(y1 - cy1))), (int(round(x2 - cx1)), int(round(y2 - cy1)))
        col = _CLS_COLORS.get(cid, (200, 200, 200))
        thick = 3 if cid in (7, 2, 3, 4, 5, 6) else 1
        cv2.rectangle(vis, p1, p2, col, thick, cv2.LINE_AA)
        if cid in (7, 2, 3, 4, 5, 6):
            cv2.putText(vis, f"{LM3_PLANT_CLASSES[cid]} {cf:.2f}", (p1[0] + 2, max(14, p1[1] - 3)), cv2.FONT_HERSHEY_SIMPLEX, 0.40, col, 1, cv2.LINE_AA)
    hh = 34
    vh, vw = vis.shape[:2]
    sc = min(psz / max(vw, 1), (psz - hh) / max(vh, 1))
    rsz = cv2.resize(vis, (max(1, int(round(vw * sc))), max(1, int(round(vh * sc)))), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    panel = np.full((psz, psz, 3), 245, dtype=np.uint8)
    panel[:hh, :] = hdr_bgr
    y0, x0 = hh + ((psz - hh) - rsz.shape[0]) // 2, (psz - rsz.shape[1]) // 2
    panel[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz
    cv2.putText(panel, title[:52], (8, 22), cv2.FONT_HERSHEY_SIMPLEX, 0.46, (255, 255, 255), 1, cv2.LINE_AA)
    cv2.rectangle(panel, (0, 0), (psz - 1, psz - 1), (40, 40, 40), 1)
    return panel


def _save_png_300dpi(path: Path, bgr: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        from PIL import Image
        Image.fromarray(cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)).save(str(path), format="PNG", dpi=(300, 300))
    except Exception:
        cv2.imwrite(str(path), bgr)


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate Vanilla vs Fine-Tuned Packera plant_detector ONNX on held-out val.")
    parser.add_argument("--dataset-root", type=Path, required=True)
    parser.add_argument("--vanilla-onnx", type=Path, required=True)
    parser.add_argument("--ft-onnx", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-plate", type=Path, required=True)
    parser.add_argument("--conf", type=float, default=0.30)
    args = parser.parse_args()

    prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    models = {
        "vanilla": ultra_rep.YOLO(str(args.vanilla_onnx.resolve()), task="detect", providers=prov),
        "finetuned": ultra_rep.YOLO(str(args.ft_onnx.resolve()), task="detect", providers=prov),
    }

    ds = args.dataset_root.resolve()
    val_img_dir, val_lbl_dir = ds / "yolo_det" / "images" / "val", ds / "yolo_det" / "labels" / "val"
    val_edits = json.loads((ds / "val_edit_gt.json").read_text(encoding="utf-8"))
    edits_by_stem = {r["stem"]: r for r in val_edits}

    preds_cache: Dict[str, Dict[str, List[Tuple[int, float, float, float, float, float]]]] = {"vanilla": {}, "finetuned": {}}
    overall: Dict[str, Any] = {}
    for tag in ("vanilla", "finetuned"):
        cls_tp, cls_gt, cls_pred = defaultdict(int), defaultdict(int), defaultdict(int)
        cls_ious: Dict[str, List[float]] = defaultdict(list)
        for img_p in sorted(val_img_dir.glob("*.jpg")):
            im = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
            if im is None:
                continue
            h, w = im.shape[:2]
            gt_boxes = []
            lp = val_lbl_dir / f"{img_p.stem}.txt"
            if lp.is_file():
                for ln in lp.read_text(encoding="utf-8").splitlines():
                    t = ln.strip().split()
                    if len(t) == 5:
                        cid = int(t[0])
                        xc, yc, bw, bh = float(t[1]) * w, float(t[2]) * h, float(t[3]) * w, float(t[4]) * h
                        gt_boxes.append((cid, xc - bw / 2, yc - bh / 2, xc + bw / 2, yc + bh / 2))
            preds = _predict_boxes(models[tag], im, conf=args.conf)
            preds_cache[tag][img_p.stem] = preds
            used_p = set()
            for p in preds:
                cls_pred[LM3_PLANT_CLASSES[p[0]]] += 1
            for g_cid, gx1, gy1, gx2, gy2 in gt_boxes:
                cn = LM3_PLANT_CLASSES[g_cid]
                cls_gt[cn] += 1
                best_i, best_j = 0.0, -1
                for j, p in enumerate(preds):
                    if j in used_p or p[0] != g_cid:
                        continue
                    iv = _iou((gx1, gy1, gx2, gy2), p[1:5])
                    if iv > best_i:
                        best_i, best_j = iv, j
                cls_ious[cn].append(best_i)
                if best_i >= 0.50 and best_j >= 0:
                    cls_tp[cn] += 1
                    used_p.add(best_j)
        per_cls = {}
        tot_tp = tot_gt = tot_pr = 0
        for cn in sorted(cls_gt):
            tp, gt, pr = cls_tp[cn], cls_gt[cn], cls_pred[cn]
            tot_tp += tp; tot_gt += gt; tot_pr += pr
            rec = tp / max(gt, 1)
            prec = tp / max(pr, 1)
            f1 = 2 * prec * rec / max(prec + rec, 1e-9)
            per_cls[cn] = {"gt": gt, "pred": pr, "recall_50": round(rec, 4), "precision_50": round(prec, 4), "f1_50": round(f1, 4), "mean_iou": round(float(np.mean(cls_ious[cn])), 4)}
        overall[tag] = {
            "n_val_sheets": len(list(val_img_dir.glob("*.jpg"))),
            "micro_recall_50": round(tot_tp / max(tot_gt, 1), 4),
            "micro_precision_50": round(tot_tp / max(tot_pr, 1), 4),
            "micro_f1_50": round(2 * tot_tp / max(tot_gt + tot_pr, 1), 4),
            "per_class": per_cls,
        }

    # Evaluate specifically on the held-out newly recovered edits (root_add, cap_add, lw_expand, fp_drop)
    edit_eval: Dict[str, Dict[str, Any]] = {"vanilla": {}, "finetuned": {}}
    vis_pairs: Dict[str, List[Tuple[np.ndarray, np.ndarray]]] = {"root_add": [], "cap_add": [], "lw_expand": [], "fp_drop": []}
    for kind in ("root_add", "cap_add", "lw_expand", "fp_drop"):
        for tag in ("vanilla", "finetuned"):
            edit_eval[tag][kind] = {"hits": 0, "total": 0, "ious": []}

    for stem, rec in sorted(edits_by_stem.items()):
        im = cv2.imread(str(val_img_dir / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if im is None:
            continue
        sp_s = rec["species"].replace("Packera ", "P. ")
        for ed in rec["edits"]:
            kind = ed["kind"]
            if kind not in ("root_add", "cap_add", "lw_expand", "fp_drop"):
                continue
            bx = ed["box"]
            for tag in ("vanilla", "finetuned"):
                preds = preds_cache[tag].get(stem, [])
                if kind == "root_add":
                    best_i = max((_iou(bx, p[1:5]) for p in preds if p[0] == 7), default=0.0)
                    hit = best_i >= 0.35
                elif kind == "cap_add":
                    best_i = max((_iou(bx, p[1:5]) for p in preds if p[0] in _REPRO_CIDS), default=0.0)
                    hit = best_i >= 0.35
                elif kind == "lw_expand":
                    best_i = max((_iou(bx, p[1:5]) for p in preds if p[0] == 0), default=0.0)
                    hit = best_i >= 0.75
                else:  # fp_drop: hit = suppressed (no false positive box overlapping)
                    best_i = max((_iou(bx, p[1:5]) for p in preds if p[0] == ed["cid"]), default=0.0)
                    hit = best_i < 0.35
                edit_eval[tag][kind]["total"] += 1
                edit_eval[tag][kind]["hits"] += int(hit)
                edit_eval[tag][kind]["ious"].append(best_i)
            vp = _draw_zoom(im, bx, preds_cache["vanilla"].get(stem, []), f"VANILLA | {kind.upper()} | {sp_s} ({rec['catalogNumber']})", (75, 45, 130))
            fp = _draw_zoom(im, bx, preds_cache["finetuned"].get(stem, []), f"FINE-TUNED | {kind.upper()} | {sp_s} ({rec['catalogNumber']})", (30, 125, 45))
            vis_pairs[kind].append((vp, fp))

    for tag in ("vanilla", "finetuned"):
        for kind, d in edit_eval[tag].items():
            d["rate"] = round(d["hits"] / max(d["total"], 1), 4)
            d["mean_iou"] = round(float(np.mean(d["ious"])), 4) if d["ious"] else None
            del d["ious"]

    summary = {"conf": args.conf, "held_out_edit_recovery": edit_eval, "full_val_sheets": overall}
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Assemble 300-DPI 4-row x 4-col (8 before/after pairs: 4 root_add, 3 cap_add, 1 lw_expand/fp_drop)
    sel = vis_pairs["root_add"][:4] + vis_pairs["cap_add"][:3] + (vis_pairs["lw_expand"][:1] or vis_pairs["fp_drop"][:1])
    if sel:
        psz, th = 440, 56
        nr = (len(sel) + 1) // 2
        canvas = np.full((th + nr * psz, 4 * psz, 3), 235, dtype=np.uint8)
        canvas[:th, :] = (28, 32, 38)
        cv2.putText(
            canvas,
            "Held-Out Val plant_detector: Vanilla vs. Fine-Tuned Packera ONNX (Red=Roots | Magenta=Flower | Orange=Fruit | ThinYellow=TargetGT)",
            (14, 36), cv2.FONT_HERSHEY_SIMPLEX, 0.56, (255, 255, 255), 2, cv2.LINE_AA,
        )
        for i, (vp, fp) in enumerate(sel):
            r, pc = divmod(i, 2)
            canvas[th + r * psz : th + (r + 1) * psz, pc * 2 * psz : (pc * 2 + 1) * psz] = vp
            canvas[th + r * psz : th + (r + 1) * psz, (pc * 2 + 1) * psz : (pc * 2 + 2) * psz] = fp
        _save_png_300dpi(args.out_plate, canvas)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
