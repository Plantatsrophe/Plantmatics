#!/usr/bin/env python3
"""
Apples-to-apples Round 2 vs. Round 4 `plant_detector` ONNX benchmark across:
  1. Pure human-verified whole-sheet val (`12` sheets across all 6 target species):
     Leaf_WHOLE Precision/Recall/F1/IoU, Leaf_PARTIAL Precision/Recall/F1,
     false-positive Leaf_WHOLE & Leaf_PARTIAL counts, and nested-sublobe count.
  2. Entire-leaved Round 2 replay val (`30` sheets):
     Non-regression guards on Roots Recall/F1, Capitula F1, and entire Leaf_WHOLE F1/IoU.
  3. Completely untouched unseen test reserve (`70` sheets across all 6 target species):
     Leaf_WHOLE counts, % P. millefolia sheets with >= 1 Leaf_WHOLE, Leaf_PARTIAL counts,
     and nested-lobe counts, plus crisp side-by-side full-sheet visual comparison plates.

Run under `LeafMachine3/.venv/bin/python` (GPU ONNX Runtime).
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from scripts.annotation_and_training.build_packera_plant_det_dataset import _save_png_300dpi
from scripts.annotation_and_training.evaluate_packera_dissected_det import _match_f1, _predict_boxes
from scripts.annotation_and_training.packera_plant_det_miner import _REPRO_CIDS, _iou
from scripts.annotation_and_training.stage_packera_r4_whole_sheet_pool import _count_nested_lw_pairs


def _load_yolo_gt_px(lbl_path: Path, w: int, h: int) -> List[Tuple[int, List[float]]]:
    out: List[Tuple[int, List[float]]] = []
    if not lbl_path.is_file():
        return out
    for line in lbl_path.read_text(encoding="utf-8").splitlines():
        p = line.strip().split()
        if len(p) < 5:
            continue
        cid = int(float(p[0]))
        cx, cy, bw, bh = map(float, p[1:5])
        out.append((cid, [(cx - 0.5 * bw) * w, (cy - 0.5 * bh) * h, (cx + 0.5 * bw) * w, (cy + 0.5 * bh) * h]))
    return out


def _prf(tp: int, fp: int, fn: int) -> Dict[str, Any]:
    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    f1 = 2.0 * prec * rec / max(prec + rec, 1e-9)
    return {"tp": tp, "fp": fp, "fn": fn, "precision": round(prec, 4), "recall": round(rec, 4), "f1": round(f1, 4)}


def _eval_split(
    model: ultra_rep.YOLO,
    yolo_dir: Path,
    manifest: Dict[str, Any],
    conf: float,
) -> Tuple[Dict[str, Any], Dict[str, List[Tuple[int, float, List[float]]]]]:
    val_img_dir = yolo_dir / "images" / "val"
    val_lbl_dir = yolo_dir / "labels" / "val"
    preds_cache: Dict[str, List[Tuple[int, float, List[float]]]] = {}

    # 1. Pure human-verified whole-sheet val
    lw_tp = lw_fp = lw_fn = 0
    lp_tp = lp_fp = lp_fn = 0
    lw_iou_sum = 0.0
    pred_nested_tot = gt_nested_tot = 0
    by_sp_lw: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0, 0])  # tp, fp, fn, pred_nested

    for it in manifest["human_val"]:
        stem, sp = it["stem"], it["species"]
        bgr = cv2.imread(str(val_img_dir / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        gt = _load_yolo_gt_px(val_lbl_dir / f"{stem}.txt", w, h)
        preds = _predict_boxes(model, bgr, conf=conf)
        preds_cache[stem] = preds

        gt_lw = [b for c, b in gt if c == 0]
        gt_lp = [b for c, b in gt if c == 1]
        pr_lw = [b for c, _, b in preds if c == 0]
        pr_lp = [b for c, _, b in preds if c == 1]

        tp0, fp0, fn0, miou0 = _match_f1(gt_lw, pr_lw, iou_thr=0.50)
        tp1, fp1, fn1, _ = _match_f1(gt_lp, pr_lp, iou_thr=0.50)
        lw_tp += tp0; lw_fp += fp0; lw_fn += fn0; lw_iou_sum += miou0 * tp0
        lp_tp += tp1; lp_fp += fp1; lp_fn += fn1

        pn = _count_nested_lw_pairs(pr_lw)
        gn = _count_nested_lw_pairs(gt_lw)
        pred_nested_tot += pn
        gt_nested_tot += gn
        by_sp_lw[sp][0] += tp0; by_sp_lw[sp][1] += fp0; by_sp_lw[sp][2] += fn0; by_sp_lw[sp][3] += pn

    # 2. Entire-leaved Round 2 replay non-regression guard
    rt_tp = rt_fp = rt_fn = 0
    rp_tp = rp_fp = rp_fn = 0
    elw_tp = elw_fp = elw_fn = 0
    elw_iou_sum = 0.0
    for it in manifest["replay_val"]:
        stem = it["stem"]
        bgr = cv2.imread(str(val_img_dir / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        gt = _load_yolo_gt_px(val_lbl_dir / f"{stem}.txt", w, h)
        preds = _predict_boxes(model, bgr, conf=conf)
        preds_cache[stem] = preds
        for cset, acc in (({7}, "rt"), (_REPRO_CIDS, "rp"), ({0}, "elw")):
            g_b = [b for c, b in gt if c in cset]
            p_b = [b for c, _, b in preds if c in cset]
            tp, fp, fn, miou = _match_f1(g_b, p_b, iou_thr=0.50)
            if acc == "rt":
                rt_tp += tp; rt_fp += fp; rt_fn += fn
            elif acc == "rp":
                rp_tp += tp; rp_fp += fp; rp_fn += fn
            else:
                elw_tp += tp; elw_fp += fp; elw_fn += fn; elw_iou_sum += miou * tp

    metrics = {
        "human_val_n": len(manifest["human_val"]),
        "human_lw": {**_prf(lw_tp, lw_fp, lw_fn), "mean_iou": round(lw_iou_sum / max(lw_tp, 1), 4)},
        "human_lp": _prf(lp_tp, lp_fp, lp_fn),
        "human_pred_nested_lw": pred_nested_tot,
        "human_gt_nested_lw": gt_nested_tot,
        "human_lw_by_species": {sp: {**_prf(v[0], v[1], v[2]), "nested": v[3]} for sp, v in sorted(by_sp_lw.items())},
        "replay_roots": _prf(rt_tp, rt_fp, rt_fn),
        "replay_capitula": _prf(rp_tp, rp_fp, rp_fn),
        "replay_entire_lw": {**_prf(elw_tp, elw_fp, elw_fn), "mean_iou": round(elw_iou_sum / max(elw_tp, 1), 4)},
    }
    return metrics, preds_cache


def _eval_unseen(
    model: ultra_rep.YOLO,
    reserve_obj: Dict[str, List[Dict[str, str]]],
    conf: float,
) -> Tuple[Dict[str, Any], Dict[str, List[Tuple[int, float, List[float]]]]]:
    out: Dict[str, Any] = {}
    preds_cache: Dict[str, List[Tuple[int, float, List[float]]]] = {}
    for sp, items in sorted(reserve_obj.items()):
        n_sh = n_with_lw = lw_tot = lp_tot = nested_tot = 0
        for it in items:
            p = Path(it["image_path"])
            if not p.is_file():
                continue
            bgr = cv2.imread(str(p), cv2.IMREAD_COLOR)
            if bgr is None:
                continue
            n_sh += 1
            preds = _predict_boxes(model, bgr, conf=conf)
            preds_cache[f"{sp}|{it['catalogNumber']}"] = preds
            lw = [b for c, _, b in preds if c == 0]
            lp = [b for c, _, b in preds if c == 1]
            if lw:
                n_with_lw += 1
            lw_tot += len(lw)
            lp_tot += len(lp)
            nested_tot += _count_nested_lw_pairs(lw)
        out[sp] = {
            "n_sheets": n_sh,
            "sheets_with_lw": n_with_lw,
            "lw_total": lw_tot,
            "lp_total": lp_tot,
            "nested_lw": nested_tot,
        }
    return out, preds_cache


def _draw_sheet_panel(
    bgr: np.ndarray,
    preds: List[Tuple[int, float, List[float]]],
    title: str,
    gt_lw: List[List[float]] | None = None,
    pw: int = 480,
    ph: int = 670,
) -> np.ndarray:
    h, w = bgr.shape[:2]
    vis = bgr.copy()
    thick = max(3, int(round(min(h, w) / 420)))
    # Orange = Leaf_PARTIAL, Green = Leaf_WHOLE, Cyan dashed-like thin = Human GT Leaf_WHOLE (if provided)
    for c, sc, b in preds:
        if c not in (0, 1):
            continue
        x1, y1, x2, y2 = [int(round(v)) for v in b]
        col = (0, 210, 0) if c == 0 else (0, 140, 255)
        cv2.rectangle(vis, (x1, y1), (x2, y2), col, thick + (1 if c == 0 else 0))
    if gt_lw:
        for b in gt_lw:
            x1, y1, x2, y2 = [int(round(v)) for v in b]
            cv2.rectangle(vis, (x1 - 3, y1 - 3), (x2 + 3, y2 + 3), (255, 235, 0), max(2, thick - 1))

    hdr = 52
    canvas = np.full((ph, pw, 3), 245, dtype=np.uint8)
    scale = min((pw - 10) / max(w, 1), (ph - hdr - 10) / max(h, 1))
    nw, nh = max(1, int(w * scale)), max(1, int(h * scale))
    res = cv2.resize(vis, (nw, nh), interpolation=cv2.INTER_AREA)
    ox, oy = (pw - nw) // 2, hdr + 5 + (ph - hdr - 10 - nh) // 2
    canvas[oy : oy + nh, ox : ox + nw] = res
    cv2.rectangle(canvas, (0, 0), (pw, hdr), (25, 32, 44), -1)
    cv2.putText(canvas, title[:56], (8, 33), cv2.FONT_HERSHEY_SIMPLEX, 0.50, (255, 255, 255), 1, cv2.LINE_AA)
    return canvas


def _render_comparison_plate(
    items: List[Tuple[str, Path, List[Tuple[int, float, List[float]]], List[Tuple[int, float, List[float]]], List[List[float]] | None]],
    banner: str,
    out_path: Path,
) -> None:
    if not items:
        return
    pw, ph, gap = 480, 670, 10
    pair_w = pw * 2 + gap
    pair_cols = 2
    n_rows = int(np.ceil(len(items) / pair_cols))
    bh = 62
    W = pair_cols * pair_w + (pair_cols + 1) * 16
    H = bh + n_rows * (ph + 14) + 16
    board = np.full((H, W, 3), 255, dtype=np.uint8)
    cv2.rectangle(board, (0, 0), (W, bh), (20, 26, 36), -1)
    cv2.putText(board, banner, (16, 40), cv2.FONT_HERSHEY_SIMPLEX, 0.72, (255, 255, 255), 2, cv2.LINE_AA)
    for idx, (label, img_p, p_r2, p_r4, gt_lw) in enumerate(items):
        bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        r2_lw = sum(1 for c, _, _ in p_r2 if c == 0)
        r2_lp = sum(1 for c, _, _ in p_r2 if c == 1)
        r4_lw = sum(1 for c, _, _ in p_r4 if c == 0)
        r4_lp = sum(1 for c, _, _ in p_r4 if c == 1)
        t_left = _draw_sheet_panel(bgr, p_r2, f"R2 | {label} ({r2_lw}W/{r2_lp}P)", gt_lw=gt_lw, pw=pw, ph=ph)
        t_right = _draw_sheet_panel(bgr, p_r4, f"R4 | {label} ({r4_lw}W/{r4_lp}P)", gt_lw=gt_lw, pw=pw, ph=ph)
        r, c = divmod(idx, pair_cols)
        x0 = 16 + c * (pair_w + 16)
        y0 = bh + 12 + r * (ph + 14)
        board[y0 : y0 + ph, x0 : x0 + pw] = t_left
        board[y0 : y0 + ph, x0 + pw + gap : x0 + pair_w] = t_right
    _save_png_300dpi(out_path, board)
    print(f"Saved visual plate -> {out_path}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Benchmark Round 2 vs Round 4 plant_detector ONNX.")
    ap.add_argument("--dataset-root", type=Path, required=True)
    ap.add_argument("--r2-onnx", type=Path, default=LM3_ROOT / "models" / "plant_detector" / "model.onnx")
    ap.add_argument("--r4-onnx", type=Path, required=True)
    ap.add_argument("--reserve-json", type=Path, default=PROJECT_ROOT / "data" / "annotations" / "packera_det_r4_batch1" / "unseen_test_reserve.json")
    ap.add_argument("--conf", type=float, default=0.30)
    ap.add_argument("--out-json", type=Path, required=True)
    ap.add_argument("--out-val-plate", type=Path, default=None)
    ap.add_argument("--out-unseen-plate", type=Path, default=None)
    args = ap.parse_args()

    manifest = json.loads((args.dataset_root / "r4_split_manifest.json").read_text(encoding="utf-8"))
    reserve_obj = json.loads(args.reserve_json.read_text(encoding="utf-8"))
    yolo_dir = args.dataset_root / "yolo_det"

    m_r2 = ultra_rep.YOLO(str(args.r2_onnx), task="detect")
    m_r4 = ultra_rep.YOLO(str(args.r4_onnx), task="detect")

    r2_val, r2_val_p = _eval_split(m_r2, yolo_dir, manifest, args.conf)
    r4_val, r4_val_p = _eval_split(m_r4, yolo_dir, manifest, args.conf)
    r2_uns, r2_uns_p = _eval_unseen(m_r2, reserve_obj, args.conf)
    r4_uns, r4_uns_p = _eval_unseen(m_r4, reserve_obj, args.conf)

    report = {"conf": args.conf, "r2_val": r2_val, "r4_val": r4_val, "r2_unseen": r2_uns, "r4_unseen": r4_uns}
    args.out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2), flush=True)

    if args.out_val_plate is not None:
        val_items = []
        for it in manifest["human_val"][:8]:
            stem = it["stem"]
            img_p = yolo_dir / "images" / "val" / f"{stem}.jpg"
            bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
            h, w = bgr.shape[:2]
            gt = _load_yolo_gt_px(yolo_dir / "labels" / "val" / f"{stem}.txt", w, h)
            gt_lw = [b for c, b in gt if c == 0]
            lbl = f"{it['species'].replace('Packera ', 'P. ')} {it['catalogNumber']}"
            val_items.append((lbl, img_p, r2_val_p.get(stem, []), r4_val_p.get(stem, []), gt_lw))
        _render_comparison_plate(
            val_items,
            "Held-Out Human-Verified Val: Round 2 vs Round 4 | Green=WHOLE | Orange=PARTIAL | Cyan=Human GT WHOLE",
            args.out_val_plate,
        )

    if args.out_unseen_plate is not None:
        uns_items = []
        for sp, take in (("Packera millefolia", 3), ("Packera dubia", 2), ("Packera glabella", 2), ("Packera tampicana", 1)):
            for it in reserve_obj.get(sp, [])[:take]:
                key = f"{sp}|{it['catalogNumber']}"
                lbl = f"{sp.replace('Packera ', 'P. ')} {it['catalogNumber']}"
                uns_items.append((lbl, Path(it["image_path"]), r2_uns_p.get(key, []), r4_uns_p.get(key, []), None))
        _render_comparison_plate(
            uns_items,
            "100% Untouched Unseen Sheets: Round 2 vs Round 4 | Green=Leaf_WHOLE | Orange=Leaf_PARTIAL",
            args.out_unseen_plate,
        )


if __name__ == "__main__":
    main()
