#!/usr/bin/env python3
"""
Apples-to-apples held-out validation benchmark comparing Round 2 `plant_detector`
ONNX vs. Round 3 dissected-leaf fine-tuned `plant_detector` ONNX across:
  1. Dissected-leaf edit targets (`lobe_expand` full-leaf IoU, `lobe_drop` nested
     sub-lobe FP suppression rate, `frond_promote` whole-frond recall).
  2. Sheet-level dissected-leaf health on held-out dissected sheets (nested-LW rate
     and *Packera millefolia* sheets with >= 1 `Leaf_WHOLE`).
  3. Non-regression guards on held-out Round 2 replay anchor sheets (`Roots` F1,
     `Capitula` F1, and entire-leaf `Leaf_WHOLE` F1/IoU).
Also renders a 300-DPI before/after visual comparison plate.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from scripts.annotation_and_training.build_packera_plant_det_dataset import _save_png_300dpi
from scripts.annotation_and_training.packera_plant_det_miner import (
    _REPRO_CIDS,
    _iou,
    _overlap_frac_of_a,
)


def _predict_boxes(model: ultra_rep.YOLO, img_bgr: np.ndarray, conf: float = 0.30) -> List[Tuple[int, float, List[float]]]:
    res = model.predict(img_bgr, imgsz=1280, conf=conf, iou=0.50, verbose=False)
    out: List[Tuple[int, float, List[float]]] = []
    if not res or len(res[0].boxes) == 0:
        return out
    for xy, cf, cl in zip(res[0].boxes.xyxy, res[0].boxes.conf, res[0].boxes.cls):
        out.append((int(cl), float(cf), [float(xy[0]), float(xy[1]), float(xy[2]), float(xy[3])]))
    return out


def _match_f1(
    gt_boxes: Sequence[Sequence[float]],
    pred_boxes: Sequence[Sequence[float]],
    iou_thr: float = 0.45,
) -> Tuple[int, int, int, float]:
    """Greedy IoU matching returning (tp, fp, fn, mean_tp_iou)."""
    used: set[int] = set()
    tp = 0
    ious: List[float] = []
    for pb in pred_boxes:
        best_j, best_i = -1, 0.0
        for j, gb in enumerate(gt_boxes):
            if j in used:
                continue
            iv = _iou(pb, gb)
            if iv >= iou_thr and iv > best_i:
                best_i = iv
                best_j = j
        if best_j >= 0:
            used.add(best_j)
            tp += 1
            ious.append(best_i)
    fp = len(pred_boxes) - tp
    fn = len(gt_boxes) - tp
    return tp, fp, fn, (float(np.mean(ious)) if ious else 0.0)


def _count_nested_lw(lw_boxes: Sequence[Sequence[float]]) -> int:
    n = 0
    for i, a in enumerate(lw_boxes):
        aa = max(1.0, (a[2] - a[0]) * (a[3] - a[1]))
        if any(
            i != j
            and _overlap_frac_of_a(a, b) >= 0.72
            and ((b[2] - b[0]) * (b[3] - b[1])) >= 1.65 * aa
            for j, b in enumerate(lw_boxes)
        ):
            n += 1
    return n


def evaluate_model(
    model: ultra_rep.YOLO,
    val_dir: Path,
    gt_data: Dict[str, Any],
    conf: float = 0.30,
) -> Tuple[Dict[str, Any], Dict[str, List[Tuple[int, float, List[float]]]]]:
    """Evaluate one ONNX checkpoint across held-out dissected edits and replay anchors."""
    preds_by_stem: Dict[str, List[Tuple[int, float, List[float]]]] = {}
    exp_ious, exp_hits = [], 0
    drop_total, drop_suppressed, drop_outer_kept = 0, 0, 0
    frond_total, frond_hits, frond_ious = 0, 0, []
    dissected_nested_lw, dissected_total_lw = 0, 0
    mill_sheets, mill_with_lw, mill_total_lw = 0, 0, 0

    for item in gt_data.get("edits", []):
        stem = item["stem"]
        img_p = val_dir / f"{stem}.jpg"
        if not img_p.is_file():
            continue
        bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        preds = _predict_boxes(model, bgr, conf=conf)
        preds_by_stem[stem] = preds
        lw_preds = [b for c, _, b in preds if c == 0]
        dissected_total_lw += len(lw_preds)
        dissected_nested_lw += _count_nested_lw(lw_preds)
        if item["species"] == "Packera millefolia":
            mill_sheets += 1
            mill_total_lw += len(lw_preds)
            if lw_preds:
                mill_with_lw += 1

        for ed in item["edits"]:
            kind = ed["kind"]
            tgt = ed["box"]
            if kind == "lobe_expand":
                best_i = max((_iou(pb, tgt) for pb in lw_preds), default=0.0)
                exp_ious.append(best_i)
                if best_i >= 0.50:
                    exp_hits += 1
            elif kind == "lobe_drop":
                outer_ok = any(_iou(pb, tgt) >= 0.50 for pb in lw_preds)
                if outer_ok:
                    drop_outer_kept += 1
                for db in ed.get("drop_boxes", []):
                    drop_total += 1
                    still_fired = any(_iou(pb, db) >= 0.50 for pb in lw_preds)
                    if not still_fired:
                        drop_suppressed += 1
            elif kind == "frond_promote":
                frond_total += 1
                best_i = max((_iou(pb, tgt) for pb in lw_preds), default=0.0)
                frond_ious.append(best_i)
                if best_i >= 0.45:
                    frond_hits += 1

    # Replay anchor non-regression metrics (Roots, Capitula, entire Leaf_WHOLE)
    rep_stats: Dict[str, List[float]] = {k: [0.0, 0.0, 0.0] for k in ("roots", "capitula", "entire_lw")}
    rep_lw_ious: List[float] = []
    for item in gt_data.get("replays", []):
        stem = item["stem"]
        img_p = val_dir / f"{stem}.jpg"
        if not img_p.is_file():
            continue
        bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        preds = _predict_boxes(model, bgr, conf=conf)
        preds_by_stem[stem] = preds
        base = item["base_dets"]
        groups = [
            ("roots", [d["box"] for d in base if d["cid"] == 7], [b for c, _, b in preds if c == 7]),
            ("capitula", [d["box"] for d in base if d["cid"] in _REPRO_CIDS], [b for c, _, b in preds if c in _REPRO_CIDS]),
            ("entire_lw", [d["box"] for d in base if d["cid"] == 0], [b for c, _, b in preds if c == 0]),
        ]
        for gk, gbs, pbs in groups:
            tp, fp, fn, miou = _match_f1(gbs, pbs, iou_thr=0.45)
            rep_stats[gk][0] += tp
            rep_stats[gk][1] += fp
            rep_stats[gk][2] += fn
            if gk == "entire_lw" and tp > 0:
                rep_lw_ious.append(miou)

    def _f1(tp: float, fp: float, fn: float) -> float:
        return float(2.0 * tp / max(1.0, 2.0 * tp + fp + fn))

    def _rec(tp: float, fn: float) -> float:
        return float(tp / max(1.0, tp + fn))

    n_drop_ed = sum(1 for it in gt_data.get("edits", []) for ed in it["edits"] if ed["kind"] == "lobe_drop")
    metrics = {
        "lobe_expand_n": len(exp_ious),
        "lobe_expand_recall50": round(exp_hits / max(1, len(exp_ious)), 4),
        "lobe_expand_mean_iou": round(float(np.mean(exp_ious)) if exp_ious else 0.0, 4),
        "lobe_drop_inner_n": drop_total,
        "lobe_drop_suppressed_rate": round(drop_suppressed / max(1, drop_total), 4),
        "lobe_drop_outer_kept_rate": round(drop_outer_kept / max(1, n_drop_ed), 4),
        "frond_promote_n": frond_total,
        "frond_promote_recall45": round(frond_hits / max(1, frond_total), 4),
        "frond_promote_mean_iou": round(float(np.mean(frond_ious)) if frond_ious else 0.0, 4),
        "dissected_val_nested_lw": dissected_nested_lw,
        "dissected_val_total_lw": dissected_total_lw,
        "dissected_val_nested_pct": round(100.0 * dissected_nested_lw / max(1, dissected_total_lw), 2),
        "millefolia_val_sheets": mill_sheets,
        "millefolia_val_with_lw": mill_with_lw,
        "millefolia_val_total_lw": mill_total_lw,
        "replay_roots_f1": round(_f1(*rep_stats["roots"]), 4),
        "replay_roots_recall": round(_rec(rep_stats["roots"][0], rep_stats["roots"][2]), 4),
        "replay_capitula_f1": round(_f1(*rep_stats["capitula"]), 4),
        "replay_entire_lw_f1": round(_f1(*rep_stats["entire_lw"]), 4),
        "replay_entire_lw_iou": round(float(np.mean(rep_lw_ious)) if rep_lw_ious else 0.0, 4),
    }
    return metrics, preds_by_stem


def _render_before_after_plate(
    val_dir: Path,
    gt_data: Dict[str, Any],
    preds_r2: Dict[str, List[Tuple[int, float, List[float]]]],
    preds_r3: Dict[str, List[Tuple[int, float, List[float]]]],
    out_png: Path,
    max_rows: int = 8,
) -> None:
    """Render side-by-side 300-DPI Round 2 vs. Round 3 visual plate on held-out dissected val edits."""
    examples: List[Tuple[str, str, str, Dict[str, Any]]] = []
    for it in gt_data.get("edits", []):
        for ed in it["edits"]:
            examples.append((it["stem"], it["catalogNumber"], it["species"], ed))
    k_ord = {"frond_promote": 0, "lobe_expand": 1, "lobe_drop": 2}
    examples.sort(key=lambda t: (k_ord.get(t[3]["kind"], 9), t[2], t[1]))
    chosen = examples[:max_rows]
    if not chosen:
        return

    psz, hdr = 460, 44
    rows: List[np.ndarray] = []
    for stem, cat, sp, ed in chosen:
        bgr = cv2.imread(str(val_dir / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        bx1, by1, bx2, by2 = ed["box"]
        pad = max(65.0, max(bx2 - bx1, by2 - by1) * 0.45)
        cx1, cy1 = max(0, int(math.floor(bx1 - pad))), max(0, int(math.floor(by1 - pad)))
        cx2, cy2 = min(w, int(math.ceil(bx2 + pad))), min(h, int(math.ceil(by2 + pad)))

        pair: List[np.ndarray] = []
        for tag, pdict in (("Round 2 (Before)", preds_r2), ("Round 3 (After)", preds_r3)):
            vis = bgr[cy1:cy2, cx1:cx2].copy()
            # Draw target GT outline dashed-style in thin cyan
            cv2.rectangle(
                vis,
                (int(bx1 - cx1), int(by1 - cy1)),
                (int(bx2 - cx1), int(by2 - cy1)),
                (255, 220, 0), 1, cv2.LINE_AA,
            )
            for cid, cf, pb in pdict.get(stem, []):
                if cid not in (0, 1):
                    continue
                if pb[2] < cx1 or pb[0] > cx2 or pb[3] < cy1 or pb[1] > cy2:
                    continue
                col = (40, 235, 40) if cid == 0 else (0, 145, 255)
                thk = 3 if cid == 0 else 1
                p1 = (int(round(pb[0] - cx1)), int(round(pb[1] - cy1)))
                p2 = (int(round(pb[2] - cx1)), int(round(pb[3] - cy1)))
                cv2.rectangle(vis, p1, p2, col, thk, cv2.LINE_AA)
                if cid == 0:
                    cv2.putText(vis, f"LW {cf:.2f}", (p1[0] + 3, max(16, p1[1] + 16)), cv2.FONT_HERSHEY_SIMPLEX, 0.48, (0, 0, 0), 3, cv2.LINE_AA)
                    cv2.putText(vis, f"LW {cf:.2f}", (p1[0] + 3, max(16, p1[1] + 16)), cv2.FONT_HERSHEY_SIMPLEX, 0.48, col, 1, cv2.LINE_AA)
            vh, vw = vis.shape[:2]
            sc = min(psz / max(vw, 1), (psz - hdr) / max(vh, 1))
            rsz = cv2.resize(vis, (max(1, int(round(vw * sc))), max(1, int(round(vh * sc)))), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
            panel = np.full((psz, psz, 3), 245, dtype=np.uint8)
            panel[:hdr, :] = (40, 45, 55) if "Before" in tag else (25, 95, 45)
            y0, x0 = hdr + ((psz - hdr) - rsz.shape[0]) // 2, (psz - rsz.shape[1]) // 2
            panel[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz
            sp_s = sp.replace("Packera ", "P. ")
            cv2.putText(panel, f"{tag} | {ed['kind']} | {sp_s} ({cat})"[:56], (8, 28), cv2.FONT_HERSHEY_SIMPLEX, 0.46, (255, 255, 255), 1, cv2.LINE_AA)
            cv2.rectangle(panel, (0, 0), (psz - 1, psz - 1), (35, 35, 35), 2)
            pair.append(panel)
        rows.append(np.hstack(pair))

    if rows:
        title_h = 50
        body = np.vstack(rows)
        canvas = np.full((title_h + body.shape[0], body.shape[1], 3), 24, dtype=np.uint8)
        cv2.putText(
            canvas,
            "Held-Out Dissected Val: Round 2 vs. Round 3 plant_detector | Green=Leaf_WHOLE | Orange=Leaf_PARTIAL | Cyan=GT",
            (12, 33), cv2.FONT_HERSHEY_SIMPLEX, 0.56, (255, 255, 255), 2, cv2.LINE_AA,
        )
        canvas[title_h:, :] = body
        _save_png_300dpi(out_png, canvas)


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark Round 2 vs. Round 3 Packera dissected plant_detector ONNX.")
    parser.add_argument("--r2-onnx", type=Path, required=True)
    parser.add_argument("--r3-onnx", type=Path, required=True)
    parser.add_argument("--val-images-dir", type=Path, required=True)
    parser.add_argument("--val-gt-json", type=Path, required=True)
    parser.add_argument("--conf", type=float, default=0.30)
    parser.add_argument("--out-json", type=Path, default=None)
    parser.add_argument("--out-plate", type=Path, default=None)
    args = parser.parse_args()

    gt_data = json.loads(args.val_gt_json.read_text(encoding="utf-8"))
    prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    m_r2 = ultra_rep.YOLO(str(args.r2_onnx.resolve()), task="detect", providers=prov)
    m_r3 = ultra_rep.YOLO(str(args.r3_onnx.resolve()), task="detect", providers=prov)

    met_r2, pr_r2 = evaluate_model(m_r2, args.val_images_dir.resolve(), gt_data, conf=args.conf)
    met_r3, pr_r3 = evaluate_model(m_r3, args.val_images_dir.resolve(), gt_data, conf=args.conf)

    summary = {"conf": args.conf, "round2": met_r2, "round3": met_r3}
    print(json.dumps(summary, indent=2))
    if args.out_json is not None:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if args.out_plate is not None:
        _render_before_after_plate(args.val_images_dir.resolve(), gt_data, pr_r2, pr_r3, args.out_plate.resolve())
        print(f"[Plate] Saved -> {args.out_plate}")


if __name__ == "__main__":
    main()
