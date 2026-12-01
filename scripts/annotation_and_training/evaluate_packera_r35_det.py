#!/usr/bin/env python3
"""
Apples-to-apples Round 2 vs. Round 3.5 `plant_detector` ONNX benchmark across:
  1. `Leaf_WHOLE -> Leaf_PARTIAL` artifact & lone-lobe routing (`part_lobe`,
     `part_damaged`, `part_tape`, `part_overlap`: LW eviction rate + clean LP flip rate).
  2. Dissected whole-leaf edits (`lobe_drop` nested suppression, `lobe_expand` IoU,
     `frond_promote` recall).
  3. Intact dissected-leaf hard-anchor preservation (confirming Brandon's dropped
     intact leaves remain `Leaf_WHOLE` and are NOT falsely demoted!).
  4. Round 2 non-regression guards on held-out replay sheets (`Roots` Recall/F1,
     `Capitula` F1, entire `Leaf_WHOLE` F1/IoU).
Also renders a 300-DPI side-by-side visual comparison plate.
"""

from __future__ import annotations

import argparse
import json
import math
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


def evaluate_r35_model(
    model: ultra_rep.YOLO,
    val_dir: Path,
    gt: Dict[str, Any],
    conf: float = 0.30,
) -> Tuple[Dict[str, Any], Dict[str, List[Tuple[int, float, List[float]]]]]:
    """Run ONNX model on all val images referenced in gt and compute full metric suite."""
    preds_cache: Dict[str, List[Tuple[int, float, List[float]]]] = {}

    def _get_preds(stem: str) -> List[Tuple[int, float, List[float]]]:
        if stem not in preds_cache:
            img_p = val_dir / f"{stem}.jpg"
            bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR) if img_p.is_file() else None
            preds_cache[stem] = _predict_boxes(model, bgr, conf=conf) if bgr is not None else []
        return preds_cache[stem]

    # 1. Leaf_WHOLE -> Leaf_PARTIAL routing metrics
    pt_tot, pt_evicted, pt_flipped_lp = 0, 0, 0
    pt_by_kind: Dict[str, List[int]] = defaultdict(lambda: [0, 0, 0])  # [tot, evicted_lw, flipped_lp]
    for item in gt.get("partial_edits", []):
        preds = _get_preds(item["stem"])
        lw_p = [b for c, _, b in preds if c == 0]
        lp_p = [b for c, _, b in preds if c == 1]
        for ed in item["edits"]:
            box = ed["box"]
            k = str(ed["kind"])
            still_lw = any(_iou(pb, box) >= 0.50 for pb in lw_p)
            now_lp = any(_iou(pb, box) >= 0.45 for pb in lp_p)
            pt_tot += 1
            pt_by_kind[k][0] += 1
            if not still_lw:
                pt_evicted += 1
                pt_by_kind[k][1] += 1
                if now_lp:
                    pt_flipped_lp += 1
                    pt_by_kind[k][2] += 1

    # 2. Dissected whole-leaf edits
    drop_tot, drop_sup, drop_outer_ok, drop_ed_n = 0, 0, 0, 0
    exp_ious, frond_hits, frond_tot = [], 0, 0
    for item in gt.get("dissected_edits", []):
        preds = _get_preds(item["stem"])
        lw_p = [b for c, _, b in preds if c == 0]
        for ed in item["edits"]:
            k, tgt = ed["kind"], ed["box"]
            if k == "lobe_drop":
                drop_ed_n += 1
                if any(_iou(pb, tgt) >= 0.50 for pb in lw_p):
                    drop_outer_ok += 1
                for db in ed.get("drop_boxes", []):
                    drop_tot += 1
                    if not any(_iou(pb, db) >= 0.50 for pb in lw_p):
                        drop_sup += 1
            elif k == "lobe_expand":
                exp_ious.append(max((_iou(pb, tgt) for pb in lw_p), default=0.0))
            elif k == "frond_promote":
                frond_tot += 1
                if any(_iou(pb, tgt) >= 0.45 for pb in lw_p):
                    frond_hits += 1

    # 3. Intact dissected-leaf hard-anchor preservation (must stay Leaf_WHOLE!)
    intact_tot, intact_kept_lw = 0, 0
    for item in gt.get("intact_anchors", []):
        preds = _get_preds(item["stem"])
        lw_p = [b for c, _, b in preds if c == 0]
        for anc in item["anchors"]:
            intact_tot += 1
            if any(_iou(pb, anc["box"]) >= 0.50 for pb in lw_p):
                intact_kept_lw += 1

    # 4. Round 2 Replay non-regression guards
    rep_stats: Dict[str, List[float]] = {k: [0.0, 0.0, 0.0] for k in ("roots", "capitula", "entire_lw")}
    rep_lw_ious: List[float] = []
    for item in gt.get("replays", []):
        preds = _get_preds(item["stem"])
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

    metrics = {
        "partial_n": pt_tot,
        "partial_lw_evicted_rate": round(pt_evicted / max(1, pt_tot), 4),
        "partial_clean_lp_flip_rate": round(pt_flipped_lp / max(1, pt_tot), 4),
        "partial_by_kind": {
            k: {"n": v[0], "evicted": v[1], "flipped_lp": v[2], "evict_rate": round(v[1] / max(1, v[0]), 3)}
            for k, v in sorted(pt_by_kind.items())
        },
        "lobe_drop_inner_n": drop_tot,
        "lobe_drop_suppressed_rate": round(drop_sup / max(1, drop_tot), 4),
        "lobe_drop_outer_kept_rate": round(drop_outer_ok / max(1, drop_ed_n), 4),
        "lobe_expand_n": len(exp_ious),
        "lobe_expand_mean_iou": round(float(np.mean(exp_ious)) if exp_ious else 0.0, 4),
        "frond_promote_n": frond_tot,
        "frond_promote_recall45": round(frond_hits / max(1, frond_tot), 4),
        "intact_anchors_n": intact_tot,
        "intact_anchors_kept_lw_rate": round(intact_kept_lw / max(1, intact_tot), 4),
        "replay_roots_f1": round(_f1(*rep_stats["roots"]), 4),
        "replay_roots_recall": round(_rec(rep_stats["roots"][0], rep_stats["roots"][2]), 4),
        "replay_capitula_f1": round(_f1(*rep_stats["capitula"]), 4),
        "replay_entire_lw_f1": round(_f1(*rep_stats["entire_lw"]), 4),
        "replay_entire_lw_iou": round(float(np.mean(rep_lw_ious)) if rep_lw_ious else 0.0, 4),
    }
    return metrics, preds_cache


def _render_r35_plate(
    val_dir: Path,
    gt: Dict[str, Any],
    pr_r2: Dict[str, List[Tuple[int, float, List[float]]]],
    pr_r35: Dict[str, List[Tuple[int, float, List[float]]]],
    out_png: Path,
    max_rows: int = 10,
) -> None:
    """Render side-by-side 300-DPI Round 2 vs. Round 3.5 visual plate on held-out val targets."""
    examples: List[Tuple[str, str, str, str, List[float]]] = []
    for it in gt.get("partial_edits", []):
        for ed in it["edits"]:
            examples.append((it["stem"], it["catalogNumber"], it["species"], f"LW->LP:{ed['kind']}", ed["box"]))
    for it in gt.get("dissected_edits", []):
        for ed in it["edits"]:
            examples.append((it["stem"], it["catalogNumber"], it["species"], str(ed["kind"]), ed["box"]))
    # Pick diverse examples across partial_lobe, partial_damaged, partial_tape, lobe_drop, frond_promote
    by_tag: Dict[str, List[Tuple[str, str, str, str, List[float]]]] = defaultdict(list)
    for ex in examples:
        by_tag[ex[3]].append(ex)
    chosen: List[Tuple[str, str, str, str, List[float]]] = []
    tags = sorted(by_tag.keys())
    pos = {t: 0 for t in tags}
    while len(chosen) < max_rows:
        prog = False
        for t in tags:
            if len(chosen) >= max_rows:
                break
            if pos[t] < len(by_tag[t]):
                chosen.append(by_tag[t][pos[t]])
                pos[t] += 1
                prog = True
        if not prog:
            break
    if not chosen:
        return

    psz, hdr = 440, 44
    rows: List[np.ndarray] = []
    for stem, cat, sp, tag_k, tgt in chosen:
        bgr = cv2.imread(str(val_dir / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        bx1, by1, bx2, by2 = tgt
        pad = max(65.0, max(bx2 - bx1, by2 - by1) * 0.55)
        cx1, cy1 = max(0, int(math.floor(bx1 - pad))), max(0, int(math.floor(by1 - pad)))
        cx2, cy2 = min(w, int(math.ceil(bx2 + pad))), min(h, int(math.ceil(by2 + pad)))

        pair: List[np.ndarray] = []
        for lbl, pdict in (("Round 2 (Before)", pr_r2), ("Round 3.5 (After)", pr_r35)):
            vis = bgr[cy1:cy2, cx1:cx2].copy()
            cv2.rectangle(vis, (int(bx1 - cx1), int(by1 - cy1)), (int(bx2 - cx1), int(by2 - cy1)), (255, 220, 0), 2, cv2.LINE_AA)
            for cid, cf, pb in pdict.get(stem, []):
                if cid not in (0, 1):
                    continue
                if pb[2] < cx1 or pb[0] > cx2 or pb[3] < cy1 or pb[1] > cy2:
                    continue
                col = (40, 235, 40) if cid == 0 else (0, 140, 255)
                thk = 3 if cid == 0 else 2
                p1 = (int(round(pb[0] - cx1)), int(round(pb[1] - cy1)))
                p2 = (int(round(pb[2] - cx1)), int(round(pb[3] - cy1)))
                cv2.rectangle(vis, p1, p2, col, thk, cv2.LINE_AA)
                txt = f"{'LW' if cid == 0 else 'LP'} {cf:.2f}"
                cv2.putText(vis, txt, (p1[0] + 3, max(16, p1[1] + 16)), cv2.FONT_HERSHEY_SIMPLEX, 0.45, (0, 0, 0), 3, cv2.LINE_AA)
                cv2.putText(vis, txt, (p1[0] + 3, max(16, p1[1] + 16)), cv2.FONT_HERSHEY_SIMPLEX, 0.45, col, 1, cv2.LINE_AA)
            vh, vw = vis.shape[:2]
            sc = min(psz / max(vw, 1), (psz - hdr) / max(vh, 1))
            rsz = cv2.resize(vis, (max(1, int(round(vw * sc))), max(1, int(round(vh * sc)))), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
            panel = np.full((psz, psz, 3), 245, dtype=np.uint8)
            panel[:hdr, :] = (40, 45, 55) if "Before" in lbl else (25, 95, 45)
            y0, x0 = hdr + ((psz - hdr) - rsz.shape[0]) // 2, (psz - rsz.shape[1]) // 2
            panel[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz
            sp_s = sp.replace("Packera ", "P. ")
            cv2.putText(panel, f"{lbl} | {tag_k} | {sp_s} ({cat})"[:56], (8, 28), cv2.FONT_HERSHEY_SIMPLEX, 0.44, (255, 255, 255), 1, cv2.LINE_AA)
            cv2.rectangle(panel, (0, 0), (psz - 1, psz - 1), (35, 35, 35), 2)
            pair.append(panel)
        rows.append(np.hstack(pair))

    if rows:
        title_h = 50
        body = np.vstack(rows)
        canvas = np.full((title_h + body.shape[0], body.shape[1], 3), 24, dtype=np.uint8)
        cv2.putText(
            canvas,
            "Held-Out Val: Round 2 vs. Round 3.5 plant_detector | Green=Leaf_WHOLE | Orange=Leaf_PARTIAL | Cyan=Target",
            (12, 33), cv2.FONT_HERSHEY_SIMPLEX, 0.54, (255, 255, 255), 2, cv2.LINE_AA,
        )
        canvas[title_h:, :] = body
        _save_png_300dpi(out_png, canvas)


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark Round 2 vs. Round 3.5 Packera plant_detector ONNX.")
    parser.add_argument("--r2-onnx", type=Path, required=True)
    parser.add_argument("--r35-onnx", type=Path, required=True)
    parser.add_argument("--val-images-dir", type=Path, required=True)
    parser.add_argument("--val-gt-json", type=Path, required=True)
    parser.add_argument("--conf", type=float, default=0.30)
    parser.add_argument("--out-json", type=Path, default=None)
    parser.add_argument("--out-plate", type=Path, default=None)
    args = parser.parse_args()

    gt = json.loads(args.val_gt_json.read_text(encoding="utf-8"))
    prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    m_r2 = ultra_rep.YOLO(str(args.r2_onnx.resolve()), task="detect", providers=prov)
    m_r35 = ultra_rep.YOLO(str(args.r35_onnx.resolve()), task="detect", providers=prov)

    met_r2, pr_r2 = evaluate_r35_model(m_r2, args.val_images_dir.resolve(), gt, conf=args.conf)
    met_r35, pr_r35 = evaluate_r35_model(m_r35, args.val_images_dir.resolve(), gt, conf=args.conf)

    summary = {"conf": args.conf, "round2": met_r2, "round35": met_r35}
    print(json.dumps(summary, indent=2))
    if args.out_json is not None:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if args.out_plate is not None:
        _render_r35_plate(args.val_images_dir.resolve(), gt, pr_r2, pr_r35, args.out_plate.resolve())
        print(f"[Plate] Saved -> {args.out_plate}")


if __name__ == "__main__":
    main()
