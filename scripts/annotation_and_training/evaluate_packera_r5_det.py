#!/usr/bin/env python3
"""
Round 5 `plant_detector` (`yolo26x_det_1280`) weight-soup exporter and
apples-to-apples all-class (`0..7`) benchmark against active `r4b_soup50`:
  1. Pure human-verified R5 all-class val (`~14` sheets): per-class Precision,
     Recall, F1, Mean IoU across all 8 active classes (`Leaf_WHOLE`, `Leaf_PARTIAL`,
     `Seed_Fruit_ONE`, `Seed_Fruit_MANY`, `Flower_ONE`, `Flower_MANY`, `Bud`, `Roots`),
     macro-F1, aerial-root FP count, and nested sub-lobe count.
  2. Pure human-verified R4 dissected-leaf val (`13` sheets): non-regression guard
     on `Leaf_WHOLE` / `Leaf_PARTIAL` F1 and nested sub-lobes.
  3. Entire-leaved clean replay val (`24` sheets): non-regression guard on entire
     `Leaf_WHOLE`, `Roots`, and reproductive classes.
  4. Frozen unseen test reserve (`114` sheets across all 15 Eastern NA species):
     real-world `Bud` revival, `Seed_Fruit_ONE`/`MANY` recovery, `Flower_MANY`-only
     rescue, `Roots` coverage + aerial-root FP reduction, *P. millefolium* `Leaf_WHOLE`
     coverage, and 300-DPI 8-class visual comparison plates.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import copy
import json
from pathlib import Path
import shutil
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
import torch

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.stage_packera_r5_allclass_pool import (
    LM3_PLANT_CLASSES,
    _count_nested_lw_pairs,
)

# High-contrast BGR colors matching packera_r5_annotator.html
CLS_BGR: Dict[int, Tuple[int, int, int]] = {
    0: (94, 197, 34),    # Leaf_WHOLE (green)
    1: (22, 115, 249),   # Leaf_PARTIAL (orange)
    2: (212, 182, 6),    # Seed_Fruit_ONE (cyan)
    3: (246, 130, 59),   # Seed_Fruit_MANY (blue)
    4: (21, 204, 250),   # Flower_ONE (yellow)
    5: (239, 70, 217),   # Flower_MANY (magenta)
    6: (94, 63, 244),    # Bud (rose)
    7: (6, 119, 217),    # Roots (amber)
    8: (184, 163, 148),  # Wood
}
CLS_SHORT = ("LW", "LP", "Fr1", "FrN", "Fl1", "FlN", "Bud", "Rt", "Wd")


def _save_png_300dpi(out_path: Path, bgr: np.ndarray) -> None:
    from PIL import Image
    out_path.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)).save(str(out_path), format="PNG", dpi=(300, 300))


def _iou(a: Sequence[float], b: Sequence[float]) -> float:
    ix1, iy1 = max(a[0], b[0]), max(a[1], b[1])
    ix2, iy2 = min(a[2], b[2]), min(a[3], b[3])
    inter = max(0.0, ix2 - ix1) * max(0.0, iy2 - iy1)
    if inter <= 0.0:
        return 0.0
    aa = max(0.0, a[2] - a[0]) * max(0.0, a[3] - a[1])
    ba = max(0.0, b[2] - b[0]) * max(0.0, b[3] - b[1])
    return inter / max(aa + ba - inter, 1e-6)


def _match_f1(gt_boxes: List[List[float]], pr_boxes: List[List[float]], iou_thr: float = 0.50) -> Tuple[int, int, int, float]:
    used_g = set()
    tp = 0
    iou_sum = 0.0
    for pb in pr_boxes:
        best_i, best_g = 0.0, -1
        for gi, gb in enumerate(gt_boxes):
            if gi in used_g:
                continue
            iv = _iou(pb, gb)
            if iv >= iou_thr and iv > best_i:
                best_i, best_g = iv, gi
        if best_g >= 0:
            used_g.add(best_g)
            tp += 1
            iou_sum += best_i
    fp = len(pr_boxes) - tp
    fn = len(gt_boxes) - tp
    return tp, fp, fn, (iou_sum / max(tp, 1))


def _prf(tp: int, fp: int, fn: int, iou_sum: float = 0.0) -> Dict[str, Any]:
    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    f1 = 2.0 * prec * rec / max(prec + rec, 1e-9)
    out = {"tp": tp, "fp": fp, "fn": fn, "precision": round(prec, 4), "recall": round(rec, 4), "f1": round(f1, 4)}
    if iou_sum > 0.0:
        out["mean_iou"] = round(iou_sum / max(tp, 1), 4)
    return out


def _load_gt_px(lbl_path: Path, w: int, h: int) -> List[Tuple[int, List[float]]]:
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


def _predict_boxes(model: Any, bgr: np.ndarray, conf: float = 0.30, imgsz: int = 1280) -> List[Tuple[int, float, List[float]]]:
    res = model.predict(bgr, imgsz=imgsz, conf=conf, iou=0.55, max_det=1000, verbose=False)
    if not res or res[0].boxes is None or len(res[0].boxes) == 0:
        return []
    xyxy = res[0].boxes.xyxy.cpu().numpy()
    confs = res[0].boxes.conf.cpu().numpy()
    clss = res[0].boxes.cls.cpu().numpy().astype(int)
    order = np.argsort(-confs)
    return [(int(clss[i]), float(confs[i]), [float(v) for v in xyxy[i]]) for i in order]


def make_weight_soup_and_export(pt_a: Path, pt_b: Path, alpha_a: float, out_dir: Path, imgsz: int = 1280) -> Tuple[Path, Path]:
    """Linearly interpolate two compatible YOLO26x `.pt` checkpoints (`alpha_a * A + (1 - alpha_a) * B`) and export ONNX."""
    from ultralytics import YOLO

    ckpt_a = torch.load(str(pt_a), map_location="cpu", weights_only=False)
    ckpt_b = torch.load(str(pt_b), map_location="cpu", weights_only=False)
    soup = copy.deepcopy(ckpt_a)

    for key in ("ema", "model"):
        ma, mb = soup.get(key), ckpt_b.get(key)
        if ma is None or mb is None:
            continue
        sda, sdb = ma.state_dict(), mb.state_dict()
        blended = {}
        for k, va in sda.items():
            vb = sdb.get(k)
            if vb is not None and va.shape == vb.shape and va.is_floating_point():
                blended[k] = (alpha_a * va.float() + (1.0 - alpha_a) * vb.float()).to(va.dtype)
            else:
                blended[k] = va
        ma.load_state_dict(blended)

    stage_dir = out_dir / "plant_detector"
    stage_dir.mkdir(parents=True, exist_ok=True)
    soup_pt = stage_dir / "best.pt"
    torch.save(soup, str(soup_pt))

    try:
        import onnxslim  # noqa: F401
        use_simplify = True
    except Exception:
        use_simplify = False
    onnx_src = Path(YOLO(str(soup_pt)).export(format="onnx", imgsz=imgsz, dynamic=True, nms=False, opset=17, simplify=use_simplify))
    final_onnx = stage_dir / "model.onnx"
    shutil.copy2(onnx_src, final_onnx)
    print(f"[Soup alpha={alpha_a:.2f}] {pt_a.parent.parent.name} + {pt_b.parent.parent.name} -> {final_onnx}", flush=True)
    return soup_pt, final_onnx


def _count_upright_aerial_roots(preds: List[Tuple[int, float, List[float]]], h: int) -> int:
    fl_cys = [0.5 * (b[1] + b[3]) / max(h, 1) for c, _, b in preds if c in (2, 3, 4, 5)]
    if fl_cys and float(np.median(fl_cys)) > 0.55:
        return 0
    return sum(1 for c, _, b in preds if c == 7 and (0.5 * (b[1] + b[3]) / max(h, 1)) < 0.40)


def _eval_r5_and_guards(
    model: Any,
    yolo_dir: Path,
    manifest: Dict[str, Any],
    conf: float,
) -> Tuple[Dict[str, Any], Dict[str, List[Tuple[int, float, List[float]]]]]:
    val_img = yolo_dir / "images" / "val"
    val_lbl = yolo_dir / "labels" / "val"
    preds_cache: Dict[str, List[Tuple[int, float, List[float]]]] = {}

    # 1. Pure human-verified R5 all-class val (all 8 active classes 0..7)
    r5_acc = {c: [0, 0, 0, 0.0] for c in range(8)}  # tp, fp, fn, iou_sum
    r5_aerial_rt = r5_gt_aerial_rt = r5_nested_lw = r5_gt_nested_lw = 0
    for it in manifest["r5_val"]:
        stem = it["stem"]
        bgr = cv2.imread(str(val_img / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        gt = _load_gt_px(val_lbl / f"{stem}.txt", w, h)
        preds = _predict_boxes(model, bgr, conf=conf)
        preds_cache[stem] = preds
        for c in range(8):
            gb = [b for cid, b in gt if cid == c]
            pb = [b for cid, _, b in preds if cid == c]
            tp, fp, fn, miou = _match_f1(gb, pb, iou_thr=0.50)
            r5_acc[c][0] += tp; r5_acc[c][1] += fp; r5_acc[c][2] += fn; r5_acc[c][3] += miou * tp
        r5_aerial_rt += _count_upright_aerial_roots(preds, h)
        r5_gt_aerial_rt += _count_upright_aerial_roots([(c, 1.0, b) for c, b in gt], h)
        r5_nested_lw += _count_nested_lw_pairs([tuple(b) for c, _, b in preds if c == 0])
        r5_gt_nested_lw += _count_nested_lw_pairs([tuple(b) for c, b in gt if c == 0])

    r5_per_cls = {LM3_PLANT_CLASSES[c]: _prf(*r5_acc[c]) for c in range(8)}
    active_f1s = [r5_per_cls[LM3_PLANT_CLASSES[c]]["f1"] for c in range(8) if (r5_acc[c][0] + r5_acc[c][2]) > 0]
    core6_f1s = [r5_per_cls[LM3_PLANT_CLASSES[c]]["f1"] for c in (0, 2, 4, 5, 6, 7) if (r5_acc[c][0] + r5_acc[c][2]) > 0]

    # 2. Pure human-verified R4 dissected-leaf val (classes 0 & 1)
    r4_lw, r4_lp, r4_nested = [0, 0, 0, 0.0], [0, 0, 0, 0.0], 0
    for it in manifest.get("r4_val", []):
        stem = it["stem"]
        bgr = cv2.imread(str(val_img / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        gt = _load_gt_px(val_lbl / f"{stem}.txt", w, h)
        preds = _predict_boxes(model, bgr, conf=conf)
        preds_cache[stem] = preds
        tp0, fp0, fn0, m0 = _match_f1([b for c, b in gt if c == 0], [b for c, _, b in preds if c == 0])
        tp1, fp1, fn1, m1 = _match_f1([b for c, b in gt if c == 1], [b for c, _, b in preds if c == 1])
        r4_lw[0] += tp0; r4_lw[1] += fp0; r4_lw[2] += fn0; r4_lw[3] += m0 * tp0
        r4_lp[0] += tp1; r4_lp[1] += fp1; r4_lp[2] += fn1; r4_lp[3] += m1 * tp1
        r4_nested += _count_nested_lw_pairs([tuple(b) for c, _, b in preds if c == 0])

    # 3. Clean entire-leaved replay val (non-regression on LW, Roots, Repro)
    rep_lw, rep_rt, rep_rp = [0, 0, 0, 0.0], [0, 0, 0, 0.0], [0, 0, 0, 0.0]
    for it in manifest.get("replay_val", []):
        stem = it["stem"]
        bgr = cv2.imread(str(val_img / f"{stem}.jpg"), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        gt = _load_gt_px(val_lbl / f"{stem}.txt", w, h)
        preds = _predict_boxes(model, bgr, conf=conf)
        for cset, acc in (({0}, rep_lw), ({7}, rep_rt), ({2, 3, 4, 5, 6}, rep_rp)):
            tp, fp, fn, mi = _match_f1([b for c, b in gt if c in cset], [b for c, _, b in preds if c in cset])
            acc[0] += tp; acc[1] += fp; acc[2] += fn; acc[3] += mi * tp

    metrics = {
        "r5_val_n": len(manifest["r5_val"]),
        "r5_macro_f1_all8": round(float(np.mean(active_f1s)), 4) if active_f1s else 0.0,
        "r5_macro_f1_core6": round(float(np.mean(core6_f1s)), 4) if core6_f1s else 0.0,
        "r5_per_class": r5_per_cls,
        "r5_pred_aerial_roots": r5_aerial_rt,
        "r5_gt_aerial_roots": r5_gt_aerial_rt,
        "r5_pred_nested_lw": r5_nested_lw,
        "r5_gt_nested_lw": r5_gt_nested_lw,
        "r4_val_lw": _prf(*r4_lw),
        "r4_val_lp": _prf(*r4_lp),
        "r4_val_nested_lw": r4_nested,
        "replay_entire_lw": _prf(*rep_lw),
        "replay_roots": _prf(*rep_rt),
        "replay_repro": _prf(*rep_rp),
    }
    return metrics, preds_cache


def _eval_unseen_114(
    model: Any,
    reserve_obj: Dict[str, List[Dict[str, str]]],
    conf: float,
) -> Tuple[Dict[str, Any], Dict[str, List[Tuple[int, float, List[float]]]]]:
    tot_cls = Counter()
    sheets_with = Counter()
    n_tot = flmany_only = aerial_rt = nested_lw = 0
    by_sp: Dict[str, Dict[str, int]] = {}
    preds_cache: Dict[str, List[Tuple[int, float, List[float]]]] = {}

    for sp, items in sorted(reserve_obj.items()):
        sp_n = sp_lw_sh = sp_rt_sh = sp_fl1_sh = sp_flm_only = sp_bud = sp_fr1 = sp_aer = 0
        for it in items:
            p = Path(it["image_path"])
            if not p.is_file():
                p = PROJECT_ROOT / it["image_path"]
            if not p.is_file():
                continue
            bgr = cv2.imread(str(p), cv2.IMREAD_COLOR)
            if bgr is None:
                continue
            h, _w = bgr.shape[:2]
            n_tot += 1; sp_n += 1
            preds = _predict_boxes(model, bgr, conf=conf)
            preds_cache[f"{sp}|{it['catalogNumber']}"] = preds
            c_cnt = Counter(c for c, _, _ in preds)
            for c, v in c_cnt.items():
                tot_cls[c] += v
                sheets_with[c] += 1
            if c_cnt[0] > 0: sp_lw_sh += 1
            if c_cnt[7] > 0: sp_rt_sh += 1
            if c_cnt[4] > 0: sp_fl1_sh += 1
            if c_cnt[5] > 0 and c_cnt[4] == 0:
                flmany_only += 1; sp_flm_only += 1
            sp_bud += c_cnt[6]; sp_fr1 += c_cnt[2]
            aer = _count_upright_aerial_roots(preds, h)
            aerial_rt += aer; sp_aer += aer
            nested_lw += _count_nested_lw_pairs([tuple(b) for c, _, b in preds if c == 0])
        by_sp[sp] = {
            "n": sp_n, "lw_sheets": sp_lw_sh, "rt_sheets": sp_rt_sh, "fl1_sheets": sp_fl1_sh,
            "flmany_only": sp_flm_only, "bud_boxes": sp_bud, "fr1_boxes": sp_fr1, "aerial_roots": sp_aer,
        }

    return {
        "n_sheets": n_tot,
        "box_totals": {LM3_PLANT_CLASSES[c]: tot_cls[c] for c in range(8)},
        "sheet_coverage": {LM3_PLANT_CLASSES[c]: sheets_with[c] for c in range(8)},
        "flmany_only_sheets": flmany_only,
        "aerial_root_boxes": aerial_rt,
        "nested_lw_pairs": nested_lw,
        "by_species": by_sp,
    }, preds_cache


def _draw_panel(bgr: np.ndarray, preds: List[Tuple[int, float, List[float]]], title: str, pw: int = 500, ph: int = 700) -> np.ndarray:
    h, w = bgr.shape[:2]
    vis = bgr.copy()
    thick = max(2, int(round(min(h, w) / 460)))
    for c, _sc, b in preds:
        x1, y1, x2, y2 = [int(round(v)) for v in b]
        col = CLS_BGR.get(c, (180, 180, 180))
        cv2.rectangle(vis, (x1, y1), (x2, y2), col, thick + (1 if c in (2, 4, 6, 7) else 0))
        lbl = CLS_SHORT[c] if c < len(CLS_SHORT) else str(c)
        cv2.putText(vis, lbl, (x1 + 2, max(18, y1 - 4)), cv2.FONT_HERSHEY_SIMPLEX, max(0.55, min(h, w) / 2600.0), col, max(1, thick - 1), cv2.LINE_AA)
    hdr = 52
    canvas = np.full((ph, pw, 3), 245, dtype=np.uint8)
    scale = min((pw - 10) / max(w, 1), (ph - hdr - 10) / max(h, 1))
    nw, nh = max(1, int(w * scale)), max(1, int(h * scale))
    ox, oy = (pw - nw) // 2, hdr + 5 + (ph - hdr - 10 - nh) // 2
    canvas[oy : oy + nh, ox : ox + nw] = cv2.resize(vis, (nw, nh), interpolation=cv2.INTER_AREA)
    cv2.rectangle(canvas, (0, 0), (pw, hdr), (20, 26, 36), -1)
    cv2.putText(canvas, title[:62], (8, 34), cv2.FONT_HERSHEY_SIMPLEX, 0.48, (255, 255, 255), 1, cv2.LINE_AA)
    return canvas


def _render_plate(items: List[Tuple[str, Path, List[Any], List[Any]]], banner: str, out_path: Path) -> None:
    if not items:
        return
    pw, ph, gap, bh = 500, 700, 10, 62
    pair_w = pw * 2 + gap
    cols = 2
    rows = int(np.ceil(len(items) / cols))
    W = cols * pair_w + (cols + 1) * 16
    H = bh + rows * (ph + 14) + 16
    board = np.full((H, W, 3), 255, dtype=np.uint8)
    cv2.rectangle(board, (0, 0), (W, bh), (18, 24, 34), -1)
    cv2.putText(board, banner, (16, 40), cv2.FONT_HERSHEY_SIMPLEX, 0.68, (255, 255, 255), 2, cv2.LINE_AA)
    for idx, (lbl, img_p, p_a, p_b) in enumerate(items):
        bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        ca, cb = Counter(c for c, _, _ in p_a), Counter(c for c, _, _ in p_b)
        sa = f"R4b | {lbl} (Fl1:{ca[4]} Bud:{ca[6]} Fr1:{ca[2]} Rt:{ca[7]})"
        sb = f"R5  | {lbl} (Fl1:{cb[4]} Bud:{cb[6]} Fr1:{cb[2]} Rt:{cb[7]})"
        r, c = divmod(idx, cols)
        x0, y0 = 16 + c * (pair_w + 16), bh + 12 + r * (ph + 14)
        board[y0 : y0 + ph, x0 : x0 + pw] = _draw_panel(bgr, p_a, sa, pw=pw, ph=ph)
        board[y0 : y0 + ph, x0 + pw + gap : x0 + pair_w] = _draw_panel(bgr, p_b, sb, pw=pw, ph=ph)
    _save_png_300dpi(out_path, board)
    print(f"Saved 300-DPI comparison plate -> {out_path}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Soup & evaluate Round 5 plant_detector candidates against R4b.")
    ap.add_argument("--make-soup", nargs=3, metavar=("PT_A", "PT_B", "ALPHA_A"), default=None)
    ap.add_argument("--soup-out-dir", type=Path, default=None)
    ap.add_argument("--dataset-root", type=Path, default=PROJECT_ROOT / "data/annotations/packera_det_r5")
    ap.add_argument("--reserve-json", type=Path, default=PROJECT_ROOT / "data/annotations/packera_det_r5_batch1/unseen_test_reserve.json")
    ap.add_argument("--baseline-model", type=Path, default=PROJECT_ROOT / "data/annotations/packera_det_r4b/exported_r4b_soup50/plant_detector/best.pt")
    ap.add_argument("--candidate-model", type=Path, default=None)
    ap.add_argument("--conf", type=float, default=0.30)
    ap.add_argument("--out-json", type=Path, default=None)
    ap.add_argument("--out-val-plate", type=Path, default=None)
    ap.add_argument("--out-unseen-plate", type=Path, default=None)
    args = ap.parse_args()

    if args.make_soup is not None:
        if args.soup_out_dir is None:
            raise SystemExit("--soup-out-dir is required with --make-soup")
        make_weight_soup_and_export(Path(args.make_soup[0]), Path(args.make_soup[1]), float(args.make_soup[2]), args.soup_out_dir)
        if args.candidate_model is None:
            return

    if args.candidate_model is None or args.out_json is None:
        raise SystemExit("--candidate-model and --out-json are required for evaluation")

    from ultralytics import YOLO

    manifest = json.loads((args.dataset_root / "r5_split_manifest.json").read_text(encoding="utf-8"))
    reserve = json.loads(args.reserve_json.read_text(encoding="utf-8"))
    yolo_dir = args.dataset_root / "yolo_det"

    m_base = YOLO(str(args.baseline_model), task="detect")
    m_cand = YOLO(str(args.candidate_model), task="detect")

    b_val, b_vp = _eval_r5_and_guards(m_base, yolo_dir, manifest, args.conf)
    c_val, c_vp = _eval_r5_and_guards(m_cand, yolo_dir, manifest, args.conf)
    b_uns, b_up = _eval_unseen_114(m_base, reserve, args.conf)
    c_uns, c_up = _eval_unseen_114(m_cand, reserve, args.conf)

    report = {
        "conf": args.conf, "baseline": str(args.baseline_model), "candidate": str(args.candidate_model),
        "r4b_val": b_val, "r5_val": c_val, "r4b_unseen114": b_uns, "r5_unseen114": c_uns,
    }
    args.out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\n=== SUMMARY ({args.candidate_model.parent.parent.name} vs r4b_soup50 @ conf={args.conf}) ===")
    print(f"  R5 Val Macro-F1 (all 8): {b_val['r5_macro_f1_all8']:.4f} -> {c_val['r5_macro_f1_all8']:.4f} | Core-6: {b_val['r5_macro_f1_core6']:.4f} -> {c_val['r5_macro_f1_core6']:.4f}")
    for nm in LM3_PLANT_CLASSES[:8]:
        bv, cv_ = b_val["r5_per_class"][nm], c_val["r5_per_class"][nm]
        print(f"    {nm:16s}: F1 {bv['f1']:.4f} (P={bv['precision']:.3f} R={bv['recall']:.3f}) -> {cv_['f1']:.4f} (P={cv_['precision']:.3f} R={cv_['recall']:.3f})")
    print(f"  R5 Val Aerial Roots: {b_val['r5_pred_aerial_roots']} -> {c_val['r5_pred_aerial_roots']} (GT={b_val['r5_gt_aerial_roots']}) | Nested LW: {b_val['r5_pred_nested_lw']} -> {c_val['r5_pred_nested_lw']}")
    print(f"  R4 Val Guard LW F1: {b_val['r4_val_lw']['f1']:.4f} -> {c_val['r4_val_lw']['f1']:.4f} | LP F1: {b_val['r4_val_lp']['f1']:.4f} -> {c_val['r4_val_lp']['f1']:.4f}")
    print(f"  Replay Guard LW F1: {b_val['replay_entire_lw']['f1']:.4f} -> {c_val['replay_entire_lw']['f1']:.4f} | Roots F1: {b_val['replay_roots']['f1']:.4f} -> {c_val['replay_roots']['f1']:.4f}")
    print(f"  Unseen 114: Buds {b_uns['box_totals']['Bud']}->{c_uns['box_totals']['Bud']} | Fr1 {b_uns['box_totals']['Seed_Fruit_ONE']}->{c_uns['box_totals']['Seed_Fruit_ONE']} | FlManyOnly {b_uns['flmany_only_sheets']}->{c_uns['flmany_only_sheets']} | AerialRt {b_uns['aerial_root_boxes']}->{c_uns['aerial_root_boxes']} | RtSheets {b_uns['sheet_coverage']['Roots']}->{c_uns['sheet_coverage']['Roots']}")

    if args.out_val_plate is not None:
        v_items = [(f"{it['species'].replace('Packera ', 'P. ')} {it['catalogNumber']}", yolo_dir / "images/val" / f"{it['stem']}.jpg", b_vp.get(it["stem"], []), c_vp.get(it["stem"], [])) for it in manifest["r5_val"][:8]]
        _render_plate(v_items, "Held-Out Pure Human R5 Val: R4b vs R5 | LW=Grn LP=Org Fl1=Yel FlN=Mag Bud=Rose Fr1=Cyan Rt=Amb", args.out_val_plate)
    if args.out_unseen_plate is not None:
        u_items = []
        for sp, take in (("Packera dubia", 2), ("Packera millefolium", 2), ("Packera pauciflora", 1), ("Packera glabella", 1), ("Packera anonyma", 1), ("Packera obovata", 1)):
            for it in reserve.get(sp, [])[:take]:
                p = Path(it["image_path"])
                p = p if p.is_file() else (PROJECT_ROOT / it["image_path"])
                key = f"{sp}|{it['catalogNumber']}"
                u_items.append((f"{sp.replace('Packera ', 'P. ')} {it['catalogNumber']}", p, b_up.get(key, []), c_up.get(key, [])))
        _render_plate(u_items, "Untouched 114-Sheet Unseen Reserve: R4b vs R5 | LW=Grn LP=Org Fl1=Yel FlN=Mag Bud=Rose Fr1=Cyan Rt=Amb", args.out_unseen_plate)


if __name__ == "__main__":
    main()
