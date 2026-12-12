#!/usr/bin/env python3
"""
Apples-to-apples held-out `val` evaluation of Vanilla LeafMachine3 ONNX vs.
Fine-Tuned Packera LeafMachine3 ONNX through native LeafMachine3 `ultra_rep.YOLO`
and `build_instances` / `LeafLandmarkPose`, exporting metrics JSON and a 300-DPI
side-by-side before/after visual comparison plate.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for p_ins in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if p_ins not in sys.path:
        sys.path.insert(0, p_ins)

from leafmachine3.core.landmarks import KPT_NAMES, WHITE_PAD_FRAC
from leafmachine3.inference import ultra_replacements as ultra_rep
from leafmachine3.inference.landmark_pose import LeafLandmarkPose
from leafmachine3.inference.leaf_segmenter import build_instances


def _parse_yolo_seg_gt(lbl_path: Path, hw: Tuple[int, int]) -> Dict[int, np.ndarray]:
    """Rasterize ground-truth YOLO-seg polygons per class into binary uint8 masks."""
    h, w = hw
    masks = {0: np.zeros((h, w), dtype=np.uint8), 1: np.zeros((h, w), dtype=np.uint8)}
    if not lbl_path.is_file():
        return masks
    for line in lbl_path.read_text(encoding="utf-8").splitlines():
        toks = line.strip().split()
        if len(toks) < 7:
            continue
        cid = int(toks[0])
        if cid not in masks:
            continue
        pts = np.asarray([float(v) for v in toks[1:]], dtype=np.float64).reshape(-1, 2)
        pts[:, 0] *= w
        pts[:, 1] *= h
        cv2.fillPoly(masks[cid], [np.round(pts).astype(np.int32).reshape(-1, 1, 2)], 255)
    return masks


def _parse_yolo_pose_gt(lbl_path: Path, orig_hw: Tuple[int, int]) -> Dict[str, Tuple[float, float, float]]:
    """Parse 31-kpt YOLO-pose GT from white-padded frame back into unpadded crop coords."""
    h, w = orig_hw
    px, py = round(w * WHITE_PAD_FRAC), round(h * WHITE_PAD_FRAC)
    ph, pw = h + 2 * py, w + 2 * px
    out: Dict[str, Tuple[float, float, float]] = {}
    if not lbl_path.is_file():
        return out
    lines = [ln.strip() for ln in lbl_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not lines:
        return out
    toks = lines[0].split()
    if len(toks) < 5 + 31 * 3:
        return out
    for i, kn in enumerate(KPT_NAMES):
        x_n, y_n, v = float(toks[5 + i * 3]), float(toks[5 + i * 3 + 1]), float(toks[5 + i * 3 + 2])
        if v > 0:
            out[kn] = (x_n * pw - px, y_n * ph - py, 1.0)
    return out


def _mask_iou_recall(pred: np.ndarray, gt: np.ndarray) -> Tuple[float, float]:
    p_b, g_b = pred > 0, gt > 0
    inter = float(np.count_nonzero(p_b & g_b))
    union = float(np.count_nonzero(p_b | g_b))
    g_sum = float(np.count_nonzero(g_b))
    return (inter / union if union > 0 else 1.0), (inter / g_sum if g_sum > 0 else 1.0)


def _petiole_trace_px(kps: Dict[str, Tuple[float, float, float]], conf_th: float = 0.25) -> float:
    pts = [
        (kps[nm][0], kps[nm][1])
        for nm in ("lamina_base", "petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip")
        if nm in kps and kps[nm][2] >= conf_th
    ]
    if len(pts) < 2 or not any(nm in kps and kps[nm][2] >= conf_th for nm in ("petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip")):
        return 0.0
    return float(sum(math.hypot(pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1]) for i in range(len(pts) - 1)))


def _predict_seg_masks(model: ultra_rep.YOLO, crop_bgr: np.ndarray) -> Dict[int, np.ndarray]:
    h, w = crop_bgr.shape[:2]
    out = {0: np.zeros((h, w), dtype=np.uint8), 1: np.zeros((h, w), dtype=np.uint8)}
    res = model.predict(crop_bgr, imgsz=1024, conf=0.30, retina_masks=True, verbose=False)
    if not res or res[0].masks is None or len(res[0].boxes) == 0:
        return out
    r0 = res[0]
    insts = build_instances(r0.masks.data, r0.boxes.cls, r0.boxes.conf, r0.names, (h, w), min_area_px=64)
    for inst in insts:
        nm = inst.cls_name.lower()
        cid = 0 if nm == "leaf" else (1 if nm == "petiole" else -1)
        if cid in out and len(inst.polygon) >= 3:
            cv2.fillPoly(out[cid], [np.round(inst.polygon).astype(np.int32).reshape(-1, 1, 2)], 255)
    return out


def _predict_pose_kps(pose_model: LeafLandmarkPose, crop_bgr: np.ndarray) -> Dict[str, Tuple[float, float, float]]:
    leaves = pose_model.predict(crop_bgr)
    if not leaves:
        return {}
    return max(leaves, key=lambda d: len(d))


def _draw_overlay(
    crop_bgr: np.ndarray,
    seg_m: Dict[int, np.ndarray],
    kps: Dict[str, Tuple[float, float, float]],
    title: str,
    hdr_bgr: Tuple[int, int, int],
    panel_sz: int = 440,
) -> np.ndarray:
    vis = crop_bgr.copy()
    if np.any(seg_m[0] > 0):
        vis[seg_m[0] > 0] = (0.70 * vis[seg_m[0] > 0] + 0.30 * np.array([105, 225, 50])).astype(np.uint8)
        c0, _ = cv2.findContours(seg_m[0], cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        cv2.drawContours(vis, c0, -1, (50, 235, 30), 2, cv2.LINE_AA)
    if np.any(seg_m[1] > 0):
        vis[seg_m[1] > 0] = (0.55 * vis[seg_m[1] > 0] + 0.45 * np.array([0, 145, 255])).astype(np.uint8)
        c1, _ = cv2.findContours(seg_m[1], cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        cv2.drawContours(vis, c1, -1, (0, 130, 255), 2, cv2.LINE_AA)
    mv = [(int(round(kps[f"midvein_{i}"][0])), int(round(kps[f"midvein_{i}"][1]))) for i in range(15) if f"midvein_{i}" in kps and kps[f"midvein_{i}"][2] >= 0.25]
    if len(mv) >= 2:
        cv2.polylines(vis, [np.array(mv, dtype=np.int32).reshape(-1, 1, 2)], False, (255, 235, 0), 2, cv2.LINE_AA)
    pet = [(int(round(kps[nm][0])), int(round(kps[nm][1]))) for nm in ("lamina_base", "petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip") if nm in kps and kps[nm][2] >= 0.25]
    if len(pet) >= 2 and any(nm in kps and kps[nm][2] >= 0.25 for nm in ("petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip")):
        cv2.polylines(vis, [np.array(pet, dtype=np.int32).reshape(-1, 1, 2)], False, (240, 40, 255), 2, cv2.LINE_AA)
        cv2.circle(vis, pet[-1], 4, (240, 40, 255), -1, cv2.LINE_AA)
    if "lamina_base" in kps and kps["lamina_base"][2] >= 0.25:
        pb = (int(round(kps["lamina_base"][0])), int(round(kps["lamina_base"][1])))
        cv2.circle(vis, pb, 6, (0, 0, 0), -1, cv2.LINE_AA)
        cv2.circle(vis, pb, 4, (0, 255, 255), -1, cv2.LINE_AA)
    if "lamina_tip" in kps and kps["lamina_tip"][2] >= 0.25:
        cv2.circle(vis, (int(round(kps["lamina_tip"][0])), int(round(kps["lamina_tip"][1]))), 4, (50, 50, 255), -1, cv2.LINE_AA)

    hdr_h = 34
    h, w = vis.shape[:2]
    sc = min(panel_sz / max(w, 1), (panel_sz - hdr_h) / max(h, 1))
    rsz = cv2.resize(vis, (max(1, int(round(w * sc))), max(1, int(round(h * sc)))), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    panel = np.full((panel_sz, panel_sz, 3), 245, dtype=np.uint8)
    panel[:hdr_h, :] = hdr_bgr
    y0, x0 = hdr_h + ((panel_sz - hdr_h) - rsz.shape[0]) // 2, (panel_sz - rsz.shape[1]) // 2
    panel[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz
    cv2.putText(panel, title[:52], (8, 22), cv2.FONT_HERSHEY_SIMPLEX, 0.48, (255, 255, 255), 1, cv2.LINE_AA)
    cv2.rectangle(panel, (0, 0), (panel_sz - 1, panel_sz - 1), (45, 45, 45), 1)
    return panel


def _eval_plant_det(model: ultra_rep.YOLO, det_root: Path) -> Dict[str, float]:
    """Evaluate Leaf_WHOLE (cls=0) and non-leaf organ recall + mean IoU on held-out val sheets."""
    img_dir, lbl_dir = det_root / "images" / "val", det_root / "labels" / "val"
    lw_ious, lw_hits, lw_tot = [], 0, 0
    org_hits, org_tot = 0, 0
    for img_p in sorted(img_dir.glob("*.jpg")):
        im = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
        if im is None:
            continue
        h, w = im.shape[:2]
        gt_boxes = []
        lp = lbl_dir / f"{img_p.stem}.txt"
        if lp.is_file():
            for ln in lp.read_text(encoding="utf-8").splitlines():
                t = ln.strip().split()
                if len(t) == 5:
                    cid = int(t[0])
                    xc, yc, bw, bh = float(t[1]) * w, float(t[2]) * h, float(t[3]) * w, float(t[4]) * h
                    gt_boxes.append((cid, xc - bw / 2, yc - bh / 2, xc + bw / 2, yc + bh / 2))
        res = model.predict(im, imgsz=1280, conf=0.25, verbose=False)
        preds = []
        if res and len(res[0].boxes) > 0:
            for xy, cl in zip(res[0].boxes.xyxy, res[0].boxes.cls):
                preds.append((int(cl), float(xy[0]), float(xy[1]), float(xy[2]), float(xy[3])))
        for g_cid, gx1, gy1, gx2, gy2 in gt_boxes:
            best_i = 0.0
            for p_cid, px1, py1, px2, py2 in preds:
                if p_cid != g_cid:
                    continue
                ix1, iy1, ix2, iy2 = max(gx1, px1), max(gy1, py1), min(gx2, px2), min(gy2, py2)
                inter = max(0.0, ix2 - ix1) * max(0.0, iy2 - iy1)
                if inter <= 0:
                    continue
                ua = (gx2 - gx1) * (gy2 - gy1) + (px2 - px1) * (py2 - py1) - inter
                best_i = max(best_i, inter / max(ua, 1e-6))
            if g_cid == 0:
                lw_tot += 1
                lw_ious.append(best_i)
                if best_i >= 0.50:
                    lw_hits += 1
            else:
                org_tot += 1
                if best_i >= 0.50:
                    org_hits += 1
    return {
        "n_val_sheets": len(list(img_dir.glob("*.jpg"))),
        "leaf_whole_recall_50": round(lw_hits / max(lw_tot, 1), 4),
        "leaf_whole_mean_iou": round(float(np.mean(lw_ious)) if lw_ious else 0.0, 4),
        "other_organ_recall_50": round(org_hits / max(org_tot, 1), 4),
    }


def _resolve_stage_onnx(models_dir: Path, stage: str) -> Path:
    """Resolve `model.onnx` in either flat `<dir>/<stage>/model.onnx` or modelhub nested layout."""
    direct = models_dir / stage / "model.onnx"
    if direct.is_file():
        return direct
    nested = sorted((models_dir / stage).glob("*/model.onnx"))
    if nested:
        return nested[0]
    raise FileNotFoundError(f"Could not locate ONNX model for stage '{stage}' under {models_dir}")


def _save_png_300dpi(path: Path, bgr_img: np.ndarray) -> None:
    """Save BGR image as 300-DPI PNG using Pillow when available, falling back to OpenCV."""
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        from PIL import Image
        rgb = cv2.cvtColor(bgr_img, cv2.COLOR_BGR2RGB)
        Image.fromarray(rgb).save(str(path), format="PNG", dpi=(300, 300))
    except Exception:
        cv2.imwrite(str(path), bgr_img)


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate Vanilla vs Fine-Tuned Packera LM3 ONNX on held-out val.")
    parser.add_argument("--dataset-root", type=Path, required=True)
    parser.add_argument("--vanilla-models-dir", type=Path, required=True)
    parser.add_argument("--ft-models-dir", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-plate", type=Path, required=True)
    parser.add_argument("--skip-plant-det", action="store_true", help="Evaluate leaf_segmenter + landmark_detector only")
    args = parser.parse_args()

    providers = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    ds_root = args.dataset_root.resolve()
    manifest = json.loads((ds_root / "qa_manifest.json").read_text(encoding="utf-8"))
    val_samples = [r for r in manifest["samples"] if r["split"] == "val"]

    models: Dict[str, Dict[str, Any]] = {}
    for tag, mdir in (("vanilla", args.vanilla_models_dir.resolve()), ("finetuned", args.ft_models_dir.resolve())):
        models[tag] = {
            "seg": ultra_rep.YOLO(str(_resolve_stage_onnx(mdir, "leaf_segmenter")), task="segment", providers=providers),
            "pose": LeafLandmarkPose(str(_resolve_stage_onnx(mdir, "landmark_detector")), conf=0.10, imgsz=640, providers=providers),
        }
        if not args.skip_plant_det:
            models[tag]["det"] = ultra_rep.YOLO(str(_resolve_stage_onnx(mdir, "plant_detector")), task="detect", providers=providers)

    cats = ("lyrate_recovered", "lyrate_clean", "basal_replay", "cauline_sessile_neg")
    stats: Dict[str, List[float]] = {f"{t}__{c}__{m}": [] for t in ("vanilla", "finetuned") for c in cats for m in ("leaf_iou", "leaf_rec", "pet_iou", "pet_fp_mask", "lb_err_px", "pet_len_err_px", "caul_pet_fp_pose", "caul_pet_px")}
    visual_rows: Dict[str, List[Tuple[np.ndarray, np.ndarray]]] = {c: [] for c in cats}

    for rec in val_samples:
        sk, cat = rec["sample_key"], rec["category"]
        img_p = ds_root / "yolo_seg" / "images" / "val" / f"{sk}.jpg"
        crop_bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
        if crop_bgr is None:
            continue
        hw = crop_bgr.shape[:2]
        gt_seg = _parse_yolo_seg_gt(ds_root / "yolo_seg" / "labels" / "val" / f"{sk}.txt", hw)
        gt_kps = _parse_yolo_pose_gt(ds_root / "yolo_pose" / "labels" / "val" / f"{sk}.txt", hw)
        gt_lb = gt_kps.get("lamina_base")
        gt_pet_px = _petiole_trace_px(gt_kps, conf_th=0.25)

        preds_pair = {}
        for tag in ("vanilla", "finetuned"):
            pm = _predict_seg_masks(models[tag]["seg"], crop_bgr)
            pk = _predict_pose_kps(models[tag]["pose"], crop_bgr)
            preds_pair[tag] = (pm, pk)

            liou, lrec = _mask_iou_recall(pm[0], gt_seg[0])
            stats[f"{tag}__{cat}__leaf_iou"].append(liou)
            stats[f"{tag}__{cat}__leaf_rec"].append(lrec)
            if cat == "cauline_sessile_neg":
                stats[f"{tag}__{cat}__pet_fp_mask"].append(1.0 if int(np.count_nonzero(pm[1])) >= 30 else 0.0)
                p_len = _petiole_trace_px(pk, conf_th=0.25)
                stats[f"{tag}__{cat}__caul_pet_fp_pose"].append(1.0 if p_len >= 5.0 else 0.0)
                stats[f"{tag}__{cat}__caul_pet_px"].append(p_len)
            else:
                if np.any(gt_seg[1] > 0):
                    piou, _ = _mask_iou_recall(pm[1], gt_seg[1])
                    stats[f"{tag}__{cat}__pet_iou"].append(piou)
                p_len = _petiole_trace_px(pk, conf_th=0.25)
                stats[f"{tag}__{cat}__pet_len_err_px"].append(abs(p_len - gt_pet_px))
            if gt_lb is not None and "lamina_base" in pk:
                stats[f"{tag}__{cat}__lb_err_px"].append(math.hypot(pk["lamina_base"][0] - gt_lb[0], pk["lamina_base"][1] - gt_lb[1]))

        # Collect crisp visual comparison panels (up to 4 lyrate, 2 replay, 3 cauline)
        sp_s = rec["species"].replace("Packera ", "P. ")
        v_p = _draw_overlay(crop_bgr, preds_pair["vanilla"][0], preds_pair["vanilla"][1], f"VANILLA | {sp_s} ({rec['catalogNumber']})", (75, 45, 130))
        f_p = _draw_overlay(crop_bgr, preds_pair["finetuned"][0], preds_pair["finetuned"][1], f"FINE-TUNED | {sp_s} ({rec['catalogNumber']})", (30, 125, 45))
        visual_rows[cat].append((v_p, f_p))

    summary: Dict[str, Any] = {"n_val_crops": len(val_samples), "seg_and_pose": {}, "plant_detector": {}}
    for cat in cats:
        cat_out: Dict[str, Any] = {}
        for tag in ("vanilla", "finetuned"):
            d_c: Dict[str, Any] = {}
            for m in ("leaf_iou", "leaf_rec", "pet_iou", "pet_fp_mask", "lb_err_px", "pet_len_err_px", "caul_pet_fp_pose", "caul_pet_px"):
                vals = stats[f"{tag}__{cat}__{m}"]
                if vals:
                    d_c[m] = round(float(np.median(vals) if "err" in m else np.mean(vals)), 4)
            if d_c:
                cat_out[tag] = d_c
        if cat_out:
            summary["seg_and_pose"][cat] = cat_out
    if not args.skip_plant_det:
        for tag in ("vanilla", "finetuned"):
            summary["plant_detector"][tag] = _eval_plant_det(models[tag]["det"], ds_root / "yolo_det")

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Assemble 300-DPI 4-col grid (up to 4 lyrate, 2 replay/lyrate_clean, 2 cauline = 8 before/after pairs)
    selected_pairs = (
        visual_rows["lyrate_recovered"][:4]
        + (visual_rows["lyrate_clean"][:1] + visual_rows["basal_replay"][:1] if visual_rows["lyrate_clean"] else visual_rows["basal_replay"][:2])
        + visual_rows["cauline_sessile_neg"][:2]
    )
    if selected_pairs:
        psz = 440
        title_h = 56
        n_rows = (len(selected_pairs) + 1) // 2
        canvas = np.full((title_h + n_rows * psz, 4 * psz, 3), 235, dtype=np.uint8)
        canvas[:title_h, :] = (28, 32, 38)
        cv2.putText(
            canvas,
            "Held-Out Val Comparison: Vanilla LeafMachine3 ONNX vs. Fine-Tuned Packera ONNX (Green=Leaf | Orange=Petiole | YellowDot=lamina_base | Magenta=PetiolePose)",
            (14, 36), cv2.FONT_HERSHEY_SIMPLEX, 0.56, (255, 255, 255), 2, cv2.LINE_AA,
        )
        for idx_p, (vp, fp) in enumerate(selected_pairs):
            r_i, pair_c = divmod(idx_p, 2)
            y0 = title_h + r_i * psz
            x0 = pair_c * 2 * psz
            canvas[y0 : y0 + psz, x0 : x0 + psz] = vp
            canvas[y0 : y0 + psz, x0 + psz : x0 + 2 * psz] = fp
        _save_png_300dpi(args.out_plate, canvas)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
