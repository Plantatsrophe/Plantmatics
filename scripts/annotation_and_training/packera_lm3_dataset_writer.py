#!/usr/bin/env python3
"""
Ultralytics YOLO dataset writers (det, seg, pose) and numbered 25-panel visual QA
contact sheet renderers aligned with LeafMachine3's exact native model specs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
import yaml

from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import (
    LM3_FLIP_IDX,
    LM3_KPT_NAMES,
    LM3_PLANT_CLASSES,
    LM3_SEG_CLASSES,
    LM3_WHITE_PAD_FRAC,
    mask_all_contours_xy,
    mask_largest_contour_xy,
)


def _clip01(v: float) -> float:
    return float(max(0.0, min(1.0, v)))


def write_dataset_yamls(out_root: Path) -> Dict[str, Path]:
    """Write Ultralytics data.yaml manifests for yolo_det, yolo_seg, and yolo_pose."""
    out_paths: Dict[str, Path] = {}

    det_dir = (out_root / "yolo_det").resolve()
    det_yaml = det_dir / "data.yaml"
    det_yaml.parent.mkdir(parents=True, exist_ok=True)
    det_yaml.write_text(
        yaml.safe_dump(
            {
                "path": str(det_dir),
                "train": "images/train",
                "val": "images/val",
                "nc": len(LM3_PLANT_CLASSES),
                "names": {i: nm for i, nm in enumerate(LM3_PLANT_CLASSES)},
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    out_paths["det"] = det_yaml

    seg_dir = (out_root / "yolo_seg").resolve()
    seg_yaml = seg_dir / "data.yaml"
    seg_yaml.parent.mkdir(parents=True, exist_ok=True)
    seg_yaml.write_text(
        yaml.safe_dump(
            {
                "path": str(seg_dir),
                "train": "images/train",
                "val": "images/val",
                "nc": len(LM3_SEG_CLASSES),
                "names": {i: nm for i, nm in enumerate(LM3_SEG_CLASSES)},
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    out_paths["seg"] = seg_yaml

    pose_dir = (out_root / "yolo_pose").resolve()
    pose_yaml = pose_dir / "data.yaml"
    pose_yaml.parent.mkdir(parents=True, exist_ok=True)
    pose_yaml.write_text(
        yaml.safe_dump(
            {
                "path": str(pose_dir),
                "train": "images/train",
                "val": "images/val",
                "nc": 1,
                "names": {0: "leaf"},
                "kpt_shape": [len(LM3_KPT_NAMES), 3],
                "flip_idx": list(LM3_FLIP_IDX),
                "keypoint_names": list(LM3_KPT_NAMES),
                "white_pad_frac": LM3_WHITE_PAD_FRAC,
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    out_paths["pose"] = pose_yaml
    return out_paths


def write_yolo_det_sample(
    out_root: Path,
    split: str,
    stem: str,
    sheet_bgr: np.ndarray,
    boxes: Sequence[Tuple[int, float, float, float, float]],
) -> Path:
    """Write one working-frame sheet image and 9-class YOLO-det label file."""
    h, w = sheet_bgr.shape[:2]
    img_dir = out_root / "yolo_det" / "images" / split
    lbl_dir = out_root / "yolo_det" / "labels" / split
    img_dir.mkdir(parents=True, exist_ok=True)
    lbl_dir.mkdir(parents=True, exist_ok=True)

    img_p = img_dir / f"{stem}.jpg"
    lbl_p = lbl_dir / f"{stem}.txt"
    cv2.imwrite(str(img_p), sheet_bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])

    lines: List[str] = []
    for cls_id, x1, y1, x2, y2 in boxes:
        bx1, by1 = max(0.0, min(float(w), float(x1))), max(0.0, min(float(h), float(y1)))
        bx2, by2 = max(0.0, min(float(w), float(x2))), max(0.0, min(float(h), float(y2)))
        bw, bh = bx2 - bx1, by2 - by1
        if bw < 2.0 or bh < 2.0:
            continue
        xc, yc = 0.5 * (bx1 + bx2), 0.5 * (by1 + by2)
        lines.append(f"{int(cls_id)} {_clip01(xc / w):.6f} {_clip01(yc / h):.6f} {_clip01(bw / w):.6f} {_clip01(bh / h):.6f}")
    lbl_p.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
    return img_p


def write_yolo_seg_and_pose_sample(
    out_root: Path,
    split: str,
    sample_key: str,
    crop_bgr: np.ndarray,
    leaf_mask_u8: np.ndarray,
    pet_mask_u8: Optional[np.ndarray],
    hole_mask_u8: Optional[np.ndarray],
    kps_local: Dict[str, Tuple[float, float, float]],
) -> Tuple[Optional[Path], Optional[Path]]:
    """Write matched YOLO-seg (unpadded crop) and YOLO-pose (10% white-padded crop) image + label pairs."""
    h, w = crop_bgr.shape[:2]
    leaf_poly = mask_largest_contour_xy(leaf_mask_u8)
    if leaf_poly is None or len(leaf_poly) < 3:
        return None, None

    seg_img_dir = out_root / "yolo_seg" / "images" / split
    seg_lbl_dir = out_root / "yolo_seg" / "labels" / split
    pose_img_dir = out_root / "yolo_pose" / "images" / split
    pose_lbl_dir = out_root / "yolo_pose" / "labels" / split
    for d in (seg_img_dir, seg_lbl_dir, pose_img_dir, pose_lbl_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. YOLO-seg (exact Leaf_WHOLE crop frame, classes 0: Leaf, 1: Petiole, 2: Hole)
    seg_img_p = seg_img_dir / f"{sample_key}.jpg"
    seg_lbl_p = seg_lbl_dir / f"{sample_key}.txt"
    cv2.imwrite(str(seg_img_p), crop_bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])

    seg_lines: List[str] = []
    def _poly_line(cid: int, poly: np.ndarray) -> str:
        coords = " ".join(f"{_clip01(float(x) / w):.6f} {_clip01(float(y) / h):.6f}" for x, y in poly)
        return f"{cid} {coords}"

    seg_lines.append(_poly_line(0, leaf_poly))
    if pet_mask_u8 is not None and int(np.count_nonzero(pet_mask_u8)) >= 25:
        pet_poly = mask_largest_contour_xy(pet_mask_u8)
        if pet_poly is not None and len(pet_poly) >= 3:
            seg_lines.append(_poly_line(1, pet_poly))
    if hole_mask_u8 is not None and int(np.count_nonzero(hole_mask_u8)) >= 20:
        for hp in mask_all_contours_xy(hole_mask_u8):
            seg_lines.append(_poly_line(2, hp))
    seg_lbl_p.write_text("\n".join(seg_lines) + "\n", encoding="utf-8")

    # 2. YOLO-pose (10% white border matching LeafLandmarkPose._pad_white(), 31 keypoints)
    px, py = round(w * LM3_WHITE_PAD_FRAC), round(h * LM3_WHITE_PAD_FRAC)
    padded = cv2.copyMakeBorder(crop_bgr, py, py, px, px, cv2.BORDER_CONSTANT, value=(255, 255, 255))
    ph, pw = padded.shape[:2]
    pose_img_p = pose_img_dir / f"{sample_key}.jpg"
    pose_lbl_p = pose_lbl_dir / f"{sample_key}.txt"
    cv2.imwrite(str(pose_img_p), padded, [int(cv2.IMWRITE_JPEG_QUALITY), 95])

    union_m = (leaf_mask_u8 > 0) | ((pet_mask_u8 > 0) if pet_mask_u8 is not None else False)
    uy, ux = np.where(union_m)
    bx1, by1 = float(ux.min() + px), float(uy.min() + py)
    bx2, by2 = float(ux.max() + px), float(uy.max() + py)
    xc, yc = 0.5 * (bx1 + bx2) / pw, 0.5 * (by1 + by2) / ph
    bw, bh = max(2.0, bx2 - bx1) / pw, max(2.0, by2 - by1) / ph

    kpt_tokens: List[str] = []
    for kname in LM3_KPT_NAMES:
        kp = kps_local.get(kname)
        if kp is not None and float(kp[2]) >= 0.20 and math.isfinite(kp[0]) and math.isfinite(kp[1]):
            kx_p, ky_p = float(kp[0]) + px, float(kp[1]) + py
            if 0.0 <= kx_p < pw and 0.0 <= ky_p < ph:
                kpt_tokens.append(f"{_clip01(kx_p / pw):.6f} {_clip01(ky_p / ph):.6f} 2")
                continue
        kpt_tokens.append("0.000000 0.000000 0")

    pose_line = f"0 {_clip01(xc):.6f} {_clip01(yc):.6f} {_clip01(bw):.6f} {_clip01(bh):.6f} " + " ".join(kpt_tokens)
    pose_lbl_p.write_text(pose_line + "\n", encoding="utf-8")
    return seg_img_p, pose_img_p


def _draw_qa_panel(rec: Dict[str, Any], panel_size: int = 560) -> np.ndarray:
    """Render one annotated QA panel (560x560 BGR) with polygons, keypoints, and header badge."""
    crop = rec["crop_bgr"].copy()
    h, w = crop.shape[:2]
    cat_type = str(rec["category"])

    # Semi-transparent fills for restored Leaf (emerald) and Petiole (orange)
    overlay = crop.copy()
    leaf_m = rec["leaf_mask"]
    pet_m = rec.get("pet_mask")
    orig_m = rec.get("leaf_mask_orig")
    if leaf_m is not None:
        overlay[leaf_m > 0] = (0.72 * overlay[leaf_m > 0] + 0.28 * np.array([105, 225, 50])).astype(np.uint8)
    if pet_m is not None and int(np.count_nonzero(pet_m)) > 0:
        overlay[pet_m > 0] = (0.58 * overlay[pet_m > 0] + 0.42 * np.array([0, 145, 255])).astype(np.uint8)
    vis = overlay

    # Original LM3 leaf contour in dashed-style yellow-cyan on recovered leaves so delta pops out
    if cat_type == "lyrate_recovered" and orig_m is not None:
        c_o, _ = cv2.findContours((orig_m > 0).astype(np.uint8) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        cv2.drawContours(vis, c_o, -1, (255, 255, 0), 1, cv2.LINE_AA)

    # Final Leaf contour (emerald green) and Petiole contour (vivid orange)
    if leaf_m is not None:
        c_l, _ = cv2.findContours((leaf_m > 0).astype(np.uint8) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        cv2.drawContours(vis, c_l, -1, (60, 235, 30), 2, cv2.LINE_AA)
    if pet_m is not None and int(np.count_nonzero(pet_m)) > 0:
        c_p, _ = cv2.findContours((pet_m > 0).astype(np.uint8) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        cv2.drawContours(vis, c_p, -1, (0, 130, 255), 2, cv2.LINE_AA)

    # Keypoints: midvein (cyan), petiole trace (magenta), width (lime), lamina_base (yellow dot+ring), tip (red)
    kps = rec["kps_local"]
    mv_pts = [(int(round(kps[f"midvein_{i}"][0])), int(round(kps[f"midvein_{i}"][1]))) for i in range(15) if f"midvein_{i}" in kps and kps[f"midvein_{i}"][2] >= 0.20]
    if len(mv_pts) >= 2:
        cv2.polylines(vis, [np.array(mv_pts, dtype=np.int32).reshape(-1, 1, 2)], False, (255, 235, 0), 2, cv2.LINE_AA)
    pet_pts = [(int(round(kps[nm][0])), int(round(kps[nm][1]))) for nm in ("lamina_base", "petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip") if nm in kps and kps[nm][2] >= 0.20]
    if len(pet_pts) >= 2 and any(kps.get(f"petiole_{i}", (0, 0, 0))[2] >= 0.20 for i in range(5)):
        cv2.polylines(vis, [np.array(pet_pts, dtype=np.int32).reshape(-1, 1, 2)], False, (240, 40, 255), 2, cv2.LINE_AA)
        cv2.circle(vis, pet_pts[-1], 5, (240, 40, 255), -1, cv2.LINE_AA)
    wl, wr = kps.get("width_left"), kps.get("width_right")
    if wl and wr and wl[2] >= 0.20 and wr[2] >= 0.20:
        cv2.line(vis, (int(round(wl[0])), int(round(wl[1]))), (int(round(wr[0])), int(round(wr[1]))), (80, 255, 160), 1, cv2.LINE_AA)
    lb, lt = kps.get("lamina_base"), kps.get("lamina_tip")
    if lb and lb[2] >= 0.20:
        pt_b = (int(round(lb[0])), int(round(lb[1])))
        cv2.circle(vis, pt_b, 6, (0, 0, 0), -1, cv2.LINE_AA)
        cv2.circle(vis, pt_b, 4, (0, 255, 255), -1, cv2.LINE_AA)
    if lt and lt[2] >= 0.20:
        cv2.circle(vis, (int(round(lt[0])), int(round(lt[1]))), 4, (50, 50, 255), -1, cv2.LINE_AA)

    # Letterbox into panel_size x (panel_size - 48) below a crisp header bar
    hdr_h = 48
    body_h, body_w = panel_size - hdr_h, panel_size
    scale = min(body_w / max(w, 1), body_h / max(h, 1))
    nw, nh = max(1, int(round(w * scale))), max(1, int(round(h * scale)))
    resized = cv2.resize(vis, (nw, nh), interpolation=cv2.INTER_AREA if scale < 1.0 else cv2.INTER_LINEAR)
    panel = np.full((panel_size, panel_size, 3), 245, dtype=np.uint8)
    y0, x0 = hdr_h + (body_h - nh) // 2, (body_w - nw) // 2
    panel[y0 : y0 + nh, x0 : x0 + nw] = resized

    hdr_cols = {
        "lyrate_recovered": (25, 120, 45),
        "lyrate_clean": (135, 115, 20),
        "basal_replay": (145, 75, 20),
        "cauline_sessile_neg": (120, 35, 125),
    }
    hdr_tags = {
        "lyrate_recovered": "LYRATE",
        "lyrate_clean": "LYRATE-OK",
        "basal_replay": "REPLAY",
        "cauline_sessile_neg": "CAUL-NEG",
    }
    panel[:hdr_h, :] = hdr_cols.get(cat_type, (90, 90, 90))
    tag = hdr_tags.get(cat_type, cat_type.upper())
    sp_short = str(rec.get("species", "")).replace("Packera ", "P. ")
    delta_txt = f" +{int(round(100 * rec.get('added_area_frac', 0.0)))}%" if cat_type == "lyrate_recovered" else (" NO-PET" if cat_type == "cauline_sessile_neg" else "")
    line1 = f"#{rec['sample_id']:03d} | {tag}{delta_txt} | {sp_short} [{rec['split']}]"
    line2 = f"{rec['catalogNumber']} | det={rec['detection_id']} | pet:{rec.get('old_pet_px',0):.0f}->{rec.get('new_pet_px',0):.0f}px"
    cv2.putText(panel, line1[:52], (8, 19), cv2.FONT_HERSHEY_SIMPLEX, 0.50, (255, 255, 255), 1, cv2.LINE_AA)
    cv2.putText(panel, line2[:56], (8, 39), cv2.FONT_HERSHEY_SIMPLEX, 0.43, (225, 240, 255), 1, cv2.LINE_AA)
    cv2.rectangle(panel, (0, 0), (panel_size - 1, panel_size - 1), (40, 40, 40), 2)
    return panel


def render_qa_contact_sheets(
    records: Sequence[Dict[str, Any]],
    out_dir: Path,
    grid_cols: int = 5,
    grid_rows: int = 5,
    panel_size: int = 560,
) -> List[Path]:
    """Render numbered 25-panel visual QA contact sheets into `out_dir`."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for old_f in out_dir.glob("qa_sheet_*.png"):
        old_f.unlink(missing_ok=True)
    per_page = grid_cols * grid_rows
    paths: List[Path] = []
    for p_idx in range(0, len(records), per_page):
        chunk = records[p_idx : p_idx + per_page]
        page_num = (p_idx // per_page) + 1
        title_h = 54
        canvas = np.full((title_h + grid_rows * panel_size, grid_cols * panel_size, 3), 235, dtype=np.uint8)
        canvas[:title_h, :] = (28, 32, 38)
        s0, s1 = chunk[0]["sample_id"], chunk[-1]["sample_id"]
        hdr = (
            f"Packera LM3 Fine-Tuning QA Sheet {page_num:02d} (#{s0:03d}-#{s1:03d}) | "
            f"Green=Leaf | Orange=Petiole | YellowDot=lamina_base | Cyan=Midvein | Magenta=PetiolePose | CyanThin=OrigLM3"
        )
        cv2.putText(canvas, hdr, (16, 35), cv2.FONT_HERSHEY_SIMPLEX, 0.68, (255, 255, 255), 2, cv2.LINE_AA)
        for i, rec in enumerate(chunk):
            r_i, c_i = divmod(i, grid_cols)
            y_off = title_h + r_i * panel_size
            x_off = c_i * panel_size
            canvas[y_off : y_off + panel_size, x_off : x_off + panel_size] = _draw_qa_panel(rec, panel_size)
        out_p = out_dir / f"qa_sheet_{page_num:02d}_ids_{s0:03d}_{s1:03d}.png"
        cv2.imwrite(str(out_p), canvas)
        paths.append(out_p)
    return paths


def render_det_expansion_sheet(
    det_previews: Sequence[Dict[str, Any]],
    out_png: Path,
    grid_cols: int = 3,
    grid_rows: int = 3,
    panel_size: int = 720,
) -> Optional[Path]:
    """Render a 9-panel full-sheet QA grid showing native vs. expanded Leaf_WHOLE detection boxes."""
    if not det_previews:
        return None
    out_png.parent.mkdir(parents=True, exist_ok=True)
    chunk = det_previews[: grid_cols * grid_rows]
    title_h = 54
    canvas = np.full((title_h + grid_rows * panel_size, grid_cols * panel_size, 3), 235, dtype=np.uint8)
    canvas[:title_h, :] = (28, 32, 38)
    cv2.putText(
        canvas,
        "Plant Detector Box Expansion QA | Red=Original LM3 Leaf_WHOLE | BrightGreen=Expanded Lyrate Leaf_WHOLE | Gray=Other Organs",
        (16, 35),
        cv2.FONT_HERSHEY_SIMPLEX,
        0.65,
        (255, 255, 255),
        2,
        cv2.LINE_AA,
    )
    for i, item in enumerate(chunk):
        img = item["sheet_bgr"].copy()
        for cid, x1, y1, x2, y2 in item["other_boxes"]:
            cv2.rectangle(img, (int(x1), int(y1)), (int(x2), int(y2)), (160, 160, 160), 2)
        for x1, y1, x2, y2 in item["orig_expanded_boxes"]:
            cv2.rectangle(img, (int(x1), int(y1)), (int(x2), int(y2)), (30, 30, 235), 4)
        for x1, y1, x2, y2 in item["new_expanded_boxes"]:
            cv2.rectangle(img, (int(x1), int(y1)), (int(x2), int(y2)), (30, 235, 60), 5)
        h, w = img.shape[:2]
        hdr_h = 36
        sc = min(panel_size / max(w, 1), (panel_size - hdr_h) / max(h, 1))
        rsz = cv2.resize(img, (max(1, int(w * sc)), max(1, int(h * sc))), interpolation=cv2.INTER_AREA)
        p = np.full((panel_size, panel_size, 3), 245, dtype=np.uint8)
        p[:hdr_h, :] = (35, 70, 45)
        y0, x0 = hdr_h + ((panel_size - hdr_h) - rsz.shape[0]) // 2, (panel_size - rsz.shape[1]) // 2
        p[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz
        lbl = f"{item['catalogNumber']} | {item['species'].replace('Packera ', 'P. ')} | expanded={len(item['new_expanded_boxes'])} [{item['split']}]"
        cv2.putText(p, lbl[:60], (8, 24), cv2.FONT_HERSHEY_SIMPLEX, 0.52, (255, 255, 255), 1, cv2.LINE_AA)
        r_i, c_i = divmod(i, grid_cols)
        canvas[title_h + r_i * panel_size : title_h + (r_i + 1) * panel_size, c_i * panel_size : (c_i + 1) * panel_size] = p
    cv2.imwrite(str(out_png), canvas)
    return out_png

