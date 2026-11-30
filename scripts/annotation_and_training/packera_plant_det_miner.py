#!/usr/bin/env python3
"""
Automated multi-cue proposal miner for Packera `plant_detector` (`yolo26x_det_1280`)
running inside `.venv_LM3` on CUDA. Combines:
  1. 4x Test-Time Augmentation (`orig@1280`, `hflip@1280`, `vflip@1280`, `orig@1600`,
     `conf=0.06`) via vanilla `plant_detector` + `UNet++` `specimen_mask` + archival
     exclusion + capitulum phenology verification to recover missed `Roots` (7) and
     missed capitula (`Flower_ONE` 4, `Flower_MANY` 5, `Seed_Fruit_ONE` 2,
     `Seed_Fruit_MANY` 3, `Bud` 6).
  2. Round 2 fine-tuned `leaf_segmenter` on padded basal `Leaf_WHOLE` crops to
     auto-expand tight vanilla boxes that clipped lower lateral pinnae.
  3. `UNet++` + archival overlap screening to propose deletions of archival false
     positives (`FP-DROP`).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for p_ins in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if p_ins not in sys.path:
        sys.path.insert(0, p_ins)

from leafmachine3.inference import ultra_replacements as ultra_rep
from leafmachine3.inference.leaf_segmenter import build_instances
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES
from scripts.vision.capitulum_phenology_classifier import classify_single_capitulum

_NAME_TO_CID: Dict[str, int] = {nm: i for i, nm in enumerate(LM3_PLANT_CLASSES)}
_REPRO_CIDS: Set[int] = {2, 3, 4, 5, 6}
_ARCHIVAL_EXCLUDE: Set[str] = {"Label", "Barcode", "Colorcard", "Ruler"}


def _iou(a: Sequence[float], b: Sequence[float]) -> float:
    ix1, iy1 = max(a[0], b[0]), max(a[1], b[1])
    ix2, iy2 = min(a[2], b[2]), min(a[3], b[3])
    inter = max(0.0, ix2 - ix1) * max(0.0, iy2 - iy1)
    if inter <= 0.0:
        return 0.0
    aa = max(0.0, a[2] - a[0]) * max(0.0, a[3] - a[1])
    ba = max(0.0, b[2] - b[0]) * max(0.0, b[3] - b[1])
    return inter / max(aa + ba - inter, 1e-6)


def _overlap_frac_of_a(a: Sequence[float], b: Sequence[float]) -> float:
    ix1, iy1 = max(a[0], b[0]), max(a[1], b[1])
    ix2, iy2 = min(a[2], b[2]), min(a[3], b[3])
    inter = max(0.0, ix2 - ix1) * max(0.0, iy2 - iy1)
    aa = max(1e-6, (a[2] - a[0]) * (a[3] - a[1]))
    return inter / aa


def _mask_overlap_frac(box: Sequence[float], mask_u8: np.ndarray) -> float:
    h, w = mask_u8.shape[:2]
    x1, y1 = max(0, int(math.floor(box[0]))), max(0, int(math.floor(box[1])))
    x2, y2 = min(w, int(math.ceil(box[2]))), min(h, int(math.ceil(box[3])))
    if x2 <= x1 or y2 <= y1:
        return 0.0
    sub = mask_u8[y1:y2, x1:x2]
    return float(np.count_nonzero(sub > 0)) / float(sub.size)


def _run_4x_tta_det(det_model: ultra_rep.YOLO, img_bgr: np.ndarray, conf_low: float = 0.06) -> List[Dict[str, Any]]:
    """Run 4-view TTA (orig@1280, hflip@1280, vflip@1280, orig@1600) and cluster agreeing boxes."""
    h, w = img_bgr.shape[:2]
    raw_preds: List[Tuple[int, float, float, float, float, float, int]] = []  # (cid, x1,y1,x2,y2, conf, view_id)

    views = [
        (0, img_bgr, 1280, False, False),
        (1, cv2.flip(img_bgr, 1), 1280, True, False),
        (2, cv2.flip(img_bgr, 0), 1280, False, True),
        (3, img_bgr, 1600, False, False),
    ]
    for vid, v_img, sz, hf, vf in views:
        res = det_model.predict(v_img, imgsz=sz, conf=conf_low, iou=0.50, verbose=False)
        if not res or len(res[0].boxes) == 0:
            continue
        for xy, cf, cl in zip(res[0].boxes.xyxy, res[0].boxes.conf, res[0].boxes.cls):
            cid = int(cl)
            if cid != 7 and cid not in _REPRO_CIDS:
                continue
            x1, y1, x2, y2 = float(xy[0]), float(xy[1]), float(xy[2]), float(xy[3])
            if hf:
                x1, x2 = float(w) - x2, float(w) - x1
            if vf:
                y1, y2 = float(h) - y2, float(h) - y1
            x1, y1 = max(0.0, min(float(w), x1)), max(0.0, min(float(h), y1))
            x2, y2 = max(0.0, min(float(w), x2)), max(0.0, min(float(h), y2))
            if (x2 - x1) >= 12.0 and (y2 - y1) >= 12.0:
                raw_preds.append((cid, x1, y1, x2, y2, float(cf), vid))

    # Greedy confidence-sorted WBF clustering per semantic group (Roots=7 vs Repro=2..6)
    raw_preds.sort(key=lambda r: -r[5])
    clusters: List[Dict[str, Any]] = []
    for cid, x1, y1, x2, y2, cf, vid in raw_preds:
        grp = "root" if cid == 7 else "repro"
        matched = None
        best_i = 0.0
        for cl_d in clusters:
            if cl_d["grp"] != grp:
                continue
            iv = _iou((x1, y1, x2, y2), cl_d["box"])
            if iv >= 0.42 and iv > best_i:
                best_i = iv
                matched = cl_d
        if matched is None:
            clusters.append({
                "grp": grp, "votes": [(cid, x1, y1, x2, y2, cf, vid)],
                "box": [x1, y1, x2, y2], "views": {vid},
            })
        else:
            matched["votes"].append((cid, x1, y1, x2, y2, cf, vid))
            matched["views"].add(vid)
            ws = [v[5] for v in matched["votes"]]
            wsum = sum(ws)
            matched["box"] = [
                sum(v[1] * v[5] for v in matched["votes"]) / wsum,
                sum(v[2] * v[5] for v in matched["votes"]) / wsum,
                sum(v[3] * v[5] for v in matched["votes"]) / wsum,
                sum(v[4] * v[5] for v in matched["votes"]) / wsum,
            ]

    out: List[Dict[str, Any]] = []
    for cl_d in clusters:
        c_scores: Dict[int, float] = defaultdict(float)
        max_cf = 0.0
        has_1600 = False
        for cid, _x1, _y1, _x2, _y2, cf, vid in cl_d["votes"]:
            c_scores[cid] += cf
            max_cf = max(max_cf, cf)
            if vid == 3 and cf >= 0.14:
                has_1600 = True
        best_cid = max(c_scores.items(), key=lambda kv: kv[1])[0]
        n_views = len(cl_d["views"])
        if n_views >= 2 or (has_1600 and max_cf >= 0.15):
            out.append({
                "cid": int(best_cid),
                "cls_name": LM3_PLANT_CLASSES[best_cid],
                "box": [round(float(v), 2) for v in cl_d["box"]],
                "n_views": int(n_views),
                "max_conf": round(float(max_cf), 4),
                "sum_conf": round(float(sum(c_scores.values())), 4),
            })
    return out


def _propose_lyrate_box_expansion(
    seg_model: ultra_rep.YOLO,
    sheet_bgr: np.ndarray,
    spec_mask: np.ndarray,
    det_box: Tuple[float, float, float, float],
    other_leaf_boxes: Sequence[Tuple[float, float, float, float]],
    archival_boxes: Sequence[Tuple[float, float, float, float]],
) -> Optional[Dict[str, Any]]:
    """Run fine-tuned Round 2 leaf_segmenter on a 45%-padded crop to catch clipped lower pinnae."""
    h, w = sheet_bgr.shape[:2]
    bx1, by1, bx2, by2 = det_box
    bw, bh = bx2 - bx1, by2 - by1
    if bw < 35.0 or bh < 35.0:
        return None
    pad_x, pad_y = int(round(0.42 * bw)), int(round(0.45 * bh))
    wx1, wy1 = max(0, int(math.floor(bx1)) - pad_x), max(0, int(math.floor(by1)) - pad_y)
    wx2, wy2 = min(w, int(math.ceil(bx2)) + pad_x), min(h, int(math.ceil(by2)) + pad_y)
    crop = sheet_bgr[wy1:wy2, wx1:wx2]
    if crop.size == 0 or crop.shape[0] < 40 or crop.shape[1] < 40:
        return None
    res = seg_model.predict(crop, imgsz=1024, conf=0.35, retina_masks=True, verbose=False)
    if not res or res[0].masks is None or len(res[0].boxes) == 0:
        return None
    r0 = res[0]
    insts = build_instances(r0.masks.data, r0.boxes.cls, r0.boxes.conf, r0.names, crop.shape[:2], min_area_px=64)
    leaf_polys = [i.polygon for i in insts if i.cls_name.lower() == "leaf" and len(i.polygon) >= 3]
    pet_polys = [i.polygon for i in insts if i.cls_name.lower() == "petiole" and len(i.polygon) >= 3]
    if not leaf_polys:
        return None
    pts_leaf = np.vstack(leaf_polys)
    lx1, ly1 = float(pts_leaf[:, 0].min()) + wx1, float(pts_leaf[:, 1].min()) + wy1
    lx2, ly2 = float(pts_leaf[:, 0].max()) + wx1, float(pts_leaf[:, 1].max()) + wy1
    # Verify predicted leaf centers inside original box (same target leaf, not a neighbor)
    if _overlap_frac_of_a((bx1, by1, bx2, by2), (lx1, ly1, lx2, ly2)) < 0.45:
        return None
    all_pts = np.vstack(leaf_polys + pet_polys) if pet_polys else pts_leaf
    nx1 = max(0.0, min(bx1, float(all_pts[:, 0].min()) + wx1 - 4.0))
    ny1 = max(0.0, min(by1, float(all_pts[:, 1].min()) + wy1 - 4.0))
    nx2 = min(float(w), max(bx2, float(all_pts[:, 0].max()) + wx1 + 4.0))
    ny2 = min(float(h), max(by2, float(all_pts[:, 1].max()) + wy1 + 4.0))
    orig_area = max(1.0, bw * bh)
    new_area = max(1.0, (nx2 - nx1) * (ny2 - ny1))
    gain = (new_area - orig_area) / orig_area
    leaf_gain = (max(1.0, (lx2 - lx1) * (ly2 - ly1)) - orig_area) / orig_area
    if gain < 0.18 or gain > 2.20 or leaf_gain < 0.12:
        return None
    # Reject expansion if it swallows a distinct neighboring Leaf_WHOLE or archival tag
    if any(_overlap_frac_of_a(ob, (nx1, ny1, nx2, ny2)) >= 0.72 and _iou(ob, det_box) < 0.35 for ob in other_leaf_boxes):
        return None
    if any(_overlap_frac_of_a((nx1, ny1, nx2, ny2), ab) >= 0.35 for ab in archival_boxes):
        return None
    if _mask_overlap_frac((nx1, ny1, nx2, ny2), spec_mask) < 0.12:
        return None
    return {
        "new_box": [round(nx1, 2), round(ny1, 2), round(nx2, 2), round(ny2, 2)],
        "area_gain_frac": round(float(gain), 4),
        "leaf_gain_frac": round(float(leaf_gain), 4),
        "has_petiole": bool(pet_polys),
    }


def _load_work_img(spec: sqlite3.Row, smeta: Dict[str, str]) -> Optional[np.ndarray]:
    w, h = int(spec["width"] or 0), int(spec["height"] or 0)
    for p_str in (spec["working_path"], spec["original_path"], smeta.get("image_path")):
        if p_str and Path(str(p_str)).is_file():
            im = cv2.imread(str(p_str), cv2.IMREAD_COLOR)
            if im is not None and im.size > 0:
                if (w > 0 and h > 0) and (im.shape[1] != w or im.shape[0] != h):
                    im = cv2.resize(im, (w, h), interpolation=cv2.INTER_AREA)
                return im
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Mine automated Roots, Capitula, and Leaf_WHOLE proposals via 4x TTA + Round 2 seg.")
    parser.add_argument("--plantmatics-db", type=Path, required=True)
    parser.add_argument("--lm3-shard", type=str, action="append", required=True)
    parser.add_argument("--det-onnx", type=Path, required=True)
    parser.add_argument("--seg-onnx", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()

    # Read species + basal leaf_zone metadata from plantmatics.sqlite (strictly read-only)
    sp_by_cat: Dict[str, str] = {}
    basal_by_cat: Dict[str, List[Tuple[float, float, float, float]]] = defaultdict(list)
    pcon = sqlite3.connect(f"file:{args.plantmatics_db.resolve()}?mode=ro", uri=True)
    pcon.row_factory = sqlite3.Row
    try:
        for r in pcon.execute("SELECT catalogNumber, species_standardized FROM vouchers;").fetchall():
            sp_by_cat[str(r["catalogNumber"]).strip()] = str(r["species_standardized"] or "Packera sp.")
        for r in pcon.execute("SELECT catalogNumber, bbox_x1, bbox_y1, bbox_x2, bbox_y2 FROM extracted_leaves WHERE leaf_zone = 'basal';").fetchall():
            if r["bbox_x1"] is not None:
                basal_by_cat[str(r["catalogNumber"]).strip()].append((float(r["bbox_x1"]), float(r["bbox_y1"]), float(r["bbox_x2"]), float(r["bbox_y2"])))
    finally:
        pcon.close()

    prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    det_model = ultra_rep.YOLO(str(args.det_onnx.resolve()), task="detect", providers=prov)
    seg_model = ultra_rep.YOLO(str(args.seg_onnx.resolve()), task="segment", providers=prov)

    seen_cats: Set[str] = set()
    seen_hashes: Set[str] = set()
    sheets_out: Dict[str, Dict[str, Any]] = {}
    proposals: List[Dict[str, Any]] = []

    for spec_str in args.lm3_shard:
        db_s, map_s = spec_str.split("::", 1)
        smap = json.loads(Path(map_s).read_text(encoding="utf-8")) if Path(map_s).is_file() else {}
        conn = sqlite3.connect(f"file:{Path(db_s).resolve()}?mode=ro", uri=True)
        conn.row_factory = sqlite3.Row
        try:
            for spec in conn.execute("SELECT * FROM specimen ORDER BY image_stem;").fetchall():
                sid = int(spec["specimen_id"])
                stem = str(spec["image_stem"])
                smeta = smap.get(stem, {})
                cat = str(smeta.get("catalogNumber") or stem).strip()
                if cat in seen_cats:
                    continue
                seen_cats.add(cat)
                img_bgr = _load_work_img(spec, smeta)
                if img_bgr is None:
                    continue
                th = hashlib.md5(cv2.resize(img_bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()
                if th in seen_hashes:
                    continue
                seen_hashes.add(th)
                h, w = img_bgr.shape[:2]
                ws = float(spec["work_scale"] or 1.0)
                species = sp_by_cat.get(cat) or str(smeta.get("taxon") or "Packera sp.")

                sm_row = conn.execute("SELECT mask_path FROM specimen_mask WHERE specimen_id = ?;", (sid,)).fetchone()
                spec_mask = np.zeros((h, w), dtype=np.uint8)
                if sm_row and sm_row["mask_path"] and Path(str(sm_row["mask_path"])).is_file():
                    raw_sm = cv2.imread(str(sm_row["mask_path"]), cv2.IMREAD_GRAYSCALE)
                    if raw_sm is not None and raw_sm.size > 0:
                        if raw_sm.shape != (h, w):
                            raw_sm = cv2.resize(raw_sm, (w, h), interpolation=cv2.INTER_NEAREST)
                        spec_mask = ((raw_sm > 0).astype(np.uint8)) * 255

                arch_boxes = [
                    (float(r["x1"]), float(r["y1"]), float(r["x2"]), float(r["y2"]))
                    for r in conn.execute("SELECT cls_name, x1, y1, x2, y2 FROM archival_detection WHERE specimen_id = ? AND suppressed = 0;", (sid,)).fetchall()
                    if str(r["cls_name"]) in _ARCHIVAL_EXCLUDE
                ]
                base_dets = []
                for d in conn.execute("SELECT detection_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE specimen_id = ? AND suppressed = 0 ORDER BY detection_id;", (sid,)).fetchall():
                    cid = _NAME_TO_CID.get(str(d["cls_name"]), -1)
                    if cid >= 0:
                        base_dets.append({
                            "detection_id": int(d["detection_id"]), "cid": cid, "cls_name": str(d["cls_name"]),
                            "conf": round(float(d["conf"] or 0.0), 4),
                            "box": [round(float(d["x1"]), 2), round(float(d["y1"]), 2), round(float(d["x2"]), 2), round(float(d["y2"]), 2)],
                        })
                if not base_dets:
                    continue

                sheets_out[cat] = {
                    "catalogNumber": cat, "species": species, "stem": stem,
                    "work_path": str(spec["working_path"] or smeta.get("image_path") or ""),
                    "orig_path": str(spec["original_path"] or smeta.get("image_path") or ""),
                    "width": w, "height": h, "base_dets": base_dets,
                }

                existing_roots = [d["box"] for d in base_dets if d["cid"] == 7]
                existing_repro = [d["box"] for d in base_dets if d["cid"] in _REPRO_CIDS]
                existing_lw = [d for d in base_dets if d["cid"] == 0]
                leaf_ys = [0.5 * (d["box"][1] + d["box"][3]) for d in existing_lw]
                med_leaf_y = float(np.median(leaf_ys)) if leaf_ys else (0.55 * h)

                # 1. Archival / zero-tissue FP-DROP candidates
                for d in base_dets:
                    if d["cid"] not in (0, 2, 3, 4, 5, 6, 7):
                        continue
                    sm_ov = _mask_overlap_frac(d["box"], spec_mask)
                    arch_ov = max((_overlap_frac_of_a(d["box"], ab) for ab in arch_boxes), default=0.0)
                    if sm_ov < 0.06 and arch_ov >= 0.45:
                        proposals.append({
                            "proposal_key": f"{cat}__fpdrop__{d['detection_id']}",
                            "kind": "fp_drop", "catalogNumber": cat, "species": species,
                            "detection_id": d["detection_id"], "cid": d["cid"], "cls_name": d["cls_name"],
                            "box": d["box"], "score": round(arch_ov - sm_ov, 4),
                            "meta": {"sm_ov": round(sm_ov, 3), "arch_ov": round(arch_ov, 3), "orig_conf": d["conf"]},
                        })

                # 2. 4x TTA mining for missed Roots (7) and missed Capitula (2..6)
                tta_cands = _run_4x_tta_det(det_model, img_bgr, conf_low=0.06)
                for idx_t, tc in enumerate(tta_cands):
                    cid_t, box_t = tc["cid"], tc["box"]
                    arch_ov = max((_overlap_frac_of_a(box_t, ab) for ab in arch_boxes), default=0.0)
                    if arch_ov >= 0.35:
                        continue
                    sm_ov = _mask_overlap_frac(box_t, spec_mask)
                    if cid_t == 7:
                        if any(_iou(box_t, eb) >= 0.15 for eb in existing_roots):
                            continue
                        if sm_ov < 0.12:
                            continue
                        cy_frac = 0.5 * (box_t[1] + box_t[3]) / max(float(h), 1.0)
                        if cy_frac < 0.35:
                            continue
                        sc = tc["n_views"] * 1.2 + tc["max_conf"] * 4.0 + (0.6 if not existing_roots else 0.0)
                        proposals.append({
                            "proposal_key": f"{cat}__rootadd__{idx_t}",
                            "kind": "root_add", "catalogNumber": cat, "species": species,
                            "cid": 7, "cls_name": "Roots", "box": box_t, "score": round(sc, 4),
                            "meta": {"n_views": tc["n_views"], "max_conf": tc["max_conf"], "sm_ov": round(sm_ov, 3), "sheet_had_roots": bool(existing_roots)},
                        })
                    elif cid_t in _REPRO_CIDS:
                        if any(_iou(box_t, eb) >= 0.22 for eb in existing_repro):
                            continue
                        if any(_overlap_frac_of_a(box_t, eb) >= 0.70 for eb in existing_repro if cid_t in (3, 5)):
                            continue
                        x1i, y1i = max(0, int(box_t[0])), max(0, int(box_t[1]))
                        x2i, y2i = min(w, int(box_t[2])), min(h, int(box_t[3]))
                        crop_rgb = cv2.cvtColor(img_bgr[y1i:y2i, x1i:x2i], cv2.COLOR_BGR2RGB)
                        pheno = classify_single_capitulum(crop_rgb, class_id=cid_t) if crop_rgb.size > 0 else {}
                        h_state = str(pheno.get("head_state") or "unknown")
                        # Require plant tissue or pappus/yellow floret signal
                        if sm_ov < 0.08 and h_state not in ("anthesis", "fruit"):
                            continue
                        # Refine single fruiting pappus heads when classifier confirms fruit with high pappus ratio
                        final_cid = cid_t
                        if cid_t == 4 and h_state == "fruit" and float(pheno.get("pappus_ratio") or 0.0) >= 0.28:
                            final_cid = 2
                        sc = tc["n_views"] * 1.1 + tc["max_conf"] * 4.0 + (0.5 if h_state in ("anthesis", "fruit") else 0.0) + (0.4 if final_cid in (2, 3, 6) else 0.0)
                        proposals.append({
                            "proposal_key": f"{cat}__capadd__{idx_t}",
                            "kind": "cap_add", "catalogNumber": cat, "species": species,
                            "cid": int(final_cid), "cls_name": LM3_PLANT_CLASSES[final_cid],
                            "box": box_t, "score": round(sc, 4),
                            "meta": {"n_views": tc["n_views"], "max_conf": tc["max_conf"], "sm_ov": round(sm_ov, 3), "head_state": h_state},
                        })

                # 3. Round 2 leaf_segmenter padded-crop expansion for clipped basal Leaf_WHOLE boxes
                basal_nat = basal_by_cat.get(cat, [])
                lw_boxes_all = [tuple(d["box"]) for d in existing_lw]
                for d in existing_lw:
                    bx1, by1, bx2, by2 = d["box"]
                    is_bas = (0.5 * (by1 + by2) >= med_leaf_y) or any(
                        _iou((bx1 / ws, by1 / ws, bx2 / ws, by2 / ws), bn) >= 0.45 for bn in basal_nat
                    )
                    if not is_bas:
                        continue
                    exp = _propose_lyrate_box_expansion(
                        seg_model, img_bgr, spec_mask, (bx1, by1, bx2, by2),
                        [ob for ob in lw_boxes_all if ob != (bx1, by1, bx2, by2)], arch_boxes,
                    )
                    if exp is not None:
                        sc = 5.0 - abs(exp["area_gain_frac"] - 0.50) * 2.5 + (0.8 if exp["has_petiole"] else 0.0)
                        proposals.append({
                            "proposal_key": f"{cat}__lwexp__{d['detection_id']}",
                            "kind": "lw_expand", "catalogNumber": cat, "species": species,
                            "detection_id": d["detection_id"], "cid": 0, "cls_name": "Leaf_WHOLE",
                            "orig_box": d["box"], "box": exp["new_box"], "score": round(sc, 4),
                            "meta": exp,
                        })
        finally:
            conn.close()
        print(f"[Mine] Scanned shard {Path(db_s).name}: total sheets={len(sheets_out)}, raw proposals={len(proposals)}")

    by_kind = defaultdict(int)
    for p in proposals:
        by_kind[p["kind"]] += 1
    out_obj = {"n_sheets": len(sheets_out), "counts_by_kind": dict(by_kind), "sheets": sheets_out, "proposals": proposals}
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"[Done] Saved {len(proposals)} raw proposals across {len(sheets_out)} sheets -> {args.out_json}")
    print(f"[Kinds] {json.dumps(dict(by_kind))}")


if __name__ == "__main__":
    main()
