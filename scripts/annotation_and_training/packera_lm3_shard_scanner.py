#!/usr/bin/env python3
"""
Read-only native LeafMachine3 SQLite shard scanner and Packera candidate extractor
consumed by `build_packera_lm3_finetune_dataset.py`.
"""

from __future__ import annotations

import hashlib
import math
import sqlite3
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cv2
import numpy as np

from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import (
    LM3_PLANT_CLASSES,
    parse_poly_json,
    rasterize_polygons,
    recover_lyrate_lower_lobes,
)

_PLANT_CLS_TO_ID: Dict[str, int] = {nm: i for i, nm in enumerate(LM3_PLANT_CLASSES)}


def _bbox_iou(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float]) -> float:
    ix1, iy1 = max(a[0], b[0]), max(a[1], b[1])
    ix2, iy2 = min(a[2], b[2]), min(a[3], b[3])
    inter = max(0.0, ix2 - ix1) * max(0.0, iy2 - iy1)
    if inter <= 0.0:
        return 0.0
    aa = max(0.0, a[2] - a[0]) * max(0.0, a[3] - a[1])
    ba = max(0.0, b[2] - b[0]) * max(0.0, b[3] - b[1])
    return inter / max(aa + ba - inter, 1e-6)


def load_plantmatics_meta(db_path: Path) -> Tuple[Dict[str, str], Dict[str, List[Dict[str, Any]]]]:
    """Read species_standardized and extracted_leaves leaf_zone boxes read-only from plantmatics.sqlite."""
    sp_by_cat: Dict[str, str] = {}
    leaves_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    conn = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        for r in conn.execute("SELECT catalogNumber, species_standardized FROM vouchers;").fetchall():
            sp_by_cat[str(r["catalogNumber"]).strip()] = str(r["species_standardized"] or "")
        for r in conn.execute(
            "SELECT catalogNumber, bbox_x1, bbox_y1, bbox_x2, bbox_y2, leaf_zone, "
            "dist_from_crown_norm, efa_qc_pass FROM extracted_leaves;"
        ).fetchall():
            if r["bbox_x1"] is None or r["bbox_y1"] is None or r["bbox_x2"] is None or r["bbox_y2"] is None:
                continue
            leaves_by_cat[str(r["catalogNumber"]).strip()].append({
                "bbox": (float(r["bbox_x1"]), float(r["bbox_y1"]), float(r["bbox_x2"]), float(r["bbox_y2"])),
                "leaf_zone": str(r["leaf_zone"] or "").strip().lower(),
                "dist_cr": float(r["dist_from_crown_norm"]) if r["dist_from_crown_norm"] is not None else None,
                "efa_qc_pass": int(r["efa_qc_pass"] or 0),
            })
    finally:
        conn.close()
    return sp_by_cat, leaves_by_cat


def _load_working_image(spec_row: sqlite3.Row, stem_meta: Dict[str, str]) -> Optional[np.ndarray]:
    """Load sheet image resized to exact working-frame (width, height)."""
    w, h = int(spec_row["width"] or 0), int(spec_row["height"] or 0)
    if w <= 0 or h <= 0:
        return None
    for cand in (spec_row["working_path"], spec_row["original_path"], stem_meta.get("image_path")):
        if not cand:
            continue
        p = Path(str(cand))
        if p.is_file():
            img = cv2.imread(str(p), cv2.IMREAD_COLOR)
            if img is not None and img.size > 0:
                if img.shape[1] != w or img.shape[0] != h:
                    img = cv2.resize(img, (w, h), interpolation=cv2.INTER_AREA)
                return img
    return None


def _match_leaf_zone(
    det_box_work: Tuple[float, float, float, float],
    ws: float,
    pm_leaves: Sequence[Dict[str, Any]],
) -> Tuple[str, Optional[float]]:
    """Match working-frame detection box to plantmatics extracted_leaves leaf_zone via unscaled IoU."""
    inv_ws = 1.0 / max(ws, 1e-6)
    det_orig = (det_box_work[0] * inv_ws, det_box_work[1] * inv_ws, det_box_work[2] * inv_ws, det_box_work[3] * inv_ws)
    best_iou, best_zone, best_dc = 0.0, "", None
    for rec in pm_leaves:
        iou = _bbox_iou(det_orig, rec["bbox"])
        if iou > best_iou:
            best_iou, best_zone, best_dc = iou, rec["leaf_zone"], rec["dist_cr"]
    return (best_zone, best_dc) if best_iou >= 0.35 else ("", None)


def _build_tight_crop_record(
    sample_key: str,
    cat: str,
    species: str,
    did: int,
    cat_type: str,
    win_bgr: np.ndarray,
    wx1: int,
    wy1: int,
    bx1: float,
    by1: float,
    bx2: float,
    by2: float,
    final_leaf_w: np.ndarray,
    final_pet_w: Optional[np.ndarray],
    win_hole: Optional[np.ndarray],
    final_kps_w: Dict[str, Tuple[float, float, float]],
    orig_leaf_w: np.ndarray,
    added_frac: float,
    old_pet: float,
    new_pet: float,
    score: float,
) -> Optional[Dict[str, Any]]:
    """Crop tightly around final Leaf + Petiole + visible keypoints and build QA/export record."""
    wh, ww = win_bgr.shape[:2]
    u_m = (final_leaf_w > 0) | ((final_pet_w > 0) if final_pet_w is not None else False)
    uy, ux = np.where(u_m)
    if uy.size < 100:
        return None
    x_min_w = min(float(ux.min()), bx1 - wx1)
    y_min_w = min(float(uy.min()), by1 - wy1)
    x_max_w = max(float(ux.max()), bx2 - wx1)
    y_max_w = max(float(uy.max()), by2 - wy1)
    for kp_v in final_kps_w.values():
        if kp_v[2] >= 0.20:
            x_min_w, x_max_w = min(x_min_w, kp_v[0]), max(x_max_w, kp_v[0])
            y_min_w, y_max_w = min(y_min_w, kp_v[1]), max(y_max_w, kp_v[1])
    pad_c = int(round(max(6.0, 0.04 * max(x_max_w - x_min_w, y_max_w - y_min_w))))
    cx1 = max(0, int(math.floor(x_min_w)) - pad_c)
    cy1 = max(0, int(math.floor(y_min_w)) - pad_c)
    cx2 = min(ww, int(math.ceil(x_max_w)) + pad_c)
    cy2 = min(wh, int(math.ceil(y_max_w)) + pad_c)
    if (cx2 - cx1) < 28 or (cy2 - cy1) < 28:
        return None
    kps_c = {kn: ((kx - cx1, ky - cy1, kc) if kc >= 0.20 else (0.0, 0.0, 0.0)) for kn, (kx, ky, kc) in final_kps_w.items()}
    hole_c = (win_hole[cy1:cy2, cx1:cx2] & final_leaf_w[cy1:cy2, cx1:cx2]) if win_hole is not None else None
    return {
        "sample_key": sample_key,
        "catalogNumber": cat,
        "species": species,
        "detection_id": did,
        "category": cat_type,
        "score": float(score),
        "added_area_frac": float(added_frac),
        "old_pet_px": float(old_pet),
        "new_pet_px": float(new_pet),
        "orig_det_box": (bx1, by1, bx2, by2),
        "new_det_box": (float(wx1 + cx1), float(wy1 + cy1), float(wx1 + cx2), float(wy1 + cy2)),
        "crop_bgr": win_bgr[cy1:cy2, cx1:cx2].copy(),
        "leaf_mask": final_leaf_w[cy1:cy2, cx1:cx2].copy(),
        "leaf_mask_orig": orig_leaf_w[cy1:cy2, cx1:cx2].copy(),
        "pet_mask": final_pet_w[cy1:cy2, cx1:cx2].copy() if final_pet_w is not None else None,
        "hole_mask": hole_c.copy() if (hole_c is not None and int(np.count_nonzero(hole_c)) >= 20) else None,
        "kps_local": kps_c,
    }


def extract_sheet_candidates(
    lm3_db: Path,
    stem_map: Dict[str, Dict[str, str]],
    sp_by_cat: Dict[str, str],
    leaves_by_cat: Dict[str, List[Dict[str, Any]]],
    seen_catalogs: Set[str],
    excluded_keys: Set[str],
    seen_img_hashes: Optional[Set[str]] = None,
) -> Tuple[List[Dict[str, Any]], Dict[str, Dict[str, Any]]]:
    """Scan one native LM3 SQLite shard and build candidate leaf annotations + sheet detection maps."""
    candidates: List[Dict[str, Any]] = []
    sheet_records: Dict[str, Dict[str, Any]] = {}
    if seen_img_hashes is None:
        seen_img_hashes = set()
    conn = sqlite3.connect(f"file:{lm3_db.resolve()}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        for spec in conn.execute("SELECT * FROM specimen ORDER BY image_stem;").fetchall():
            sid = int(spec["specimen_id"])
            stem = str(spec["image_stem"])
            smeta = stem_map.get(stem, {})
            cat = str(smeta.get("catalogNumber") or stem).strip()
            if cat in seen_catalogs:
                continue
            seen_catalogs.add(cat)
            species = sp_by_cat.get(cat) or str(smeta.get("taxon") or "Packera sp.")
            w, h = int(spec["width"] or 0), int(spec["height"] or 0)
            ws = float(spec["work_scale"] or 1.0)
            sheet_bgr = _load_working_image(spec, smeta)
            if sheet_bgr is None:
                continue
            thumb_h = hashlib.md5(cv2.resize(sheet_bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()
            if thumb_h in seen_img_hashes:
                continue
            seen_img_hashes.add(thumb_h)

            sm_row = conn.execute("SELECT mask_path FROM specimen_mask WHERE specimen_id = ?;", (sid,)).fetchone()
            spec_mask = np.zeros((h, w), dtype=np.uint8)
            if sm_row is not None and sm_row["mask_path"] and Path(str(sm_row["mask_path"])).is_file():
                raw_sm = cv2.imread(str(sm_row["mask_path"]), cv2.IMREAD_GRAYSCALE)
                if raw_sm is not None and raw_sm.size > 0:
                    if raw_sm.shape != (h, w):
                        raw_sm = cv2.resize(raw_sm, (w, h), interpolation=cv2.INTER_NEAREST)
                    spec_mask = ((raw_sm > 0).astype(np.uint8)) * 255

            dets = conn.execute(
                "SELECT detection_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection "
                "WHERE specimen_id = ? AND suppressed = 0 ORDER BY detection_id;",
                (sid,),
            ).fetchall()
            if not dets:
                continue

            segs_by_det: Dict[int, List[sqlite3.Row]] = defaultdict(list)
            for sr in conn.execute("SELECT * FROM leaf_segmentation WHERE specimen_id = ?;", (sid,)).fetchall():
                segs_by_det[int(sr["detection_id"])].append(sr)
            kps_by_det: Dict[int, Dict[str, Tuple[float, float, float]]] = defaultdict(dict)
            for kr in conn.execute("SELECT detection_id, kpt_name, x, y, conf FROM leaf_landmark WHERE specimen_id = ? AND instance_index = 0;", (sid,)).fetchall():
                if kr["x"] is not None and kr["y"] is not None:
                    kps_by_det[int(kr["detection_id"])][str(kr["kpt_name"])] = (float(kr["x"]), float(kr["y"]), float(kr["conf"] or 0.0))
            bsym_by_det = {int(r["detection_id"]): r for r in conn.execute("SELECT * FROM bilateral_symmetry WHERE specimen_id = ?;", (sid,)).fetchall()}
            pet_by_det = {int(r["detection_id"]): r for r in conn.execute("SELECT * FROM leaf_petiole WHERE specimen_id = ?;", (sid,)).fetchall()}

            all_leaf_polys_by_det: Dict[int, List[np.ndarray]] = {}
            other_nonleaf_boxes: List[Tuple[int, int, int, int]] = []
            det_box_map: Dict[int, Tuple[int, float, float, float, float]] = {}
            for d in dets:
                did, cname = int(d["detection_id"]), str(d["cls_name"])
                cid = _PLANT_CLS_TO_ID.get(cname, -1)
                if cid >= 0:
                    det_box_map[did] = (cid, float(d["x1"]), float(d["y1"]), float(d["x2"]), float(d["y2"]))
                if cname in ("Flower_ONE", "Flower_MANY", "Bud", "Roots", "Wood"):
                    other_nonleaf_boxes.append((int(d["x1"]), int(d["y1"]), int(d["x2"]), int(d["y2"])))
                lps = [p for p in (parse_poly_json(sr["mask_data"]) for sr in segs_by_det.get(did, []) if str(sr["cls_name"]) == "Leaf") if p is not None]
                if lps:
                    all_leaf_polys_by_det[did] = lps

            sheet_records[cat] = {
                "catalogNumber": cat, "species": species, "stem": stem,
                "sheet_bgr": sheet_bgr, "det_boxes": det_box_map, "expanded_overrides": {},
            }

            pm_leaves = leaves_by_cat.get(cat, [])
            for d in dets:
                if str(d["cls_name"]) != "Leaf_WHOLE":
                    continue
                did = int(d["detection_id"])
                sample_key = f"{cat}__det{did}"
                if sample_key in excluded_keys:
                    continue
                segs = segs_by_det.get(did, [])
                leaf_polys = [p for p in (parse_poly_json(sr["mask_data"]) for sr in segs if str(sr["cls_name"]) == "Leaf") if p is not None]
                pet_polys = [p for p in (parse_poly_json(sr["mask_data"]) for sr in segs if str(sr["cls_name"]) == "Petiole") if p is not None]
                hole_polys = [p for p in (parse_poly_json(sr["mask_data"]) for sr in segs if str(sr["cls_name"]) == "Hole") if p is not None]
                kps_sheet = kps_by_det.get(did, {})
                if not leaf_polys or len(kps_sheet) < 12:
                    continue
                lt, lb = kps_sheet.get("lamina_tip"), kps_sheet.get("lamina_base")
                if lt is None or lb is None or lt[2] < 0.35 or lb[2] < 0.35:
                    continue
                bsym = bsym_by_det.get(did)
                if bsym is not None and int(bsym["truncated"] or 0) == 1:
                    continue

                bx1, by1, bx2, by2 = float(d["x1"]), float(d["y1"]), float(d["x2"]), float(d["y2"])
                blade_len = math.hypot(lt[0] - lb[0], lt[1] - lb[1])
                if (bx2 - bx1) < 30.0 or (by2 - by1) < 30.0 or blade_len < 28.0:
                    continue
                zone, dist_cr = _match_leaf_zone((bx1, by1, bx2, by2), ws, pm_leaves)

                xs_ref = [bx1, bx2] + [kp[0] for kp in kps_sheet.values() if kp[2] >= 0.20]
                ys_ref = [by1, by2] + [kp[1] for kp in kps_sheet.values() if kp[2] >= 0.20]
                pad_s = int(round(max(24.0, 0.38 * blade_len)))
                wx1, wy1 = max(0, int(math.floor(min(xs_ref))) - pad_s), max(0, int(math.floor(min(ys_ref))) - pad_s)
                wx2, wy2 = min(w, int(math.ceil(max(xs_ref))) + pad_s), min(h, int(math.ceil(max(ys_ref))) + pad_s)
                wh, ww = wy2 - wy1, wx2 - wx1
                if ww < 32 or wh < 32:
                    continue

                win_bgr, win_sm = sheet_bgr[wy1:wy2, wx1:wx2], spec_mask[wy1:wy2, wx1:wx2]
                win_leaf = rasterize_polygons(leaf_polys, (wh, ww), ox=wx1, oy=wy1)
                win_pet = rasterize_polygons(pet_polys, (wh, ww), ox=wx1, oy=wy1) if pet_polys else None
                win_hole = rasterize_polygons(hole_polys, (wh, ww), ox=wx1, oy=wy1) if hole_polys else None

                other_m = np.zeros((wh, ww), dtype=np.uint8)
                for odid, opolys in all_leaf_polys_by_det.items():
                    if odid != did:
                        other_m |= rasterize_polygons(opolys, (wh, ww), ox=wx1, oy=wy1)
                for ox1, oy1, ox2, oy2 in other_nonleaf_boxes:
                    rx1, ry1, rx2, ry2 = max(0, ox1 - wx1), max(0, oy1 - wy1), min(ww, ox2 - wx1), min(wh, oy2 - wy1)
                    if rx2 > rx1 and ry2 > ry1:
                        other_m[ry1:ry2, rx1:rx2] = 255

                kps_win = {kn: (kx - wx1, ky - wy1, kc) for kn, (kx, ky, kc) in kps_sheet.items()}
                has_pet_poly = win_pet is not None and int(np.count_nonzero(win_pet)) >= 30
                pet_row = pet_by_det.get(did)
                pet_len_nat = float(pet_row["length_px"]) if (pet_row is not None and pet_row["length_px"] is not None) else 0.0
                dice_v = float(bsym["dice"]) if (bsym is not None and bsym["dice"] is not None) else 0.75
                sol_v = float(bsym["solidity"]) if (bsym is not None and bsym["solidity"] is not None) else 0.85
                gates_v = int(bsym["gates_pass"]) if (bsym is not None and bsym["gates_pass"] is not None) else 1

                rec_out = None
                if zone != "cauline" and (zone == "basal" or (0.5 * (by1 + by2) / h) >= 0.42):
                    rec_out = recover_lyrate_lower_lobes(win_bgr, win_sm, win_leaf, win_pet, other_m, kps_win)

                cand: Optional[Dict[str, Any]] = None
                if rec_out is not None:
                    af = rec_out["added_area_frac"]
                    sc = 10.0 - abs(af - 0.35) * 4.0 + min(rec_out["n_lobes"], 4) * 0.4 + (0.8 if zone == "basal" else 0.0)
                    cand = _build_tight_crop_record(
                        sample_key, cat, species, did, "lyrate_recovered", win_bgr, wx1, wy1, bx1, by1, bx2, by2,
                        rec_out["leaf_mask_new"], rec_out["pet_mask_new"], win_hole, rec_out["kps_new"],
                        win_leaf, af, rec_out["old_petiole_px"], rec_out["new_petiole_px"], sc,
                    )
                elif zone == "cauline" and (dist_cr is None or dist_cr >= 0.22) and (not has_pet_poly or pet_len_nat < 0.14 * blade_len) and dice_v >= 0.50 and int(np.count_nonzero(win_leaf)) >= 180:
                    kps_neg = dict(kps_win)
                    for i_p in range(5):
                        kps_neg[f"petiole_{i_p}"] = (0.0, 0.0, 0.0)
                    kps_neg["petiole_tip"] = (0.0, 0.0, 0.0)
                    cand = _build_tight_crop_record(
                        sample_key, cat, species, did, "cauline_sessile_neg", win_bgr, wx1, wy1, bx1, by1, bx2, by2,
                        win_leaf, None, win_hole, kps_neg, win_leaf, 0.0, pet_len_nat, 0.0, dice_v + (dist_cr or 0.3),
                    )
                elif zone == "basal" and has_pet_poly and gates_v == 1 and dice_v >= 0.65 and (0.30 <= sol_v < 0.76) and (0.20 * blade_len <= pet_len_nat <= 3.5 * blade_len):
                    cand = _build_tight_crop_record(
                        sample_key, cat, species, did, "lyrate_clean", win_bgr, wx1, wy1, bx1, by1, bx2, by2,
                        win_leaf, win_pet, win_hole, kps_win, win_leaf, 0.0, pet_len_nat, pet_len_nat, (1.0 - sol_v) * 2.0 + dice_v,
                    )
                elif zone == "basal" and has_pet_poly and gates_v == 1 and dice_v >= 0.80 and sol_v >= 0.76 and (0.25 * blade_len <= pet_len_nat <= 3.2 * blade_len):
                    cand = _build_tight_crop_record(
                        sample_key, cat, species, did, "basal_replay", win_bgr, wx1, wy1, bx1, by1, bx2, by2,
                        win_leaf, win_pet, win_hole, kps_win, win_leaf, 0.0, pet_len_nat, pet_len_nat, dice_v + 0.5 * sol_v,
                    )
                if cand is not None:
                    candidates.append(cand)
    finally:
        conn.close()
    return candidates, sheet_records

