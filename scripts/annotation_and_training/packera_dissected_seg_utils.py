#!/usr/bin/env python3
"""
Geometry and 2-pass anchored Round 2 `leaf_segmenter` helpers shared by
`packera_dissected_det_miner.py` for expanding clipped terminal lobes, verifying
nested lobe deletions, and promoting intact bipinnatisect fronds.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from leafmachine3.inference.leaf_segmenter import build_instances
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES
from scripts.annotation_and_training.packera_plant_det_miner import (
    _REPRO_CIDS,
    _iou,
    _mask_overlap_frac,
    _overlap_frac_of_a,
)


def _poly_stats(poly: np.ndarray) -> Tuple[float, float, float, float]:
    """Return (area, solidity, peri_to_hull_peri, hull_area) for a 2D polygon."""
    pts = np.asarray(poly, dtype=np.float32).reshape(-1, 1, 2)
    if len(pts) < 3:
        return 0.0, 1.0, 1.0, 0.0
    area = float(cv2.contourArea(pts))
    peri = float(cv2.arcLength(pts, True))
    hull = cv2.convexHull(pts)
    h_area = float(cv2.contourArea(hull))
    h_peri = float(cv2.arcLength(hull, True))
    sol = area / max(h_area, 1.0)
    pth = peri / max(h_peri, 1.0)
    return area, sol, pth, h_area


def _count_non_sheet_border_touches(
    poly_crop: np.ndarray,
    crop_w: int,
    crop_h: int,
    wx1: int,
    wy1: int,
    wx2: int,
    wy2: int,
    sheet_w: int,
    sheet_h: int,
    margin_px: float = 6.0,
) -> Tuple[int, float]:
    """Count non-sheet crop borders touched by polygon and return (n_edges, max_span_px)."""
    xs = poly_crop[:, 0]
    ys = poly_crop[:, 1]
    touches = 0
    max_span = 0.0
    checks = [
        (wx1 > 4, xs <= margin_px, ys),
        (wx2 < sheet_w - 4, xs >= (crop_w - 1 - margin_px), ys),
        (wy1 > 4, ys <= margin_px, xs),
        (wy2 < sheet_h - 4, ys >= (crop_h - 1 - margin_px), xs),
    ]
    for is_internal, hit_mask, ortho in checks:
        if is_internal and bool(np.any(hit_mask)):
            touches += 1
            vals = ortho[hit_mask]
            span = float(vals.max() - vals.min()) if len(vals) >= 2 else 1.0
            max_span = max(max_span, span)
    return touches, max_span


def _run_seg_on_window(
    seg_model: ultra_rep.YOLO,
    sheet_bgr: np.ndarray,
    wx1: int,
    wy1: int,
    wx2: int,
    wy2: int,
    seed_box: Sequence[float],
    conf: float = 0.32,
) -> Optional[Dict[str, Any]]:
    """Run Round 2 leaf_segmenter on window and return the single leaf anchored on seed_box."""
    crop = sheet_bgr[wy1:wy2, wx1:wx2]
    if crop.size == 0 or crop.shape[0] < 40 or crop.shape[1] < 40:
        return None
    res = seg_model.predict(crop, imgsz=1024, conf=conf, retina_masks=True, verbose=False)
    if not res or res[0].masks is None or len(res[0].boxes) == 0:
        return None
    r0 = res[0]
    insts = build_instances(r0.masks.data, r0.boxes.cls, r0.boxes.conf, r0.names, crop.shape[:2], min_area_px=64)
    leaves = [i for i in insts if i.cls_name.lower() == "leaf" and len(i.polygon) >= 3]
    pets = [i for i in insts if i.cls_name.lower() == "petiole" and len(i.polygon) >= 3]
    if not leaves:
        return None

    ch, cw = crop.shape[:2]
    sx1, sy1 = max(0, int(round(seed_box[0] - wx1))), max(0, int(round(seed_box[1] - wy1)))
    sx2, sy2 = min(cw, int(round(seed_box[2] - wx1))), min(ch, int(round(seed_box[3] - wy1)))
    if sx2 <= sx1 or sy2 <= sy1:
        return None

    best_leaf = None
    best_score = 0.0
    for inst in leaves:
        pts = inst.polygon
        ix1, iy1 = float(pts[:, 0].min()) + wx1, float(pts[:, 1].min()) + wy1
        ix2, iy2 = float(pts[:, 0].max()) + wx1, float(pts[:, 1].max()) + wy1
        b_ov = _overlap_frac_of_a(seed_box, (ix1, iy1, ix2, iy2))
        if b_ov < 0.38:
            continue
        m_seed = np.zeros((ch, cw), dtype=np.uint8)
        cv2.fillPoly(m_seed, [pts.astype(np.int32)], 255)
        px_cov = float(np.count_nonzero(m_seed[sy1:sy2, sx1:sx2])) / float(max(1, (sx2 - sx1) * (sy2 - sy1)))
        sc = b_ov * 0.65 + min(1.0, px_cov * 2.5) * 0.35
        if px_cov >= 0.06 and sc > best_score:
            best_score = sc
            best_leaf = (inst, m_seed, (ix1, iy1, ix2, iy2), b_ov)
    if best_leaf is None:
        return None

    leaf_inst, leaf_mask, leaf_box, b_ov = best_leaf
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (21, 21))
    leaf_dil = cv2.dilate(leaf_mask, kernel)
    touching_pets: List[np.ndarray] = []
    union_mask = leaf_mask.copy()
    for p_inst in pets:
        pm = np.zeros((ch, cw), dtype=np.uint8)
        cv2.fillPoly(pm, [p_inst.polygon.astype(np.int32)], 255)
        if np.any(cv2.bitwise_and(leaf_dil, pm)):
            touching_pets.append(p_inst.polygon)
            union_mask = cv2.bitwise_or(union_mask, pm)

    ys, xs = np.nonzero(union_mask)
    if len(xs) < 40:
        return None
    ux1, uy1 = float(xs.min()) + wx1, float(ys.min()) + wy1
    ux2, uy2 = float(xs.max()) + wx1, float(ys.max()) + wy1
    area, sol, pth, _ = _poly_stats(leaf_inst.polygon)
    return {
        "leaf_poly_crop": leaf_inst.polygon,
        "leaf_poly_sheet": leaf_inst.polygon + np.array([[wx1, wy1]], dtype=np.float32),
        "pet_polys_sheet": [pp + np.array([[wx1, wy1]], dtype=np.float32) for pp in touching_pets],
        "union_mask_crop": union_mask,
        "wx1": wx1, "wy1": wy1, "wx2": wx2, "wy2": wy2,
        "leaf_box": leaf_box,
        "union_box": (ux1, uy1, ux2, uy2),
        "seed_ov": b_ov,
        "conf": float(leaf_inst.conf),
        "area_px": area,
        "solidity": sol,
        "peri_to_hull": pth,
        "has_petiole": bool(touching_pets),
    }


def _anchored_two_pass_leaf_seg(
    seg_model: ultra_rep.YOLO,
    sheet_bgr: np.ndarray,
    spec_mask: np.ndarray,
    seed_box: Sequence[float],
    base_dets: Sequence[Dict[str, Any]],
    arch_boxes: Sequence[Tuple[float, float, float, float]],
    *,
    seed_did: Optional[int],
    pad_frac: float = 1.15,
    max_edge_touches: int = 0,
    max_single_touch_span: float = 18.0,
    min_peri_to_hull: float = 1.38,
    max_solidity: float = 0.72,
    min_conf: float = 0.38,
    max_sheet_area_frac: float = 0.16,
) -> Optional[Dict[str, Any]]:
    """Run 2-pass re-centered leaf_segmenter with strict anti-truncation & anti-merge guards."""
    h, w = sheet_bgr.shape[:2]
    bx1, by1, bx2, by2 = seed_box
    bw, bh = bx2 - bx1, by2 - by1
    if bw < 26.0 or bh < 26.0:
        return None
    pad1 = min(int(round(pad_frac * max(bw, bh))), int(0.30 * min(w, h)))
    wx1, wy1 = max(0, int(math.floor(bx1)) - pad1), max(0, int(math.floor(by1)) - pad1)
    wx2, wy2 = min(w, int(math.ceil(bx2)) + pad1), min(h, int(math.ceil(by2)) + pad1)
    p1 = _run_seg_on_window(seg_model, sheet_bgr, wx1, wy1, wx2, wy2, seed_box, conf=0.32)
    if p1 is None:
        return None

    ch1, cw1 = wy2 - wy1, wx2 - wx1
    n_t1, _ = _count_non_sheet_border_touches(p1["leaf_poly_crop"], cw1, ch1, wx1, wy1, wx2, wy2, w, h)
    best = p1
    if n_t1 > 0:
        ux1, uy1, ux2, uy2 = p1["union_box"]
        uw, uh = ux2 - ux1, uy2 - uy1
        pad2 = min(max(70, int(round(0.60 * max(uw, uh)))), int(0.36 * min(w, h)))
        nx1, ny1 = max(0, int(math.floor(ux1)) - pad2), max(0, int(math.floor(uy1)) - pad2)
        nx2, ny2 = min(w, int(math.ceil(ux2)) + pad2), min(h, int(math.ceil(uy2)) + pad2)
        p2 = _run_seg_on_window(seg_model, sheet_bgr, nx1, ny1, nx2, ny2, seed_box, conf=0.32)
        if p2 is not None:
            best = p2

    ch, cw = best["wy2"] - best["wy1"], best["wx2"] - best["wx1"]
    n_touches, max_span = _count_non_sheet_border_touches(
        best["leaf_poly_crop"], cw, ch, best["wx1"], best["wy1"], best["wx2"], best["wy2"], w, h
    )
    if n_touches > max_edge_touches:
        return None
    if n_touches == 1 and max_span > max_single_touch_span:
        return None
    if best["conf"] < min_conf or best["solidity"] > max_solidity or best["peri_to_hull"] < min_peri_to_hull:
        return None

    ux1, uy1, ux2, uy2 = best["union_box"]
    nb = (max(0.0, ux1 - 4.0), max(0.0, uy1 - 4.0), min(float(w), ux2 + 4.0), min(float(h), uy2 + 4.0))
    nw, nh = nb[2] - nb[0], nb[3] - nb[1]
    sheet_area = max(1.0, float(w * h))
    if (nw * nh) / sheet_area > max_sheet_area_frac or max(nw, nh) > 0.48 * max(w, h):
        return None
    if _mask_overlap_frac(nb, spec_mask) < 0.10:
        return None

    if any(_overlap_frac_of_a(nb, ab) >= 0.22 for ab in arch_boxes):
        return None
    for d in base_dets:
        if d["cid"] == 7 and _overlap_frac_of_a(d["box"], nb) >= 0.30:
            return None
        if d["cid"] in _REPRO_CIDS and _overlap_frac_of_a(d["box"], nb) >= 0.45:
            return None

    um = best["union_mask_crop"]
    ox, oy = best["wx1"], best["wy1"]
    absorbed_dids: List[int] = []
    absorbed_lw_dids: List[int] = []
    for d in base_dets:
        did = int(d["detection_id"])
        if seed_did is not None and did == seed_did:
            continue
        if d["cid"] not in (0, 1):
            continue
        if _overlap_frac_of_a(d["box"], nb) < 0.62:
            continue
        if d["cid"] == 0:
            dx1, dy1 = max(0, int(round(d["box"][0] - ox))), max(0, int(round(d["box"][1] - oy)))
            dx2, dy2 = min(cw, int(round(d["box"][2] - ox))), min(ch, int(round(d["box"][3] - oy)))
            if dx2 <= dx1 or dy2 <= dy1:
                return None
            sub_u = um[dy1:dy2, dx1:dx2]
            sub_s = spec_mask[oy + dy1 : oy + dy2, ox + dx1 : ox + dx2]
            fg_s = int(np.count_nonzero(sub_s > 0))
            cov = float(np.count_nonzero((sub_u > 0) & (sub_s > 0))) / float(max(1, fg_s)) if fg_s >= 25 else float(np.count_nonzero(sub_u > 0)) / float(max(1, sub_u.size))
            if cov < 0.42:
                return None
            absorbed_lw_dids.append(did)
            absorbed_dids.append(did)
        else:
            absorbed_dids.append(did)

    poly_s = best["leaf_poly_sheet"]
    step = max(1, len(poly_s) // 48)
    poly_lite = [[round(float(p[0]), 1), round(float(p[1]), 1)] for p in poly_s[::step]]
    return {
        "new_box": [round(float(v), 2) for v in nb],
        "solidity": round(float(best["solidity"]), 4),
        "peri_to_hull": round(float(best["peri_to_hull"]), 4),
        "seg_conf": round(float(best["conf"]), 4),
        "has_petiole": bool(best["has_petiole"]),
        "n_edge_touches": int(n_touches),
        "absorbed_dids": sorted(set(absorbed_dids)),
        "absorbed_lw_dids": sorted(set(absorbed_lw_dids)),
        "poly_lite": poly_lite,
    }


def _dedup_proposals_by_box(props: List[Dict[str, Any]], iou_thr: float = 0.50) -> List[Dict[str, Any]]:
    """Keep highest-scoring proposal when multiple seeds resolve to the same whole leaf."""
    ordered = sorted(props, key=lambda r: (-float(r["score"]), r["proposal_key"]))
    kept: List[Dict[str, Any]] = []
    for p in ordered:
        dup = next((k for k in kept if _iou(p["box"], k["box"]) >= iou_thr), None)
        if dup is None:
            kept.append(p)
        else:
            extra_abs = set(dup.get("absorbed_dids", [])) | set(p.get("absorbed_dids", []))
            if p.get("detection_id") is not None and p["detection_id"] != dup.get("detection_id"):
                extra_abs.add(int(p["detection_id"]))
            dup["absorbed_dids"] = sorted(extra_abs)
    return kept


def _run_round2_base_dets(
    det_model: ultra_rep.YOLO,
    img_bgr: np.ndarray,
    spec_mask: np.ndarray,
    arch_boxes: Sequence[Tuple[float, float, float, float]],
    conf_base: float = 0.275,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Run Round 2 plant_detector once at conf=0.06 and split into base_dets (>=0.275) + low_lw."""
    h, w = img_bgr.shape[:2]
    res = det_model.predict(img_bgr, imgsz=1280, conf=0.06, iou=0.50, verbose=False)
    base_dets: List[Dict[str, Any]] = []
    low_lw: List[Dict[str, Any]] = []
    if not res or len(res[0].boxes) == 0:
        return base_dets, low_lw
    did = 1
    for xy, cf, cl in zip(res[0].boxes.xyxy, res[0].boxes.conf, res[0].boxes.cls):
        cid = int(cl)
        conf_v = float(cf)
        x1, y1 = max(0.0, float(xy[0])), max(0.0, float(xy[1]))
        x2, y2 = min(float(w), float(xy[2])), min(float(h), float(xy[3]))
        if (x2 - x1) < 10.0 or (y2 - y1) < 10.0:
            continue
        box = [round(x1, 2), round(y1, 2), round(x2, 2), round(y2, 2)]
        arch_ov = max((_overlap_frac_of_a(box, ab) for ab in arch_boxes), default=0.0)
        sm_ov = _mask_overlap_frac(box, spec_mask)
        if arch_ov >= 0.45 and sm_ov < 0.06:
            continue
        if conf_v >= conf_base:
            base_dets.append({
                "detection_id": did, "cid": cid, "cls_name": LM3_PLANT_CLASSES[cid],
                "conf": round(conf_v, 4), "box": box,
            })
            did += 1
        elif cid == 0 and sm_ov >= 0.12 and arch_ov < 0.25:
            low_lw.append({"cid": 0, "conf": round(conf_v, 4), "box": box})
    return base_dets, low_lw
