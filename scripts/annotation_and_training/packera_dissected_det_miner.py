#!/usr/bin/env python3
"""
Automated dissected-leaf proposal miner for Packera `plant_detector` (`yolo26x_det_1280`)
running inside `.venv_LM3` on CUDA. Targets highly lobed and bipinnatisect taxa
(Packera millefolia, P. glabella, P. tampicana, P. anonyma, P. plattensis) plus
clean Round 2 replay anchors across entire-leaved congeners.

Generates base labels directly from the installed Round 2 `plant_detector` ONNX at
`conf=0.275` (preserving all Round 2 Roots, Capitula, and entire-leaf gains) and
mines three surgical dissected-leaf box edits:
  1. `lobe_expand`: Expands clipped terminal/lateral-lobe `Leaf_WHOLE` boxes to the
     full pinnatifid/lyrate leaf via 2-pass re-centered Round 2 `leaf_segmenter`,
     marking swallowed inner sub-lobe `Leaf_WHOLE`/`Leaf_PARTIAL` boxes for removal.
  2. `lobe_drop`: Deletes nested inner terminal/lateral-lobe `Leaf_WHOLE` boxes
     verified to lie on the same coherent dissected lamina as an outer `Leaf_WHOLE`.
  3. `frond_promote`: Promotes shattered bipinnatisect/pinnatisect fronds
     (especially P. millefolia and P. tampicana) from `Leaf_PARTIAL` seeds and
     low-confidence `Leaf_WHOLE` cues into intact `Leaf_WHOLE` boxes.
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
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from leafmachine3.inference.leaf_segmenter import build_instances
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES
from scripts.annotation_and_training.packera_plant_det_miner import (
    _ARCHIVAL_EXCLUDE,
    _REPRO_CIDS,
    _iou,
    _mask_overlap_frac,
    _overlap_frac_of_a,
)

DISSECTED_QUOTAS: Dict[str, int] = {
    "Packera millefolia": 60,
    "Packera glabella": 120,
    "Packera tampicana": 90,
    "Packera anonyma": 90,
    "Packera plattensis": 80,
}
REPLAY_SPECIES: Tuple[str, ...] = (
    "Packera dubia",
    "Packera aurea",
    "Packera obovata",
    "Packera schweinitziana",
    "Packera paupercula",
    "Packera crawfordii",
    "Packera pseudaurea",
    "Packera pauciflora",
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
    # Attach only petioles directly touching the anchored leaf polygon (within 10 px)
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

    # Reject bleed into archival tags, roots, or reproductive capitula
    if any(_overlap_frac_of_a(nb, ab) >= 0.22 for ab in arch_boxes):
        return None
    for d in base_dets:
        if d["cid"] == 7 and _overlap_frac_of_a(d["box"], nb) >= 0.30:
            return None
        if d["cid"] in _REPRO_CIDS and _overlap_frac_of_a(d["box"], nb) >= 0.45:
            return None

    # Check absorbed inner Leaf_WHOLE / Leaf_PARTIAL boxes and guard against unsegmented neighbor leaves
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
        ov_in = _overlap_frac_of_a(d["box"], nb)
        if ov_in < 0.62:
            continue
        if d["cid"] == 0:
            # Verify inner Leaf_WHOLE sits on the same anchored leaf mask (not a distinct neighbor leaf)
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

    # Downsample polygon to <= 48 vertices for lightweight QA overlay rendering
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
            # Merge absorbed sub-detections so all constituent sub-lobes get deleted cleanly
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


def _select_target_specimens(
    pcon: sqlite3.Connection,
    lcon: sqlite3.Connection,
    max_replay: int,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Select priority dissected-taxon sheets plus species-balanced Round 2 replay anchors."""
    v_by_stem: Dict[str, Tuple[str, str]] = {}
    for cat, sp, ip in pcon.execute("SELECT catalogNumber, species_standardized, image_path FROM vouchers WHERE image_path IS NOT NULL;").fetchall():
        c_s, sp_s = str(cat).strip(), str(sp or "Packera sp.").strip()
        v_by_stem[Path(str(ip)).stem] = (c_s, sp_s)
        v_by_stem[c_s] = (c_s, sp_s)

    # Pre-aggregate LM3 detection stats per specimen for high-signal ranking
    lw_lp_roots: Dict[int, List[int]] = defaultdict(lambda: [0, 0, 0, 0])  # [lw, lp, roots, repro]
    lw_boxes_by_sid: Dict[int, List[Tuple[float, float, float, float]]] = defaultdict(list)
    for sid, cn, x1, y1, x2, y2 in lcon.execute(
        "SELECT specimen_id, cls_name, x1, y1, x2, y2 FROM plant_detection WHERE suppressed = 0;"
    ).fetchall():
        st = lw_lp_roots[int(sid)]
        if cn == "Leaf_WHOLE":
            st[0] += 1
            lw_boxes_by_sid[int(sid)].append((float(x1), float(y1), float(x2), float(y2)))
        elif cn == "Leaf_PARTIAL":
            st[1] += 1
        elif cn == "Roots":
            st[2] += 1
        elif cn in ("Flower_ONE", "Flower_MANY", "Seed_Fruit_ONE", "Seed_Fruit_MANY", "Bud"):
            st[3] += 1

    hi_sol_by_sid: Dict[int, int] = defaultdict(int)
    for sid, apx, chull in lcon.execute("SELECT specimen_id, area_px, convex_hull_area FROM leaf_morphology;").fetchall():
        if chull and float(chull) > 0 and (float(apx or 0) / float(chull)) >= 0.72:
            hi_sol_by_sid[int(sid)] += 1

    dissected_by_sp: Dict[str, List[Tuple[float, Dict[str, Any]]]] = defaultdict(list)
    replay_by_sp: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    seen_cats: Set[str] = set()
    for row in lcon.execute("SELECT specimen_id, image_stem, working_path, original_path, width, height FROM specimen ORDER BY image_stem;").fetchall():
        sid, stem = int(row["specimen_id"]), str(row["image_stem"])
        hit = v_by_stem.get(stem) or (v_by_stem.get(Path(str(row["original_path"])).stem) if row["original_path"] else None)
        if not hit:
            continue
        cat, sp = hit
        if cat in seen_cats or not row["working_path"] or not Path(str(row["working_path"])).is_file():
            continue
        seen_cats.add(cat)
        n_lw, n_lp, n_rt, n_rp = lw_lp_roots[sid]
        rec = {
            "specimen_id": sid, "catalogNumber": cat, "species": sp, "stem": stem,
            "work_path": str(row["working_path"]), "orig_path": str(row["original_path"] or row["working_path"]),
            "width": int(row["width"] or 0), "height": int(row["height"] or 0),
        }
        if sp in DISSECTED_QUOTAS:
            lws = lw_boxes_by_sid[sid]
            n_nested = sum(
                1 for i, a in enumerate(lws)
                if any(
                    i != j and _overlap_frac_of_a(a, b) >= 0.72
                    and ((b[2] - b[0]) * (b[3] - b[1])) >= 1.65 * max(1.0, (a[2] - a[0]) * (a[3] - a[1]))
                    for j, b in enumerate(lws)
                )
            )
            prio = (
                (50.0 if sp == "Packera millefolia" and n_lw == 0 and n_lp >= 4 else 0.0)
                + n_nested * 6.0
                + min(hi_sol_by_sid[sid], 8) * 1.8
                + min(n_lp, 30) * 0.4
                + (1.5 if n_rt > 0 else 0.0)
            )
            dissected_by_sp[sp].append((prio, rec))
        elif sp in REPLAY_SPECIES and n_lw >= 3 and n_rt >= 1 and n_rp >= 2:
            replay_by_sp[sp].append(rec)

    dissected_sel: List[Dict[str, Any]] = []
    for sp, cap in DISSECTED_QUOTAS.items():
        ranked = sorted(dissected_by_sp[sp], key=lambda t: (-t[0], t[1]["catalogNumber"]))
        dissected_sel.extend(r for _, r in ranked[:cap])

    replay_sel: List[Dict[str, Any]] = []
    idx_sp = {sp: 0 for sp in REPLAY_SPECIES}
    while len(replay_sel) < max_replay:
        prog = False
        for sp in REPLAY_SPECIES:
            i = idx_sp[sp]
            if i < len(replay_by_sp[sp]):
                replay_sel.append(replay_by_sp[sp][i])
                idx_sp[sp] += 1
                prog = True
                if len(replay_sel) >= max_replay:
                    break
        if not prog:
            break
    return dissected_sel, replay_sel


def main() -> None:
    parser = argparse.ArgumentParser(description="Mine dissected-leaf Packera plant_detector Round 3 proposals.")
    parser.add_argument("--plantmatics-db", type=Path, default=Path("data/plantmatics.sqlite"))
    parser.add_argument("--lm3-db", type=Path, default=Path("data/lm3_project/plantmatics/plantmatics.sqlite"))
    parser.add_argument("--det-onnx", type=Path, default=Path("data/annotations/packera_lm3_r2_backup/plant_detector/model.onnx"))
    parser.add_argument("--seg-onnx", type=Path, default=Path("data/annotations/packera_lm3_r2_backup/leaf_segmenter/model.onnx"))
    parser.add_argument("--max-replay", type=int, default=110)
    parser.add_argument("--out-json", type=Path, default=Path("data/annotations/packera_dissected_det_r3/dissected_det_proposals.json"))
    args = parser.parse_args()

    pcon = sqlite3.connect(f"file:{args.plantmatics_db.resolve()}?mode=ro", uri=True)
    lcon = sqlite3.connect(f"file:{args.lm3_db.resolve()}?mode=ro", uri=True)
    lcon.row_factory = sqlite3.Row
    try:
        dissected_sel, replay_sel = _select_target_specimens(pcon, lcon, args.max_replay)
    finally:
        pcon.close()
    print(f"[Select] Dissected sheets={len(dissected_sel)}, Replay anchor sheets={len(replay_sel)}")

    prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    det_model = ultra_rep.YOLO(str(args.det_onnx.resolve()), task="detect", providers=prov)
    seg_model = ultra_rep.YOLO(str(args.seg_onnx.resolve()), task="segment", providers=prov)

    sheets_out: Dict[str, Dict[str, Any]] = {}
    proposals: List[Dict[str, Any]] = []
    seen_hashes: Set[str] = set()
    all_jobs = [(True, r) for r in dissected_sel] + [(False, r) for r in replay_sel]

    try:
        for idx_j, (is_dissected, rec) in enumerate(all_jobs, start=1):
            sid, cat, sp = rec["specimen_id"], rec["catalogNumber"], rec["species"]
            img_bgr = cv2.imread(rec["work_path"], cv2.IMREAD_COLOR)
            if img_bgr is None or img_bgr.size == 0:
                continue
            h, w = img_bgr.shape[:2]
            th = hashlib.md5(cv2.resize(img_bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()
            if th in seen_hashes:
                continue
            seen_hashes.add(th)

            sm_row = lcon.execute("SELECT mask_path FROM specimen_mask WHERE specimen_id = ?;", (sid,)).fetchone()
            spec_mask = np.zeros((h, w), dtype=np.uint8)
            if sm_row and sm_row["mask_path"] and Path(str(sm_row["mask_path"])).is_file():
                raw_sm = cv2.imread(str(sm_row["mask_path"]), cv2.IMREAD_GRAYSCALE)
                if raw_sm is not None and raw_sm.size > 0:
                    if raw_sm.shape != (h, w):
                        raw_sm = cv2.resize(raw_sm, (w, h), interpolation=cv2.INTER_NEAREST)
                    spec_mask = ((raw_sm > 0).astype(np.uint8)) * 255

            arch_boxes = [
                (float(r["x1"]), float(r["y1"]), float(r["x2"]), float(r["y2"]))
                for r in lcon.execute(
                    "SELECT cls_name, x1, y1, x2, y2 FROM archival_detection WHERE specimen_id = ? AND suppressed = 0;", (sid,)
                ).fetchall()
                if str(r["cls_name"]) in _ARCHIVAL_EXCLUDE
            ]
            base_dets, low_lw = _run_round2_base_dets(det_model, img_bgr, spec_mask, arch_boxes, conf_base=0.275)
            if not base_dets and not low_lw:
                continue

            sheets_out[cat] = {
                "catalogNumber": cat, "species": sp, "stem": rec["stem"],
                "work_path": rec["work_path"], "orig_path": rec["orig_path"],
                "width": w, "height": h, "is_replay_anchor": (not is_dissected),
                "base_dets": base_dets,
            }
            if not is_dissected:
                continue

            # Map LM3 leaf_morphology solidity onto Round 2 base_dets by IoU
            lm_sol_rows = lcon.execute(
                """SELECT p.x1, p.y1, p.x2, p.y2, m.area_px, m.convex_hull_area
                   FROM leaf_morphology m JOIN plant_detection p ON p.detection_id = m.detection_id
                   WHERE m.specimen_id = ? AND m.convex_hull_area > 0;""",
                (sid,),
            ).fetchall()
            sol_by_did: Dict[int, float] = {}
            for d in base_dets:
                if d["cid"] != 0:
                    continue
                best_s = 0.85
                best_i = 0.70
                for mr in lm_sol_rows:
                    iv = _iou(d["box"], (float(mr["x1"]), float(mr["y1"]), float(mr["x2"]), float(mr["y2"])))
                    if iv > best_i:
                        best_i = iv
                        best_s = float(mr["area_px"] or 0.0) / max(float(mr["convex_hull_area"] or 1.0), 1.0)
                sol_by_did[d["detection_id"]] = best_s

            lw_dets = [d for d in base_dets if d["cid"] == 0]
            lp_dets = [d for d in base_dets if d["cid"] == 1]

            # 1. LOBE-DROP: Verified nested inner Leaf_WHOLE inside a coherent outer dissected Leaf_WHOLE
            sheet_drops: List[Dict[str, Any]] = []
            handled_outer_dids: Set[int] = set()
            for outer in sorted(lw_dets, key=lambda d: -((d["box"][2] - d["box"][0]) * (d["box"][3] - d["box"][1]))):
                ob = outer["box"]
                oa = max(1.0, (ob[2] - ob[0]) * (ob[3] - ob[1]))
                if oa / float(w * h) > 0.16 or sol_by_did.get(outer["detection_id"], 0.85) > 0.78:
                    continue
                inners = [
                    d for d in lw_dets
                    if d["detection_id"] != outer["detection_id"]
                    and _overlap_frac_of_a(d["box"], ob) >= 0.72
                    and oa >= 1.65 * max(1.0, (d["box"][2] - d["box"][0]) * (d["box"][3] - d["box"][1]))
                ]
                if not inners or len(inners) > 5:
                    continue
                pad_o = max(24, int(0.15 * max(ob[2] - ob[0], ob[3] - ob[1])))
                ox1, oy1 = max(0, int(ob[0]) - pad_o), max(0, int(ob[1]) - pad_o)
                ox2, oy2 = min(w, int(ob[2]) + pad_o), min(h, int(ob[3]) + pad_o)
                seg_o = _run_seg_on_window(seg_model, img_bgr, ox1, oy1, ox2, oy2, ob, conf=0.30)
                if seg_o is None or seg_o["solidity"] > 0.74 or seg_o["peri_to_hull"] < 1.32:
                    continue
                um_o = seg_o["union_mask_crop"]
                ch_o, cw_o = um_o.shape[:2]
                verified_drop_dids: List[int] = []
                for inn in inners:
                    dx1, dy1 = max(0, int(round(inn["box"][0] - ox1))), max(0, int(round(inn["box"][1] - oy1)))
                    dx2, dy2 = min(cw_o, int(round(inn["box"][2] - ox1))), min(ch_o, int(round(inn["box"][3] - oy1)))
                    if dx2 <= dx1 or dy2 <= dy1:
                        continue
                    sub_u = um_o[dy1:dy2, dx1:dx2]
                    sub_s = spec_mask[oy1 + dy1 : oy1 + dy2, ox1 + dx1 : ox1 + dx2]
                    fg_s = int(np.count_nonzero(sub_s > 0))
                    cov = float(np.count_nonzero((sub_u > 0) & (sub_s > 0))) / float(max(1, fg_s)) if fg_s >= 25 else 0.0
                    if cov >= 0.45:
                        verified_drop_dids.append(int(inn["detection_id"]))
                if not verified_drop_dids:
                    continue
                # Also drop nested Leaf_PARTIAL inside the same verified outer leaf
                inner_lp_dids = [int(d["detection_id"]) for d in lp_dets if _overlap_frac_of_a(d["box"], ob) >= 0.70]
                poly_s = seg_o["leaf_poly_sheet"]
                step = max(1, len(poly_s) // 48)
                handled_outer_dids.add(outer["detection_id"])
                sc = 4.0 + len(verified_drop_dids) * 1.2 + (seg_o["peri_to_hull"] - 1.3) * 1.5 + (1.0 - seg_o["solidity"])
                sheet_drops.append({
                    "proposal_key": f"{cat}__lobedrop__{outer['detection_id']}",
                    "kind": "lobe_drop", "catalogNumber": cat, "species": sp,
                    "detection_id": outer["detection_id"], "cid": 0, "cls_name": "Leaf_WHOLE",
                    "box": ob, "drop_dids": sorted(verified_drop_dids),
                    "absorbed_dids": sorted(set(verified_drop_dids) | set(inner_lp_dids)),
                    "score": round(sc, 4),
                    "meta": {
                        "n_dropped_lw": len(verified_drop_dids), "n_dropped_lp": len(inner_lp_dids),
                        "solidity": round(seg_o["solidity"], 3), "peri_to_hull": round(seg_o["peri_to_hull"], 2),
                        "poly_lite": [[round(float(p[0]), 1), round(float(p[1]), 1)] for p in poly_s[::step]],
                    },
                })
            proposals.extend(sheet_drops)

            # 2. LOBE-EXPAND: Expand clipped terminal/lateral-lobe Leaf_WHOLE to full pinnatifid leaf
            already_dropped = {did for pr in sheet_drops for did in pr["absorbed_dids"]}
            sheet_exps: List[Dict[str, Any]] = []
            for d in lw_dets:
                did = int(d["detection_id"])
                if did in already_dropped or did in handled_outer_dids:
                    continue
                orig_sol = sol_by_did.get(did, 0.85)
                ob = d["box"]
                oa = max(1.0, (ob[2] - ob[0]) * (ob[3] - ob[1]))
                if orig_sol < 0.68 and oa / float(w * h) > 0.025:
                    continue
                exp = _anchored_two_pass_leaf_seg(
                    seg_model, img_bgr, spec_mask, ob, base_dets, arch_boxes,
                    seed_did=did, pad_frac=1.20, max_edge_touches=0,
                    min_peri_to_hull=1.40, max_solidity=0.70, min_conf=0.40,
                )
                if exp is None:
                    continue
                nb = exp["new_box"]
                na = max(1.0, (nb[2] - nb[0]) * (nb[3] - nb[1]))
                gain = (na - oa) / oa
                if gain < 0.45 or gain > 7.5:
                    continue
                if exp["solidity"] > orig_sol - 0.08 and exp["peri_to_hull"] < 1.55:
                    continue
                sc = (
                    3.0 + min(exp["peri_to_hull"] - 1.35, 2.5) * 1.4
                    + (orig_sol - exp["solidity"]) * 3.0
                    + exp["seg_conf"] * 2.0
                    + (0.7 if exp["has_petiole"] else 0.0)
                    + min(len(exp["absorbed_dids"]), 4) * 0.45
                )
                sheet_exps.append({
                    "proposal_key": f"{cat}__lobeexp__{did}",
                    "kind": "lobe_expand", "catalogNumber": cat, "species": sp,
                    "detection_id": did, "cid": 0, "cls_name": "Leaf_WHOLE",
                    "orig_box": ob, "box": nb, "absorbed_dids": exp["absorbed_dids"],
                    "score": round(sc, 4),
                    "meta": {
                        "orig_sol": round(orig_sol, 3), "new_sol": exp["solidity"],
                        "peri_to_hull": exp["peri_to_hull"], "area_gain_frac": round(gain, 3),
                        "seg_conf": exp["seg_conf"], "has_petiole": exp["has_petiole"],
                        "n_absorbed": len(exp["absorbed_dids"]), "poly_lite": exp["poly_lite"],
                    },
                })
            proposals.extend(_dedup_proposals_by_box(sheet_exps, iou_thr=0.45))

            # 3. FROND-PROMOTE: Promote shattered bipinnatisect fronds (P. millefolia, P. tampicana, P. glabella)
            if sp == "Packera millefolia" or (sp in ("Packera tampicana", "Packera glabella") and len(lp_dets) >= 6):
                is_mill = (sp == "Packera millefolia")
                frond_seeds: List[Tuple[str, Optional[int], List[float]]] = []
                for idx_l, lw_c in enumerate(low_lw):
                    if not any(_iou(lw_c["box"], d["box"]) >= 0.30 for d in lw_dets):
                        frond_seeds.append((f"low{idx_l}", None, lw_c["box"]))
                for d in sorted(lp_dets, key=lambda x: -((x["box"][2] - x["box"][0]) * (x["box"][3] - x["box"][1])))[:18]:
                    if not any(_overlap_frac_of_a(d["box"], lw["box"]) >= 0.65 for lw in lw_dets):
                        frond_seeds.append((f"lp{d['detection_id']}", int(d["detection_id"]), d["box"]))

                sheet_promos: List[Dict[str, Any]] = []
                for stag, sdid, sbox in frond_seeds:
                    exp = _anchored_two_pass_leaf_seg(
                        seg_model, img_bgr, spec_mask, sbox, base_dets, arch_boxes,
                        seed_did=sdid, pad_frac=1.05,
                        max_edge_touches=(1 if is_mill else 0), max_single_touch_span=16.0,
                        min_peri_to_hull=(1.60 if is_mill else 1.85), max_solidity=0.66, min_conf=0.38,
                    )
                    if exp is None:
                        continue
                    nb = exp["new_box"]
                    if any(_iou(nb, lw["box"]) >= 0.35 or _overlap_frac_of_a(nb, lw["box"]) >= 0.60 for lw in lw_dets):
                        continue
                    if any(_iou(nb, ep["box"]) >= 0.40 for ep in sheet_exps):
                        continue
                    abs_all = sorted(set(exp["absorbed_dids"]) | ({sdid} if sdid is not None else set()))
                    sc = (
                        (2.5 if is_mill else 0.5)
                        + min(exp["peri_to_hull"] - 1.50, 3.0) * 1.4
                        + (0.70 - exp["solidity"]) * 3.0
                        + exp["seg_conf"] * 2.5
                        + (0.6 if exp["has_petiole"] else 0.0)
                        + min(len(abs_all), 5) * 0.40
                        - exp["n_edge_touches"] * 0.9
                    )
                    sheet_promos.append({
                        "proposal_key": f"{cat}__frondpro__{stag}",
                        "kind": "frond_promote", "catalogNumber": cat, "species": sp,
                        "detection_id": sdid, "cid": 0, "cls_name": "Leaf_WHOLE",
                        "orig_box": sbox, "box": nb, "absorbed_dids": abs_all,
                        "score": round(sc, 4),
                        "meta": {
                            "solidity": exp["solidity"], "peri_to_hull": exp["peri_to_hull"],
                            "seg_conf": exp["seg_conf"], "has_petiole": exp["has_petiole"],
                            "n_edge_touches": exp["n_edge_touches"], "n_absorbed": len(abs_all),
                            "poly_lite": exp["poly_lite"],
                        },
                    })
                proposals.extend(_dedup_proposals_by_box(sheet_promos, iou_thr=0.40))

            if idx_j % 50 == 0 or idx_j == len(all_jobs):
                print(f"[Mine] {idx_j}/{len(all_jobs)} sheets processed | raw proposals={len(proposals)}")
    finally:
        lcon.close()

    by_kind: Dict[str, int] = defaultdict(int)
    by_sp_kind: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for p in proposals:
        by_kind[p["kind"]] += 1
        by_sp_kind[p["species"]][p["kind"]] += 1
    out_obj = {
        "n_sheets": len(sheets_out),
        "counts_by_kind": dict(by_kind),
        "counts_by_species_kind": {k: dict(v) for k, v in sorted(by_sp_kind.items())},
        "sheets": sheets_out,
        "proposals": proposals,
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"[Done] Saved {len(proposals)} raw proposals across {len(sheets_out)} sheets -> {args.out_json}")
    print(f"[Kinds] {json.dumps(dict(by_kind))}")
    print(f"[BySpecies] {json.dumps(out_obj['counts_by_species_kind'])}")


if __name__ == "__main__":
    main()
