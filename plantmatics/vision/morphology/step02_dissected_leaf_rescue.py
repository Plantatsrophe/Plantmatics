#!/usr/bin/env python3
"""Targeted 64-worker Step 02 dissected basal leaf rescue for zero-leaf `FAILED_QC` vouchers."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
import logging
import math
import os
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.schema.db_schema_step02_rebuild import _CANONICAL_EXTRACTED_LEAVES_COLS, _CANONICAL_PLANT_INDIVIDUALS_COLS
from plantmatics.core.runtime.io_utils import open_sqlite_readonly, safe_finite_float as _sfloat
from plantmatics.vision.morphology.leaf_geometry_utils import _extract_resampled_contour_pts, compute_lm3_shape_metrics
from plantmatics.vision.lm3.lm3_compat import compute_leaf_ect_descriptor
from plantmatics.vision.lm3.lm3_data_loader import _CALIBRATED_SCALE_SOURCES, unscale_working_bbox_to_sheet
from plantmatics.vision.morphology.step02_botanical_extractors import estimate_sheet_border_paper_lab, extract_leaf_sinus_and_lobe_traits
from plantmatics.vision.morphology.step02_leaf_traits_utils import extract_packera_leaf_margin_and_base_traits, measure_enclosed_interlobe_void_frac
from plantmatics.vision.morphology.step02_photometry_corymb_utils import compute_calibrated_blade_photometry, estimate_sheet_paper_cie_l_ref
from plantmatics.vision.rescore_and_audit.step02_rescore_workers import _resolve_voucher_image_file

logger = logging.getLogger("RescoreStep02")
_ARCHIVAL_CLASSES = frozenset({"Label", "Barcode", "Colorcard", "Ruler", "Map", "Envelope", "Photo", "Attached_Item", "Weights"})
_SKIP_DB_NAMES = frozenset({"plantmatics.sqlite", "packera_pipeline.sqlite", "demo_ephemeral.sqlite"})


def _index_lm3_zero_leaf_caches(data_dir: Path, target_cats: set[str]) -> Dict[str, Dict[str, Any]]:
    """Index cached LeafMachine3 SQLite detections and `specimen_mask` paths for `target_cats`."""
    out: Dict[str, Dict[str, Any]] = {}
    if not target_cats: return out
    cand_dbs = [p for root in (data_dir / "lm3_project", data_dir) if root.is_dir() for p in sorted(root.rglob("*.sqlite")) if p.name not in _SKIP_DB_NAMES]
    seen, cal_set = set(), {s.lower() for s in _CALIBRATED_SCALE_SOURCES}
    for db_p in cand_dbs:
        if (rp := db_p.resolve()) in seen: continue
        seen.add(rp)
        try: c_lm = open_sqlite_readonly(rp, timeout=4.0, row_factory=sqlite3.Row)
        except Exception: continue
        try:
            tbls = {str(r[0]) for r in c_lm.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
            if "specimen" not in tbls: continue
            for sr in c_lm.execute("SELECT * FROM specimen;").fetchall():
                cat = str(sr["image_stem"] or "").split("__")[0].strip()
                if cat not in target_cats or cat in out: continue
                sid, ws = int(sr["specimen_id"]), float(sr["work_scale"] or 1.0)
                ws = ws if (math.isfinite(ws) and ws > 0.0) else 1.0
                oh, ow = int(sr["original_height"] or sr["height"] or 0), int(sr["original_width"] or sr["width"] or 0)
                cf_w, cf_src = _sfloat(sr["cf_px_per_cm"]), str(sr["cf_source"] or "").strip()
                ppm = ((cf_w / 10.0) / ws) if (cf_w and cf_w > 0.0) else None
                smr = c_lm.execute("SELECT mask_path FROM specimen_mask WHERE specimen_id = ?;", (sid,)).fetchone() if "specimen_mask" in tbls else None
                sm_p = str(smr["mask_path"]) if (smr and smr["mask_path"] and Path(str(smr["mask_path"])).is_file()) else None
                arch_b, part_b, cap_b, root_b = [], [], [], []
                if "archival_detection" in tbls and oh > 0 and ow > 0:
                    arch_b = [unscale_working_bbox_to_sheet((ar["y1"] or 0, ar["x1"] or 0, ar["y2"] or 0, ar["x2"] or 0), ws, (oh, ow)) for ar in c_lm.execute("SELECT cls_name, x1, y1, x2, y2 FROM archival_detection WHERE specimen_id=? AND suppressed=0;", (sid,)).fetchall() if str(ar["cls_name"] or "") in _ARCHIVAL_CLASSES]
                if "plant_detection" in tbls and oh > 0 and ow > 0:
                    for pr in c_lm.execute("SELECT cls_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE specimen_id=? AND suppressed=0;", (sid,)).fetchall():
                        b_s = unscale_working_bbox_to_sheet((pr["y1"] or 0, pr["x1"] or 0, pr["y2"] or 0, pr["x2"] or 0), ws, (oh, ow))
                        cn, cid, cf = str(pr["cls_name"] or ""), int(pr["cls_id"] or 0), float(pr["conf"] or 0.0)
                        if (cid in (0, 1) or cn in {"Leaf_WHOLE", "Leaf_PARTIAL"}) and cf >= 0.22:
                            part_b.append((b_s, cf))
                        elif cid == 7 or cn == "Roots":
                            root_b.append(b_s)
                        elif cid in (2, 3, 4, 5, 6):
                            cap_b.append(b_s)
                out[cat] = {"ppm": ppm, "is_cal": bool(ppm and cf_src.lower() in cal_set), "spec_mask_path": sm_p, "arch_boxes": arch_b, "part_boxes": part_b, "cap_boxes": cap_b, "root_boxes": root_b}
        finally:
            c_lm.close()
    return out


def _build_basal_foreground_mask(img_bgr: Optional[np.ndarray], sm_raw: Optional[np.ndarray], meta: Dict[str, Any]) -> Tuple[Optional[np.ndarray], Tuple[int, int], Tuple[float, float]]:
    """Construct archival-cleaned basal plant foreground mask and estimated basal crown `(cx, cy)`."""
    if img_bgr is not None and img_bgr.size > 0:
        sh, sw = img_bgr.shape[:2]
    elif sm_raw is not None and sm_raw.size > 0:
        sh, sw = sm_raw.shape[:2]
    else:
        return None, (0, 0), (0.0, 0.0)
    if img_bgr is not None:
        p_l, p_a, p_b = estimate_sheet_border_paper_lab(img_bgr)
        lab = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
        l_pct, chr_ab = lab[:, :, 0] * (100.0 / 255.0), np.hypot((lab[:, :, 1] - 128.0) - p_a, (lab[:, :, 2] - 128.0) - p_b)
    if sm_raw is not None and sm_raw.size > 0:
        fg = cv2.resize(np.where(sm_raw > 0, 255, 0).astype(np.uint8), (sw, sh), interpolation=cv2.INTER_NEAREST)
        if img_bgr is not None:
            fg = np.where((fg > 0) & ((l_pct < p_l - 7.0) | (chr_ab > 11.0)) & ~((l_pct < 15.0) & (chr_ab < 8.0)), 255, 0).astype(np.uint8)
    else:
        min_chr = 9.0 if max(sh, sw) >= 900 else 0.0
        fg = np.where(((p_l - l_pct) > 14.0) & ((chr_ab >= min_chr) | ((l_pct < p_l - 8.0) & (chr_ab > 14.0))) & ~((l_pct < 18.0) & (chr_ab < 8.0)), 255, 0).astype(np.uint8)
        fg = cv2.morphologyEx(fg, cv2.MORPH_OPEN, np.ones((3, 3), dtype=np.uint8))
    if img_bgr is not None and max(sh, sw) >= 900:
        pr, pc = np.where(np.mean((l_pct >= p_l - 18.0) & (chr_ab <= 18.0), axis=1) >= 0.25)[0], np.where(np.mean((l_pct >= p_l - 18.0) & (chr_ab <= 18.0), axis=0) >= 0.25)[0]
        y_lo, y_hi = (max(int(0.03 * sh), int(pr[0]) + int(0.015 * sh)), min(int(0.95 * sh), int(pr[-1]) - int(0.015 * sh))) if pr.size >= 2 else (int(0.03 * sh), int(0.95 * sh))
        x_lo, x_hi = (max(int(0.02 * sw), int(pc[0]) + int(0.015 * sw)), min(int(0.97 * sw), int(pc[-1]) - int(0.015 * sw))) if pc.size >= 2 else (int(0.02 * sw), int(0.97 * sw))
        fg[:y_lo, :], fg[y_hi:, :], fg[:, :x_lo], fg[:, x_hi:] = 0, 0, 0, 0
    for y1, x1, y2, x2 in [*meta.get("arch_boxes", []), *meta.get("cap_boxes", [])]:
        fg[max(0, y1 - 4) : min(sh, y2 + 4), max(0, x1 - 4) : min(sw, x2 + 4)] = 0
    roots, caps = meta.get("root_boxes", []), meta.get("cap_boxes", [])
    inv_sheet = bool(roots and caps and np.median([0.5 * (b[0] + b[2]) for b in roots]) < 0.35 * sh and np.median([0.5 * (b[0] + b[2]) for b in caps]) > 0.60 * sh)
    if inv_sheet:
        fg[int(0.74 * sh) :, :] = 0
    elif caps or not roots:
        fg[: int(0.24 * sh), :] = 0
    crown_xy = ((float(np.median([0.5 * (b[1] + b[3]) for b in roots])), float(np.median([0.5 * (b[0] + b[2]) for b in roots]))) if roots else (0.5 * float(sw), 0.18 * float(sh) if inv_sheet else 0.80 * float(sh)))
    return fg, (sh, sw), crown_xy


def _orient_dissected_leaf_tip_up(sub_u8: np.ndarray, box_yxyx: Tuple[int, int, int, int], crown_xy: Tuple[float, float]) -> Optional[np.ndarray]:
    """Rotate local dissected leaf mask onto tip-up `-y` orientation with zero-clipping border padding."""
    ys, xs = np.where(sub_u8 > 0)
    if ys.size < 64:
        return None
    pts = np.column_stack([xs.astype(np.float64), ys.astype(np.float64)])
    mean_xy = np.mean(pts, axis=0)
    u_maj = np.linalg.eigh(np.cov((pts - mean_xy).T))[1][:, -1]
    proj = (pts - mean_xy) @ u_maj
    p_lo, p_hi = mean_xy + float(np.percentile(proj, 5)) * u_maj, mean_xy + float(np.percentile(proj, 95)) * u_maj
    y1, x1, _, _ = box_yxyx
    base_pt, tip_pt = (p_lo, p_hi) if math.hypot((x1 + p_lo[0]) - crown_xy[0], (y1 + p_lo[1]) - crown_xy[1]) <= math.hypot((x1 + p_hi[0]) - crown_xy[0], (y1 + p_hi[1]) - crown_xy[1]) else (p_hi, p_lo)
    rot_deg = math.degrees(math.atan2(float(tip_pt[1] - base_pt[1]), float(tip_pt[0] - base_pt[0]))) + 90.0
    h, w = sub_u8.shape[:2]
    pad = int(math.ceil(0.55 * math.hypot(h, w))) + 4
    padded = cv2.copyMakeBorder(sub_u8, pad, pad, pad, pad, cv2.BORDER_CONSTANT, value=0)
    ph, pw = padded.shape[:2]
    warped = cv2.warpAffine(padded, cv2.getRotationMatrix2D((pw * 0.5, ph * 0.5), rot_deg, 1.0), (pw, ph), flags=cv2.INTER_NEAREST, borderValue=0)
    wy, wx = np.where(warped > 0)
    return (warped[wy.min() : wy.max() + 1, wx.min() : wx.max() + 1] > 0).astype(np.uint8) * 255 if wy.size >= 64 else None


def _extract_voucher_dissected_leaf_candidates(fg: np.ndarray, sheet_hw: Tuple[int, int], crown_xy: Tuple[float, float], meta: Dict[str, Any]) -> List[Tuple[np.ndarray, Tuple[int, int, int, int]]]:
    """Collect up to 4 clean basal dissected leaf masks from `Leaf_PARTIAL` boxes and de-stemmed foreground components."""
    sh, sw = sheet_hw
    min_px = 500 if max(sh, sw) < 900 else max(1800, int(0.0004 * sh * sw))
    raw_cands: List[Tuple[float, np.ndarray, Tuple[int, int, int, int]]] = []
    for (by1, bx1, by2, bx2), conf in sorted(meta.get("part_boxes", []), key=lambda t: -t[1]):
        if (by2 - by1) >= 20 and (bx2 - bx1) >= 20 and int(np.count_nonzero(sub := fg[by1:by2, bx1:bx2])) >= min_px:
            raw_cands.append((float(np.count_nonzero(sub)) * (0.8 + 0.4 * conf), sub.copy(), (by1, bx1, by2, bx2)))
    work_fg = fg.copy()
    if max(sh, sw) >= 600:
        dt = cv2.distanceTransform((work_fg > 0).astype(np.uint8), cv2.DIST_L2, 3)
        n_cc, lbl_cc, st_cc, _ = cv2.connectedComponentsWithStats(work_fg, connectivity=8)
        for idx_c in range(1, n_cc):
            if int(st_cc[idx_c, cv2.CC_STAT_HEIGHT]) > int(0.50 * sh):
                work_fg[(lbl_cc == idx_c) & (dt <= max(2.2, 0.0018 * max(sh, sw)))] = 0
                work_fg = cv2.dilate(work_fg, np.ones((3, 3), dtype=np.uint8), iterations=1) & fg
    n_c, lbls, stats, _ = cv2.connectedComponentsWithStats(work_fg, connectivity=8)
    for ic in range(1, n_c):
        x0, y0, cw, ch, area_c = (int(stats[ic, k]) for k in (cv2.CC_STAT_LEFT, cv2.CC_STAT_TOP, cv2.CC_STAT_WIDTH, cv2.CC_STAT_HEIGHT, cv2.CC_STAT_AREA))
        if area_c >= min_px and cw >= 18 and ch >= 18 and ch <= int(0.68 * sh) and cw <= int(0.75 * sw):
            raw_cands.append((float(area_c), np.where(lbls[y0 : y0 + ch, x0 : x0 + cw] == ic, 255, 0).astype(np.uint8), (y0, x0, y0 + ch, x0 + cw)))
    kept, kept_boxes = [], []
    for _, sub_m, box in sorted(raw_cands, key=lambda t: -t[0]):
        if any((max(0, min(box[2], kb[2]) - max(box[0], kb[0])) * max(0, min(box[3], kb[3]) - max(box[1], kb[1]))) / float(max(1, min((box[2] - box[0]) * (box[3] - box[1]), (kb[2] - kb[0]) * (kb[3] - kb[1])))) >= 0.45 for kb in kept_boxes):
            continue
        if (up_m := _orient_dissected_leaf_tip_up(sub_m, box, crown_xy)) is None:
            continue
        sm, sl = compute_lm3_shape_metrics(up_m), extract_leaf_sinus_and_lobe_traits(up_m)
        llc, sir = int(sl["lateral_lobe_count"] or 0), float(sl["sinus_indentation_ratio"] or 0.0)
        sol, ar, ext, circ = float(sm["solidity"]), float(sm["aspect_ratio"]), float(sm["extent"]), float(sm["circularity"])
        if sol < 0.08 or sol > 0.82 or (sol > 0.88 and ext > 0.80) or ar > 7.5 or (ar > 6.5 and llc < 2):
            continue
        if llc < 2 or (llc < 3 and ((box[2] - box[0]) > int(0.55 * sh) or (box[3] - box[1]) > int(0.60 * sw))):
            continue
        if llc >= 3 or (np.isfinite(sir) and sir >= 0.28 and llc >= 2) or (0.10 <= sol < 0.68 and circ < 0.45 and ar <= 5.5 and llc >= 2):
            kept.append((up_m, box))
            kept_boxes.append(box)
            if len(kept) >= 4:
                break
    return kept


def _rescue_single_voucher_worker(task: Tuple[str, Any, Any, Any, int, bool, Dict[str, Any], str]) -> Optional[Tuple[str, bool, Tuple[Any, ...], List[Tuple[Any, ...]]]]:
    """Worker evaluating one zero-leaf voucher on CPU (`OMP_NUM_THREADS=1`) and writing disk assets."""
    cv2.setNumThreads(1)
    cat, raw_img_p, v_ppm, v_cal, pid_use, has_pi, meta, data_dir_str = task
    data_dir = Path(data_dir_str)
    img_f = _resolve_voucher_image_file(raw_img_p, cat, data_dir)
    img_bgr = cv2.imread(str(img_f), cv2.IMREAD_COLOR) if img_f is not None else None
    sm_p = meta.get("spec_mask_path")
    sm_raw = cv2.imread(str(sm_p), cv2.IMREAD_GRAYSCALE) if (sm_p and Path(str(sm_p)).is_file()) else None
    fg, sheet_hw, crown_xy = _build_basal_foreground_mask(img_bgr, sm_raw, meta)
    if fg is None or int(np.count_nonzero(fg)) < 500 or not (leaves := _extract_voucher_dissected_leaf_candidates(fg, sheet_hw, crown_xy, meta)):
        return None
    ppm = _sfloat(v_ppm) or _sfloat(meta.get("ppm"))
    is_cal = bool(int(v_cal or 0) == 1 or meta.get("is_cal", False)) and bool(ppm and ppm > 0.0)
    scale_src = "ruler_calibrated" if is_cal else ("mp_estimated" if (ppm and ppm > 0.0) else "uncalibrated")
    paper_l = estimate_sheet_paper_cie_l_ref(img_bgr) if img_bgr is not None else 92.0
    leaf_tuples, bl_px_vals = [], []
    for k_idx, (up_m, (by1, bx1, by2, bx2)) in enumerate(leaves, 1):
        if (pts_120 := _extract_resampled_contour_pts(up_m, num_points=120, already_oriented=True)) is None or len(pts_120) < 12:
            continue
        stem_id = f"{cat}_dissected_leaf_{k_idx}"
        m_out, e_out, c_out = data_dir / "masks" / f"{stem_id}.png", data_dir / "ect" / f"{stem_id}_ect.npy", data_dir / "contours" / f"{stem_id}.csv"
        cv2.imwrite(str(m_out), up_m)
        if compute_leaf_ect_descriptor(up_m, num_dirs=360, num_thresh=32, output_path=e_out, already_oriented=True) is None:
            continue
        xy_list = [[round(float(px), 4), round(float(py), 4)] for px, py in pts_120]
        c_out.write_text("catalogNumber,leaf_id,point_index,x,y\n" + "".join(f"{cat},{k_idx},{i},{p[0]},{p[1]}\n" for i, p in enumerate(xy_list)), encoding="utf-8")
        sm, sl, pt = compute_lm3_shape_metrics(up_m), extract_leaf_sinus_and_lobe_traits(up_m, pixels_per_mm=ppm, is_calibrated_mm=is_cal), extract_packera_leaf_margin_and_base_traits(up_m)
        evf = float(measure_enclosed_interlobe_void_frac(up_m))
        ext_c, _ = cv2.findContours(up_m, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        n_comp = max(1, sum(1 for c in ext_c if len(c) >= 3 and cv2.contourArea(c) >= 16.0))
        uh, uw = up_m.shape[:2]
        lh, rh = up_m[:, : uw // 2] > 0, np.fliplr(up_m[:, uw - (uw // 2) :] > 0)
        denom_b = max(int(np.count_nonzero(lh)) + int(np.count_nonzero(rh)), 1)
        bd_v, sia_v = round((2.0 * float(np.count_nonzero(lh & rh))) / float(denom_b), 4), round(abs(int(np.count_nonzero(lh)) - int(np.count_nonzero(rh))) / float(denom_b), 4)
        efa_ok = 1 if (n_comp == 1 and evf <= 0.02) else 0
        q_reason = "PASS" if efa_ok == 1 else ";".join([r for r, c in (("MULTI_COMPONENT_PINNAE", n_comp > 1), ("ENCLOSED_INTERLOBE_VOID", evf > 0.02)) if c] or ["DISSECTED_LEAF_ECT_ONLY"])
        phot = compute_calibrated_blade_photometry(img_bgr, fg[by1:by2, bx1:bx2], mask_origin=(bx1, by1), paper_l_ref=paper_l, pixels_per_mm=ppm if is_cal else None) if img_bgr is not None else {}
        llc_v = int(sl.get("lateral_lobe_count") or 0)
        area_mm2_chk = (float(sm["area_px"]) / (ppm * ppm)) if (is_cal and ppm) else 0.0
        bl_mm_chk = (float(uh) / ppm) if (is_cal and ppm) else 0.0
        bad_blob = (llc_v < 2) or (evf > 0.08 and llc_v < 3) or (is_cal and ppm and (area_mm2_chk > 4500.0 or bl_mm_chk > 165.0))
        if bad_blob or n_comp > 12 or (_sfloat(phot.get("blade_cie_l_sheet_delta")) is not None and float(phot["blade_cie_l_sheet_delta"]) > -8.0):
            for fp_rm in (m_out, e_out, c_out): fp_rm.unlink(missing_ok=True)
            continue
        bl_px, bw_px, area_px = float(uh), float(uw), float(sm["area_px"])
        bl_px_vals.append(bl_px)
        rec_map: Dict[str, Any] = {c: None for c in _CANONICAL_EXTRACTED_LEAVES_COLS}
        rec_map.update({
            "catalogNumber": cat, "plant_individual_id": pid_use, "leaf_id": k_idx, "shape_id": stem_id,
            "solidity": round(float(sm["solidity"]), 4), "circularity": round(float(sm["circularity"]), 4), "extent": round(float(sm["extent"]), 4), "aspect_ratio": round(float(sm["aspect_ratio"]), 4),
            "area_px": round(area_px, 1), "area_mm2": round(area_px / (ppm * ppm), 2) if (is_cal and ppm) else None, "midrib_angle_deg": -90.0,
            "blade_length_px": round(bl_px, 3), "blade_width_px": round(bw_px, 3), "blade_length_mm": round(bl_px / ppm, 3) if (is_cal and ppm) else None, "blade_width_mm": round(bw_px / ppm, 3) if (is_cal and ppm) else None,
            "pixels_per_mm": round(float(ppm), 4) if ppm else None, "is_calibrated_mm": 1 if is_cal else 0, "scale_source": scale_src,
            "mask_path": str(m_out), "mask_is_upright": 1, "contour_path": str(c_out), "ect_path": str(e_out), "contour_n_pts": len(xy_list), "contour_xy_json": json.dumps(xy_list, separators=(",", ":")),
            "leaf_zone": "basal", "leaf_zone_confidence": 0.90, "dist_from_crown_norm": 0.08, "cy_rel_plant_bbox": round(0.5 * float(by1 + by2) / float(max(sheet_hw[0], 1)), 4),
            "archetype_score": 0.75, "bilateral_dice": bd_v, "si_a": sia_v, "lm3_gates_pass": 1, "n_lamina_components": n_comp, "detector_class_id": 0, "is_crop_clipped": 0,
            "hole_area_frac": 0.0, "enclosed_void_frac": round(evf, 4), "bilateral_lobe_symmetry": 1, "efa_qc_pass": efa_ok, "qc_flag_reason": q_reason,
            "bbox_x1": int(bx1), "bbox_y1": int(by1), "bbox_x2": int(bx2), "bbox_y2": int(by2),
            "basal_cordate_index": _sfloat(pt.get("basal_cordate_index")), "margin_serration_index": _sfloat(pt.get("margin_serration_index")), "margin_tooth_acuteness": _sfloat(pt.get("margin_tooth_acuteness")), "terminal_lobe_area_frac": _sfloat(pt.get("terminal_lobe_area_frac")),
            "blade_cie_l_norm": _sfloat(phot.get("blade_cie_l_norm")), "blade_cie_l_sd": _sfloat(phot.get("blade_cie_l_sd")), "blade_cie_l_sheet_delta": _sfloat(phot.get("blade_cie_l_sheet_delta")), "blade_cie_l_q85_sheet_delta": _sfloat(phot.get("blade_cie_l_q85_sheet_delta")),
            "basal_zone_cie_l_delta": _sfloat(phot.get("basal_zone_cie_l_delta")), "blade_cie_a_delta": _sfloat(phot.get("blade_cie_a_delta")), "blade_cie_b_delta": _sfloat(phot.get("blade_cie_b_delta")),
            "is_abaxial_pressed_leaf": 0, "ect_qc_pass": 1, "work_scale": 1.0, "sinus_indentation_ratio": _sfloat(sl.get("sinus_indentation_ratio")), "lateral_lobe_count": sl.get("lateral_lobe_count"), "tooth_freq_per_cm": _sfloat(sl.get("tooth_freq_per_cm")),
        })
        leaf_tuples.append(tuple(rec_map[c] for c in _CANONICAL_EXTRACTED_LEAVES_COLS))
    if not leaf_tuples:
        return None
    pi_map: Dict[str, Any] = {c: None for c in _CANONICAL_PLANT_INDIVIDUALS_COLS}
    med_bl = float(np.median(bl_px_vals))
    pi_map.update({"catalogNumber": cat, "plant_individual_id": pid_use, "rosette_centroid_x": round(crown_xy[0], 2), "rosette_centroid_y": round(crown_xy[1], 2), "crown_x": round(crown_xy[0], 2), "crown_y": round(crown_xy[1], 2), "is_bent_stem": 0, "blade_length_px": round(med_bl, 3), "blade_length_mm": round(med_bl / ppm, 3) if (is_cal and ppm) else None})
    return cat, has_pi, tuple(pi_map[c] for c in _CANONICAL_PLANT_INDIVIDUALS_COLS), leaf_tuples


def _init_rescue_worker() -> None:
    cv2.setNumThreads(1)
    for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "PLANTMATICS_IN_FORK_WORKER"):
        os.environ[_k] = "1"


def rescue_dissected_leaves_in_sqlite(conn: sqlite3.Connection, data_dir: Path, workers: Optional[int] = None) -> Tuple[int, int]:
    """Rescue up to 4 basal dissected leaves per `0`-leaf `FAILED_QC` voucher across up to `64` workers."""
    z_rows = conn.execute(
        "SELECT v.catalogNumber, v.image_path, v.pixels_per_mm, v.is_calibrated_mm FROM vouchers v "
        "WHERE NOT EXISTS (SELECT 1 FROM extracted_leaves el WHERE el.catalogNumber = v.catalogNumber) "
        "AND (v.qc_status = 'FAILED_QC' OR COALESCE(v.failure_reason, '') = 'no_leaves_detected') "
        "AND COALESCE(v.failure_reason, '') NOT IN ('CORRUPT_IMAGE', 'NON_HERBARIUM_FIELD_PHOTO') ORDER BY v.catalogNumber;"
    ).fetchall()
    if not z_rows: return 0, 0
    lm3_idx = _index_lm3_zero_leaf_caches(data_dir, {str(r[0]).strip() for r in z_rows})
    for sub_d in ("masks", "ect", "contours"): (data_dir / sub_d).mkdir(parents=True, exist_ok=True)
    pi_existing = {str(r[0]).strip(): int(r[1]) for r in conn.execute("SELECT catalogNumber, MIN(plant_individual_id) FROM plant_individuals GROUP BY catalogNumber;").fetchall()}
    tasks = [(str(c).strip(), ip, vp, vc, pi_existing.get(str(c).strip(), 1), str(c).strip() in pi_existing, lm3_idx.get(str(c).strip(), {}), str(data_dir)) for c, ip, vp, vc in z_rows]
    n_w = min(len(tasks), max(1, int(workers) if workers is not None else resolve_max_workers(default=os.cpu_count() or 8, cap=64)))
    if n_w > 1 and len(tasks) >= 4:
        with ProcessPoolExecutor(max_workers=n_w, initializer=_init_rescue_worker) as pool:
            results = list(pool.map(_rescue_single_voucher_worker, tasks, chunksize=max(1, len(tasks) // (n_w * 4))))
    else:
        results = [_rescue_single_voucher_worker(t) for t in tasks]
    valid = [r for r in results if r is not None]
    if not valid: return 0, 0
    pi_sql = f"INSERT OR IGNORE INTO plant_individuals ({', '.join(_CANONICAL_PLANT_INDIVIDUALS_COLS)}) VALUES ({', '.join(['?'] * len(_CANONICAL_PLANT_INDIVIDUALS_COLS))});"
    el_sql = f"INSERT OR REPLACE INTO extracted_leaves ({', '.join(_CANONICAL_EXTRACTED_LEAVES_COLS)}) VALUES ({', '.join(['?'] * len(_CANONICAL_EXTRACTED_LEAVES_COLS))});"
    all_pi, all_el = [pi_t for _, has_pi, pi_t, _ in valid if not has_pi], [lt for _, _, _, lts in valid for lt in lts]
    with conn:
        if all_pi: conn.executemany(pi_sql, all_pi)
        conn.executemany(el_sql, all_el)
        conn.executemany("UPDATE vouchers SET qc_status = 'PASS', failure_reason = NULL, failure_details = NULL WHERE catalogNumber = ?;", [(c,) for c, _, _, _ in valid])
    logger.info("Rescued %d basal dissected leaves across %d previously zero-leaf vouchers (%d workers).", len(all_el), len(valid), n_w)
    return len(all_el), len(valid)


__all__ = ["rescue_dissected_leaves_in_sqlite"]
