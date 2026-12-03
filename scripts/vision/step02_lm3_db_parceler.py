#!/usr/bin/env python3
"""
===============================================================================
Module: step02_lm3_db_parceler.py
Project: Plantmatics: Integrative Taxonomic Delimitation Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
    Phase 2B read-only LeafMachine3 database and asset parceler. Reads
    `<run_name>.sqlite` (`specimen`, `archival_detection`, `plant_detection`,
    `specimen_mask`, `leaf_segmentation`, `leaf_morphology`, `leaf_landmark`,
    `leaf_landmark_measurement`, `leaf_petiole`, `bilateral_symmetry`, and
    `leaf_ect`), unscales working-frame coordinates by `work_scale` to native
    full-sheet pixels, links `Leaf_Oriented` masks into `data/masks/`, exports
    tip-up rolled `32 x 360` `.npy` ECT matrices into `data/ect/`, and writes
    `lamina_base`-anchored 120-vertex contours into `data/contours/`.
===============================================================================
"""

from __future__ import annotations

import logging
import math
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

import cv2
import numpy as np

from scripts.vision.leaf_geometry_utils import (
    compute_lm3_shape_metrics,
    export_standardized_contour,
)
from scripts.vision.lm3_compat import normalize_lm3_keypoints_dict
from scripts.vision.lm3_data_loader import (
    DetectedInstance,
    LM3_PLANT_CLASSES,
    _CALIBRATED_SCALE_SOURCES,
    unscale_working_bbox_to_sheet,
)
from scripts.vision.step02_lm3_asset_utils import (
    _decode_working_polys_to_native_crop,
    _extract_ect_npy_from_h5,
    _materialize_mask_asset,
    _oriented_mask_filename,
    _safe_float,
)
from scripts.vision.step02_lm3_petiole_reconcile import (
    measure_petiole_polygon_arc_px,
    reconcile_lm3_native_petiole_and_blade,
)

logger = logging.getLogger("SegmentAndExtract")

_PLANT_NAME_TO_ID: Dict[str, int] = {v: k for k, v in LM3_PLANT_CLASSES.items()}
_ARCHIVAL_TAG_CLASSES: frozenset[str] = frozenset({
    "Label", "Barcode", "Colorcard", "Ruler", "Map", "Envelope", "Photo", "Attached_Item", "Weights"
})


def parcel_lm3_specimen_sheet(
    conn: sqlite3.Connection,
    spec_row: sqlite3.Row,
    catalog_number: str,
    image_path: Path,
    taxon: str,
    reports_dir: Path,
    output_dir: Path,
    *,
    ect_enabled: bool = True,
    ect_num_dirs: int = 360,
    ect_num_thetas: int = 32,
    ruler_override_px_mm: Optional[float] = None,
    ruler_override_source: Optional[str] = None,
) -> Dict[str, Any]:
    """Parcel all working-frame SQLite tables and `Leaf_Oriented` products for one `specimen` row."""
    sid = int(spec_row["specimen_id"])
    stem = str(spec_row["image_stem"])
    orig_w = int(spec_row["original_width"] or spec_row["width"] or 1)
    orig_h = int(spec_row["original_height"] or spec_row["height"] or 1)
    ws = float(spec_row["work_scale"] or 1.0)
    if not math.isfinite(ws) or ws <= 0.0:
        ws = 1.0

    cf_work = _safe_float(spec_row["cf_px_per_cm"])
    mp_work = _safe_float(spec_row["cf_px_per_cm_predicted_by_mp"])
    cf_src = str(spec_row["cf_source"] or "").strip()
    cal_set = {s.lower() for s in _CALIBRATED_SCALE_SOURCES}

    pixels_per_mm: Optional[float] = None
    is_calibrated_mm = False
    if cf_work is not None and cf_work > 0.0 and cf_src.lower() in cal_set:
        pixels_per_mm = (cf_work / 10.0) / ws
        is_calibrated_mm = True
    elif ruler_override_px_mm is not None and ruler_override_px_mm > 0.0:
        ov_src = str(ruler_override_source or "measured_from_ruler").strip()
        pixels_per_mm, cf_src = float(ruler_override_px_mm), ov_src
        is_calibrated_mm = ov_src.lower() in cal_set
    elif (cf_work is not None and cf_work > 0.0) or (mp_work is not None and mp_work > 0.0):
        raw_mp = cf_work if (cf_work is not None and cf_work > 0.0) else mp_work
        pixels_per_mm = (float(raw_mp) / 10.0) / ws if raw_mp is not None else None
        cf_src = cf_src or "predicted_from_megapixels"
        is_calibrated_mm = False
    else:
        cf_src = "uncalibrated"

    archival_boxes: List[Tuple[Tuple[int, int, int, int], str, float]] = []
    for a_r in conn.execute(
        "SELECT cls_name, conf, x1, y1, x2, y2 FROM archival_detection WHERE specimen_id = ? AND suppressed = 0",
        (sid,),
    ).fetchall():
        c_nm = str(a_r["cls_name"] or "")
        if c_nm in _ARCHIVAL_TAG_CLASSES:
            b_nat = unscale_working_bbox_to_sheet(
                (a_r["y1"] or 0.0, a_r["x1"] or 0.0, a_r["y2"] or 0.0, a_r["x2"] or 0.0), ws, (orig_h, orig_w)
            )
            archival_boxes.append((b_nat, c_nm, float(a_r["conf"] or 0.0)))

    det_boxes_work: Dict[int, Tuple[float, float, float, float]] = {}
    det_cls_id_map: Dict[int, int] = {}
    root_detections: List[Tuple[int, int, int, int]] = []
    root_detections_conf: List[Tuple[Tuple[int, int, int, int], float]] = []
    capitulum_detections: List[Tuple[Tuple[int, int, int, int], Optional[np.ndarray], float, int]] = []
    upper_cauline_pts: List[Tuple[float, float]] = []

    for p_r in conn.execute(
        "SELECT detection_id, cls_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE specimen_id = ? AND suppressed = 0",
        (sid,),
    ).fetchall():
        did = int(p_r["detection_id"])
        c_name = str(p_r["cls_name"] or "")
        cid = _PLANT_NAME_TO_ID.get(c_name, int(p_r["cls_id"] or 0))
        wx1, wy1, wx2, wy2 = float(p_r["x1"] or 0), float(p_r["y1"] or 0), float(p_r["x2"] or 0), float(p_r["y2"] or 0)
        det_boxes_work[did] = (wx1, wy1, wx2, wy2)
        det_cls_id_map[did] = cid
        b_sheet = unscale_working_bbox_to_sheet((wy1, wx1, wy2, wx2), ws, (orig_h, orig_w))
        conf_p = float(p_r["conf"] or 0.0)
        if cid == 7 or c_name == "Roots":
            root_detections.append(b_sheet)
            root_detections_conf.append((b_sheet, conf_p))
        elif cid in (2, 3, 4, 5, 6):
            capitulum_detections.append((b_sheet, None, conf_p, cid))
        elif cid == 1:
            cy_b = 0.5 * float(b_sheet[0] + b_sheet[2])
            if cy_b < 0.42 * float(orig_h):
                upper_cauline_pts.append((0.5 * float(b_sheet[1] + b_sheet[3]), cy_b))

    spec_mask_sheet: Optional[np.ndarray] = None
    sm_row = conn.execute("SELECT mask_path FROM specimen_mask WHERE specimen_id = ?", (sid,)).fetchone()
    if sm_row is not None and sm_row["mask_path"] and Path(str(sm_row["mask_path"])).is_file():
        sm_raw = cv2.imread(str(sm_row["mask_path"]), cv2.IMREAD_GRAYSCALE)
        if sm_raw is not None and sm_raw.size > 0:
            sm_u8 = np.where(sm_raw > 0, 255, 0).astype(np.uint8)
            if sm_u8.shape[:2] != (orig_h, orig_w):
                sm_u8 = cv2.resize(sm_u8, (orig_w, orig_h), interpolation=cv2.INTER_NEAREST)
            spec_mask_sheet = sm_u8

    morph_by_leaf = {int(r["leaf_id"]): r for r in conn.execute("SELECT * FROM leaf_morphology WHERE specimen_id = ?", (sid,)).fetchall()}
    pet_by_leaf = {int(r["leaf_id"]): r for r in conn.execute("SELECT * FROM leaf_petiole WHERE specimen_id = ?", (sid,)).fetchall()}
    bsym_by_leaf = {int(r["leaf_id"]): r for r in conn.execute("SELECT * FROM bilateral_symmetry WHERE specimen_id = ?", (sid,)).fetchall()}
    ect_by_leaf = {int(r["leaf_id"]): r for r in conn.execute("SELECT * FROM leaf_ect WHERE specimen_id = ?", (sid,)).fetchall()}
    has_gi_tbl = conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='leaf_green_index'").fetchone() is not None
    gi_by_leaf = (
        {int(r["leaf_id"]): r for r in conn.execute("SELECT * FROM leaf_green_index WHERE specimen_id = ?", (sid,)).fetchall()}
        if has_gi_tbl else {}
    )
    lmeas_by_det_inst = {
        (int(r["detection_id"]), int(r["instance_index"] or 0)): r
        for r in conn.execute("SELECT * FROM leaf_landmark_measurement WHERE specimen_id = ?", (sid,)).fetchall()
    }
    kpts_sheet_by_det_inst: Dict[Tuple[int, int], Dict[str, Tuple[float, float, float]]] = {}
    for lr in conn.execute(
        "SELECT detection_id, instance_index, kpt_name, x, y, conf FROM leaf_landmark WHERE specimen_id = ?", (sid,)
    ).fetchall():
        if lr["x"] is not None and lr["y"] is not None:
            d_key = (int(lr["detection_id"]), int(lr["instance_index"] or 0))
            kpts_sheet_by_det_inst.setdefault(d_key, {})[str(lr["kpt_name"])] = (
                float(lr["x"]) / ws, float(lr["y"]) / ws, float(lr["conf"] or 0.0),
            )

    seg_rows = conn.execute(
        "SELECT * FROM leaf_segmentation WHERE specimen_id = ? ORDER BY detection_id, instance_index, leaf_id", (sid,)
    ).fetchall()
    polys_by_grp: Dict[Tuple[int, str], List[str]] = {}
    primary_leaf_by_det: Dict[int, sqlite3.Row] = {}
    leaf_ring_counts: Dict[int, int] = {}
    for sr in seg_rows:
        cls_s, did_s = str(sr["cls_name"] or ""), int(sr["detection_id"])
        if str(sr["mask_format"] or "polygon_xy") == "polygon_xy" and sr["mask_data"]:
            polys_by_grp.setdefault((did_s, cls_s), []).append(str(sr["mask_data"]))
        if cls_s == "Leaf":
            leaf_ring_counts[did_s] = leaf_ring_counts.get(did_s, 0) + 1
            if did_s not in primary_leaf_by_det or int(sr["instance_index"] or 0) == 0:
                primary_leaf_by_det[did_s] = sr
    leaf_seg_rows: List[sqlite3.Row] = list(primary_leaf_by_det.values())

    oriented_mask_dir = reports_dir / "Leaf_Oriented" / "Lamina_Mask"
    parceled_leaves: List[Dict[str, Any]] = []
    contours_by_leaf: Dict[int, List[List[float]]] = {}

    for out_idx, lsr in enumerate(leaf_seg_rows, 1):
        lm3_lid, did, inst_i = int(lsr["leaf_id"]), int(lsr["detection_id"]), int(lsr["instance_index"] or 0)
        cbox_w = det_boxes_work.get(
            did, (float(lsr["bbox_x1"] or 0.0), float(lsr["bbox_y1"] or 0.0), float(lsr["bbox_x2"] or 1.0), float(lsr["bbox_y2"] or 1.0)),
        )
        sil_u8, mask_origin, crop_bbox_sheet = _decode_working_polys_to_native_crop(polys_by_grp.get((did, "Leaf"), []), cbox_w, ws, (orig_h, orig_w))
        hole_u8, _, _ = _decode_working_polys_to_native_crop(polys_by_grp.get((did, "Hole"), []), cbox_w, ws, (orig_h, orig_w))
        pet_u8, _, _ = _decode_working_polys_to_native_crop(polys_by_grp.get((did, "Petiole"), []), cbox_w, ws, (orig_h, orig_w))
        lam_native_u8 = np.where((sil_u8 > 0) & (hole_u8 == 0), 255, 0).astype(np.uint8)
        if int(np.count_nonzero(lam_native_u8)) <= 0:
            continue

        ys_m, xs_m = np.where(lam_native_u8 > 0)
        ox, oy = mask_origin
        leaf_bbox_sheet = (oy + int(ys_m.min()), ox + int(xs_m.min()), min(orig_h, oy + int(ys_m.max()) + 1), min(orig_w, ox + int(xs_m.max()) + 1))

        m_row, p_row, b_row, e_row = morph_by_leaf.get(lm3_lid), pet_by_leaf.get(lm3_lid), bsym_by_leaf.get(lm3_lid), ect_by_leaf.get(lm3_lid)
        lm_meas = lmeas_by_det_inst.get((did, inst_i)) or lmeas_by_det_inst.get((did, 0))
        raw_kps_sheet = kpts_sheet_by_det_inst.get((did, inst_i)) or kpts_sheet_by_det_inst.get((did, 0))
        norm_kps_local = normalize_lm3_keypoints_dict(raw_kps_sheet, offset_xy=(float(ox), float(oy))) if raw_kps_sheet else {}
        norm_kps_sheet = normalize_lm3_keypoints_dict(raw_kps_sheet) if raw_kps_sheet else {}

        ori_ok = bool(m_row["oriented_leaf_success"]) if (m_row is not None and m_row["oriented_leaf_success"] is not None) else False
        angle_cw = _safe_float(m_row["oriented_leaf_rotation_angle_degreesCW"]) if m_row is not None else None
        ori_png = (oriented_mask_dir / _oriented_mask_filename(stem, cbox_w, "lamina")) if (ori_ok and inst_i == 0) else None
        mask_path_str, persisted_mask_u8, is_upright = _materialize_mask_asset(ori_png, lam_native_u8, catalog_number, out_idx, output_dir)

        ori_pts: Dict[str, Tuple[float, float]] = {}
        if b_row is not None and is_upright:
            bx_o, by_o = _safe_float(b_row["base_x"]), _safe_float(b_row["base_y"])
            tx_o, ty_o = _safe_float(b_row["tip_x"]), _safe_float(b_row["tip_y"])
            mw_b = _safe_float(b_row["mask_w"]) or persisted_mask_u8.shape[1]
            mh_b = _safe_float(b_row["mask_h"]) or persisted_mask_u8.shape[0]
            sx_o, sy_o = float(persisted_mask_u8.shape[1]) / max(float(mw_b), 1.0), float(persisted_mask_u8.shape[0]) / max(float(mh_b), 1.0)
            if bx_o is not None and by_o is not None:
                ori_pts["lamina_base"] = (bx_o * sx_o, by_o * sy_o)
            if tx_o is not None and ty_o is not None:
                ori_pts["lamina_tip"] = (tx_o * sx_o, ty_o * sy_o)

        c_res = export_standardized_contour(
            persisted_mask_u8, catalog_number, out_idx, output_dir,
            petiole_attachment_pt=ori_pts.get("lamina_base"), p_apex_pt=ori_pts.get("lamina_tip"),
            keypoints_31=(None if is_upright else norm_kps_local), return_coords=True, already_oriented=is_upright,
        )
        contour_path_str, c_xy = c_res if isinstance(c_res, tuple) else (c_res, None)
        if c_xy:
            if is_upright and ws > 0.0 and abs(ws - 1.0) > 1e-4:
                inv_ws = 1.0 / float(ws)
                c_xy = [[round(float(pt[0]) * inv_ws, 3), round(float(pt[1]) * inv_ws, 3)] for pt in c_xy]
                if contour_path_str and Path(contour_path_str).is_file():
                    np.savetxt(contour_path_str, np.asarray(c_xy, dtype=np.float64), delimiter=",", header="x,y", comments="", fmt="%.3f")
            contours_by_leaf[out_idx] = c_xy

        ect_path_str: Optional[str] = None
        if ect_enabled:
            ect_out = output_dir / "ect" / f"{catalog_number}_leaf{out_idx}_ect.npy"
            h5_p = str(e_row["h5_path"]) if (e_row is not None and e_row["h5_path"]) else None
            ect_path_str = _extract_ect_npy_from_h5(h5_p, persisted_mask_u8, ect_out, num_thresh=ect_num_thetas, num_dirs=ect_num_dirs, already_oriented=is_upright)

        shape_fb = compute_lm3_shape_metrics(persisted_mask_u8 if is_upright else lam_native_u8)
        lam_excl_w = _safe_float(m_row["lamina_area_excl_holes_px"]) if m_row is not None else None
        lam_incl_w = _safe_float(m_row["lamina_area_incl_holes_px"]) if m_row is not None else _safe_float(lsr["area_px"])
        hole_w = _safe_float(m_row["lamina_hole_area_px"]) if m_row is not None else 0.0
        area_px_native = (lam_excl_w / (ws * ws)) if (lam_excl_w is not None and lam_excl_w > 0.0) else float(np.count_nonzero(lam_native_u8))
        area_mm2 = (area_px_native / (pixels_per_mm * pixels_per_mm)) if (is_calibrated_mm and pixels_per_mm) else np.nan
        hole_frac = (float(hole_w or 0.0) / max(float(lam_incl_w or 1.0), 1.0)) if lam_incl_w else 0.0

        sol_v = (_safe_float(b_row["solidity"]) if b_row is not None else None) or (_safe_float(m_row["convexity"]) if m_row is not None else None)
        circ_v = _safe_float(m_row["circularity"]) if m_row is not None else None

        bl_w = _safe_float(lm_meas["lamina_tip_base_length"]) if lm_meas is not None else None
        bw_w = _safe_float(lm_meas["leaf_width"]) if lm_meas is not None else None
        bw_px = (bw_w / ws) if (bw_w is not None and bw_w > 0.0) else None
        span_l_px: Optional[float] = None
        if is_upright:
            ys_u, xs_u = np.where(persisted_mask_u8 > 0)
            if ys_u.size > 0:
                span_l_px = float(ys_u.max() - ys_u.min() + 1) / ws
                bw_px = bw_px if (bw_px is not None and bw_px > 0.0) else (float(xs_u.max() - xs_u.min() + 1) / ws)
        else:
            span_l_px = float(ys_m.max() - ys_m.min() + 1)
            bw_px = bw_px or float(xs_m.max() - xs_m.min() + 1)

        pw_w = _safe_float(p_row["width_px"]) if p_row is not None else None
        lp_len_w = _safe_float(p_row["length_px"]) if p_row is not None else None
        lp_touch = int(p_row["touches_leaf"]) if (p_row is not None and "touches_leaf" in p_row.keys() and p_row["touches_leaf"] is not None) else 1
        lm_tr_w = _safe_float(lm_meas["petiole_trace_length"]) if lm_meas is not None else None
        pose7_pts = [(norm_kps_sheet[k][0], norm_kps_sheet[k][1]) for k in ("lamina_base", "petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip") if k in norm_kps_sheet and float(norm_kps_sheet[k][2]) >= 0.25]
        pose7_px = float(sum(math.hypot(pose7_pts[i + 1][0] - pose7_pts[i][0], pose7_pts[i + 1][1] - pose7_pts[i][1]) for i in range(len(pose7_pts) - 1))) if len(pose7_pts) >= 2 else None
        pet_poly_px = measure_petiole_polygon_arc_px(polys_by_grp.get((did, "Petiole"), []), work_scale=ws)
        pt_kp_s = norm_kps_sheet.get("petiole_tip") or norm_kps_sheet.get("lamina_base")
        pt_work = (float(pt_kp_s[0]) * ws, float(pt_kp_s[1]) * ws) if (pt_kp_s is not None and float(pt_kp_s[2]) >= 0.25) else None
        pet_rec = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=lp_len_w, lp_touches_leaf=lp_touch, lm_pet_trace_work=lm_tr_w, lm_blade_len_work=bl_w,
            pose7_px_native=pose7_px, pet_poly_px_native=pet_poly_px, leaf_mask_span_px_native=span_l_px,
            det_bbox_work=cbox_w, pet_tip_work=pt_work, work_scale=ws,
        )
        pl_px, bl_px = pet_rec["petiole_length_px"], pet_rec["blade_length_px"] or span_l_px
        ar_val = (bl_px / max(bw_px, 1e-6)) if (bl_px and bw_px) else float(shape_fb["aspect_ratio"])
        pw_px = (pw_w / ws) if (pw_w is not None and pw_w > 0.0) else None
        pw_mm = (pw_px / pixels_per_mm) if (pw_px is not None and is_calibrated_mm and pixels_per_mm) else None
        has_pet_mask_native = bool(pet_rec["has_native_petiole_mask"] or int(np.count_nonzero(pet_u8)) > 0)

        base_ang = _safe_float(lm_meas["base_angle"]) if lm_meas is not None else None
        apex_ang = _safe_float(lm_meas["apex_angle"]) if lm_meas is not None else None
        lam_curv = _safe_float(lm_meas["lamina_curvature"]) if lm_meas is not None else None
        lam_tr_w = _safe_float(lm_meas["lamina_trace_length"]) if lm_meas is not None else None
        lam_tr_px = (lam_tr_w / ws) if (lam_tr_w is not None and lam_tr_w > 0.0) else np.nan
        mid_deg = float((((-90.0 - float(angle_cw)) + 180.0) % 360.0) - 180.0) if angle_cw is not None else 0.0

        inst_obj = DetectedInstance(
            catalog_number=catalog_number, leaf_id=out_idx, bbox=leaf_bbox_sheet, mask=lam_native_u8,
            score=float(lsr["conf"] or 0.9), class_id=det_cls_id_map.get(did, 0),
            solidity=float(sol_v if sol_v is not None else shape_fb["solidity"]),
            midrib_angle_deg=mid_deg, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm,
            crop_offset=(crop_bbox_sheet[1], crop_bbox_sheet[0]), mask_origin=mask_origin,
            trim_meta={
                "petiole_length_px": pl_px, "geodesic_petiole_skeleton_px": pl_px or 0.0,
                "base_angle_deg": base_ang if base_ang is not None else np.nan,
                "apex_angle_deg": apex_ang if apex_ang is not None else np.nan,
                "lamina_curvature": lam_curv if lam_curv is not None else np.nan,
                "lamina_trace_length_px": lam_tr_px,
                "is_crop_clipped": bool(b_row["truncated"]) if (b_row is not None and b_row["truncated"] is not None) else False,
                "is_geometric_fallback_pose": not bool(norm_kps_sheet),
            },
            circularity=float(circ_v if circ_v is not None else shape_fb["circularity"]),
            extent=float(shape_fb["extent"]), aspect_ratio=float(ar_val), area_mm2=float(area_mm2),
            mask_path=mask_path_str, contour_path=contour_path_str,
            petiole_mask=(pet_u8 if int(np.count_nonzero(pet_u8)) > 0 else None),
            hole_mask=(hole_u8 if int(np.count_nonzero(hole_u8)) > 0 else None),
            keypoints_31=(norm_kps_sheet if norm_kps_sheet else None), work_scale=ws, cf_source=cf_src,
            archetype_score=float(_safe_float(b_row["archetype_score"]) or 0.0) if b_row is not None else 0.0,
            petiole_width_px=pw_px, petiole_width_mm=pw_mm, blade_length_px=bl_px, blade_width_px=bw_px,
            ect_path=ect_path_str,
            base_angle_deg=float(base_ang) if base_ang is not None else np.nan,
            apex_angle_deg=float(apex_ang) if apex_ang is not None else np.nan,
            lamina_curvature=float(lam_curv) if lam_curv is not None else np.nan,
            lamina_trace_length_px=float(lam_tr_px),
            has_native_petiole_mask=has_pet_mask_native,
        )
        g_row = gi_by_leaf.get(lm3_lid)
        gi_used = _safe_float(g_row["used_frac"]) if (g_row is not None and "used_frac" in g_row.keys()) else None
        bs_sin = _safe_float(b_row["sinuosity"]) if (b_row is not None and "sinuosity" in b_row.keys()) else None
        inst_obj.bilateral_dice = float(_safe_float(b_row["dice"]) if (b_row is not None and _safe_float(b_row["dice"]) is not None) else 1.0)  # type: ignore[attr-defined]
        inst_obj.si_a = float(_safe_float(b_row["si_a"]) if (b_row is not None and _safe_float(b_row["si_a"]) is not None) else 0.0)  # type: ignore[attr-defined]
        inst_obj.lm3_gates_pass = bool(b_row["gates_pass"]) if (b_row is not None and b_row["gates_pass"] is not None) else bool(ori_ok)  # type: ignore[attr-defined]
        inst_obj.lm3_used_frac = float(gi_used) if gi_used is not None else np.nan  # type: ignore[attr-defined]
        inst_obj.lm3_sinuosity = float(bs_sin) if bs_sin is not None else np.nan  # type: ignore[attr-defined]
        inst_obj.n_lamina_components = max(1, int(lsr["num_parts"] or 1), leaf_ring_counts.get(did, 1))  # type: ignore[attr-defined]
        inst_obj.hole_area_frac = round(float(hole_frac), 4)  # type: ignore[attr-defined]

        parceled_leaves.append({
            "inst": inst_obj, "persisted_mask_u8": persisted_mask_u8, "ori_pts_map": ori_pts,
            "is_upright_mask": is_upright, "area_px_native": float(area_px_native),
            "petiole_length_px_native": pl_px, "norm_kps_local": norm_kps_local,
        })

    return {
        "catalogNumber": catalog_number, "image_path": image_path, "taxon": taxon,
        "sheet_h": orig_h, "sheet_w": orig_w, "work_scale": ws,
        "pixels_per_mm": pixels_per_mm, "is_calibrated_mm": is_calibrated_mm, "cf_source": cf_src,
        "archival_boxes": archival_boxes, "root_detections": root_detections, "root_detections_conf": root_detections_conf,
        "capitulum_detections": capitulum_detections, "upper_cauline_pts": upper_cauline_pts,
        "spec_mask_sheet": spec_mask_sheet, "parceled_leaves": parceled_leaves, "contours_by_leaf": contours_by_leaf,
    }


def iter_parceled_lm3_project_db(
    lm3_db_path: Path, reports_dir: Path, stem_to_meta: Mapping[str, Mapping[str, str]], output_dir: Path,
    *, ect_enabled: bool = True, ect_num_dirs: int = 360, ect_num_thetas: int = 32, ruler_calibrations: Optional[Any] = None,
):
    """Stream `(catalog_number, sheet_parcel_or_none, failure_or_none)` one sheet at a time with O(1) RAM."""
    invalid_dir = lm3_db_path.parent / "INVALID"
    conn = sqlite3.connect(f"file:{lm3_db_path.resolve()}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        spec_by_stem = {str(r["image_stem"]): r for r in conn.execute("SELECT * FROM specimen").fetchall()}
        r_sources = getattr(ruler_calibrations, "sources", {}) if ruler_calibrations is not None else {}
        for stem, meta in stem_to_meta.items():
            cat, img_p, taxon = str(meta["catalogNumber"]), Path(str(meta["image_path"])), str(meta.get("taxon", ""))
            s_row = spec_by_stem.get(stem)
            if s_row is None:
                q_files = list(invalid_dir.glob(f"{stem}_*.txt")) if invalid_dir.is_dir() else []
                q_detail = q_files[0].read_text(encoding="utf-8").strip() if q_files else "Quarantined or skipped during LeafMachine3 ingest."
                yield cat, None, {"catalogNumber": cat, "image_path": str(img_p), "failure_reason": "CORRUPT_IMAGE", "details": q_detail}
                continue
            ov_px = ruler_calibrations.get(cat) if isinstance(ruler_calibrations, Mapping) else None
            ov_src = r_sources.get(cat) if isinstance(r_sources, Mapping) else None
            yield cat, parcel_lm3_specimen_sheet(
                conn, s_row, catalog_number=cat, image_path=img_p, taxon=taxon, reports_dir=reports_dir, output_dir=output_dir,
                ect_enabled=ect_enabled, ect_num_dirs=ect_num_dirs, ect_num_thetas=ect_num_thetas,
                ruler_override_px_mm=ov_px, ruler_override_source=ov_src,
            ), None
    finally:
        conn.close()


def parcel_lm3_project_db(
    lm3_db_path: Path, reports_dir: Path, stem_to_meta: Mapping[str, Mapping[str, str]], output_dir: Path,
    *, ect_enabled: bool = True, ect_num_dirs: int = 360, ect_num_thetas: int = 32, ruler_calibrations: Optional[Any] = None,
) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]]]:
    """Read `<run_name>.sqlite` read-only and parcel all staged specimens."""
    parceled_by_cat: Dict[str, Dict[str, Any]] = {}
    quarantine_failures: List[Dict[str, Any]] = []
    for cat, parcel, qf in iter_parceled_lm3_project_db(
        lm3_db_path, reports_dir, stem_to_meta, output_dir, ect_enabled=ect_enabled,
        ect_num_dirs=ect_num_dirs, ect_num_thetas=ect_num_thetas, ruler_calibrations=ruler_calibrations,
    ):
        if qf is not None:
            quarantine_failures.append(qf)
        elif parcel is not None:
            parceled_by_cat[cat] = parcel
    return parceled_by_cat, quarantine_failures


__all__ = ["parcel_lm3_specimen_sheet", "iter_parceled_lm3_project_db", "parcel_lm3_project_db"]
