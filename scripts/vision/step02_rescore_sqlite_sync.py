#!/usr/bin/env python3
"""
Step 02 rescore orchestration: per-voucher anatomical leaf-zone re-scoring,
atomic SQLite + CSV Tier A sync, and `rescore_tier_a_leaves_impl` for
`scripts/vision/rescore_step02_qc_and_zones.py`.
"""

from __future__ import annotations

import logging
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import PipelineConfig, resolve_max_workers
from scripts.core.db import get_db_connection
from scripts.core.io_utils import atomic_write_text
from scripts.vision.organ_crown_metrics import classify_leaf_zone_anatomical
from scripts.vision.step02_dissected_leaf_rescue import rescue_dissected_leaves_in_sqlite
from scripts.vision.step02_rescore_photometry import recompute_leaf_photometry_and_abaxial_flags
from scripts.vision.step02_rescore_workers import (
    _resolve_hook,
    run_leaf_qc_evaluation,
    run_ruler_calibration_backfill,
)
from scripts.vision.step02_rosette_crown_pose import reconstruct_rescore_leaf_pose_from_bbox
from scripts.vision.step02_scale_stature_rescue import (
    rezone_detached_vertical_cauline_shoots, sync_plant_individuals_scale_and_stature,
)

logger = logging.getLogger("RescoreStep02")
_ORIG_GLOBALS: Dict[str, Any] = {}

_SYNC_COLS: Tuple[str, ...] = (
    "plant_individual_id", "solidity", "circularity", "detector_class_id",
    "is_crop_clipped", "hole_area_frac", "enclosed_void_frac", "bilateral_lobe_symmetry",
    "efa_qc_pass", "ect_qc_pass", "qc_flag_reason", "leaf_zone", "leaf_zone_confidence",
    "dist_from_crown_norm", "pixels_per_mm", "is_calibrated_mm", "scale_source",
    "petiole_length_px", "petiole_to_blade_ratio",
    "area_mm2", "blade_length_mm", "blade_width_mm", "petiole_length_mm",
    "petiole_width_mm", "basal_cordate_index", "margin_serration_index",
    "margin_tooth_acuteness", "terminal_lobe_area_frac", "blade_cie_l_norm",
    "blade_cie_l_sd", "blade_cie_l_sheet_delta", "blade_cie_l_q85_sheet_delta",
    "basal_zone_cie_l_delta", "blade_cie_a_delta", "blade_cie_b_delta",
    "is_abaxial_pressed_leaf", "abaxial_cie_l_sheet_delta",
)
_STR_SYNC_COLS = frozenset({"qc_flag_reason", "leaf_zone", "scale_source"})
_BOOL_SYNC_COLS = frozenset({
    "is_crop_clipped", "bilateral_lobe_symmetry", "efa_qc_pass", "ect_qc_pass",
    "is_calibrated_mm", "is_abaxial_pressed_leaf",
})
_INT_SYNC_COLS = frozenset({"detector_class_id", "plant_individual_id"})
_NON_FLOAT_SYNC_COLS = _STR_SYNC_COLS | _BOOL_SYNC_COLS | _INT_SYNC_COLS

_EXTRACT_LEAVES_SQL = """
    SELECT el.*, pi.crown_x, pi.crown_y, pi.rosette_centroid_x, pi.rosette_centroid_y,
           pi.plant_height_px, pi.is_bent_stem, v.image_path,
           v.pixels_per_mm AS voucher_px_per_mm, v.is_calibrated_mm AS voucher_is_cal,
           COALESCE(vrp.capitula_count, vrp0.capitula_count, 0) AS eff_capitula_count
    FROM extracted_leaves el
    LEFT JOIN vouchers v ON v.catalogNumber = el.catalogNumber
    LEFT JOIN plant_individuals pi ON pi.catalogNumber = el.catalogNumber AND pi.plant_individual_id = el.plant_individual_id
    LEFT JOIN voucher_reproductive_phenology vrp ON vrp.catalogNumber = el.catalogNumber AND vrp.plant_individual_id = el.plant_individual_id
    LEFT JOIN voucher_reproductive_phenology vrp0 ON vrp0.catalogNumber = el.catalogNumber AND vrp0.plant_individual_id = 0
    ORDER BY el.catalogNumber, el.plant_individual_id, el.leaf_id;
"""

_UPDATE_EXTRACTED_LEAVES_SQL = """
    UPDATE extracted_leaves
    SET solidity = COALESCE(?, solidity), circularity = COALESCE(?, circularity),
        detector_class_id = ?, is_crop_clipped = ?, hole_area_frac = ?, enclosed_void_frac = ?,
        bilateral_lobe_symmetry = ?, efa_qc_pass = ?, ect_qc_pass = ?, qc_flag_reason = ?, leaf_zone = ?,
        leaf_zone_confidence = COALESCE(?, leaf_zone_confidence), dist_from_crown_norm = COALESCE(?, dist_from_crown_norm),
        pixels_per_mm = COALESCE(?, pixels_per_mm), is_calibrated_mm = ?,
        scale_source = CASE WHEN ? != '' THEN ? ELSE scale_source END,
        petiole_length_px = CASE WHEN ? = 1 THEN ? ELSE petiole_length_px END,
        petiole_to_blade_ratio = CASE WHEN ? = 1 THEN ? ELSE petiole_to_blade_ratio END,
        area_mm2 = CASE WHEN ? = 1 THEN ? ELSE NULL END, blade_length_mm = CASE WHEN ? = 1 THEN ? ELSE NULL END,
        blade_width_mm = CASE WHEN ? = 1 THEN ? ELSE NULL END, petiole_length_mm = CASE WHEN ? = 1 THEN ? ELSE NULL END,
        petiole_width_mm = CASE WHEN ? = 1 THEN ? ELSE NULL END,
        basal_cordate_index = COALESCE(?, basal_cordate_index), margin_serration_index = COALESCE(?, margin_serration_index),
        margin_tooth_acuteness = COALESCE(?, margin_tooth_acuteness), terminal_lobe_area_frac = COALESCE(?, terminal_lobe_area_frac),
        blade_cie_l_norm = CASE WHEN ? = 1 THEN NULL ELSE COALESCE(?, blade_cie_l_norm) END,
        blade_cie_l_sd = COALESCE(?, blade_cie_l_sd),
        blade_cie_l_sheet_delta = CASE WHEN ? = 1 THEN NULL ELSE COALESCE(?, blade_cie_l_sheet_delta) END,
        blade_cie_l_q85_sheet_delta = COALESCE(?, blade_cie_l_q85_sheet_delta),
        basal_zone_cie_l_delta = COALESCE(?, basal_zone_cie_l_delta),
        blade_cie_a_delta = COALESCE(?, blade_cie_a_delta), blade_cie_b_delta = COALESCE(?, blade_cie_b_delta),
        is_abaxial_pressed_leaf = ?, abaxial_cie_l_sheet_delta = ?
    WHERE catalogNumber = ? AND plant_individual_id = ? AND leaf_id = ?;
"""


def _opt_float(val: Any) -> Optional[float]:
    if val is None or pd.isna(val):
        return None
    fv = float(val)
    return fv if math.isfinite(fv) else None


def rescore_anatomical_leaf_zones(el_df: pd.DataFrame) -> List[Tuple[float, float, str, int]]:
    """Re-evaluate basal vs. cauline leaf zones and sibling half-fold screens per plant individual."""
    classify_zone = _resolve_hook("classify_leaf_zone_anatomical", classify_leaf_zone_anatomical, _ORIG_GLOBALS)
    crown_backfills: List[Tuple[float, float, str, int]] = []
    for (_cat, _pid), grp in el_df.groupby(["catalogNumber", "plant_individual_id"], sort=False):
        if len(grp) == 0:
            continue
        r0 = grp.iloc[0]
        cx_cr = float(r0["crown_x"]) if pd.notna(r0.get("crown_x")) else None
        cy_cr = float(r0["crown_y"]) if pd.notna(r0.get("crown_y")) else None
        if cx_cr is None or cy_cr is None:
            rx = float(r0["rosette_centroid_x"]) if pd.notna(r0.get("rosette_centroid_x")) else None
            ry = float(r0["rosette_centroid_y"]) if pd.notna(r0.get("rosette_centroid_y")) else None
            if rx is not None and ry is not None:
                cx_cr, cy_cr = rx, ry
                crown_backfills.append((cx_cr, cy_cr, str(_cat), int(_pid)))

        has_caps = int(r0.get("eff_capitula_count") or 0) > 0
        med_bld = float(grp["blade_length_px"].median()) if grp["blade_length_px"].notna().any() else 90.0
        has_ver_height = bool(pd.notna(r0.get("plant_height_px")) and float(r0["plant_height_px"]) > 20.0)
        p_height = float(r0["plant_height_px"]) if has_ver_height else (max(320.0, 3.8 * max(med_bld, 40.0)) if len(grp) >= 1 else None)
        cx_eval, cy_eval = (cx_cr if cx_cr is not None else 1500.0), (cy_cr if cy_cr is not None else 2200.0)

        # Reconstruct directional 2D anatomical frame across all plant individuals (>= 1 leaf)
        if len(grp) >= 1 and p_height is not None:
            leaf_recs: List[Dict[str, Any]] = []
            n_prox_pet = 0
            ys_box = [float(v) for v in pd.concat([grp.get("bbox_y1", pd.Series(dtype=float)), grp.get("bbox_y2", pd.Series(dtype=float))]).dropna()]
            xs_box = [float(v) for v in pd.concat([grp.get("bbox_x1", pd.Series(dtype=float)), grp.get("bbox_x2", pd.Series(dtype=float))]).dropna()]
            y_top_est = (min(ys_box) - 0.15 * max(med_bld, 60.0)) if ys_box else (cy_eval - p_height)
            top_x_cands: List[float] = []
            if ys_box:
                y_cut = min(ys_box) + 0.30 * max(max(ys_box) - min(ys_box), 1.0)
                for _, rl_x in grp.iterrows():
                    if pd.notna(rl_x.get("bbox_y1")) and float(rl_x["bbox_y1"]) <= y_cut and pd.notna(rl_x.get("bbox_x1")) and pd.notna(rl_x.get("bbox_x2")):
                        top_x_cands.append(0.5 * (float(rl_x["bbox_x1"]) + float(rl_x["bbox_x2"])))
            x_cap_est = float(np.median(top_x_cands)) if top_x_cands else (float(np.median(xs_box)) if xs_box else cx_eval)
            for _, r_l in grp.iterrows():
                rec_pose, is_prox = reconstruct_rescore_leaf_pose_from_bbox(r_l, int(_pid), cx_eval, cy_eval, p_height)
                if is_prox:
                    n_prox_pet += 1
                leaf_recs.append(rec_pose)
            has_rosette_root = bool(has_ver_height or (not has_caps and n_prox_pet >= 1) or n_prox_pet >= 2)
            inv_y = bool(ys_box and float(np.median(ys_box)) > cy_eval + 0.5 * max(med_bld, 40.0))
            cap_y = max(max(ys_box) + 0.15 * max(med_bld, 60.0), cy_eval + (1.00 if has_ver_height else 0.75) * p_height) if inv_y else min(y_top_est, cy_eval - (1.00 if has_ver_height else 0.75) * p_height)
            cap_box = [(cap_y - 20.0, x_cap_est - 20.0, cap_y + 20.0, x_cap_est + 20.0)] if has_caps else []
            root_box = [(cy_eval - 20.0, cx_eval - 20.0, cy_eval + 20.0, cx_eval + 20.0)] if has_rosette_root else []
            cr_pass = {int(_pid): (cx_eval, cy_eval)} if (has_rosette_root and cx_cr is not None and cy_cr is not None) else {}
            z_res = classify_zone(
                leaf_recs, crowns_by_pid=cr_pass, capitula_detections=cap_box,
                root_boxes=root_box, is_bent_stem=bool(int(r0.get("is_bent_stem") or 0)),
            )
            for idx_l, r_l in grp.iterrows():
                lid_i = int(r_l["leaf_id"])
                if lid_i in z_res:
                    lz_new, zc_new = str(z_res[lid_i]["leaf_zone"]), float(z_res[lid_i]["leaf_zone_confidence"])
                    if int(r_l.get("is_calibrated_mm") or 0) == 1 and pd.notna(r_l.get("blade_length_mm")) and 0.0 < float(r_l["blade_length_mm"]) < 6.0:
                        lz_new, zc_new = "cauline", max(zc_new if lz_new == "cauline" else 0.85, 0.85)
                        toks_m = [t for t in str(el_df.at[idx_l, "qc_flag_reason"]).split(";") if t and t != "PASS"]
                        if "MICRO_BRACT_OR_FRAGMENT" not in toks_m:
                            toks_m.append("MICRO_BRACT_OR_FRAGMENT")
                        el_df.at[idx_l, "efa_qc_pass"], el_df.at[idx_l, "ect_qc_pass"], el_df.at[idx_l, "qc_flag_reason"] = 0, 0, ";".join(toks_m)
                    el_df.at[idx_l, "leaf_zone"] = lz_new
                    el_df.at[idx_l, "leaf_zone_confidence"] = round(zc_new, 4)
                    el_df.at[idx_l, "dist_from_crown_norm"] = z_res[lid_i]["dist_from_crown_norm"]
                    p_px = _opt_float(el_df.at[idx_l, "petiole_length_px"]) if "petiole_length_px" in el_df.columns else None
                    p_mm = _opt_float(el_df.at[idx_l, "petiole_length_mm"]) if "petiole_length_mm" in el_df.columns else None
                    p_br = _opt_float(el_df.at[idx_l, "petiole_to_blade_ratio"]) if "petiole_to_blade_ratio" in el_df.columns else None
                    if lz_new == "basal" and any(v is not None and v <= 0.0 for v in (p_px, p_mm, p_br)):
                        for c_z in ("petiole_length_px", "petiole_length_mm", "petiole_to_blade_ratio"):
                            if c_z in el_df.columns:
                                el_df.at[idx_l, c_z] = np.nan
                    elif lz_new == "cauline" and p_px is None and p_br is None:
                        if "petiole_length_px" in el_df.columns:
                            el_df.at[idx_l, "petiole_length_px"] = 0.0
                        if "petiole_to_blade_ratio" in el_df.columns:
                            el_df.at[idx_l, "petiole_to_blade_ratio"] = 0.0
                        if "petiole_length_mm" in el_df.columns:
                            el_df.at[idx_l, "petiole_length_mm"] = 0.0 if int(el_df.at[idx_l, "is_calibrated_mm"] or 0) == 1 else np.nan

        # Whole-plant sibling aspect-ratio taco-fold screen across both basal and cauline zones
        grp_after = el_df.loc[grp.index]
        if len(grp_after) >= 3:
            clean_ref = grp_after[(grp_after["efa_qc_pass"] == 1) & (grp_after["leaf_zone"].astype(str).str.lower() == "basal")]
            if len(clean_ref) < 2:
                clean_ref = grp_after[grp_after["efa_qc_pass"] == 1]
            ref_b = clean_ref if len(clean_ref) >= 2 else grp_after
            med_ar, med_area = float(ref_b["aspect_ratio"].median()), float(ref_b["area_px"].median())
            for idx_b, rb in grp_after.iterrows():
                if "_dissected_leaf_" in str(rb.get("mask_path") or ""):
                    continue
                ar_b = float(rb["aspect_ratio"]) if pd.notna(rb.get("aspect_ratio")) else med_ar
                area_b = float(rb["area_px"]) if pd.notna(rb.get("area_px")) else med_area
                rms_b, bd_b = float(rb["_min_rms"]), (float(rb["bilateral_dice"]) if pd.notna(rb.get("bilateral_dice")) else 1.0)
                lsd_b = float(rb["blade_cie_l_sd"]) if pd.notna(rb.get("blade_cie_l_sd")) else 0.0
                arch_b = float(rb["archetype_score"]) if pd.notna(rb.get("archetype_score")) else 1.0
                if ar_b > 1.85 * max(med_ar, 0.5) and area_b < 0.65 * max(med_area, 1.0) and ((np.isfinite(rms_b) and rms_b < 0.028) or bd_b < 0.78 or (lsd_b >= 4.8 and arch_b < 0.88)):
                    toks = [t for t in str(el_df.at[idx_b, "qc_flag_reason"]).split(";") if t and t != "PASS"]
                    if "LONGITUDINAL_MARGIN_CREASE" not in toks:
                        toks.append("LONGITUDINAL_MARGIN_CREASE")
                    el_df.at[idx_b, "efa_qc_pass"], el_df.at[idx_b, "ect_qc_pass"], el_df.at[idx_b, "qc_flag_reason"] = 0, 0, ";".join(toks)
    return crown_backfills


def persist_rescored_leaves_to_sqlite(
    conn: Any, el_df: pd.DataFrame, upd_photo: Dict[str, List[Optional[float]]],
    crown_backfills: List[Tuple[float, float, str, int]], ruler_cal_scales: Dict[str, float], unboxed_scales: Dict[str, float],
) -> None:
    """Persist rescored QC, traits, ruler scales, photometry, and leaf zones atomically to SQLite."""
    has_pet_px, has_pbr = int("petiole_length_px" in el_df.columns), int("petiole_to_blade_ratio" in el_df.columns)
    uncal_m = pd.to_numeric(el_df.get("is_calibrated_mm", 0), errors="coerce").fillna(0).astype(int) == 0
    if bool(uncal_m.any()):
        for c_mm in ("area_mm2", "blade_length_mm", "blade_width_mm", "petiole_length_mm", "petiole_width_mm"):
            if c_mm in el_df.columns:
                el_df.loc[uncal_m, c_mm] = np.nan
    sql_rows: List[Tuple[Any, ...]] = []
    for pos_i, (_, r_u) in enumerate(el_df.iterrows()):
        ss_val, is_abax_i, is_cal_i = str(r_u.get("scale_source") or ""), int(r_u.get("is_abaxial_pressed_leaf") or 0), int(r_u.get("is_calibrated_mm") or 0)
        sql_rows.append((
            _opt_float(r_u["solidity"]), _opt_float(r_u["circularity"]),
            int(r_u["detector_class_id"]), int(r_u["is_crop_clipped"]),
            float(r_u["hole_area_frac"]), float(r_u["enclosed_void_frac"]),
            int(r_u["bilateral_lobe_symmetry"]), int(r_u["efa_qc_pass"]), int(r_u.get("ect_qc_pass", r_u["efa_qc_pass"])),
            str(r_u["qc_flag_reason"]), str(r_u["leaf_zone"] or "basal"),
            _opt_float(r_u.get("leaf_zone_confidence")), _opt_float(r_u.get("dist_from_crown_norm")),
            _opt_float(r_u.get("pixels_per_mm")), is_cal_i, ss_val, ss_val,
            has_pet_px, _opt_float(r_u.get("petiole_length_px")), has_pbr, _opt_float(r_u.get("petiole_to_blade_ratio")),
            is_cal_i, _opt_float(r_u.get("area_mm2")), is_cal_i, _opt_float(r_u.get("blade_length_mm")),
            is_cal_i, _opt_float(r_u.get("blade_width_mm")), is_cal_i, _opt_float(r_u.get("petiole_length_mm")),
            is_cal_i, _opt_float(r_u.get("petiole_width_mm")), _opt_float(r_u.get("basal_cordate_index")),
            _opt_float(r_u.get("margin_serration_index")), _opt_float(r_u.get("margin_tooth_acuteness")), _opt_float(r_u.get("terminal_lobe_area_frac")),
            is_abax_i, _opt_float(upd_photo["blade_cie_l_norm"][pos_i]), _opt_float(upd_photo["blade_cie_l_sd"][pos_i]),
            is_abax_i, _opt_float(upd_photo["blade_cie_l_sheet_delta"][pos_i]), _opt_float(upd_photo["blade_cie_l_q85_sheet_delta"][pos_i]),
            _opt_float(upd_photo["basal_zone_cie_l_delta"][pos_i]), _opt_float(upd_photo["blade_cie_a_delta"][pos_i]), _opt_float(upd_photo["blade_cie_b_delta"][pos_i]),
            is_abax_i, _opt_float(r_u.get("abaxial_cie_l_sheet_delta")),
            str(r_u["catalogNumber"]), int(r_u["plant_individual_id"]), int(r_u["leaf_id"]),
        ))

    with conn:
        conn.executemany(_UPDATE_EXTRACTED_LEAVES_SQL, sql_rows)
        if crown_backfills:
            conn.executemany(
                "UPDATE plant_individuals SET crown_x = COALESCE(crown_x, ?), crown_y = COALESCE(crown_y, ?) "
                "WHERE catalogNumber = ? AND plant_individual_id = ?;",
                crown_backfills,
            )
        if ruler_cal_scales:
            v_cal_rows = [(float(px), str(cat)) for cat, px in ruler_cal_scales.items()]
            conn.executemany("UPDATE vouchers SET pixels_per_mm = ?, is_calibrated_mm = 1 WHERE catalogNumber = ?;", v_cal_rows)
        if unboxed_scales:
            v_rows = [(float(px), str(cat)) for cat, px in unboxed_scales.items() if cat not in ruler_cal_scales]
            if v_rows:
                conn.executemany("UPDATE vouchers SET pixels_per_mm = ?, is_calibrated_mm = 0 WHERE catalogNumber = ?;", v_rows)


def sync_rescored_csv_snapshots(
    el_df: pd.DataFrame, eff_manifest: Path, ruler_cal_scales: Dict[str, float], unboxed_scales: Dict[str, float]
) -> None:
    """Synchronize rescored voucher scale and leaf QC/zone columns into companion CSV snapshots."""
    log = _resolve_hook("logger", logger, _ORIG_GLOBALS)
    write_atomic = _resolve_hook("atomic_write_text", atomic_write_text, _ORIG_GLOBALS)

    active_cats = set(el_df["catalogNumber"].astype(str).str.strip().tolist()) if not el_df.empty else set()
    curated_csv = eff_manifest.parent / "curated_vouchers.csv"
    if (ruler_cal_scales or unboxed_scales or active_cats) and curated_csv.is_file() and curated_csv.stat().st_size > 0:
        c_df = pd.read_csv(curated_csv, low_memory=False)
        if "catalogNumber" in c_df.columns:
            c_keys = c_df["catalogNumber"].astype(str).str.strip()
            m_rc = c_keys.isin(ruler_cal_scales) if ruler_cal_scales else pd.Series(False, index=c_df.index)
            m_ub = ((~m_rc) & c_keys.isin(unboxed_scales)) if unboxed_scales else pd.Series(False, index=c_df.index)
            m_pass = (c_keys.isin(active_cats) & (c_df["qc_status"].astype(str).str.upper() == "FAILED_QC")) if "qc_status" in c_df.columns else pd.Series(False, index=c_df.index)
            if bool(m_rc.any() or m_ub.any() or m_pass.any()):
                if bool(m_pass.any()):
                    c_df.loc[m_pass, "qc_status"] = "PASS"
                    for f_col in ("failure_reason", "failure_details"):
                        if f_col in c_df.columns:
                            c_df.loc[m_pass, f_col] = np.nan
                if "pixels_per_mm" in c_df.columns and bool(m_rc.any() or m_ub.any()):
                    c_df["pixels_per_mm"] = pd.to_numeric(c_df["pixels_per_mm"], errors="coerce")
                    if bool(m_rc.any()):
                        c_df.loc[m_rc, "pixels_per_mm"] = c_keys.loc[m_rc].map(ruler_cal_scales).astype(float)
                    if bool(m_ub.any()):
                        c_df.loc[m_ub, "pixels_per_mm"] = c_keys.loc[m_ub].map(unboxed_scales).astype(float)
                for col_o, rc_v, ub_v in (("is_calibrated_mm", True, False), ("scale_source", "ruler_calibrated", "tick_lattice_unboxed")):
                    if col_o in c_df.columns and bool(m_rc.any() or m_ub.any()):
                        c_df[col_o] = c_df[col_o].astype(object)
                        if bool(m_rc.any()):
                            if col_o == "scale_source" and not el_df.empty and "scale_source" in el_df.columns:
                                ss_by_cat = el_df.groupby(el_df["catalogNumber"].astype(str).str.strip())["scale_source"].first().to_dict()
                                c_df.loc[m_rc, col_o] = c_keys.loc[m_rc].map(lambda k: ss_by_cat.get(k) or rc_v)
                            else:
                                c_df.loc[m_rc, col_o] = rc_v
                        if bool(m_ub.any()):
                            c_df.loc[m_ub, col_o] = ub_v
                write_atomic(curated_csv, c_df.to_csv(index=False))

    if eff_manifest.is_file() and eff_manifest.stat().st_size > 0:
        m_df = pd.read_csv(eff_manifest, low_memory=False)
        if {"catalogNumber", "leaf_id"}.issubset(m_df.columns):
            if "plant_individual_id" not in m_df.columns:
                m_df["plant_individual_id"] = 0
            m_cats = m_df["catalogNumber"].astype(str).str.strip().tolist()
            m_pids = pd.to_numeric(m_df["plant_individual_id"], errors="coerce").fillna(0).astype(int).tolist()
            m_lids = pd.to_numeric(m_df["leaf_id"], errors="coerce").fillna(0).astype(int).tolist()
            key_to_pos: Dict[Tuple[str, int, int], int] = {}
            cat_leaf_to_pos: Dict[Tuple[str, int], int] = {}
            for pos_m, (cm, pm, lm) in enumerate(zip(m_cats, m_pids, m_lids)):
                key_to_pos[(cm, pm, lm)] = pos_m
                cat_leaf_to_pos.setdefault((cm, lm), pos_m)
            for col_s in _SYNC_COLS:
                if col_s not in m_df.columns:
                    m_df[col_s] = (
                        "" if col_s in _STR_SYNC_COLS else
                        (col_s == "efa_qc_pass" if col_s in _BOOL_SYNC_COLS else (0 if col_s in _INT_SYNC_COLS else np.nan))
                    )
                elif col_s in _BOOL_SYNC_COLS:
                    s_b = m_df[col_s]
                    m_df[col_s] = (
                        s_b.astype(str).str.strip().str.lower().isin({"1", "1.0", "true", "t", "yes"})
                        if s_b.dtype == object else pd.to_numeric(s_b, errors="coerce").fillna(0).ne(0)
                    ).astype(bool)
                elif col_s in _INT_SYNC_COLS:
                    m_df[col_s] = pd.to_numeric(m_df[col_s], errors="coerce").fillna(0).astype(int)
                elif col_s in _STR_SYNC_COLS:
                    m_df[col_s] = m_df[col_s].fillna("").astype(str)
                elif col_s not in _NON_FLOAT_SYNC_COLS:
                    m_df[col_s] = pd.to_numeric(m_df[col_s], errors="coerce")
            u_cats = el_df["catalogNumber"].astype(str).str.strip().tolist()
            u_pids = pd.to_numeric(el_df["plant_individual_id"], errors="coerce").fillna(0).astype(int).tolist()
            u_lids = pd.to_numeric(el_df["leaf_id"], errors="coerce").fillna(0).astype(int).tolist()
            pos_to_src: Dict[int, int] = {}
            new_src_idx: List[int] = []
            for src_i, (cu, pu, lu) in enumerate(zip(u_cats, u_pids, u_lids)):
                mp = key_to_pos.get((cu, pu, lu), cat_leaf_to_pos.get((cu, lu)))
                if mp is not None:
                    pos_to_src[mp] = src_i
                else:
                    new_src_idx.append(src_i)
            if pos_to_src:
                dst_pos = np.fromiter(pos_to_src.keys(), dtype=np.intp, count=len(pos_to_src))
                src_pos = np.fromiter(pos_to_src.values(), dtype=np.intp, count=len(pos_to_src))
                for col_s in _SYNC_COLS:
                    col_loc = m_df.columns.get_loc(col_s)
                    if col_s in _BOOL_SYNC_COLS:
                        m_df.iloc[dst_pos, col_loc] = el_df[col_s].iloc[src_pos].astype(bool).to_numpy()
                    elif col_s in _INT_SYNC_COLS:
                        m_df.iloc[dst_pos, col_loc] = pd.to_numeric(el_df[col_s].iloc[src_pos], errors="coerce").fillna(0).astype(int).to_numpy()
                    elif col_s in _STR_SYNC_COLS:
                        m_df.iloc[dst_pos, col_loc] = el_df[col_s].iloc[src_pos].fillna("").astype(str).tolist()
                    elif col_s in el_df.columns:
                        m_df.iloc[dst_pos, col_loc] = pd.to_numeric(el_df[col_s].iloc[src_pos], errors="coerce").to_numpy(dtype=float)
            if new_src_idx:
                add_df = el_df.iloc[new_src_idx].reindex(columns=m_df.columns)
                for col_b in _BOOL_SYNC_COLS & set(add_df.columns):
                    add_df[col_b] = el_df[col_b].iloc[new_src_idx].astype(bool).to_numpy()
                m_df = pd.concat([m_df, add_df], ignore_index=True)
            write_atomic(eff_manifest, m_df.to_csv(index=False))
            log.info(f"Synchronized updated QC and zone columns to {eff_manifest}")


def rescore_tier_a_leaves_impl(
    db_path: Optional[Path] = None, data_dir: Optional[Path] = None, manifest_csv: Optional[Path] = None,
    segment_partial_leaves: Optional[bool] = None, recompute_photometry: bool = False,
    rescue_dissected_leaves: bool = True, workers: Optional[int] = None,
) -> Dict[str, int]:
    """Re-evaluates read-only leaf QC gates, Packera traits, ruler scales, dissected-leaf rescue, photometry, and zones."""
    proj_root, log = _resolve_hook("PROJECT_ROOT", PROJECT_ROOT, _ORIG_GLOBALS), _resolve_hook("logger", logger, _ORIG_GLOBALS)
    cfg_cls, resolve_wk = _resolve_hook("PipelineConfig", PipelineConfig, _ORIG_GLOBALS), _resolve_hook("resolve_max_workers", resolve_max_workers, _ORIG_GLOBALS)
    get_conn = _resolve_hook("get_db_connection", get_db_connection, _ORIG_GLOBALS)

    cfg = cfg_cls.from_yaml()
    eff_data_dir = (Path(data_dir) if data_dir is not None else (proj_root / "data")).resolve()
    eff_manifest = Path(manifest_csv).resolve() if manifest_csv is not None else (eff_data_dir / "tables" / "extracted_leaf_manifest.csv")
    seg_partial = bool(segment_partial_leaves) if segment_partial_leaves is not None else bool(getattr(cfg.segmentation, "segment_partial_leaves", False))
    n_workers = max(1, int(workers)) if (workers is not None and int(workers) >= 1) else resolve_wk(default=os.cpu_count() or 8, cap=64)

    conn = get_conn(db_path=db_path, init_schema=True)
    db_str = "" if db_path is None else str(db_path)
    can_reopen = (get_conn is get_db_connection) and (db_str != ":memory:") and ("mode=memory" not in db_str)
    try:
        n_resc_leaves, n_resc_vouchers = rescue_dissected_leaves_in_sqlite(conn, eff_data_dir, workers=n_workers) if rescue_dissected_leaves else (0, 0)
        el_df = pd.read_sql_query(_EXTRACT_LEAVES_SQL, conn)
        if el_df.empty:
            log.info("No rows in extracted_leaves to re-score.")
            return {"total": 0, "efa_qc_pass": 0, "flagged": 0, "basal": 0, "cauline": 0, "ruler_calibrated_vouchers": 0, "tick_lattice_unboxed_vouchers": 0, "photometry_recomputed": 0, "rescued_dissected_leaves": 0, "rescued_vouchers": 0}
        if can_reopen:
            conn.close()
            conn = None

        n_rows = len(el_df)
        ruler_cal_scales, unboxed_scales = run_ruler_calibration_backfill(el_df, eff_data_dir, n_workers)
        run_leaf_qc_evaluation(el_df, eff_data_dir, seg_partial, n_workers)
        crown_backfills = rescore_anatomical_leaf_zones(el_df)
        rezone_detached_vertical_cauline_shoots(el_df)
        upd_photo, n_photo_upd, n_sheet_delta_rec = recompute_leaf_photometry_and_abaxial_flags(el_df, eff_data_dir, recompute_photometry, n_workers)
        if conn is None:
            conn = get_conn(db_path=db_path, init_schema=False)
        persist_rescored_leaves_to_sqlite(conn, el_df, upd_photo, crown_backfills, ruler_cal_scales, unboxed_scales)
        sync_plant_individuals_scale_and_stature(conn, el_df, eff_data_dir)
        if can_reopen:
            conn.close()
            conn = None
        sync_rescored_csv_snapshots(el_df, eff_manifest, ruler_cal_scales, unboxed_scales)

        n_pass, n_bas = int((el_df["efa_qc_pass"] == 1).sum()), int((el_df["leaf_zone"].astype(str).str.lower() == "basal").sum())
        n_flag, n_caul = int(n_rows - n_pass), int((el_df["leaf_zone"].astype(str).str.lower() == "cauline").sum())
        log.info(f"Re-scored {n_rows} leaves: efa_qc_pass={n_pass}, flagged={n_flag}, basal={n_bas}, cauline={n_caul}, ruler_calibrated={len(ruler_cal_scales)}, rescued_dissected_leaves={n_resc_leaves}.")
        return {
            "total": n_rows, "efa_qc_pass": n_pass, "flagged": n_flag, "basal": n_bas, "cauline": n_caul,
            "ruler_calibrated_vouchers": len(ruler_cal_scales), "tick_lattice_unboxed_vouchers": len(unboxed_scales),
            "photometry_recomputed": n_photo_upd, "sheet_delta_recovered": n_sheet_delta_rec,
            "rescued_dissected_leaves": n_resc_leaves, "rescued_vouchers": n_resc_vouchers,
        }
    finally:
        if conn is not None:
            conn.close()


_ORIG_GLOBALS.update(globals())
