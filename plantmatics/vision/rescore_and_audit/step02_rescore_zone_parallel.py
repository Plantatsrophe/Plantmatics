#!/usr/bin/env python3
"""Parallel per-individual anatomical leaf-zone rescoring worker for Step 02 CPU rescoring."""

from __future__ import annotations

import math
import os
from concurrent.futures import ProcessPoolExecutor
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from plantmatics.vision.morphology.organ_crown_metrics import classify_leaf_zone_anatomical
from plantmatics.vision.morphology.step02_rosette_crown_pose import reconstruct_rescore_leaf_pose_from_bbox

_ZONE_COLS: Tuple[str, ...] = (
    "leaf_id", "crown_x", "crown_y", "rosette_centroid_x", "rosette_centroid_y",
    "eff_capitula_count", "plant_height_px", "is_bent_stem",
    "blade_length_px", "blade_width_px", "blade_length_mm",
    "petiole_length_px", "petiole_width_px", "petiole_length_mm", "petiole_to_blade_ratio",
    "cy_rel_plant_bbox", "dist_from_crown_norm",
    "bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2", "midrib_angle_deg",
    "basal_cordate_index", "bilateral_dice", "si_a", "lm3_gates_pass",
    "efa_qc_pass", "ect_qc_pass", "qc_flag_reason", "is_calibrated_mm",
    "leaf_zone", "leaf_zone_confidence", "aspect_ratio", "area_px",
    "_min_rms", "blade_cie_l_sd", "archetype_score", "mask_path",
)


def _opt_f(val: Any) -> Optional[float]:
    if val is None or pd.isna(val):
        return None
    fv = float(val)
    return fv if math.isfinite(fv) else None


def _opt_i(val: Any, default: int = 0) -> int:
    fv = _opt_f(val)
    return int(fv) if fv is not None else default


def _opt_s(val: Any, default: str = "") -> str:
    return default if (val is None or pd.isna(val)) else str(val)


def _init_zone_worker() -> None:
    for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "PLANTMATICS_IN_FORK_WORKER"):
        os.environ[_k] = "1"


def _rescore_zone_group_impl(
    task: Tuple[str, int, List[Any], List[Dict[str, Any]], Tuple[bool, bool, bool]],
    classify_zone: Callable[..., Any] = classify_leaf_zone_anatomical,
) -> Tuple[Optional[Tuple[float, float, str, int]], List[Tuple[Any, Dict[str, Any]]]]:
    """Re-evaluate anatomical leaf zones and sibling taco-fold screen for one `(catalogNumber, plant_individual_id)`."""
    cat_s, pid_i, row_indices, rows_d, (has_p_px, has_p_mm, has_p_br) = task
    if not rows_d:
        return None, []
    r0 = rows_d[0]
    crown_bf: Optional[Tuple[float, float, str, int]] = None
    cx_cr, cy_cr = _opt_f(r0.get("crown_x")), _opt_f(r0.get("crown_y"))
    if cx_cr is None or cy_cr is None:
        rx, ry = _opt_f(r0.get("rosette_centroid_x")), _opt_f(r0.get("rosette_centroid_y"))
        if rx is not None and ry is not None:
            cx_cr, cy_cr = rx, ry
            crown_bf = (cx_cr, cy_cr, cat_s, pid_i)

    has_caps = _opt_i(r0.get("eff_capitula_count"), 0) > 0
    bl_vals = [v for r in rows_d if (v := _opt_f(r.get("blade_length_px"))) is not None]
    med_bld = float(np.median(bl_vals)) if bl_vals else 90.0
    ph_raw = _opt_f(r0.get("plant_height_px"))
    has_ver_height = bool(ph_raw is not None and ph_raw > 20.0)
    p_height = ph_raw if has_ver_height else max(320.0, 3.8 * max(med_bld, 40.0))
    cx_eval = cx_cr if cx_cr is not None else 1500.0
    cy_eval = cy_cr if cy_cr is not None else 2200.0

    ys_box = [v for r in rows_d for k in ("bbox_y1", "bbox_y2") if (v := _opt_f(r.get(k))) is not None]
    xs_box = [v for r in rows_d for k in ("bbox_x1", "bbox_x2") if (v := _opt_f(r.get(k))) is not None]
    y_top_est = (min(ys_box) - 0.15 * max(med_bld, 60.0)) if ys_box else (cy_eval - p_height)
    top_x_cands: List[float] = []
    if ys_box:
        y_cut = min(ys_box) + 0.30 * max(max(ys_box) - min(ys_box), 1.0)
        for r in rows_d:
            by1, bx1, bx2 = _opt_f(r.get("bbox_y1")), _opt_f(r.get("bbox_x1")), _opt_f(r.get("bbox_x2"))
            if by1 is not None and by1 <= y_cut and bx1 is not None and bx2 is not None:
                top_x_cands.append(0.5 * (bx1 + bx2))
    x_cap_est = float(np.median(top_x_cands)) if top_x_cands else (float(np.median(xs_box)) if xs_box else cx_eval)

    leaf_recs: List[Dict[str, Any]] = []
    n_prox_pet = 0
    for r_l in rows_d:
        rec_pose, is_prox = reconstruct_rescore_leaf_pose_from_bbox(r_l, pid_i, cx_eval, cy_eval, p_height)
        n_prox_pet += int(is_prox)
        leaf_recs.append(rec_pose)

    has_rosette_root = bool(has_ver_height or (not has_caps and n_prox_pet >= 1) or n_prox_pet >= 2)
    inv_y = bool(ys_box and float(np.median(ys_box)) > cy_eval + 0.5 * max(med_bld, 40.0))
    scale_h = 1.00 if has_ver_height else 0.75
    cap_y = max(max(ys_box) + 0.15 * max(med_bld, 60.0), cy_eval + scale_h * p_height) if inv_y else min(y_top_est, cy_eval - scale_h * p_height)
    cap_box = [(cap_y - 20.0, x_cap_est - 20.0, cap_y + 20.0, x_cap_est + 20.0)] if has_caps else []
    root_box = [(cy_eval - 20.0, cx_eval - 20.0, cy_eval + 20.0, cx_eval + 20.0)] if has_rosette_root else []
    cr_pass = {pid_i: (cx_eval, cy_eval)} if (has_rosette_root and cx_cr is not None and cy_cr is not None) else {}
    z_res = classify_zone(leaf_recs, crowns_by_pid=cr_pass, capitula_detections=cap_box, root_boxes=root_box, is_bent_stem=bool(_opt_i(r0.get("is_bent_stem"), 0)))

    updates: List[Dict[str, Any]] = [{} for _ in rows_d]
    for pos_i, r_l in enumerate(rows_d):
        lid_i = _opt_i(r_l.get("leaf_id"), -1)
        if lid_i not in z_res:
            continue
        upd = updates[pos_i]
        lz_new, zc_new = str(z_res[lid_i]["leaf_zone"]), float(z_res[lid_i]["leaf_zone_confidence"])
        bl_mm = _opt_f(r_l.get("blade_length_mm"))
        if _opt_i(r_l.get("is_calibrated_mm"), 0) == 1 and bl_mm is not None and 0.0 < bl_mm < 6.0:
            lz_new, zc_new = "cauline", max(zc_new if lz_new == "cauline" else 0.85, 0.85)
            toks_m = [t for t in _opt_s(r_l.get("qc_flag_reason")).split(";") if t and t != "PASS"]
            if "MICRO_BRACT_OR_FRAGMENT" not in toks_m:
                toks_m.append("MICRO_BRACT_OR_FRAGMENT")
            upd.update({"efa_qc_pass": 0, "ect_qc_pass": 0, "qc_flag_reason": ";".join(toks_m)})
        upd.update({"leaf_zone": lz_new, "leaf_zone_confidence": round(zc_new, 4), "dist_from_crown_norm": z_res[lid_i]["dist_from_crown_norm"]})
        p_px = _opt_f(r_l.get("petiole_length_px")) if has_p_px else None
        p_mm = _opt_f(r_l.get("petiole_length_mm")) if has_p_mm else None
        p_br = _opt_f(r_l.get("petiole_to_blade_ratio")) if has_p_br else None
        if lz_new == "basal" and any(v is not None and v <= 0.0 for v in (p_px, p_mm, p_br)):
            for c_z, flg in (("petiole_length_px", has_p_px), ("petiole_length_mm", has_p_mm), ("petiole_to_blade_ratio", has_p_br)):
                if flg: upd[c_z] = np.nan
        elif lz_new == "cauline" and p_px is None and p_br is None:
            if has_p_px: upd["petiole_length_px"] = 0.0
            if has_p_br: upd["petiole_to_blade_ratio"] = 0.0
            if has_p_mm: upd["petiole_length_mm"] = 0.0 if _opt_i(r_l.get("is_calibrated_mm"), 0) == 1 else np.nan
        r_l.update(upd)

    if len(rows_d) >= 3:
        clean_b = [r for r in rows_d if _opt_i(r.get("efa_qc_pass"), 0) == 1 and _opt_s(r.get("leaf_zone")).lower() == "basal"]
        clean_ref = clean_b if len(clean_b) >= 2 else [r for r in rows_d if _opt_i(r.get("efa_qc_pass"), 0) == 1]
        ref_b = clean_ref if len(clean_ref) >= 2 else rows_d
        ar_refs = [v for r in ref_b if (v := _opt_f(r.get("aspect_ratio"))) is not None]
        area_refs = [v for r in ref_b if (v := _opt_f(r.get("area_px"))) is not None]
        med_ar = float(np.median(ar_refs)) if ar_refs else float("nan")
        med_area = float(np.median(area_refs)) if area_refs else float("nan")
        for pos_b, rb in enumerate(rows_d):
            if "_dissected_leaf_" in _opt_s(rb.get("mask_path")):
                continue
            ar_v = med_ar if (v := _opt_f(rb.get("aspect_ratio"))) is None else v
            area_v = med_area if (v := _opt_f(rb.get("area_px"))) is None else v
            rms_b = float("nan") if (v := _opt_f(rb.get("_min_rms"))) is None else v
            bd_b = 1.0 if (v := _opt_f(rb.get("bilateral_dice"))) is None else v
            lsd_b = 0.0 if (v := _opt_f(rb.get("blade_cie_l_sd"))) is None else v
            arch_b = 1.0 if (v := _opt_f(rb.get("archetype_score"))) is None else v
            if ar_v > 1.85 * max(med_ar, 0.5) and area_v < 0.65 * max(med_area, 1.0) and ((math.isfinite(rms_b) and rms_b < 0.028) or bd_b < 0.78 or (lsd_b >= 4.8 and arch_b < 0.88)):
                toks = [t for t in _opt_s(rb.get("qc_flag_reason")).split(";") if t and t != "PASS"]
                if "LONGITUDINAL_MARGIN_CREASE" not in toks:
                    toks.append("LONGITUDINAL_MARGIN_CREASE")
                updates[pos_b].update({"efa_qc_pass": 0, "ect_qc_pass": 0, "qc_flag_reason": ";".join(toks)})

    return crown_bf, [(idx_l, upd) for idx_l, upd in zip(row_indices, updates) if upd]


def _rescore_zone_group_worker(
    task: Tuple[str, int, List[Any], List[Dict[str, Any]], Tuple[bool, bool, bool]],
) -> Tuple[Optional[Tuple[float, float, str, int]], List[Tuple[Any, Dict[str, Any]]]]:
    return _rescore_zone_group_impl(task, classify_zone=classify_leaf_zone_anatomical)


def run_parallel_anatomical_leaf_zones(
    el_df: pd.DataFrame, *, classify_zone: Callable[..., Any] = classify_leaf_zone_anatomical,
    n_workers: int = 1, proc_pool: Any = ProcessPoolExecutor,
) -> List[Tuple[float, float, str, int]]:
    """Run anatomical leaf-zone rescoring across `(catalogNumber, plant_individual_id)` groups in parallel."""
    keep_cols = [c for c in _ZONE_COLS if c in el_df.columns]
    has_cols = ("petiole_length_px" in el_df.columns, "petiole_length_mm" in el_df.columns, "petiole_to_blade_ratio" in el_df.columns)
    tasks = [
        (str(cat_k), int(pid_k), grp.index.tolist(), grp[keep_cols].to_dict(orient="records"), has_cols)
        for (cat_k, pid_k), grp in el_df.groupby(["catalogNumber", "plant_individual_id"], sort=False)
        if len(grp) > 0
    ]
    if not tasks:
        return []
    use_par = (classify_zone is classify_leaf_zone_anatomical) and len(tasks) >= 32 and int(n_workers) > 1
    if use_par:
        eff_w = min(int(n_workers), len(tasks))
        pool_kw: Dict[str, Any] = {"max_workers": eff_w, **({"initializer": _init_zone_worker} if proc_pool is ProcessPoolExecutor else {})}
        with proc_pool(**pool_kw) as pool:
            results = list(pool.map(_rescore_zone_group_worker, tasks, chunksize=max(1, min(32, len(tasks) // (eff_w * 4) or 1))))
    else:
        results = [_rescore_zone_group_impl(t, classify_zone=classify_zone) for t in tasks]

    crown_backfills: List[Tuple[float, float, str, int]] = []
    for crown_bf, row_upds in results:
        if crown_bf is not None:
            crown_backfills.append(crown_bf)
        for idx_l, upd in row_upds:
            for k_u, v_u in upd.items():
                el_df.at[idx_l, k_u] = v_u
    return crown_backfills


__all__ = ["run_parallel_anatomical_leaf_zones"]
