#!/usr/bin/env python3
"""Step 02 reproductive capitula phenology routing, multi-ramet partitioning, and basal rosette stats."""

from __future__ import annotations

import math
from collections import defaultdict
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cv2
import numpy as np

from plantmatics.vision.sidecars.capitulum_phenology_classifier import classify_single_capitulum, classify_voucher_phenology
from plantmatics.vision.lm3.lm3_data_loader import DetectedInstance
from plantmatics.vision.sidecars.step02_capitulum_biomarkers_late import compute_capitulum_metrics
from plantmatics.vision.morphology.step02_photometry_corymb_utils import estimate_corymb_cluster_head_count


def summarize_repro_subset(
    catalog_number: str,
    cap_items_sub: List[Dict[str, Any]],
    pixels_per_mm: Optional[float],
    is_calibrated_mm: bool,
    sheet_h: int,
    sheet_w: int,
    pid_val: int = 0,
) -> Tuple[Dict[str, Any], int]:
    """Summarize involucre geometry and corymb head count for a voucher or plant individual."""
    valid_metrics_sub = [
        it["metrics"] for it in cap_items_sub
        if it.get("metrics") is not None and int(it.get("class_id", -1)) in (2, 4, 6)
    ]
    cluster_items_sub = [it for it in cap_items_sub if int(it.get("class_id", -1)) in (3, 5)]
    single_items_sub = [it for it in cap_items_sub if int(it.get("class_id", -1)) in (2, 4, 6)]
    extra_cluster_heads, _ = estimate_corymb_cluster_head_count(
        cluster_items_sub, single_items_sub,
        pixels_per_mm=pixels_per_mm if is_calibrated_mm else None,
        sheet_shape_hw=(sheet_h, sheet_w),
    )
    c_cnt = len(single_items_sub) + int(extra_cluster_heads)

    def _med_key(key: str) -> float:
        vals = [float(c[key]) for c in valid_metrics_sub if c.get(key) is not None and np.isfinite(float(c[key]))]
        return float(np.median(vals)) if vals else np.nan

    if valid_metrics_sub and int(c_cnt) >= 1:
        mh_px, mw_px = _med_key("involucre_height_px"), _med_key("involucre_width_px")
        mh_mm, mw_mm = _med_key("involucre_height_mm"), _med_key("involucre_width_mm")
        m_ar = _med_key("AR_inv")
        if (not np.isnan(mh_mm) and not (2.0 <= mh_mm <= 16.0)) or (not np.isnan(mw_mm) and not (1.5 <= mw_mm <= 18.0)) or (not np.isnan(m_ar) and not (0.35 <= m_ar <= 3.5)):
            mh_px = mw_px = mh_mm = mw_mm = m_ar = np.nan
    else:
        mh_px = mw_px = mh_mm = mw_mm = m_ar = np.nan

    rec = {
        "catalogNumber": catalog_number, "plant_individual_id": int(pid_val),
        "capitula_count": int(c_cnt), "corymb_head_count_est": int(extra_cluster_heads),
        "log1p_capitulum_count": round(math.log1p(int(c_cnt)), 5) if int(c_cnt) >= 1 else np.nan,
        "involucre_height_px": round(mh_px, 2) if not np.isnan(mh_px) else np.nan,
        "involucre_width_px": round(mw_px, 2) if not np.isnan(mw_px) else np.nan,
        "involucre_height_mm": round(mh_mm, 3) if not np.isnan(mh_mm) else np.nan,
        "involucre_width_mm": round(mw_mm, 3) if not np.isnan(mw_mm) else np.nan,
        "AR_inv": round(m_ar, 4) if not np.isnan(m_ar) else np.nan,
        "plant_height_cm": np.nan, "scape_to_basal_leaf_ratio": np.nan,
        "is_bent_stem": False, "radiate_head_fraction": np.nan,
    }
    return rec, int(extra_cluster_heads)


def route_capitula_phenology(
    pipe: Any,
    catalog_number: str,
    img_bgr: np.ndarray,
    sheet_h: int,
    sheet_w: int,
    capitulum_detections: Sequence[Tuple[Tuple[int, int, int, int], Optional[np.ndarray], float, int]],
    pixels_per_mm: Optional[float],
    is_calibrated_mm: bool,
) -> Dict[str, Any]:
    """Route reproductive detections (classes 2..6) to the phenology classifier and involucre metrics."""
    pheno_cfg = getattr(getattr(pipe.config, "thresholds", None), "capitulum_phenology", None)
    pheno_params = {
        "min_pappus_lum": float(getattr(pheno_cfg, "min_pappus_luminance", 75.0) if pheno_cfg is not None else 75.0),
        "max_pappus_sat": float(getattr(pheno_cfg, "max_pappus_saturation", 0.18) if pheno_cfg is not None else 0.18),
        "min_pappus_area": float(getattr(pheno_cfg, "min_pappus_area_ratio", 0.18) if pheno_cfg is not None else 0.18),
        "min_floret_sat": float(getattr(pheno_cfg, "min_floret_yellow_saturation", 0.32) if pheno_cfg is not None else 0.32),
        "min_floret_rat": float(getattr(pheno_cfg, "min_floret_yellow_ratio", 0.12) if pheno_cfg is not None else 0.12),
        "min_anth_heads": int(getattr(pheno_cfg, "min_anthesis_heads_for_flowering", 1) or 1) if pheno_cfg is not None else 1,
    }
    valid_capitula: List[Dict[str, Any]] = []
    head_pheno_results: List[Dict[str, Any]] = []
    raw_cap_items: List[Dict[str, Any]] = []

    for cap_idx, (bbox, mask, score, class_id) in enumerate(capitulum_detections, 1):
        ymin, xmin, ymax, xmax = [int(v) for v in bbox]
        y0, y1, x0, x1 = max(0, ymin), min(sheet_h, max(0, ymax)), max(0, xmin), min(sheet_w, max(0, xmax))
        crop_bgr = img_bgr[y0:y1, x0:x1]
        local_cap_mask: Optional[np.ndarray] = None
        if mask is not None and isinstance(mask, np.ndarray) and mask.size > 0:
            local_cap_mask = mask[y0:y1, x0:x1] if mask.shape[:2] == (sheet_h, sheet_w) else mask

        head_pheno_item: Optional[Dict[str, Any]] = None
        if crop_bgr.size > 0:
            if bool(getattr(pipe, "save_debug_crops", False)):
                pipe.capitula_patches_dir.mkdir(parents=True, exist_ok=True)
                cap_patch_path = pipe.capitula_patches_dir / f"{catalog_number}_cap{cap_idx}.jpg"
                try:
                    cv2.imwrite(str(cap_patch_path), crop_bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 85])
                except TypeError:
                    cv2.imwrite(str(cap_patch_path), crop_bgr)

            if crop_bgr.shape[0] >= 5 and crop_bgr.shape[1] >= 5:
                head_pheno_item = classify_single_capitulum(
                    cv2.cvtColor(crop_bgr, cv2.COLOR_BGR2RGB),
                    min_pappus_luminance=pheno_params["min_pappus_lum"],
                    max_pappus_saturation=pheno_params["max_pappus_sat"],
                    min_pappus_area_ratio=pheno_params["min_pappus_area"],
                    min_floret_yellow_saturation=pheno_params["min_floret_sat"],
                    min_floret_yellow_ratio=pheno_params["min_floret_rat"],
                    class_id=int(class_id),
                )
                head_pheno_results.append(head_pheno_item)

        metrics = compute_capitulum_metrics(
            local_cap_mask if local_cap_mask is not None else mask, bbox,
            pixels_per_mm=pixels_per_mm if is_calibrated_mm else None,
            crop_bgr=crop_bgr if crop_bgr.size > 0 else None,
            class_id=int(class_id), is_calibrated_mm=is_calibrated_mm,
        )
        if metrics is not None:
            metrics["score"], metrics["class_id"] = score, int(class_id)
            valid_capitula.append(metrics)

        raw_cap_items.append({
            "bbox": bbox, "center_xy": (0.5 * float(xmin + xmax), 0.5 * float(ymin + ymax)),
            "mask": local_cap_mask if local_cap_mask is not None else mask,
            "crop_bgr": crop_bgr if crop_bgr.size > 0 else None,
            "score": float(score), "class_id": int(class_id), "metrics": metrics, "head_pheno": head_pheno_item,
        })

    repro_summary, voucher_extra_heads = summarize_repro_subset(
        catalog_number, raw_cap_items, pixels_per_mm, is_calibrated_mm, sheet_h, sheet_w, pid_val=0
    )
    pheno_rec = dict(classify_voucher_phenology(
        catalog_number, head_pheno_results, min_anthesis_heads_for_flowering=pheno_params["min_anth_heads"],
    ))
    pheno_rec["plant_individual_id"] = 0
    pheno_rec["total_capitula"] = int(pheno_rec.get("total_capitula", 0)) + int(voucher_extra_heads)
    pheno_rec["corymb_head_count_est"] = int(voucher_extra_heads)
    pheno_rec.setdefault("radiate_head_fraction", np.nan)
    repro_summary["radiate_head_fraction"] = pheno_rec.get("radiate_head_fraction", np.nan)

    return {
        "pheno_params": pheno_params, "valid_capitula": valid_capitula, "raw_cap_items": raw_cap_items,
        "repro_summary": repro_summary, "voucher_extra_heads": voucher_extra_heads,
        "pheno_rec": pheno_rec, "capitula_count": int(repro_summary["capitula_count"]),
    }


def _inst_sheet_geom(inst_obj: DetectedInstance) -> Tuple[float, float, float, float, float]:
    """Compute sheet-space `(cx, cy, area, aspect_ratio, solidity)` for a `DetectedInstance`."""
    ox_i, oy_i = inst_obj.mask_origin
    m_u8 = inst_obj.mask if inst_obj.mask.dtype == np.uint8 else ((inst_obj.mask > 0).astype(np.uint8) * 255)
    bx_i, by_i, bw_i, bh_i = cv2.boundingRect(m_u8)
    if bw_i > 0 and bh_i > 0:
        sub_i = m_u8[by_i : by_i + bh_i, bx_i : bx_i + bw_i]
        mom_i = cv2.moments(sub_i, binaryImage=True)
        area_i = float(mom_i["m00"])
    else:
        sub_i, mom_i, area_i = None, None, 0.0
    if sub_i is not None and mom_i is not None and area_i > 0.0:
        cx_i = float(mom_i["m10"] / area_i) + float(bx_i + ox_i)
        cy_i = float(mom_i["m01"] / area_i) + float(by_i + oy_i)
        cnts_i, _ = cv2.findContours(sub_i, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        if cnts_i:
            main_c = max(cnts_i, key=cv2.contourArea)
            rw, rh = cv2.minAreaRect(main_c)[1]
            ar_i = float(max(rw, rh)) / max(float(min(rw, rh)), 1.0)
            hull_a = float(cv2.contourArea(cv2.convexHull(main_c)))
            sol_i = float(area_i / hull_a) if hull_a > 0 else 1.0
        else:
            ar_i, sol_i = float(max(bw_i, bh_i)) / max(float(min(bw_i, bh_i)), 1.0), 1.0
    else:
        cx_i, cy_i = 0.5 * float(inst_obj.bbox[1] + inst_obj.bbox[3]), 0.5 * float(inst_obj.bbox[0] + inst_obj.bbox[2])
        bh_b, bw_b = max(1.0, float(inst_obj.bbox[2] - inst_obj.bbox[0])), max(1.0, float(inst_obj.bbox[3] - inst_obj.bbox[1]))
        area_i, ar_i, sol_i = bh_b * bw_b, max(bh_b, bw_b) / max(min(bh_b, bw_b), 1.0), 1.0
    return cx_i, cy_i, area_i, ar_i, sol_i


def compute_basal_stats_and_rel_y(
    pipe: Any,
    instances: Sequence[DetectedInstance],
    capitulum_detections: Sequence[Any],
    root_detections: Sequence[Tuple[int, int, int, int]],
    upper_cauline_pts: Sequence[Tuple[float, float]],
    sheet_h: int,
    sheet_w: int,
) -> Tuple[
    Dict[int, Tuple[float, float, float, float, float]],
    Dict[int, Optional[Tuple[float, float]]],
    Dict[int, Tuple[float, float, float, float]],
    Dict[int, float],
]:
    """Compute per-ramet basal rosette centroids/radii and normalized vertical leaf positions."""
    inst_geom_map = {inst.leaf_id: _inst_sheet_geom(inst) for inst in instances}
    lower_frac = float(getattr(getattr(pipe.config, "segmentation", None), "rosette_plant_bbox_lower_fraction", 0.60) or 0.60)
    q_y = float(np.clip(1.0 - lower_frac, 0.05, 0.90))
    plant_insts = [i for i in instances if not bool(getattr(i, "_is_archival_tag", False))] or list(instances)

    all_cx = np.array([inst_geom_map[i.leaf_id][0] for i in plant_insts], dtype=np.float64)
    all_cy = np.array([inst_geom_map[i.leaf_id][1] for i in plant_insts], dtype=np.float64)
    all_ar = np.array([inst_geom_map[i.leaf_id][2] for i in plant_insts], dtype=np.float64)
    sb_m = (all_cy >= float(np.quantile(all_cy, q_y))) if len(all_cy) > 0 else np.array([], dtype=bool)
    if len(sb_m) > 0 and not np.any(sb_m):
        sb_m = np.ones(len(all_cy), dtype=bool)
    s_bcx = float(np.median(all_cx[sb_m])) if len(all_cx) > 0 else 0.5 * sheet_w
    s_bcy = float(np.median(all_cy[sb_m])) if len(all_cy) > 0 else 0.75 * sheet_h
    s_med_a = float(np.median(all_ar[sb_m])) if len(all_ar) > 0 else 1.0
    s_rad = (
        max(float(np.median(np.hypot(all_cx[sb_m] - s_bcx, all_cy[sb_m] - s_bcy))), 0.04 * float(min(sheet_h, sheet_w)))
        if len(plant_insts) >= 2 else 0.0
    )

    by_pid: Dict[int, List[DetectedInstance]] = defaultdict(list)
    for inst in plant_insts:
        by_pid[int(inst.plant_individual_id)].append(inst)
    rosette_centroids: Dict[int, Optional[Tuple[float, float]]] = {}
    basal_stats: Dict[int, Tuple[float, float, float, float]] = {}
    for pid, p_list in sorted(by_pid.items()):
        pcx = np.array([inst_geom_map[i.leaf_id][0] for i in p_list], dtype=np.float64)
        pcy = np.array([inst_geom_map[i.leaf_id][1] for i in p_list], dtype=np.float64)
        par = np.array([inst_geom_map[i.leaf_id][2] for i in p_list], dtype=np.float64)
        bm = pcy >= float(np.quantile(pcy, q_y))
        if not np.any(bm):
            bm = np.ones(len(p_list), dtype=bool)
        bcx, bcy, bma = float(np.median(pcx[bm])), float(np.median(pcy[bm])), float(np.median(par[bm]))
        brad = max(float(np.median(np.hypot(pcx[bm] - bcx, pcy[bm] - bcy))), 0.04 * float(min(sheet_h, sheet_w))) if len(p_list) >= 2 else 0.0
        if len(p_list) == 1 and len(plant_insts) >= 2 and (pcy[0] < (s_bcy - 0.15 * sheet_h) or par[0] < 0.55 * s_med_a):
            basal_stats[pid] = (s_bcx, s_bcy, s_med_a, s_rad)
        else:
            basal_stats[pid] = (bcx, bcy, bma, brad)
        rosette_centroids[pid] = (bcx, bcy) if len(p_list) >= 2 else None

    pid_ymins: Dict[int, List[float]] = defaultdict(list)
    pid_ymaxs: Dict[int, List[float]] = defaultdict(list)
    for inst in instances:
        pid_ymins[int(inst.plant_individual_id)].append(float(inst.bbox[0]))
        pid_ymaxs[int(inst.plant_individual_id)].append(float(inst.bbox[2]))
    if len(pid_ymins) == 1:
        sole = next(iter(pid_ymins.keys()))
        for b_o in [cb for cb, _, _, _ in capitulum_detections] + list(root_detections):
            pid_ymins[sole].append(float(b_o[0]))
            pid_ymaxs[sole].append(float(b_o[2]))
        for _ux, uy in upper_cauline_pts:
            pid_ymins[sole].extend([float(uy), float(uy)])
    rel_y_map = {
        inst.leaf_id: max(
            0.0,
            min(
                1.0,
                (inst_geom_map[inst.leaf_id][1] - min(pid_ymins[int(inst.plant_individual_id)]))
                / max(1.0, max(pid_ymaxs[int(inst.plant_individual_id)]) - min(pid_ymins[int(inst.plant_individual_id)])),
            ),
        )
        for inst in instances
    }
    return inst_geom_map, rosette_centroids, basal_stats, rel_y_map


def partition_capitula_across_ramets(
    catalog_number: str,
    unique_pids: List[int],
    pose_inputs: List[Dict[str, Any]],
    raw_cap_items: List[Dict[str, Any]],
    crowns_by_pid: Any,
    spec_mask_sheet: Optional[np.ndarray],
    sheet_h: int,
    sheet_w: int,
    pixels_per_mm: Optional[float],
    is_calibrated_mm: bool,
    pheno_params: Dict[str, Any],
) -> Tuple[Dict[int, List[Tuple[int, int, int, int]]], Dict[int, List[Dict[str, Any]]], Dict[str, Any], Dict[str, Any]]:
    """Assign reproductive detections across `plant_individual_id` ramets and refresh crown-aligned metrics."""
    caps_boxes: Dict[int, List[Tuple[int, int, int, int]]] = {pid: [] for pid in unique_pids}
    cap_items: Dict[int, List[Dict[str, Any]]] = {pid: [] for pid in unique_pids}

    def _refresh_with_crown(c_it: Dict[str, Any], crown_xy: Tuple[float, float]) -> None:
        ped = (c_it["center_xy"][0] - float(crown_xy[0]), c_it["center_xy"][1] - float(crown_xy[1]))
        m_r = compute_capitulum_metrics(
            c_it["mask"], c_it["bbox"], pixels_per_mm=pixels_per_mm if is_calibrated_mm else None,
            crop_bgr=c_it["crop_bgr"], class_id=c_it["class_id"], peduncle_dir_xy=ped, is_calibrated_mm=is_calibrated_mm,
        )
        if m_r is not None:
            m_r["score"], m_r["class_id"] = c_it["score"], c_it["class_id"]
        c_it["metrics"] = m_r
        cb = c_it.get("crop_bgr")
        if cb is not None and cb.size > 0 and cb.shape[0] >= 5 and cb.shape[1] >= 5:
            c_it["head_pheno"] = classify_single_capitulum(
                cv2.cvtColor(cb, cv2.COLOR_BGR2RGB),
                min_pappus_luminance=pheno_params["min_pappus_lum"], max_pappus_saturation=pheno_params["max_pappus_sat"],
                min_pappus_area_ratio=pheno_params["min_pappus_area"], min_floret_yellow_saturation=pheno_params["min_floret_sat"],
                min_floret_yellow_ratio=pheno_params["min_floret_rat"], class_id=int(c_it["class_id"]), peduncle_dir_xy=ped,
            )

    if len(unique_pids) <= 1:
        only_p = unique_pids[0] if unique_pids else 0
        cr = crowns_by_pid.get(only_p) if isinstance(crowns_by_pid, dict) else None
        for c_it in raw_cap_items:
            if cr is not None:
                _refresh_with_crown(c_it, cr)
            caps_boxes.setdefault(only_p, []).append(c_it["bbox"])
            cap_items.setdefault(only_p, []).append(c_it)
        rep_sum, extra_h = summarize_repro_subset(catalog_number, raw_cap_items, pixels_per_mm, is_calibrated_mm, sheet_h, sheet_w, pid_val=only_p)
        ph_pid = int(only_p)
    else:
        cc_lbls: Optional[np.ndarray] = None
        pid_ccs: Dict[int, Set[int]] = {pid: set() for pid in unique_pids}
        if isinstance(spec_mask_sheet, np.ndarray) and spec_mask_sheet.shape[:2] == (sheet_h, sheet_w) and np.any(spec_mask_sheet > 0):
            _, cc_lbls = cv2.connectedComponents((spec_mask_sheet > 0).astype(np.uint8), connectivity=8)
            for p_in in pose_inputs:
                lb = int(cc_lbls[int(np.clip(round(p_in["p_base"][1]), 0, sheet_h - 1)), int(np.clip(round(p_in["p_base"][0]), 0, sheet_w - 1))])
                if lb > 0:
                    pid_ccs[int(p_in["plant_individual_id"])].add(lb)
        max_d = 0.55 * float(max(sheet_h, sheet_w))
        for c_it in raw_cap_items:
            cx_c, cy_c = c_it["center_xy"]
            ass_pid: Optional[int] = None
            if cc_lbls is not None:
                lb_c = int(cc_lbls[int(np.clip(round(cy_c), 0, sheet_h - 1)), int(np.clip(round(cx_c), 0, sheet_w - 1))])
                if lb_c > 0:
                    hits = [pid for pid, s_l in pid_ccs.items() if lb_c in s_l]
                    if len(hits) == 1:
                        ass_pid = hits[0]
            if ass_pid is None:
                best_d = float("inf")
                for pid in unique_pids:
                    pts_p = [p["p_base"] for p in pose_inputs if int(p["plant_individual_id"]) == pid] + [
                        p["p_apex"] for p in pose_inputs if int(p["plant_individual_id"]) == pid
                    ]
                    cr_p = crowns_by_pid.get(pid) if isinstance(crowns_by_pid, dict) else None
                    if cr_p is not None:
                        pts_p.append((float(cr_p[0]), float(cr_p[1])))
                    if pts_p:
                        d_m = min(math.hypot(cx_c - x_p, cy_c - y_p) for x_p, y_p in pts_p)
                        eff_d = d_m * (1.35 if (cr_p is not None and cy_c > float(cr_p[1]) + 40.0) else 1.0)
                        if eff_d < best_d:
                            best_d, ass_pid = eff_d, pid
                if best_d > max_d:
                    ass_pid = None
            if ass_pid is not None:
                cr_a = crowns_by_pid.get(ass_pid) if isinstance(crowns_by_pid, dict) else None
                if cr_a is not None:
                    _refresh_with_crown(c_it, cr_a)
                caps_boxes[ass_pid].append(c_it["bbox"])
                cap_items[ass_pid].append(c_it)
        rep_sum, extra_h = summarize_repro_subset(catalog_number, raw_cap_items, pixels_per_mm, is_calibrated_mm, sheet_h, sheet_w, pid_val=0)
        ph_pid = 0

    pheno_rec = dict(classify_voucher_phenology(
        catalog_number, [it["head_pheno"] for it in raw_cap_items if it.get("head_pheno") is not None],
        min_anthesis_heads_for_flowering=pheno_params["min_anth_heads"],
    ))
    pheno_rec["plant_individual_id"] = ph_pid
    pheno_rec["total_capitula"] = int(pheno_rec.get("total_capitula", 0)) + int(extra_h)
    pheno_rec["corymb_head_count_est"] = int(extra_h)
    pheno_rec.setdefault("radiate_head_fraction", np.nan)
    rep_sum["radiate_head_fraction"] = pheno_rec.get("radiate_head_fraction", np.nan)
    return caps_boxes, cap_items, rep_sum, pheno_rec
