#!/usr/bin/env python3
"""Phase 2C Packera organismal readout on parceled LeafMachine3 sheets (archival screen, ramet clustering, geodesic height, leaf zones, photometry, phenology)."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.vision.morphology.step02_bauplan_router import (
    empty_non_asteraceae_repro_ctx,
    resolve_step02_bauplan_execution_plan,
)
from plantmatics.harvest.intake.step01_herbarium_sheet_gate import evaluate_herbarium_sheet_gate
from plantmatics.vision.sidecars.capitulum_phenology_classifier import classify_voucher_phenology
from plantmatics.vision.morphology.leaf_geometry_utils import (
    approximate_petiole_and_scape_metrics,
    cluster_plant_individuals,
    estimate_rosette_crown_point,
)
from plantmatics.vision.lm3.lm3_data_loader import (
    DEFAULT_HERBARIUM_DPI,
    DetectedInstance,
    _VoucherFinalizeBundle,
    _resolve_scale_source,
    resolve_px_per_cm,
)
from plantmatics.vision.morphology.organ_crown_metrics import classify_leaf_zone_anatomical
from plantmatics.vision.morphology.step02_botanical_extractors import (
    attach_leaf_tier2_attrs, attach_ramet_tier2_organs, estimate_sheet_border_paper_lab, tier2_leaf_record_fields,
)
from plantmatics.vision.morphology.step02_conservative_quality_gate import compute_sheet_sharpness_10ppm, evaluate_sheet_inst_hard_floor
from plantmatics.vision.sidecars.step02_stem_field_sidecar import resolve_sheet_stem_heights_and_zones
from plantmatics.vision.sidecars.step02_roots_habit_sidecar import apply_roots_habit_sidecar_to_sheet
from plantmatics.vision.sidecars.step02_vestiture_sidecar import apply_vestiture_sidecar_to_sheet, score_partial_leaves_for_sheet
from plantmatics.vision.sidecars.step02_vestiture_resolution_gate import compute_sheet_optical_acuity
from plantmatics.vision.morphology.step02_leaf_traits_utils import (
    evaluate_leaf_damage_and_fold_qc, evaluate_rosette_abaxial_leaf_flags,
    extract_packera_leaf_margin_and_base_traits, measure_enclosed_interlobe_void_frac,
)
from plantmatics.vision.morphology.step02_nested_sublobe_guard import flag_nested_sublobe_duplicates_on_sheet
from plantmatics.vision.morphology.step02_photometry_corymb_utils import compute_calibrated_blade_photometry, estimate_sheet_paper_cie_l_ref, estimate_sheet_paper_cie_l_ref_and_ab
from plantmatics.vision.lm3.step02_pipe_repro_clustering import (
    compute_basal_stats_and_rel_y, partition_capitula_across_ramets, route_capitula_phenology, summarize_repro_subset,
)

_PHOTOMETRY_KEYS: Tuple[str, ...] = (
    "blade_cie_l_norm", "blade_cie_l_sd", "blade_cie_l_sheet_delta",
    "blade_cie_l_q85_sheet_delta", "basal_zone_cie_l_delta", "blade_cie_a_delta", "blade_cie_b_delta",
)


def _is_non_plant_archival_artifact(
    inst: DetectedInstance,
    spec_mask_sheet: Optional[np.ndarray],
    sheet_has_plant_fg: bool,
    archival_boxes: Sequence[Tuple[Tuple[int, int, int, int], str, float]],
) -> bool:
    """Return True when a leaf mask overlaps `< 12%` with `UNet++` plant tissue or lies inside an archival label/tag."""
    ox, oy = inst.mask_origin
    mh, mw = inst.mask.shape[:2]
    fg = inst.mask > 0
    if int(np.count_nonzero(fg)) <= 0:
        return True

    plant_overlap = 1.0
    if sheet_has_plant_fg and spec_mask_sheet is not None:
        sh, sw = spec_mask_sheet.shape[:2]
        y0, x0 = max(0, oy), max(0, ox)
        y1, x1 = min(sh, oy + mh), min(sw, ox + mw)
        if y1 > y0 and x1 > x0:
            sub_fg = fg[(y0 - oy) : (y1 - oy), (x0 - ox) : (x1 - ox)]
            sub_sm = spec_mask_sheet[y0:y1, x0:x1] > 0
            fg_sub_n = int(np.count_nonzero(sub_fg))
            plant_overlap = (float(np.count_nonzero(sub_fg & sub_sm)) / float(fg_sub_n)) if fg_sub_n > 0 else 0.0
        else:
            plant_overlap = 0.0
        if plant_overlap < 0.12:
            return True

    by1, bx1, by2, bx2 = inst.bbox
    b_area = float(max(1, (by2 - by1) * (bx2 - bx1)))
    for (ay1, ax1, ay2, ax2), a_cls, _aconf in archival_boxes:
        if a_cls in {"Label", "Barcode", "Colorcard", "Ruler"}:
            iy = max(0, min(by2, ay2) - max(by1, ay1))
            ix = max(0, min(bx2, ax2) - max(bx1, ax1))
            if (float(iy * ix) / b_area) >= 0.70 and plant_overlap < 0.25:
                return True
    return False


def assemble_packera_voucher_readout(pipe: Any, sheet_parcel: Dict[str, Any]) -> _VoucherFinalizeBundle:
    """Run full *Packera* organismal readout on one parceled `LeafMachine3` sheet."""
    cat = str(sheet_parcel["catalogNumber"])
    img_path = Path(sheet_parcel["image_path"])
    img_bgr = cv2.imread(str(img_path), cv2.IMREAD_COLOR)
    if img_bgr is None or img_bgr.size == 0:
        fail = {"catalogNumber": cat, "image_path": str(img_path), "failure_reason": "CORRUPT_IMAGE", "details": "Unreadable image during Packera readout."}
        return _VoucherFinalizeBundle(cat, str(img_path), [], fail, pheno_record=classify_voucher_phenology(cat, []))

    sheet_h, sheet_w = img_bgr.shape[:2]
    ok_herb, herb_reason, herb_m = evaluate_herbarium_sheet_gate(img_bgr, archival_boxes=sheet_parcel["archival_boxes"], sheet_hw=(sheet_h, sheet_w))
    if not ok_herb:
        fail_nh = {"catalogNumber": cat, "image_path": str(img_path), "failure_reason": "NON_HERBARIUM_FIELD_PHOTO", "details": f"{herb_reason}: {herb_m}"}
        return _VoucherFinalizeBundle(cat, str(img_path), [], fail_nh, pheno_record=classify_voucher_phenology(cat, []))
    pixels_per_mm = sheet_parcel["pixels_per_mm"]
    is_calibrated_mm = bool(sheet_parcel["is_calibrated_mm"])
    cf_source = str(sheet_parcel["cf_source"])
    spec_mask_sheet = sheet_parcel["spec_mask_sheet"]
    if spec_mask_sheet is not None and spec_mask_sheet.shape[:2] != (sheet_h, sheet_w):
        spec_mask_sheet = cv2.resize(spec_mask_sheet, (sheet_w, sheet_h), interpolation=cv2.INTER_NEAREST)
    sheet_has_plant_fg = bool(spec_mask_sheet is not None and int(np.count_nonzero(spec_mask_sheet)) >= 256)
    paper_lab_ref = estimate_sheet_paper_cie_l_ref_and_ab(img_bgr)
    paper_l_ref = float(paper_lab_ref[0])

    taxa_cfg = getattr(getattr(pipe, "config", None), "taxa", None)
    bauplan_plan = resolve_step02_bauplan_execution_plan(
        bauplan_id=getattr(pipe, "bauplan_id", None) or (getattr(taxa_cfg, "bauplan_id", None) if taxa_cfg is not None else None),
        target_genus=getattr(taxa_cfg, "target_genus", None) if taxa_cfg is not None else None,
        target_family=getattr(taxa_cfg, "target_family", None) if taxa_cfg is not None else None,
    )
    bauplan = resolve_bauplan_profile(bauplan_id=bauplan_plan["bauplan_id"])
    repro_ctx = (
        route_capitula_phenology(
            pipe, cat, img_bgr, sheet_h, sheet_w, sheet_parcel["capitulum_detections"], pixels_per_mm, is_calibrated_mm
        )
        if bauplan_plan["run_asteraceae_capitula"]
        else empty_non_asteraceae_repro_ctx(cat)
    )
    parceled_leaves = list(sheet_parcel["parceled_leaves"])
    if not parceled_leaves:
        fail_nl = {
            "catalogNumber": cat, "image_path": str(img_path), "failure_reason": "no_leaves_detected",
            "details": f"LeafMachine3 produced 0 Leaf_WHOLE segmentations ({repro_ctx['capitula_count']} capitula detected)",
            "pixels_per_mm": round(float(pixels_per_mm), 4) if (is_calibrated_mm and pixels_per_mm) else np.nan,
            "is_calibrated_mm": is_calibrated_mm,
        }
        return _VoucherFinalizeBundle(cat, str(img_path), [], fail_nl, repro_record=repro_ctx["repro_summary"], pheno_record=repro_ctx["pheno_rec"])

    all_insts: List[DetectedInstance] = []
    plant_insts: List[DetectedInstance] = []
    for item in parceled_leaves:
        inst = item["inst"]
        is_tag = _is_non_plant_archival_artifact(inst, spec_mask_sheet, sheet_has_plant_fg, sheet_parcel["archival_boxes"])
        inst._is_archival_tag = is_tag  # type: ignore[attr-defined]
        all_insts.append(inst)
        if not is_tag:
            plant_insts.append(inst)

    if plant_insts:
        cluster_plant_individuals(
            plant_insts, sheet_w, sheet_h, specimen_mask=spec_mask_sheet,
            root_boxes=list(sheet_parcel["root_detections"]), pixels_per_mm=pixels_per_mm if is_calibrated_mm else None,
        )
    _, rosette_centroids, basal_stats, rel_y_map = compute_basal_stats_and_rel_y(
        pipe, all_insts, sheet_parcel["capitulum_detections"], sheet_parcel["root_detections"],
        sheet_parcel["upper_cauline_pts"], sheet_h, sheet_w,
    )

    seg_partial_allow = bool(getattr(pipe.config.segmentation, "segment_partial_leaves", False))
    paper_lab_sheet = estimate_sheet_border_paper_lab(img_bgr)
    sheet_acuity = compute_sheet_optical_acuity(img_bgr, pixels_per_mm) if is_calibrated_mm else float("nan")
    is_real_sheet = bool(sheet_h >= 1200 and sheet_w >= 800)
    _, sheet_sharp10 = compute_sheet_sharpness_10ppm(img_bgr, pixels_per_mm) if is_real_sheet else (float("nan"), float("nan"))
    pose_inputs: List[Dict[str, Any]] = []
    raw_px_by_lid: Dict[int, float] = {}

    for item in parceled_leaves:
        inst = item["inst"]
        pmask_u8, ori_pts = item["persisted_mask_u8"], item["ori_pts_map"]
        raw_px_by_lid[inst.leaf_id] = float(item["area_px_native"])

        try:
            phot = compute_calibrated_blade_photometry(
                img_bgr, inst.mask, mask_origin=inst.mask_origin, hole_mask=inst.hole_mask, petiole_mask=inst.petiole_mask,
                paper_l_ref=paper_l_ref, pixels_per_mm=pixels_per_mm if is_calibrated_mm else None,
                keypoints_31=inst.keypoints_31, specimen_mask=spec_mask_sheet,
                paper_lab_ref=paper_lab_ref, sheet_has_plant_fg=sheet_has_plant_fg,
            )
        except Exception:
            phot = {}
        for k_p in _PHOTOMETRY_KEYS:
            setattr(inst, k_p, float(phot[k_p]) if (isinstance(phot, dict) and phot.get(k_p) is not None) else np.nan)

        evf = float(measure_enclosed_interlobe_void_frac(pmask_u8, hole_mask=None))
        p_traits = extract_packera_leaf_margin_and_base_traits(pmask_u8, oriented_points=ori_pts if ori_pts else None)
        for tk in ("basal_cordate_index", "margin_serration_index", "margin_tooth_acuteness", "terminal_lobe_area_frac"):
            setattr(inst, tk, p_traits.get(tk, np.nan))
        attach_leaf_tier2_attrs(inst, pmask_u8, img_bgr, sheet_h, sheet_w, paper_lab_sheet, pixels_per_mm, is_calibrated_mm, sheet_acuity=sheet_acuity, is_upright_mask=bool(item.get("is_upright_mask", False)))

        tm_d = inst.trim_meta or {}
        uf_val = float(getattr(inst, "lm3_used_frac", np.nan))
        sin_val = float(getattr(inst, "lm3_sinuosity", np.nan))
        if not np.isfinite(sin_val) and inst.lamina_trace_length_px and inst.blade_length_px and float(inst.blade_length_px) > 1.0:
            sin_val = float(inst.lamina_trace_length_px) / float(inst.blade_length_px)
        bl_mm_pre = (float(inst.blade_length_px) / float(pixels_per_mm)) if (is_calibrated_mm and pixels_per_mm and inst.blade_length_px) else np.nan
        from plantmatics.vision.lm3.lm3_compat import measure_lm3_white_peak_and_roughness
        wpr = measure_lm3_white_peak_and_roughness(pmask_u8, None)
        qc_ev = evaluate_leaf_damage_and_fold_qc(
            oriented_mask_u8=pmask_u8, solidity=float(inst.solidity),
            bilateral_dice=float(getattr(inst, "bilateral_dice", 1.0)), si_a=float(getattr(inst, "si_a", 0.0)),
            lm3_gates_pass=bool(getattr(inst, "lm3_gates_pass", True)), n_lamina_components=int(getattr(inst, "n_lamina_components", 1)),
            detector_class_id=int(inst.class_id), segment_partial_leaves=seg_partial_allow,
            is_crop_clipped=bool(tm_d.get("is_crop_clipped", False)), hole_area_frac=float(getattr(inst, "hole_area_frac", 0.0)),
            enclosed_void_frac=evf, oriented_points=ori_pts, keypoints_31=inst.keypoints_31,
            is_geometric_fallback_pose=bool(tm_d.get("is_geometric_fallback_pose", False)),
            archetype_score=float(inst.archetype_score), lamina_curvature=float(inst.lamina_curvature),
            sinuosity=sin_val, used_frac=(uf_val if np.isfinite(uf_val) else None),
            boundary_roughness=float(wpr["boundary_roughness"]), blade_cie_l_sd=float(getattr(inst, "blade_cie_l_sd", np.nan)),
            blade_length_mm=bl_mm_pre, is_calibrated_mm=bool(is_calibrated_mm),
        )
        reasons = [t for t in str(qc_ev["qc_flag_reason"]).split(";") if t and t != "PASS"]
        if is_real_sheet:
            hf_flags = evaluate_sheet_inst_hard_floor(inst, qc_ev, is_calibrated_mm=bool(is_calibrated_mm), pixels_per_mm=pixels_per_mm, sharpness_10ppm=sheet_sharp10, area_px=raw_px_by_lid[inst.leaf_id], blade_length_mm=bl_mm_pre, used_frac=(uf_val if np.isfinite(uf_val) else None))
            reasons.extend(t for t in hf_flags if t not in reasons)
        if bool(getattr(inst, "_is_archival_tag", False)) and "NON_PLANT_ARCHIVAL_ARTIFACT" not in reasons:
            reasons.insert(0, "NON_PLANT_ARCHIVAL_ARTIFACT")
        inst.enclosed_void_frac, inst.bilateral_lobe_symmetry = round(evf, 4), bool(qc_ev["bilateral_lobe_symmetry"])  # type: ignore[attr-defined]
        inst.efa_qc_pass = len(reasons) == 0  # type: ignore[attr-defined]
        inst.ect_qc_pass = (not any(r not in {"MULTI_COMPONENT_PINNAE", "ENCLOSED_INTERLOBE_VOID"} for r in reasons)) and bool(qc_ev.get("ect_qc_pass", True))  # type: ignore[attr-defined]
        inst.qc_flag_reason = "PASS" if not reasons else ";".join(reasons)  # type: ignore[attr-defined]
        inst.is_crop_clipped = bool(tm_d.get("is_crop_clipped", False))  # type: ignore[attr-defined]
        inst.detector_class_id = int(inst.class_id)  # type: ignore[attr-defined]

        ox, oy = inst.mask_origin
        kps_s = inst.keypoints_31 or {}
        lb_s = kps_s.get("lamina_base") or (0.5 * (inst.bbox[1] + inst.bbox[3]), float(inst.bbox[2]))
        lt_s = kps_s.get("lamina_tip") or (0.5 * (inst.bbox[1] + inst.bbox[3]), float(inst.bbox[0]))
        pb_sheet, pa_sheet = (float(lb_s[0]), float(lb_s[1])), (float(lt_s[0]), float(lt_s[1]))
        if not bool(getattr(inst, "_is_archival_tag", False)):
            pl_nat = item["petiole_length_px_native"]
            pose_inputs.append({
                "leaf_id": inst.leaf_id, "plant_individual_id": inst.plant_individual_id,
                "p_base": pb_sheet, "p_apex": pa_sheet, "p_base_sheet": pb_sheet, "p_apex_sheet": pa_sheet,
                "mask_origin": (0.0, 0.0), "bbox": inst.bbox, "mask": inst.mask,
                "area_px": raw_px_by_lid[inst.leaf_id], "area_mm2": inst.area_mm2,
                "blade_length_px": inst.blade_length_px, "blade_width_px": inst.blade_width_px,
                "petiole_width_px": inst.petiole_width_px, "petiole_width_mm": inst.petiole_width_mm,
                "aspect_ratio": inst.aspect_ratio, "solidity": inst.solidity,
                "geodesic_petiole_px": float(pl_nat or 0.0), "geodesic_petiole_skeleton_px": float(pl_nat or 0.0),
                "cy_rel_plant_bbox": rel_y_map.get(inst.leaf_id, np.nan),
                "keypoints_31": inst.keypoints_31, "keypoints_in_sheet_space": True,
                "petiole_mask": inst.petiole_mask, "local_mask_origin": (ox, oy),
                "has_petiole_mask": bool(getattr(inst, "has_native_petiole_mask", False) or inst.petiole_mask is not None),
                "efa_qc_pass": bool(inst.efa_qc_pass),
            })

    nested_sub_ids = flag_nested_sublobe_duplicates_on_sheet(parceled_leaves)
    if nested_sub_ids:
        pose_inputs = [p for p in pose_inputs if int(p["leaf_id"]) not in nested_sub_ids]

    crowns_by_pid = estimate_rosette_crown_point(
        pose_inputs, root_boxes=list(sheet_parcel["root_detections"]), rosette_centroids=rosette_centroids, return_by_plant=True
    ) if pose_inputs else {}
    unique_pids = sorted({int(p["plant_individual_id"]) for p in pose_inputs}) or [0]
    pheno_params = repro_ctx["pheno_params"]
    caps_boxes_pid, cap_items_pid, repro_summary, pheno_rec = partition_capitula_across_ramets(
        cat, unique_pids, pose_inputs, repro_ctx["raw_cap_items"], crowns_by_pid,
        spec_mask_sheet, sheet_h, sheet_w, pixels_per_mm, is_calibrated_mm, pheno_params,
    )

    px_per_cm = resolve_px_per_cm(pixels_per_mm=pixels_per_mm, default_dpi=DEFAULT_HERBARIUM_DPI, sheet_shape=(sheet_h, sheet_w)) if is_calibrated_mm else None
    cap_boxes_all = [b for b, _, _, _ in sheet_parcel["capitulum_detections"]]
    pet_scape = approximate_petiole_and_scape_metrics(
        basal_leaves=pose_inputs, p_crown=crowns_by_pid, px_per_cm=px_per_cm, is_calibrated_mm=is_calibrated_mm,
        upper_cauline_detections=sheet_parcel["upper_cauline_pts"], root_boxes=sheet_parcel["root_detections"],
        capitula_detections=cap_boxes_all, capitula_by_pid=caps_boxes_pid,
    )
    repro_summary["plant_height_cm"] = pet_scape.get("plant_height_cm", np.nan)
    repro_summary["scape_to_basal_leaf_ratio"] = pet_scape.get("scape_to_basal_leaf_ratio", np.nan)
    repro_summary["is_bent_stem"] = bool(pet_scape.get("is_bent_stem", False))

    if bauplan_plan["run_rosette_crown"] and pose_inputs:
        leaf_zones = classify_leaf_zone_anatomical(
            pose_inputs, crowns_by_pid=crowns_by_pid if isinstance(crowns_by_pid, dict) else None,
            rosette_centroids_by_pid=rosette_centroids, basal_stats_by_pid=basal_stats,
            capitula_detections=cap_boxes_all, root_boxes=sheet_parcel["root_detections"],
            is_bent_stem=bool(repro_summary["is_bent_stem"]), sheet_shape=(sheet_h, sheet_w), specimen_mask=spec_mask_sheet,
        )
    else:
        d_zone = str(bauplan_plan["default_leaf_zone"])
        leaf_zones = {int(p_in["leaf_id"]): {"leaf_zone": d_zone, "leaf_zone_confidence": 1.0, "dist_from_crown_norm": np.nan} for p_in in pose_inputs}
    has_cauline = False
    for p_in in pose_inputs:
        lz = str((leaf_zones.get(int(p_in["leaf_id"])) or {}).get("leaf_zone", "basal") or "basal").lower()
        p_in["leaf_zone"] = lz
        if lz == "cauline":
            has_cauline = True
    if has_cauline:
        pet_scape = approximate_petiole_and_scape_metrics(
            basal_leaves=pose_inputs, p_crown=crowns_by_pid, px_per_cm=px_per_cm, is_calibrated_mm=is_calibrated_mm,
            upper_cauline_detections=sheet_parcel["upper_cauline_pts"], root_boxes=sheet_parcel["root_detections"],
            capitula_detections=cap_boxes_all, capitula_by_pid=caps_boxes_pid,
        )
        repro_summary["scape_to_basal_leaf_ratio"] = pet_scape.get("scape_to_basal_leaf_ratio", np.nan)

    by_plant_pet = {int(k): dict(v) for k, v in (pet_scape.get("by_plant") or {}).items() if isinstance(v, dict)}
    per_leaf_pet = {int(r["leaf_id"]): r for r in (pet_scape.get("leaf_metrics") or []) if isinstance(r, dict) and r.get("leaf_id") is not None}
    if bauplan_plan["run_stem_field"]:
        resolve_sheet_stem_heights_and_zones(
            img_bgr, spec_mask_sheet, sheet_has_plant_fg, sheet_parcel.get("root_detections_conf") or sheet_parcel["root_detections"],
            cap_boxes_all, by_plant_pet, crowns_by_pid if isinstance(crowns_by_pid, dict) else {}, repro_summary,
            leaf_zones=leaf_zones, pose_inputs=pose_inputs, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm,
        )
    else:
        for p_ent in by_plant_pet.values():
            p_ent.setdefault("cut_stem_quarantined", False)
            p_ent.setdefault("bauplan_id", bauplan.bauplan_id)

    repro_by_pid: Dict[int, Dict[str, Any]] = {}
    pheno_by_pid: Dict[int, Dict[str, Any]] = {}
    for pid_r in unique_pids:
        p_caps = cap_items_pid.get(pid_r) or []
        r_sub, sub_ex = summarize_repro_subset(cat, p_caps, pixels_per_mm, is_calibrated_mm, sheet_h, sheet_w, pid_val=pid_r)
        p_sub = by_plant_pet.get(pid_r, {})
        if len(unique_pids) <= 1:
            r_sub["plant_height_cm"], r_sub["scape_to_basal_leaf_ratio"], r_sub["is_bent_stem"] = (
                repro_summary["plant_height_cm"], repro_summary["scape_to_basal_leaf_ratio"], repro_summary["is_bent_stem"]
            )
        else:
            r_sub["plant_height_cm"] = p_sub.get("plant_height_cm", np.nan)
            r_sub["scape_to_basal_leaf_ratio"] = p_sub.get("scape_to_basal_leaf_ratio", np.nan)
            r_sub["is_bent_stem"] = bool(p_sub.get("is_bent_stem", False))
        ph_sub = (
            dict(classify_voucher_phenology(
                cat, [it["head_pheno"] for it in p_caps if it.get("head_pheno") is not None], min_anthesis_heads_for_flowering=pheno_params["min_anth_heads"]
            ))
            if bauplan_plan["run_asteraceae_capitula"]
            else dict(repro_ctx["pheno_rec"])
        )
        ph_sub["plant_individual_id"], ph_sub["corymb_head_count_est"] = int(pid_r), int(sub_ex)
        ph_sub["total_capitula"] = int(ph_sub.get("total_capitula", 0)) + int(sub_ex)
        ph_sub.setdefault("radiate_head_fraction", np.nan)
        r_sub["radiate_head_fraction"] = ph_sub.get("radiate_head_fraction", np.nan)
        cap_boxes_pid = [it["bbox"] for it in p_caps if isinstance(it, dict) and it.get("bbox") is not None]
        eff_caps_pid = cap_boxes_pid if len(unique_pids) > 1 else (cap_boxes_pid or cap_boxes_all)
        attach_ramet_tier2_organs(sheet_parcel, eff_caps_pid, crowns_by_pid.get(pid_r) if isinstance(crowns_by_pid, dict) else None, len(unique_pids), pixels_per_mm, is_calibrated_mm, img_bgr, spec_mask_sheet, by_plant_pet.setdefault(pid_r, {}), r_sub, ph_sub, sheet_acuity=sheet_acuity, all_crowns=crowns_by_pid if len(unique_pids) > 1 else None, pid=pid_r)
        repro_by_pid[pid_r], pheno_by_pid[pid_r] = r_sub, ph_sub

    extracted_records: List[Dict[str, Any]] = []
    scale_src_str = _resolve_scale_source(pixels_per_mm, is_calibrated_mm, cf_source)
    for item in parceled_leaves:
        inst = item["inst"]
        is_up = bool(item["is_upright_mask"])
        l_pet = per_leaf_pet.get(int(inst.leaf_id), {})
        lz_info = leaf_zones.get(int(inst.leaf_id), {})
        lz_cur = str(lz_info.get("leaf_zone", "basal") or "basal").strip().lower()
        has_pet_poly = bool(getattr(inst, "has_native_petiole_mask", False) or inst.petiole_mask is not None)
        pl_nat = item["petiole_length_px_native"]
        bl_px = round(float(inst.blade_length_px), 4) if (inst.blade_length_px and np.isfinite(inst.blade_length_px)) else l_pet.get("blade_length_px", np.nan)
        bw_px = round(float(inst.blade_width_px), 4) if (inst.blade_width_px and np.isfinite(inst.blade_width_px)) else np.nan
        l_pet_px = l_pet.get("petiole_length_px", np.nan)
        if pl_nat is not None and np.isfinite(float(pl_nat)) and float(pl_nat) > 0.0:
            pet_len_px = round(float(pl_nat), 4)
            if lz_cur == "cauline" and not has_pet_poly and np.isfinite(bl_px) and float(bl_px) > 1e-6 and (pet_len_px / float(bl_px)) < 0.12:
                pet_len_px = 0.0
        else:
            pet_len_px = float(l_pet_px) if (l_pet_px is not None and np.isfinite(float(l_pet_px))) else np.nan
        if lz_cur != "cauline" and np.isfinite(pet_len_px) and pet_len_px <= 0.0:
            pet_len_px = np.nan
        if lz_cur != "cauline" and np.isnan(l_pet_px) and np.isfinite(pet_len_px) and np.isfinite(bl_px) and float(bl_px) > 1e-6 and (pet_len_px / float(bl_px)) > 2.5 and bool(l_pet.get("stem_bleed_masked", False)):
            pet_len_px = np.nan
        pet_len_mm = round(float(pet_len_px) / float(pixels_per_mm), 3) if (np.isfinite(pet_len_px) and is_calibrated_mm and pixels_per_mm) else np.nan
        bl_mm = round(float(bl_px) / float(pixels_per_mm), 3) if (np.isfinite(bl_px) and is_calibrated_mm and pixels_per_mm) else np.nan
        bw_mm = round(float(bw_px) / float(pixels_per_mm), 3) if (np.isfinite(bw_px) and is_calibrated_mm and pixels_per_mm) else np.nan
        pet_ratio = round(float(pet_len_px) / float(bl_px), 4) if (np.isfinite(pet_len_px) and np.isfinite(bl_px) and float(bl_px) > 0.0) else np.nan
        p_rep = repro_by_pid.get(int(inst.plant_individual_id), repro_summary)
        by1, bx1, by2, bx2 = [int(v) for v in inst.bbox]
        extracted_records.append({
            "catalogNumber": cat, "plant_individual_id": int(inst.plant_individual_id), "leaf_id": int(inst.leaf_id),
            "bbox_x1": bx1, "bbox_y1": by1, "bbox_x2": bx2, "bbox_y2": by2,
            "solidity": round(float(inst.solidity), 4),
            "circularity": round(float(inst.circularity), 4) if np.isfinite(inst.circularity) else np.nan,
            "extent": round(float(inst.extent), 4) if np.isfinite(inst.extent) else np.nan,
            "aspect_ratio": round(float(inst.aspect_ratio), 4) if np.isfinite(inst.aspect_ratio) else np.nan,
            "area_px": round(float(raw_px_by_lid[inst.leaf_id]), 1),
            "area_mm2": round(float(inst.area_mm2), 2) if np.isfinite(inst.area_mm2) else np.nan,
            "archetype_score": round(float(inst.archetype_score), 4),
            "bilateral_dice": round(float(getattr(inst, "bilateral_dice", 1.0)), 4),
            "si_a": round(float(getattr(inst, "si_a", 0.0)), 4),
            "lm3_gates_pass": bool(getattr(inst, "lm3_gates_pass", True)),
            "n_lamina_components": int(getattr(inst, "n_lamina_components", 1)),
            "detector_class_id": int(inst.class_id),
            "is_crop_clipped": bool(getattr(inst, "is_crop_clipped", False)),
            "hole_area_frac": round(float(getattr(inst, "hole_area_frac", 0.0)), 4),
            "enclosed_void_frac": round(float(getattr(inst, "enclosed_void_frac", 0.0)), 4),
            "bilateral_lobe_symmetry": bool(getattr(inst, "bilateral_lobe_symmetry", False)),
            "efa_qc_pass": bool(getattr(inst, "efa_qc_pass", True)),
            "qc_flag_reason": str(getattr(inst, "qc_flag_reason", "PASS") or "PASS"),
            **tier2_leaf_record_fields(inst, lz_info),
            "base_angle_deg": inst.base_angle_deg, "apex_angle_deg": inst.apex_angle_deg,
            "lamina_curvature": inst.lamina_curvature, "lamina_trace_length_px": inst.lamina_trace_length_px,
            "basal_cordate_index": getattr(inst, "basal_cordate_index", np.nan),
            "margin_serration_index": getattr(inst, "margin_serration_index", np.nan),
            "margin_tooth_acuteness": getattr(inst, "margin_tooth_acuteness", np.nan),
            "terminal_lobe_area_frac": getattr(inst, "terminal_lobe_area_frac", np.nan),
            "blade_cie_l_norm": getattr(inst, "blade_cie_l_norm", np.nan), "blade_cie_l_sd": getattr(inst, "blade_cie_l_sd", np.nan),
            "blade_cie_l_sheet_delta": getattr(inst, "blade_cie_l_sheet_delta", np.nan),
            "blade_cie_l_q85_sheet_delta": getattr(inst, "blade_cie_l_q85_sheet_delta", np.nan),
            "basal_zone_cie_l_delta": getattr(inst, "basal_zone_cie_l_delta", np.nan),
            "blade_cie_a_delta": getattr(inst, "blade_cie_a_delta", np.nan), "blade_cie_b_delta": getattr(inst, "blade_cie_b_delta", np.nan),
            "is_abaxial_pressed_leaf": False, "abaxial_cie_l_sheet_delta": np.nan,
            "midrib_angle_deg": round(float(inst.midrib_angle_deg), 2),
            "pixels_per_mm": round(float(pixels_per_mm), 4) if (pixels_per_mm and np.isfinite(pixels_per_mm)) else np.nan,
            "is_calibrated_mm": is_calibrated_mm, "cf_source": cf_source, "scale_source": scale_src_str,
            "mask_path": inst.mask_path, "mask_is_upright": is_up, "contour_path": inst.contour_path, "ect_path": inst.ect_path,
            "petiole_length_px": pet_len_px,
            "petiole_width_px": round(float(inst.petiole_width_px), 4) if (inst.petiole_width_px and np.isfinite(inst.petiole_width_px)) else np.nan,
            "blade_length_px": bl_px, "blade_width_px": bw_px,
            "petiole_length_mm": pet_len_mm,
            "petiole_width_mm": round(float(inst.petiole_width_mm), 4) if (inst.petiole_width_mm and np.isfinite(inst.petiole_width_mm)) else np.nan,
            "blade_length_mm": bl_mm, "blade_width_mm": bw_mm, "petiole_to_blade_ratio": pet_ratio,
            "capitula_count": p_rep["capitula_count"], "log1p_capitulum_count": p_rep.get("log1p_capitulum_count", np.nan),
            "involucre_height_px": p_rep["involucre_height_px"], "involucre_width_px": p_rep["involucre_width_px"],
            "involucre_height_mm": p_rep["involucre_height_mm"], "involucre_width_mm": p_rep["involucre_width_mm"],
            "AR_inv": p_rep["AR_inv"],
            "leaf_zone": ("cauline" if (bauplan_plan["run_rosette_crown"] and is_calibrated_mm and np.isfinite(bl_mm) and 0.0 < float(bl_mm) < 6.0) else str(lz_info.get("leaf_zone", bauplan_plan["default_leaf_zone"]) or bauplan_plan["default_leaf_zone"])),
            "leaf_zone_confidence": round(max(float(lz_info["leaf_zone_confidence"]), 0.85), 4) if (is_calibrated_mm and np.isfinite(bl_mm) and 0.0 < float(bl_mm) < 6.0 and lz_info.get("leaf_zone_confidence") is not None and np.isfinite(lz_info["leaf_zone_confidence"])) else (0.85 if (is_calibrated_mm and np.isfinite(bl_mm) and 0.0 < float(bl_mm) < 6.0) else (round(float(lz_info["leaf_zone_confidence"]), 4) if lz_info.get("leaf_zone_confidence") is not None and np.isfinite(lz_info["leaf_zone_confidence"]) else np.nan)),
            "dist_from_crown_norm": round(float(lz_info["dist_from_crown_norm"]), 4) if lz_info.get("dist_from_crown_norm") is not None and np.isfinite(lz_info["dist_from_crown_norm"]) else np.nan,
            "cy_rel_plant_bbox": round(float(rel_y_map.get(inst.leaf_id, np.nan)), 4),
            "rosette_bbox_fallback_used": False,
        })
    if extracted_records:
        evaluate_rosette_abaxial_leaf_flags(extracted_records)

    crowns_out = {int(k): (float(v[0]), float(v[1])) for k, v in crowns_by_pid.items() if isinstance(v, (tuple, list)) and len(v) >= 2} if isinstance(crowns_by_pid, dict) else {}
    apply_vestiture_sidecar_to_sheet(img_bgr, extracted_records, by_plant_pet, crowns_out, pixels_per_mm=pixels_per_mm if is_calibrated_mm else None)
    partial_vest_recs = score_partial_leaves_for_sheet(cat, img_bgr, sheet_parcel.get("partial_leaf_detections") or (), extracted_records, by_plant_pet, crowns_out, archival_boxes=sheet_parcel.get("archival_boxes") or (), pixels_per_mm=pixels_per_mm if is_calibrated_mm else None)
    if bauplan.vision_routing.enable_root_stolon_sidecar:
        apply_roots_habit_sidecar_to_sheet(img_bgr, sheet_parcel.get("root_detections") or (), by_plant_pet, crowns_out, pixels_per_mm=pixels_per_mm if is_calibrated_mm else None)
    centroids_out = {int(k): (float(v[0]), float(v[1])) for k, v in rosette_centroids.items() if v is not None}
    return _VoucherFinalizeBundle(
        catalog_number=cat, image_path=str(img_path), extracted_records=extracted_records, failure_record=None,
        repro_record=repro_summary, pheno_record=pheno_rec, repro_by_pid=repro_by_pid, pheno_by_pid=pheno_by_pid,
        crowns_by_pid=crowns_out, rosette_centroids_by_pid=centroids_out, by_plant_petiole=by_plant_pet,
        contour_coords_by_leaf=sheet_parcel["contours_by_leaf"], partial_vestiture_records=partial_vest_recs,
    )


assemble_organismal_voucher_readout = assemble_packera_voucher_readout

__all__ = ["assemble_packera_voucher_readout", "assemble_organismal_voucher_readout"]
