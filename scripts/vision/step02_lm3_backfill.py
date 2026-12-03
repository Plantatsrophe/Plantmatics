#!/usr/bin/env python3
"""
Fast zero-GPU CPU backfill reading cached LeafMachine3 SQLite detections
(`data/lm3_project/plantmatics/plantmatics.sqlite`), `stem_to_catalog.json`,
`data/masks/`, and `data/raw_vouchers/` to idempotently:
  1. Unscale `work_scale`-shrunk upright `contour_xy_json` coordinates back to
     native full-resolution sheet pixels (eliminating `log_centsize` DPI bias).
  2. Refresh dissected-leaf QC (`efa_qc_pass`, `ect_qc_pass`, `qc_flag_reason`,
     `bilateral_lobe_symmetry`) and persist `auriculate_clasping_score`.
  3. Populate Tier 2 CPU botanical descriptors: 10 leaf vestiture/texture fields,
     sinus/lobe/tooth traits, ray-corona & phyllary melanism, underground root/
     rhizome/stolon habit, stem-axil wool, and corymb spatial architecture.
"""

from __future__ import annotations

import argparse
import json
import logging
import math
import os
import sqlite3
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.core.db import get_db_connection
from scripts.vision.lm3_compat import measure_lm3_white_peak_and_roughness
from scripts.vision.step02_botanical_extractors import (
    estimate_sheet_border_paper_lab,
    extract_capitulum_ray_and_phyllary_metrics,
    extract_leaf_sinus_and_lobe_traits,
    extract_leaf_vestiture_texture,
    extract_root_habit_and_corymb_geometry,
)
from scripts.vision.step02_leaf_traits_utils import evaluate_leaf_damage_and_fold_qc
from scripts.vision.step02_leaf_zone_geometry import compute_auriculate_clasping_score
from scripts.vision.step02_vestiture_resolution_gate import (
    DEFAULT_VESTITURE_GATE, VestitureResolutionGate, compute_sheet_optical_acuity,
    get_cached_ro_sqlite_conn, load_native_leaf_polys_and_midveins,
    rasterize_matched_native_leaf_mask, sheet_passes_vestiture_resolution_gate,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("Step02LM3Backfill")


def _fopt(val: Any) -> Optional[float]:
    if val is None:
        return None
    try:
        fv = float(val)
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def _resolve_path(raw_p: Any, fallback_dir: Path) -> Optional[Path]:
    s = str(raw_p or "").strip()
    if s and s.lower() not in {"nan", "none", "na"}:
        p = Path(s)
        for cand in (p, PROJECT_ROOT / s, fallback_dir / p.name):
            if cand.is_file():
                return cand
    return None


def _resolve_voucher_img(raw_p: Any, cat: str, data_dir: Path) -> Optional[Path]:
    p = _resolve_path(raw_p, data_dir / "raw_vouchers")
    if p is not None:
        return p
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        cand = data_dir / "raw_vouchers" / f"{cat}{ext}"
        if cand.is_file():
            return cand
    return None


def _load_lm3_sheet_metadata(lm3_db: Path, stem_json: Path) -> Dict[str, Dict[str, Any]]:
    """Read work_scale, Roots boxes, Flower boxes, and specimen_mask paths per catalogNumber."""
    if not lm3_db.is_file():
        return {}
    stem_to_cat: Dict[str, str] = {}
    if stem_json.is_file():
        with stem_json.open("r", encoding="utf-8") as fh:
            raw_m = json.load(fh)
        for stem, info in raw_m.items():
            if isinstance(info, dict) and info.get("catalogNumber"):
                stem_to_cat[str(stem)] = str(info["catalogNumber"]).strip()
            elif isinstance(info, str):
                stem_to_cat[str(stem)] = info.strip()

    conn = sqlite3.connect(f"file:{lm3_db.resolve()}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        sid_to_meta: Dict[int, Dict[str, Any]] = {}
        out: Dict[str, Dict[str, Any]] = {}
        for r in conn.execute(
            "SELECT specimen_id, image_stem, work_scale, original_width, original_height FROM specimen"
        ).fetchall():
            stem = str(r["image_stem"] or "").strip()
            cat = stem_to_cat.get(stem, stem)
            ws = float(r["work_scale"] or 1.0)
            if not math.isfinite(ws) or ws <= 0.0:
                ws = 1.0
            meta = {
                "specimen_id": int(r["specimen_id"]),
                "work_scale": ws,
                "orig_w": int(r["original_width"] or 0),
                "orig_h": int(r["original_height"] or 0),
                "roots": [],
                "flowers": [],
                "spec_mask_path": "",
            }
            sid_to_meta[int(r["specimen_id"])] = meta
            out[cat] = meta

        for mr in conn.execute("SELECT specimen_id, mask_path FROM specimen_mask").fetchall():
            m = sid_to_meta.get(int(mr["specimen_id"]))
            if m is not None and mr["mask_path"]:
                m["spec_mask_path"] = str(mr["mask_path"])

        for dr in conn.execute(
            "SELECT specimen_id, cls_id, x1, y1, x2, y2 FROM plant_detection WHERE suppressed = 0 AND cls_id IN (4, 5, 7)"
        ).fetchall():
            m = sid_to_meta.get(int(dr["specimen_id"]))
            if m is None:
                continue
            ws = float(m["work_scale"])
            inv_ws = 1.0 / ws if ws > 0.0 else 1.0
            y1 = max(0, int(round(float(dr["y1"] or 0.0) * inv_ws)))
            x1 = max(0, int(round(float(dr["x1"] or 0.0) * inv_ws)))
            y2 = max(y1 + 1, int(round(float(dr["y2"] or 0.0) * inv_ws)))
            x2 = max(x1 + 1, int(round(float(dr["x2"] or 0.0) * inv_ws)))
            if int(dr["cls_id"]) == 7:
                m["roots"].append((y1, x1, y2, x2))
            else:
                m["flowers"].append((y1, x1, y2, x2, int(dr["cls_id"])))
        return out
    finally:
        conn.close()


def _unscale_contour_json(raw_json: str, inv_ws: float) -> Optional[str]:
    if not raw_json or not math.isfinite(inv_ws) or inv_ws <= 0.0:
        return None
    try:
        pts = json.loads(raw_json)
        if not isinstance(pts, list) or len(pts) < 10:
            return None
        scaled = [[round(float(p[0]) * inv_ws, 3), round(float(p[1]) * inv_ws, 3)] for p in pts if len(p) >= 2]
        return json.dumps(scaled, separators=(",", ":")) if len(scaled) >= 10 else None
    except Exception:
        return None


def _process_voucher_sheet_worker(job: Dict[str, Any]) -> Dict[str, Any]:
    """Process one herbarium sheet (all its leaves, plant_individuals, and capitula)."""
    cat = str(job["catalogNumber"])
    data_dir = Path(job["data_dir"])
    lm3 = job.get("lm3") or {}
    ws = float(lm3.get("work_scale") or 1.0)
    if not math.isfinite(ws) or ws <= 0.0:
        ws = 1.0

    img_p = _resolve_voucher_img(job.get("image_path"), cat, data_dir)
    sheet_bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR) if img_p is not None else None
    paper_lab = estimate_sheet_border_paper_lab(sheet_bgr)
    sh, sw = (int(sheet_bgr.shape[0]), int(sheet_bgr.shape[1])) if (sheet_bgr is not None and sheet_bgr.size > 0) else (0, 0)
    v_ppm = _fopt(job.get("voucher_ppm"))
    v_cal = bool(job.get("voucher_is_cal") in (1, True, "1", "TRUE", "true"))
    gate = VestitureResolutionGate(**job["gate_kwargs"]) if job.get("gate_kwargs") else DEFAULT_VESTITURE_GATE
    sheet_acuity = compute_sheet_optical_acuity(sheet_bgr, v_ppm, target_px_per_mm=gate.target_px_per_mm) if (v_cal and v_ppm is not None and v_ppm >= gate.min_px_per_mm) else float("nan")
    sheet_vest_ok = sheet_passes_vestiture_resolution_gate(v_ppm, v_cal, sheet_acuity, gate)

    spec_mask = None
    sm_p = _resolve_path(lm3.get("spec_mask_path"), data_dir / "lm3_project/plantmatics/_specimen_masks")
    if sm_p is not None and sh > 0 and sw > 0:
        sm_raw = cv2.imread(str(sm_p), cv2.IMREAD_GRAYSCALE)
        if sm_raw is not None and sm_raw.size > 0:
            spec_mask = ((sm_raw > 0).astype(np.uint8)) * 255
            if spec_mask.shape[:2] != (sh, sw):
                spec_mask = cv2.resize(spec_mask, (sw, sh), interpolation=cv2.INTER_NEAREST)

    polys_list, mid_by_det = ([], {})
    if sheet_vest_ok and sheet_bgr is not None and lm3.get("specimen_id") is not None:
        polys_list, mid_by_det = load_native_leaf_polys_and_midveins(get_cached_ro_sqlite_conn(job.get("lm3_db")), int(lm3["specimen_id"]), ws)

    leaf_updates: List[Tuple[Any, ...]] = []
    for lr in job["leaves"]:
        pid, lid = int(lr["plant_individual_id"]), int(lr["leaf_id"])
        is_up = bool(lr.get("mask_is_upright") in (1, True, "1", "TRUE", "true"))
        existing_ws = _fopt(lr.get("work_scale"))
        new_cjson = None
        if existing_ws is None and is_up and 0.05 < ws < 0.9995 and lr.get("contour_xy_json"):
            new_cjson = _unscale_contour_json(str(lr["contour_xy_json"]), 1.0 / ws)
        eff_ws = existing_ws if existing_ws is not None else ws

        m_p = _resolve_path(lr.get("mask_path"), data_dir / "masks")
        mask_u8 = None
        if m_p is not None:
            m_raw = cv2.imread(str(m_p), cv2.IMREAD_GRAYSCALE)
            if m_raw is not None and int(np.count_nonzero(m_raw)) > 0:
                mask_u8 = ((m_raw > 0).astype(np.uint8)) * 255

        # Re-evaluate upgraded dissected-leaf QC + ect_qc_pass
        tr_px, bl_px = _fopt(lr.get("lamina_trace_length_px")), _fopt(lr.get("blade_length_px"))
        sin_v = (tr_px / bl_px) if (tr_px is not None and bl_px is not None and bl_px > 1.0) else float("nan")
        b_rough = float(measure_lm3_white_peak_and_roughness(mask_u8, None)["boundary_roughness"]) if mask_u8 is not None else None
        is_cal = bool(lr.get("is_calibrated_mm") in (1, True, "1", "TRUE", "true"))
        prev_reason = str(lr.get("qc_flag_reason") or "")
        is_archival = "NON_PLANT_ARCHIVAL_ARTIFACT" in prev_reason
        is_nested = "NESTED_SUBLOBE_DUPLICATE" in prev_reason
        qc_ev = evaluate_leaf_damage_and_fold_qc(
            oriented_mask_u8=mask_u8,
            solidity=float(_fopt(lr.get("solidity")) or 0.85),
            bilateral_dice=float(_fopt(lr.get("bilateral_dice")) or 0.85),
            si_a=float(_fopt(lr.get("si_a")) or 0.0),
            lm3_gates_pass=bool(lr.get("lm3_gates_pass") in (1, True, "1", None)),
            n_lamina_components=int(lr.get("n_lamina_components") or 1),
            detector_class_id=int(lr.get("detector_class_id") or 0),
            segment_partial_leaves=False,
            is_crop_clipped=bool(lr.get("is_crop_clipped") in (1, True, "1")),
            hole_area_frac=float(_fopt(lr.get("hole_area_frac")) or 0.0),
            enclosed_void_frac=float(_fopt(lr.get("enclosed_void_frac")) or 0.0),
            is_geometric_fallback_pose=True,
            archetype_score=_fopt(lr.get("archetype_score")),
            lamina_curvature=_fopt(lr.get("lamina_curvature")),
            sinuosity=(sin_v if math.isfinite(sin_v) else None),
            used_frac=None,
            boundary_roughness=b_rough,
            blade_cie_l_sd=_fopt(lr.get("blade_cie_l_sd")),
            blade_length_mm=_fopt(lr.get("blade_length_mm")),
            is_calibrated_mm=is_cal,
        )
        reasons = [t for t in str(qc_ev["qc_flag_reason"]).split(";") if t and t != "PASS"]
        if is_archival and "NON_PLANT_ARCHIVAL_ARTIFACT" not in reasons:
            reasons.insert(0, "NON_PLANT_ARCHIVAL_ARTIFACT")
        if is_nested and "NESTED_SUBLOBE_DUPLICATE" not in reasons:
            reasons.append("NESTED_SUBLOBE_DUPLICATE")
        efa_ok = 1 if len(reasons) == 0 else 0
        ect_ok = 1 if (bool(qc_ev.get("ect_qc_pass", False)) and not is_archival and not is_nested) else 0
        qc_str = "PASS" if efa_ok else ";".join(reasons)
        bls_ok = 1 if bool(qc_ev.get("bilateral_lobe_symmetry", False)) else 0

        pet_r = float(_fopt(lr.get("petiole_to_blade_ratio")) or 0.0)
        auric = round(float(compute_auriculate_clasping_score(lr, pet_r)), 4)

        ppm = _fopt(lr.get("pixels_per_mm"))
        ppm_mask = (ppm * eff_ws) if (ppm is not None and is_up) else ppm
        sl_tr = extract_leaf_sinus_and_lobe_traits(mask_u8, pixels_per_mm=ppm_mask, is_calibrated_mm=is_cal)

        # Strict native full-resolution sheet RGB crop + native polygon mask (never work_scale-shrunk Lamina_RGB)
        rgb_crop, vest_mask, mid_kps, patch_orig = None, None, None, (0, 0)
        if sheet_vest_ok and sheet_bgr is not None and sh > 0 and sw > 0:
            x1, y1 = max(0, int(lr.get("bbox_x1") or 0)), max(0, int(lr.get("bbox_y1") or 0))
            x2, y2 = min(sw, int(lr.get("bbox_x2") or 0)), min(sh, int(lr.get("bbox_y2") or 0))
            if (x2 - x1) >= 20 and (y2 - y1) >= 20:
                rgb_crop = cv2.cvtColor(sheet_bgr[y1:y2, x1:x2], cv2.COLOR_BGR2RGB)
                patch_orig = (x1, y1)
                sm_crop = spec_mask[y1:y2, x1:x2] if spec_mask is not None else None
                if polys_list:
                    vest_mask, mid_kps = rasterize_matched_native_leaf_mask((x1, y1, x2, y2), polys_list, mid_by_det, ws, sm_crop)
                elif not is_up and mask_u8 is not None and mask_u8.shape[:2] == (y2 - y1, x2 - x1):
                    vest_mask = mask_u8
                else:
                    vest_mask = sm_crop
        vtex = extract_leaf_vestiture_texture(
            rgb_crop, vest_mask, paper_lab=paper_lab, pixels_per_mm=v_ppm, is_calibrated_mm=v_cal,
            sheet_acuity=sheet_acuity, keypoints_31=mid_kps, patch_origin_xy=patch_orig, gate=gate,
        )

        leaf_updates.append((
            new_cjson, round(eff_ws, 6), bls_ok, efa_ok, ect_ok, qc_str, auric,
            _fopt(sl_tr["sinus_indentation_ratio"]), sl_tr["lateral_lobe_count"], _fopt(sl_tr["tooth_freq_per_cm"]),
            _fopt(vtex["vest_gabor_aniso"]), _fopt(vtex["vest_gabor_fine"]),
            _fopt(vtex["vest_glcm_dissim"]), _fopt(vtex["vest_glcm_contrast"]),
            _fopt(vtex["vest_glcm_homog"]), _fopt(vtex["vest_lbp3_entropy"]),
            _fopt(vtex["vest_lap_hf_energy"]), _fopt(vtex["vest_chroma_med"]),
            _fopt(vtex["vest_white_wool_frac"]), _fopt(vtex["vest_wool_whiteness_idx"]),
            cat, pid, lid,
        ))

    # Plant-individual root/axil + reproductive ray-corona/phyllary/corymb metrics
    roots_all = lm3.get("roots") or []
    flowers_all = lm3.get("flowers") or []
    f_boxes_all = [(f[0], f[1], f[2], f[3]) for f in flowers_all]
    f_one_boxes = [(f[0], f[1], f[2], f[3]) for f in flowers_all if int(f[4]) == 4] or f_boxes_all
    pids = job["pids"]

    # Partition flowers to nearest crown when multi-ramet
    crowns = {int(p["plant_individual_id"]): (_fopt(p.get("crown_x")), _fopt(p.get("crown_y"))) for p in pids}
    valid_crowns = {k: (v[0], v[1]) for k, v in crowns.items() if v[0] is not None and v[1] is not None}

    pi_updates: List[Tuple[Any, ...]] = []
    repro_updates: List[Tuple[Any, ...]] = []
    for pinfo in pids:
        pid = int(pinfo["plant_individual_id"])
        cxy = valid_crowns.get(pid)
        if len(valid_crowns) > 1 and cxy is not None:
            p_fboxes = [
                b for b in f_boxes_all
                if min(valid_crowns.keys(), key=lambda k: math.hypot(0.5 * (b[1] + b[3]) - valid_crowns[k][0], 0.5 * (b[0] + b[2]) - valid_crowns[k][1])) == pid
            ] or f_boxes_all
            p_fone = [
                b for b in f_one_boxes
                if min(valid_crowns.keys(), key=lambda k: math.hypot(0.5 * (b[1] + b[3]) - valid_crowns[k][0], 0.5 * (b[0] + b[2]) - valid_crowns[k][1])) == pid
            ] or f_one_boxes
        else:
            p_fboxes, p_fone = f_boxes_all, f_one_boxes

        rh = extract_root_habit_and_corymb_geometry(
            roots_all, p_fboxes, cxy, v_ppm, v_cal,
            sheet_bgr=sheet_bgr, spec_mask=spec_mask, n_rosette_shoots=max(1, len(pids)),
            sheet_acuity=sheet_acuity, gate=gate,
        )
        pi_updates.append((
            _fopt(rh["root_spread_ar"]), _fopt(rh["stolon_bridge_score"]),
            _fopt(rh["root_crown_width_mm"]), _fopt(rh["root_branching_density"]),
            _fopt(rh["axil_wool_gabor_aniso"]), _fopt(rh["axil_wool_glcm_contrast"]),
            cat, pid,
        ))
        rc_list = []
        if sheet_bgr is not None and sh > 0 and sw > 0:
            for b in p_fone[:8]:
                crop = sheet_bgr[max(0, b[0]) : min(sh, b[2]), max(0, b[1]) : min(sw, b[3])]
                if crop is not None and crop.size > 0:
                    rc_list.append(extract_capitulum_ray_and_phyllary_metrics(crop, pixels_per_mm=v_ppm, is_calibrated_mm=v_cal, sheet_acuity=sheet_acuity, gate=gate))
        meds: Dict[str, Optional[float]] = {}
        for mk in ("ray_corona_protrusion", "ray_fourier_power", "phyllary_tip_melanism_l", "phyllary_tip_melanism_a", "phyllary_glcm_contrast"):
            vals = [d[mk] for d in rc_list if math.isfinite(d[mk])]
            meds[mk] = round(float(np.median(vals)), 4) if vals else None
        repro_updates.append((
            meds["ray_corona_protrusion"], meds["ray_fourier_power"],
            meds["phyllary_tip_melanism_l"], meds["phyllary_tip_melanism_a"], meds["phyllary_glcm_contrast"],
            _fopt(rh["corymb_span_mm"]), _fopt(rh["corymb_flatness_ratio"]), _fopt(rh["corymb_peduncle_spacing_mm"]),
            cat, pid,
        ))

    return {"leaf_updates": leaf_updates, "pi_updates": pi_updates, "repro_updates": repro_updates}


def run_step02_lm3_backfill(
    db_path: Optional[Path] = None,
    data_dir: Path = PROJECT_ROOT / "data",
    workers: Optional[int] = None,
    limit: Optional[int] = None,
    vestiture_gate: VestitureResolutionGate = DEFAULT_VESTITURE_GATE,
) -> Dict[str, int]:
    """Execute idempotent multi-core CPU backfill across all Tier A vouchers."""
    lm3_db = data_dir / "lm3_project/plantmatics/plantmatics.sqlite"
    stem_json = data_dir / "lm3_project/stem_to_catalog.json"
    lm3_meta = _load_lm3_sheet_metadata(lm3_db, stem_json)
    logger.info("Loaded cached LM3 metadata for %d specimens (vestiture gate: >=%.1f px/mm, acuity >=%.1f)", len(lm3_meta), vestiture_gate.min_px_per_mm, vestiture_gate.min_sheet_acuity)

    conn = get_db_connection(db_path=db_path)
    conn.row_factory = sqlite3.Row
    try:
        v_rows = {
            str(r["catalogNumber"]): dict(r)
            for r in conn.execute("SELECT catalogNumber, image_path, pixels_per_mm, is_calibrated_mm FROM vouchers").fetchall()
        }
        el_by_cat: Dict[str, List[Dict[str, Any]]] = {}
        for r in conn.execute(
            """
            SELECT catalogNumber, plant_individual_id, leaf_id, mask_path, mask_is_upright,
                   contour_xy_json, work_scale, solidity, bilateral_dice, si_a, lm3_gates_pass,
                   n_lamina_components, detector_class_id, is_crop_clipped, hole_area_frac,
                   enclosed_void_frac, archetype_score, lamina_curvature, lamina_trace_length_px,
                   blade_length_px, blade_length_mm, blade_cie_l_sd, pixels_per_mm, is_calibrated_mm,
                   petiole_to_blade_ratio, basal_cordate_index, bbox_x1, bbox_y1, bbox_x2, bbox_y2,
                   qc_flag_reason
            FROM extracted_leaves
            ORDER BY catalogNumber, plant_individual_id, leaf_id
            """
        ).fetchall():
            rec = dict(r)
            el_by_cat.setdefault(str(rec["catalogNumber"]), []).append(rec)

        pi_by_cat: Dict[str, List[Dict[str, Any]]] = {}
        for r in conn.execute("SELECT catalogNumber, plant_individual_id, crown_x, crown_y FROM plant_individuals").fetchall():
            pi_by_cat.setdefault(str(r["catalogNumber"]), []).append(dict(r))

        cats = sorted(set(el_by_cat.keys()) | set(pi_by_cat.keys()))
        if limit is not None and limit > 0:
            cats = cats[: int(limit)]

        gate_kw = {
            "min_px_per_mm": vestiture_gate.min_px_per_mm, "target_px_per_mm": vestiture_gate.target_px_per_mm,
            "min_sheet_acuity": vestiture_gate.min_sheet_acuity, "interior_erode_mm": vestiture_gate.interior_erode_mm,
            "midrib_exclude_mm": vestiture_gate.midrib_exclude_mm, "min_interior_px": vestiture_gate.min_interior_px,
            "require_calibrated_mm": vestiture_gate.require_calibrated_mm,
        }
        lm3_db_str = str(lm3_db) if lm3_db.is_file() else None
        jobs = [
            {
                "catalogNumber": cat, "data_dir": str(data_dir), "lm3_db": lm3_db_str, "gate_kwargs": gate_kw,
                "image_path": (v_rows.get(cat) or {}).get("image_path"),
                "voucher_ppm": (v_rows.get(cat) or {}).get("pixels_per_mm"),
                "voucher_is_cal": (v_rows.get(cat) or {}).get("is_calibrated_mm"),
                "lm3": lm3_meta.get(cat, {}),
                "leaves": el_by_cat.get(cat, []), "pids": pi_by_cat.get(cat, []),
            }
            for cat in cats
        ]
        n_w = max(1, min(resolve_max_workers(workers, cap=24), len(jobs) or 1))
        logger.info("Running CPU Step 02 backfill across %d vouchers using %d workers...", len(jobs), n_w)

        leaf_sql = """
            UPDATE extracted_leaves
            SET contour_xy_json = COALESCE(?, contour_xy_json), work_scale = ?,
                bilateral_lobe_symmetry = ?, efa_qc_pass = ?, ect_qc_pass = ?, qc_flag_reason = ?,
                auriculate_clasping_score = ?, sinus_indentation_ratio = ?, lateral_lobe_count = ?,
                tooth_freq_per_cm = ?, vest_gabor_aniso = ?, vest_gabor_fine = ?,
                vest_glcm_dissim = ?, vest_glcm_contrast = ?, vest_glcm_homog = ?,
                vest_lbp3_entropy = ?, vest_lap_hf_energy = ?, vest_chroma_med = ?,
                vest_white_wool_frac = ?, vest_wool_whiteness_idx = ?
            WHERE catalogNumber = ? AND plant_individual_id = ? AND leaf_id = ?
        """
        pi_sql = """
            UPDATE plant_individuals
            SET root_spread_ar = ?, stolon_bridge_score = ?, root_crown_width_mm = ?,
                root_branching_density = ?, axil_wool_gabor_aniso = ?, axil_wool_glcm_contrast = ?
            WHERE catalogNumber = ? AND plant_individual_id = ?
        """
        repro_sql = """
            UPDATE voucher_reproductive_phenology
            SET ray_corona_protrusion = ?, ray_fourier_power = ?, phyllary_tip_melanism_l = ?,
                phyllary_tip_melanism_a = ?, phyllary_glcm_contrast = ?, corymb_span_mm = ?,
                corymb_flatness_ratio = ?, corymb_peduncle_spacing_mm = ?
            WHERE catalogNumber = ? AND plant_individual_id = ?
        """

        n_leaves, n_pis, n_repro = 0, 0, 0
        leaf_buf: List[Tuple[Any, ...]] = []
        pi_buf: List[Tuple[Any, ...]] = []
        repro_buf: List[Tuple[Any, ...]] = []

        def _flush() -> None:
            nonlocal n_leaves, n_pis, n_repro
            with conn:
                if leaf_buf:
                    conn.executemany(leaf_sql, leaf_buf); n_leaves += len(leaf_buf); leaf_buf.clear()
                if pi_buf:
                    conn.executemany(pi_sql, pi_buf); n_pis += len(pi_buf); pi_buf.clear()
                if repro_buf:
                    conn.executemany(repro_sql, repro_buf); n_repro += len(repro_buf); repro_buf.clear()

        if n_w == 1:
            it = map(_process_voucher_sheet_worker, jobs)
            for idx, res in enumerate(it, 1):
                leaf_buf.extend(res["leaf_updates"]); pi_buf.extend(res["pi_updates"]); repro_buf.extend(res["repro_updates"])
                if idx % 250 == 0:
                    _flush()
        else:
            with ProcessPoolExecutor(max_workers=n_w) as ex:
                for idx, res in enumerate(ex.map(_process_voucher_sheet_worker, jobs, chunksize=8), 1):
                    leaf_buf.extend(res["leaf_updates"]); pi_buf.extend(res["pi_updates"]); repro_buf.extend(res["repro_updates"])
                    if idx % 250 == 0:
                        _flush()
                        if idx % 1500 == 0:
                            logger.info("Backfill progress: %d/%d vouchers (%d leaves updated)", idx, len(jobs), n_leaves)
        _flush()
        logger.info("Step 02 LM3 backfill complete: %d leaves, %d plant_individuals, %d repro rows updated.", n_leaves, n_pis, n_repro)
        return {"vouchers": len(jobs), "leaves": n_leaves, "plant_individuals": n_pis, "repro": n_repro}
    finally:
        conn.close()


def main(argv: Optional[List[str]] = None) -> None:
    ap = argparse.ArgumentParser(description="Zero-GPU CPU Step 02 LM3 backfill & Tier 2 botanical extractor.")
    ap.add_argument("--db", type=Path, default=None)
    ap.add_argument("--data-dir", type=Path, default=PROJECT_ROOT / "data")
    ap.add_argument("--workers", "-j", type=int, default=None)
    ap.add_argument("--limit", type=int, default=None, help="Optional voucher limit for smoke testing.")
    ap.add_argument("--min-vest-px-per-mm", type=float, default=DEFAULT_VESTITURE_GATE.min_px_per_mm)
    ap.add_argument("--min-vest-acuity", type=float, default=DEFAULT_VESTITURE_GATE.min_sheet_acuity)
    args = ap.parse_args(argv)
    gate = VestitureResolutionGate(min_px_per_mm=float(args.min_vest_px_per_mm), target_px_per_mm=float(args.min_vest_px_per_mm), min_sheet_acuity=float(args.min_vest_acuity))
    run_step02_lm3_backfill(db_path=args.db, data_dir=args.data_dir, workers=args.workers, limit=args.limit, vestiture_gate=gate)


if __name__ == "__main__":
    main()
