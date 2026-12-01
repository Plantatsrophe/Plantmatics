#!/usr/bin/env python3
"""Step 02 CPU rescore workers and native LeafMachine3 ruler-calibration backfill helpers."""

from __future__ import annotations

import logging
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.leaf_geometry_utils import compute_lm3_shape_metrics
from scripts.vision.lm3_compat import measure_lm3_white_peak_and_roughness, rotate_image
from scripts.vision.lm3_data_loader import _CALIBRATED_SCALE_SOURCES, load_ruler_calibrations
from scripts.vision.step02_leaf_traits_utils import (
    evaluate_leaf_damage_and_fold_qc, extract_packera_leaf_margin_and_base_traits, measure_enclosed_interlobe_void_frac,
)
from scripts.vision.step02_nested_sublobe_guard import flag_nested_sublobe_duplicates_in_df

logger = logging.getLogger("RescoreStep02")
_FACADE_MOD = "scripts.vision.rescore_step02_qc_and_zones"
_ORIG_GLOBALS: Dict[str, Any] = {}

_QC_INPUT_COLS: Tuple[str, ...] = (
    "catalogNumber", "leaf_id", "mask_path", "crop_path", "image_path", "solidity", "circularity",
    "bilateral_dice", "si_a", "lm3_gates_pass", "n_lamina_components", "archetype_score",
    "lamina_curvature", "lamina_trace_length_px", "blade_length_px", "blade_length_mm", "blade_cie_l_sd",
    "bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2", "midrib_angle_deg",
    "detector_class_id", "hole_area_frac", "enclosed_void_frac", "is_crop_clipped",
    "mask_is_upright", "pixels_per_mm", "is_calibrated_mm", "scale_source",
    "voucher_px_per_mm", "voucher_is_cal", "basal_cordate_index",
    "margin_serration_index", "margin_tooth_acuteness", "terminal_lobe_area_frac",
)
_QC_RESULT_COLS: Tuple[str, ...] = (
    "solidity", "circularity", "enclosed_void_frac", "hole_area_frac", "is_crop_clipped", "detector_class_id",
    "bilateral_lobe_symmetry", "efa_qc_pass", "qc_flag_reason", "basal_cordate_index",
    "margin_serration_index", "margin_tooth_acuteness", "terminal_lobe_area_frac",
)


def _resolve_hook(name: str, local_val: Any, orig_globals: Optional[Dict[str, Any]] = None) -> Any:
    """Resolve facade or local test-patched symbol without introducing circular imports."""
    orig_map = orig_globals if orig_globals is not None else _ORIG_GLOBALS
    if local_val is not orig_map.get(name, local_val):
        return local_val
    mod = sys.modules.get(_FACADE_MOD)
    return getattr(mod, name, local_val) if mod is not None else local_val


def _resolve_mask_file(raw_mask_path: Any, data_dir: Path) -> Optional[Path]:
    s = str(raw_mask_path or "").strip()
    if not s or s.lower() in {"nan", "none", "na"}:
        return None
    proj_root, p = _resolve_hook("PROJECT_ROOT", PROJECT_ROOT), Path(s)
    return next((c for c in (p, data_dir / "masks" / p.name, proj_root / s, proj_root / "data" / "masks" / p.name) if c.is_file()), None)


def _resolve_voucher_image_file(raw_image_path: Any, catalog_number: str, data_dir: Path) -> Optional[Path]:
    proj_root = _resolve_hook("PROJECT_ROOT", PROJECT_ROOT)
    s, candidates = str(raw_image_path or "").strip(), []
    if s and s.lower() not in {"nan", "none", "na"}:
        p = Path(s)
        candidates.extend([p, proj_root / s, data_dir / "raw_vouchers" / p.name])
    cat_safe = str(catalog_number or "").strip()
    if cat_safe:
        for ext in (".webp", ".jpg", ".jpeg", ".png"):
            candidates.extend([data_dir / "raw_vouchers" / f"{cat_safe}{ext}", proj_root / "data" / "raw_vouchers" / f"{cat_safe}{ext}"])
    return next((c for c in candidates if c.is_file()), None)


def _resolve_crop_file(raw_crop_path: Any, data_dir: Path) -> Optional[Path]:
    s = str(raw_crop_path or "").strip()
    if not s or s.lower() in {"nan", "none", "na"}:
        return None
    proj_root, p = _resolve_hook("PROJECT_ROOT", PROJECT_ROOT), Path(s)
    return next((c for c in (p, proj_root / s, data_dir / "crops" / p.name, proj_root / "data" / "crops" / p.name) if c.is_file()), None)


def _align_rotated_patch_to_mask(patch_bgr: np.ndarray, target_hw: Tuple[int, int], pad_val: int = 255) -> np.ndarray:
    """Align a rotated sheet crop to an upright mask by 1:1 center-crop/pad or scale-matched resize."""
    th, tw = int(target_hw[0]), int(target_hw[1])
    ph, pw = int(patch_bgr.shape[0]), int(patch_bgr.shape[1])
    if (ph, pw) == (th, tw):
        return patch_bgr
    if th <= ph + 20 and tw <= pw + 20 and ph <= max(int(2.2 * th), th + 48) and pw <= max(int(2.2 * tw), tw + 48):
        canvas = np.full((th, tw, patch_bgr.shape[2]), pad_val, dtype=patch_bgr.dtype)
        sy0, sx0 = max(0, (ph - th) // 2), max(0, (pw - tw) // 2)
        dy0, dx0 = max(0, (th - ph) // 2), max(0, (tw - pw) // 2)
        copy_h, copy_w = min(ph - sy0, th - dy0), min(pw - sx0, tw - dx0)
        if copy_h > 0 and copy_w > 0:
            canvas[dy0 : dy0 + copy_h, dx0 : dx0 + copy_w] = patch_bgr[sy0 : sy0 + copy_h, sx0 : sx0 + copy_w]
        return canvas
    return cv2.resize(patch_bgr, (tw, th), interpolation=cv2.INTER_AREA)


def _eval_row_with_sheet(row: Dict[str, Any], data_dir: Path, seg_partial: bool, sheet_bgr: Optional[np.ndarray]) -> Dict[str, Any]:
    resolve_mask, resolve_crop = _resolve_hook("_resolve_mask_file", _resolve_mask_file), _resolve_hook("_resolve_crop_file", _resolve_crop_file)
    align_patch, rot_img = _resolve_hook("_align_rotated_patch_to_mask", _align_rotated_patch_to_mask), _resolve_hook("rotate_image", rotate_image)
    measure_void = _resolve_hook("measure_enclosed_interlobe_void_frac", measure_enclosed_interlobe_void_frac)
    extract_traits = _resolve_hook("extract_packera_leaf_margin_and_base_traits", extract_packera_leaf_margin_and_base_traits)
    compute_shape = _resolve_hook("compute_lm3_shape_metrics", compute_lm3_shape_metrics)
    eval_qc = _resolve_hook("evaluate_leaf_damage_and_fold_qc", evaluate_leaf_damage_and_fold_qc)
    m_file = resolve_mask(row.get("mask_path"), data_dir)
    m_raw = cv2.imread(str(m_file), cv2.IMREAD_GRAYSCALE) if m_file is not None else None
    mask_u8 = (((m_raw > 0).astype(np.uint8)) * 255) if (m_raw is not None and np.count_nonzero(m_raw) > 0) else None
    _fval = lambda k, d: float(row[k]) if (row.get(k) is not None and pd.notna(row.get(k))) else d
    _ival = lambda k, d: int(row[k]) if (row.get(k) is not None and pd.notna(row.get(k))) else d

    sol_val, circ_val = _fval("solidity", 0.85), _fval("circularity", float("nan"))
    bd_val, sia_val = _fval("bilateral_dice", 0.85), _fval("si_a", 0.0)
    gp_val, ncc_val, dcid_val = bool(_ival("lm3_gates_pass", 1)), _ival("n_lamina_components", 1), _ival("detector_class_id", 0)
    haf_val, clipped_val, evf_val = _fval("hole_area_frac", 0.0), bool(_ival("is_crop_clipped", 0)), _fval("enclosed_void_frac", 0.0)
    arch_val, curv_val = _fval("archetype_score", float("nan")), _fval("lamina_curvature", float("nan"))
    tr_px, bl_px = _fval("lamina_trace_length_px", float("nan")), _fval("blade_length_px", float("nan"))
    sin_val = (tr_px / bl_px) if (np.isfinite(tr_px) and np.isfinite(bl_px) and bl_px > 1.0) else float("nan")
    lsd_val, bl_mm, is_cal = _fval("blade_cie_l_sd", float("nan")), _fval("blade_length_mm", float("nan")), bool(_ival("is_calibrated_mm", 0))
    packera_traits = {k: _fval(k, float("nan")) for k in ("basal_cordate_index", "margin_serration_index", "margin_tooth_acuteness", "terminal_lobe_area_frac")}
    used_frac_v, b_rough_v = None, None

    if mask_u8 is not None:
        hm, wm = mask_u8.shape[:2]
        if any(int(np.count_nonzero(b)) > max(6, int(round(0.06 * max(hm, wm)))) for b in (mask_u8[0, :], mask_u8[-1, :], mask_u8[:, 0], mask_u8[:, -1])):
            clipped_val = True
        evf_val, packera_traits, shape_m = float(measure_void(mask_u8, hole_mask=None)), extract_traits(mask_u8, oriented_points=None), compute_shape(mask_u8)
        if shape_m["area_px"] > 0.0:
            sol_val, circ_val = round(float(shape_m["solidity"]), 4), round(float(shape_m["circularity"]), 4)
        rgb_patch, c_f, ys_fg, xs_fg = None, resolve_crop(row.get("crop_path"), data_dir), *np.where(mask_u8 > 0)
        fg_m = mask_u8[ys_fg.min() : ys_fg.max() + 1, xs_fg.min() : xs_fg.max() + 1] if ys_fg.size > 0 else mask_u8
        fh, fw = fg_m.shape[:2]
        if c_f is not None:
            cb = cv2.imread(str(c_f), cv2.IMREAD_COLOR)
            if cb is not None and cb.size > 0:
                rgb_patch = cv2.cvtColor(cb if cb.shape[:2] == (fh, fw) else cv2.resize(cb, (fw, fh), interpolation=cv2.INTER_AREA), cv2.COLOR_BGR2RGB)
        elif sheet_bgr is not None and all(pd.notna(row.get(k)) for k in ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2")):
            sh_h, sh_w = sheet_bgr.shape[:2]
            ws_s = min(1.0, 3200.0 / max(sh_h, sh_w, 1))
            bl_est = bl_px if (np.isfinite(bl_px) and bl_px > 1.0) else (fh / max(ws_s, 1e-3))
            s_m = ws_s if abs((fh / max(bl_est, 1.0)) - ws_s) < abs((fh / max(bl_est, 1.0)) - 1.0) else 1.0
            cx, cy = 0.5 * (float(row["bbox_x1"]) + float(row["bbox_x2"])), 0.5 * (float(row["bbox_y1"]) + float(row["bbox_y2"]))
            rad = int(np.ceil(0.65 * np.hypot(max(float(row["bbox_x2"]) - float(row["bbox_x1"]), fw / max(s_m, 1e-3)), max(float(row["bbox_y2"]) - float(row["bbox_y1"]), fh / max(s_m, 1e-3))))) + 16
            wx1, wy1 = max(0, int(round(cx)) - rad), max(0, int(round(cy)) - rad)
            win = sheet_bgr[wy1 : min(sh_h, int(round(cy)) + rad), wx1 : min(sh_w, int(round(cx)) + rad)]
            if win.size > 0:
                is_up, ma_v = (True if pd.isna(row.get("mask_is_upright")) else bool(_ival("mask_is_upright", 1))), _fval("midrib_angle_deg", -90.0)
                ang_cw = ((-(ma_v + 90.0)) % 360.0) if (is_up and np.isfinite(ma_v)) else 0.0
                M = cv2.getRotationMatrix2D((cx - wx1, cy - wy1), -ang_cw, s_m)
                M[0, 2] += (fw * 0.5) - (cx - wx1)
                M[1, 2] += (fh * 0.5) - (cy - wy1)
                rgb_patch = cv2.cvtColor(cv2.warpAffine(win, M, (fw, fh), flags=cv2.INTER_LINEAR, borderValue=(0, 0, 0)), cv2.COLOR_BGR2RGB)
        core_fg = cv2.erode(fg_m, np.ones((3, 3), dtype=np.uint8), iterations=1) if rgb_patch is not None else fg_m
        eval_m = (((core_fg if np.count_nonzero(core_fg) >= 200 else fg_m) > 0) & (rgb_patch.max(axis=2) > 0)).astype(np.uint8) * 255 if rgb_patch is not None else fg_m
        used_frac_v = float(measure_lm3_white_peak_and_roughness(eval_m, rgb_patch)["used_frac"]) if rgb_patch is not None else None
        b_rough_v = float(measure_lm3_white_peak_and_roughness(fg_m, None)["boundary_roughness"])

    qc_res = eval_qc(
        oriented_mask_u8=mask_u8, solidity=sol_val, bilateral_dice=bd_val, si_a=sia_val,
        lm3_gates_pass=gp_val, n_lamina_components=ncc_val, detector_class_id=dcid_val,
        segment_partial_leaves=seg_partial, is_crop_clipped=clipped_val, hole_area_frac=haf_val,
        enclosed_void_frac=evf_val, is_geometric_fallback_pose=True, archetype_score=arch_val,
        lamina_curvature=curv_val, sinuosity=sin_val, used_frac=used_frac_v, boundary_roughness=b_rough_v,
        blade_cie_l_sd=lsd_val, blade_length_mm=bl_mm, is_calibrated_mm=is_cal,
    )
    return {
        "solidity": sol_val, "circularity": circ_val, "enclosed_void_frac": round(float(evf_val), 4),
        "hole_area_frac": round(float(haf_val), 4), "is_crop_clipped": 1 if clipped_val else 0,
        "detector_class_id": dcid_val, "bilateral_lobe_symmetry": 1 if qc_res["bilateral_lobe_symmetry"] else 0,
        "efa_qc_pass": 1 if qc_res["efa_qc_pass"] else 0, "qc_flag_reason": str(qc_res["qc_flag_reason"]),
        "min_rms": float(qc_res["min_margin_rms_norm"]),
        "basal_cordate_index": packera_traits.get("basal_cordate_index", float("nan")),
        "margin_serration_index": packera_traits.get("margin_serration_index", float("nan")),
        "margin_tooth_acuteness": packera_traits.get("margin_tooth_acuteness", float("nan")),
        "terminal_lobe_area_frac": packera_traits.get("terminal_lobe_area_frac", float("nan")),
    }


def _eval_single_leaf_qc_worker(task: Tuple[Dict[str, Any], str, bool]) -> Dict[str, Any]:
    """Read-only evaluation of enclosed voids, Packera margin/base traits, solidity/circ, and EFA QC gates."""
    row, data_dir_str, seg_partial = task
    d_dir, res_img = Path(data_dir_str), _resolve_hook("_resolve_voucher_image_file", _resolve_voucher_image_file)
    img_f = res_img(row.get("image_path"), str(row.get("catalogNumber") or ""), d_dir) if all(pd.notna(row.get(k)) for k in ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2")) else None
    return _eval_row_with_sheet(row, d_dir, seg_partial, cv2.imread(str(img_f), cv2.IMREAD_COLOR) if img_f is not None else None)


def _eval_sheet_qc_batch_worker(task: Tuple[str, list, str, bool]) -> list:
    """Sheet-grouped CPU QC worker decoding each `.webp` voucher image once across all leaves on that sheet."""
    cat_s, indexed_rows, data_dir_str, seg_partial = task
    d_dir = Path(data_dir_str)
    need_img = any(all(pd.notna(r.get(k)) for k in ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2")) for _, r in indexed_rows)
    img_f = _resolve_hook("_resolve_voucher_image_file", _resolve_voucher_image_file)(indexed_rows[0][1].get("image_path"), cat_s, d_dir) if (indexed_rows and need_img) else None
    s_bgr = cv2.imread(str(img_f), cv2.IMREAD_COLOR) if img_f is not None else None
    return [(pos_i, _eval_row_with_sheet(r_i, d_dir, seg_partial, s_bgr)) for pos_i, r_i in indexed_rows]


def _init_qc_worker() -> None:
    cv2.setNumThreads(1)


def _apply_scale_updates_and_normalize(el_df: pd.DataFrame, ruler_cal_scales: Dict[str, float], unboxed_scales: Dict[str, float], cal_src_set: set[str]) -> None:
    """Apply newly solved ruler scales onto `el_df` and normalize `scale_source` provenance."""
    _ = unboxed_scales
    if ruler_cal_scales:
        mapped_px = el_df["catalogNumber"].astype(str).str.strip().map(ruler_cal_scales)
        if bool((m_upd := mapped_px.notna()).any()):
            new_px = mapped_px.loc[m_upd].astype(float)
            el_df.loc[m_upd, "pixels_per_mm"], el_df.loc[m_upd, "is_calibrated_mm"], el_df.loc[m_upd, "scale_source"] = new_px, 1, "ruler_calibrated"
            for v_col, v_val in (("voucher_px_per_mm", new_px), ("voucher_is_cal", 1)):
                if v_col in el_df.columns:
                    el_df.loc[m_upd, v_col] = v_val
            for px_col, mm_col, pwr, dec, allow_z in (("area_px", "area_mm2", 2, 2, False), ("blade_length_px", "blade_length_mm", 1, 3, False), ("petiole_length_px", "petiole_length_mm", 1, 3, True), ("petiole_width_px", "petiole_width_mm", 1, 4, False)):
                if px_col in el_df.columns and bool((ok := (pv := pd.to_numeric(el_df.loc[m_upd, px_col], errors="coerce")).notna() & (pv >= 0.0 if allow_z else pv > 0.0)).any()):
                    el_df.loc[pv.index[ok], mm_col] = (pv.loc[ok] / (new_px.loc[pv.index[ok]] ** pwr)).round(dec)
            blpx = pd.to_numeric(el_df.loc[m_upd, "blade_length_px"], errors="coerce") if "blade_length_px" in el_df.columns else pd.Series(np.nan, index=new_px.index)
            bwpx = pd.to_numeric(el_df.loc[m_upd, "blade_width_px"], errors="coerce") if "blade_width_px" in el_df.columns else pd.Series(np.nan, index=new_px.index)
            if "aspect_ratio" in el_df.columns:
                ar_v = pd.to_numeric(el_df.loc[m_upd, "aspect_ratio"], errors="coerce")
                bwpx = bwpx.where(~((bwpx.isna() | (bwpx <= 0.0)) & blpx.notna() & (blpx > 0.0) & ar_v.notna() & (ar_v > 1e-6)), blpx / ar_v)
            if bool((ok_bw := bwpx.notna() & (bwpx > 0.0)).any()):
                el_df.loc[bwpx.index[ok_bw], "blade_width_mm"] = (bwpx.loc[ok_bw] / new_px.loc[bwpx.index[ok_bw]]).round(3)

    is_cal_arr = pd.to_numeric(el_df["is_calibrated_mm"], errors="coerce").fillna(0).astype(int)
    px_arr = pd.to_numeric(el_df["pixels_per_mm"], errors="coerce")
    ss_low = el_df["scale_source"].fillna("").astype(str).str.strip().str.lower()
    is_cal_arr = ((is_cal_arr == 1) & px_arr.notna() & (px_arr > 0.0) & (ss_low.isin(cal_src_set) | (ss_low == ""))).astype(int)
    el_df["is_calibrated_mm"] = is_cal_arr
    el_df.loc[(is_cal_arr == 1) & (~ss_low.isin(cal_src_set)), "scale_source"] = "ruler_calibrated"
    el_df.loc[ss_low == "tick_lattice_unboxed", "scale_source"] = "tick_lattice_unboxed"
    el_df.loc[ss_low == "tick_lattice_unboxed", "is_calibrated_mm"] = 0
    mp_fix = (el_df["is_calibrated_mm"] == 0) & px_arr.notna() & (px_arr > 0.0) & (~ss_low.isin(cal_src_set | {"mp_estimated", "tick_lattice_unboxed"}))
    el_df.loc[mp_fix, "scale_source"] = "mp_estimated"


def run_ruler_calibration_backfill(el_df: pd.DataFrame, eff_data_dir: Path, n_workers: int) -> Tuple[Dict[str, float], Dict[str, float]]:
    """Backfill empirical LeafMachine3 ruler calibrations from `<lm3_project>/<run>.sqlite` onto `el_df`."""
    _ = n_workers
    load_cal_fn, cal_src_set = _resolve_hook("load_ruler_calibrations", load_ruler_calibrations), {str(s).strip().lower() for s in _CALIBRATED_SCALE_SOURCES}
    for col_d, val_d in (("scale_source", ""), ("is_calibrated_mm", 0), ("pixels_per_mm", np.nan)):
        if col_d not in el_df.columns:
            el_df[col_d] = val_d
    ruler_cal_scales: Dict[str, float] = {}
    for cand_dir in (eff_data_dir / "lm3_project", eff_data_dir):
        if cand_dir.is_dir():
            c_map = load_cal_fn(cand_dir)
            src_map, rec_map = getattr(c_map, "sources", {}) or {}, getattr(c_map, "records", {}) or {}
            for cat_k, px_v in c_map.items():
                cf_s, ws_v = str(src_map.get(cat_k, "")).strip().lower(), float((rec_map.get(cat_k) or {}).get("work_scale", 1.0) or 1.0)
                if cf_s in cal_src_set and px_v is not None and float(px_v) > 0.0:
                    ruler_cal_scales[str(cat_k)] = round((float(px_v) / ws_v) if ws_v < 1.0 else float(px_v), 4)
    _apply_scale_updates_and_normalize(el_df, ruler_cal_scales, {}, cal_src_set)
    return ruler_cal_scales, {}


def run_leaf_qc_evaluation(el_df: pd.DataFrame, eff_data_dir: Path, seg_partial: bool, n_workers: int) -> None:
    """Evaluate read-only leaf QC gates and Packera traits across `el_df` in parallel, preserving archival tag evictions."""
    prev_archival = el_df["qc_flag_reason"].fillna("").astype(str).str.contains("NON_PLANT_ARCHIVAL_ARTIFACT", regex=False).to_numpy() if "qc_flag_reason" in el_df.columns else np.zeros(len(el_df), dtype=bool)
    qc_worker, proc_pool = _resolve_hook("_eval_single_leaf_qc_worker", _eval_single_leaf_qc_worker), _resolve_hook("ProcessPoolExecutor", ProcessPoolExecutor)
    pool_kw: Dict[str, Any] = {"max_workers": n_workers, **({"initializer": _init_qc_worker} if proc_pool is ProcessPoolExecutor else {})}
    recs_all = el_df[[c for c in _QC_INPUT_COLS if c in el_df.columns]].to_dict(orient="records")
    if qc_worker is _eval_single_leaf_qc_worker and len(el_df) >= 64 and n_workers > 1:
        by_cat: Dict[str, list] = {}
        for pos_i, r_d in enumerate(recs_all):
            by_cat.setdefault(str(r_d.get("catalogNumber") or ""), []).append((pos_i, r_d))
        s_tasks, qc_results = [(c_k, rows_k, str(eff_data_dir), seg_partial) for c_k, rows_k in by_cat.items()], [{}] * len(recs_all)
        with proc_pool(**pool_kw) as pool:
            for batch_out in pool.map(_eval_sheet_qc_batch_worker, s_tasks, chunksize=max(1, min(16, len(s_tasks) // (n_workers * 2) or 1))):
                for pos_i, res_d in batch_out:
                    qc_results[pos_i] = res_d
    elif len(el_df) >= 64 and n_workers > 1:
        with proc_pool(**pool_kw) as pool:
            qc_results = list(pool.map(qc_worker, [(rec, str(eff_data_dir), seg_partial) for rec in recs_all], chunksize=64))
    else:
        qc_results = [qc_worker((rec, str(eff_data_dir), seg_partial)) for rec in recs_all]
    for col in _QC_RESULT_COLS:
        el_df[col] = [r[col] for r in qc_results]
    el_df["_min_rms"] = [r["min_rms"] for r in qc_results]
    if bool(prev_archival.any()):
        for idx_a in el_df.index[prev_archival]:
            toks = [t for t in str(el_df.at[idx_a, "qc_flag_reason"]).split(";") if t and t != "PASS"]
            if "NON_PLANT_ARCHIVAL_ARTIFACT" not in toks:
                toks.insert(0, "NON_PLANT_ARCHIVAL_ARTIFACT")
            el_df.at[idx_a, "efa_qc_pass"], el_df.at[idx_a, "qc_flag_reason"] = 0, ";".join(toks)
    flag_nested_sublobe_duplicates_in_df(el_df)


_ORIG_GLOBALS.update(globals())
