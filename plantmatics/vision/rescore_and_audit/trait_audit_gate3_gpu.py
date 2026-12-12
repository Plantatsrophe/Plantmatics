#!/usr/bin/env python3
"""
Gate 3 Synthetic Perturbation Torture Suite (`trait_audit_gate3_gpu.py`).

Runs the live `SegmentAndExtractPipeline` (`leafmachine3.machine3` + SQLite parceler)
on N stratified `Tier_1_Gold` vouchers inside an isolated temporary workspace
across 4 controlled transformations in a single batched GPU run:
  1. `base`: Unmodified scan (`1.0x`).
  2. `ds065`: `0.65x` bilinear downsampling (`42%` pixel count).
  3. `rot180`: `180`-degree sheet inversion (`cv2.ROTATE_180`).
  4. `exp8`: `+8` CIELAB `L*` luminance and `+4` `b*` yellowing shift.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import importlib
import math
from pathlib import Path
import sqlite3
import sys
import tempfile
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
for _p in (PROJECT_ROOT, PROJECT_ROOT / "LeafMachine3"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from plantmatics.core.config.config import resolve_gpu_batch_size, resolve_max_workers


def _lins_ccc(x: np.ndarray, y: np.ndarray) -> float:
    ok = np.isfinite(x) & np.isfinite(y)
    if np.sum(ok) < 5:
        return np.nan
    xv, yv = x[ok], y[ok]
    sx, sy = float(np.var(xv, ddof=1)), float(np.var(yv, ddof=1))
    if sx < 1e-12 and sy < 1e-12:
        return 1.0
    if sx < 1e-12 or sy < 1e-12:
        return 0.0
    mx, my = float(np.mean(xv)), float(np.mean(yv))
    cov_xy = float(np.cov(xv, yv, ddof=1)[0, 1])
    denom = sx + sy + (mx - my) ** 2
    return round((2.0 * cov_xy) / denom, 4) if denom > 1e-12 else np.nan


def _median_rel_err_pct(x: np.ndarray, y: np.ndarray) -> float:
    ok = np.isfinite(x) & np.isfinite(y)
    if np.sum(ok) < 5:
        return np.nan
    xv, yv = x[ok], y[ok]
    scale = float(np.percentile(np.abs(xv), 75) - np.percentile(np.abs(xv), 25))
    denom = np.maximum(np.abs(xv), max(1e-3, 0.25 * scale))
    return round(float(np.median(np.abs(yv - xv) / denom) * 100.0), 2)


def _select_stratified_gold_vouchers(db_path: Path, n_sheets: int = 40) -> List[Tuple[str, Path, str]]:
    conn = sqlite3.connect(str(db_path))
    rows = conn.execute(
        """
        SELECT v.catalogNumber, v.image_path, v.species_standardized
        FROM vouchers v
        JOIN voucher_reproductive_phenology vrp ON vrp.catalogNumber = v.catalogNumber AND vrp.plant_individual_id = 0
        WHERE v.qc_status = 'PASS'
          AND v.is_calibrated_mm = 1
          AND v.determiner_tier IN ('Tier_0_Type_Anchor', 'Tier_0_Type', 'Tier_1_Gold')
          AND COALESCE(vrp.capitula_count, 0) >= 2
          AND (SELECT COUNT(*) FROM plant_individuals pi WHERE pi.catalogNumber = v.catalogNumber) = 1
          AND (SELECT COUNT(*) FROM extracted_leaves el WHERE el.catalogNumber = v.catalogNumber AND el.efa_qc_pass = 1) >= 3
        ORDER BY v.species_standardized, v.catalogNumber
        """
    ).fetchall()
    conn.close()

    by_sp: Dict[str, List[Tuple[str, Path, str]]] = {}
    for cat, img_s, sp in rows:
        p = Path(img_s) if img_s else (PROJECT_ROOT / "data" / "raw_vouchers" / f"{cat}.webp")
        if not p.is_file():
            p = PROJECT_ROOT / str(img_s)
        if p.is_file():
            by_sp.setdefault(str(sp), []).append((str(cat), p, str(sp)))

    selected: List[Tuple[str, Path, str]] = []
    idx = 0
    sp_keys = sorted(by_sp.keys())
    while len(selected) < n_sheets and sp_keys:
        progressed = False
        for sp in sp_keys:
            if idx < len(by_sp[sp]) and len(selected) < n_sheets:
                selected.append(by_sp[sp][idx])
                progressed = True
        if not progressed:
            break
        idx += 1
    return selected


def _apply_exposure_warm_shift(img_bgr: np.ndarray, delta_l: float = 8.0, delta_b: float = 4.0) -> np.ndarray:
    lab = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2LAB).astype(np.float32)
    lab[:, :, 0] = np.clip(lab[:, :, 0] + delta_l * 2.55, 0.0, 255.0)
    lab[:, :, 2] = np.clip(lab[:, :, 2] + delta_b, 0.0, 255.0)
    return cv2.cvtColor(lab.astype(np.uint8), cv2.COLOR_LAB2BGR)


def _summarize_voucher_traits(
    leaf_rows: Sequence[Dict[str, Any]], repro: Dict[str, Any], pheno: Dict[str, Any]
) -> Dict[str, float]:
    recs = [r for r in leaf_rows if bool(r.get("efa_qc_pass", True))] or list(leaf_rows)
    out: Dict[str, float] = {}

    def _med(items: Sequence[Dict[str, Any]], key: str, non_abax: bool = False) -> float:
        vals: List[float] = []
        for r in items:
            if non_abax and bool(r.get("is_abaxial_pressed_leaf", False)):
                continue
            v = r.get(key)
            if v is not None:
                try:
                    fv = float(v)
                    if math.isfinite(fv):
                        vals.append(fv)
                except (TypeError, ValueError):
                    pass
        return float(np.median(vals)) if vals else np.nan

    basal = [r for r in recs if str(r.get("leaf_zone", "basal")).lower() == "basal"]
    cauline = [r for r in recs if str(r.get("leaf_zone", "")).lower() == "cauline"]
    use_b = basal if basal else recs

    is_cal = any(bool(r.get("is_calibrated_mm", False)) for r in recs)
    out["pixels_per_mm"] = _med(recs, "pixels_per_mm")
    for k_b in (
        "solidity", "aspect_ratio", "petiole_to_blade_ratio", "base_angle_deg", "apex_angle_deg",
        "basal_cordate_index", "lamina_curvature", "margin_serration_index", "margin_tooth_acuteness",
        "terminal_lobe_area_frac",
    ):
        out[k_b] = _med(use_b, k_b)
    if use_b:
        perims = [
            1.0 / math.sqrt(float(r["circularity"]))
            for r in use_b
            if r.get("area_px") and float(r["area_px"]) > 0 and r.get("circularity") and float(r["circularity"]) > 1e-4
        ]
        out["dissection_index"] = float(np.median(perims)) if perims else np.nan
        sol_arr = [float(r["solidity"]) for r in use_b if r.get("solidity") is not None and np.isfinite(float(r["solidity"]))]
        out["q25_solidity"] = float(np.percentile(sol_arr, 25)) if sol_arr else np.nan
    for k_p in ("blade_cie_l_q85_sheet_delta", "blade_cie_l_sheet_delta", "basal_zone_cie_l_delta", "blade_cie_l_norm"):
        out[k_p] = _med(use_b, k_p, non_abax=(k_p != "blade_cie_l_norm"))
    out["cauline_cie_l_q85_sheet_delta"] = _med(cauline, "blade_cie_l_q85_sheet_delta", non_abax=True)
    if np.isfinite(out.get("cauline_cie_l_q85_sheet_delta", np.nan)) and np.isfinite(out.get("blade_cie_l_q85_sheet_delta", np.nan)):
        out["basal_to_cauline_wool_delta"] = out["cauline_cie_l_q85_sheet_delta"] - out["blade_cie_l_q85_sheet_delta"]
    else:
        out["basal_to_cauline_wool_delta"] = np.nan

    out["cauline_solidity_med"] = _med(cauline, "solidity")
    out["cauline_aspect_ratio_med"] = _med(cauline, "aspect_ratio")
    if is_cal:
        for k_mm in ("blade_length_mm", "blade_width_mm", "area_mm2", "petiole_length_mm", "petiole_width_mm"):
            out[k_mm] = _med(use_b, k_mm)
        out["cauline_blade_length_mm"] = _med(cauline, "blade_length_mm")
        out["plant_height_cm"] = float(repro.get("plant_height_cm", np.nan) or np.nan)
        out["involucre_height_mm"] = float(repro.get("involucre_height_mm", np.nan) or np.nan)
        out["involucre_width_mm"] = float(repro.get("involucre_width_mm", np.nan) or np.nan)
    else:
        for k_mm in ("blade_length_mm", "blade_width_mm", "area_mm2", "petiole_length_mm", "petiole_width_mm", "cauline_blade_length_mm", "plant_height_cm", "involucre_height_mm", "involucre_width_mm"):
            out[k_mm] = np.nan

    out["scape_to_basal_leaf_ratio"] = float(repro.get("scape_to_basal_leaf_ratio", np.nan) or np.nan)
    cc_v = float(repro.get("capitula_count", np.nan) or np.nan)
    out["capitula_count"] = cc_v if (np.isfinite(cc_v) and cc_v >= 1.0) else np.nan
    out["log1p_capitulum_count"] = math.log1p(cc_v) if (np.isfinite(cc_v) and cc_v >= 1.0) else np.nan
    out["corymb_head_count_est"] = float(repro.get("corymb_head_count_est", np.nan) or np.nan)
    out["AR_inv"] = float(repro.get("AR_inv", np.nan) or np.nan)
    out["radiate_head_fraction"] = float(pheno.get("radiate_head_fraction", repro.get("radiate_head_fraction", np.nan)) or np.nan)
    return out


def run_gate3_perturbation_suite(
    db_path: Path, n_sheets: int = 36, device: str = "cuda",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    seg_mod = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract")
    SegmentAndExtractPipeline = seg_mod.SegmentAndExtractPipeline

    chosen = _select_stratified_gold_vouchers(db_path, n_sheets=n_sheets)
    if not chosen:
        return pd.DataFrame(), pd.DataFrame()

    paired_rows: List[Dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="ag_gate3_audit_") as tmp_s:
        tmp_dir = Path(tmp_s)
        pert_dir = tmp_dir / "pert_imgs"
        pert_dir.mkdir(parents=True, exist_ok=True)
        v_rows: List[Dict[str, str]] = []
        valid_chosen: List[Tuple[str, str]] = []

        def _prep_one(item: Tuple[str, Path, str]) -> Optional[Tuple[Tuple[str, str], List[Dict[str, str]]]]:
            cat, img_p, sp = item
            img0 = cv2.imread(str(img_p))
            if img0 is None or img0.size == 0:
                return None
            h0, w0 = img0.shape[:2]
            perts = {
                "base": img0,
                "ds065": cv2.resize(img0, (max(64, int(round(w0 * 0.65))), max(64, int(round(h0 * 0.65)))), interpolation=cv2.INTER_AREA),
                "rot180": cv2.rotate(img0, cv2.ROTATE_180),
                "exp8": _apply_exposure_warm_shift(img0, delta_l=8.0, delta_b=4.0),
            }
            cat_rows: List[Dict[str, str]] = []
            for m_key, p_img in perts.items():
                cid = f"G3_{m_key}_{cat}"
                p_out = pert_dir / f"{cid}.jpg"
                cv2.imwrite(str(p_out), p_img, [int(cv2.IMWRITE_JPEG_QUALITY), 98])
                cat_rows.append({"catalogNumber": cid, "image_path": str(p_out), "species_standardized": sp})
            return (cat, sp), cat_rows

        n_pw = min(resolve_max_workers(cap=32), len(chosen)) if len(chosen) >= 2 else 1
        if n_pw > 1:
            prev_cv_threads = cv2.getNumThreads()
            try:
                cv2.setNumThreads(1)
                with ThreadPoolExecutor(max_workers=n_pw) as tpool:
                    prep_out = list(tpool.map(_prep_one, chosen))
            finally:
                if prev_cv_threads > 0:
                    cv2.setNumThreads(prev_cv_threads)
        else:
            prep_out = [_prep_one(it) for it in chosen]
        for entry in prep_out:
            if entry is not None:
                valid_chosen.append(entry[0])
                v_rows.extend(entry[1])

        v_csv = tmp_dir / "vouchers.csv"
        pd.DataFrame(v_rows).to_csv(v_csv, index=False)
        pipe = SegmentAndExtractPipeline(
            vouchers_csv=v_csv,
            model_weights=PROJECT_ROOT / "models" / "lm3" / "lm3_leaf_segmenter__yolo26x_seg_1024.onnx",
            output_dir=tmp_dir / "out",
            device=device,
            db_path=tmp_dir / "ephemeral_gate3.sqlite",
            threads=resolve_max_workers(),
            gpu_batch_size=resolve_gpu_batch_size(use_cuda=(device == "cuda")),
            save_debug_crops=False,
        )
        ext_df, _ = pipe.run()
        by_cid: Dict[str, List[Dict[str, Any]]] = {}
        if not ext_df.empty and "catalogNumber" in ext_df.columns:
            for r_d in ext_df.to_dict(orient="records"):
                by_cid.setdefault(str(r_d["catalogNumber"]), []).append(r_d)

        for cat, sp in valid_chosen:
            res_by_m = {
                m_key: _summarize_voucher_traits(
                    by_cid.get(f"G3_{m_key}_{cat}", []),
                    pipe.voucher_repro_records.get(f"G3_{m_key}_{cat}", {}),
                    pipe.voucher_pheno_records.get(f"G3_{m_key}_{cat}", {}),
                )
                for m_key in ("base", "ds065", "rot180", "exp8")
            }
            for tr_k in res_by_m["base"]:
                b_val = res_by_m["base"].get(tr_k, np.nan)
                ds_val = res_by_m["ds065"].get(tr_k, np.nan)
                ds_adj = (ds_val / 0.65) if (tr_k == "pixels_per_mm" and np.isfinite(ds_val)) else ds_val
                paired_rows.append({
                    "catalogNumber": cat, "species_standardized": sp, "trait_name": tr_k,
                    "val_base": b_val, "val_ds065": ds_adj,
                    "val_rot180": res_by_m["rot180"].get(tr_k, np.nan),
                    "val_exp8": res_by_m["exp8"].get(tr_k, np.nan),
                })

    raw_df = pd.DataFrame(paired_rows)
    if raw_df.empty:
        return pd.DataFrame(), raw_df

    summ_rows: List[Dict[str, Any]] = []
    for tr_k, g in raw_df.groupby("trait_name", sort=False):
        vb, vds, vr, ve = (g[c].to_numpy(dtype=float) for c in ("val_base", "val_ds065", "val_rot180", "val_exp8"))
        summ_rows.append({
            "trait_name": tr_k, "n_paired_base": int(np.sum(np.isfinite(vb))),
            "ccc_downsample_065x": _lins_ccc(vb, vds), "mre_pct_downsample_065x": _median_rel_err_pct(vb, vds),
            "ccc_rotate_180": _lins_ccc(vb, vr), "mre_pct_rotate_180": _median_rel_err_pct(vb, vr),
            "ccc_exposure_warm": _lins_ccc(vb, ve), "mre_pct_exposure_warm": _median_rel_err_pct(vb, ve),
        })
    return pd.DataFrame(summ_rows), raw_df
