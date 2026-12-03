#!/usr/bin/env python3
"""
Idempotent Step 02 backfill applying the Uniform Conservative Quality Floor
(Option 2) across all active vouchers and segmented leaves in `data/plantmatics.sqlite`:
  1. Computes & caches scale-normalized optical sharpness (`sharp_10ppm`) across
     all active raw voucher sheets (`data/tables/voucher_optical_quality_cache.csv`).
  2. Extracts & caches native `LeafMachine3` per-leaf confidence, symmetry, and
     green-index quality columns (`data/tables/lm3_leaf_quality_cache.csv`).
  3. Applies `evaluate_conservative_leaf_hard_floor()` uniformly across all
     `extracted_leaves`, updates `efa_qc_pass`, `ect_qc_pass`, and `qc_flag_reason`
     atomically in `data/plantmatics.sqlite`, masks `plant_individuals` height on
     soft/low-res sheets, and synchronizes `data/tables/extracted_leaf_manifest.csv`.
"""

from __future__ import annotations

import argparse
import logging
import math
import sqlite3
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.io_utils import atomic_write_text
from scripts.vision.step02_conservative_quality_gate import (
    CONSERVATIVE_GATE_FLAG_TOKENS,
    DEFAULT_HARD_FLOOR,
    compute_sheet_sharpness_10ppm,
    evaluate_conservative_leaf_hard_floor,
    is_primary_nomenclatural_type,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("BackfillConservativeGate")

_ECT_ONLY_FLAGS = frozenset({"MULTI_COMPONENT_PINNAE", "ENCLOSED_INTERLOBE_VOID"})
_EASTERN_NA_15 = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolia",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)


def _init_worker() -> None:
    cv2.setNumThreads(1)


def _measure_sheet_worker(task: Tuple[str, str, Optional[float], str]) -> Dict[str, Any]:
    cat, raw_img_path, ppm, raw_dir_s = task
    raw_dir = Path(raw_dir_s)
    cand_paths: List[Path] = []
    if raw_img_path:
        p0 = Path(raw_img_path)
        cand_paths.extend([p0, PROJECT_ROOT / raw_img_path, raw_dir / p0.name])
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        cand_paths.append(raw_dir / f"{cat}{ext}")
    img_p = next((c for c in cand_paths if c.is_file() and c.stat().st_size > 0), None)
    if img_p is None:
        return {"catalogNumber": cat, "file_size_kb": np.nan, "mtime_ns": 0, "width": 0, "height": 0, "mp_actual": np.nan, "sharp_raw": np.nan, "sharp_10ppm": np.nan}
    st = img_p.stat()
    bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0:
        return {"catalogNumber": cat, "file_size_kb": round(st.st_size / 1024.0, 1), "mtime_ns": int(st.st_mtime_ns), "width": 0, "height": 0, "mp_actual": np.nan, "sharp_raw": np.nan, "sharp_10ppm": np.nan}
    h, w = bgr.shape[:2]
    s_raw, s_10 = compute_sheet_sharpness_10ppm(bgr, ppm)
    return {
        "catalogNumber": cat,
        "file_size_kb": round(st.st_size / 1024.0, 1),
        "mtime_ns": int(st.st_mtime_ns),
        "width": int(w),
        "height": int(h),
        "mp_actual": round((w * h) / 1e6, 2),
        "sharp_raw": s_raw,
        "sharp_10ppm": s_10,
    }


def _build_or_update_optical_cache(vdf: pd.DataFrame, cache_csv: Path, raw_dir: Path, workers: int) -> pd.DataFrame:
    existing: Dict[str, Dict[str, Any]] = {}
    if cache_csv.is_file() and cache_csv.stat().st_size > 0:
        cdf = pd.read_csv(cache_csv, dtype={"catalogNumber": str})
        for r in cdf.to_dict(orient="records"):
            if pd.notna(r.get("sharp_10ppm")) and int(r.get("width") or 0) > 0:
                existing[str(r["catalogNumber"])] = r

    todo: List[Tuple[str, str, Optional[float], str]] = []
    reused: List[Dict[str, Any]] = []
    for r in vdf.to_dict(orient="records"):
        cat = str(r["catalogNumber"])
        if cat in existing:
            reused.append(existing[cat])
        else:
            ppm = float(r["pixels_per_mm"]) if pd.notna(r.get("pixels_per_mm")) else None
            todo.append((cat, str(r.get("image_path") or ""), ppm, str(raw_dir)))

    logger.info("Optical sharpness cache: %d cached, %d sheets to measure across %d workers...", len(reused), len(todo), workers)
    measured: List[Dict[str, Any]] = []
    if todo:
        t0 = time.time()
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker) as pool:
            for idx, res in enumerate(pool.map(_measure_sheet_worker, todo, chunksize=16), 1):
                measured.append(res)
                if idx % 2000 == 0 or idx == len(todo):
                    logger.info("  Measured %d / %d sheets (%.1fs)...", idx, len(todo), time.time() - t0)

    out_df = pd.DataFrame(reused + measured)
    out_df = out_df.drop_duplicates(subset=["catalogNumber"], keep="last").sort_values("catalogNumber").reset_index(drop=True)
    cache_csv.parent.mkdir(parents=True, exist_ok=True)
    atomic_write_text(cache_csv, out_df.to_csv(index=False))
    logger.info("Saved optical quality cache (%d sheets) -> %s", len(out_df), cache_csv)
    return out_df


def _extract_lm3_leaf_quality_cache(lm3_db: Path, cache_csv: Path) -> pd.DataFrame:
    lm = sqlite3.connect(f"file:{lm3_db.resolve()}?mode=ro", uri=True)
    try:
        lm_q = pd.read_sql_query(
            """
            SELECT
                s.image_stem AS catalogNumber,
                ls.leaf_id AS lm3_leaf_id, ls.detection_id, ls.instance_index,
                pd.conf AS det_conf, ls.conf AS seg_conf,
                bs.bsym_id IS NOT NULL AS has_bsym,
                bs.is_archetypal, bs.gates_pass AS bs_gates_pass,
                bs.archetype_score AS bs_arch, bs.dice AS bs_dice, bs.si_a AS bs_sia,
                bs.sinuosity AS bs_sinuosity, bs.kpt_conf_min, bs.kpt_conf_mean,
                gi.used_frac AS gi_used_frac,
                gi.green_index_signorelli_2025 AS gi_signorelli,
                gi.excess_green_thrash_2022 AS gi_exg
            FROM leaf_segmentation ls
            JOIN specimen s ON ls.specimen_id = s.specimen_id
            LEFT JOIN plant_detection pd ON ls.detection_id = pd.detection_id
            LEFT JOIN bilateral_symmetry bs ON ls.leaf_id = bs.leaf_id
            LEFT JOIN leaf_green_index gi ON ls.leaf_id = gi.leaf_id
            WHERE ls.cls_name = 'Leaf' AND COALESCE(ls.instance_index, 0) = 0
            """,
            lm,
        )
    finally:
        lm.close()
    lm_q["catalogNumber"] = lm_q["catalogNumber"].astype(str)
    lm_q = lm_q.sort_values(["catalogNumber", "detection_id", "instance_index", "lm3_leaf_id"])
    lm_q = lm_q.drop_duplicates(subset=["catalogNumber", "detection_id"], keep="first")
    lm_q["leaf_id"] = lm_q.groupby("catalogNumber").cumcount() + 1
    cache_csv.parent.mkdir(parents=True, exist_ok=True)
    atomic_write_text(cache_csv, lm_q.to_csv(index=False))
    logger.info("Saved native LM3 leaf quality cache (%d leaves) -> %s", len(lm_q), cache_csv)
    return lm_q


def run_backfill(db_path: Path, lm3_db: Path, data_dir: Path, workers: int = 24) -> None:
    t0 = time.time()
    conn = sqlite3.connect(str(db_path), timeout=30.0)
    try:
        vdf = pd.read_sql_query(
            """
            SELECT catalogNumber, species_standardized, image_path, pixels_per_mm, is_calibrated_mm,
                   is_primary_duplicate, exsiccatae_taxonomic_conflict, type_status, regional_group, qc_status
            FROM vouchers
            WHERE COALESCE(qc_status, 'PASS') != 'FAILED_QC'
            """,
            conn,
        )
        vdf["catalogNumber"] = vdf["catalogNumber"].astype(str)
        opt_df = _build_or_update_optical_cache(vdf, data_dir / "tables" / "voucher_optical_quality_cache.csv", data_dir / "raw_vouchers", workers)
        lm_df = _extract_lm3_leaf_quality_cache(lm3_db, data_dir / "tables" / "lm3_leaf_quality_cache.csv")

        el_df = pd.read_sql_query(
            """
            SELECT el.catalogNumber, el.plant_individual_id, el.leaf_id, el.leaf_zone,
                   el.efa_qc_pass, el.ect_qc_pass, el.qc_flag_reason,
                   el.pixels_per_mm, el.is_calibrated_mm, el.area_px, el.blade_length_mm,
                   el.solidity, el.bilateral_lobe_symmetry, el.bilateral_dice, el.si_a,
                   el.archetype_score, el.lm3_gates_pass, el.lamina_curvature, el.lamina_trace_length_px, el.blade_length_px, el.blade_cie_l_norm
            FROM extracted_leaves el
            """,
            conn,
        )
        el_df["catalogNumber"] = el_df["catalogNumber"].astype(str)
        merged = (
            el_df.merge(vdf[["catalogNumber", "species_standardized", "is_primary_duplicate", "exsiccatae_taxonomic_conflict", "type_status", "regional_group"]], on="catalogNumber", how="left")
            .merge(opt_df[["catalogNumber", "sharp_10ppm", "sharp_raw"]], on="catalogNumber", how="left")
            .merge(lm_df, on=["catalogNumber", "leaf_id"], how="left")
        )

        new_efa, new_ect, new_qfr = [], [], []
        flag_counts: Dict[str, int] = {}
        for r in merged.to_dict(orient="records"):
            # Strip prior conservative flags cleanly so backfill is 100% idempotent
            base_toks = [
                t for t in str(r.get("qc_flag_reason") or "").split(";")
                if t and t != "PASS" and t not in CONSERVATIVE_GATE_FLAG_TOKENS
            ]
            # Re-evaluate stale FOLDED_MIDVEIN_TRACE using native LM3 blade sinuosity (avoids reconciled petiole trace-ratio blowup)
            if "FOLDED_MIDVEIN_TRACE" in base_toks:
                curv_r = float(r["lamina_curvature"]) if pd.notna(r.get("lamina_curvature")) else float("nan")
                bd_r = float(r["bs_dice"]) if pd.notna(r.get("bs_dice")) else (float(r["bilateral_dice"]) if pd.notna(r.get("bilateral_dice")) else 0.0)
                sia_r = abs(float(r["bs_sia"])) if pd.notna(r.get("bs_sia")) else (abs(float(r["si_a"])) if pd.notna(r.get("si_a")) else 1.0)
                sin_r = float(r["bs_sinuosity"]) if pd.notna(r.get("bs_sinuosity")) else float("nan")
                sol_r = float(r["solidity"]) if pd.notna(r.get("solidity")) else 1.0
                is_dis_r = bool(sol_r < 0.72 and int(r.get("bilateral_lobe_symmetry") or 0) == 1)
                tr_r = float(r["lamina_trace_length_px"]) if pd.notna(r.get("lamina_trace_length_px")) else float("nan")
                bl_r = float(r["blade_length_px"]) if pd.notna(r.get("blade_length_px")) else float("nan")
                tr_ratio = (tr_r / bl_r) if (math.isfinite(tr_r) and math.isfinite(bl_r) and bl_r > 1.0) else 1.0
                sin_ok = (sin_r <= 1.18) if math.isfinite(sin_r) else (tr_ratio <= 1.18)
                curv_ok = (
                    (math.isfinite(curv_r) and curv_r <= 24.0) if is_dis_r
                    else (math.isfinite(curv_r) and curv_r <= 35.0 and (curv_r <= 25.0 or (bd_r >= 0.88 and sia_r <= 0.20)))
                )
                if sin_ok and curv_ok:
                    base_toks = [t for t in base_toks if t != "FOLDED_MIDVEIN_TRACE"]
            has_lm3 = pd.notna(r.get("lm3_leaf_id"))
            has_bsym_v = (bool(int(r["has_bsym"])) if (has_lm3 and pd.notna(r.get("has_bsym"))) else None)
            is_arch_v = (bool(int(r["is_archetypal"])) if (has_lm3 and pd.notna(r.get("is_archetypal"))) else None)
            bs_gp_v = (bool(int(r["bs_gates_pass"])) if (has_lm3 and pd.notna(r.get("bs_gates_pass"))) else (bool(int(r["lm3_gates_pass"])) if pd.notna(r.get("lm3_gates_pass")) else None))
            is_dup_v = (bool(int(r["is_primary_duplicate"])) if pd.notna(r.get("is_primary_duplicate")) else None)
            is_conf_v = (bool(int(r["exsiccatae_taxonomic_conflict"])) if pd.notna(r.get("exsiccatae_taxonomic_conflict")) else None)
            is_cal_v = bool(int(r["is_calibrated_mm"])) if pd.notna(r.get("is_calibrated_mm")) else False

            hf_toks = evaluate_conservative_leaf_hard_floor(
                is_calibrated_mm=is_cal_v,
                pixels_per_mm=r.get("pixels_per_mm"),
                sharpness_10ppm=r.get("sharp_10ppm"),
                is_primary_duplicate=is_dup_v,
                exsiccatae_taxonomic_conflict=is_conf_v,
                type_status=r.get("type_status"),
                has_lm3_bsym=has_bsym_v,
                lm3_gates_pass=bs_gp_v,
                det_conf=r.get("det_conf") if has_lm3 else None,
                seg_conf=r.get("seg_conf") if has_lm3 else None,
                kpt_conf_min=r.get("kpt_conf_min") if has_lm3 else None,
                is_archetypal=is_arch_v,
                archetype_score=r.get("bs_arch") if (has_lm3 and pd.notna(r.get("bs_arch"))) else r.get("archetype_score"),
                bilateral_dice=r.get("bs_dice") if (has_lm3 and pd.notna(r.get("bs_dice"))) else r.get("bilateral_dice"),
                si_a=r.get("bs_sia") if (has_lm3 and pd.notna(r.get("bs_sia"))) else r.get("si_a"),
                gi_used_frac=r.get("gi_used_frac") if has_lm3 else None,
                lamina_curvature=r.get("lamina_curvature"),
                blade_cie_l_norm=r.get("blade_cie_l_norm"),
                area_px=r.get("area_px"),
                blade_length_mm=r.get("blade_length_mm"),
                leaf_zone=r.get("leaf_zone"),
                solidity=r.get("solidity"),
                bilateral_lobe_symmetry=bool(int(r.get("bilateral_lobe_symmetry") or 0)),
            )
            for ft in hf_toks:
                flag_counts[ft] = flag_counts.get(ft, 0) + 1
            all_toks = list(dict.fromkeys(base_toks + hf_toks))
            efa_ok = 1 if len(all_toks) == 0 else 0
            ect_blk = [t for t in all_toks if t not in _ECT_ONLY_FLAGS]
            ect_ok = 1 if len(ect_blk) == 0 else 0
            new_efa.append(efa_ok)
            new_ect.append(ect_ok)
            new_qfr.append("PASS" if not all_toks else ";".join(all_toks))

        merged["new_efa"], merged["new_ect"], merged["new_qfr"] = new_efa, new_ect, new_qfr
        upd_rows = [
            (int(e), int(ec), str(q), str(c), int(pid), int(lid))
            for e, ec, q, c, pid, lid in zip(
                merged["new_efa"], merged["new_ect"], merged["new_qfr"],
                merged["catalogNumber"], merged["plant_individual_id"], merged["leaf_id"],
            )
        ]

        # Mask plant_height on blurry/low-res non-Type sheets cleanly
        v_opt = vdf.merge(opt_df[["catalogNumber", "sharp_10ppm"]], on="catalogNumber", how="left")
        bad_h_cats = [
            (str(r["catalogNumber"]),)
            for r in v_opt.to_dict(orient="records")
            if not is_primary_nomenclatural_type(r.get("type_status"))
            and (
                int(r.get("is_calibrated_mm") or 0) != 1
                or (pd.notna(r.get("pixels_per_mm")) and float(r["pixels_per_mm"]) < DEFAULT_HARD_FLOOR.min_pixels_per_mm)
                or (pd.notna(r.get("sharp_10ppm")) and float(r["sharp_10ppm"]) < DEFAULT_HARD_FLOOR.min_sharpness_10ppm)
            )
        ]
        with conn:
            conn.executemany(
                "UPDATE extracted_leaves SET efa_qc_pass = ?, ect_qc_pass = ?, qc_flag_reason = ? "
                "WHERE catalogNumber = ? AND plant_individual_id = ? AND leaf_id = ?;",
                upd_rows,
            )
            if bad_h_cats:
                conn.executemany(
                    "UPDATE plant_individuals SET plant_height_mm = NULL, plant_height_cm = NULL WHERE catalogNumber = ?;",
                    bad_h_cats,
                )
        logger.info("Updated %d extracted_leaves rows and masked height on %d low-res/blurry/uncalibrated sheets in %.1fs.", len(upd_rows), len(bad_h_cats), time.time() - t0)
    finally:
        conn.close()

    # Sync extracted_leaf_manifest.csv cleanly
    man_csv = data_dir / "tables" / "extracted_leaf_manifest.csv"
    if man_csv.is_file() and man_csv.stat().st_size > 0:
        mdf = pd.read_csv(man_csv, low_memory=False)
        if {"catalogNumber", "leaf_id"}.issubset(mdf.columns):
            if "plant_individual_id" not in mdf.columns:
                mdf["plant_individual_id"] = 0
            key_map = {
                (str(c), int(p), int(l)): (int(e), int(ec), str(q))
                for c, p, l, e, ec, q in zip(
                    merged["catalogNumber"], merged["plant_individual_id"], merged["leaf_id"],
                    merged["new_efa"], merged["new_ect"], merged["new_qfr"],
                )
            }
            cat_l_map = {
                (str(c), int(l)): (int(e), int(ec), str(q))
                for c, l, e, ec, q in zip(merged["catalogNumber"], merged["leaf_id"], merged["new_efa"], merged["new_ect"], merged["new_qfr"])
            }
            c_arr = mdf["catalogNumber"].astype(str).str.strip().tolist()
            p_arr = pd.to_numeric(mdf["plant_individual_id"], errors="coerce").fillna(0).astype(int).tolist()
            l_arr = pd.to_numeric(mdf["leaf_id"], errors="coerce").fillna(0).astype(int).tolist()
            m_efa, m_ect, m_qfr = [], [], []
            for ci, pi, li, oe, oec, oq in zip(
                c_arr, p_arr, l_arr,
                mdf.get("efa_qc_pass", pd.Series(1, index=mdf.index)).tolist(),
                mdf.get("ect_qc_pass", pd.Series(1, index=mdf.index)).tolist(),
                mdf.get("qc_flag_reason", pd.Series("PASS", index=mdf.index)).tolist(),
            ):
                hit = key_map.get((ci, pi, li), cat_l_map.get((ci, li)))
                if hit is not None:
                    m_efa.append(bool(hit[0])); m_ect.append(bool(hit[1])); m_qfr.append(hit[2])
                else:
                    m_efa.append(oe); m_ect.append(oec); m_qfr.append(oq)
            mdf["efa_qc_pass"], mdf["ect_qc_pass"], mdf["qc_flag_reason"] = m_efa, m_ect, m_qfr
            atomic_write_text(man_csv, mdf.to_csv(index=False))
            logger.info("Synchronized Uniform Hard Floor QC to %s", man_csv)

    print("\n=== TOP CONSERVATIVE HARD FLOOR REJECTION COUNTS ===")
    for k, v in sorted(flag_counts.items(), key=lambda kv: -kv[1]):
        print(f"  {k:32s}: {v:6d}")

    print("\n=== POST-HARD-FLOOR PER-SPECIES RETENTION (Eastern NA 15) ===")
    print(f"{'Species':25s} | {'Vouchers':>8s} | {'Leaves':>7s} | {'Basal':>6s} | {'Cauline':>7s} | {'ECT Pass':>8s} | {'Ecoreg':>6s}")
    print("-" * 82)
    e15 = merged[merged["species_standardized"].isin(_EASTERN_NA_15)]
    tot_v, tot_l = 0, 0
    for sp in _EASTERN_NA_15:
        sub = e15[e15["species_standardized"] == sp]
        sp_ok = sub[sub["new_efa"] == 1]
        sp_ect = sub[sub["new_ect"] == 1]
        nv, nl = sp_ok["catalogNumber"].nunique(), len(sp_ok)
        nb = int((sp_ok["leaf_zone"].astype(str).str.lower() == "basal").sum())
        nc = int((sp_ok["leaf_zone"].astype(str).str.lower() == "cauline").sum())
        ec = sp_ok["regional_group"].dropna().nunique()
        ec0 = sub["regional_group"].dropna().nunique()
        tot_v += nv; tot_l += nl
        print(f"{sp:25s} | {nv:8d} | {nl:7d} | {nb:6d} | {nc:7d} | {len(sp_ect):8d} | {ec:2d}/{ec0:2d}")
    print("-" * 82)
    print(f"{'TOTAL EASTERN NA-15':25s} | {tot_v:8d} | {tot_l:7d} |")


def main() -> None:
    ap = argparse.ArgumentParser(description="Backfill optical sharpness and Uniform Hard Floor QC onto plantmatics.sqlite.")
    ap.add_argument("--db-path", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--lm3-db", type=Path, default=PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite")
    ap.add_argument("--data-dir", type=Path, default=PROJECT_ROOT / "data")
    ap.add_argument("--workers", type=int, default=24)
    args = ap.parse_args()
    run_backfill(args.db_path, args.lm3_db, args.data_dir, workers=args.workers)


if __name__ == "__main__":
    main()
