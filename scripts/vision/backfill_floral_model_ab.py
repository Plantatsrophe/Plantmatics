#!/usr/bin/env python3
"""
Backfill Model A v2 floral phenology counts and Model B 5-point involucre/ray
+ canonical warped phyllary traits into `data/plantmatics.sqlite`
(`voucher_reproductive_phenology`) and synchronize
`data/tables/voucher_phenological_states.csv` and
`data/tables/voucher_reproductive_metrics.csv`.

Occlusion resistance: per voucher, Model B heads are filtered by heatmap peak
sharpness (`kpt_conf_min`), 5-fold ensemble agreement (`kpt_spread_mm`), and
physical bounds, then aggregated via confidence-weighted median of the top clean
unoccluded heads.
"""

from __future__ import annotations

import argparse
import logging
import math
import sqlite3
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.io_utils import atomic_write_text

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("BackfillFloralAB")

DEFAULT_MODEL_A = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "corpus_predictions.csv"
DEFAULT_MODEL_B = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_b" / "corpus_pose_predictions.csv"
EASTERN_NA_15: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolia",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)
# Mostly or strictly discoid Eastern NA taxa where open rayless heads can score late_anthesis_senescent
DISCOID_TAXA = frozenset({"Packera pauciflora", "Packera indecora"})


def _weighted_median(vals: np.ndarray, weights: np.ndarray) -> float:
    mask = np.isfinite(vals) & np.isfinite(weights) & (weights > 0.0)
    if not mask.any():
        return float("nan")
    v, w = vals[mask], weights[mask]
    order = np.argsort(v)
    v, w = v[order], w[order]
    cdf = np.cumsum(w) / float(np.sum(w))
    idx = int(np.searchsorted(cdf, 0.5))
    return float(v[min(idx, len(v) - 1)])


def summarize_model_a_voucher_phenology(
    ma_df: pd.DataFrame,
    species_by_cat: Dict[str, str],
    discoid_include_late: bool = True,
) -> Dict[str, Dict[str, Any]]:
    """Aggregate Model A v2 predictions to voucher-level phenology counts & verified anthesis flag."""
    out: Dict[str, Dict[str, Any]] = {}
    for cat, g in ma_df.groupby("catalogNumber", sort=False):
        c_str = str(cat)
        sp = species_by_cat.get(c_str, str(g["species_standardized"].iloc[0]) if "species_standardized" in g.columns else "")
        cls = g["pred_class"].astype(str).to_numpy()
        conf = pd.to_numeric(g["pred_conf"], errors="coerce").fillna(0.0).to_numpy()

        n_ant = int(np.sum((cls == "anthesis_lateral") & (conf >= 0.55)))
        n_sen = int(np.sum((cls == "late_anthesis_senescent") & (conf >= 0.50)))
        n_bud = int(np.sum((cls == "bud") & (conf >= 0.55)))
        n_fru = int(np.sum((cls == "fruiting_pappus") & (conf >= 0.55)))
        n_single = n_ant + n_sen + n_bud + n_fru

        # Discoid taxa (P. pauciflora / P. indecora) lack yellow ray ligules, so open discoid
        # florets split across anthesis_lateral + late_anthesis_senescent while buds & fruiting stay distinct.
        eff_ant = (n_ant + n_sen) if (discoid_include_late and sp in DISCOID_TAXA) else n_ant
        ant_share = float(eff_ant) / float(max(n_single, 1))
        fru_share = float(n_fru) / float(max(n_single, 1))
        is_ver_ant = 1 if (eff_ant >= 1 and ant_share >= 0.25) else 0

        if is_ver_ant == 1:
            state = "anthesis"
            st_confs = conf[((cls == "anthesis_lateral") | ((sp in DISCOID_TAXA and discoid_include_late) & (cls == "late_anthesis_senescent"))) & (conf >= 0.50)]
        elif n_sen >= 1 and n_sen >= n_fru and n_sen >= n_bud:
            state = "senescent"
            st_confs = conf[(cls == "late_anthesis_senescent") & (conf >= 0.50)]
        elif n_fru >= 1 and n_fru >= n_bud:
            state = "fruiting"
            st_confs = conf[(cls == "fruiting_pappus") & (conf >= 0.55)]
        elif n_bud >= 1:
            state = "bud"
            st_confs = conf[(cls == "bud") & (conf >= 0.55)]
        else:
            state = "sterile"
            st_confs = np.asarray([], dtype=np.float64)

        stage_conf = float(np.median(st_confs)) if st_confs.size > 0 else float("nan")
        out[c_str] = {
            "total_capitula": int(n_single),
            "n_anthesis": int(n_ant),
            "n_bud": int(n_bud),
            "n_fruiting": int(n_fru),
            "n_senescent": int(n_sen),
            "voucher_phenological_state": state,
            "is_verified_anthesis": int(is_ver_ant),
            "reproductive_stage_confidence": round(stage_conf, 4) if math.isfinite(stage_conf) else None,
            "dominant_pappus_ratio": round(fru_share, 4) if n_single > 0 else 0.0,
        }
    return out


def summarize_model_b_voucher_traits(
    mb_df: pd.DataFrame,
    min_kpt_conf: float = 0.25,
    max_spread_mm: float = 0.60,
    top_k_heads: int = 7,
) -> Dict[str, Dict[str, Any]]:
    """Aggregate Model B clean unoccluded heads to confidence-weighted voucher medians."""
    ok = mb_df[
        (mb_df["kpt_conf_min"] >= min_kpt_conf)
        & (mb_df["kpt_spread_mm"].isna() | (mb_df["kpt_spread_mm"] <= max_spread_mm))
        & (mb_df["involucre_height_mm"].between(1.5, 18.0))
        & (mb_df["involucre_width_mm"].between(1.2, 18.0))
        & (mb_df["AR_inv"].between(0.30, 3.50))
    ].copy()
    ok["q_weight"] = ok["pred_conf"].clip(lower=0.1) * ok["kpt_conf_min"].clip(lower=0.1) / (1.0 + ok["kpt_spread_mm"].fillna(0.5))

    out: Dict[str, Dict[str, Any]] = {}
    for cat, g in ok.groupby("catalogNumber", sort=False):
        top = g.sort_values("q_weight", ascending=False).head(top_k_heads)
        w = top["q_weight"].to_numpy(dtype=np.float64)
        is_cal_any = bool((top["v_cal"].fillna(0).astype(int) == 1).any())

        # Visible-ray preservation fraction on open heads (preservation/phenology diagnostic ONLY —
        # abscised or aged ligules do NOT indicate discoid morphology; pressed ray lengths stay NULL in SQLite!)
        open_h = top[top["pred_class"].isin(["anthesis_lateral", "late_anthesis_senescent"])]
        if len(open_h) > 0:
            wo = open_h["q_weight"].to_numpy(dtype=np.float64)
            rad_frac = float(np.sum(wo * (open_h["has_ray_prob"].to_numpy() >= 0.5)) / max(float(np.sum(wo)), 1e-6))
            rad_only = open_h[open_h["has_ray_prob"] >= 0.5]
            ray_mm = _weighted_median(rad_only["ray_length_mm"].to_numpy(dtype=np.float64), rad_only["q_weight"].to_numpy(dtype=np.float64)) if len(rad_only) else float("nan")
        else:
            rad_frac, ray_mm = float("nan"), float("nan")
        ray_prot = float("nan")  # Never persist pressed ray-petal protrusion ratios into SQLite!

        def _wm(col: str, digits: int = 3) -> Optional[float]:
            v = _weighted_median(pd.to_numeric(top[col], errors="coerce").to_numpy(dtype=np.float64), w)
            return round(v, digits) if math.isfinite(v) else None

        out[str(cat)] = {
            "n_model_b_clean_heads": int(len(g)),
            "involucre_height_px": _wm("involucre_height_px", 2),
            "involucre_width_px": _wm("involucre_width_px", 2),
            "involucre_height_mm": _wm("involucre_height_mm", 3) if is_cal_any else None,
            "involucre_width_mm": _wm("involucre_width_mm", 3) if is_cal_any else None,
            "AR_inv": _wm("AR_inv", 4),
            "radiate_head_fraction": round(rad_frac, 4) if math.isfinite(rad_frac) else None,
            "ray_length_mm": round(ray_mm, 3) if (is_cal_any and math.isfinite(ray_mm)) else None,
            "ray_corona_protrusion": round(ray_prot, 4) if math.isfinite(ray_prot) else None,
            "phyllary_tip_melanism_l": _wm("phyllary_tip_melanism_l", 4),
            "phyllary_tip_melanism_a": _wm("phyllary_tip_melanism_a", 4),
            "involucre_base_wool_l": _wm("involucre_base_wool_l", 4),
            "involucre_base_wool_c": _wm("involucre_base_wool_c", 4),
            "phyllary_apex_acuteness": _wm("phyllary_apex_acuteness", 4) if "phyllary_apex_acuteness" in top.columns else None,
            "phyllary_ridge_freq_per_mm": _wm("phyllary_ridge_freq_per_mm", 4),
        }
    return out


def run_backfill(args: argparse.Namespace) -> None:
    t0 = time.time()
    ma_df = pd.read_csv(args.model_a_csv, dtype={"catalogNumber": str})
    mb_df = pd.read_csv(args.model_b_csv, dtype={"catalogNumber": str})

    conn = sqlite3.connect(str(args.db_path), timeout=30.0)
    try:
        vdf = pd.read_sql_query("SELECT catalogNumber, species_standardized, qc_status FROM vouchers", conn)
        vdf["catalogNumber"] = vdf["catalogNumber"].astype(str)
        sp_map = dict(zip(vdf["catalogNumber"], vdf["species_standardized"].fillna("")))

        pheno_map = summarize_model_a_voucher_phenology(ma_df, sp_map, discoid_include_late=args.discoid_include_late)
        pose_map = summarize_model_b_voucher_traits(
            mb_df, min_kpt_conf=args.min_kpt_conf, max_spread_mm=args.max_spread_mm, top_k_heads=args.top_k_heads,
        )

        # Print per-species verification summary before writing
        rows_sum = []
        for cat, sp in sp_map.items():
            if sp not in EASTERN_NA_15:
                continue
            pm = pheno_map.get(cat)
            bm = pose_map.get(cat)
            rows_sum.append({
                "catalogNumber": cat, "species": sp,
                "has_ma": pm is not None, "is_ver_ant": (pm["is_verified_anthesis"] if pm else 0),
                "has_mb": bm is not None,
                "h_mm": bm["involucre_height_mm"] if bm else np.nan,
                "w_mm": bm["involucre_width_mm"] if bm else np.nan,
                "ar": bm["AR_inv"] if bm else np.nan,
                "ray_mm": bm["ray_length_mm"] if bm else np.nan,
                "rad": bm["radiate_head_fraction"] if bm else np.nan,
                "tip_l": bm["phyllary_tip_melanism_l"] if bm else np.nan,
                "wool_l": bm["involucre_base_wool_l"] if bm else np.nan,
            })
        sdf = pd.DataFrame(rows_sum)
        print(f"\n=== VOUCHER-LEVEL MODEL A+B SUMMARY (Eastern NA 15, discoid_include_late={args.discoid_include_late}) ===")
        print(f"{'Species':25s} | {'AntVouch':>8s} | {'PoseV':>5s} | {'H mm':>5s} | {'W mm':>5s} | {'AR':>4s} | {'Ray':>5s} | {'Rad%':>5s} | {'TipL':>5s} | {'WoolL':>5s}")
        print("-" * 98)
        for sp in EASTERN_NA_15:
            s = sdf[sdf["species"] == sp]
            sb = s[s["has_mb"]]
            print(
                f"{sp:25s} | {int(s['is_ver_ant'].sum()):8d} | {len(sb):5d} | "
                f"{sb['h_mm'].median():5.2f} | {sb['w_mm'].median():5.2f} | {sb['ar'].median():4.2f} | "
                f"{sb['ray_mm'].median():5.2f} | {100.0 * sb['rad'].median():4.0f}% | "
                f"{sb['tip_l'].median():+5.1f} | {sb['wool_l'].median():+5.1f}"
            )

        if args.dry_run:
            logger.info("Dry-run complete (no SQLite/CSV changes written).")
            return

        # Audit table for all Model B voucher traits (including ray_length_mm, base_wool, ridge_freq)
        audit_csv = args.data_dir / "tables" / "voucher_phyllary_traits_audit.csv"
        if pose_map:
            adf = pd.DataFrame([{"catalogNumber": k, "species_standardized": sp_map.get(k, ""), **v} for k, v in pose_map.items()])
            atomic_write_text(audit_csv, adf.sort_values("catalogNumber").to_csv(index=False))
            logger.info("Saved voucher phyllary traits audit (%d vouchers) -> %s", len(adf), audit_csv)

        # Update voucher_reproductive_phenology across all existing rows cleanly
        vrp = pd.read_sql_query("SELECT catalogNumber, plant_individual_id FROM voucher_reproductive_phenology", conn)
        upd_rows: List[Tuple[Any, ...]] = []
        for cat, pid in zip(vrp["catalogNumber"].astype(str), vrp["plant_individual_id"].astype(int)):
            pm = pheno_map.get(cat)
            bm = pose_map.get(cat)
            if pm is None and bm is None:
                continue
            upd_rows.append((
                pm["total_capitula"] if pm else None,
                pm["n_anthesis"] if pm else None,
                pm["n_bud"] if pm else None,
                pm["n_fruiting"] if pm else None,
                pm["n_senescent"] if pm else None,
                pm["voucher_phenological_state"] if pm else None,
                pm["is_verified_anthesis"] if pm else None,
                pm["reproductive_stage_confidence"] if pm else None,
                pm["dominant_pappus_ratio"] if pm else None,
                bm["involucre_height_px"] if bm else None,
                bm["involucre_width_px"] if bm else None,
                bm["involucre_height_mm"] if bm else None,
                bm["involucre_width_mm"] if bm else None,
                bm["AR_inv"] if bm else None,
                bm["radiate_head_fraction"] if bm else None,
                bm["ray_corona_protrusion"] if bm else None,
                bm["phyllary_tip_melanism_l"] if bm else None,
                bm["phyllary_tip_melanism_a"] if bm else None,
                cat,
                pid,
            ))

        with conn:
            # Wipe stale pre-Model-B unoriented floral measurements so zero uncalibrated/blurry leftovers persist
            conn.execute(
                """
                UPDATE voucher_reproductive_phenology
                SET involucre_height_px = NULL,
                    involucre_width_px = NULL,
                    involucre_height_mm = NULL,
                    involucre_width_mm = NULL,
                    AR_inv = NULL,
                    radiate_head_fraction = NULL,
                    ray_corona_protrusion = NULL,
                    ray_fourier_power = NULL,
                    phyllary_tip_melanism_l = NULL,
                    phyllary_tip_melanism_a = NULL;
                """
            )
            conn.executemany(
                """
                UPDATE voucher_reproductive_phenology
                SET total_capitula = COALESCE(?, total_capitula),
                    n_anthesis = COALESCE(?, n_anthesis),
                    n_bud = COALESCE(?, n_bud),
                    n_fruiting = COALESCE(?, n_fruiting),
                    n_senescent = COALESCE(?, n_senescent),
                    voucher_phenological_state = COALESCE(?, voucher_phenological_state),
                    is_verified_anthesis = COALESCE(?, is_verified_anthesis),
                    reproductive_stage_confidence = COALESCE(?, reproductive_stage_confidence),
                    dominant_pappus_ratio = COALESCE(?, dominant_pappus_ratio),
                    involucre_height_px = ?,
                    involucre_width_px = ?,
                    involucre_height_mm = ?,
                    involucre_width_mm = ?,
                    AR_inv = ?,
                    radiate_head_fraction = ?,
                    ray_corona_protrusion = ?,
                    phyllary_tip_melanism_l = ?,
                    phyllary_tip_melanism_a = ?
                WHERE catalogNumber = ? AND plant_individual_id = ?;
                """,
                upd_rows,
            )
        logger.info("Updated %d voucher_reproductive_phenology rows in %.1fs.", len(upd_rows), time.time() - t0)

        # Synchronize CSV exports cleanly from SQLite
        ph_df = pd.read_sql_query(
            """
            SELECT catalogNumber, plant_individual_id, total_capitula, n_anthesis, n_fruiting, n_bud,
                   n_senescent, voucher_phenological_state, is_verified_anthesis,
                   reproductive_stage_confidence, dominant_pappus_ratio, radiate_head_fraction
            FROM voucher_reproductive_phenology
            ORDER BY catalogNumber, plant_individual_id
            """,
            conn,
        )
        atomic_write_text(args.data_dir / "tables" / "voucher_phenological_states.csv", ph_df.to_csv(index=False))

        rm_df = pd.read_sql_query(
            """
            SELECT r.catalogNumber, r.plant_individual_id, r.capitula_count, r.corymb_head_count_est,
                   r.involucre_height_px, r.involucre_width_px, r.involucre_height_mm, r.involucre_width_mm,
                   r.AR_inv, pi.plant_height_cm, pi.scape_to_basal_leaf_ratio, pi.is_bent_stem,
                   r.radiate_head_fraction, r.ray_corona_protrusion,
                   r.phyllary_tip_melanism_l, r.phyllary_tip_melanism_a
            FROM voucher_reproductive_phenology r
            LEFT JOIN plant_individuals pi
              ON r.catalogNumber = pi.catalogNumber AND r.plant_individual_id = pi.plant_individual_id
            ORDER BY r.catalogNumber, r.plant_individual_id
            """,
            conn,
        )
        atomic_write_text(args.data_dir / "tables" / "voucher_reproductive_metrics.csv", rm_df.to_csv(index=False))
        logger.info("Synchronized voucher_phenological_states.csv and voucher_reproductive_metrics.csv.")
    finally:
        conn.close()


def main() -> None:
    ap = argparse.ArgumentParser(description="Backfill Model A phenology & Model B pose/phyllary traits into SQLite.")
    ap.add_argument("--model-a-csv", type=Path, default=DEFAULT_MODEL_A)
    ap.add_argument("--model-b-csv", type=Path, default=DEFAULT_MODEL_B)
    ap.add_argument("--db-path", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--data-dir", type=Path, default=PROJECT_ROOT / "data")
    ap.add_argument("--min-kpt-conf", type=float, default=0.25)
    ap.add_argument("--max-spread-mm", type=float, default=0.60)
    ap.add_argument("--top-k-heads", type=int, default=7)
    ap.add_argument("--discoid-include-late", action="store_true", default=True)
    ap.add_argument("--no-discoid-include-late", dest="discoid_include_late", action="store_false")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    run_backfill(args)


if __name__ == "__main__":
    main()
