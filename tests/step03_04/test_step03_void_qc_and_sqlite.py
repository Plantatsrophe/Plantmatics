#!/usr/bin/env python3
"""Warm-R tests for Step 03 zero-CSV SQLite roundtrip, void/QC gates, synonyms, R*Tree bbox, and petiole/lobe contracts."""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import (
    get_db_connection,
    ingest_existing_csvs_to_db,
    populate_run_active_cohort,
    upsert_environmental_cache_records,
    upsert_vouchers_records,
)
from plantmatics.core.db.schema.db_schema import PLANTMATICS_SCHEMA_USER_VERSION
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import clone_template_sqlite, open_cloned_test_db


def _contour_xy(rx: float, ry: float, lobe: float = 0.0, asym: float = 0.0, shear: float = 0.0, tip_up: bool = True) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
    mod = 1.0 + asym * np.cos(t) + lobe * np.cos(4.0 * t)
    if tip_up:
        return np.column_stack([250.0 - rx * np.sin(t) * mod + shear * rx * (1.0 - np.cos(t)), 250.0 + ry * np.cos(t) + shear * ry * np.sin(t)])
    return np.column_stack([250.0 - rx * np.cos(t), 250.0 + ry * np.sin(t) * (1.0 + asym * np.cos(t))])


class TestStep03VoidQCAndSQLite(unittest.TestCase):
    """Warm-R tests for zero-CSV SQLite Step 03 roundtrip, synonyms, R*Tree bbox, void QC, and petiole/terminal-lobe guards."""

    def test_zero_csv_sqlite_roundtrip_multi_plant_photometry_uncalibrated_and_non_jordan_voids(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript not installed or --fast mode active.")
        with tempfile.TemporaryDirectory(prefix="t_s03_sql_") as td:
            ws = Path(td) / "ws"
            tables_dir, contours_dir, figs_dir = ws / "data" / "tables", ws / "data" / "contours", ws / "outputs" / "figures"
            for d in (tables_dir, contours_dir, figs_dir):
                d.mkdir(parents=True, exist_ok=True)
            db_path = clone_template_sqlite(ws / "data" / "plantmatics.sqlite")
            run_id = "run_s03_sql_zero_csv"

            # 1. Seed CSVs + 120-vertex contours including multi-plant (NCU-A1 PIDs 0 & 1), migrate to SQLite, then delete all contour CSVs
            v_rows, m_rows = [], []
            specs = [("NCU-A1", "Packera aurea", [0, 1]), ("NCU-A2", "Packera aurea", [0]), ("NCU-A3", "Packera aurea", [0]), ("NCU-B1", "Packera obovata", [0]), ("NCU-B2", "Packera obovata", [0]), ("NCU-B3", "Packera obovata", [0])]
            for idx, (cat, sp, pids) in enumerate(specs):
                v_rows.append({"catalogNumber": cat, "institutionCode": "NCU" if idx % 2 == 0 else "US", "scientificName": sp, "species_raw": sp, "species_standardized": sp, "identifiedBy": "T.M. Barkley", "determiner_tier": "Tier_1_Gold", "type_status": "", "county": "Orange", "stateProvince": "North Carolina", "decimalLatitude": round(35.5 + 0.05 * idx, 5), "decimalLongitude": round(-79.5 + 0.05 * idx, 5), "coordinateUncertainty": 250.0, "year": 2019, "month": 4, "day": 18, "eventDate": "2019-04-18", "regional_group": "Piedmont", "image_path": f"data/raw_vouchers/{cat}.jpg", "exsiccatae_key": f"b_{idx}", "is_primary_duplicate": "True", "duplicate_count": 1})
                is_aur = sp == "Packera aurea"
                for pid in pids:
                    for ll in (1, 2):
                        lid = pid * 10 + ll
                        cf = contours_dir / f"{cat}_p{pid}_leaf{lid}.csv"
                        pts = _contour_xy((58.0 + 2 * ll + 3 * pid) if is_aur else (42.0 + 2 * ll), (42.0 + 1.5 * ll) if is_aur else (72.0 + 1.5 * ll), asym=0.04 if is_aur else -0.04, shear=0.05)
                        pd.DataFrame({"x": pts[:, 0], "y": pts[:, 1]}).to_csv(cf, index=False)
                        m_rows.append({"catalogNumber": cat, "plant_individual_id": pid, "leaf_id": lid, "solidity": 0.91, "circularity": 0.72, "extent": 0.73, "archetype_score": 0.94, "area_px": 18500.0, "pixels_per_mm": 10.0, "is_calibrated_mm": "True", "scale_source": "ruler_calibrated", "petiole_length_px": 280.0 if is_aur else 95.0, "petiole_length_mm": (28.0 + 5.0 * pid) if is_aur else 9.5, "blade_length_mm": 32.0 if is_aur else 41.0, "petiole_to_blade_ratio": round(((28.0 + 5.0 * pid) / 32.0) if is_aur else (9.5 / 41.0), 4), "is_dissected": "False", "contour_path": str(cf)})
            v_csv, m_csv = tables_dir / "curated_vouchers.csv", tables_dir / "extracted_leaf_manifest.csv"
            pd.DataFrame(v_rows).to_csv(v_csv, index=False)
            pd.DataFrame(m_rows).to_csv(m_csv, index=False)

            mig = ingest_existing_csvs_to_db(workspace_root=ws, run_id=run_id, db_path=db_path, tables_dir=tables_dir, contours_dir=contours_dir)
            self.assertEqual((mig["vouchers"], mig["plant_individuals"], mig["extracted_leaves"], mig["run_active_cohort"]), (6, 7, 14, 7))
            # Stale root manifest missing NCU-A1 pid=1 must NOT override authoritative SQLite run_active_cohort
            pd.DataFrame([r for r in m_rows if not (r["catalogNumber"] == "NCU-A1" and int(r["plant_individual_id"]) == 1)]).to_csv(m_csv, index=False)
            shutil.rmtree(contours_dir); contours_dir.mkdir(parents=True, exist_ok=True)
            self.assertEqual(list(contours_dir.glob("*.csv")), [])

            # Add 3 rich SQLite-only vouchers (abaxial photometry, non-Jordan void, tick_lattice_unboxed with mixed mask_is_upright)
            conn = get_db_connection(db_path=db_path, init_schema=False)
            try:
                uv = int(conn.execute("PRAGMA user_version;").fetchone()[0])
                om_cols = {r[1] for r in conn.execute("PRAGMA table_info(otu_morphometrics);").fetchall()}
                self.assertEqual((uv, uv), (20270101, PLANTMATICS_SCHEMA_USER_VERSION))
                for col in ("root_spread_ar", "stolon_bridge_score", "root_crown_width_mm", "root_branching_density", "phyllary_tip_melanism_l", "phyllary_tip_melanism_a", "corymb_span_mm", "corymb_flatness_ratio", "corymb_peduncle_spacing_mm", "ECT_PC4", "ECT_PC8"):
                    self.assertIn(col, om_cols)
                self.assertTrue({"B1", "C1"}.isdisjoint(om_cols))
                with conn:
                    extra_v = [("V_ABAX_1", "Packera aurea", "Packera aurea", "Tier_1_Gold", "", 1, 10.0, 1), ("V_VOID_SQL", "Packera dubia", "Packera dubia", "Tier_1_Gold", "", 1, 10.0, 1), ("V_TICK_1", "Packera dubia", "Packera dubia", "Tier_1_Gold", "", 1, 11.4, 0)]
                    conn.executemany("INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, determiner_tier, type_status, is_primary_duplicate, pixels_per_mm, is_calibrated_mm) VALUES (?, ?, ?, ?, ?, ?, ?, ?);", extra_v)
                    conn.executemany("INSERT INTO plant_individuals (catalogNumber, plant_individual_id) VALUES (?, 0);", [(r[0],) for r in extra_v])
                    conn.executemany("INSERT INTO run_active_cohort (run_id, catalogNumber, plant_individual_id, species_standardized, determiner_tier, type_status, is_type_specimen, authority_weight, spatial_balance_weight) VALUES (?, ?, 0, ?, 'Tier_1_Gold', '', 0, 1.0, 1.0);", [(run_id, r[0], r[2]) for r in extra_v])
                    c_abax = json.dumps([[round(float(x), 2), round(float(y), 2)] for x, y in _contour_xy(64.0, 38.0, 0.04, 0.10, 0.10)])
                    c_void = json.dumps([[round(float(x), 2), round(float(y), 2)] for x, y in _contour_xy(38.0, 70.0, 0.22, 0.05, 0.06)])
                    c_t1 = json.dumps([[round(float(x), 2), round(float(y), 2)] for x, y in _contour_xy(45.0, 68.0, tip_up=True)])
                    c_t2 = json.dumps([[round(float(x), 2), round(float(y), 2)] for x, y in _contour_xy(68.0, 45.0, tip_up=False)])
                    el_cols = ("catalogNumber", "plant_individual_id", "leaf_id", "shape_id", "solidity", "circularity", "aspect_ratio", "area_px", "area_mm2", "petiole_length_mm", "petiole_width_mm", "blade_length_mm", "blade_width_mm", "petiole_to_blade_ratio", "pixels_per_mm", "is_calibrated_mm", "scale_source", "mask_is_upright", "contour_xy_json", "leaf_zone", "leaf_zone_confidence", "dist_from_crown_norm", "cy_rel_plant_bbox", "archetype_score", "bilateral_dice", "si_a", "lm3_gates_pass", "n_lamina_components", "efa_qc_pass", "enclosed_void_frac", "is_abaxial_pressed_leaf", "blade_cie_l_norm", "blade_cie_l_sd", "blade_cie_l_sheet_delta", "blade_cie_l_q85_sheet_delta", "basal_zone_cie_l_delta", "blade_cie_a_delta", "blade_cie_b_delta", "abaxial_cie_l_sheet_delta", "base_angle_deg", "apex_angle_deg", "lamina_curvature", "lamina_trace_length_px", "basal_cordate_index", "margin_serration_index", "margin_tooth_acuteness", "terminal_lobe_area_frac")
                    el_rows = [
                        ("V_ABAX_1", 0, 1, "V_ABAX_1_p0_leaf1", 0.90, 0.84, 0.60, 7600.0, 76.0, 12.0, 1.2, 26.0, 16.0, 0.46, 10.0, 1, "ruler_calibrated", 1, c_abax, "basal", 0.95, 0.10, 0.82, 0.95, 0.90, 0.05, 1, 1, 1, 0.0, 0, 0.42, 4.1, -19.0, -14.0, -16.5, 2.4, 11.2, None, 112.0, 78.0, 0.14, 420.0, 0.28, 0.34, 0.52, 0.41),
                        ("V_ABAX_1", 0, 2, "V_ABAX_1_p0_leaf2", 0.90, 0.84, 0.60, 7600.0, 76.0, 12.0, 1.2, 26.0, 16.0, 0.46, 10.0, 1, "ruler_calibrated", 1, c_abax, "basal", 0.95, 0.10, 0.82, 0.95, 0.90, 0.05, 1, 1, 1, 0.0, 1, 0.81, 2.8, -3.5, -2.0, -4.0, 0.5, 3.1, -3.5, 116.0, 82.0, 0.18, 460.0, 0.32, 0.38, 0.56, 0.45),
                        ("V_VOID_SQL", 0, 1, "V_VOID_SQL_p0_leaf1", 0.64, 0.72, 1.84, 8300.0, 83.0, 12.0, 1.2, 26.0, 16.0, 0.46, 10.0, 1, "ruler_calibrated", 1, c_void, "basal", 0.95, 0.10, 0.82, 0.95, 0.90, 0.05, 1, 1, 1, 0.045, 0, 0.46, 3.5, -15.0, -11.0, -13.0, 1.8, 9.0, None, 98.0, 72.0, 0.11, 380.0, 0.18, 0.26, 0.44, 0.36),
                        ("V_TICK_1", 0, 1, "V_TICK_1_p0_leaf1", 0.90, 0.85, 1.51, 9600.0, 210.0, 12.5, 1.2, 25.0, 14.0, 0.50, 11.4, 0, "tick_lattice_unboxed", 1, c_t1, "basal", 0.92, 0.10, 0.80, 0.95, 0.90, 0.05, 1, 1, 1, 0.0, 0, 0.44, 3.2, -18.5, -13.0, -15.0, 3.2, 14.4, None, 96.0, 70.0, 0.12, 380.0, 0.15, 0.25, 0.42, 0.35),
                        ("V_TICK_1", 0, 2, "V_TICK_1_p0_leaf2", 0.90, 0.85, 1.51, 9600.0, 210.0, 12.5, 1.2, 25.0, 14.0, 0.60, 11.4, 0, "tick_lattice_unboxed", 0, c_t2, "basal", 0.92, 0.10, 0.80, 0.95, 0.90, 0.05, 1, 1, 1, 0.0, 0, 0.44, 3.2, -19.5, -14.0, -16.0, 3.6, 15.0, None, 96.0, 70.0, 0.12, 380.0, 0.15, 0.25, 0.42, 0.35),
                        ("V_TICK_1", 0, 3, "V_TICK_1_p0_leaf3", 0.85, 0.80, 2.00, 6200.0, 120.0, 3.0, 1.0, 18.0, 9.0, 0.15, 11.4, 0, "tick_lattice_unboxed", None, c_t2, "cauline", 0.92, 0.45, 0.25, 0.95, 0.90, 0.05, 1, 1, 1, 0.0, 0, 0.44, 3.2, -2.0, -1.0, -1.5, 0.1, 1.0, None, 90.0, 65.0, 0.10, 300.0, 0.10, 0.20, 0.40, 0.30),
                    ]
                    conn.executemany(f"INSERT INTO extracted_leaves ({', '.join(el_cols)}) VALUES ({', '.join(['?'] * len(el_cols))});", el_rows)
                pd.concat([pd.DataFrame(v_rows), pd.DataFrame([{"catalogNumber": r[0], "scientificName": r[1], "species_standardized": r[2], "determiner_tier": r[3], "type_status": "", "is_primary_duplicate": 1, "pixels_per_mm": r[6], "is_calibrated_mm": r[7]} for r in extra_v])], ignore_index=True).to_csv(v_csv, index=False)
            finally:
                conn.close()

            out_otu, out_ind = tables_dir / "leaf_efa_harmonics.csv", tables_dir / "leaf_efa_harmonics_individual.csv"
            env = {**os.environ, "PLANTMATICS_DB_PATH": str(db_path), "RUN_ID": run_id, "PLANTMATICS_RUN_DIR": str(ws)}
            r_expr = (
                f"db_ing <- fetch_step03_contours_from_db(vouchers_path = '{v_csv.as_posix()}', contours_dir = '{contours_dir.as_posix()}'); "
                "ti <- which(db_ing$meta_df$catalogNumber == 'V_TICK_1'); "
                "tu <- as.logical(db_ing$meta_df$mask_is_upright[ti[order(db_ing$meta_df$leaf_id[ti])]]); "
                "stopifnot(identical(tu, c(TRUE, FALSE, FALSE))); "
                f"run_fourier_extraction(parse_args_robust(c('--contours-dir', '{contours_dir.as_posix()}', '--vouchers', '{v_csv.as_posix()}', '--output', '{out_otu.as_posix()}', '--output-individual', '{out_ind.as_posix()}', '--figures-dir', '{figs_dir.as_posix()}'))); "
                "cat('SQL_S03_OK\\n')"
            )
            proc = run_warm_r_cmd(["Rscript", "-e", r_expr], stage_key="step03", cwd=PROJECT_ROOT, env=env, skip_figures=True)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertTrue("from SQLite extracted_leaves" in (proc.stdout + proc.stderr) and "SQL_S03_OK" in proc.stdout)

            ind_df, spec_df = pd.read_csv(out_ind), pd.read_csv(out_otu)
            self.assertEqual(len(spec_df), 10)
            self.assertTrue({("NCU-A1", 0), ("NCU-A1", 1)}.issubset({(r["catalogNumber"], int(r["plant_individual_id"])) for _, r in spec_df.iterrows()}))
            self.assertTrue({"B1", "C1"}.issubset(ind_df.columns) and {"B1", "C1"}.isdisjoint(spec_df.columns))
            self.assertFalse((tables_dir / "fourier_pcs.csv").exists() or (tables_dir / "symmetric_fourier_pcs.csv").exists() or (PROJECT_ROOT / "Rplots.pdf").exists())

            # Uncalibrated tick_lattice_unboxed mm gating + photometry preservation
            mm_cols = ["centroid_size", "log_centsize", "area_mm2", "petiole_length_mm", "blade_length_mm", "petiole_width_mm", "blade_width_mm"]
            for df_chk in (ind_df, spec_df):
                tr = df_chk[df_chk["catalogNumber"] == "V_TICK_1"]
                self.assertTrue(len(tr) >= 1 and (tr["scale_source"] == "tick_lattice_unboxed").all() and (tr["is_calibrated_mm"].astype(str).str.upper() == "FALSE").all() and all(tr[c].isna().all() for c in mm_cols) and tr["petiole_to_blade_ratio"].notna().all())
            t_otu = spec_df[spec_df["catalogNumber"] == "V_TICK_1"].iloc[0]
            self.assertTrue(pd.isna(t_otu["cauline_blade_length_mm"]) and math.isclose(float(t_otu["blade_cie_l_sheet_delta"]), -19.0, abs_tol=1e-4) and math.isclose(float(t_otu["blade_cie_a_delta"]), 3.4, abs_tol=1e-4) and math.isclose(float(t_otu["blade_cie_b_delta"]), 14.7, abs_tol=1e-4))

            conn = get_db_connection(db_path=db_path, init_schema=False, read_only=True)
            try:
                self.assertEqual((int(conn.execute("SELECT COUNT(*) FROM leaf_efa_harmonics WHERE run_id=?;", (run_id,)).fetchone()[0]), int(conn.execute("SELECT COUNT(*) FROM otu_morphometrics WHERE run_id=?;", (run_id,)).fetchone()[0])), (20, 10))
                lh_abax = dict(conn.execute("SELECT * FROM leaf_efa_harmonics WHERE run_id=? AND catalogNumber='V_ABAX_1' AND leaf_id=1;", (run_id,)).fetchone())
                lh_void = dict(conn.execute("SELECT * FROM leaf_efa_harmonics WHERE run_id=? AND catalogNumber='V_VOID_SQL' AND leaf_id=1;", (run_id,)).fetchone())
                om_tick = dict(conn.execute("SELECT * FROM otu_morphometrics WHERE run_id=? AND catalogNumber='V_TICK_1';", (run_id,)).fetchone())
                om_abax = dict(conn.execute("SELECT * FROM otu_morphometrics WHERE run_id=? AND catalogNumber='V_ABAX_1';", (run_id,)).fetchone())
                vm_abax = dict(conn.execute("SELECT * FROM v_integrative_triage_master WHERE run_id=? AND catalogNumber='V_ABAX_1';", (run_id,)).fetchone())
                self.assertTrue(lh_abax["B1"] is not None and lh_abax["C1"] is not None and all(lh_void[c] is None for c in ("A1", "B1", "C1", "D1")))
                self.assertTrue(om_tick["scale_source"] == "tick_lattice_unboxed" and int(om_tick["is_calibrated_mm"]) == 0 and all(om_tick[c] is None for c in mm_cols))
                for row in (om_abax, vm_abax):
                    for col, val in (("blade_cie_l_sheet_delta", -19.0), ("blade_cie_l_q85_sheet_delta", -14.0), ("abaxial_leaf_fraction", 0.5), ("abaxial_cie_l_sheet_delta", -3.5), ("basal_cordate_index", 0.30), ("base_angle_deg", 114.0)):
                        self.assertAlmostEqual(float(row[col]), val, places=4)
                    self.assertTrue(int(row["is_abaxial_pressed_leaf"]) == 1 and 42.0 <= float(row["lamina_trace_length_mm"]) <= 46.0)
            finally:
                conn.close()

    def test_sqlite_synonyms_rtree_bbox_void_qc_and_petiole_terminal_lobe_guards(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript not installed or --fast mode active.")
        with tempfile.TemporaryDirectory(prefix="t_s03_syn_") as td:
            eph_db = Path(td) / "ephemeral_syn_bbox.sqlite"
            conn = open_cloned_test_db(eph_db)
            try:
                with conn:
                    conn.executemany("INSERT INTO taxon_synonyms (raw_name_lower, canonical_packera) VALUES (?, ?);", [("packera synalpha", "Packera canonbeta"), ("packera synalpha c.auth", "Packera canonbeta"), ("senecio synalpha", "Packera canonbeta")])
                    conn.executemany("INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, determiner_tier, qc_status) VALUES (?, ?, ?, ?, 'PASS');", [("CAT_KEEP", "Packera synalpha C.Auth", "Packera canonbeta", "Tier_1_Gold"), ("CAT_DROP", "Packera gammataxon", "Packera gammataxon", "Tier_2_Silver")])
                    conn.executemany("INSERT INTO plant_individuals (catalogNumber, plant_individual_id) VALUES (?, 1);", [("CAT_KEEP",), ("CAT_DROP",)])
                upsert_vouchers_records(conn, [{"catalogNumber": "NCU-GEO-NC", "scientificName": "Packera aurea"}, {"catalogNumber": "NCU-GEO-ME", "scientificName": "Packera paupercula"}])
                upsert_environmental_cache_records(conn, [{"catalogNumber": "NCU-GEO-NC", "latitude": 35.91320, "longitude": -79.05580, "fine_soil_ph": 5.6, "sgmc_lithology_class": "Felsic_Crystalline"}, {"catalogNumber": "NCU-GEO-ME", "latitude": 44.80160, "longitude": -68.77120, "fine_soil_ph": 6.2, "sgmc_lithology_class": "Carbonate"}], demo=False)
                populate_run_active_cohort(conn, run_id="test_run", voucher_rows=[{"catalogNumber": "CAT_KEEP", "species_standardized": "Packera synalpha", "determiner_tier": "Tier_1_Gold"}, {"catalogNumber": "CAT_DROP", "species_standardized": "Packera gammataxon", "determiner_tier": "Tier_2_Silver"}])
                with conn:
                    conn.executemany("INSERT INTO otu_morphometrics (run_id, catalogNumber, plant_individual_id, species_standardized) VALUES (?, ?, 1, ?);", [("test_run", "CAT_KEEP", "Packera synalpha"), ("test_run", "CAT_DROP", "Packera gammataxon")])
                populate_run_active_cohort(conn, run_id="test_run", voucher_rows=[{"catalogNumber": "CAT_KEEP", "species_standardized": "Packera canonbeta", "determiner_tier": "Tier_1_Gold"}])
                rows_om = conn.execute("SELECT catalogNumber, plant_individual_id, species_standardized FROM otu_morphometrics WHERE run_id = 'test_run';").fetchall()
                self.assertEqual([(r[0], int(r[1]), r[2]) for r in rows_om], [("CAT_KEEP", 1, "Packera canonbeta")])
            finally:
                conn.close()

            r_code = (
                "if (!exists('merge_manifest_petiole_traits_by_individual', mode = 'function')) source('plantmatics/morphometrics/gmm_cda/step04_allometry_merger_utils.R'); "
                "if (!exists('center_stage06_photometry_by_institution', mode = 'function')) source('plantmatics/synthesis/discovery/step07_diagnosability_key_utils.R'); "
                "syn_res <- standardize_taxon_name(c('Packera synalpha', 'Packera synalpha C.Auth', 'P. synalpha', 'Senecio synalpha', 'Packera canonbeta var. minor')); "
                "stopifnot(identical(as.character(syn_res), rep('Packera canonbeta', 5L))); "
                f"df_bb <- query_environmental_cache_sqlite(db_path = '{eph_db.as_posix()}', bbox = c(-80.5, -78.0, 35.0, 36.5)); "
                "stopifnot(nrow(df_bb) == 1L, as.character(df_bb$catalogNumber[1L]) == 'NCU-GEO-NC'); "
                "df_q <- data.frame(solidity = c(0.60, 0.60, 0.88, 0.88), bilateral_dice = c(0.62, 0.62, 0.91, 0.91), si_a = c(0.22, 0.22, 0.03, 0.03), lm3_gates_pass = c(FALSE, FALSE, TRUE, TRUE), bilateral_lobe_symmetry = c(FALSE, TRUE, TRUE, TRUE), enclosed_void_frac = c(0.0, 0.0, 0.045, 0.0), hole_area_frac = c(0.0, 0.0, 0.0, 0.050), stringsAsFactors = FALSE); "
                "stopifnot(identical(as.logical(evaluate_step03_lm3_efa_qc(df_q, allow_multi_component_ect = FALSE)), c(FALSE, TRUE, FALSE, FALSE))); "
                "stopifnot(identical(as.logical(evaluate_step03_lm3_efa_qc(df_q, allow_multi_component_ect = TRUE)), c(FALSE, TRUE, TRUE, FALSE))); "
                "df_l <- data.frame(catalogNumber = c('B1','B1','C1','C1'), plant_individual_id = 0L, leaf_zone = c('basal','basal','cauline','cauline'), is_calibrated_mm = TRUE, scale_source = 'ruler_calibrated', solidity = c(0.90,0.88,0.70,0.72), dissection_index = c(1.1,1.1,1.4,1.3), aspect_ratio = c(1.5,1.6,2.2,2.1), circularity = c(0.7,0.7,0.5,0.5), archetype_score = c(0.9,0.9,0.8,0.8), area_px = c(1000,1100,800,750), centroid_size = c(30,32,20,21), sym_var = c(0.95,0.95,0.90,0.90), asym_var = c(0.05,0.05,0.10,0.10), pct_asymmetry = c(0.05,0.05,0.10,0.10), harmonic_roughness = c(0.1,0.1,0.2,0.2), leaf_quality_weight = 1.0, petiole_length_mm = c(0.0,24.0,0.0,0.0), petiole_width_mm = c(0.0,1.5,0.0,0.0), blade_length_mm = c(30,30,25,25), petiole_to_blade_ratio = c(0.0,0.80,0.0,0.0), A1 = 1.0, D1 = c(0.5,0.5,0.4,0.4), stringsAsFactors = FALSE); "
                "sp <- aggregate_step03_otu_medians_fast(df_l, c('A1','D1'), c('A1','D1')); "
                "b1 <- sp[sp$catalogNumber == 'B1', ]; c1 <- sp[sp$catalogNumber == 'C1', ]; "
                "stopifnot(abs(b1$petiole_length_mm - 24.0) < 1e-4, abs(b1$petiole_to_blade_ratio - 0.80) < 1e-4, is.na(c1$petiole_length_mm), is.na(c1$petiole_to_blade_ratio)); "
                "tf <- tempfile(fileext = '.csv'); on.exit(unlink(tf), add = TRUE); "
                "write.csv(data.frame(catalogNumber = c('B1','B1','C1'), plant_individual_id = 0L, efa_qc_pass = c(0L,1L,1L), leaf_zone = c('basal','basal','cauline'), is_calibrated_mm = TRUE, scale_source = 'ruler_calibrated', petiole_length_mm = c(99.0,20.0,0.0), blade_length_mm = c(30,30,25), petiole_to_blade_ratio = c(3.30,0.6667,0.0)), tf, row.names = FALSE); "
                "agg1 <- merge_manifest_petiole_traits_by_individual(data.frame(catalogNumber = c('B1','C1'), plant_individual_id = 0L, stringsAsFactors = FALSE), tf); "
                "stopifnot(abs(agg1$petiole_length_mm[agg1$catalogNumber == 'B1'] - 20.0) < 1e-4, is.na(agg1$petiole_to_blade_ratio[agg1$catalogNumber == 'C1'])); "
                "kt <- build_dichotomous_key_table(data.frame(is_calibrated_mm = rep(TRUE, 12L), terminal_lobe_area_frac = c(rep(0.92, 6L), rep(0.45, 6L)), petiole_to_blade_ratio = c(rep(1.4, 6L), rep(0.5, 6L))), c(rep('L1', 6L), rep('L2', 6L))); "
                "stopifnot('terminal_lobe_area_frac' %in% kt$trait_name); "
                "cat('STEP03_SQL_QC_PETIOLE_OK\\n')"
            )
            env = {**os.environ, "PLANTMATICS_DB_PATH": str(eph_db)}
            proc = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step03", cwd=PROJECT_ROOT, env=env, skip_figures=True)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertIn("STEP03_SQL_QC_PETIOLE_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
