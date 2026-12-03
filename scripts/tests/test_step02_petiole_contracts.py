#!/usr/bin/env python3
"""Regression tests for Step 02 to Step 07 petiole extraction, rescoring, and leak-prevention contracts."""

from __future__ import annotations

import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.db import ensure_pipeline_run, get_db_connection, populate_run_active_cohort, upsert_rows_generic, upsert_vouchers_records
from scripts.tests._lm3_native_test_helpers import seed_lm3_sqlite_and_assets
from scripts.tests._r_session import rscript_available, run_warm_r_cmd
from scripts.vision.rescore_step02_qc_and_zones import rescore_tier_a_leaves
from scripts.vision.step02_lm3_db_parceler import parcel_lm3_specimen_sheet
from scripts.vision.step02_petiole_scape_metrics import approximate_petiole_and_scape_metrics
from scripts.vision.step02_rosette_crown_pose import _apply_keypoints_31_pose


class TestStep02To07PetioleContracts(unittest.TestCase):
    """Verify petiole pose geometry, parceler precedence, stem-bleed guards, rescorer NULL clearing, and downstream SQL/R gates."""

    def test_keypoints_31_pose_sheet_space_guard_and_no_lamina_width_fallback(self) -> None:
        """Sheet-space keypoints must never be double-offset by crop origin, and petiole_width_px must stay None without native width."""
        kps_sheet = {
            "lamina_tip": (600.0, 900.0, 0.96),
            "lamina_base": (600.0, 1020.0, 0.95),
            "petiole_0": (600.0, 1020.0, 0.94),
            "petiole_1": (600.0, 1050.0, 0.93),
            "petiole_2": (600.0, 1080.0, 0.93),
            "petiole_3": (600.0, 1110.0, 0.92),
            "petiole_4": (600.0, 1140.0, 0.92),
            "petiole_tip": (600.0, 1140.0, 0.94),
            "width_left": (555.0, 960.0, 0.95),
            "width_right": (645.0, 960.0, 0.95),
        }
        for flag in (True, False):
            state = {
                "p_apex": (600.0, 905.0),
                "p_base": (600.0, 1015.0),
                "p_petiole_tip": (600.0, 1015.0),
                "ray_dir": (0.0, 1.0),
                "has_lm3_petiole_pose": False,
                "pose_petiole_polyline_px": None,
                "petiole_width_mm": None,
                "petiole_width_px": None,
            }
            _apply_keypoints_31_pose(
                {"local_mask_origin": (520.0, 860.0)},
                kps_sheet,
                flag,
                520.0,
                860.0,
                state,
            )
            self.assertAlmostEqual(state["p_base"][0], 600.0, delta=0.5)
            self.assertAlmostEqual(state["p_base"][1], 1020.0, delta=0.5)
            self.assertAlmostEqual(state["p_petiole_tip"][1], 1140.0, delta=0.5)
            self.assertAlmostEqual(state["pose_petiole_polyline_px"], 120.0, delta=0.5)
            self.assertIsNone(state["petiole_width_px"], "width_left/width_right must never populate petiole_width_px.")

    def test_parceler_pose_polyline_fallback_and_zero_petiole_guard(self) -> None:
        """Parceler must ignore 0.0 leaf_petiole rows, fall back to 7-pt pose polyline unscaled by work_scale, and track has_native_petiole_mask."""
        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            lam = np.zeros((160, 120), dtype=np.uint8)
            cv2.ellipse(lam, (60, 80), (35, 65), 0, 0, 360, 255, -1)
            kps_sheet = {
                "lamina_tip": (260.0, 220.0, 0.95),
                "lamina_base": (260.0, 340.0, 0.95),
                "petiole_0": (260.0, 340.0, 0.94),
                "petiole_1": (260.0, 370.0, 0.93),
                "petiole_2": (260.0, 400.0, 0.93),
                "petiole_3": (260.0, 430.0, 0.92),
                "petiole_4": (260.0, 460.0, 0.92),
                "petiole_tip": (260.0, 460.0, 0.94),
            }
            db_path, reports_dir = seed_lm3_sqlite_and_assets(
                tmp_p / "lm3_work",
                [
                    {
                        "image_stem": "PET_PARCEL_1",
                        "orig_h": 1200,
                        "orig_w": 800,
                        "work_scale": 0.5,
                        "cf_px_per_cm": 100.0,
                        "cf_source": "ruler_calibrated",
                        "leaves": [
                            {
                                "crop_bbox_sheet": (200, 200, 480, 320),
                                "lamina_mask": lam,
                                "oriented_mask": lam,
                                "petiole_mask": None,
                                "petiole_length_px": 0.0,
                                "keypoints_sheet": kps_sheet,
                                "landmark_meas": {"blade_length_px": 120.0, "petiole_length_px": None},
                            }
                        ],
                    }
                ],
                run_name="pet_test",
            )
            img_dummy = tmp_p / "PET_PARCEL_1.jpg"
            cv2.imwrite(str(img_dummy), np.full((1200, 800, 3), 240, dtype=np.uint8))
            lconn = sqlite3.connect(str(db_path))
            lconn.row_factory = sqlite3.Row
            try:
                spec_row = lconn.execute("SELECT * FROM specimen WHERE image_stem = 'PET_PARCEL_1';").fetchone()
                parcel = parcel_lm3_specimen_sheet(
                    lconn, spec_row, "PET_PARCEL_1", img_dummy, "Packera aurea", reports_dir, tmp_p / "out", ect_enabled=False
                )
            finally:
                lconn.close()
            self.assertIsNotNone(parcel)
            self.assertEqual(len(parcel["parceled_leaves"]), 1)
            pl_item = parcel["parceled_leaves"][0]
            inst = pl_item["inst"]
            self.assertFalse(inst.has_native_petiole_mask)
            self.assertIsNotNone(pl_item["petiole_length_px_native"])
            self.assertAlmostEqual(float(pl_item["petiole_length_px_native"]), 120.0, delta=1.5)
            self.assertIsNone(inst.petiole_width_px)

    def test_stem_bleed_guard_and_occluded_scape_denominator_masking(self) -> None:
        """Upward stem bleed (PBR > 2.5) and unmasked extreme outliers must be masked to NaN; genuine downward basal petioles survive; occluded petioles mask scape_to_basal_leaf_ratio."""
        leaves_bleed = [
            {
                "leaf_id": 1,
                "plant_individual_id": 0,
                "leaf_zone": "basal",
                "p_base": (400.0, 900.0),
                "p_apex": (400.0, 800.0),
                "p_petiole_tip": (400.0, 520.0),  # points UPWARD away from crown at y=1050
                "blade_length_px": 100.0,
                "geodesic_petiole_skeleton_px": 380.0,
                "has_petiole_mask": True,
            },
            {
                "leaf_id": 2,
                "plant_individual_id": 0,
                "leaf_zone": "basal",
                "p_base": (430.0, 660.0),
                "p_apex": (430.0, 560.0),
                "p_petiole_tip": (400.0, 1050.0),  # genuine long basal petiole pointing DOWN toward crown
                "blade_length_px": 100.0,
                "geodesic_petiole_skeleton_px": 410.0,
                "has_petiole_mask": True,
            },
            {
                "leaf_id": 3,
                "plant_individual_id": 0,
                "leaf_zone": "basal",
                "p_base": (380.0, 700.0),
                "p_apex": (380.0, 620.0),
                "p_petiole_tip": (400.0, 1050.0),
                "blade_length_px": 80.0,
                "geodesic_petiole_skeleton_px": 560.0,  # PBR = 7.0 without Petiole mask
                "has_petiole_mask": False,
            },
        ]
        res = approximate_petiole_and_scape_metrics(
            basal_leaves=leaves_bleed,
            p_crown=(400.0, 1050.0),
            px_per_cm=100.0,
            p_corymb=(400.0, 200.0),
            root_boxes=[((1030, 380, 1070, 420), 0.9, 9)],
        )
        by_id = {m["leaf_id"]: m for m in res["leaf_metrics"]}
        self.assertTrue(np.isnan(by_id[1]["petiole_length_px"]), "Upward stem bleed (PBR > 2.5) must be masked to NaN.")
        self.assertTrue(by_id[1]["stem_bleed_masked"])
        self.assertAlmostEqual(by_id[2]["petiole_length_px"], 410.0, delta=0.5)
        self.assertAlmostEqual(by_id[2]["petiole_to_blade_ratio"], 4.10, delta=0.02)
        self.assertTrue(np.isnan(by_id[3]["petiole_length_px"]), "Unmasked PBR > 6.5 outlier must be masked to NaN.")

        res_occ = approximate_petiole_and_scape_metrics(
            basal_leaves=[
                {
                    "leaf_id": 10,
                    "plant_individual_id": 0,
                    "leaf_zone": "basal",
                    "p_base": (400.0, 900.0),
                    "p_apex": (400.0, 800.0),
                    "blade_length_px": 100.0,
                    "geodesic_petiole_skeleton_px": None,
                }
            ],
            p_crown=(400.0, 1050.0),
            px_per_cm=100.0,
            p_corymb=(400.0, 200.0),
            root_boxes=[((1030, 380, 1070, 420), 0.9, 9)],
        )
        self.assertTrue(np.isnan(res_occ["scape_to_basal_leaf_ratio"]), "Occluded basal petioles must mask scape_to_basal_leaf_ratio to NaN.")

    def test_rescorer_zone_flip_and_uncalibrated_demotion_clear_stale_values(self) -> None:
        """Rescorer must clear stale 0.0 on cauline->basal flips, set 0.0 on basal->cauline flips, and NULL stale *_mm on uncalibrated sheets."""
        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            data_dir = tmp_p / "data"
            masks_dir, tables_dir = data_dir / "masks", data_dir / "tables"
            masks_dir.mkdir(parents=True, exist_ok=True)
            tables_dir.mkdir(parents=True, exist_ok=True)
            db_file = data_dir / "plantmatics.sqlite"
            m1 = np.zeros((160, 120), dtype=np.uint8)
            cv2.ellipse(m1, (60, 80), (32, 60), 0, 0, 360, 255, -1)
            m_p = masks_dir / "FLIP_1_leaf1.png"
            cv2.imwrite(str(m_p), m1)

            conn = get_db_connection(db_path=db_file, init_schema=True)
            try:
                with conn:
                    conn.execute(
                        "INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, determiner_tier, qc_status) "
                        "VALUES ('FLIP_1', 'Packera aurea', 'Packera aurea', 'Tier_1_Gold', 'PASS');"
                    )
                    conn.execute(
                        "INSERT INTO plant_individuals (catalogNumber, plant_individual_id, crown_x, crown_y, plant_height_px) "
                        "VALUES ('FLIP_1', 0, 500.0, 2200.0, 1500.0);"
                    )
                    conn.execute(
                        "INSERT INTO voucher_reproductive_phenology (catalogNumber, plant_individual_id, capitula_count) "
                        "VALUES ('FLIP_1', 0, 8);"
                    )
                    # Leaf 1: currently tagged cauline with stale 0.0, sits right at crown on calibrated sheet -> flips to basal (must become NULL)
                    # Leaf 2: currently tagged basal with NULL, sits high up stem (y=900) on calibrated sheet -> flips to cauline (must become 0.0)
                    # Leaf 3: uncalibrated tick_lattice_unboxed with stale blade_length_mm=33.0 -> must be NULLed!
                    rows = [
                        ("FLIP_1", 0, 1, "FLIP_1_L1", str(m_p), "[[60,140],[30,80],[60,20],[90,80]]", 460, 2060, 540, 2180, 120.0, 0.0, 0.0, 12.0, 0.0, 60.0, 10.0, 1, "ruler_calibrated", "cauline", 0.55, 0.95, 1.8, 6000.0, 1),
                        ("FLIP_1", 0, 2, "FLIP_1_L2", str(m_p), "[[60,140],[30,80],[60,20],[90,80]]", 470, 880, 530, 980, 100.0, None, None, 10.0, None, 50.0, 10.0, 1, "ruler_calibrated", "basal", 0.55, 0.95, 1.8, 5000.0, 1),
                        ("FLIP_1", 0, 3, "FLIP_1_L3", str(m_p), "[[60,140],[30,80],[60,20],[90,80]]", 450, 2070, 550, 2190, 120.0, 80.0, 0.6667, 33.0, 22.0, 150.0, 10.0, 0, "tick_lattice_unboxed", "basal", 0.90, 0.95, 1.8, 6000.0, 1),
                    ]
                    conn.executemany(
                        "INSERT INTO extracted_leaves (catalogNumber, plant_individual_id, leaf_id, shape_id, mask_path, contour_xy_json, "
                        "bbox_x1, bbox_y1, bbox_x2, bbox_y2, blade_length_px, petiole_length_px, petiole_to_blade_ratio, blade_length_mm, "
                        "petiole_length_mm, area_mm2, pixels_per_mm, is_calibrated_mm, scale_source, leaf_zone, leaf_zone_confidence, "
                        "solidity, aspect_ratio, area_px, efa_qc_pass) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?);",
                        rows,
                    )
            finally:
                conn.close()

            manifest_csv = tables_dir / "extracted_leaf_manifest.csv"
            pd.DataFrame([
                {"catalogNumber": "FLIP_1", "plant_individual_id": 0, "leaf_id": i, "leaf_zone": "cauline" if i == 1 else "basal", "petiole_length_px": 0.0 if i == 1 else np.nan, "petiole_to_blade_ratio": 0.0 if i == 1 else np.nan, "blade_length_mm": 33.0}
                for i in (1, 2, 3)
            ]).to_csv(manifest_csv, index=False)

            rescore_tier_a_leaves(db_path=db_file, data_dir=data_dir, manifest_csv=manifest_csv, workers=1)

            conn2 = sqlite3.connect(str(db_file))
            try:
                got = {
                    int(r[0]): {"zone": r[1], "pet_px": r[2], "pet_mm": r[3], "pbr": r[4], "bld_mm": r[5], "area_mm2": r[6]}
                    for r in conn2.execute(
                        "SELECT leaf_id, leaf_zone, petiole_length_px, petiole_length_mm, petiole_to_blade_ratio, blade_length_mm, area_mm2 "
                        "FROM extracted_leaves WHERE catalogNumber = 'FLIP_1' ORDER BY leaf_id;"
                    ).fetchall()
                }
            finally:
                conn2.close()

            self.assertEqual(got[1]["zone"], "basal")
            self.assertIsNone(got[1]["pet_px"], "Stale 0.0 petiole_length_px must become NULL on basal leaf.")
            self.assertIsNone(got[1]["pet_mm"])
            self.assertIsNone(got[1]["pbr"])
            self.assertEqual(got[2]["zone"], "cauline")
            self.assertEqual(got[2]["pet_px"], 0.0)
            self.assertEqual(got[2]["pbr"], 0.0)
            self.assertEqual(got[2]["pet_mm"], 0.0)
            self.assertIsNone(got[3]["bld_mm"], "Uncalibrated tick_lattice_unboxed blade_length_mm must be NULLed.")
            self.assertIsNone(got[3]["pet_mm"])
            self.assertIsNone(got[3]["area_mm2"])

    def test_master_view_does_not_resurrect_pi_petiole_over_null_om(self) -> None:
        """v_integrative_triage_master must expose om.* directly without coalescing stale plant_individuals petiole columns."""
        with tempfile.TemporaryDirectory() as tmp_d:
            db_path = Path(tmp_d) / "view_test.sqlite"
            conn = get_db_connection(db_path=db_path, init_schema=True)
            try:
                v_rows = [{"catalogNumber": "MV_1", "scientificName": "Packera aurea", "species_raw": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_1_Gold"}]
                upsert_vouchers_records(conn, v_rows)
                with conn:
                    conn.execute(
                        "INSERT INTO plant_individuals (catalogNumber, plant_individual_id, petiole_length_mm, petiole_width_mm, blade_length_mm, petiole_to_blade_ratio) "
                        "VALUES ('MV_1', 0, 44.0, 2.5, 38.0, 1.1579);"
                    )
                ensure_pipeline_run(conn, run_id="r_mv", run_dir=Path(tmp_d))
                populate_run_active_cohort(conn, run_id="r_mv", voucher_rows=v_rows, clear_existing=True)
                upsert_rows_generic(
                    conn,
                    "otu_morphometrics",
                    [{"run_id": "r_mv", "catalogNumber": "MV_1", "plant_individual_id": 0, "morph_tier_source": "Cauline_Only_Fallback", "petiole_length_mm": None, "petiole_width_mm": None, "blade_length_mm": None, "petiole_to_blade_ratio": None}],
                    ("run_id", "catalogNumber", "plant_individual_id"),
                )
                row = conn.execute(
                    "SELECT petiole_length_mm, petiole_width_mm, blade_length_mm, petiole_to_blade_ratio "
                    "FROM v_integrative_triage_master WHERE run_id = 'r_mv' AND catalogNumber = 'MV_1';"
                ).fetchone()
                self.assertEqual(tuple(row), (None, None, None, None))
            finally:
                conn.close()

    def test_r_step03_step04_step07_petiole_and_terminal_lobe_guards(self) -> None:
        """Warm-R verification of Step 03 zero-exclusion and Cauline_Only_Fallback isolation, Step 04 QC manifest gating, and Step 07 terminal_lobe_area_frac."""
        if not rscript_available():
            self.skipTest("Rscript not available or fast mode enabled.")
        r_code = r"""
        source("scripts/morphometrics/fourier_parallel_utils.R")
        source("scripts/morphometrics/step04_allometry_merger_utils.R")
        source("scripts/analysis/step07_diagnosability_key_utils.R")

        df_l <- data.frame(
          catalogNumber = c("B1", "B1", "C1", "C1"),
          plant_individual_id = c(0L, 0L, 0L, 0L),
          leaf_zone = c("basal", "basal", "cauline", "cauline"),
          is_calibrated_mm = c(TRUE, TRUE, TRUE, TRUE),
          scale_source = c("ruler_calibrated", "ruler_calibrated", "ruler_calibrated", "ruler_calibrated"),
          solidity = c(0.90, 0.88, 0.70, 0.72),
          dissection_index = c(1.1, 1.1, 1.4, 1.3),
          aspect_ratio = c(1.5, 1.6, 2.2, 2.1),
          circularity = c(0.7, 0.7, 0.5, 0.5),
          archetype_score = c(0.9, 0.9, 0.8, 0.8),
          area_px = c(1000, 1100, 800, 750),
          centroid_size = c(30, 32, 20, 21),
          sym_var = c(0.95, 0.95, 0.90, 0.90),
          asym_var = c(0.05, 0.05, 0.10, 0.10),
          pct_asymmetry = c(0.05, 0.05, 0.10, 0.10),
          harmonic_roughness = c(0.1, 0.1, 0.2, 0.2),
          leaf_quality_weight = c(1.0, 1.0, 1.0, 1.0),
          petiole_length_mm = c(0.0, 24.0, 0.0, 0.0),
          petiole_width_mm = c(0.0, 1.5, 0.0, 0.0),
          blade_length_mm = c(30.0, 30.0, 25.0, 25.0),
          petiole_to_blade_ratio = c(0.0, 0.80, 0.0, 0.0),
          A1 = c(1.0, 1.0, 1.0, 1.0), D1 = c(0.5, 0.5, 0.4, 0.4),
          stringsAsFactors = FALSE
        )
        sp <- aggregate_step03_otu_medians_fast(df_l, c("A1", "D1"), c("A1", "D1"))
        b1 <- sp[sp$catalogNumber == "B1", ]
        c1 <- sp[sp$catalogNumber == "C1", ]
        stopifnot(abs(b1$petiole_length_mm - 24.0) < 1e-4)
        stopifnot(abs(b1$petiole_to_blade_ratio - 0.80) < 1e-4)
        stopifnot(is.na(c1$petiole_length_mm), is.na(c1$petiole_to_blade_ratio))

        tf <- tempfile(fileext = ".csv")
        on.exit(unlink(tf), add = TRUE)
        write.csv(data.frame(
          catalogNumber = c("B1", "B1", "C1"),
          plant_individual_id = c(0L, 0L, 0L),
          efa_qc_pass = c(0L, 1L, 1L),
          leaf_zone = c("basal", "basal", "cauline"),
          is_calibrated_mm = c(TRUE, TRUE, TRUE),
          scale_source = c("ruler_calibrated", "ruler_calibrated", "ruler_calibrated"),
          petiole_length_mm = c(99.0, 20.0, 0.0),
          blade_length_mm = c(30.0, 30.0, 25.0),
          petiole_to_blade_ratio = c(3.30, 0.6667, 0.0)
        ), tf, row.names = FALSE)
        agg0 <- data.frame(catalogNumber = c("B1", "C1"), plant_individual_id = c(0L, 0L), stringsAsFactors = FALSE)
        agg1 <- merge_manifest_petiole_traits_by_individual(agg0, tf)
        stopifnot(abs(agg1$petiole_length_mm[agg1$catalogNumber == "B1"] - 20.0) < 1e-4)
        stopifnot(is.na(agg1$petiole_to_blade_ratio[agg1$catalogNumber == "C1"]))

        k_df <- data.frame(
          is_calibrated_mm = rep(TRUE, 12),
          terminal_lobe_area_frac = c(rep(0.92, 6), rep(0.45, 6)),
          petiole_to_blade_ratio = c(rep(1.4, 6), rep(0.5, 6))
        )
        kt <- build_dichotomous_key_table(k_df, c(rep("L1", 6), rep("L2", 6)))
        stopifnot("terminal_lobe_area_frac" %in% kt$trait_name)
        cat("R_PETIOLE_CONTRACTS_OK\n")
        """
        proc = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step03", cwd=PROJECT_ROOT, skip_figures=True)
        self.assertEqual(proc.returncode, 0, f"Warm-R petiole contracts failed:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("R_PETIOLE_CONTRACTS_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
