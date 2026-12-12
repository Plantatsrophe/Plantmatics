#!/usr/bin/env python3
"""Regression tests for Step 02 to Step 07 petiole extraction, rescoring, and leak-prevention contracts."""

from __future__ import annotations

import importlib
import json
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

step02 = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract")
from plantmatics.core.db.store.db import ensure_pipeline_run, populate_run_active_cohort, upsert_rows_generic, upsert_vouchers_records
from tests._fixtures._lm3_native_test_helpers import make_mock_machine3_executor, seed_lm3_sqlite_and_assets
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
from plantmatics.vision.morphology.leaf_geometry_utils import compute_lm3_shape_metrics
from plantmatics.vision.morphology.organ_crown_metrics import _parse_basal_leaf_pose, estimate_rosette_crown_point
from plantmatics.vision.rescore_and_audit.rescore_step02_qc_and_zones import rescore_tier_a_leaves
from plantmatics.vision.morphology.step02_geodesic_plant_height import apply_geodesic_heights_to_ramets, compute_geodesic_plant_heights_on_sheet
from plantmatics.vision.lm3.step02_lm3_db_parceler import parcel_lm3_specimen_sheet
from plantmatics.vision.lm3.step02_lm3_petiole_reconcile import measure_petiole_polygon_arc_px, reconcile_lm3_native_petiole_and_blade
from plantmatics.vision.morphology.step02_petiole_scape_metrics import approximate_petiole_and_scape_metrics
from plantmatics.vision.morphology.step02_rosette_crown_pose import _apply_keypoints_31_pose
from plantmatics.vision.sidecars.step02_stem_field_sidecar import (
    apply_stem_field_to_ramets_and_zones,
    decode_stem_field_logits,
    project_point_onto_polyline,
    resolve_sheet_stem_heights_and_zones,
)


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

            conn = open_cloned_test_db(db_file)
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
            conn = open_cloned_test_db(db_path)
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

    def test_petiole_reconciliation_geodesic_height_crown_pose_and_cordate_mm(self) -> None:
        """Verify LM3 petiole polygon recovery, V-folded geodesic height, 6-pt crown pose, local-mask pose alignment, and cordate blade_length_mm."""
        poly_px = measure_petiole_polygon_arc_px([json.dumps([[50, 100], [56, 100], [58, 180], [90, 250], [84, 254], [50, 182]])], work_scale=0.5)
        self.assertGreater(poly_px, 280.0)
        res = reconcile_lm3_native_petiole_and_blade(lp_len_work=20.0, lp_touches_leaf=1, lm_pet_trace_work=19.5, lm_blade_len_work=210.0, pet_poly_px_native=poly_px, leaf_mask_span_px_native=140.0, work_scale=0.5)
        self.assertTrue(res["slipped_base_recovered"] and res["petiole_source"] == "lm3_petiole_poly_reconciled")
        self.assertAlmostEqual(res["petiole_length_px"], poly_px, delta=1.0)
        self.assertAlmostEqual(res["blade_length_px"], 140.0, delta=0.5)
        r_sw = reconcile_lm3_native_petiole_and_blade(lp_len_work=None, lm_pet_trace_work=90.0, lm_blade_len_work=140.0, pet_poly_px_native=0.0, leaf_mask_span_px_native=260.0, det_bbox_work=(10.0, 10.0, 180.0, 300.0), pet_tip_work=(95.0, 260.0), work_scale=1.0)
        self.assertAlmostEqual(r_sw["blade_length_px"], 140.0, delta=0.5)
        r_clip = reconcile_lm3_native_petiole_and_blade(lp_len_work=None, lm_pet_trace_work=12.0, lm_blade_len_work=160.0, pet_poly_px_native=0.0, leaf_mask_span_px_native=165.0, det_bbox_work=(50.0, 50.0, 200.0, 240.0), pet_tip_work=(52.0, 238.0), work_scale=1.0, is_cauline=False)
        r_caul = reconcile_lm3_native_petiole_and_blade(lp_len_work=None, lm_pet_trace_work=12.0, lm_blade_len_work=160.0, pet_poly_px_native=0.0, leaf_mask_span_px_native=165.0, det_bbox_work=(50.0, 50.0, 200.0, 240.0), pet_tip_work=(52.0, 238.0), work_scale=1.0, is_cauline=True)
        self.assertTrue(r_clip["is_petiole_border_clipped"] and r_clip["petiole_length_px"] is None and not r_caul["is_petiole_border_clipped"])

        mask = np.zeros((800, 600), dtype=np.uint8)
        cv2.line(mask, (150, 700), (150, 140), 255, thickness=12); cv2.line(mask, (150, 140), (250, 540), 255, thickness=12)
        mask[398:404, 140:162] = 0; cv2.line(mask, (480, 680), (480, 420), 255, thickness=12)
        stems = compute_geodesic_plant_heights_on_sheet(mask, [((650, 100, 760, 200), 0.90), ((200, 135, 240, 165), 0.55), ((640, 450, 720, 510), 0.85)], [(515, 225, 565, 275), (395, 455, 445, 505)], pixels_per_mm=2.0, is_calibrated_mm=True, boxes_are_yxyx=True)
        hts = sorted(float(s["plant_height_cm"]) for s in stems)
        self.assertTrue(len(stems) == 2 and abs(hts[0] - 13.0) < 2.2 and 37.0 < hts[1] < 53.0)
        tall, short = max(stems, key=lambda d: d["plant_height_cm"]), min(stems, key=lambda d: d["plant_height_cm"])
        self.assertTrue(tall["is_bent_stem"] and not short["is_bent_stem"])
        by_p, repro = {0: {"petiole_length_px": 100.0, "blade_length_px": 100.0}, 1: {"petiole_length_px": 60.0, "blade_length_px": 80.0}}, {}
        apply_geodesic_heights_to_ramets(stems, by_p, {0: (150.0, 680.0), 1: (480.0, 660.0)}, repro)
        self.assertAlmostEqual(by_p[0]["plant_height_cm"], tall["plant_height_cm"], places=2)
        self.assertAlmostEqual(repro["plant_height_cm"], tall["plant_height_cm"], places=2)

        crown_xy = estimate_rosette_crown_point([
            {"leaf_id": 1, "plant_individual_id": 0, "p_apex": (120.0, 190.0), "p_base": (160.0, 270.0)},
            {"leaf_id": 2, "plant_individual_id": 0, "p_apex": (200.0, 170.0), "p_base": (200.0, 260.0)},
            {"leaf_id": 3, "plant_individual_id": 0, "p_apex": (280.0, 190.0), "p_base": (240.0, 270.0)},
        ])
        self.assertTrue(abs(crown_xy[0] - 200.0) <= 1.5 and abs(crown_xy[1] - 350.0) <= 1.5)
        l_loc1 = {"leaf_id": 1, "plant_individual_id": 0, "p_base": (1950.0, 3600.0), "p_apex": (1820.0, 3420.0), "p_base_sheet": (1950.0, 3600.0), "p_apex_sheet": (1820.0, 3420.0), "mask_origin": (0.0, 0.0), "local_mask_origin": (1750.0, 3350.0), "blade_length_px": 222.0, "petiole_width_px": 14.0, "keypoints_31": {"lamina_tip": (70.0, 70.0, 0.95), "lamina_base": (200.0, 250.0, 0.95), "petiole_1": (210.0, 275.0, 0.92), "petiole_6": (245.0, 345.0, 0.90)}}
        l_loc2 = {"leaf_id": 2, "plant_individual_id": 0, "p_base": (2060.0, 3590.0), "p_apex": (2200.0, 3410.0), "p_base_sheet": (2060.0, 3590.0), "p_apex_sheet": (2200.0, 3410.0), "mask_origin": (0.0, 0.0), "local_mask_origin": (1960.0, 3340.0), "blade_length_px": 228.0, "petiole_width_px": 16.0, "keypoints_31": {"lamina_tip": (240.0, 70.0, 0.95), "lamina_base": (100.0, 250.0, 0.95), "petiole_1": (85.0, 280.0, 0.92), "petiole_6": (45.0, 360.0, 0.90)}}
        p_l1 = _parse_basal_leaf_pose(l_loc1)
        self.assertTrue(abs(p_l1["p_base"][0] - 1950.0) < 0.01 and abs(p_l1["p_petiole_tip"][0] - 1995.0) < 0.01 and abs(p_l1["p_petiole_tip"][1] - 3695.0) < 0.01)
        cr_loc = estimate_rosette_crown_point([l_loc1, l_loc2], root_boxes=[(3680, 1960, 3820, 2040)])
        sc_loc = approximate_petiole_and_scape_metrics(basal_leaves=[l_loc1, l_loc2], p_crown={0: cr_loc}, px_per_cm=100.0, root_boxes=[(3680, 1960, 3820, 2040)], capitula_detections=[(700, 1980, 760, 2020)])
        self.assertTrue(28.0 <= float(sc_loc["plant_height_cm"]) <= 31.5 and abs(float(sc_loc["petiole_width_mm"]) - 1.55) <= 0.15)

        l_st = [{"leaf_id": 1, "plant_individual_id": 0, "p_base": (200.0, 740.0), "p_apex": (200.0, 620.0), "geodesic_petiole_skeleton_px": 35.0}, {"leaf_id": 2, "plant_individual_id": 0, "p_base": (200.0, 760.0), "p_apex": (200.0, 660.0), "geodesic_petiole_skeleton_px": 90.0}]
        r_st = approximate_petiole_and_scape_metrics(basal_leaves=l_st, p_crown=(200.0, 800.0), px_per_cm=100.0, p_corymb=(200.0, 200.0))
        r_bt = approximate_petiole_and_scape_metrics(basal_leaves=l_st, p_crown=(200.0, 800.0), px_per_cm=100.0, p_corymb=(500.0, 500.0), upper_cauline_detections=[(200.0, 100.0)])
        r_fb = approximate_petiole_and_scape_metrics(basal_leaves=[{"leaf_id": 1, "plant_individual_id": 0, "p_base": (200.0, 740.0), "p_apex": (200.0, 620.0), "geodesic_petiole_skeleton_px": None}], p_crown=(200.0, 800.0), px_per_cm=100.0, p_corymb=(200.0, 200.0), root_boxes=[])
        self.assertTrue((not r_st["is_bent_stem"]) and abs(r_st["plant_height_cm"] - 6.0) < 1e-3 and r_bt["is_bent_stem"] and abs(r_bt["plant_height_cm"] - 12.0) < 0.05 and np.isnan(r_fb["plant_height_cm"]))

        pet_kps = {"lamina_tip": (500.0, 1480.0, 0.95), "lamina_base": (500.0, 1600.0, 0.95), **{f"petiole_{j}": (500.0, 1600.0 + float(j * 10), 0.92) for j in range(1, 7)}}
        pet_r = approximate_petiole_and_scape_metrics(basal_leaves=[{"leaf_id": 1, "plant_individual_id": 0, "blade_length_px": 120.0, "keypoints_31": pet_kps}], p_crown=(500.0, 1780.0), pixels_per_mm=10.0)
        self.assertTrue(abs(float(pet_r["petiole_length_px"]) - 60.0) <= 1.5 and abs(float(pet_r["petiole_length_mm"]) - 6.0) <= 0.15)
        m_rot = np.zeros((400, 400), dtype=np.uint8); cv2.ellipse(m_rot, (200, 200), (36, 130), 45, 0, 360, 255, -1)
        bx, by, bw, bh = cv2.boundingRect(m_rot)
        self.assertTrue(compute_lm3_shape_metrics(m_rot, bbox=(by, bx, by + bh, bx + bw))["extent"] >= 0.72 and compute_lm3_shape_metrics(m_rot, bbox=(0, 0, 400, 400))["extent"] < 0.35)

        cord_m = np.zeros((220, 180), dtype=np.uint8)
        cv2.ellipse(cord_m, (90, 92), (52, 70), 0, 0, 360, 255, -1)
        for dx in (-26, 26):
            cv2.circle(cord_m, (90 + dx, 166), 28, 255, -1)
        cv2.fillPoly(cord_m, [np.array([[90, 152], [72, 219], [108, 219]], dtype=np.int32)], 0)
        with tempfile.TemporaryDirectory() as td:
            tp = Path(td); img_p, v_csv = tp / "CORD_1.png", tp / "v.csv"
            cv2.imwrite(str(img_p), np.full((800, 600, 3), 235, dtype=np.uint8))
            pd.DataFrame([{"catalogNumber": "CORD_1", "image_path": str(img_p)}]).to_csv(v_csv, index=False)
            pipe = step02.SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tp / "data", device="cpu", force=True, save_debug_crops=False)
            try:
                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 800, "orig_w": 600, "work_scale": 1.0, "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": [{"crop_bbox_sheet": (200, 200, 420, 380), "lamina_mask": cord_m, "oriented_mask": cord_m, "ori_base_xy": (90.0, 152.0), "ori_tip_xy": (90.0, 22.0), "landmark_meas": {"blade_length_px": 130.0, "blade_width_px": 104.0}}]}])):
                    bnd = pipe.process_voucher("CORD_1", img_p, _return_bundle=True)
            finally:
                pipe.shutdown()
            self.assertAlmostEqual(float(bnd.extracted_records[0]["blade_length_mm"]), 17.2, delta=0.8)

    def test_stem_field_sidecar_multiramet_cut_quarantine_and_bent_zoning(self) -> None:
        """Verify 7-ch stem decoder, multi-ramet separation, cut-stem NaN quarantine, bent cauline rescue, and fallback."""
        lg = np.full((7, 120, 80), -6.0, dtype=np.float32)
        lg[5:] = 0.0
        for y in range(100, 19, -1):
            lg[0, y, 22:25] = 4.0; lg[4, y, 22:25] = 4.0; lg[6, y, 22:25] = -1.0
        for t in range(1, 31):
            yy, xx = 20 + int(round(t * 1.4)), 23 + t
            lg[0, yy - 1 : yy + 2, xx - 1 : xx + 2] = 4.0; lg[4, yy, xx] = 4.0; lg[5, yy, xx] = 0.6; lg[6, yy, xx] = 0.8
        lg[1, 99:102, 22:25] = 5.0; lg[3, 61:64, 52:55] = 5.0
        dec = decode_stem_field_logits(
            lg, {"oh": 1200.0, "ow": 800.0, "nw": 80.0, "nh": 120.0, "pad_x": 0.0, "pad_y": 0.0, "in_w": 80.0, "in_h": 120.0},
            pixels_per_mm=2.0, is_calibrated_mm=True, trace_stride=1,
        )
        self.assertTrue(len(dec) == 1 and dec[0]["is_bent_stem"] and not dec[0]["is_cut_stem"] and 55.0 < dec[0]["plant_height_cm"] < 80.0)

        v_path = np.array([[150.0, 700.0], [150.0, 140.0], [250.0, 540.0]], dtype=np.float64)
        s_top, d_top = project_point_onto_polyline((248.0, 500.0), v_path)
        self.assertTrue(s_top > 0.85 and d_top < 15.0)
        stems = [
            {"path_xy": v_path, "base_xy": (150.0, 700.0), "apex_xy": (250.0, 540.0), "plant_height_px": 972.3, "plant_height_mm": 486.1, "plant_height_cm": 48.61, "is_bent_stem": True, "is_cut_stem": False},
            {"path_xy": np.array([[480.0, 680.0], [480.0, 420.0]]), "base_xy": (480.0, 680.0), "apex_xy": (480.0, 420.0), "plant_height_px": 260.0, "plant_height_mm": 130.0, "plant_height_cm": 13.0, "is_bent_stem": False, "is_cut_stem": True},
        ]
        by_p = {0: {"petiole_length_px": 100.0, "blade_length_px": 100.0}, 1: {"plant_height_cm": 99.0}, 2: {"plant_height_cm": float("nan")}}
        crowns = {0: (150.0, 700.0), 1: (480.0, 680.0), 2: (720.0, 700.0)}
        repro: dict = {}
        lz = {1: {"leaf_zone": "basal", "dist_from_crown_norm": 0.15, "leaf_zone_confidence": 0.6}, 2: {"leaf_zone": "basal", "dist_from_crown_norm": 0.05, "leaf_zone_confidence": 0.9}}
        poses = [{"leaf_id": 1, "plant_individual_id": 0, "p_base_sheet": (246.0, 500.0), "has_petiole_mask": False}, {"leaf_id": 2, "plant_individual_id": 0, "p_base_sheet": (152.0, 690.0), "has_petiole_mask": True}]
        apply_stem_field_to_ramets_and_zones(stems, by_p, crowns, repro, leaf_zones=lz, pose_inputs=poses, pixels_per_mm=2.0, is_calibrated_mm=True, sheet_hw=(800, 800))
        self.assertAlmostEqual(by_p[0]["plant_height_cm"], 48.61, places=2)
        self.assertTrue(np.isnan(by_p[1]["plant_height_cm"]) and np.isnan(by_p[2]["plant_height_cm"]))
        self.assertTrue(abs(repro["plant_height_cm"] - 48.61) < 1e-3 and lz[1]["leaf_zone"] == "cauline" and lz[1]["dist_from_crown_norm"] > 0.80 and lz[2]["leaf_zone"] == "basal")
        repro_cut: dict = {}
        apply_stem_field_to_ramets_and_zones([stems[1]], {1: {"plant_height_cm": 13.0}}, {1: (480.0, 680.0)}, repro_cut, sheet_hw=(800, 800))
        self.assertTrue(np.isnan(repro_cut["plant_height_cm"]))
        mask = np.zeros((400, 300), dtype=np.uint8); cv2.line(mask, (150, 350), (150, 80), 255, thickness=10)
        mode = resolve_sheet_stem_heights_and_zones(
            np.full((400, 300, 3), 235, dtype=np.uint8), mask, True, [((330, 120, 380, 180), 0.9)], [(60, 125, 100, 175)],
            {0: {}}, {0: (150.0, 350.0)}, {}, pixels_per_mm=2.0, is_calibrated_mm=True,
        )
        self.assertEqual(mode, "geodesic_fallback")


if __name__ == "__main__":
    unittest.main()
