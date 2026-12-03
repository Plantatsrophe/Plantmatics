#!/usr/bin/env python3
"""Step 02 organ-pole ray tracing, upright mask persistence, reniform L/W, and 32x360 ECT tests."""

from __future__ import annotations

import importlib
import json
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

step02 = importlib.import_module("scripts.pipeline.02_segment_and_extract")
SegmentAndExtractPipeline = step02.SegmentAndExtractPipeline
compute_lm3_shape_metrics = step02.compute_lm3_shape_metrics

from scripts.tests._lm3_native_test_helpers import make_mock_machine3_executor


class TestStep02PolesAndUprightMasks(unittest.TestCase):
    """Tests for 4-case organ-pole vascular ray tracing and upright mask/ECT persistence."""

    def test_four_organ_pole_cases_and_vascular_ray_tracing(self) -> None:
        from scripts.vision.organ_crown_metrics import classify_leaf_zone_anatomical

        inverted_leaves = [
            {"leaf_id": 2, "plant_individual_id": 0, "p_base_sheet": (723.0, 349.0), "p_apex_sheet": (640.0, 480.0), "p_petiole_tip": (760.0, 245.0), "blade_length_px": 155.0, "has_petiole_mask": True},
            {"leaf_id": 4, "plant_individual_id": 0, "p_base_sheet": (1085.0, 1061.0), "p_apex_sheet": (1165.0, 1185.0), "blade_length_px": 148.0, "has_petiole_mask": False, "petiole_to_blade_ratio": 0.02},
        ]
        res_case1 = classify_leaf_zone_anatomical(
            inverted_leaves, crowns_by_pid={0: (781.0, 206.0)}, rosette_centroids_by_pid={0: (980.0, 920.0)},
            root_boxes=[((160, 740, 235, 820), 0.88, 7)], capitula_detections=[(1520, 1280, 1620, 1360)],
        )
        self.assertEqual(res_case1[2]["leaf_zone"], "basal")
        self.assertEqual(res_case1[4]["leaf_zone"], "cauline")

        tuft_leaves = [
            {"leaf_id": 1, "plant_individual_id": 0, "p_base_sheet": (855.0, 1910.0), "p_apex_sheet": (845.0, 1730.0), "p_petiole_tip": (860.0, 1995.0), "ray_dir": (0.04, 0.999), "blade_length_px": 180.0, "has_petiole_mask": True},
            {"leaf_id": 2, "plant_individual_id": 0, "p_base_sheet": (820.0, 1580.0), "p_apex_sheet": (790.0, 1370.0), "p_petiole_tip": (832.0, 1665.0), "ray_dir": (0.09, 0.996), "blade_length_px": 210.0, "has_petiole_mask": True},
            {"leaf_id": 3, "plant_individual_id": 0, "p_base_sheet": (910.0, 1595.0), "p_apex_sheet": (945.0, 1390.0), "p_petiole_tip": (895.0, 1680.0), "ray_dir": (-0.09, 0.996), "blade_length_px": 205.0, "has_petiole_mask": True},
        ]
        res_case2 = classify_leaf_zone_anatomical(tuft_leaves, crowns_by_pid={0: (863.0, 2027.0)}, root_boxes=[((1980, 810, 2080, 915), 0.91, 7)], capitula_detections=[])
        self.assertEqual([res_case2[k]["leaf_zone"] for k in (1, 2, 3)], ["basal", "basal", "basal"])

        clipped_top_leaves = [
            {"leaf_id": 10, "plant_individual_id": 0, "p_base_sheet": (600.0, 1150.0), "p_apex_sheet": (510.0, 1060.0), "blade_length_px": 125.0, "has_petiole_mask": False, "petiole_to_blade_ratio": 0.0},
            {"leaf_id": 11, "plant_individual_id": 0, "p_base_sheet": (605.0, 780.0), "p_apex_sheet": (700.0, 690.0), "blade_length_px": 115.0, "has_petiole_mask": False, "petiole_to_blade_ratio": 0.0},
        ]
        res_case3 = classify_leaf_zone_anatomical(clipped_top_leaves, root_boxes=[], capitula_detections=[(380, 560, 460, 650)])
        self.assertEqual([res_case3[k]["leaf_zone"] for k in (10, 11)], ["cauline", "cauline"])

        multi_plant_leaves = [
            {"leaf_id": 1, "plant_individual_id": 0, "p_base_sheet": (1340.0, 1820.0), "p_apex_sheet": (1240.0, 1690.0), "p_petiole_tip": (1365.0, 1870.0), "blade_length_px": 165.0, "has_petiole_mask": True},
            {"leaf_id": 2, "plant_individual_id": 0, "p_base_sheet": (1360.0, 920.0), "p_apex_sheet": (1450.0, 810.0), "blade_length_px": 140.0, "has_petiole_mask": False, "petiole_to_blade_ratio": 0.02},
            {"leaf_id": 3, "plant_individual_id": 1, "p_base_sheet": (380.0, 740.0), "p_apex_sheet": (220.0, 780.0), "p_petiole_tip": (435.0, 728.0), "blade_length_px": 165.0, "has_petiole_mask": True},
            {"leaf_id": 4, "plant_individual_id": 1, "p_base_sheet": (500.0, 755.0), "p_apex_sheet": (650.0, 810.0), "p_petiole_tip": (448.0, 730.0), "blade_length_px": 160.0, "has_petiole_mask": True},
            {"leaf_id": 5, "plant_individual_id": 1, "p_base_sheet": (442.0, 650.0), "p_apex_sheet": (440.0, 480.0), "p_petiole_tip": (442.0, 720.0), "blade_length_px": 170.0, "has_petiole_mask": True},
        ]
        res_case4 = classify_leaf_zone_anatomical(
            multi_plant_leaves, crowns_by_pid={0: (1370.0, 1890.0), 1: (442.0, 725.0)},
            root_boxes=[((1870, 1330, 1960, 1420), 0.90, 7)], capitula_detections=[(380, 1310, 470, 1410)],
        )
        self.assertEqual([res_case4[k]["leaf_zone"] for k in (1, 2, 3, 4, 5)], ["basal", "cauline", "basal", "basal", "basal"])

    def test_step02_upright_mask_persistence_reniform_lw_and_32x360_ect(self) -> None:
        from scripts.core.db import get_db_connection, record_voucher_segmentation_transaction
        from scripts.vision.leaf_geometry_utils import export_standardized_contour
        from scripts.vision.lm3_compat import compute_leaf_ect_descriptor
        from scripts.vision.lm3_data_loader import load_ruler_calibrations

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_p = Path(tmpdir)
            vouchers_csv = tmp_p / "vouchers.csv"
            img_obl, img_ren = tmp_p / "NCU_OBLIQUE.png", tmp_p / "NCU_RENIFORM.png"
            for ip in (img_obl, img_ren):
                cv2.imwrite(str(ip), np.full((1200, 1000, 3), 235, dtype=np.uint8))

            pd.DataFrame([
                {"catalogNumber": "NCU_OBLIQUE", "scientificName": "Packera anonyma", "image_path": str(img_obl)},
                {"catalogNumber": "NCU_RENIFORM", "scientificName": "Packera aurea", "image_path": str(img_ren)},
            ]).to_csv(vouchers_csv, index=False)

            ruler_dir = tmp_p / "lm3_proj" / "Data" / "Ruler"
            ruler_dir.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"filename": "NCU_OBLIQUE__R__10-10-100-500", "ruler_success": True, "conversion_mean": 100.0, "ruler_class_confidence": 95.0, "conversion_determination": "measured_from_ruler"},
                {"filename": "NCU_RENIFORM__R__10-10-100-500", "ruler_success": True, "conversion_mean": 105.0, "ruler_class_confidence": 88.0, "conversion_determination": "predicted_from_megapixels"},
            ]).to_csv(ruler_dir / "ruler_summary.csv", index=False)

            calibs = load_ruler_calibrations(tmp_p / "lm3_proj", min_confidence=0.50)
            self.assertEqual(calibs.sources["NCU_OBLIQUE"], "measured_from_ruler")
            self.assertEqual(calibs.sources["NCU_RENIFORM"], "predicted_from_megapixels")

            pipe = SegmentAndExtractPipeline(
                vouchers_csv=vouchers_csv, model_weights=Path("models/dummy.pth"),
                output_dir=tmp_p / "out_data", lm3_project_dir=tmp_p / "lm3_proj", device="cpu", force=True,
            )
            try:
                obl_raw = np.zeros((420, 420), dtype=np.uint8)
                cv2.ellipse(obl_raw, (210, 210), (110, 42), 45.0, 0, 360, 255, -1)
                obl_up = np.zeros((240, 100), dtype=np.uint8)
                cv2.ellipse(obl_up, (50, 120), (38, 105), 0.0, 0, 360, 255, -1)

                def _obl_builder(_inp: Path, stem_map: dict):
                    st = next(iter(stem_map.keys()))
                    return [{
                        "image_stem": st, "orig_h": 1200, "orig_w": 1000, "work_scale": 1.0,
                        "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler",
                        "leaves": [{
                            "crop_bbox_sheet": (200, 200, 620, 620), "lamina_mask": obl_raw, "oriented_mask": obl_up,
                            "angle_cw": -135.0, "write_h5_ect": True,
                        }],
                    }]

                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_obl_builder)):
                    recs_obl, fail_obl = pipe.process_voucher("NCU_OBLIQUE", img_obl)

                self.assertIsNone(fail_obl)
                r_obl = recs_obl[0]
                self.assertTrue(bool(r_obl["is_calibrated_mm"]) and bool(r_obl["mask_is_upright"]))
                self.assertEqual(r_obl["scale_source"], "ruler_calibrated")
                saved_obl_mask = cv2.imread(str(r_obl["mask_path"]), cv2.IMREAD_GRAYSCALE)
                ys_o, xs_o = np.where(saved_obl_mask > 0)
                self.assertGreater(float(ys_o.max() - ys_o.min()), 1.8 * float(xs_o.max() - xs_o.min()))
                self.assertEqual(np.load(str(r_obl["ect_path"])).shape, (32, 360))

                ren_crop = np.zeros((200, 240), dtype=np.uint8)
                cv2.ellipse(ren_crop, (120, 100), (95, 62), 0.0, 0, 360, 255, -1)
                cv2.ellipse(ren_crop, (120, 160), (34, 24), 0.0, 0, 360, 0, -1)

                def _ren_builder(_inp: Path, stem_map: dict):
                    st = next(iter(stem_map.keys()))
                    return [{
                        "image_stem": st, "orig_h": 1200, "orig_w": 1000, "work_scale": 1.0,
                        "cf_px_per_cm_predicted_by_mp": 105.0, "cf_source": "predicted_from_megapixels",
                        "leaves": [{
                            "crop_bbox_sheet": (300, 300, 500, 540), "lamina_mask": ren_crop, "oriented_mask": ren_crop,
                            "landmark_meas": {"blade_length_px": 124.0, "blade_width_px": 190.0},
                        }],
                    }]

                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_ren_builder)):
                    recs_ren, fail_ren = pipe.process_voucher("NCU_RENIFORM", img_ren)

                self.assertIsNone(fail_ren)
                r_ren = recs_ren[0]
                self.assertLess(float(r_ren["aspect_ratio"]), 0.80)
                self.assertFalse(bool(r_ren["is_calibrated_mm"]))
                self.assertEqual(r_ren["scale_source"], "mp_estimated")
                self.assertTrue(pd.isna(r_ren["area_mm2"]))

                db_file = tmp_p / "test_step02_prov.sqlite"
                conn = get_db_connection(db_file, init_schema=True)
                try:
                    record_voucher_segmentation_transaction(conn, "NCU_RENIFORM", recs_ren, image_path=str(img_ren), output_dir=pipe.output_dir)
                    v_cal = conn.execute("SELECT is_calibrated_mm FROM vouchers WHERE catalogNumber = 'NCU_RENIFORM';").fetchone()[0]
                    el_cal, el_ss = conn.execute("SELECT is_calibrated_mm, scale_source FROM extracted_leaves WHERE catalogNumber = 'NCU_RENIFORM';").fetchone()
                    self.assertEqual((int(v_cal), int(el_cal), str(el_ss)), (0, 0, "mp_estimated"))
                finally:
                    conn.close()

                th = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
                pre_oriented_xy = np.column_stack([200.0 - 35.0 * np.sin(th), 200.0 + 95.0 * np.cos(th)])
                c_pre = export_standardized_contour(
                    None, catalog_number="PRE_ORI", leaf_id=1, output_dir=tmp_p / "pre_ori_out",
                    momocs_outline_xy=pre_oriented_xy, keypoints_31={"lamina_base": (120.0, 120.0, 0.95), "lamina_tip": (280.0, 280.0, 0.95)},
                )
                df_pre = pd.read_csv(c_pre)
                self.assertGreater(float(df_pre["y"].max() - df_pre["y"].min()), 2.2 * float(df_pre["x"].max() - df_pre["x"].min()))

                pinna_crop_shape = (320, 240)
                p_inst_u8 = np.zeros(pinna_crop_shape, dtype=np.uint8)
                cv2.ellipse(p_inst_u8, (120, 80), (42, 48), 0, 0, 360, 255, -1)
                cv2.ellipse(p_inst_u8, (82, 168), (24, 14), 0, 0, 360, 255, -1)
                cv2.ellipse(p_inst_u8, (158, 168), (24, 14), 0, 0, 360, 255, -1)
                term_only_u8 = np.zeros(pinna_crop_shape, dtype=np.uint8)
                term_only_u8[:135, :] = p_inst_u8[:135, :]
                ect_term_only = compute_leaf_ect_descriptor(term_only_u8, num_dirs=360, num_thresh=32, already_oriented=True)
                ect_multi_pinna = compute_leaf_ect_descriptor(p_inst_u8, num_dirs=360, num_thresh=32, already_oriented=True)
                self.assertGreater(float(np.max(ect_multi_pinna)), float(np.max(ect_term_only)))
                self.assertLess(compute_lm3_shape_metrics(p_inst_u8, angle_cw=0.0)["solidity"], 0.82)
            finally:
                pipe.shutdown()

    def test_petiole_reconciliation_and_geodesic_plant_height(self) -> None:
        """Verify LM3 petiole polygon recovery, swallowed/clipped guards, and V-folded geodesic scape height."""
        from scripts.vision.step02_geodesic_plant_height import apply_geodesic_heights_to_ramets, compute_geodesic_plant_heights_on_sheet
        from scripts.vision.step02_lm3_petiole_reconcile import measure_petiole_polygon_arc_px, reconcile_lm3_native_petiole_and_blade

        poly_pts = [[50, 100], [56, 100], [58, 180], [90, 250], [84, 254], [50, 182]]
        poly_px = measure_petiole_polygon_arc_px([json.dumps(poly_pts)], work_scale=0.5)
        self.assertGreater(poly_px, 280.0)
        res = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=20.0, lp_touches_leaf=1, lm_pet_trace_work=19.5, lm_blade_len_work=210.0,
            pet_poly_px_native=poly_px, leaf_mask_span_px_native=140.0, work_scale=0.5,
        )
        self.assertTrue(res["slipped_base_recovered"])
        self.assertEqual(res["petiole_source"], "lm3_petiole_poly_reconciled")
        self.assertAlmostEqual(res["petiole_length_px"], poly_px, delta=1.0)
        self.assertAlmostEqual(res["blade_length_px"], 140.0, delta=0.5)

        r_sw = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=None, lm_pet_trace_work=90.0, lm_blade_len_work=140.0,
            pet_poly_px_native=0.0, leaf_mask_span_px_native=260.0,
            det_bbox_work=(10.0, 10.0, 180.0, 300.0), pet_tip_work=(95.0, 260.0), work_scale=1.0,
        )
        self.assertAlmostEqual(r_sw["blade_length_px"], 140.0, delta=0.5)
        r_clip = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=None, lm_pet_trace_work=12.0, lm_blade_len_work=160.0,
            pet_poly_px_native=0.0, leaf_mask_span_px_native=165.0,
            det_bbox_work=(50.0, 50.0, 200.0, 240.0), pet_tip_work=(52.0, 238.0), work_scale=1.0, is_cauline=False,
        )
        self.assertTrue(r_clip["is_petiole_border_clipped"] and r_clip["petiole_length_px"] is None)
        r_caul = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=None, lm_pet_trace_work=12.0, lm_blade_len_work=160.0,
            pet_poly_px_native=0.0, leaf_mask_span_px_native=165.0,
            det_bbox_work=(50.0, 50.0, 200.0, 240.0), pet_tip_work=(52.0, 238.0), work_scale=1.0, is_cauline=True,
        )
        self.assertFalse(r_caul["is_petiole_border_clipped"])

        mask = np.zeros((800, 600), dtype=np.uint8)
        cv2.line(mask, (150, 700), (150, 140), 255, thickness=12)
        cv2.line(mask, (150, 140), (250, 540), 255, thickness=12)
        mask[398:404, 140:162] = 0
        cv2.line(mask, (480, 680), (480, 420), 255, thickness=12)
        roots = [((650, 100, 760, 200), 0.90), ((200, 135, 240, 165), 0.55), ((640, 450, 720, 510), 0.85)]
        flowers = [(515, 225, 565, 275), (395, 455, 445, 505)]
        stems = compute_geodesic_plant_heights_on_sheet(mask, roots, flowers, pixels_per_mm=2.0, is_calibrated_mm=True, boxes_are_yxyx=True)
        self.assertEqual(len(stems), 2)
        hts = sorted(float(s["plant_height_cm"]) for s in stems)
        self.assertAlmostEqual(hts[0], 13.0, delta=2.2)
        self.assertTrue(37.0 < hts[1] < 53.0)
        tall = max(stems, key=lambda d: d["plant_height_cm"])
        short = min(stems, key=lambda d: d["plant_height_cm"])
        self.assertTrue(tall["is_bent_stem"] and not short["is_bent_stem"])
        by_plant = {0: {"petiole_length_px": 100.0, "blade_length_px": 100.0}, 1: {"petiole_length_px": 60.0, "blade_length_px": 80.0}}
        repro: dict = {}
        apply_geodesic_heights_to_ramets(stems, by_plant, {0: (150.0, 680.0), 1: (480.0, 660.0)}, repro)
        self.assertAlmostEqual(by_plant[0]["plant_height_cm"], tall["plant_height_cm"], places=2)
        self.assertAlmostEqual(repro["plant_height_cm"], tall["plant_height_cm"], places=2)


if __name__ == "__main__":
    unittest.main()
