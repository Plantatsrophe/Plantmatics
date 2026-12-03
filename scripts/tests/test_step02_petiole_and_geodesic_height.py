#!/usr/bin/env python3
"""Unit tests for native LM3 petiole/blade reconciliation and UNet++ geodesic plant height."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.step02_geodesic_plant_height import (
    apply_geodesic_heights_to_ramets,
    compute_geodesic_plant_heights_on_sheet,
)
from scripts.vision.step02_lm3_petiole_reconcile import (
    measure_petiole_polygon_arc_px,
    reconcile_lm3_native_petiole_and_blade,
)


class TestStep02PetioleAndGeodesicHeight(unittest.TestCase):
    """Regression suite for LM3 petiole reconciliation and UNet++ geodesic stem heights."""

    def test_slipped_lamina_base_recovered_from_petiole_polygon(self) -> None:
        # Thin 160 px curved Petiole polygon where landmark lamina_base slipped near tip (lp=20 px)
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

    def test_swallowed_petiole_and_border_clipped_stub_guards(self) -> None:
        # 1. No Petiole polygon: Leaf mask span swallowed petiole (span=260 vs lmm_bl=140, pet=90) -> keep lmm_bl
        r_sw = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=None, lm_pet_trace_work=90.0, lm_blade_len_work=140.0,
            pet_poly_px_native=0.0, leaf_mask_span_px_native=260.0,
            det_bbox_work=(10.0, 10.0, 180.0, 300.0), pet_tip_work=(95.0, 260.0), work_scale=1.0,
        )
        self.assertAlmostEqual(r_sw["blade_length_px"], 140.0, delta=0.5)
        self.assertAlmostEqual(r_sw["petiole_length_px"], 90.0, delta=0.5)

        # 2. Basal leaf with no Petiole polygon + short petiole_tip touching YOLO bbox edge -> masked None
        r_clip = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=None, lm_pet_trace_work=12.0, lm_blade_len_work=160.0,
            pet_poly_px_native=0.0, leaf_mask_span_px_native=165.0,
            det_bbox_work=(50.0, 50.0, 200.0, 240.0), pet_tip_work=(52.0, 238.0), work_scale=1.0, is_cauline=False,
        )
        self.assertTrue(r_clip["is_petiole_border_clipped"])
        self.assertIsNone(r_clip["petiole_length_px"])

        # 3. True sessile cauline leaf near edge stays unmasked (cauline=True)
        r_caul = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=None, lm_pet_trace_work=12.0, lm_blade_len_work=160.0,
            pet_poly_px_native=0.0, leaf_mask_span_px_native=165.0,
            det_bbox_work=(50.0, 50.0, 200.0, 240.0), pet_tip_work=(52.0, 238.0), work_scale=1.0, is_cauline=True,
        )
        self.assertFalse(r_caul["is_petiole_border_clipped"])
        self.assertAlmostEqual(r_caul["petiole_length_px"], 12.0, delta=0.5)

    def test_geodesic_height_v_bent_stem_tape_gap_and_multi_plant_isolation(self) -> None:
        # Canvas 600x800 at 2.0 px/mm (20 px/cm):
        # Plant 1 (left): V-folded stem from root (150, 700) up to bend (150, 140) and down to flower (250, 540)
        #                 with a 6px white tape gap across the ascending stem at y=400!
        #                 True arc length = 560 + hypot(100, 400) = 560 + 412.3 = 972.3 px = 48.6 cm!
        #                 Plus a spurious aerial Roots box on the same stem at (145, 220)!
        # Plant 2 (right): Straight short stem from root (480, 680) up to flower (480, 420) = 260 px = 13.0 cm!
        mask = np.zeros((800, 600), dtype=np.uint8)
        cv2.line(mask, (150, 700), (150, 140), 255, thickness=12)
        cv2.line(mask, (150, 140), (250, 540), 255, thickness=12)
        mask[398:404, 140:162] = 0  # 6px paper mounting strap gap (3 mm at 2 px/mm)
        cv2.line(mask, (480, 680), (480, 420), 255, thickness=12)

        roots = [
            ((650, 100, 760, 200), 0.90),  # Plant 1 true root (yxyx)
            ((200, 135, 240, 165), 0.55),  # Plant 1 spurious small aerial root on same stem
            ((640, 450, 720, 510), 0.85),  # Plant 2 true root (yxyx)
        ]
        flowers = [
            (515, 225, 565, 275),  # Plant 1 folded-down corymb (yxyx)
            (395, 455, 445, 505),  # Plant 2 top flower (yxyx)
        ]
        stems = compute_geodesic_plant_heights_on_sheet(
            mask, roots, flowers, pixels_per_mm=2.0, is_calibrated_mm=True, boxes_are_yxyx=True,
        )
        self.assertEqual(len(stems), 2)
        hts = sorted(float(s["plant_height_cm"]) for s in stems)
        # Plant 2 straight ~13.0 cm (within +-2.0 cm due to box snapping)
        self.assertAlmostEqual(hts[0], 13.0, delta=2.2)
        # Plant 1 V-folded ~40-50 cm (true bent arc length, vs 10 cm straight chord!)
        self.assertGreater(hts[1], 37.0)
        self.assertLess(hts[1], 53.0)
        tall = max(stems, key=lambda d: d["plant_height_cm"])
        short = min(stems, key=lambda d: d["plant_height_cm"])
        self.assertTrue(tall["is_bent_stem"])
        self.assertFalse(short["is_bent_stem"])

        by_plant = {0: {"petiole_length_px": 100.0, "blade_length_px": 100.0}, 1: {"petiole_length_px": 60.0, "blade_length_px": 80.0}}
        repro: dict = {}
        apply_geodesic_heights_to_ramets(stems, by_plant, {0: (150.0, 680.0), 1: (480.0, 660.0)}, repro)
        self.assertAlmostEqual(by_plant[0]["plant_height_cm"], tall["plant_height_cm"], places=2)
        self.assertAlmostEqual(by_plant[1]["plant_height_cm"], short["plant_height_cm"], places=2)
        self.assertAlmostEqual(repro["plant_height_cm"], tall["plant_height_cm"], places=2)

    def test_herbarium_voucher_only_gate_blocks_field_photos_and_keeps_historic_sheets(self) -> None:
        from scripts.core.step01_harvester_media import extract_high_res_image_url
        from scripts.core.step01_herbarium_sheet_gate import (
            evaluate_herbarium_sheet_gate,
            is_non_voucher_occurrence_record,
        )

        # 1. Record-level basisOfRecord / portal filter
        self.assertTrue(is_non_voucher_occurrence_record({"basisOfRecord": "HUMAN_OBSERVATION"}))
        self.assertTrue(is_non_voucher_occurrence_record({"basisOfRecord": "PRESERVED_SPECIMEN", "institutionCode": "iNaturalist"}))
        self.assertFalse(is_non_voucher_occurrence_record({"basisOfRecord": "PRESERVED_SPECIMEN", "institutionCode": "NCU"}))

        # 2. Multi-media URL prioritization picks herbarium scan over attached field photo
        media = [
            {"type": "StillImage", "identifier": "https://static.inaturalist.org/photos/12345/original.jpg", "title": "Living plant in situ"},
            {"type": "StillImage", "identifier": "https://midwestherbaria.org/imglib/IND/IND-0157722_lg.jpg", "title": "Herbarium specimen sheet"},
        ]
        chosen = extract_high_res_image_url(media)
        self.assertIn("midwestherbaria.org", str(chosen))

        # 3. Visual + archival gate: rejects living green field photo, keeps aged yellowed & modern white sheets
        rng = np.random.default_rng(11)
        field_bgr = np.zeros((300, 300, 3), dtype=np.uint8)
        field_bgr[:, :, 0] = rng.integers(15, 55, size=(300, 300))
        field_bgr[:, :, 1] = rng.integers(110, 185, size=(300, 300))
        field_bgr[:, :, 2] = rng.integers(25, 75, size=(300, 300))
        ok_f, r_f, _ = evaluate_herbarium_sheet_gate(field_bgr)
        self.assertFalse(ok_f)
        self.assertIn("NON_HERBARIUM", r_f)

        # Aged 1890s yellowed herbarium sheet (warm tan paper + ruler/barcode) MUST pass
        aged_bgr = np.full((300, 220, 3), (155, 195, 212), dtype=np.uint8)
        cv2.line(aged_bgr, (110, 40), (110, 250), (45, 72, 95), 8)
        ok_a, _, _ = evaluate_herbarium_sheet_gate(aged_bgr)
        self.assertTrue(ok_a)
        ok_a2, _, _ = evaluate_herbarium_sheet_gate(
            aged_bgr, archival_boxes=[((10, 180, 290, 215), "Ruler", 0.92), ((20, 20, 45, 90), "Barcode", 0.95)], sheet_hw=(300, 220),
        )
        self.assertTrue(ok_a2)

        # Unpressed fresh plant on bare white table (0 archival detections + vivid green on real >=800px canvas)
        table_bgr = np.full((900, 900, 3), (235, 238, 240), dtype=np.uint8)
        table_bgr[200:650, 320:580] = (35, 155, 50)
        ok_t, r_t, _ = evaluate_herbarium_sheet_gate(table_bgr, archival_boxes=[], sheet_hw=(900, 900))
        self.assertFalse(ok_t)
        self.assertIn("UNPRESSED", r_t)


if __name__ == "__main__":
    unittest.main()
