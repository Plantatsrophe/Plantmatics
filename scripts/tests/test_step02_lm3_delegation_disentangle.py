#!/usr/bin/env python3
"""
Step 02 native LeafMachine3 spy-wrap delegation, multi-part dissected polygon
parceling, anatomical `leaf_zone` routing, and bilateral symmetry QC persistence tests.
"""

from __future__ import annotations

import importlib
import inspect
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

from scripts.tests._lm3_native_test_helpers import make_mock_machine3_executor


class TestStep02Lm3DelegationAndDisentanglement(unittest.TestCase):
    """Tests for native LM3 delegation, multi-pinna polygon parceling, and bilateral symmetry QC."""

    def test_native_lm3_delegation_multipart_pinnae_and_anatomical_leaf_zone(self) -> None:
        from scripts.vision import leaf_geometry_utils as lgu
        from scripts.vision import lm3_compat as lmc
        from scripts.vision import organ_crown_metrics as ocm
        import leafmachine3.core.ect_compute as lm3_ect
        import leafmachine3.core.morphometrics as lm3_morph

        raw_kps_1based = {
            "lamina_tip": (100.0, 20.0, 0.99),
            "lamina_base": (100.0, 180.0, 0.99),
            **{f"midvein_{i}": (100.0, 20.0 + float(i * 10), 0.95) for i in range(1, 16)},
            **{f"petiole_{j}": (100.0, 180.0 + float(j * 8), 0.94) for j in range(1, 7)},
            "width_1": (65.0, 100.0, 0.92),
            "width_2": (135.0, 100.0, 0.92),
        }
        norm_kps = lmc.normalize_lm3_keypoints_dict(raw_kps_1based)
        mv_0based = [norm_kps[f"midvein_{i}"][:2] for i in range(15)]
        self.assertEqual(len(set(mv_0based)), 15)
        pet_0based = [norm_kps[f"petiole_{j}"][:2] for j in range(5)]
        self.assertEqual(len(set(pet_0based)), 5)
        self.assertEqual(norm_kps["petiole_tip"][:2], (100.0, 228.0))

        leaf_mask = np.zeros((240, 200), dtype=np.uint8)
        cv2.ellipse(leaf_mask, (100, 100), (35, 75), 0, 0, 360, 255, -1)
        with patch.object(lm3_ect, "compute_ect", wraps=lm3_ect.compute_ect) as spy_ect:
            ect_mat = lmc.compute_leaf_ect_descriptor(leaf_mask, num_dirs=32, num_thresh=32)
            self.assertTrue(spy_ect.called)
        self.assertEqual(ect_mat.shape, (32, 32))

        with patch.object(lgu, "polygon_morphology", wraps=lm3_morph.polygon_morphology) as spy_pmorph:
            desc_v = lgu.compute_lm3_shape_metrics(leaf_mask)
            self.assertTrue(spy_pmorph.called)
        self.assertGreater(desc_v["solidity"], 0.85)

        # Multi-part dissected leaf (`num_parts = 2`) retains both unbridged pinna islands and separate petiole
        focal_dissected = np.zeros((300, 240), dtype=np.uint8)
        cv2.ellipse(focal_dissected, (120, 75), (42, 42), 0, 0, 360, 255, -1)
        cv2.ellipse(focal_dissected, (68, 220), (24, 16), 0, 0, 360, 255, -1)
        rachis_petiole = np.zeros((300, 240), dtype=np.uint8)
        cv2.rectangle(rachis_petiole, (114, 125), (126, 265), 255, -1)

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            img_p = tmp_p / "DIS_1.png"
            cv2.imwrite(str(img_p), np.full((600, 500, 3), 235, dtype=np.uint8))
            v_csv = tmp_p / "v.csv"
            pd.DataFrame([{"catalogNumber": "DIS_1", "image_path": str(img_p)}]).to_csv(v_csv, index=False)
            pipe = step02.SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tmp_p / "out", device="cpu")

            def _dis_builder(_inp: Path, stem_map: dict):
                st = next(iter(stem_map.keys()))
                return [{
                    "image_stem": st, "orig_h": 600, "orig_w": 500, "work_scale": 1.0,
                    "leaves": [{
                        "crop_bbox_sheet": (100, 100, 400, 340),
                        "lamina_mask": focal_dissected, "oriented_mask": focal_dissected,
                        "petiole_mask": rachis_petiole, "num_parts": 2, "solidity": 0.62,
                    }],
                }]

            with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_dis_builder)):
                recs_dis, fail_dis = pipe.process_voucher("DIS_1", img_p)
            self.assertIsNone(fail_dis)
            self.assertEqual(int(recs_dis[0]["n_lamina_components"]), 2)
            self.assertIn("MULTI_COMPONENT_PINNAE", recs_dis[0]["qc_flag_reason"])
            saved_dis = cv2.imread(str(recs_dis[0]["mask_path"]), cv2.IMREAD_GRAYSCALE)
            self.assertEqual(int(saved_dis[150, 90]), 0, "Gap between terminal lobe and basal pinna must stay unbridged.")

        classify_fn = getattr(ocm, "classify_leaf_zone_anatomical")
        plant_leaves = [
            {
                "leaf_id": 1, "plant_individual_id": 0, "bbox": (1550, 340, 1850, 520),
                "p_base": (480.0, 1790.0), "p_apex": (360.0, 1580.0), "area_px": 28500.0, "area_mm2": 420.0,
                "petiole_length_px": 140.0, "blade_length_px": 240.0, "petiole_to_blade_ratio": 0.58,
                "has_petiole_mask": True, "cy_rel_plant_bbox": 0.88, "cy_rel_sheet": 0.78,
            },
            {
                "leaf_id": 2, "plant_individual_id": 0, "bbox": (1580, 520, 1880, 700),
                "p_base": (525.0, 1805.0), "p_apex": (660.0, 1600.0), "area_px": 26400.0, "area_mm2": 390.0,
                "petiole_length_px": 125.0, "blade_length_px": 230.0, "petiole_to_blade_ratio": 0.54,
                "has_petiole_mask": True, "cy_rel_plant_bbox": 0.90, "cy_rel_sheet": 0.80,
            },
            {
                "leaf_id": 3, "plant_individual_id": 0, "bbox": (520, 460, 680, 545),
                "p_base": (500.0, 665.0), "p_apex": (485.0, 530.0), "area_px": 5400.0, "area_mm2": 80.0,
                "petiole_length_px": 4.0, "blade_length_px": 135.0, "petiole_to_blade_ratio": 0.03,
                "has_petiole_mask": False, "cy_rel_plant_bbox": 0.22, "cy_rel_sheet": 0.25,
            },
        ]
        sig_params = inspect.signature(classify_fn).parameters
        call_kwargs = {k: v for k, v in (("p_crown", (500.0, 1820.0)), ("p_corymb", (500.0, 300.0)), ("plant_bbox", (280, 320, 1900, 720)), ("sheet_shape", (2400, 1800))) if k in sig_params}
        by_lid = classify_fn(plant_leaves, **call_kwargs)
        self.assertEqual(by_lid[1]["leaf_zone"], "basal")
        self.assertEqual(by_lid[2]["leaf_zone"], "basal")
        self.assertEqual(by_lid[3]["leaf_zone"], "cauline")

    def test_bilateral_symmetry_veto_persists_with_efa_qc_false(self) -> None:
        """Verify asymmetric leaf/stem clumps failing native LM3 `bilateral_symmetry` (`dice < 0.70`, `gates_pass = 0`) persist with `efa_qc_pass = False`."""
        merged_blob = np.zeros((280, 220), dtype=np.uint8)
        pts_merged = np.array([[70, 240], [66, 180], [64, 115], [70, 50], [98, 72], [158, 88], [166, 150], [132, 205], [82, 238]], dtype=np.int32)
        cv2.fillPoly(merged_blob, [pts_merged], 255)

        with tempfile.TemporaryDirectory() as tmp_v:
            tmp_vp = Path(tmp_v)
            img_p = tmp_vp / "1202203.png"
            cv2.imwrite(str(img_p), np.full((600, 500, 3), 230, dtype=np.uint8))
            v_csv = tmp_vp / "v.csv"
            pd.DataFrame([{"catalogNumber": "1202203", "image_path": str(img_p), "scientificName": "Packera aurea"}]).to_csv(v_csv, index=False)
            pipe_def = step02.SegmentAndExtractPipeline(
                vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tmp_vp / "out", device="cpu", db_path=tmp_vp / "test.sqlite",
            )

            def _asym_builder(_inp: Path, stem_map: dict):
                st = next(iter(stem_map.keys()))
                return [{
                    "image_stem": st, "orig_h": 600, "orig_w": 500, "work_scale": 1.0,
                    "leaves": [{
                        "crop_bbox_sheet": (100, 100, 380, 320), "lamina_mask": merged_blob, "oriented_mask": merged_blob,
                        "bilateral_dice": 0.54, "si_a": 0.41, "gates_pass": False, "solidity": 0.84,
                    }],
                }]

            with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_asym_builder)):
                recs_def, fail_def = pipe_def.process_voucher("1202203", img_p)

            self.assertEqual(len(recs_def), 1)
            self.assertIsNone(fail_def)
            self.assertFalse(bool(recs_def[0]["lm3_gates_pass"]))
            self.assertFalse(bool(recs_def[0]["efa_qc_pass"]))
            self.assertLess(float(recs_def[0]["bilateral_dice"]), 0.70)

    def test_rosette_crown_petiole_scape_and_shape_edge_cases(self) -> None:
        """Verify rosette crown ray intersection, straight/bent scape metrics, cauline zero petiole, and oriented extent."""
        from scripts.vision.leaf_geometry_utils import (
            approximate_petiole_and_scape_metrics, compute_lm3_shape_metrics, estimate_rosette_crown_point,
        )

        basal_leaves = [
            {"leaf_id": 1, "plant_individual_id": 0, "p_apex": (120.0, 190.0), "p_base": (160.0, 270.0)},
            {"leaf_id": 2, "plant_individual_id": 0, "p_apex": (200.0, 170.0), "p_base": (200.0, 260.0)},
            {"leaf_id": 3, "plant_individual_id": 0, "p_apex": (280.0, 190.0), "p_base": (240.0, 270.0)},
        ]
        crown_pt = estimate_rosette_crown_point(basal_leaves)
        self.assertAlmostEqual(crown_pt[0], 200.0, delta=1.5)
        self.assertAlmostEqual(crown_pt[1], 350.0, delta=1.5)

        crown_anc = estimate_rosette_crown_point([basal_leaves[1]], root_boxes=[((340, 190, 380, 210), 0.92, 9)])
        self.assertGreater(crown_anc[1], 310.0)

        leaves = [
            {"leaf_id": 1, "plant_individual_id": 0, "p_base": (200.0, 740.0), "p_apex": (200.0, 620.0), "geodesic_petiole_skeleton_px": 35.0},
            {"leaf_id": 2, "plant_individual_id": 0, "p_base": (200.0, 760.0), "p_apex": (200.0, 660.0), "geodesic_petiole_skeleton_px": 90.0},
        ]
        res_st = approximate_petiole_and_scape_metrics(basal_leaves=leaves, p_crown=(200.0, 800.0), px_per_cm=100.0, p_corymb=(200.0, 200.0))
        self.assertAlmostEqual(res_st["leaf_metrics"][0]["petiole_length_px"], 35.0, places=3)
        self.assertAlmostEqual(res_st["petiole_to_blade_ratio"], 0.75 * 0.90 + 0.25 * (35.0 / 120.0), places=3)
        self.assertFalse(res_st["is_bent_stem"])
        self.assertAlmostEqual(res_st["plant_height_cm"], 6.0, places=3)

        res_bent = approximate_petiole_and_scape_metrics(
            basal_leaves=leaves, p_crown=(200.0, 800.0), px_per_cm=100.0, p_corymb=(500.0, 500.0), upper_cauline_detections=[(200.0, 100.0)],
        )
        self.assertTrue(res_bent["is_bent_stem"])
        self.assertAlmostEqual(res_bent["plant_height_cm"], 12.0, places=2)

        res_fb = approximate_petiole_and_scape_metrics(
            basal_leaves=[{"leaf_id": 1, "plant_individual_id": 0, "p_base": (200.0, 740.0), "p_apex": (200.0, 620.0), "geodesic_petiole_skeleton_px": None}],
            p_crown=(200.0, 800.0), px_per_cm=100.0, p_corymb=(200.0, 200.0), root_boxes=[],
        )
        self.assertTrue(np.isnan(res_fb["leaf_metrics"][0]["petiole_length_px"]) and np.isnan(res_fb["plant_height_cm"]))

        mask_rot = np.zeros((400, 400), dtype=np.uint8)
        cv2.ellipse(mask_rot, (200, 200), (36, 130), 45, 0, 360, 255, -1)
        bx, by, bw, bh = cv2.boundingRect(mask_rot)
        self.assertGreaterEqual(compute_lm3_shape_metrics(mask_rot, bbox=(by, bx, by + bh, bx + bw))["extent"], 0.72)
        self.assertLess(compute_lm3_shape_metrics(mask_rot, bbox=(0, 0, 400, 400))["extent"], 0.35)


if __name__ == "__main__":
    unittest.main()
