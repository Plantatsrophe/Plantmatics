#!/usr/bin/env python3
"""
Step 02 working-frame coordinate unscaling, 6-point petiole pose skeleton,
tip-up contour rotation, `.h5` `theta_up_index` ECT rolling, native YAML
`include_partial` settings, and CLI compute flag tests.
"""

from __future__ import annotations

import importlib
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import cv2
import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

step02 = importlib.import_module("scripts.pipeline.02_segment_and_extract")


class TestDissectedLeafSegmentationEnhancements(unittest.TestCase):
    """Tests for working-frame unscaling, 6-pt petiole pose, `.h5` ECT rolling, and CLI compute flags."""

    def test_lm3_settings_include_partial_toggle(self) -> None:
        """Verify `write_plantmatics_lm3_settings_yaml` honors default `include_partial=False` and optional `True`."""
        from scripts.vision.step02_lm3_native_runner import write_plantmatics_lm3_settings_yaml

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            inp = tmp_p / "inp"
            inp.mkdir()
            y_def = write_plantmatics_lm3_settings_yaml(tmp_p / "w_def", inp, include_partial=False)
            c_def = yaml.safe_load(y_def.read_text(encoding="utf-8"))
            self.assertFalse(c_def["modules"]["leaf_segmenter"]["include_partial"])
            self.assertEqual(c_def["modules"]["landmark_detector"]["source_classes"], ["Leaf_WHOLE"])

            y_part = write_plantmatics_lm3_settings_yaml(tmp_p / "w_part", inp, include_partial=True)
            c_part = yaml.safe_load(y_part.read_text(encoding="utf-8"))
            self.assertTrue(c_part["modules"]["leaf_segmenter"]["include_partial"])
            self.assertEqual(c_part["modules"]["landmark_detector"]["source_classes"], ["Leaf_WHOLE", "Leaf_PARTIAL"])

    def test_lm3_working_frame_coordinate_unscaling(self) -> None:
        from scripts.vision.lm3_data_loader import compute_lm3_work_scale, unscale_working_bbox_to_sheet

        sheet_h, sheet_w = 5634, 3753
        work_scale = compute_lm3_work_scale(sheet_h, sheet_w, max_working_dim=3200)
        expected_scale = 3200.0 / 5634.0
        self.assertAlmostEqual(work_scale, expected_scale, places=6)
        self.assertAlmostEqual(compute_lm3_work_scale(2400, 1800, max_working_dim=3200), 1.0, places=6)

        sheet_bbox = unscale_working_bbox_to_sheet((1600, 1000, 2400, 1500), work_scale, sheet_shape=(sheet_h, sheet_w))
        ymin, xmin, ymax, xmax = sheet_bbox
        self.assertAlmostEqual(ymin, int(round(1600 / expected_scale)), delta=1)
        self.assertAlmostEqual(xmin, int(round(1000 / expected_scale)), delta=1)
        self.assertAlmostEqual(ymax, int(round(2400 / expected_scale)), delta=1)
        self.assertAlmostEqual(xmax, int(round(1500 / expected_scale)), delta=1)
        self.assertTrue(0 <= ymin and 0 <= xmin and ymax <= sheet_h and xmax <= sheet_w)

    def test_lm3_unetpp_specimen_mask_rachis_bridging_and_6pt_petiole_pose(self) -> None:
        sheet_h, sheet_w = 1000, 800
        sheet_img = np.full((sheet_h, sheet_w, 3), 230, dtype=np.uint8)
        true_crown_xy = (400.0, 820.0)

        leaf_records = []
        for idx, angle_deg in enumerate([-25.0, 0.0, 25.0], start=1):
            rad = np.deg2rad(angle_deg)
            dx, dy = np.sin(rad), -np.cos(rad)
            bx, by = true_crown_xy[0] + 90.0 * dx, true_crown_xy[1] + 90.0 * dy
            tx, ty = true_crown_xy[0] + 220.0 * dx, true_crown_xy[1] + 220.0 * dy

            kp31 = np.zeros((31, 3), dtype=np.float32)
            kp31[0] = [tx, ty, 0.96]
            kp31[1] = [bx, by, 0.96]
            for p_i in range(6):
                frac = (p_i + 1) / 6.0
                kp31[2 + p_i] = [bx + frac * (true_crown_xy[0] - bx), by + frac * (true_crown_xy[1] - by), 0.94]

            m_sheet = np.zeros((sheet_h, sheet_w), dtype=np.uint8)
            cx_i, cy_i = int(round((bx + tx) * 0.5)), int(round((by + ty) * 0.5))
            cv2.circle(m_sheet, (cx_i, cy_i), 35, 255, -1)

            leaf_records.append({
                "catalogNumber": "NCU_POSE31", "plant_individual_id": 0, "leaf_id": idx,
                "bbox": (cy_i - 40, cx_i - 40, cy_i + 40, cx_i + 40), "mask": m_sheet,
                "p_base": (int(round(bx)), int(round(by))), "p_apex": (int(round(tx)), int(round(ty))),
                "keypoints_31": kp31, "pixels_per_mm": 10.0, "is_calibrated_mm": True,
            })

        crown_pt = step02.estimate_rosette_crown_point(leaf_records, sheet_shape=(sheet_h, sheet_w))
        self.assertIsNotNone(crown_pt)
        self.assertLessEqual(float(np.hypot(crown_pt[0] - true_crown_xy[0], crown_pt[1] - true_crown_xy[1])), 35.0)

        pet_metrics = step02.approximate_petiole_and_scape_metrics(
            leaf_records=leaf_records, reproductive_boxes=[], sheet_bgr=sheet_img, pixels_per_mm=10.0,
        )
        self.assertGreater(float(pet_metrics["petiole_length_px"]), 50.0)
        self.assertGreater(float(pet_metrics["petiole_length_mm"]), 5.0)

    def test_canonical_tip_up_contour_and_h5_ect_theta_up_rolling(self) -> None:
        from scripts.vision.leaf_geometry_utils import export_standardized_contour
        from scripts.vision.lm3_compat import compute_leaf_ect_descriptor
        from scripts.vision.lm3_data_loader import crop_leaf_bbox_with_padding
        from scripts.vision.step02_lm3_asset_utils import _extract_ect_npy_from_h5

        oblique_mask = np.zeros((400, 400), dtype=np.uint8)
        cv2.ellipse(oblique_mask, (200, 200), (95, 38), 45.0, 0, 360, 255, -1)
        kp31 = np.zeros((31, 3), dtype=np.float32)
        kp31[0] = [267.0, 267.0, 0.98]
        kp31[1] = [133.0, 133.0, 0.98]
        for i in range(23):
            frac = i / 22.0
            kp31[8 + i] = [133.0 + frac * 134.0, 133.0 + frac * 134.0, 0.95]

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            c_path = export_standardized_contour(
                oblique_mask, catalog_number="TEST_OBLIQUE_135", leaf_id=1, output_dir=tmp_p, num_points=120, keypoints_31=kp31,
            )
            import pandas as pd

            cdf = pd.read_csv(c_path)
            y_min_c, y_max_c = float(cdf["y"].min()), float(cdf["y"].max())
            span_y = max(y_max_c - y_min_c, 1e-6)
            span_x = float(cdf["x"].max() - cdf["x"].min())
            self.assertGreater((float(cdf.loc[0, "y"]) - y_min_c) / span_y, 0.85)
            self.assertLess((float(cdf.loc[60, "y"]) - y_min_c) / span_y, 0.15)
            self.assertGreater(span_y, 1.8 * span_x)

            ect_file = tmp_p / "TEST_OBLIQUE_135_leaf1_ect.npy"
            ect_arr = compute_leaf_ect_descriptor(oblique_mask, output_path=ect_file, num_dirs=32, num_thresh=32)
            self.assertEqual(ect_arr.shape, (32, 32))
            self.assertEqual(ect_arr.dtype, np.float32)

            # Verify .h5 ECT extraction rolls column theta_up_index to column 0 and resizes to (32, 360)
            try:
                import h5py

                h5_p = tmp_p / "test_ect.h5"
                raw_360 = np.zeros((360, 360), dtype=np.float32)
                raw_360[:, 270] = 9.0
                with h5py.File(str(h5_p), "w") as hf:
                    g = hf.create_group("ect_data")
                    g.create_dataset("matrix", data=raw_360)
                    g.attrs["theta_up_index"] = 270
                npy_out = tmp_p / "rolled_ect.npy"
                _extract_ect_npy_from_h5(str(h5_p), oblique_mask, npy_out, num_thresh=32, num_dirs=360)
                rolled = np.load(str(npy_out))
                self.assertEqual(rolled.shape, (32, 360))
                self.assertAlmostEqual(float(rolled[16, 0]), 9.0, places=3)
            except ImportError:
                pass

        sheet_img = np.full((1000, 800, 3), 235, dtype=np.uint8)
        crop_tight, box_tight = crop_leaf_bbox_with_padding(sheet_img, (200, 150, 500, 450))
        self.assertEqual(box_tight, (200, 150, 500, 450))
        self.assertEqual(crop_tight.shape[:2], (300, 300))

    def test_step02_cli_compute_flags(self) -> None:
        import main as main_cli

        with patch(
            "sys.argv",
            [
                "02_segment_and_extract.py", "--workers", "32", "--batch-size", "16",
                "--wave-size", "24", "--prefetch-workers", "16", "--prep-workers", "24", "--post-workers", "32",
            ],
        ):
            parsed_s2 = step02.parse_args()
            self.assertEqual(parsed_s2.threads, 32)
            self.assertEqual(parsed_s2.gpu_batch_size, 16)
            self.assertEqual(parsed_s2.wave_size, 24)
            self.assertEqual(parsed_s2.prefetch_workers, 16)
            self.assertEqual(parsed_s2.prep_workers, 24)
            self.assertEqual(parsed_s2.post_workers, 32)

        main_parser = main_cli.build_parser()
        parsed_main = main_parser.parse_args(
            ["segment", "--workers", "64", "--gpu-batch-size", "16", "--wave-size", "32", "--prefetch-workers", "24", "--prep-workers", "32", "--post-workers", "48"]
        )
        self.assertEqual(parsed_main.threads, 64)
        self.assertEqual(parsed_main.gpu_batch_size, 16)


if __name__ == "__main__":
    unittest.main()
