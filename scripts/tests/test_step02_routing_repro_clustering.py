#!/usr/bin/env python3
"""
Unit and integration tests for Step 02 crop reprojection, reproductive routing,
multi-plant clustering, isotropic contour aspect ratio, native LeafMachine3
parceling, ingest quarantine handling, and radial face-on capitulum counting.
"""

from __future__ import annotations

import importlib
import shutil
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
export_standardized_contour = step02.export_standardized_contour

from scripts.tests._lm3_native_test_helpers import make_mock_machine3_executor


class TestRoutingAndManifestSchema(unittest.TestCase):
    """Test suite for native LeafMachine3 parceling, reproductive routing, and manifest schema."""

    def setUp(self) -> None:
        self.temp_dir = Path(tempfile.mkdtemp(prefix="test_routing_"))
        self.vouchers_csv = self.temp_dir / "vouchers.csv"
        self.output_dir = self.temp_dir / "data"
        self.img_path = self.temp_dir / "NCU123.png"
        sheet_img = np.full((1000, 800, 3), 230, dtype=np.uint8)
        sheet_img[60:120, 310:390] = (20, 200, 240)
        sheet_img[120:165, 325:375] = (30, 90, 40)
        cv2.imwrite(str(self.img_path), sheet_img)

        pd.DataFrame([
            {"catalogNumber": "NCU123", "image_path": str(self.img_path), "scientificName": "Packera paupercula"}
        ]).to_csv(self.vouchers_csv, index=False)

        self.pipeline = SegmentAndExtractPipeline(
            vouchers_csv=self.vouchers_csv,
            model_weights=Path("models/dummy.pth"),
            output_dir=self.output_dir,
            device="cpu",
            force=True,
        )

    def tearDown(self) -> None:
        self.pipeline.shutdown()
        if self.temp_dir.exists():
            shutil.rmtree(self.temp_dir, ignore_errors=True)

    def test_crop_reprojection_and_native_lm3_parceling(self) -> None:
        sheet_img = np.full((1000, 800, 3), 220, dtype=np.uint8)
        s1_bbox = (200, 100, 400, 300)
        crop_bgr, crop_box = step02.crop_leaf_bbox_with_padding(sheet_img, s1_bbox, pad_ratio=0.12)
        self.assertEqual(crop_box, (176, 76, 424, 324))
        self.assertEqual(crop_bgr.shape[:2], (248, 248))

        crop_mask = np.zeros((248, 248), dtype=np.uint8)
        cv2.ellipse(crop_mask, (124, 124), (55, 95), 0, 0, 360, 255, -1)
        sheet_mask, _ = step02.reproject_crop_mask_to_sheet(crop_mask, crop_box, (1000, 800))
        self.assertEqual(sheet_mask.shape, (1000, 800))
        np.testing.assert_array_equal(sheet_mask[176:424, 76:324], crop_mask)

        leaf_m = np.zeros((200, 200), dtype=np.uint8)
        cv2.ellipse(leaf_m, (100, 100), (48, 80), 0, 0, 360, 255, -1)

        def _builder(_inp: Path, stem_map: dict):
            st = next(iter(stem_map.keys()))
            return [{
                "image_stem": st, "orig_h": 1000, "orig_w": 800, "work_scale": 1.0,
                "leaves": [
                    {"crop_bbox_sheet": (200, 100, 400, 300), "lamina_mask": leaf_m, "oriented_mask": leaf_m, "detector_class_id": 0},
                    {"crop_bbox_sheet": (550, 400, 750, 600), "lamina_mask": leaf_m, "oriented_mask": leaf_m, "detector_class_id": 1},
                ],
            }]

        prev_seg_partial = getattr(self.pipeline.config.segmentation, "segment_partial_leaves", False)
        object.__setattr__(self.pipeline.config.segmentation, "segment_partial_leaves", True)
        try:
            with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_builder)):
                records, failure = self.pipeline.process_voucher("NCU123", self.img_path)
        finally:
            object.__setattr__(self.pipeline.config.segmentation, "segment_partial_leaves", prev_seg_partial)

        self.assertIsNone(failure)
        self.assertEqual(len(records), 2)
        for rec in records:
            self.assertTrue(bool(rec["lm3_gates_pass"]))
            self.assertTrue(Path(rec["contour_path"]).exists())
            self.assertTrue(Path(rec["mask_path"]).exists())

    def test_reproductive_routing_and_capitula_patch_saving(self) -> None:
        leaf_m = np.zeros((250, 220), dtype=np.uint8)
        cv2.ellipse(leaf_m, (110, 125), (55, 95), 0, 0, 360, 255, -1)
        p_dets = [
            ((50, 300, 170, 400), 0.92, 4, "Flower_ONE"),
            ((60, 450, 170, 550), 0.88, 2, "Seed_Fruit_ONE"),
            ((70, 600, 160, 680), 0.84, 6, "Bud"),
        ]

        def _builder(_inp: Path, stem_map: dict):
            st = next(iter(stem_map.keys()))
            return [{
                "image_stem": st, "orig_h": 1000, "orig_w": 800, "work_scale": 1.0,
                "plant_detections": p_dets,
                "leaves": [{"crop_bbox_sheet": (300, 200, 550, 420), "lamina_mask": leaf_m, "oriented_mask": leaf_m}],
            }]

        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_builder)):
            extracted_df, failed_df = self.pipeline.run()

        self.assertEqual(len(extracted_df), 1)
        self.assertEqual(len(failed_df), 0)
        self.assertEqual(sorted(self.pipeline.capitula_patches_dir.glob("NCU123_cap*.jpg")), [])

        pheno_df = pd.read_csv(self.pipeline.tables_dir / "voucher_phenological_states.csv")
        self.assertEqual(int(pheno_df.iloc[0]["total_capitula"]), 3)
        self.assertIn(pheno_df.iloc[0]["voucher_phenological_state"], {"anthesis", "fruit", "bud"})

        self.pipeline.save_debug_crops = True
        self.pipeline.force = True
        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_builder)):
            self.pipeline.run()
        self.assertEqual(len(sorted(self.pipeline.capitula_patches_dir.glob("NCU123_cap*.jpg"))), 3)

    def test_multi_plant_clustering_and_ingest_quarantine_handling(self) -> None:
        img2 = self.temp_dir / "NCU_MULTI.png"
        cv2.imwrite(str(img2), np.full((2000, 2000, 3), 210, dtype=np.uint8))
        leaf_m = np.zeros((220, 180), dtype=np.uint8)
        cv2.ellipse(leaf_m, (90, 110), (45, 85), 0, 0, 360, 255, -1)

        def _builder(_inp: Path, stem_map: dict):
            st = next(iter(stem_map.keys()))
            return [{
                "image_stem": st, "orig_h": 2000, "orig_w": 2000, "work_scale": 1.0,
                "leaves": [
                    {"crop_bbox_sheet": (100, 100, 320, 280), "lamina_mask": leaf_m, "oriented_mask": leaf_m},
                    {"crop_bbox_sheet": (120, 140, 340, 320), "lamina_mask": leaf_m, "oriented_mask": leaf_m},
                    {"crop_bbox_sheet": (1500, 1500, 1720, 1680), "lamina_mask": leaf_m, "oriented_mask": leaf_m},
                ],
            }]

        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_builder)):
            records, failure = self.pipeline.process_voucher("NCU_MULTI", img2)

        self.assertIsNone(failure)
        self.assertEqual(sorted({r["plant_individual_id"] for r in records}), [0, 1])

        def _q_builder(_inp: Path, stem_map: dict):
            st = next(iter(stem_map.keys()))
            return [{"image_stem": st, "quarantined": True, "quarantine_reason": "Truncated JPEG stream"}]

        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_q_builder)):
            q_recs, q_fail = self.pipeline.process_voucher("NCU_CORRUPT", img2)
        self.assertEqual(q_recs, [])
        self.assertEqual(q_fail["failure_reason"], "CORRUPT_IMAGE")
        self.assertIn("Truncated JPEG", q_fail["details"])

    def test_export_standardized_contour_isotropic_aspect_ratio_preservation(self) -> None:
        mask = np.zeros((500, 500), dtype=np.uint8)
        cv2.ellipse(mask, (250, 250), (50, 150), 0.0, 0, 360, 255, -1)
        csv_path = export_standardized_contour(
            mask, catalog_number="TEST_OBLONG_LW3", leaf_id=1, output_dir=self.temp_dir, num_points=120, petiole_attachment_pt=(250, 400),
        )
        df = pd.read_csv(csv_path)
        span_x = float(df["x"].max() - df["x"].min())
        span_y = float(df["y"].max() - df["y"].min())
        self.assertAlmostEqual(max(span_x, span_y) / max(min(span_x, span_y), 1e-9), 3.0, delta=1e-3)

    def test_radial_face_on_capitula_counted_per_plant(self) -> None:
        from scripts.vision.step02_pipe_repro_clustering import summarize_repro_subset

        cap_items = [
            {
                "bbox": (40, 40, 90, 90), "center_xy": (65.0, 65.0), "mask": None, "score": 0.88, "class_id": 4,
                "metrics": {"involucre_height_px": 48.0, "involucre_width_px": 40.0, "involucre_height_mm": 6.0, "involucre_width_mm": 5.0, "AR_inv": 1.2},
            },
            {"bbox": (110, 45, 160, 95), "center_xy": (70.0, 135.0), "mask": None, "score": 0.91, "class_id": 4, "metrics": None},
            {"bbox": (180, 50, 225, 92), "center_xy": (71.0, 202.5), "mask": None, "score": 0.84, "class_id": 6, "metrics": None},
        ]
        rec, extra = summarize_repro_subset("V_RADIAL_1", cap_items, 8.0, True, 400, 300, pid_val=1)
        self.assertEqual(extra, 0)
        self.assertEqual(rec["capitula_count"], 3)
        self.assertAlmostEqual(rec["log1p_capitulum_count"], float(np.log1p(3)), places=4)
        self.assertAlmostEqual(rec["involucre_height_mm"], 6.0, places=3)


if __name__ == "__main__":
    unittest.main()
