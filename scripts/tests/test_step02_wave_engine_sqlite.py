#!/usr/bin/env python3
"""
Unit and integration tests for Step 02 macro-basal survival, untouched native
LeafMachine3 mask/petiole parceling, and batch `run()` vs single-sheet
`process_voucher()` SQLite parity.
"""

from __future__ import annotations

import importlib
import json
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

from scripts.core.db import get_db_connection, record_voucher_segmentation_transaction
from scripts.tests._lm3_native_test_helpers import make_mock_machine3_executor


class TestStep02WaveEngineAndSqlite(unittest.TestCase):
    """Test suite for macro-basal survival, untouched LM3 parceling, and batch vs single-sheet SQLite commits."""

    def setUp(self) -> None:
        self.temp_dir = Path(tempfile.mkdtemp(prefix="test_batch_lm3_"))
        self.addCleanup(shutil.rmtree, self.temp_dir, ignore_errors=True)
        self.vouchers_csv = self.temp_dir / "vouchers.csv"
        self.output_dir = self.temp_dir / "data"
        self.img_path = self.temp_dir / "NCU123.png"
        cv2.imwrite(str(self.img_path), np.full((1200, 900, 3), 232, dtype=np.uint8))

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

    def test_macro_basal_leaf_survival_and_sqlite_descriptor_persistence(self) -> None:
        """Verify macro-basal leaves on 5600x3800 scans unscale cleanly via work_scale and failed sheets keep calibrated scale."""
        macro_img = self.temp_dir / "NCU_MACRO.png"
        cv2.imwrite(str(macro_img), np.full((560, 380, 3), 232, dtype=np.uint8))
        macro_m = np.zeros((250, 120), dtype=np.uint8)
        cv2.ellipse(macro_m, (60, 125), (46, 108), 0, 0, 360, 255, -1)

        def _macro_builder(_inp: Path, stem_map: dict):
            st = next(iter(stem_map.keys()))
            return [{
                "image_stem": st, "orig_h": 560, "orig_w": 380, "work_scale": 0.5,
                "cf_px_per_cm": 62.5, "cf_source": "measured_from_ruler",  # 12.5 px/mm native
                "leaves": [{"crop_bbox_sheet": (200, 100, 450, 220), "lamina_mask": macro_m, "oriented_mask": macro_m}],
            }]

        def _empty_builder(_inp: Path, stem_map: dict):
            st = next(iter(stem_map.keys()))
            return [{
                "image_stem": st, "orig_h": 560, "orig_w": 380, "work_scale": 1.0,
                "cf_px_per_cm": 118.0, "cf_source": "measured_from_ruler",
                "leaves": [],
            }]

        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_macro_builder)):
            records, failure = self.pipeline.process_voucher("NCU_MACRO", macro_img)
        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_empty_builder)):
            fail_records, fail_rec = self.pipeline.process_voucher("NCU_FAIL_CAL", macro_img)

        self.assertIsNone(failure)
        self.assertEqual(len(records), 1)
        rec = records[0]
        for col in ("circularity", "extent", "aspect_ratio", "area_px", "area_mm2"):
            self.assertTrue(np.isfinite(float(rec[col])), f"{col} should be finite, got {rec[col]}")

        self.assertEqual(len(fail_records), 0)
        self.assertAlmostEqual(float(fail_rec["pixels_per_mm"]), 11.8, places=3)
        self.assertTrue(bool(fail_rec["is_calibrated_mm"]))

        conn = get_db_connection(db_path=":memory:", init_schema=True)
        record_voucher_segmentation_transaction(conn, "NCU_MACRO", records, image_path=str(macro_img), output_dir=self.pipeline.output_dir)
        record_voucher_segmentation_transaction(conn, "NCU_FAIL_CAL", [], failure_record=fail_rec, image_path=str(macro_img), output_dir=self.pipeline.output_dir)
        row_leaf = conn.execute("SELECT circularity, extent, aspect_ratio, area_px, area_mm2 FROM extracted_leaves WHERE catalogNumber = 'NCU_MACRO'").fetchone()
        for col in ("circularity", "extent", "aspect_ratio", "area_px", "area_mm2"):
            self.assertIsNotNone(row_leaf[col])
        row_fail_v = conn.execute("SELECT qc_status, pixels_per_mm, is_calibrated_mm FROM vouchers WHERE catalogNumber = 'NCU_FAIL_CAL'").fetchone()
        self.assertEqual(row_fail_v["qc_status"], "FAILED_QC")
        self.assertAlmostEqual(float(row_fail_v["pixels_per_mm"]), 11.8, places=3)
        self.assertEqual(int(row_fail_v["is_calibrated_mm"]), 1)
        conn.close()

    def test_seven_leaf_native_lm3_mask_and_petiole_retention(self) -> None:
        """Verify >6 leaves per sheet survive with 100% untouched Leaf_Oriented masks and native petiole lengths."""
        with patch("sys.argv", ["02_segment_and_extract.py"]):
            parsed_default = step02.parse_args()
            self.assertEqual(parsed_default.score_thresh, self.pipeline.config.segmentation.score_thresh)

        raw_img = self.temp_dir / "NCU_RAW7.png"
        cv2.imwrite(str(raw_img), np.full((1200, 900, 3), 232, dtype=np.uint8))
        expected_fg_counts: list[int] = []
        leaves_spec = []
        for idx in range(7):
            lm = np.zeros((120, 90), dtype=np.uint8)
            cv2.ellipse(lm, (45, 55), (26, 36), 0.0, 0, 360, 255, -1)
            if idx == 2:
                cv2.ellipse(lm, (45, 86), (10, 12), 0.0, 0, 360, 0, -1)
            expected_fg_counts.append(int(np.count_nonzero(lm)))
            pm = np.zeros((120, 90), dtype=np.uint8)
            cv2.line(pm, (45, 88), (45, 114), 255, thickness=5)
            y0 = 100 + idx * 140
            leaves_spec.append({
                "crop_bbox_sheet": (y0, 120, y0 + 120, 210),
                "lamina_mask": lm, "oriented_mask": lm, "petiole_mask": pm,
                "petiole_length_px": 26.0, "petiole_width_px": 4.5,
            })

        def _seven_builder(_inp: Path, stem_map: dict):
            st = next(iter(stem_map.keys()))
            return [{
                "image_stem": st, "orig_h": 1200, "orig_w": 900, "work_scale": 1.0,
                "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": leaves_spec,
            }]

        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_seven_builder)):
            records, failure = self.pipeline.process_voucher("NCU_RAW7", raw_img)

        self.assertIsNone(failure)
        self.assertEqual(len(records), 7)
        for idx, rec in enumerate(records):
            saved_m = cv2.imread(str(rec["mask_path"]), cv2.IMREAD_GRAYSCALE)
            self.assertEqual(int(np.count_nonzero(saved_m > 0)), expected_fg_counts[idx])
            self.assertAlmostEqual(float(rec["petiole_length_mm"]), 2.6, places=2)

    def test_batch_run_vs_single_sheet_parity_and_sqlite_contours(self) -> None:
        """Verify batch `run()` across 6 vouchers matches per-voucher `process_voucher()` and writes 120-pt contours to SQLite."""
        batch_root = self.temp_dir / "batch_run"
        seq_root = self.temp_dir / "seq_run"
        img_dir = self.temp_dir / "imgs"
        img_dir.mkdir(parents=True, exist_ok=True)

        vouchers_rows = []
        for idx in range(6):
            cat = f"NCU_BATCH_{idx:02d}"
            img_p = img_dir / f"{cat}.png"
            sheet = np.full((600, 500, 3), (225, 232, 236), dtype=np.uint8)
            cv2.ellipse(sheet, (150, 380), (40, 60), 0.0, 0, 360, (60, 125, 70), -1)
            cv2.ellipse(sheet, (330, 390), (38, 58), 0.0, 0, 360, (55, 120, 65), -1)
            cv2.imwrite(str(img_p), sheet)
            vouchers_rows.append({"catalogNumber": cat, "scientificName": "Packera anonyma", "image_path": str(img_p)})

        vouchers_csv = self.temp_dir / "batch_vouchers.csv"
        pd.DataFrame(vouchers_rows).to_csv(vouchers_csv, index=False)

        lm = np.zeros((150, 110), dtype=np.uint8)
        cv2.ellipse(lm, (55, 70), (32, 48), 0.0, 0, 360, 255, -1)

        def _multi_builder(_inp: Path, stem_map: dict):
            out_s = []
            for st in stem_map:
                out_s.append({
                    "image_stem": st, "orig_h": 600, "orig_w": 500, "work_scale": 1.0,
                    "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler",
                    "leaves": [
                        {"crop_bbox_sheet": (305, 95, 455, 205), "lamina_mask": lm, "oriented_mask": lm, "petiole_length_px": 18.0},
                        {"crop_bbox_sheet": (315, 275, 465, 385), "lamina_mask": lm, "oriented_mask": lm, "petiole_length_px": 18.0},
                    ],
                })
            return out_s

        batch_db = self.temp_dir / "batch_ephemeral.sqlite"
        seq_db = self.temp_dir / "seq_ephemeral.sqlite"

        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_multi_builder)):
            pipe_batch = SegmentAndExtractPipeline(vouchers_csv=vouchers_csv, model_weights=Path("models/dummy.pth"), output_dir=batch_root, device="cpu", db_path=batch_db)
            df_batch, fail_batch = pipe_batch.run()

            pipe_seq = SegmentAndExtractPipeline(vouchers_csv=vouchers_csv, model_weights=Path("models/dummy.pth"), output_dir=seq_root, device="cpu", db_path=seq_db)
            orig_pv = pipe_seq.process_voucher
            pipe_seq.process_voucher = lambda *a, **kw: orig_pv(*a, **kw)  # type: ignore[method-assign]
            df_seq, fail_seq = pipe_seq.run()

        self.assertTrue(fail_batch.empty and fail_seq.empty)
        self.assertEqual(len(df_batch), 12)
        compare_cols = [
            "catalogNumber", "leaf_id", "plant_individual_id", "lm3_gates_pass",
            "solidity", "archetype_score", "circularity", "extent", "area_px",
            "area_mm2", "petiole_length_mm", "blade_length_mm",
        ]
        pd.testing.assert_frame_equal(df_batch[compare_cols].reset_index(drop=True), df_seq[compare_cols].reset_index(drop=True))

        conn = get_db_connection(batch_db, init_schema=False)
        try:
            rows_db = conn.execute("SELECT contour_n_pts, contour_xy_json FROM extracted_leaves").fetchall()
            self.assertEqual(len(rows_db), 12)
            for row_db in rows_db:
                self.assertEqual(int(row_db["contour_n_pts"]), 120)
                self.assertEqual(len(json.loads(row_db["contour_xy_json"])), 120)
        finally:
            conn.close()


if __name__ == "__main__":
    unittest.main()
