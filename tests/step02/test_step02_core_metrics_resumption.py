#!/usr/bin/env python3
"""Step 02 core LM3 shape metrics, ruler scale resolution, plant clustering, reproductive routing, and inference resumption tests."""

from __future__ import annotations

import importlib
import os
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

step02 = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract")
DetectedInstance = step02.DetectedInstance
SegmentAndExtractPipeline = step02.SegmentAndExtractPipeline
parse_args = step02.parse_args
cluster_plant_individuals = step02.cluster_plant_individuals
compute_lm3_shape_metrics = step02.compute_lm3_shape_metrics
export_standardized_contour = step02.export_standardized_contour
save_leaf_mask_png = step02.save_leaf_mask_png
compute_capitulum_metrics = step02.compute_capitulum_metrics

from tests._fixtures._lm3_native_test_helpers import make_mock_machine3_executor
from plantmatics.vision.lm3 import lm3_data_loader
from plantmatics.vision.lm3.step02_pipe_repro_clustering import summarize_repro_subset


class TestStep02CoreMetricsRoutingAndResumption(unittest.TestCase):
    """Core LM3 shape metrics, scale resolution, multi-plant clustering, reproductive routing, and resumption."""

    def setUp(self) -> None:
        self.temp_dir = Path(tempfile.mkdtemp(prefix="test_step02_core_"))
        self.addCleanup(shutil.rmtree, self.temp_dir, ignore_errors=True)

    def test_shape_metrics_mask_export_ruler_scales_and_contours(self) -> None:
        mask = np.zeros((200, 200), dtype=np.uint8)
        cv2.ellipse(mask, (100, 100), (30, 70), 0, 0, 360, 255, -1)
        desc = compute_lm3_shape_metrics(mask)
        self.assertTrue(desc["solidity"] >= 0.90 and desc["aspect_ratio"] >= 2.0)
        saved_p = save_leaf_mask_png(mask, "TEST001", 1, self.temp_dir)
        self.assertTrue(Path(saved_p).exists() and Path(saved_p).parent.name == "masks")
        self.assertEqual(np.count_nonzero(cv2.imread(saved_p, cv2.IMREAD_GRAYSCALE) > 128), np.count_nonzero(mask > 0))

        # Ruler / fieldprism / mp_prior scale resolution
        ruler_dir = self.temp_dir / "lm3_scale" / "Data" / "Ruler"
        ruler_dir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([
            {"filename": "NCU_RULER__R__10-10-100-500", "ruler_success": True, "conversion_mean": 118.11, "ruler_class_confidence": 96.5, "conversion_determination": "measured_from_ruler"},
            {"filename": "NCU_FIELDPRISM__R__10-10-100-500", "ruler_success": True, "conversion_mean": 125.0, "ruler_class_confidence": 92.0, "conversion_determination": "measured_from_fieldprism"},
            {"filename": "NCU_MP_PRIOR__R__10-10-100-500", "ruler_success": True, "conversion_mean": 105.0, "ruler_class_confidence": 85.0, "conversion_determination": "predicted_from_megapixels"},
            {"filename": "NCU_UNREL__R__10-10-100-500", "ruler_success": False, "conversion_mean": 0.0, "ruler_class_confidence": 12.0},
        ]).to_csv(ruler_dir / "ruler_summary.csv", index=False)
        calibs = lm3_data_loader.load_ruler_calibrations(self.temp_dir / "lm3_scale", min_confidence=0.50)
        self.assertAlmostEqual(calibs["NCU_RULER"], 11.811, places=3)
        self.assertAlmostEqual(calibs["NCU_FIELDPRISM"], 12.500, places=3)
        self.assertAlmostEqual(calibs["NCU_MP_PRIOR"], 10.500, places=3)
        self.assertNotIn("NCU_UNREL", calibs)
        self.assertEqual(lm3_data_loader.load_ruler_calibrations(self.temp_dir / "missing"), {})

        # Tip-up clockwise contour + isotropic 3:1 aspect ratio preservation
        ell = np.zeros((300, 300), dtype=np.uint8)
        cv2.ellipse(ell, (150, 150), (40, 100), 0, 0, 360, 255, -1)
        csv_p, coords = export_standardized_contour(ell, "TEST_HOMO", 1, self.temp_dir, num_points=120, petiole_attachment_pt=(150, 250), return_coords=True)
        df_c = pd.read_csv(csv_p)
        self.assertTrue(len(coords) == 120 and len(df_c) == 120 and cv2.contourArea(df_c[["x", "y"]].to_numpy(dtype=np.float32), oriented=True) < 0)

        oblong = np.zeros((500, 500), dtype=np.uint8)
        cv2.ellipse(oblong, (250, 250), (50, 150), 0.0, 0, 360, 255, -1)
        df_o = pd.read_csv(export_standardized_contour(oblong, "TEST_OBL", 1, self.temp_dir, num_points=120, petiole_attachment_pt=(250, 400)))
        sx, sy = float(df_o["x"].max() - df_o["x"].min()), float(df_o["y"].max() - df_o["y"].min())
        self.assertAlmostEqual(max(sx, sy) / max(min(sx, sy), 1e-9), 3.0, delta=1e-3)

    def test_plant_clustering_tightened_reach_mask_bridge_and_stacked_roots(self) -> None:
        dm = np.ones((12, 12), dtype=np.uint8)
        i1 = DetectedInstance("T4", 1, (50, 50, 150, 150), dm, 0.9, 0)
        i2 = DetectedInstance("T4", 2, (60, 60, 160, 160), dm, 0.88, 0)
        i3 = DetectedInstance("T4", 3, (1800, 1800, 1900, 1900), dm, 0.85, 0)
        cl = cluster_plant_individuals([i1, i2, i3], 2000, 2000)
        self.assertTrue(cl[0].plant_individual_id == cl[1].plant_individual_id and cl[0].plant_individual_id != cl[2].plant_individual_id)

        b1, b2 = DetectedInstance("PKT", 1, (2400, 400, 2500, 500), dm, 0.95, 0), DetectedInstance("PKT", 2, (2420, 460, 2520, 560), dm, 0.94, 0)
        p_cal, p_unc = DetectedInstance("PKT", 3, (2410, 1630, 2510, 1730), dm, 0.91, 0), DetectedInstance("PKT2", 3, (2410, 1270, 2510, 1370), dm, 0.91, 0)
        self.assertEqual([x.plant_individual_id for x in cluster_plant_individuals([b1, b2, p_cal], 2600, 3000, pixels_per_mm=10.0)], [0, 0, 1])
        self.assertEqual([x.plant_individual_id for x in cluster_plant_individuals([b1, b2, p_unc], 2600, 3000, pixels_per_mm=None)], [0, 0, 1])
        spec_m = np.zeros((3000, 2600), dtype=np.uint8)
        cv2.line(spec_m, (480, 2460), (1680, 2460), 255, thickness=16)
        self.assertEqual([x.plant_individual_id for x in cluster_plant_individuals([b1, b2, p_cal], 2600, 3000, specimen_mask=spec_m, pixels_per_mm=10.0)], [0, 0, 0])

        stacked = [DetectedInstance("STK", i + 1, b, dm, 0.95 - 0.01 * i, 0) for i, b in enumerate([(1020, 420, 1120, 500), (1030, 500, 1130, 580), (2220, 420, 2320, 500), (2230, 500, 2330, 580)])]
        spec2 = np.zeros((3000, 2000), dtype=np.uint8)
        cv2.line(spec2, (500, 1050), (500, 2400), 255, thickness=24)
        self.assertEqual([x.plant_individual_id for x in cluster_plant_individuals(stacked, 2000, 3000, specimen_mask=spec2, root_boxes=[(1160, 450, 1240, 550), (2360, 450, 2440, 550)])], [0, 0, 1, 1])

    def test_capitulum_metrics_valid_extremes_and_radial_face_on_counting(self) -> None:
        m_ok = np.zeros((300, 300), dtype=np.uint8)
        cv2.ellipse(m_ok, (150, 150), (50, 70), 0, 0, 360, 255, -1)
        met = compute_capitulum_metrics(m_ok, (80, 100, 220, 200), pixels_per_mm=10.0)
        self.assertIsNotNone(met)
        self.assertAlmostEqual(met["AR_inv"], 1.4, delta=0.15)
        self.assertAlmostEqual(met["involucre_height_mm"], 14.0, delta=1.5)
        self.assertAlmostEqual(met["involucre_width_mm"], 10.0, delta=1.5)
        self.assertIsNone(compute_capitulum_metrics(m_ok, (80, 100, 220, 200), class_id=5))

        m_flat = np.zeros((200, 200), dtype=np.uint8)
        cv2.rectangle(m_flat, (20, 90), (180, 110), 255, -1)
        self.assertIsNone(compute_capitulum_metrics(m_flat, (90, 20, 110, 180)))
        m_stem = np.zeros((300, 100), dtype=np.uint8)
        cv2.rectangle(m_stem, (40, 20), (60, 280), 255, -1)
        self.assertIsNone(compute_capitulum_metrics(m_stem, (20, 40, 280, 60)))

        cap_items = [
            {"bbox": (40, 40, 90, 90), "center_xy": (65.0, 65.0), "mask": None, "score": 0.88, "class_id": 4, "metrics": {"involucre_height_px": 48.0, "involucre_width_px": 40.0, "involucre_height_mm": 6.0, "involucre_width_mm": 5.0, "AR_inv": 1.2}},
            {"bbox": (110, 45, 160, 95), "center_xy": (70.0, 135.0), "mask": None, "score": 0.91, "class_id": 4, "metrics": None},
            {"bbox": (180, 50, 225, 92), "center_xy": (71.0, 202.5), "mask": None, "score": 0.84, "class_id": 6, "metrics": None},
        ]
        rec, extra = summarize_repro_subset("V_RAD", cap_items, 8.0, True, 400, 300, pid_val=1)
        self.assertEqual((extra, rec["capitula_count"]), (0, 3))
        self.assertAlmostEqual(rec["log1p_capitulum_count"], float(np.log1p(3)), places=4)
        self.assertAlmostEqual(rec["involucre_height_mm"], 6.0, places=3)

    def test_reproductive_routing_partial_flag_corymb_many_and_quarantine(self) -> None:
        v_csv, out_dir, img_p = self.temp_dir / "v.csv", self.temp_dir / "data", self.temp_dir / "NCU123.png"
        sh = np.full((1000, 800, 3), 230, dtype=np.uint8)
        sh[60:120, 310:390] = (20, 200, 240); sh[120:165, 325:375] = (30, 90, 40)
        cv2.imwrite(str(img_p), sh)
        pd.DataFrame([{"catalogNumber": "NCU123", "image_path": str(img_p), "scientificName": "Packera paupercula"}]).to_csv(v_csv, index=False)
        pipe = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=out_dir, device="cpu", force=True)
        pipe.ect_num_dirs = 16
        leaf_m = np.zeros((200, 200), dtype=np.uint8)
        cv2.ellipse(leaf_m, (100, 100), (48, 80), 0, 0, 360, 255, -1)
        try:
            # Partial leaf toggle
            prev_sp = getattr(pipe.config.segmentation, "segment_partial_leaves", False)
            object.__setattr__(pipe.config.segmentation, "segment_partial_leaves", True)
            try:
                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 1000, "orig_w": 800, "work_scale": 1.0, "leaves": [{"crop_bbox_sheet": (200, 100, 400, 300), "lamina_mask": leaf_m, "oriented_mask": leaf_m, "detector_class_id": 0}, {"crop_bbox_sheet": (550, 400, 750, 600), "lamina_mask": leaf_m, "oriented_mask": leaf_m, "detector_class_id": 1}]}])):
                    recs, fail = pipe.process_voucher("NCU123", img_p)
            finally:
                object.__setattr__(pipe.config.segmentation, "segment_partial_leaves", prev_sp)
            self.assertTrue(fail is None and len(recs) == 2 and all(bool(r["lm3_gates_pass"]) and Path(r["contour_path"]).exists() for r in recs))

            # Reproductive routing + save_debug_crops False vs True
            p_dets = [((50, 300, 170, 400), 0.92, 4, "Flower_ONE"), ((60, 450, 170, 550), 0.88, 2, "Seed_Fruit_ONE"), ((70, 600, 160, 680), 0.84, 6, "Bud")]
            _rb = make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 1000, "orig_w": 800, "work_scale": 1.0, "plant_detections": p_dets, "leaves": [{"crop_bbox_sheet": (300, 200, 500, 400), "lamina_mask": leaf_m, "oriented_mask": leaf_m}]}])
            with patch.dict(os.environ, {"PLANTMATICS_SKIP_FIGURES": "1"}, clear=False), patch.object(step02, "execute_native_machine3", side_effect=_rb):
                ext_df, fail_df = pipe.run()
            self.assertTrue(len(ext_df) == 1 and fail_df.empty and list(pipe.capitula_patches_dir.glob("NCU123_cap*.jpg")) == [])
            self.assertEqual(int(pd.read_csv(pipe.tables_dir / "voucher_phenological_states.csv").iloc[0]["total_capitula"]), 3)
            pipe.save_debug_crops = True; pipe.force = True
            with patch.dict(os.environ, {"PLANTMATICS_SKIP_FIGURES": "1"}, clear=False), patch.object(step02, "execute_native_machine3", side_effect=_rb):
                pipe.run()
            self.assertEqual(len(list(pipe.capitula_patches_dir.glob("NCU123_cap*.jpg"))), 3)

            # Flower_MANY counting + ingest quarantine
            pipe.save_debug_crops = False
            with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 1000, "orig_w": 800, "work_scale": 1.0, "plant_detections": [((60, 260, 220, 460), 0.91, 5, "Flower_MANY")], "leaves": [{"crop_bbox_sheet": (320, 220, 520, 420), "lamina_mask": leaf_m, "oriented_mask": leaf_m}]}])):
                bnd_many = pipe.process_voucher("NCU_MANY", img_p, _return_bundle=True)
            self.assertTrue(int(bnd_many.repro_record["capitula_count"]) >= 2 and pd.isna(bnd_many.repro_record["involucre_height_mm"]))
            with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "quarantined": True, "quarantine_reason": "Truncated JPEG stream"}])):
                q_recs, q_fail = pipe.process_voucher("NCU_CORR", img_p)
            self.assertTrue(q_recs == [] and q_fail["failure_reason"] == "CORRUPT_IMAGE" and "Truncated JPEG" in q_fail["details"])
        finally:
            pipe.shutdown()

    def test_resumption_skips_completed_force_reprocesses_and_cli_flags(self) -> None:
        out_dir = self.temp_dir / "res_data" / "data"
        c_dir, m_dir, t_dir = out_dir / "contours", out_dir / "masks", out_dir / "tables"
        for d in (c_dir, m_dir, t_dir):
            d.mkdir(parents=True, exist_ok=True)
        img1, img2 = self.temp_dir / "NCU001.jpg", self.temp_dir / "NCU002.jpg"
        img1.write_bytes(b"\xff\xd8\xff" + b"1" * 500); img2.write_bytes(b"\xff\xd8\xff" + b"2" * 500)
        v_csv = self.temp_dir / "res_v.csv"
        pd.DataFrame([{"catalogNumber": "NCU001", "image_path": str(img1)}, {"catalogNumber": "NCU002", "image_path": str(img2)}]).to_csv(v_csv, index=False)

        pipe = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=out_dir, device="cpu", force=False)
        self.assertFalse(pipe.is_voucher_completed("NCU001"))
        (c_dir / "NCU001_leaf1.csv").write_text("catalogNumber,leaf_id\nNCU001,1\n", encoding="utf-8")
        self.assertTrue(pipe.is_voucher_completed("NCU001") and not pipe.is_voucher_completed("NCU002"))
        (m_dir / "NCU002_leaf1.png").write_bytes(b"png")
        self.assertTrue(pipe.is_voucher_completed("NCU002"))
        (m_dir / "NCU002_leaf1.png").unlink()

        pd.DataFrame([{"catalogNumber": "NCU001", "plant_individual_id": 1, "leaf_id": 1, "archetype_score": 0.90, "solidity": 0.85, "midrib_angle_deg": 12.0, "pixels_per_mm": 10.5, "mask_path": "data/masks/NCU001_leaf1.png", "contour_path": str(c_dir / "NCU001_leaf1.csv")}]).to_csv(t_dir / "extracted_leaf_manifest.csv", index=False)
        mock_ext = [{"catalogNumber": "NCU002", "plant_individual_id": 1, "leaf_id": 1, "archetype_score": 0.88, "solidity": 0.82, "midrib_angle_deg": 5.0, "pixels_per_mm": 10.0, "mask_path": "data/masks/NCU002_leaf1.png", "contour_path": "data/contours/NCU002_leaf1.csv"}]
        with patch.dict(os.environ, {"PLANTMATICS_SKIP_FIGURES": "1"}, clear=False), patch.object(pipe, "process_voucher", return_value=(mock_ext, None)) as mp:
            ext_df, _ = pipe.run()
            mp.assert_called_once()
            self.assertEqual((mp.call_args[0][0], list(ext_df["catalogNumber"])), ("NCU002", ["NCU001", "NCU002"]))
        pipe.shutdown()

        pipe_f = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=out_dir, device="cpu", force=True)
        with patch.dict(os.environ, {"PLANTMATICS_SKIP_FIGURES": "1"}, clear=False), patch.object(pipe_f, "process_voucher", return_value=([], None)) as mpf:
            pipe_f.run()
            self.assertEqual(mpf.call_count, 2)
        pipe_f.shutdown()

        for flag in ("--force", "--overwrite"):
            with patch.object(sys, "argv", ["02_segment_and_extract.py", flag]):
                self.assertTrue(parse_args().force)


if __name__ == "__main__":
    unittest.main()
