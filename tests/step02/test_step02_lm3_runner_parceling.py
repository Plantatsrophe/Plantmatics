#!/usr/bin/env python3
"""Step 02 native LeafMachine3 settings, staging, work_scale parceling, spy-delegation, symmetry veto, and batch parity tests."""

from __future__ import annotations

import importlib
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import cv2
import numpy as np
import pandas as pd
import yaml
from PIL import Image as PILImage

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

step02 = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract")
SegmentAndExtractPipeline = step02.SegmentAndExtractPipeline

from plantmatics.core.config.config import PipelineConfig
from plantmatics.core.db.store.db import get_db_connection, load_step02_records_from_db, record_voucher_segmentation_transaction
from tests._fixtures._lm3_native_test_helpers import make_mock_machine3_executor, seed_lm3_sqlite_and_assets
from tests._fixtures._sqlite_test_fixtures import clone_template_sqlite, open_cloned_test_db
from plantmatics.vision.morphology import leaf_geometry_utils as lgu
from plantmatics.vision.lm3 import lm3_compat as lmc
from plantmatics.vision.lm3.configure_leafmachine3 import (
    NATIVE_LM3_SETTINGS_PATH,
    load_native_lm3_config,
    resolve_lm3_models_dir,
    resolve_lm3_weights,
)
from plantmatics.vision.lm3.lm3_data_loader import (
    _parse_calibration_row,
    compute_lm3_work_scale,
    normalize_pixels_per_mm,
    resolve_px_per_cm,
    unscale_working_bbox_to_sheet,
)
from plantmatics.vision.lm3.step02_lm3_asset_utils import _extract_ect_npy_from_h5
from plantmatics.vision.lm3.step02_lm3_db_parceler import parcel_lm3_project_db
from plantmatics.vision.lm3.step02_lm3_native_runner import (
    build_lm3_subprocess_env,
    stage_voucher_inputs_for_lm3,
    write_plantmatics_lm3_settings_yaml,
)


class TestStep02Lm3RunnerAndParceling(unittest.TestCase):
    """Native LM3 config, staging, work_scale unscaling, spy-delegation, symmetry veto, UNet++ screening, and batch parity."""

    def test_lm3_settings_model_dirs_stager_work_scale_and_cli_compute_flags(self) -> None:
        import main as main_cli

        cfg_loaded = PipelineConfig.from_yaml()
        self.assertFalse(cfg_loaded.segmentation.segment_partial_leaves)
        self.assertAlmostEqual(cfg_loaded.segmentation.rosette_plant_bbox_lower_fraction, 0.60, places=2)
        self.assertTrue(resolve_lm3_models_dir().is_absolute() and NATIVE_LM3_SETTINGS_PATH.exists())
        ncfg = load_native_lm3_config()
        self.assertEqual((int(ncfg["ingest"]["max_working_dim"]), bool(ncfg["modules"]["specimen_segmenter"]["paperclean"]), int(ncfg["modules"]["ect"]["num_dirs"])), (3200, True, 360))

        # work_scale unscaling & px/mm normalization
        sh_h, sh_w = 5634, 3753
        ws = compute_lm3_work_scale(sh_h, sh_w, max_working_dim=3200)
        self.assertAlmostEqual(ws, 3200.0 / 5634.0, places=6)
        self.assertAlmostEqual(compute_lm3_work_scale(2400, 1800, max_working_dim=3200), 1.0, places=6)
        ymin, xmin, ymax, xmax = unscale_working_bbox_to_sheet((1600, 1000, 2400, 1500), ws, sheet_shape=(sh_h, sh_w))
        self.assertAlmostEqual(ymin, int(round(1600 / ws)), delta=1)
        self.assertAlmostEqual(xmax, int(round(1500 / ws)), delta=1)
        self.assertTrue(0 <= ymin and 0 <= xmin and ymax <= sh_h and xmax <= sh_w)
        self.assertAlmostEqual(normalize_pixels_per_mm(0.7874), 0.7874, places=4)
        self.assertAlmostEqual(resolve_px_per_cm(pixels_per_mm=0.7874), 7.874, places=3)
        self.assertAlmostEqual(normalize_pixels_per_mm(0.08), 12.5, places=3)
        mp_row = _parse_calibration_row({"catalogNumber": "NCU_MP_1", "pixels_per_mm": 9.8, "scale_source": "mp_estimated"})
        self.assertTrue(mp_row is not None and not mp_row["is_empirical_ruler"] and mp_row["scale_source"] == "mp_estimated")
        self.assertIsNone(_parse_calibration_row({"catalogNumber": "NCU_UNCAL_1", "pixels_per_mm": 9.8, "scale_source": "uncalibrated"}))

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "inp"
            inp.mkdir()
            c_def = yaml.safe_load(write_plantmatics_lm3_settings_yaml(root / "w_def", inp, include_partial=False).read_text(encoding="utf-8"))
            c_part = yaml.safe_load(write_plantmatics_lm3_settings_yaml(root / "w_part", inp, include_partial=True, use_cf_predicted_by_mp=False).read_text(encoding="utf-8"))
            self.assertEqual((c_def["modules"]["leaf_segmenter"]["include_partial"], c_def["modules"]["landmark_detector"]["source_classes"]), (False, ["Leaf_WHOLE"]))
            self.assertEqual((c_part["modules"]["leaf_segmenter"]["include_partial"], c_part["modules"]["landmark_detector"]["source_classes"], c_part["modules"]["ruler_cf"]["use_CF_predicted_by_MP"]), (True, ["Leaf_WHOLE", "Leaf_PARTIAL"], False))
            self.assertIn(".webp", c_part["project"]["input"]["image_extensions"])

            stage_onnx = root / "LeafMachine3" / "models" / "leaf_segmenter" / "model.onnx"
            stage_onnx.parent.mkdir(parents=True, exist_ok=True)
            stage_onnx.write_bytes(b"ONNX_LEAF_SEG")
            self.assertEqual(resolve_lm3_weights("lm3_leaf_segmenter__yolo26x_seg_1024.onnx", explicit_path="models/lm3/lm3_leaf_segmenter__yolo26x_seg_1024.onnx", project_root=root), stage_onnx.resolve())

            shared_img = root / "shared_scan.webp"
            shared_img.write_bytes(b"RIFF____WEBP_TEST_BYTES")
            _, active_map, pre_fails = stage_voucher_inputs_for_lm3(
                [{"catalogNumber": "NCU__001", "image_path": str(shared_img)}, {"catalogNumber": "NCU__002", "image_path": str(shared_img)}, {"catalogNumber": "NCU_MISSING", "image_path": str(root / "missing.webp")}],
                root / "lm3_work", project_root=root,
            )
            self.assertEqual((len(active_map), len(pre_fails)), (2, 1))
            sf = [Path(m["staged_path"]) for m in active_map.values()]
            self.assertTrue(sf[0].is_symlink() and not sf[1].is_symlink() and os.stat(sf[1]).st_ino == os.stat(shared_img).st_ino)
            self.assertIn(str((root / "LeafMachine3").resolve()), build_lm3_subprocess_env(project_root=root).get("PYTHONPATH", ""))

        with patch("sys.argv", ["02_segment_and_extract.py", "--workers", "32", "--batch-size", "16", "--wave-size", "24", "--prefetch-workers", "16", "--prep-workers", "24", "--post-workers", "32"]):
            p2 = step02.parse_args()
            self.assertEqual((p2.threads, p2.gpu_batch_size, p2.wave_size, p2.prefetch_workers, p2.prep_workers, p2.post_workers), (32, 16, 24, 16, 24, 32))
        pm = main_cli.build_parser().parse_args(["segment", "--workers", "64", "--gpu-batch-size", "16", "--wave-size", "32", "--prefetch-workers", "24", "--prep-workers", "32", "--post-workers", "48"])
        self.assertEqual((pm.threads, pm.gpu_batch_size), (64, 16))

    def test_native_lm3_spy_delegation_tip_up_contour_and_h5_ect_rolling(self) -> None:
        import leafmachine3.core.ect_compute as lm3_ect
        import leafmachine3.core.morphometrics as lm3_morph

        raw_kps = {
            "lamina_tip": (100.0, 20.0, 0.99), "lamina_base": (100.0, 180.0, 0.99),
            **{f"midvein_{i}": (100.0, 20.0 + float(i * 10), 0.95) for i in range(1, 16)},
            **{f"petiole_{j}": (100.0, 180.0 + float(j * 8), 0.94) for j in range(1, 7)},
            "width_1": (65.0, 100.0, 0.92), "width_2": (135.0, 100.0, 0.92),
        }
        nk = lmc.normalize_lm3_keypoints_dict(raw_kps)
        self.assertEqual((len({nk[f"midvein_{i}"][:2] for i in range(15)}), len({nk[f"petiole_{j}"][:2] for j in range(5)}), nk["petiole_tip"][:2]), (15, 5, (100.0, 228.0)))

        leaf_m = np.zeros((240, 200), dtype=np.uint8)
        cv2.ellipse(leaf_m, (100, 100), (35, 75), 0, 0, 360, 255, -1)
        with patch.object(lm3_ect, "compute_ect", wraps=lm3_ect.compute_ect) as spy_ect:
            self.assertEqual(lmc.compute_leaf_ect_descriptor(leaf_m, num_dirs=32, num_thresh=32).shape, (32, 32))
            self.assertTrue(spy_ect.called)
        with patch.object(lgu, "polygon_morphology", wraps=lm3_morph.polygon_morphology) as spy_pm:
            self.assertGreater(lgu.compute_lm3_shape_metrics(leaf_m)["solidity"], 0.85)
            self.assertTrue(spy_pm.called)

        obl = np.zeros((400, 400), dtype=np.uint8)
        cv2.ellipse(obl, (200, 200), (95, 38), 45.0, 0, 360, 255, -1)
        kp31 = np.zeros((31, 3), dtype=np.float32)
        kp31[0], kp31[1] = [267.0, 267.0, 0.98], [133.0, 133.0, 0.98]
        for i in range(23):
            kp31[8 + i] = [133.0 + (i / 22.0) * 134.0, 133.0 + (i / 22.0) * 134.0, 0.95]
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            cdf = pd.read_csv(lgu.export_standardized_contour(obl, catalog_number="OBL_135", leaf_id=1, output_dir=tp, num_points=120, keypoints_31=kp31))
            y_min_c, y_max_c = float(cdf["y"].min()), float(cdf["y"].max())
            span_y, span_x = max(y_max_c - y_min_c, 1e-6), float(cdf["x"].max() - cdf["x"].min())
            self.assertTrue((float(cdf.loc[0, "y"]) - y_min_c) / span_y > 0.85 and (float(cdf.loc[60, "y"]) - y_min_c) / span_y < 0.15 and span_y > 1.8 * span_x)
            try:
                import h5py
                h5_p = tp / "test_ect.h5"
                raw_360 = np.zeros((360, 360), dtype=np.float32)
                raw_360[:, 270] = 9.0
                with h5py.File(str(h5_p), "w") as hf:
                    g = hf.create_group("ect_data")
                    g.create_dataset("matrix", data=raw_360)
                    g.attrs["theta_up_index"] = 270
                npy_out = tp / "rolled_ect.npy"
                _extract_ect_npy_from_h5(str(h5_p), obl, npy_out, num_thresh=32, num_dirs=360)
                rolled = np.load(str(npy_out))
                self.assertEqual(rolled.shape, (32, 360))
                self.assertAlmostEqual(float(rolled[16, 0]), 9.0, places=3)
            except ImportError:
                pass

    def test_parceler_work_scale_unet_tag_screening_multipart_and_bilateral_veto(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_d:
            tp = Path(tmp_d)
            img_cal, img_mp = tp / "NCU_CAL.png", tp / "NCU_MP.png"
            sheet = np.full((1000, 800, 3), 236, dtype=np.uint8)
            cv2.imwrite(str(img_cal), sheet); cv2.imwrite(str(img_mp), sheet)
            leaf_m = np.zeros((160, 120), dtype=np.uint8)
            cv2.ellipse(leaf_m, (60, 80), (35, 60), 0, 0, 360, 255, -1)
            sm_sheet = np.zeros((1000, 800), dtype=np.uint8)
            sm_sheet[200:360, 100:220] = 255
            db_p, rep_dir = seed_lm3_sqlite_and_assets(tp / "lm3_w", [
                {"image_stem": "NCU_CAL", "orig_h": 2000, "orig_w": 1600, "work_scale": 0.5, "cf_px_per_cm": 60.0, "cf_source": "measured_from_ruler", "specimen_mask": sm_sheet, "archival_detections": [((740, 540, 920, 680), "Label", 0.95)], "leaves": [{"crop_bbox_sheet": (200, 100, 360, 220), "lamina_mask": leaf_m, "oriented_mask": leaf_m}, {"crop_bbox_sheet": (750, 550, 910, 670), "lamina_mask": leaf_m, "oriented_mask": leaf_m}]},
                {"image_stem": "NCU_MP", "orig_h": 1000, "orig_w": 800, "work_scale": 1.0, "cf_px_per_cm_predicted_by_mp": 85.0, "cf_source": "predicted_from_megapixels", "leaves": [{"crop_bbox_sheet": (200, 100, 360, 220), "lamina_mask": leaf_m, "oriented_mask": leaf_m}]},
            ])
            parceled, fails = parcel_lm3_project_db(db_p, rep_dir, {"NCU_CAL": {"catalogNumber": "NCU_CAL", "image_path": str(img_cal), "taxon": "Packera aurea"}, "NCU_MP": {"catalogNumber": "NCU_MP", "image_path": str(img_mp), "taxon": "Packera aurea"}}, tp / "out_data")
            self.assertEqual((fails, parceled["NCU_CAL"]["is_calibrated_mm"], parceled["NCU_MP"]["is_calibrated_mm"]), ([], True, False))
            self.assertAlmostEqual(float(parceled["NCU_CAL"]["pixels_per_mm"]), 12.0, places=4)
            self.assertAlmostEqual(float(parceled["NCU_MP"]["pixels_per_mm"]), 8.5, places=4)

            v_csv = tp / "v.csv"
            pd.DataFrame([{"catalogNumber": "NCU_CAL", "image_path": str(img_cal)}]).to_csv(v_csv, index=False)
            pipe = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tp / "out_data", device="cpu")
            try:
                bnd = step02.assemble_packera_voucher_readout(pipe, parceled["NCU_CAL"])
                self.assertTrue(len(bnd.extracted_records) == 2 and bnd.extracted_records[0]["efa_qc_pass"] and not bnd.extracted_records[1]["efa_qc_pass"])
                self.assertIn("NON_PLANT_ARCHIVAL_ARTIFACT", bnd.extracted_records[1]["qc_flag_reason"])

                # Multi-part dissected leaf stays unbridged; bilateral symmetry veto sets efa_qc_pass=False
                dis = np.zeros((300, 240), dtype=np.uint8)
                cv2.ellipse(dis, (120, 75), (42, 42), 0, 0, 360, 255, -1)
                cv2.ellipse(dis, (68, 220), (24, 16), 0, 0, 360, 255, -1)
                pet = np.zeros((300, 240), dtype=np.uint8)
                cv2.rectangle(pet, (114, 125), (126, 265), 255, -1)
                asym = np.zeros((280, 220), dtype=np.uint8)
                cv2.fillPoly(asym, [np.array([[70, 240], [66, 180], [64, 115], [70, 50], [98, 72], [158, 88], [166, 150], [132, 205], [82, 238]], dtype=np.int32)], 255)
                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 1000, "orig_w": 800, "work_scale": 1.0, "leaves": [{"crop_bbox_sheet": (100, 100, 400, 340), "lamina_mask": dis, "oriented_mask": dis, "petiole_mask": pet, "num_parts": 2, "solidity": 0.62}, {"crop_bbox_sheet": (450, 100, 730, 320), "lamina_mask": asym, "oriented_mask": asym, "bilateral_dice": 0.54, "si_a": 0.41, "gates_pass": False, "solidity": 0.84}]}])):
                    recs, fail = pipe.process_voucher("DIS_ASYM", img_cal)
                self.assertIsNone(fail)
                self.assertEqual((len(recs), int(recs[0]["n_lamina_components"]), bool(recs[1]["lm3_gates_pass"]), bool(recs[1]["efa_qc_pass"])), (2, 2, False, False))
                self.assertIn("MULTI_COMPONENT_PINNAE", recs[0]["qc_flag_reason"])
                self.assertEqual(int(cv2.imread(str(recs[0]["mask_path"]), cv2.IMREAD_GRAYSCALE)[150, 90]), 0)
            finally:
                pipe.shutdown()

    def test_macro_basal_seven_leaf_crash_isolation_and_batch_sqlite_parity(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_d:
            tp = Path(tmp_d)
            img_dir = tp / "imgs"
            img_dir.mkdir(parents=True)
            v_rows = []
            for idx in range(2):
                cat = f"NCU_B_{idx:02d}"
                ip = img_dir / f"{cat}.png"
                sh = np.full((600, 500, 3), (225, 232, 236), dtype=np.uint8)
                cv2.ellipse(sh, (150, 380), (40, 60), 0.0, 0, 360, (60, 125, 70), -1)
                cv2.imwrite(str(ip), sh)
                v_rows.append({"catalogNumber": cat, "scientificName": "Packera anonyma", "image_path": str(ip)})
            crash_p = img_dir / "NCU_CRASH.webp"
            PILImage.fromarray(np.full((300, 300, 3), 240, dtype=np.uint8)).save(crash_p, format="WEBP", quality=90)
            v_csv, v_crash_csv = tp / "batch_v.csv", tp / "crash_v.csv"
            pd.DataFrame(v_rows).to_csv(v_csv, index=False)
            pd.DataFrame([v_rows[0], {"catalogNumber": "NCU_CRASH", "scientificName": "Packera aurea", "image_path": str(crash_p)}]).to_csv(v_crash_csv, index=False)

            lm = np.zeros((150, 110), dtype=np.uint8)
            cv2.ellipse(lm, (55, 70), (32, 48), 0.0, 0, 360, 255, -1)
            ren_m = np.zeros((160, 240), dtype=np.uint8)
            cv2.ellipse(ren_m, (120, 80), (110, 70), 0, 0, 360, 255, -1)

            def _batch_builder(_i, sm):
                return [{"image_stem": st, "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": [{"crop_bbox_sheet": (305, 95, 455, 205), "lamina_mask": lm, "oriented_mask": lm, "petiole_length_px": 18.0, "write_h5_ect": True}, {"crop_bbox_sheet": (315, 275, 465, 385), "lamina_mask": lm, "oriented_mask": lm, "petiole_length_px": 18.0, "write_h5_ect": True}]} for st in sm]

            batch_db, seq_db, c_db = clone_template_sqlite(tp / "batch.sqlite"), clone_template_sqlite(tp / "seq.sqlite"), clone_template_sqlite(tp / "c.sqlite")
            with patch.dict(os.environ, {"PLANTMATICS_SKIP_FIGURES": "1"}, clear=False), patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_batch_builder)):
                pb = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tp / "b_out", device="cpu", db_path=batch_db)
                pb.ect_num_dirs = 16
                df_b, fail_b = pb.run()
                ps = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tp / "s_out", device="cpu", db_path=seq_db)
                ps.ect_num_dirs = 16
                orig_pv = ps.process_voucher
                ps.process_voucher = lambda *a, **kw: orig_pv(*a, **kw)  # type: ignore[method-assign]
                df_s, fail_s = ps.run()
                pb.shutdown(); ps.shutdown()

            self.assertTrue(fail_b.empty and fail_s.empty and len(df_b) == 4)
            cmp_cols = ["catalogNumber", "leaf_id", "plant_individual_id", "lm3_gates_pass", "solidity", "archetype_score", "circularity", "extent", "area_px", "area_mm2", "petiole_length_mm", "blade_length_mm"]
            pd.testing.assert_frame_equal(df_b[cmp_cols].reset_index(drop=True), df_s[cmp_cols].reset_index(drop=True))
            with get_db_connection(batch_db, init_schema=False) as conn:
                rows_db = conn.execute("SELECT contour_n_pts, contour_xy_json FROM extracted_leaves").fetchall()
                self.assertTrue(len(rows_db) == 4 and all(int(r["contour_n_pts"]) == 120 and len(json.loads(r["contour_xy_json"])) == 120 for r in rows_db))

            # Macro-basal + calibrated fail persistence + 7-leaf retention + crash isolation
            pipe = SegmentAndExtractPipeline(vouchers_csv=v_crash_csv, model_weights=Path("models/dummy.pth"), output_dir=tp / "c_out", device="cpu", db_path=c_db, wave_size=1)
            try:
                self.assertEqual((pipe.ect_num_dirs, pipe.ect_num_thetas, pipe.use_cf_predicted_by_mp), (360, 32, False))
                pipe.ect_num_dirs = 16
                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm": 118.0, "cf_source": "measured_from_ruler", "leaves": []}])):
                    f_recs, f_rec = pipe.process_voucher("NCU_FAIL_CAL", Path(v_rows[0]["image_path"]))
                self.assertTrue(len(f_recs) == 0 and bool(f_rec["is_calibrated_mm"]) and abs(float(f_rec["pixels_per_mm"]) - 11.8) < 1e-3)

                leaves7, exp_fg = [], []
                for idx in range(7):
                    m7 = np.zeros((100, 80), dtype=np.uint8)
                    cv2.ellipse(m7, (40, 48), (22, 32), 0.0, 0, 360, 255, -1)
                    exp_fg.append(int(np.count_nonzero(m7)))
                    pm7 = np.zeros((100, 80), dtype=np.uint8)
                    cv2.line(pm7, (40, 74), (40, 96), 255, thickness=4)
                    leaves7.append({"crop_bbox_sheet": (50 + idx * 70, 80, 150 + idx * 70, 160), "lamina_mask": m7, "oriented_mask": m7, "petiole_mask": pm7, "petiole_length_px": 26.0, "petiole_width_px": 4.5, "write_h5_ect": True})
                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": leaves7}])):
                    r7, fail7 = pipe.process_voucher("NCU_RAW7", Path(v_rows[0]["image_path"]))
                self.assertTrue(fail7 is None and len(r7) == 7 and all(int(np.count_nonzero(cv2.imread(str(r["mask_path"]), cv2.IMREAD_GRAYSCALE) > 0)) == exp_fg[i] and abs(float(r["petiole_length_mm"]) - 2.6) < 0.05 for i, r in enumerate(r7)))

                orig_p = pipe.process_voucher
                with patch.dict(os.environ, {"PLANTMATICS_SKIP_FIGURES": "1"}, clear=False), \
                     patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": [{"crop_bbox_sheet": (120, 90, 280, 330), "lamina_mask": ren_m, "oriented_mask": ren_m, "landmark_meas": {"blade_length_px": 140.0, "blade_width_px": 220.0}, "petiole_width_px": 12.0, "write_h5_ect": True}]}])), \
                     patch.object(pipe, "process_voucher", side_effect=lambda c, p, *a, **kw: (_ for _ in ()).throw(RuntimeError("synthetic corrupt")) if c == "NCU_CRASH" else orig_p(c, p, *a, **kw)):
                    ext_df, fail_df = pipe.run()
                self.assertEqual((len(fail_df), str(fail_df.iloc[0]["failure_reason"]), len(ext_df)), (1, "SEGMENTATION_RUNTIME_ERROR", 1))
                self.assertTrue(float(ext_df.iloc[0]["aspect_ratio"]) < 0.85 and bool(ext_df.iloc[0]["mask_is_upright"]) and float(ext_df.iloc[0]["blade_width_mm"]) > float(ext_df.iloc[0]["blade_length_mm"]))
                with get_db_connection(c_db, init_schema=False) as c_chk:
                    rec_db = load_step02_records_from_db(c_chk, [v_rows[0]["catalogNumber"]])[0][v_rows[0]["catalogNumber"]][0]
                    self.assertTrue(rec_db["mask_is_upright"] and float(rec_db["blade_width_mm"]) > float(rec_db["blade_length_mm"]))
            finally:
                pipe.shutdown()

    def test_multi_image_supplemental_packet_staging_and_rescue_merge(self) -> None:
        """Closed-packet primary scan failing `no_leaves_detected` is rescued by merging `__img2` and `__img3` opened packet scans."""
        with tempfile.TemporaryDirectory() as tmp_d:
            tp = Path(tmp_d)
            raw_d = tp / "raw_vouchers"
            raw_d.mkdir(parents=True)
            sheet = np.full((600, 500, 3), (228, 232, 235), dtype=np.uint8)
            p1, p2, p3 = raw_d / "NCU_PKT.png", raw_d / "NCU_PKT__img2.png", raw_d / "NCU_PKT__img3.png"
            for p_i in (p1, p2, p3):
                cv2.imwrite(str(p_i), sheet)
            _, amap, fails = stage_voucher_inputs_for_lm3([{"catalogNumber": "NCU_PKT", "image_path": str(p1)}], tp / "lm3_w", project_root=tp)
            self.assertEqual((len(fails), sorted(amap.keys())), (0, ["NCU_PKT", "NCU_PKT_supp2", "NCU_PKT_supp3"]))
            self.assertTrue(all("__" not in st for st in amap))

            lm = np.zeros((150, 110), dtype=np.uint8)
            cv2.ellipse(lm, (55, 70), (32, 48), 0, 0, 360, 255, -1)
            def _pkt_builder(_i, sm):
                out = []
                for st in sm:
                    if st == "NCU_PKT":
                        out.append({"image_stem": st, "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": []})
                    else:
                        out.append({"image_stem": st, "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": [{"crop_bbox_sheet": (260, 120, 410, 230), "lamina_mask": lm, "oriented_mask": lm, "petiole_length_px": 18.0, "write_h5_ect": True}, {"crop_bbox_sheet": (270, 200, 420, 310), "lamina_mask": lm, "oriented_mask": lm, "petiole_length_px": 20.0, "write_h5_ect": True}]})
                return out

            v_csv = tp / "pkt_v.csv"
            pd.DataFrame([{"catalogNumber": "NCU_PKT", "scientificName": "Packera paupercula", "image_path": str(p1)}]).to_csv(v_csv, index=False)
            pkt_db = clone_template_sqlite(tp / "pkt.sqlite")
            with patch.dict(os.environ, {"PLANTMATICS_SKIP_FIGURES": "1"}, clear=False), patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_pkt_builder)):
                pipe = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tp / "out_d", device="cpu", db_path=pkt_db)
                pipe.ect_num_dirs = 16
                ext_df, fail_df = pipe.run()
                pipe.shutdown()
            self.assertTrue(fail_df.empty and len(ext_df) == 4)
            self.assertEqual(sorted(int(x) for x in ext_df["leaf_id"]), [1, 2, 3, 4])
            self.assertEqual(len({int(x) for x in ext_df["plant_individual_id"]}), 1)
            self.assertEqual(len({str(p) for p in ext_df["contour_path"]}), 4)
            with get_db_connection(pkt_db, init_schema=False) as conn:
                n_el = int(conn.execute("SELECT COUNT(*) FROM extracted_leaves WHERE catalogNumber='NCU_PKT'").fetchone()[0])
                qcs = str(conn.execute("SELECT qc_status FROM vouchers WHERE catalogNumber='NCU_PKT'").fetchone()[0])
                self.assertEqual((n_el, qcs), (4, "PASS"))


if __name__ == "__main__":
    unittest.main()
