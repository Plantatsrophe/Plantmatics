#!/usr/bin/env python3
"""
Step 02 scientific hygiene and vision invariants test suite:
  1. Shape-decoupled anatomical leaf_zone classification.
  2. Tightened cluster_plant_individuals rosette reach and mask bridging.
  3. Millimeter-calibrated CIELAB lamina photometry invariance and delta b*.
  4. Native LeafMachine3 SQLite scale unscaling (`work_scale`) and `mp_estimated` honesty.
  5. Corymbose `*_MANY` head counting and nodding/aged-ochre capitulum phenology.
  6. Read-only enclosed interlobe void measurement, `< 12%` `UNet++` archival tag screening, and `save_debug_crops` gating.
"""

from __future__ import annotations

import importlib
import math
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

from scripts.tests._lm3_native_test_helpers import make_mock_machine3_executor, seed_lm3_sqlite_and_assets
from scripts.vision.capitulum_phenology_classifier import HEAD_ANTHESIS, HEAD_BUD, classify_single_capitulum
from scripts.vision.leaf_geometry_utils import export_standardized_contour
from scripts.vision.lm3_compat import _ensure_ect_module_loaded, compute_leaf_ect_descriptor
from scripts.vision.lm3_data_loader import DetectedInstance
from scripts.vision.organ_crown_metrics import classify_leaf_zone_anatomical, cluster_plant_individuals
from scripts.vision.step02_leaf_traits_utils import measure_enclosed_interlobe_void_frac
from scripts.vision.step02_lm3_db_parceler import parcel_lm3_project_db
from scripts.vision.step02_photometry_corymb_utils import compute_calibrated_blade_photometry


def _make_flowering_head_crop(corolla_hsv: tuple[int, int, int]) -> np.ndarray:
    img = np.full((120, 120, 3), 240, dtype=np.uint8)
    cv2.rectangle(img, (40, 60), (80, 108), color=(35, 95, 30), thickness=-1)
    hsv_px = np.uint8([[list(corolla_hsv)]])
    rgb_col = tuple(int(c) for c in cv2.cvtColor(hsv_px, cv2.COLOR_HSV2RGB)[0, 0])
    cv2.circle(img, (60, 38), 28, color=rgb_col, thickness=-1)
    return img


def _run_native_mocked_voucher(
    tmp_dir: Path,
    catalog_number: str,
    sheet: np.ndarray,
    plant_dets: list,
    save_debug_crops: bool = False,
) -> tuple[object, list[Path]]:
    img_p = tmp_dir / f"{catalog_number}.png"
    cv2.imwrite(str(img_p), sheet)
    v_csv = tmp_dir / f"{catalog_number}_vouchers.csv"
    pd.DataFrame([{"catalogNumber": catalog_number, "image_path": str(img_p)}]).to_csv(v_csv, index=False)

    pipe = SegmentAndExtractPipeline(
        vouchers_csv=v_csv,
        model_weights=Path("models/dummy.pth"),
        output_dir=tmp_dir / "data",
        device="cpu",
        force=True,
        save_debug_crops=save_debug_crops,
    )
    leaf_m = np.zeros((240, 200), dtype=np.uint8)
    cv2.ellipse(leaf_m, (100, 120), (52, 92), 0, 0, 360, 255, -1)

    def _builder(_inp: Path, stem_map: dict):
        st = next(iter(stem_map.keys()))
        return [{
            "image_stem": st,
            "orig_h": sheet.shape[0],
            "orig_w": sheet.shape[1],
            "work_scale": 1.0,
            "plant_detections": plant_dets,
            "leaves": [{"crop_bbox_sheet": (320, 220, 560, 420), "lamina_mask": leaf_m, "oriented_mask": leaf_m}],
        }]

    try:
        with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_builder)):
            bundle = pipe.process_voucher(catalog_number, img_p, _return_bundle=True)
        patches = list(pipe.capitula_patches_dir.glob("*.jpg"))
        return bundle, patches
    finally:
        pipe.shutdown()


class TestStep02VisionHygiene(unittest.TestCase):
    """Focused verification of the 6 Step 02 scientific and visual hygiene invariants."""

    def test_shape_decoupled_leaf_zone_anatomical(self) -> None:
        caps, roots = [(200, 480, 250, 520)], [(2000, 480, 2080, 520)]
        leaves = [
            {
                "leaf_id": 1, "plant_individual_id": 0,
                "p_petiole_tip": (495.0, 1995.0), "p_base_sheet": (480.0, 1980.0), "p_apex_sheet": (415.0, 1915.0),
                "blade_length_px": 92.0, "aspect_ratio": 4.6, "area_px": 450.0, "has_petiole_mask": True, "petiole_length_px": 21.0,
            },
            {
                "leaf_id": 2, "plant_individual_id": 0,
                "p_petiole_tip": (505.0, 1995.0), "p_base_sheet": (520.0, 1980.0), "p_apex_sheet": (585.0, 1915.0),
                "blade_length_px": 92.0, "aspect_ratio": 4.6, "area_px": 450.0, "has_petiole_mask": True, "petiole_length_px": 21.0,
            },
            {
                "leaf_id": 3, "plant_individual_id": 0,
                "p_petiole_tip": (500.0, 2010.0), "p_base_sheet": (500.0, 2030.0), "p_apex_sheet": (500.0, 2120.0),
                "blade_length_px": 90.0, "aspect_ratio": 4.6, "area_px": 450.0, "has_petiole_mask": True, "petiole_length_px": 20.0,
            },
            {
                "leaf_id": 4, "plant_individual_id": 0,
                "p_petiole_tip": (500.0, 1432.0), "p_base_sheet": (518.0, 1420.0), "p_apex_sheet": (590.0, 1365.0),
                "blade_length_px": 90.0, "aspect_ratio": 3.4, "area_px": 780.0, "has_petiole_mask": True, "petiole_length_px": 22.0,
            },
        ]
        zones = classify_leaf_zone_anatomical(leaves, crowns_by_pid={0: (500.0, 2000.0)}, capitula_detections=caps, root_boxes=roots)
        for lid in (1, 2, 3):
            self.assertEqual(zones[lid]["leaf_zone"], "basal")
        self.assertEqual(zones[4]["leaf_zone"], "cauline")

        sessile_stem = [
            {
                "leaf_id": 10 + i, "plant_individual_id": 0,
                "p_base_sheet": (500.0, float(y_pos)), "p_apex_sheet": (565.0, float(y_pos - 60)),
                "blade_length_px": 88.0, "aspect_ratio": 2.8, "has_petiole_mask": False,
            }
            for i, y_pos in enumerate((950, 720, 500))
        ]
        zones_sessile = classify_leaf_zone_anatomical(sessile_stem, capitula_detections=caps, root_boxes=[])
        for lid in (10, 11, 12):
            self.assertEqual(zones_sessile[lid]["leaf_zone"], "cauline")

    def test_tightened_cluster_plant_individuals_and_mask_bridge(self) -> None:
        dummy = np.ones((12, 12), dtype=np.uint8)
        b1 = DetectedInstance("PKT1", 1, (2400, 400, 2500, 500), dummy, 0.95, 0)
        b2 = DetectedInstance("PKT1", 2, (2420, 460, 2520, 560), dummy, 0.94, 0)
        pkt_cal = DetectedInstance("PKT1", 3, (2410, 1630, 2510, 1730), dummy, 0.91, 0)

        out_cal = cluster_plant_individuals([b1, b2, pkt_cal], 2600, 3000, pixels_per_mm=10.0)
        self.assertEqual([inst.plant_individual_id for inst in out_cal], [0, 0, 1])

        pkt_uncal = DetectedInstance("PKT2", 3, (2410, 1270, 2510, 1370), dummy, 0.91, 0)
        out_uncal = cluster_plant_individuals([b1, b2, pkt_uncal], 2600, 3000, pixels_per_mm=None)
        self.assertEqual([inst.plant_individual_id for inst in out_uncal], [0, 0, 1])

        spec_mask = np.zeros((3000, 2600), dtype=np.uint8)
        cv2.line(spec_mask, (480, 2460), (1680, 2460), 255, thickness=16)
        out_bridged = cluster_plant_individuals([b1, b2, pkt_cal], 2600, 3000, specimen_mask=spec_mask, pixels_per_mm=10.0)
        self.assertEqual([inst.plant_individual_id for inst in out_bridged], [0, 0, 0])

    def test_physical_mm_photometry_invariance_and_b_delta(self) -> None:
        rng = np.random.default_rng(7)
        sheet_10 = np.full((320, 480, 3), (236, 236, 236), dtype=np.uint8)
        mask_10 = np.zeros((160, 160), dtype=np.uint8)
        cv2.circle(mask_10, (80, 80), 62, 255, -1)

        sheet_glab = sheet_10.copy()
        glab_tex = np.clip(64.0 + rng.normal(0.0, 1.8, size=(160, 160, 1)), 40, 90).astype(np.uint8)
        glab_bgr = np.concatenate([glab_tex - 16, glab_tex + 8, glab_tex + 4], axis=2)
        sheet_glab[80:240, 40:200][mask_10 > 0] = glab_bgr[mask_10 > 0]

        sheet_tom = sheet_10.copy()
        wool_hi = rng.normal(0.0, 28.0, size=(100, 100)).astype(np.float32)
        wool_10 = cv2.resize(wool_hi, (160, 160), interpolation=cv2.INTER_AREA)
        tom_lum = np.clip(170.0 + wool_10, 92.0, 224.0).astype(np.uint8)
        sheet_tom[80:240, 40:200][mask_10 > 0] = np.stack([tom_lum, tom_lum, tom_lum], axis=2)[mask_10 > 0]

        sheet_brown = sheet_10.copy()
        sheet_brown[80:240, 40:200][mask_10 > 0] = (55, 138, 178)

        m_glab_10 = compute_calibrated_blade_photometry(sheet_glab, mask_10, (40, 80), pixels_per_mm=10.0)
        m_tom_10 = compute_calibrated_blade_photometry(sheet_tom, mask_10, (40, 80), pixels_per_mm=10.0)
        m_brown_10 = compute_calibrated_blade_photometry(sheet_brown, mask_10, (40, 80), pixels_per_mm=10.0)

        self.assertGreater(m_tom_10["blade_cie_l_norm"], m_glab_10["blade_cie_l_norm"] + 0.25)
        self.assertGreater(m_tom_10["blade_cie_l_sd"], m_glab_10["blade_cie_l_sd"] * 2.5)
        self.assertGreaterEqual(m_brown_10["blade_cie_b_delta"], 8.0)

        mask_25 = cv2.resize(mask_10, None, fx=2.5, fy=2.5, interpolation=cv2.INTER_NEAREST)
        sheet_glab_25 = cv2.resize(sheet_glab, None, fx=2.5, fy=2.5, interpolation=cv2.INTER_LINEAR)
        sheet_tom_25 = cv2.resize(sheet_tom, None, fx=2.5, fy=2.5, interpolation=cv2.INTER_LINEAR)
        m_glab_25 = compute_calibrated_blade_photometry(sheet_glab_25, mask_25, (100, 200), pixels_per_mm=25.0)
        m_tom_25 = compute_calibrated_blade_photometry(sheet_tom_25, mask_25, (100, 200), pixels_per_mm=25.0)

        self.assertLessEqual(abs(m_glab_10["blade_cie_l_norm"] - m_glab_25["blade_cie_l_norm"]), 0.05)
        self.assertLessEqual(abs(m_tom_10["blade_cie_l_norm"] - m_tom_25["blade_cie_l_norm"]), 0.05)
        max_tom_sd = max(m_tom_10["blade_cie_l_sd"], m_tom_25["blade_cie_l_sd"], 1e-6)
        self.assertLessEqual(abs(m_tom_10["blade_cie_l_sd"] - m_tom_25["blade_cie_l_sd"]) / max_tom_sd, 0.25)

    def test_native_lm3_work_scale_ruler_vs_mp_prior_and_unet_tag_screening(self) -> None:
        """Verify parcel_lm3_project_db unscales `cf_px_per_cm` by `work_scale`, keeps `predicted_from_megapixels` uncalibrated, and flags `< 12%` UNet++ label artifacts."""
        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            img_cal = tmp_p / "NCU_CAL.png"
            img_mp = tmp_p / "NCU_MP.png"
            sheet = np.full((1000, 800, 3), 236, dtype=np.uint8)
            cv2.imwrite(str(img_cal), sheet)
            cv2.imwrite(str(img_mp), sheet)

            leaf_m = np.zeros((160, 120), dtype=np.uint8)
            cv2.ellipse(leaf_m, (60, 80), (35, 60), 0, 0, 360, 255, -1)
            # Plant specimen_mask covers leaf 1 at (200..360, 100..220), while leaf 2 at (750..910, 550..670) has 0% UNet++ plant overlap (archival label!)
            sm_sheet = np.zeros((1000, 800), dtype=np.uint8)
            sm_sheet[200:360, 100:220] = 255

            db_p, rep_dir = seed_lm3_sqlite_and_assets(
                tmp_p / "lm3_w",
                [
                    {
                        "image_stem": "NCU_CAL",
                        "orig_h": 2000, "orig_w": 1600,
                        "work_scale": 0.5,
                        "cf_px_per_cm": 60.0,  # 6.0 px/mm in 0.5x working frame -> 12.0 px/mm in native frame!
                        "cf_source": "measured_from_ruler",
                        "specimen_mask": sm_sheet,
                        "archival_detections": [((740, 540, 920, 680), "Label", 0.95)],
                        "leaves": [
                            {"crop_bbox_sheet": (200, 100, 360, 220), "lamina_mask": leaf_m, "oriented_mask": leaf_m},
                            {"crop_bbox_sheet": (750, 550, 910, 670), "lamina_mask": leaf_m, "oriented_mask": leaf_m},
                        ],
                    },
                    {
                        "image_stem": "NCU_MP",
                        "orig_h": 1000, "orig_w": 800,
                        "work_scale": 1.0,
                        "cf_px_per_cm_predicted_by_mp": 85.0,
                        "cf_source": "predicted_from_megapixels",
                        "leaves": [{"crop_bbox_sheet": (200, 100, 360, 220), "lamina_mask": leaf_m, "oriented_mask": leaf_m}],
                    },
                ],
            )
            stem_meta = {
                "NCU_CAL": {"catalogNumber": "NCU_CAL", "image_path": str(img_cal), "taxon": "Packera aurea"},
                "NCU_MP": {"catalogNumber": "NCU_MP", "image_path": str(img_mp), "taxon": "Packera aurea"},
            }
            parceled, fails = parcel_lm3_project_db(db_p, rep_dir, stem_meta, tmp_p / "out_data")
            self.assertEqual(fails, [])
            self.assertTrue(parceled["NCU_CAL"]["is_calibrated_mm"])
            self.assertAlmostEqual(float(parceled["NCU_CAL"]["pixels_per_mm"]), 12.0, places=4)
            self.assertFalse(parceled["NCU_MP"]["is_calibrated_mm"])
            self.assertAlmostEqual(float(parceled["NCU_MP"]["pixels_per_mm"]), 8.5, places=4)

            v_csv = tmp_p / "v.csv"
            pd.DataFrame([{"catalogNumber": "NCU_CAL", "image_path": str(img_cal)}]).to_csv(v_csv, index=False)
            pipe = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tmp_p / "out_data", device="cpu")
            bnd_cal = step02.assemble_packera_voucher_readout(pipe, parceled["NCU_CAL"])
            self.assertEqual(len(bnd_cal.extracted_records), 2)
            self.assertTrue(bnd_cal.extracted_records[0]["efa_qc_pass"])
            self.assertFalse(bnd_cal.extracted_records[1]["efa_qc_pass"])
            self.assertIn("NON_PLANT_ARCHIVAL_ARTIFACT", bnd_cal.extracted_records[1]["qc_flag_reason"])

    def test_corymb_many_head_counting_and_aged_nodding_phenology(self) -> None:
        sheet = np.full((1000, 800, 3), 235, dtype=np.uint8)
        sheet[60:220, 260:460] = (30, 175, 215)
        p_dets = [((60, 260, 220, 460), 0.91, 5, "Flower_MANY")]
        with tempfile.TemporaryDirectory() as tmp_d:
            bundle, _ = _run_native_mocked_voucher(Path(tmp_d), "NCU_MANY", sheet, p_dets, save_debug_crops=False)

        self.assertIsNotNone(bundle.repro_record)
        self.assertIsNotNone(bundle.pheno_record)
        self.assertGreaterEqual(int(bundle.repro_record["capitula_count"]), 2)
        self.assertGreaterEqual(int(bundle.pheno_record["total_capitula"]), 2)
        self.assertTrue(pd.isna(bundle.repro_record["involucre_height_mm"]))
        self.assertTrue(pd.isna(bundle.repro_record["involucre_width_mm"]))

        nodding_rgb = cv2.rotate(_make_flowering_head_crop((15, 153, 217)), cv2.ROTATE_180)
        self.assertEqual(classify_single_capitulum(nodding_rgb)["head_state"], HEAD_ANTHESIS)

        ochre_rgb = _make_flowering_head_crop((14, 61, 179))
        res_ochre = classify_single_capitulum(ochre_rgb, class_id=4)
        self.assertEqual(res_ochre["head_state"], HEAD_ANTHESIS)
        self.assertTrue(res_ochre["has_aged_ochre_corollas"])
        res_bud = classify_single_capitulum(ochre_rgb, class_id=6)
        self.assertEqual(res_bud["head_state"], HEAD_BUD)
        self.assertFalse(res_bud["has_aged_ochre_corollas"])

    def test_sinus_bridge_efa_ect_parity_and_debug_crop_gate(self) -> None:
        mask_u8 = np.zeros((160, 160), dtype=np.uint8)
        cv2.ellipse(mask_u8, (80, 80), (45, 58), 0, 0, 360, 255, -1)
        mask_u8[68:92, 82:128] = 0
        mask_u8[68:92, 118:120] = 255
        orig_copy = mask_u8.copy()

        evf = measure_enclosed_interlobe_void_frac(mask_u8)
        self.assertTrue(np.array_equal(mask_u8, orig_copy))
        self.assertGreater(evf, 0.020)

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            csv_path, coords = export_standardized_contour(
                mask_u8, "TEST_SINUS", 1, tmp_p / "data", return_coords=True, already_oriented=True,
            )
            self.assertTrue(Path(csv_path).is_file())
            self.assertEqual(len(coords), 120)

            _ensure_ect_module_loaded()
            if "ect" in sys.modules:
                ect_uncut = compute_leaf_ect_descriptor(mask_u8, num_dirs=360, num_thresh=32, already_oriented=True)
                self.assertIsNotNone(ect_uncut)
                self.assertEqual(ect_uncut.shape, (32, 360))

            sheet = np.full((1000, 800, 3), 235, dtype=np.uint8)
            sheet[60:180, 310:410] = (20, 200, 240)
            p_dets = [((60, 310, 180, 410), 0.92, 4, "Flower_ONE")]
            _, patches = _run_native_mocked_voucher(tmp_p, "NCU_NOCROP", sheet, p_dets, save_debug_crops=False)
            self.assertEqual(patches, [])

    def test_step02_sinus_lobe_phyllary_melanism_root_corymb_and_acuity(self) -> None:
        """Verify CPU sinus/lobe, exposure-invariant phyllary tip melanism, root habit, corymb, and sheet optical acuity extractors."""
        from scripts.vision.step02_botanical_extractors import (
            extract_capitulum_ray_and_phyllary_metrics,
            extract_leaf_sinus_and_lobe_traits,
            extract_root_habit_and_corymb_geometry,
        )
        from scripts.vision.step02_leaf_traits_utils import evaluate_leaf_damage_and_fold_qc
        from scripts.vision.step02_vestiture_resolution_gate import compute_sheet_optical_acuity

        pinn = np.zeros((220, 160), dtype=np.uint8)
        cv2.rectangle(pinn, (75, 20), (85, 200), 255, -1)
        for yy in (45, 85, 125, 165):
            cv2.ellipse(pinn, (48, yy), (30, 10), 0, 0, 360, 255, -1)
            cv2.ellipse(pinn, (112, yy + 6), (30, 10), 0, 0, 360, 255, -1)
        sl = extract_leaf_sinus_and_lobe_traits(pinn, pixels_per_mm=10.0, is_calibrated_mm=True)
        self.assertGreater(sl["sinus_indentation_ratio"], 0.25)
        self.assertGreaterEqual(int(sl["lateral_lobe_count"]), 3)
        qc_multi = evaluate_leaf_damage_and_fold_qc(
            oriented_mask_u8=pinn, solidity=0.52, bilateral_dice=0.74, si_a=0.18,
            lm3_gates_pass=False, n_lamina_components=2, enclosed_void_frac=0.05,
            blade_length_mm=35.0, is_calibrated_mm=True,
        )
        self.assertFalse(qc_multi["efa_qc_pass"])
        self.assertTrue(qc_multi["ect_qc_pass"])

        def _make_head(dark_tip: bool, bright_shift: int = 0) -> np.ndarray:
            img = np.full((128, 128, 3), np.clip(235 + bright_shift, 0, 255), dtype=np.uint8)
            cv2.circle(img, (64, 72), 24, (50, 115, 65), -1)
            if dark_tip:
                cv2.rectangle(img, (44, 52), (84, 66), (25, 22, 35), -1)
            if bright_shift != 0:
                img = np.clip(img.astype(np.int32) + bright_shift, 0, 255).astype(np.uint8)
            return img

        m_dark = extract_capitulum_ray_and_phyllary_metrics(_make_head(True, 0))
        m_plain = extract_capitulum_ray_and_phyllary_metrics(_make_head(False, 0))
        m_hi = extract_capitulum_ray_and_phyllary_metrics(_make_head(True, 18))
        self.assertGreater(m_dark["phyllary_tip_melanism_l"], m_plain["phyllary_tip_melanism_l"] + 10.0)
        self.assertLess(abs(m_dark["phyllary_tip_melanism_l"] - m_hi["phyllary_tip_melanism_l"]), 8.0)

        creep = extract_root_habit_and_corymb_geometry(
            root_boxes_yxyx=[(400, 100, 440, 380)],
            flower_boxes_yxyx=[(50, 120, 90, 160), (55, 200, 95, 240), (52, 280, 92, 320)],
            crown_xy=(220.0, 390.0), pixels_per_mm=10.0, is_calibrated_mm=True, n_rosette_shoots=3,
        )
        tap = extract_root_habit_and_corymb_geometry(
            root_boxes_yxyx=[(400, 200, 560, 240)],
            flower_boxes_yxyx=[(40, 180, 80, 220), (140, 210, 180, 250)],
            crown_xy=(220.0, 390.0), pixels_per_mm=10.0, is_calibrated_mm=True, n_rosette_shoots=1,
        )
        self.assertGreater(creep["root_spread_ar"], tap["root_spread_ar"] * 3.0)
        self.assertGreater(creep["stolon_bridge_score"], tap["stolon_bridge_score"])
        self.assertLess(creep["corymb_flatness_ratio"], tap["corymb_flatness_ratio"])

        sheet_sh = np.full((800, 800, 3), 240, dtype=np.uint8)
        for y0 in range(60, 740, 24):
            cv2.line(sheet_sh, (40, y0), (760, y0), (20, 20, 20), 2)
        ac_sharp = compute_sheet_optical_acuity(sheet_sh, pixels_per_mm=16.0, target_px_per_mm=15.0)
        ac_blur = compute_sheet_optical_acuity(cv2.GaussianBlur(sheet_sh, (9, 9), 2.5), pixels_per_mm=16.0, target_px_per_mm=15.0)
        self.assertTrue(math.isfinite(ac_sharp) and ac_sharp > ac_blur * 5.0)


if __name__ == "__main__":
    unittest.main()
