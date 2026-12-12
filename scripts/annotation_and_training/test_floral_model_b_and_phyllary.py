#!/usr/bin/env python3
"""Unit tests for Model B chirality canonicalization, canonical phyllary zone photometry, and A+B backfill."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import torch

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_floral_model_b_arch import (
    ConvNeXtFloralPoseNet,
    canonicalize_involucre_chirality,
    extract_canonical_involucre_phyllary_traits,
    predict_pose_tta4_with_conf,
)
from scripts.annotation_and_training.backfill_floral_model_ab import (
    summarize_model_a_voucher_phenology,
    summarize_model_b_voucher_traits,
)


class TestFloralModelBAndPhyllary(unittest.TestCase):
    """Verify Model B geometric chirality, canonical warped phyllary traits, and A+B voucher aggregation."""

    def test_chirality_canonicalization_upright_and_nodding(self) -> None:
        # Upright head: base=(50,90), left=(30,30), right=(70,30), tip=(50,20)
        up = np.asarray([[50, 90, 2], [30, 30, 2], [70, 30, 2], [50, 20, 2], [50, 5, 2]], dtype=np.float32)
        c_up = canonicalize_involucre_chirality(up)
        np.testing.assert_allclose(c_up[1, :2], [30, 30])
        np.testing.assert_allclose(c_up[2, :2], [70, 30])

        # Upside-down nodding head where human clicked image-left (30,70) as left_rim instead of anatomical-left (70,70)
        down_swapped = np.asarray([[50, 10, 2], [30, 70, 2], [70, 70, 2], [50, 80, 2], [0, 0, 0]], dtype=np.float32)
        c_down = canonicalize_involucre_chirality(down_swapped)
        np.testing.assert_allclose(c_down[1, :2], [70, 70])
        np.testing.assert_allclose(c_down[2, :2], [30, 70])

    def test_canonical_warped_phyllary_melanism_and_base_wool_rotation_invariant(self) -> None:
        # Build synthetic upright involucre on paper: dark purple/black tips, green mid, bright white woolly base
        img = np.full((160, 160, 3), (235, 240, 242), dtype=np.uint8)
        # Green mid-involucre body (BGR)
        img[45:125, 55:105] = (45, 115, 55)
        # Dark purple-black tips (top 25% of involucre: y=45..66)
        img[45:66, 55:105] = (50, 20, 75)
        # Bright desaturated white wool at base (y=105..125)
        img[105:125, 55:105] = (210, 215, 218)

        pts_up = np.asarray([[80, 125], [55, 45], [105, 45], [80, 45], [80, 20]], dtype=np.float32)
        tr_up, patch = extract_canonical_involucre_phyllary_traits(img, pts_up, pixels_per_mm=12.0, return_patch=True)
        self.assertIsNotNone(patch)
        self.assertGreater(tr_up["phyllary_tip_melanism_l"], 15.0)
        self.assertGreater(tr_up["phyllary_tip_melanism_a"], 15.0)
        self.assertGreater(tr_up["involucre_base_wool_l"], 25.0)
        self.assertGreater(tr_up["involucre_base_wool_c"], 20.0)

        # Rotate image & points 180 degrees -> extracted traits must remain identical!
        img_rot = cv2.rotate(img, cv2.ROTATE_180)
        pts_rot = np.asarray([[159 - x, 159 - y] for x, y in pts_up], dtype=np.float32)
        tr_rot, _ = extract_canonical_involucre_phyllary_traits(img_rot, pts_rot, pixels_per_mm=12.0)
        self.assertAlmostEqual(tr_up["phyllary_tip_melanism_l"], tr_rot["phyllary_tip_melanism_l"], delta=1.5)
        self.assertAlmostEqual(tr_up["involucre_base_wool_l"], tr_rot["involucre_base_wool_l"], delta=1.5)

    def test_phyllary_apex_acuteness_separates_acuminate_vs_obtuse_tips(self) -> None:
        pts_up = np.asarray([[80, 125], [50, 45], [110, 45], [80, 45], [80, 20]], dtype=np.float32)
        # Blunt/obtuse tips (P. millefolia style): flat/gently rounded horizontal dark-green rim against yellow florets
        img_obt = np.full((160, 160, 3), (40, 215, 240), dtype=np.uint8)  # yellow florets above rim
        img_obt[47:125, 50:110] = (45, 110, 50)
        tr_obt, _ = extract_canonical_involucre_phyllary_traits(img_obt, pts_up, pixels_per_mm=12.0)

        # Steep acuminate tips (P. dubia/anonyma style): narrow pointed triangular phyllary spikes into yellow florets
        img_acu = np.full((160, 160, 3), (40, 215, 240), dtype=np.uint8)
        img_acu[68:125, 50:110] = (45, 110, 50)
        for cx in (57, 69, 81, 93, 103):
            tri = np.asarray([[cx - 5, 68], [cx + 5, 68], [cx, 44]], dtype=np.int32)
            cv2.fillPoly(img_acu, [tri], (45, 110, 50))
        tr_acu, _ = extract_canonical_involucre_phyllary_traits(img_acu, pts_up, pixels_per_mm=12.0)

        self.assertGreater(tr_acu["phyllary_apex_acuteness"], tr_obt["phyllary_apex_acuteness"] + 0.35)

    def test_tta_with_conf_shapes_and_bounds(self) -> None:
        m = ConvNeXtFloralPoseNet(num_kpts=5, pretrained=False).eval()
        x = torch.randn(2, 3, 128, 128)
        for n_tta in (2, 4):
            c, r, cf = predict_pose_tta4_with_conf(m, x, torch.device("cpu"), n_tta=n_tta)
            self.assertEqual(c.shape, (2, 5, 2))
            self.assertEqual(r.shape, (2,))
            self.assertEqual(cf.shape, (2, 5))
            self.assertTrue((cf > 0.0).all() and (cf <= 1.001).all())

    def test_backfill_phenology_and_occlusion_filtered_pose_aggregation(self) -> None:
        ma = pd.DataFrame([
            {"catalogNumber": "V1", "species_standardized": "Packera aurea", "pred_class": "anthesis_lateral", "pred_conf": 0.90},
            {"catalogNumber": "V1", "species_standardized": "Packera aurea", "pred_class": "anthesis_lateral", "pred_conf": 0.85},
            {"catalogNumber": "V1", "species_standardized": "Packera aurea", "pred_class": "fruiting_pappus", "pred_conf": 0.80},
            {"catalogNumber": "V1", "species_standardized": "Packera aurea", "pred_class": "not_single_head", "pred_conf": 0.95},
            {"catalogNumber": "V2", "species_standardized": "Packera pauciflora", "pred_class": "late_anthesis_senescent", "pred_conf": 0.72},
            {"catalogNumber": "V2", "species_standardized": "Packera pauciflora", "pred_class": "bud", "pred_conf": 0.75},
        ])
        ph = summarize_model_a_voucher_phenology(ma, {"V1": "Packera aurea", "V2": "Packera pauciflora"}, discoid_include_late=True)
        self.assertEqual(ph["V1"]["total_capitula"], 3)
        self.assertEqual(ph["V1"]["is_verified_anthesis"], 1)
        self.assertEqual(ph["V1"]["voucher_phenological_state"], "anthesis")
        # Discoid P. pauciflora open head (late_anthesis_senescent) counts as active anthesis
        self.assertEqual(ph["V2"]["is_verified_anthesis"], 1)

        mb = pd.DataFrame([
            # Clean unoccluded radiate head
            {"catalogNumber": "V1", "pred_class": "anthesis_lateral", "pred_conf": 0.92, "v_cal": 1, "kpt_conf_min": 0.88, "kpt_spread_mm": 0.18, "has_ray_prob": 0.95,
             "involucre_height_px": 80.0, "involucre_width_px": 60.0, "involucre_height_mm": 6.4, "involucre_width_mm": 4.8, "AR_inv": 1.33,
             "ray_length_mm": 7.2, "ray_corona_protrusion": 1.125, "phyllary_tip_melanism_l": 14.0, "phyllary_tip_melanism_a": 5.0,
             "involucre_base_wool_l": -1.0, "involucre_base_wool_c": 2.0, "phyllary_ridge_freq_per_mm": 1.2},
            # Occluded high-spread outlier head (must be dropped!)
            {"catalogNumber": "V1", "pred_class": "anthesis_lateral", "pred_conf": 0.85, "v_cal": 1, "kpt_conf_min": 0.35, "kpt_spread_mm": 1.90, "has_ray_prob": 0.10,
             "involucre_height_px": 180.0, "involucre_width_px": 150.0, "involucre_height_mm": 14.4, "involucre_width_mm": 12.0, "AR_inv": 1.20,
             "ray_length_mm": np.nan, "ray_corona_protrusion": np.nan, "phyllary_tip_melanism_l": -20.0, "phyllary_tip_melanism_a": 0.0,
             "involucre_base_wool_l": 0.0, "involucre_base_wool_c": 0.0, "phyllary_ridge_freq_per_mm": 0.5},
            # Clean bud (contributes involucre size, NOT radiate_head_fraction!)
            {"catalogNumber": "V1", "pred_class": "bud", "pred_conf": 0.90, "v_cal": 1, "kpt_conf_min": 0.82, "kpt_spread_mm": 0.25, "has_ray_prob": 0.05,
             "involucre_height_px": 75.0, "involucre_width_px": 56.0, "involucre_height_mm": 6.0, "involucre_width_mm": 4.5, "AR_inv": 1.33,
             "ray_length_mm": np.nan, "ray_corona_protrusion": np.nan, "phyllary_tip_melanism_l": 13.0, "phyllary_tip_melanism_a": 4.5,
             "involucre_base_wool_l": -1.2, "involucre_base_wool_c": 1.8, "phyllary_ridge_freq_per_mm": 1.1},
        ])
        pm = summarize_model_b_voucher_traits(mb)
        self.assertEqual(pm["V1"]["n_model_b_clean_heads"], 2)
        self.assertAlmostEqual(pm["V1"]["involucre_height_mm"], 6.4, delta=0.45)
        self.assertAlmostEqual(pm["V1"]["AR_inv"], 1.33, places=2)
        self.assertAlmostEqual(pm["V1"]["phyllary_tip_melanism_l"], 14.0, places=1)


if __name__ == "__main__":
    unittest.main()
