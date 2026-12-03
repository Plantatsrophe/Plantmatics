#!/usr/bin/env python3
"""Step 02 calibrated blade photometry, bolting scape consolidation, void QC, and damage/fold QC tests."""

from __future__ import annotations

import importlib
import json
import sys
import unittest
from pathlib import Path

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

step02 = importlib.import_module("scripts.pipeline.02_segment_and_extract")
DetectedInstance = step02.DetectedInstance
cluster_plant_individuals = step02.cluster_plant_individuals


class TestStep02PhotometryAndVoidQc(unittest.TestCase):
    """Tests for blade photometry, bolting shoot clustering, enclosed void QC, and fold/damage QC."""

    def test_eroded_blade_cie_l_tomentum_and_paper_strap_masking(self) -> None:
        from scripts.vision.step02_photometry_corymb_utils import compute_calibrated_blade_photometry

        rng = np.random.default_rng(42)
        sheet_bgr = np.full((240, 320, 3), (228, 236, 242), dtype=np.uint8)
        mask = np.zeros((120, 120), dtype=np.uint8)
        cv2.circle(mask, (60, 60), 46, 255, -1)

        sheet_glab = sheet_bgr.copy()
        sub_g = sheet_glab[60:180, 40:160].copy()
        glab_tex = np.clip(68.0 + rng.normal(0.0, 2.0, size=(120, 120, 1)), 40, 95).astype(np.uint8)
        leaf_glab_bgr = np.concatenate([glab_tex - 18, glab_tex + 8, glab_tex + 4], axis=2)
        sub_g[mask > 0] = leaf_glab_bgr[mask > 0]
        sheet_glab[60:180, 40:160] = sub_g

        sheet_glab_strap = sheet_glab.copy()
        sheet_glab_strap[114:124, 40:160] = (232, 238, 243)

        pet_m = np.zeros((120, 120), dtype=np.uint8)
        pet_m[90:108, 52:68] = 255
        hole_m = np.zeros((120, 120), dtype=np.uint8)
        cv2.circle(hole_m, (60, 42), 8, 255, -1)
        sheet_glab_excl = sheet_glab.copy()
        sub_ex = sheet_glab_excl[60:180, 40:160].copy()
        sub_ex[(pet_m > 0) | (hole_m > 0)] = (238, 240, 244)
        sheet_glab_excl[60:180, 40:160] = sub_ex

        sheet_tom = sheet_bgr.copy()
        sub_t = sheet_tom[60:180, 40:160].copy()
        wool_grid = rng.normal(0.0, 26.0, size=(30, 30)).astype(np.float32)
        wool_up = cv2.resize(wool_grid, (120, 120), interpolation=cv2.INTER_CUBIC)
        tom_lum = np.clip(168.0 + wool_up, 95.0, 222.0).astype(np.uint8)
        sub_t[mask > 0] = np.stack([tom_lum, tom_lum, tom_lum], axis=2)[mask > 0]
        sheet_tom[60:180, 40:160] = sub_t

        paper_l = step02.estimate_sheet_paper_cie_l_ref(sheet_glab)
        self.assertGreater(paper_l, 85.0)

        m_glab = compute_calibrated_blade_photometry(sheet_glab, mask, mask_origin=(40, 60), paper_l_ref=paper_l, pixels_per_mm=10.0)
        m_strap = compute_calibrated_blade_photometry(sheet_glab_strap, mask, mask_origin=(40, 60), paper_l_ref=paper_l, pixels_per_mm=10.0)
        m_excl = compute_calibrated_blade_photometry(sheet_glab_excl, mask, mask_origin=(40, 60), paper_l_ref=paper_l, petiole_mask=pet_m, hole_mask=hole_m, pixels_per_mm=10.0)
        m_tom = compute_calibrated_blade_photometry(sheet_tom, mask, mask_origin=(40, 60), paper_l_ref=paper_l, pixels_per_mm=10.0)

        self.assertGreater(m_tom["blade_cie_l_norm"], m_glab["blade_cie_l_norm"] + 0.25)
        self.assertGreater(m_tom["blade_cie_l_sd"], m_glab["blade_cie_l_sd"] * 2.5)
        self.assertAlmostEqual(m_glab["blade_cie_l_norm"], m_strap["blade_cie_l_norm"], delta=0.02)
        self.assertAlmostEqual(m_glab["blade_cie_l_norm"], m_excl["blade_cie_l_norm"], delta=0.02)

    def test_bolting_scape_specimen_mask_and_splayed_leaf_consolidation(self) -> None:
        dummy_mask = np.ones((12, 12), dtype=np.uint8)
        b1 = DetectedInstance(catalog_number="BOLT1", leaf_id=1, bbox=(2500, 860, 2620, 960), mask=dummy_mask, score=0.95, class_id=0)
        b2 = DetectedInstance(catalog_number="BOLT1", leaf_id=2, bbox=(2520, 930, 2640, 1030), mask=dummy_mask, score=0.94, class_id=0)
        c1 = DetectedInstance(catalog_number="BOLT1", leaf_id=3, bbox=(1200, 890, 1300, 970), mask=dummy_mask, score=0.92, class_id=0)
        c2 = DetectedInstance(catalog_number="BOLT1", leaf_id=4, bbox=(1120, 910, 1210, 980), mask=dummy_mask, score=0.91, class_id=0)
        splay = DetectedInstance(catalog_number="BOLT1", leaf_id=5, bbox=(2530, 1200, 2630, 1300), mask=dummy_mask, score=0.89, class_id=0)

        out_single = cluster_plant_individuals([b1, b2, c1, c2, splay], sheet_width=2000, sheet_height=3000)
        self.assertEqual([inst.plant_individual_id for inst in out_single], [0, 0, 0, 0, 0])

        v1 = DetectedInstance(catalog_number="VBENT", leaf_id=1, bbox=(2400, 300, 2520, 420), mask=dummy_mask, score=0.95, class_id=0)
        v2 = DetectedInstance(catalog_number="VBENT", leaf_id=2, bbox=(2420, 360, 2540, 480), mask=dummy_mask, score=0.93, class_id=0)
        v3 = DetectedInstance(catalog_number="VBENT", leaf_id=3, bbox=(900, 1400, 1020, 1520), mask=dummy_mask, score=0.92, class_id=0)
        v4 = DetectedInstance(catalog_number="VBENT", leaf_id=4, bbox=(940, 1450, 1060, 1560), mask=dummy_mask, score=0.90, class_id=0)
        spec_mask = np.zeros((3000, 2000), dtype=np.uint8)
        cv2.line(spec_mask, (390, 2460), (1460, 960), 255, thickness=18)
        out_bridged = cluster_plant_individuals([v1, v2, v3, v4], sheet_width=2000, sheet_height=3000, specimen_mask=spec_mask)
        self.assertEqual([inst.plant_individual_id for inst in out_bridged], [0, 0, 0, 0])

        p0_a = DetectedInstance(catalog_number="TWO_ROOT", leaf_id=1, bbox=(2300, 250, 2420, 360), mask=dummy_mask, score=0.95, class_id=0)
        p0_b = DetectedInstance(catalog_number="TWO_ROOT", leaf_id=2, bbox=(2320, 310, 2440, 420), mask=dummy_mask, score=0.94, class_id=0)
        p1_a = DetectedInstance(catalog_number="TWO_ROOT", leaf_id=3, bbox=(2300, 1480, 2420, 1590), mask=dummy_mask, score=0.93, class_id=0)
        p1_b = DetectedInstance(catalog_number="TWO_ROOT", leaf_id=4, bbox=(2320, 1540, 2440, 1650), mask=dummy_mask, score=0.92, class_id=0)
        roots = [(2460, 280, 2580, 380), (2460, 1510, 2580, 1610)]
        out_two = cluster_plant_individuals([p0_a, p0_b, p1_a, p1_b], sheet_width=2000, sheet_height=3000, root_boxes=roots)
        self.assertEqual([inst.plant_individual_id for inst in out_two], [0, 0, 1, 1])

    def test_working_poly_hole_subtraction_and_void_qc(self) -> None:
        from scripts.vision.leaf_geometry_utils import compute_lm3_shape_metrics
        from scripts.vision.step02_leaf_traits_utils import evaluate_leaf_damage_and_fold_qc, measure_enclosed_interlobe_void_frac
        from scripts.vision.step02_lm3_asset_utils import _decode_working_polys_to_native_crop

        outer_poly = json.dumps([[20, 20], [100, 20], [100, 100], [20, 100]])
        hole_poly = json.dumps([[48, 48], [72, 48], [72, 72], [48, 72]])
        sil_u8, _, _ = _decode_working_polys_to_native_crop([outer_poly], (0.0, 0.0, 120.0, 120.0), 1.0, (120, 120))
        hol_u8, _, _ = _decode_working_polys_to_native_crop([hole_poly], (0.0, 0.0, 120.0, 120.0), 1.0, (120, 120))
        lam_u8 = np.where((sil_u8 > 0) & (hol_u8 == 0), 255, 0).astype(np.uint8)
        self.assertEqual(int(lam_u8[60, 60]), 0)
        self.assertGreater(int(lam_u8[30, 30]), 0)

        broad_mask = np.zeros((140, 140), dtype=np.uint8)
        cv2.ellipse(broad_mask, (70, 70), (44, 54), 0, 0, 360, 255, -1)
        broad_mask[52:88, 54:86] = 0
        orig_copy = broad_mask.copy()

        evf_broad = measure_enclosed_interlobe_void_frac(broad_mask)
        self.assertTrue(np.array_equal(broad_mask, orig_copy))
        self.assertGreater(evf_broad, 0.05)

        hole_m = np.zeros_like(broad_mask)
        hole_m[52:88, 54:86] = 255
        self.assertEqual(measure_enclosed_interlobe_void_frac(broad_mask, hole_mask=hole_m), 0.0)

        filled_ref = broad_mask.copy()
        cv2.ellipse(filled_ref, (70, 70), (44, 54), 0, 0, 360, 255, -1)
        m_void = compute_lm3_shape_metrics(broad_mask)
        m_fill = compute_lm3_shape_metrics(filled_ref)
        self.assertLess(m_void["solidity"], m_fill["solidity"] - 0.08)

        qc_broad = evaluate_leaf_damage_and_fold_qc(
            oriented_mask_u8=broad_mask, solidity=m_void["solidity"], bilateral_dice=0.92,
            si_a=0.02, lm3_gates_pass=True, enclosed_void_frac=evf_broad,
        )
        self.assertFalse(qc_broad["efa_qc_pass"])
        self.assertIn("ENCLOSED_INTERLOBE_VOID", qc_broad["qc_flag_reason"])

    def test_folded_damaged_leaf_qc_gates_and_bilateral_dissection_symmetry(self) -> None:
        from scripts.vision.step02_leaf_traits_utils import evaluate_leaf_damage_and_fold_qc

        ovate = np.zeros((160, 120), dtype=np.uint8)
        cv2.ellipse(ovate, (60, 80), (32, 60), 0, 0, 360, 255, -1)

        r_part = evaluate_leaf_damage_and_fold_qc(ovate, detector_class_id=1, segment_partial_leaves=False)
        self.assertIn("LEAF_PARTIAL_FRAGMENT", r_part["qc_flag_reason"])

        r_clip = evaluate_leaf_damage_and_fold_qc(ovate, is_crop_clipped=True)
        self.assertIn("CROP_BORDER_CLIPPED", r_clip["qc_flag_reason"])

        r_hole = evaluate_leaf_damage_and_fold_qc(ovate, hole_area_frac=0.055)
        self.assertIn("SEVERE_HERBIVORY_HOLES", r_hole["qc_flag_reason"])

        creased = ovate.copy()
        creased[:, :58] = 0
        r_crease = evaluate_leaf_damage_and_fold_qc(creased, solidity=0.93, bilateral_dice=0.82, si_a=0.12, lm3_gates_pass=True)
        self.assertIn("LONGITUDINAL_MARGIN_CREASE", r_crease["qc_flag_reason"])

        bent_kps = {
            "lamina_tip": (60.0, 22.0, 0.92), "midvein_3": (66.0, 48.0, 0.90), "midvein_7": (96.0, 80.0, 0.91),
            "midvein_11": (68.0, 112.0, 0.89), "lamina_base": (60.0, 138.0, 0.93),
        }
        r_bent = evaluate_leaf_damage_and_fold_qc(ovate, keypoints_31=bent_kps, is_geometric_fallback_pose=False)
        self.assertIn("FOLDED_MIDVEIN_TRACE", r_bent["qc_flag_reason"])

        tucked_kps = {"lamina_tip": (60.0, 52.0, 0.88), "midvein_7": (60.0, 95.0, 0.90), "lamina_base": (60.0, 138.0, 0.92)}
        r_tip = evaluate_leaf_damage_and_fold_qc(
            ovate, bilateral_dice=0.76, si_a=0.18,
            oriented_points={"lamina_tip": (60.0, 52.0), "lamina_base": (60.0, 138.0)},
            keypoints_31=tucked_kps, is_geometric_fallback_pose=False,
        )
        self.assertIn("APICAL_TIP_FOLD", r_tip["qc_flag_reason"])

        torn_one_side = np.zeros((180, 140), dtype=np.uint8)
        for y_r in range(25, 155):
            frac = (y_r - 25.0) / 130.0
            hw_r = int(round(8.0 + 34.0 * np.sin(np.pi * frac) * (0.45 + 0.55 * (np.sin(3.0 * np.pi * frac) ** 2))))
            torn_one_side[y_r, 64 : 70 + hw_r] = 255
        r_torn = evaluate_leaf_damage_and_fold_qc(
            torn_one_side, solidity=0.61, bilateral_dice=0.60, si_a=0.24, lm3_gates_pass=False,
            oriented_points={"lamina_tip": (70.0, 25.0), "lamina_base": (70.0, 154.0)},
        )
        self.assertIn("UNILATERAL_ASYMMETRY_OR_TEAR", r_torn["qc_flag_reason"])

        pinnatifid = np.zeros((180, 140), dtype=np.uint8)
        for y_r in range(25, 155):
            frac = (y_r - 25.0) / 130.0
            hw = int(round(7.0 + 36.0 * (0.35 + 0.65 * (np.sin(4.0 * np.pi * frac) ** 2))))
            pinnatifid[y_r, 70 - hw : 70 + hw] = 255
        r_pinn = evaluate_leaf_damage_and_fold_qc(
            pinnatifid, solidity=0.56, bilateral_dice=0.88, si_a=0.04, lm3_gates_pass=False,
            oriented_points={"lamina_tip": (70.0, 25.0), "lamina_base": (70.0, 154.0)},
        )
        self.assertTrue(r_pinn["bilateral_lobe_symmetry"] and r_pinn["efa_qc_pass"])

    def test_lm3_white_peak_paper_bleed_gates_override_micro_bracts_and_plate02a_eligibility(self) -> None:
        import pandas as pd
        from scripts.vision.lm3_compat import measure_lm3_white_peak_and_roughness
        from scripts.vision.step02_fig_plate02a import _is_exemplar_eligible
        from scripts.vision.step02_leaf_traits_utils import evaluate_leaf_damage_and_fold_qc

        ovate = np.zeros((160, 120), dtype=np.uint8)
        cv2.ellipse(ovate, (60, 80), (34, 62), 0, 0, 360, 255, -1)

        # 1. Paper-bridged fold hallucination (left half brown leaf, right half bright white paper inside mask)
        rng = np.random.default_rng(7)
        rgb_bridged = np.zeros((160, 120, 3), dtype=np.uint8)
        rgb_bridged[:, :62] = np.clip(np.array([105, 92, 58]) + rng.integers(-8, 9, size=(160, 62, 3)), 30, 160).astype(np.uint8)
        rgb_bridged[:, 62:] = np.clip(np.array([238, 236, 232]) + rng.integers(-4, 5, size=(160, 58, 3)), 215, 252).astype(np.uint8)
        wpr_bad = measure_lm3_white_peak_and_roughness(ovate, rgb_bridged)
        self.assertLess(wpr_bad["used_frac"], 0.65)
        qc_bridged = evaluate_leaf_damage_and_fold_qc(
            ovate, solidity=0.94, bilateral_dice=0.94, si_a=0.02, lm3_gates_pass=True,
            archetype_score=0.95, used_frac=wpr_bad["used_frac"], boundary_roughness=wpr_bad["boundary_roughness"],
        )
        self.assertFalse(qc_bridged["efa_qc_pass"])
        self.assertIn("PAPER_OR_TAPE_MASK_BLEED", qc_bridged["qc_flag_reason"])

        # 2. Jagged crumpled lm3_gates_pass=False leaf with shallow 12% bumps must NOT fake bilateral_lobe_symmetry
        jagged = np.zeros((180, 140), dtype=np.uint8)
        for y_r in range(25, 155):
            frac = (y_r - 25.0) / 130.0
            hw_l = int(round(24.0 + 4.0 * (np.sin(3.0 * np.pi * frac) ** 2)))
            hw_r = int(round(22.0 + 3.5 * (np.cos(3.0 * np.pi * frac) ** 2)))
            jagged[y_r, 70 - hw_l : 70 + hw_r] = 255
        qc_jag = evaluate_leaf_damage_and_fold_qc(jagged, solidity=0.63, bilateral_dice=0.64, si_a=0.14, lm3_gates_pass=False)
        self.assertFalse(qc_jag["bilateral_lobe_symmetry"])
        self.assertFalse(qc_jag["efa_qc_pass"])

        # 3. Calibrated < 6.0 mm micro-fragment, curved midrib degrees vs sinuosity, dissected exemption, & box-fill guard
        qc_micro = evaluate_leaf_damage_and_fold_qc(ovate, blade_length_mm=4.2, is_calibrated_mm=True)
        self.assertFalse(qc_micro["efa_qc_pass"])
        self.assertIn("MICRO_BRACT_OR_FRAGMENT", qc_micro["qc_flag_reason"])
        qc_straight_deg = evaluate_leaf_damage_and_fold_qc(ovate, lamina_curvature=3.75, sinuosity=1.02)
        self.assertTrue(qc_straight_deg["efa_qc_pass"])
        qc_curv_deg = evaluate_leaf_damage_and_fold_qc(ovate, lamina_curvature=52.0)
        self.assertFalse(qc_curv_deg["efa_qc_pass"])
        self.assertIn("FOLDED_MIDVEIN_TRACE", qc_curv_deg["qc_flag_reason"])
        qc_sinu = evaluate_leaf_damage_and_fold_qc(ovate, sinuosity=1.31)
        self.assertFalse(qc_sinu["efa_qc_pass"])
        self.assertIn("FOLDED_MIDVEIN_TRACE", qc_sinu["qc_flag_reason"])

        # Intact bilaterally lobed pinnatifid blade survives low LM3 archetype_score, alternating-pinna si_a, & lobe roughness
        pinn_lobe = np.zeros((180, 140), dtype=np.uint8)
        for y_r in range(20, 160):
            frac = (y_r - 20.0) / 140.0
            hw = int(round(7.0 + 36.0 * (0.28 + 0.72 * (np.sin(4.0 * np.pi * frac) ** 2))))
            pinn_lobe[y_r, 70 - hw : 70 + hw] = 255
        qc_pinn_ok = evaluate_leaf_damage_and_fold_qc(pinn_lobe, solidity=0.50, bilateral_dice=0.72, si_a=0.31, lm3_gates_pass=True, archetype_score=0.48, lamina_curvature=3.8, boundary_roughness=1.55, used_frac=0.78)
        self.assertTrue(qc_pinn_ok["bilateral_lobe_symmetry"] and qc_pinn_ok["efa_qc_pass"])
        # Option B strictness: ragged low-dice/high-si_a blade and 90-degree bent L-hook petiole bleed must be rejected
        qc_pinn_ragged = evaluate_leaf_damage_and_fold_qc(pinn_lobe, solidity=0.50, bilateral_dice=0.52, si_a=0.42, lm3_gates_pass=True, archetype_score=0.0, lamina_curvature=8.0)
        self.assertFalse(qc_pinn_ragged["efa_qc_pass"] or qc_pinn_ragged["ect_qc_pass"])
        l_hook = np.zeros((200, 180), dtype=np.uint8)
        cv2.ellipse(l_hook, (55, 55), (26, 36), 0, 0, 360, 255, -1)
        l_hook[88:180, 52:57] = 255
        l_hook[175:180, 52:168] = 255
        qc_lhook = evaluate_leaf_damage_and_fold_qc(l_hook, solidity=0.44, bilateral_dice=0.91, si_a=0.08, lm3_gates_pass=True, archetype_score=0.88)
        self.assertFalse(qc_lhook["efa_qc_pass"] or qc_lhook["ect_qc_pass"])

        # Long petiole-stalk bleed mask (contiguous razor-thin bottom stalk >= 32% of blade height) must stay rejected
        stalk_bleed = np.zeros((200, 120), dtype=np.uint8)
        cv2.circle(stalk_bleed, (60, 48), 32, 255, -1)
        stalk_bleed[80:190, 58:62] = 255
        qc_stalk = evaluate_leaf_damage_and_fold_qc(stalk_bleed, solidity=0.42, bilateral_dice=0.86, si_a=0.22, lm3_gates_pass=True)
        self.assertFalse(qc_stalk["efa_qc_pass"])
        self.assertIn("UNILATERAL_ASYMMETRY_OR_TEAR", qc_stalk["qc_flag_reason"])

        # Rectangular bbox paper-fill artifact (solidity >= 0.985, extent >= 0.90) is rejected
        rect_fill = np.zeros((160, 120), dtype=np.uint8)
        rect_fill[10:150, 10:110] = 255
        qc_rect = evaluate_leaf_damage_and_fold_qc(rect_fill, solidity=0.99, bilateral_dice=0.97, si_a=0.05)
        self.assertFalse(qc_rect["efa_qc_pass"])
        self.assertIn("PAPER_OR_TAPE_MASK_BLEED", qc_rect["qc_flag_reason"])

        # 4. Plate 02A _is_exemplar_eligible rejects efa_qc_pass=False and non-PASS qc_flag_reason
        row_fail = pd.Series({"cat_clean": "X1", "leaf_id": 1, "efa_qc_pass": False, "qc_flag_reason": "LEAF_PARTIAL_FRAGMENT", "lm3_gates_pass": True, "mask_path": ""})
        row_pass = pd.Series({"cat_clean": "X2", "leaf_id": 1, "efa_qc_pass": True, "qc_flag_reason": "PASS", "lm3_gates_pass": True, "archetype_score": 0.91, "mask_path": ""})
        self.assertFalse(_is_exemplar_eligible(row_fail, Path("."), set(), set(), set()))
        self.assertTrue(_is_exemplar_eligible(row_pass, Path("."), set(), set(), set()))

    def test_nested_sublobe_duplicate_guard_sheet_and_df(self) -> None:
        import pandas as pd
        from scripts.vision.step02_nested_sublobe_guard import flag_nested_sublobe_duplicates_in_df, flag_nested_sublobe_duplicates_on_sheet
        outer_mask, inner_mask, sep_mask = np.zeros((200, 120), dtype=np.uint8), np.zeros((64, 64), dtype=np.uint8), np.zeros((64, 64), dtype=np.uint8)
        outer_mask[10:70, 30:90] = outer_mask[90:190, 40:80] = inner_mask[2:62, 2:62] = sep_mask[4:60, 4:60] = 255
        outer = DetectedInstance(catalog_number="GLAB1", leaf_id=1, bbox=(100, 100, 300, 220), mask=outer_mask, score=0.9, class_id=0, solidity=0.52, mask_origin=(100, 100))
        inner = DetectedInstance(catalog_number="GLAB1", leaf_id=2, bbox=(108, 128, 172, 192), mask=inner_mask, score=0.85, class_id=0, solidity=0.88, mask_origin=(128, 108))
        sep = DetectedInstance(catalog_number="GLAB1", leaf_id=3, bbox=(220, 100, 284, 136), mask=sep_mask, score=0.88, class_id=0, solidity=0.86, mask_origin=(100, 220))
        for inst in (outer, inner, sep):
            inst.efa_qc_pass, inst.qc_flag_reason, inst._is_archival_tag = True, "PASS", False  # type: ignore[attr-defined]
        flagged = flag_nested_sublobe_duplicates_on_sheet([{"inst": outer, "area_px_native": 7600.0}, {"inst": inner, "area_px_native": 3600.0}, {"inst": sep, "area_px_native": 3100.0}])
        self.assertEqual(flagged, {2})
        self.assertFalse(inner.efa_qc_pass)  # type: ignore[attr-defined]
        self.assertIn("NESTED_SUBLOBE_DUPLICATE", inner.qc_flag_reason)  # type: ignore[attr-defined]
        self.assertTrue(outer.efa_qc_pass and sep.efa_qc_pass)  # type: ignore[attr-defined]
        df = pd.DataFrame([
            {"catalogNumber": "GLAB1", "leaf_id": 1, "bbox_x1": 100, "bbox_y1": 100, "bbox_x2": 220, "bbox_y2": 300, "area_px": 9500.0, "solidity": 0.52, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
            {"catalogNumber": "GLAB1", "leaf_id": 2, "bbox_x1": 125, "bbox_y1": 108, "bbox_x2": 195, "bbox_y2": 175, "area_px": 3600.0, "solidity": 0.88, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
            {"catalogNumber": "GLAB1", "leaf_id": 3, "bbox_x1": 350, "bbox_y1": 100, "bbox_x2": 430, "bbox_y2": 180, "area_px": 4500.0, "solidity": 0.86, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
        ])
        self.assertEqual(flag_nested_sublobe_duplicates_in_df(df), 1)
        self.assertEqual(list(df["efa_qc_pass"]), [1, 0, 1])
        self.assertEqual(list(df["ect_qc_pass"]), [1, 0, 1])
        self.assertIn("NESTED_SUBLOBE_DUPLICATE", df.at[1, "qc_flag_reason"])

    def test_rescorer_tight_oriented_mask_parity_no_false_clip_or_paper_bleed(self) -> None:
        import tempfile, pandas as pd
        from scripts.vision.step02_rescore_workers import run_leaf_qc_evaluation
        with tempfile.TemporaryDirectory() as tmp_d:
            data_dir = Path(tmp_d) / "data"
            (data_dir / "masks").mkdir(parents=True, exist_ok=True)
            (data_dir / "raw_vouchers").mkdir(parents=True, exist_ok=True)
            # Tight fit_pad=0 Leaf_Oriented mask touching all 4 canvas edges on a bright white sheet
            tight_m = np.zeros((160, 100), dtype=np.uint8)
            cv2.ellipse(tight_m, (50, 80), (49, 79), 0, 0, 360, 255, -1)
            mp = data_dir / "masks" / "TIGHT_1_leaf1.png"
            sp = data_dir / "raw_vouchers" / "TIGHT_1.png"
            cv2.imwrite(str(mp), tight_m)
            cv2.imwrite(str(sp), np.full((300, 300, 3), 245, dtype=np.uint8))
            base_row = {
                "catalogNumber": "TIGHT_1", "mask_path": str(mp), "crop_path": None, "image_path": str(sp),
                "solidity": 0.96, "circularity": 0.85, "bilateral_dice": 0.96, "si_a": 0.02, "lm3_gates_pass": 1,
                "n_lamina_components": 1, "detector_class_id": 0, "hole_area_frac": 0.0, "enclosed_void_frac": 0.0,
                "is_crop_clipped": 0, "mask_is_upright": 1, "midrib_angle_deg": -90.0, "blade_length_px": 160.0,
                "bbox_x1": 20, "bbox_y1": 20, "bbox_x2": 120, "bbox_y2": 180, "area_px": 12000.0, "efa_qc_pass": 1,
            }
            df = pd.DataFrame([
                {**base_row, "leaf_id": 1, "qc_flag_reason": "PASS"},
                {**base_row, "leaf_id": 2, "bbox_x1": 150, "bbox_x2": 250, "qc_flag_reason": "PAPER_OR_TAPE_MASK_BLEED"},
            ])
            run_leaf_qc_evaluation(df, data_dir, seg_partial=False, n_workers=1)
            self.assertEqual(int(df.at[0, "efa_qc_pass"]), 1)
            self.assertEqual(int(df.at[0, "is_crop_clipped"]), 0)
            self.assertEqual(str(df.at[0, "qc_flag_reason"]), "PASS")
            self.assertEqual(int(df.at[1, "efa_qc_pass"]), 0)
            self.assertIn("PAPER_OR_TAPE_MASK_BLEED", str(df.at[1, "qc_flag_reason"]))


if __name__ == "__main__":
    unittest.main()
