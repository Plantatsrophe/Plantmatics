#!/usr/bin/env python3
"""Step 02 CIELAB photometry, margin/sinus traits, bolting consolidation, void/fold/paper-bleed QC, and nested sublobe guard tests."""

from __future__ import annotations

import importlib
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

step02 = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract")
DetectedInstance = step02.DetectedInstance
cluster_plant_individuals = step02.cluster_plant_individuals

from plantmatics.vision.morphology.leaf_geometry_utils import compute_lm3_shape_metrics
from plantmatics.vision.lm3.lm3_compat import compute_measurements, measure_lm3_white_peak_and_roughness, normalize_lm3_keypoints_dict
from plantmatics.vision.morphology.step02_botanical_extractors import extract_leaf_sinus_and_lobe_traits
from plantmatics.figures.vision_plates.step02_fig_plate02a import _is_exemplar_eligible
from plantmatics.vision.morphology.step02_leaf_traits_utils import (
    evaluate_leaf_damage_and_fold_qc,
    evaluate_rosette_abaxial_leaf_flags,
    extract_packera_leaf_margin_and_base_traits,
    measure_enclosed_interlobe_void_frac,
)
from plantmatics.vision.lm3.step02_lm3_asset_utils import _decode_working_polys_to_native_crop
from plantmatics.vision.morphology.step02_nested_sublobe_guard import flag_nested_sublobe_duplicates_in_df, flag_nested_sublobe_duplicates_on_sheet
from plantmatics.vision.morphology.step02_photometry_corymb_utils import compute_calibrated_blade_photometry
from plantmatics.vision.rescore_and_audit.step02_rescore_workers import run_leaf_qc_evaluation


def _make_full_kps(cx: float = 90.0, y_tip: float = 22.0, y_base: float = 152.0, conf: float = 0.95, bow_px: float = 5.0) -> dict[str, tuple[float, float, float]]:
    ym = 0.5 * (y_tip + y_base)
    return {
        "lamina_tip": (cx, y_tip, conf), "apex_1": (cx - 18.0, y_tip + 22.0, conf), "apex_2": (cx, y_tip, conf), "apex_3": (cx + 18.0, y_tip + 22.0, conf),
        "lamina_base": (cx, y_base, conf), "base_1": (cx - 24.0, y_base - 18.0, conf), "base_2": (cx, y_base, conf), "base_3": (cx + 24.0, y_base - 18.0, conf),
        "width_1": (cx - 48.0, ym, conf), "width_2": (cx + 48.0, ym, conf),
        **{f"midvein_{i}": (cx + bow_px * math.sin(math.pi * i / 16.0), y_tip + (i / 16.0) * (y_base - y_tip), conf) for i in range(1, 16)},
    }


def _fibrous_bgr(xx: np.ndarray, mean_val: float, amp: float, lo: int, hi: int) -> np.ndarray:
    lum = np.clip(np.round(mean_val + amp * np.sin(2.0 * np.pi * xx / 8.0)), lo, hi).astype(np.uint8)
    return np.stack([lum, lum, lum], axis=2)


class TestStep02PhotometryTraitsAndVoidQc(unittest.TestCase):
    """Calibrated blade photometry, margin/sinus traits, bolting consolidation, void/fold/paper-bleed QC, and sublobe guard."""

    def test_photometry_wool_strap_mm_invariance_midrib_and_abaxial_flags(self) -> None:
        rng = np.random.default_rng(42)
        sheet_bgr = np.full((240, 320, 3), (228, 236, 242), dtype=np.uint8)
        mask = np.zeros((120, 120), dtype=np.uint8)
        cv2.circle(mask, (60, 60), 46, 255, -1)

        sheet_glab = sheet_bgr.copy()
        glab_tex = np.clip(68.0 + rng.normal(0.0, 2.0, size=(120, 120, 1)), 40, 95).astype(np.uint8)
        sheet_glab[60:180, 40:160][mask > 0] = np.concatenate([glab_tex - 18, glab_tex + 8, glab_tex + 4], axis=2)[mask > 0]
        sheet_strap = sheet_glab.copy(); sheet_strap[114:124, 40:160] = (232, 238, 243)
        pet_m, hole_m = np.zeros((120, 120), dtype=np.uint8), np.zeros((120, 120), dtype=np.uint8)
        pet_m[90:108, 52:68] = 255; cv2.circle(hole_m, (60, 42), 8, 255, -1)
        sheet_excl = sheet_glab.copy(); sheet_excl[60:180, 40:160][(pet_m > 0) | (hole_m > 0)] = (238, 240, 244)

        sheet_tom = sheet_bgr.copy()
        tom_lum = np.clip(168.0 + cv2.resize(rng.normal(0.0, 26.0, size=(30, 30)).astype(np.float32), (120, 120), interpolation=cv2.INTER_CUBIC), 95.0, 222.0).astype(np.uint8)
        sheet_tom[60:180, 40:160][mask > 0] = np.stack([tom_lum, tom_lum, tom_lum], axis=2)[mask > 0]
        sheet_br = sheet_bgr.copy(); sheet_br[60:180, 40:160][mask > 0] = (55, 138, 178)

        paper_l = step02.estimate_sheet_paper_cie_l_ref(sheet_glab)
        m_g = compute_calibrated_blade_photometry(sheet_glab, mask, (40, 60), paper_l_ref=paper_l, pixels_per_mm=10.0)
        m_s = compute_calibrated_blade_photometry(sheet_strap, mask, (40, 60), paper_l_ref=paper_l, pixels_per_mm=10.0)
        m_e = compute_calibrated_blade_photometry(sheet_excl, mask, (40, 60), paper_l_ref=paper_l, petiole_mask=pet_m, hole_mask=hole_m, pixels_per_mm=10.0)
        m_t = compute_calibrated_blade_photometry(sheet_tom, mask, (40, 60), paper_l_ref=paper_l, pixels_per_mm=10.0)
        m_b = compute_calibrated_blade_photometry(sheet_br, mask, (40, 60), paper_l_ref=paper_l, pixels_per_mm=10.0)
        self.assertTrue(paper_l > 85.0 and m_t["blade_cie_l_norm"] > m_g["blade_cie_l_norm"] + 0.25 and m_t["blade_cie_l_sd"] > m_g["blade_cie_l_sd"] * 2.5 and m_b["blade_cie_b_delta"] >= 8.0)
        self.assertTrue(abs(m_g["blade_cie_l_norm"] - m_s["blade_cie_l_norm"]) <= 0.02 and abs(m_g["blade_cie_l_norm"] - m_e["blade_cie_l_norm"]) <= 0.02)

        # Physical-mm scale invariance (10 ppm vs 25 ppm)
        m25 = cv2.resize(mask, None, fx=2.5, fy=2.5, interpolation=cv2.INTER_NEAREST)
        mg25 = compute_calibrated_blade_photometry(cv2.resize(sheet_glab, None, fx=2.5, fy=2.5), m25, (100, 150), pixels_per_mm=25.0)
        mt25 = compute_calibrated_blade_photometry(cv2.resize(sheet_tom, None, fx=2.5, fy=2.5), m25, (100, 150), pixels_per_mm=25.0)
        self.assertTrue(abs(m_g["blade_cie_l_norm"] - mg25["blade_cie_l_norm"]) <= 0.05 and abs(m_t["blade_cie_l_norm"] - mt25["blade_cie_l_norm"]) <= 0.05)

        # Wool-preserving q85, basal tuft, midrib safety, & abaxial rosette flags
        paper_bgr = (226, 228, 230)
        m_big = np.zeros((220, 220), dtype=np.uint8); cv2.circle(m_big, (110, 110), 60, 255, -1)
        sg = np.full((220, 220, 3), paper_bgr, dtype=np.uint8); sg[m_big > 0] = (46, 90, 56)
        sw, sp = sg.copy(), sg.copy()
        yy, xx = np.mgrid[:220, :220]
        sw[(m_big > 0) & (yy < 134)] = _fibrous_bgr(xx, 238.5, 16.5, 222, 255)[(m_big > 0) & (yy < 134)]
        sp[(m_big > 0) & (((xx - 90) ** 2 + (yy - 90) ** 2) <= 900)] = _fibrous_bgr(xx, 212.0, 16.0, 190, 236)[(m_big > 0) & (((xx - 90) ** 2 + (yy - 90) ** 2) <= 900)]
        mw, mp = compute_calibrated_blade_photometry(sw, m_big, pixels_per_mm=10.0), compute_calibrated_blade_photometry(sp, m_big, pixels_per_mm=10.0)
        self.assertTrue(mw["blade_cie_l_norm"] > 0.85 and mw["blade_cie_l_sheet_delta"] > -8.0 and mp["blade_cie_l_sheet_delta"] < -35.0 and mp["blade_cie_l_q85_sheet_delta"] > -15.0)

        tall_m = np.zeros((220, 140), dtype=np.uint8); cv2.ellipse(tall_m, (70, 110), (32, 74), 0, 0, 360, 255, -1)
        tg = np.full((220, 140, 3), paper_bgr, dtype=np.uint8); tg[tall_m > 0] = (46, 90, 56)
        tt = tg.copy(); yt, xt = np.mgrid[:220, :140]
        tt[(tall_m > 0) & (yt >= 142)] = _fibrous_bgr(xt, 210.0, 16.0, 188, 234)[(tall_m > 0) & (yt >= 142)]
        kpt = _make_full_kps(70.0, 36.0, 184.0, bow_px=0.0)
        mnt, mtf = compute_calibrated_blade_photometry(tg, tall_m, pixels_per_mm=10.0, keypoints_31=kpt), compute_calibrated_blade_photometry(tt, tall_m, pixels_per_mm=10.0, keypoints_31=kpt)
        self.assertTrue(mtf["basal_zone_cie_l_delta"] > mtf["blade_cie_l_sheet_delta"] + 20.0 and mtf["basal_zone_cie_l_delta"] > mnt["basal_zone_cie_l_delta"] + 25.0)

        rib_m, rib_s = np.zeros((200, 160), dtype=np.uint8), np.full((200, 160, 3), paper_bgr, dtype=np.uint8)
        rib_m[20:180, 72:88], rib_s[20:180, 72:88], rib_s[20:180, 79:82] = 255, (46, 90, 56), (180, 218, 224)
        self.assertLess(compute_calibrated_blade_photometry(rib_s, rib_m, pixels_per_mm=15.0, keypoints_31=_make_full_kps(80.0, 22.0, 178.0, bow_px=0.0))["blade_cie_l_q85_sheet_delta"], compute_calibrated_blade_photometry(rib_s, rib_m, pixels_per_mm=15.0)["blade_cie_l_q85_sheet_delta"] - 15.0)

        recs = [{"catalogNumber": "ABAX", "plant_individual_id": 0, "leaf_id": i, "leaf_zone": "basal", "blade_cie_l_norm": 0.43, "blade_cie_l_sheet_delta": -45.0 + i, "blade_cie_a_delta": -3.0, "blade_cie_b_delta": 8.0} for i in (1, 2, 3)] + [
            {"catalogNumber": "ABAX", "plant_individual_id": 0, "leaf_id": 4, "leaf_zone": "basal", "blade_cie_l_norm": 0.72, "blade_cie_l_sheet_delta": -22.0, "blade_cie_a_delta": -1.0, "blade_cie_b_delta": 4.0},
            {"catalogNumber": "ABAX", "plant_individual_id": 0, "leaf_id": 5, "leaf_zone": "cauline", "blade_cie_l_norm": 0.74, "blade_cie_l_sheet_delta": -20.0, "blade_cie_a_delta": -1.0, "blade_cie_b_delta": 4.0},
        ]
        evaluate_rosette_abaxial_leaf_flags(recs)
        self.assertTrue(recs[3]["is_abaxial_pressed_leaf"] and np.isnan(recs[3]["blade_cie_l_norm"]) and all(not recs[i]["is_abaxial_pressed_leaf"] for i in (0, 1, 2, 4)))

    def test_landmark_angles_margin_base_sinus_lobe_and_bolting_consolidation(self) -> None:
        nk = normalize_lm3_keypoints_dict(_make_full_kps(90.0, 32.0, 188.0, bow_px=6.0))
        lm_m = compute_measurements({k: (v[0], v[1]) for k, v in nk.items()})
        for attr in ("base_angle", "apex_angle", "lamina_curvature", "lamina_trace_length"):
            self.assertTrue(getattr(lm_m, attr, None) is not None and np.isfinite(float(getattr(lm_m, attr))))

        cord = np.zeros((220, 180), dtype=np.uint8)
        cv2.ellipse(cord, (90, 92), (52, 70), 0, 0, 360, 255, -1)
        for dx in (-26, 26):
            cv2.circle(cord, (90 + dx, 166), 28, 255, -1)
        cv2.fillPoly(cord, [np.array([[90, 152], [72, 219], [108, 219]], dtype=np.int32)], 0)
        cord0 = cord.copy()
        self.assertTrue(extract_packera_leaf_margin_and_base_traits(cord, {"lamina_tip": (90.0, 22.0), "lamina_base": (90.0, 152.0)})["basal_cordate_index"] > 0.05 and np.array_equal(cord, cord0))

        cun = np.zeros((220, 180), dtype=np.uint8)
        cv2.fillPoly(cun, [np.array([[90, 25], [35, 72], [90, 195], [145, 72]], dtype=np.int32)], 255)
        self.assertLess(extract_packera_leaf_margin_and_base_traits(cun, {"lamina_tip": (90.0, 25.0), "lamina_base": (90.0, 195.0)})["basal_cordate_index"], -0.05)

        def _mm(mode: str) -> np.ndarray:
            m = np.zeros((280, 180), dtype=np.uint8)
            for y in range(20, 261):
                t = (y - 20.0) / 240.0
                hw = 46.0 * (math.sin(math.pi * t) ** 0.55)
                if 0.14 <= t <= 0.86:
                    hw += (12.0 * ((1.0 - abs(2.0 * (((y - 20) % 16) / 16.0) - 1.0)) ** 1.2)) if mode == "serrate" else ((8.0 * (math.sin(math.pi * (((y - 20) % 24) / 24.0)) ** 0.45)) if mode == "crenate" else 0.0)
                iw = max(1, int(round(hw))); m[y, 90 - iw : 90 + iw + 1] = 255
            return m

        te, tc, ts = extract_packera_leaf_margin_and_base_traits(_mm("entire")), extract_packera_leaf_margin_and_base_traits(_mm("crenate")), extract_packera_leaf_margin_and_base_traits(_mm("serrate"))
        self.assertTrue(te["margin_tooth_acuteness"] == 0.0 and ts["margin_tooth_acuteness"] > 1.0 and 0.0 < tc["margin_tooth_acuteness"] < 0.6)

        pinn = np.zeros((220, 160), dtype=np.uint8); cv2.rectangle(pinn, (75, 20), (85, 200), 255, -1)
        for yy in (45, 85, 125, 165):
            cv2.ellipse(pinn, (48, yy), (30, 10), 0, 0, 360, 255, -1); cv2.ellipse(pinn, (112, yy + 6), (30, 10), 0, 0, 360, 255, -1)
        sl = extract_leaf_sinus_and_lobe_traits(pinn, pixels_per_mm=10.0, is_calibrated_mm=True)
        self.assertTrue(sl["sinus_indentation_ratio"] > 0.25 and int(sl["lateral_lobe_count"]) >= 3)
        qc_m = evaluate_leaf_damage_and_fold_qc(pinn, solidity=0.52, bilateral_dice=0.74, si_a=0.18, lm3_gates_pass=False, n_lamina_components=2, enclosed_void_frac=0.05, blade_length_mm=35.0, is_calibrated_mm=True)
        self.assertTrue((not qc_m["efa_qc_pass"]) and qc_m["ect_qc_pass"])

        # Bolting scape & V-bent specimen consolidation + two-root split
        dm = np.ones((12, 12), dtype=np.uint8)
        b_inst = [DetectedInstance("B", i + 1, b, dm, 0.9, 0) for i, b in enumerate([(2500, 860, 2620, 960), (2520, 930, 2640, 1030), (1200, 890, 1300, 970), (1120, 910, 1210, 980), (2530, 1200, 2630, 1300)])]
        self.assertEqual([x.plant_individual_id for x in cluster_plant_individuals(b_inst, 2000, 3000)], [0, 0, 0, 0, 0])
        v_inst = [DetectedInstance("V", i + 1, b, dm, 0.9, 0) for i, b in enumerate([(2400, 300, 2520, 420), (2420, 360, 2540, 480), (900, 1400, 1020, 1520), (940, 1450, 1060, 1560)])]
        sm = np.zeros((3000, 2000), dtype=np.uint8); cv2.line(sm, (390, 2460), (1460, 960), 255, thickness=18)
        self.assertEqual([x.plant_individual_id for x in cluster_plant_individuals(v_inst, 2000, 3000, specimen_mask=sm)], [0, 0, 0, 0])
        r_inst = [DetectedInstance("R", i + 1, b, dm, 0.9, 0) for i, b in enumerate([(2300, 250, 2420, 360), (2320, 310, 2440, 420), (2300, 1480, 2420, 1590), (2320, 1540, 2440, 1650)])]
        self.assertEqual([x.plant_individual_id for x in cluster_plant_individuals(r_inst, 2000, 3000, root_boxes=[(2460, 280, 2580, 380), (2460, 1510, 2580, 1610)])], [0, 0, 1, 1])

    def test_void_fold_white_peak_sublobe_guard_and_rescorer_tight_mask_parity(self) -> None:
        sil_u8, _, _ = _decode_working_polys_to_native_crop([json.dumps([[20, 20], [100, 20], [100, 100], [20, 100]])], (0.0, 0.0, 120.0, 120.0), 1.0, (120, 120))
        hol_u8, _, _ = _decode_working_polys_to_native_crop([json.dumps([[48, 48], [72, 48], [72, 72], [48, 72]])], (0.0, 0.0, 120.0, 120.0), 1.0, (120, 120))
        lam_u8 = np.where((sil_u8 > 0) & (hol_u8 == 0), 255, 0).astype(np.uint8)
        self.assertTrue(int(lam_u8[60, 60]) == 0 and int(lam_u8[30, 30]) > 0)

        broad = np.zeros((140, 140), dtype=np.uint8); cv2.ellipse(broad, (70, 70), (44, 54), 0, 0, 360, 255, -1); broad[52:88, 54:86] = 0
        evf = measure_enclosed_interlobe_void_frac(broad)
        hm = np.zeros_like(broad); hm[52:88, 54:86] = 255
        self.assertTrue(evf > 0.05 and measure_enclosed_interlobe_void_frac(broad, hole_mask=hm) == 0.0)
        self.assertIn("ENCLOSED_INTERLOBE_VOID", evaluate_leaf_damage_and_fold_qc(broad, solidity=compute_lm3_shape_metrics(broad)["solidity"], bilateral_dice=0.92, si_a=0.02, lm3_gates_pass=True, enclosed_void_frac=evf)["qc_flag_reason"])

        ovate = np.zeros((160, 120), dtype=np.uint8); cv2.ellipse(ovate, (60, 80), (34, 62), 0, 0, 360, 255, -1)
        self.assertIn("LEAF_PARTIAL_FRAGMENT", evaluate_leaf_damage_and_fold_qc(ovate, detector_class_id=1, segment_partial_leaves=False)["qc_flag_reason"])
        self.assertIn("CROP_BORDER_CLIPPED", evaluate_leaf_damage_and_fold_qc(ovate, is_crop_clipped=True)["qc_flag_reason"])
        self.assertIn("SEVERE_HERBIVORY_HOLES", evaluate_leaf_damage_and_fold_qc(ovate, hole_area_frac=0.055)["qc_flag_reason"])
        creased = ovate.copy(); creased[:, :58] = 0
        self.assertIn("LONGITUDINAL_MARGIN_CREASE", evaluate_leaf_damage_and_fold_qc(creased, solidity=0.93, bilateral_dice=0.82, si_a=0.12, lm3_gates_pass=True)["qc_flag_reason"])
        self.assertIn("FOLDED_MIDVEIN_TRACE", evaluate_leaf_damage_and_fold_qc(ovate, keypoints_31={"lamina_tip": (60.0, 22.0, 0.92), "midvein_3": (66.0, 48.0, 0.90), "midvein_7": (96.0, 80.0, 0.91), "midvein_11": (68.0, 112.0, 0.89), "lamina_base": (60.0, 138.0, 0.93)}, is_geometric_fallback_pose=False)["qc_flag_reason"])
        self.assertIn("APICAL_TIP_FOLD", evaluate_leaf_damage_and_fold_qc(ovate, bilateral_dice=0.76, si_a=0.18, oriented_points={"lamina_tip": (60.0, 52.0), "lamina_base": (60.0, 138.0)}, keypoints_31={"lamina_tip": (60.0, 52.0, 0.88), "midvein_7": (60.0, 95.0, 0.90), "lamina_base": (60.0, 138.0, 0.92)}, is_geometric_fallback_pose=False)["qc_flag_reason"])
        self.assertIn("MICRO_BRACT_OR_FRAGMENT", evaluate_leaf_damage_and_fold_qc(ovate, blade_length_mm=4.2, is_calibrated_mm=True)["qc_flag_reason"])
        self.assertTrue(evaluate_leaf_damage_and_fold_qc(ovate, lamina_curvature=3.75, sinuosity=1.02)["efa_qc_pass"])
        self.assertIn("FOLDED_MIDVEIN_TRACE", evaluate_leaf_damage_and_fold_qc(ovate, lamina_curvature=52.0)["qc_flag_reason"])
        self.assertIn("FOLDED_MIDVEIN_TRACE", evaluate_leaf_damage_and_fold_qc(ovate, sinuosity=1.31)["qc_flag_reason"])

        # White-peak paper bleed, L-hook, stalk bleed, rect fill, & Plate 02A eligibility
        rng = np.random.default_rng(7)
        rgb_b = np.zeros((160, 120, 3), dtype=np.uint8)
        rgb_b[:, :62] = np.clip(np.array([105, 92, 58]) + rng.integers(-8, 9, size=(160, 62, 3)), 30, 160).astype(np.uint8)
        rgb_b[:, 62:] = np.clip(np.array([238, 236, 232]) + rng.integers(-4, 5, size=(160, 58, 3)), 215, 252).astype(np.uint8)
        wpr = measure_lm3_white_peak_and_roughness(ovate, rgb_b)
        self.assertTrue(wpr["used_frac"] < 0.65 and "PAPER_OR_TAPE_MASK_BLEED" in evaluate_leaf_damage_and_fold_qc(ovate, solidity=0.94, bilateral_dice=0.94, si_a=0.02, lm3_gates_pass=True, archetype_score=0.95, used_frac=wpr["used_frac"], boundary_roughness=wpr["boundary_roughness"])["qc_flag_reason"])
        pinn_l = np.zeros((180, 140), dtype=np.uint8)
        for yr in range(20, 160):
            hw = int(round(7.0 + 36.0 * (0.28 + 0.72 * (np.sin(4.0 * np.pi * ((yr - 20.0) / 140.0)) ** 2))))
            pinn_l[yr, 70 - hw : 70 + hw] = 255
        self.assertTrue(evaluate_leaf_damage_and_fold_qc(pinn_l, solidity=0.50, bilateral_dice=0.72, si_a=0.31, lm3_gates_pass=True, archetype_score=0.48, lamina_curvature=3.8, boundary_roughness=1.55, used_frac=0.78)["efa_qc_pass"])
        self.assertFalse(evaluate_leaf_damage_and_fold_qc(pinn_l, solidity=0.50, bilateral_dice=0.52, si_a=0.42, lm3_gates_pass=True, archetype_score=0.0, lamina_curvature=8.0)["efa_qc_pass"])
        l_hook = np.zeros((200, 180), dtype=np.uint8); cv2.ellipse(l_hook, (55, 55), (26, 36), 0, 0, 360, 255, -1); l_hook[88:180, 52:57] = 255; l_hook[175:180, 52:168] = 255
        self.assertFalse(evaluate_leaf_damage_and_fold_qc(l_hook, solidity=0.44, bilateral_dice=0.91, si_a=0.08, lm3_gates_pass=True, archetype_score=0.88)["ect_qc_pass"])
        stalk = np.zeros((200, 120), dtype=np.uint8); cv2.circle(stalk, (60, 48), 32, 255, -1); stalk[80:190, 58:62] = 255
        self.assertIn("UNILATERAL_ASYMMETRY_OR_TEAR", evaluate_leaf_damage_and_fold_qc(stalk, solidity=0.42, bilateral_dice=0.86, si_a=0.22, lm3_gates_pass=True)["qc_flag_reason"])
        rect_f = np.zeros((160, 120), dtype=np.uint8); rect_f[10:150, 10:110] = 255
        self.assertIn("PAPER_OR_TAPE_MASK_BLEED", evaluate_leaf_damage_and_fold_qc(rect_f, solidity=0.99, bilateral_dice=0.97, si_a=0.05)["qc_flag_reason"])
        self.assertFalse(_is_exemplar_eligible(pd.Series({"cat_clean": "X1", "leaf_id": 1, "efa_qc_pass": False, "qc_flag_reason": "LEAF_PARTIAL_FRAGMENT", "lm3_gates_pass": True, "mask_path": ""}), Path("."), set(), set(), set()))
        self.assertTrue(_is_exemplar_eligible(pd.Series({"cat_clean": "X2", "leaf_id": 1, "efa_qc_pass": True, "qc_flag_reason": "PASS", "lm3_gates_pass": True, "archetype_score": 0.91, "mask_path": ""}), Path("."), set(), set(), set()))

        # Nested sublobe guard & rescorer tight oriented mask parity
        om, im, sm = np.zeros((200, 120), dtype=np.uint8), np.zeros((64, 64), dtype=np.uint8), np.zeros((64, 64), dtype=np.uint8)
        om[10:70, 30:90] = om[90:190, 40:80] = im[2:62, 2:62] = sm[4:60, 4:60] = 255
        o_i, i_i, s_i = DetectedInstance("G", 1, (100, 100, 300, 220), om, 0.9, 0, solidity=0.52, mask_origin=(100, 100)), DetectedInstance("G", 2, (108, 128, 172, 192), im, 0.85, 0, solidity=0.88, mask_origin=(128, 108)), DetectedInstance("G", 3, (220, 100, 284, 136), sm, 0.88, 0, solidity=0.86, mask_origin=(100, 220))
        for ins in (o_i, i_i, s_i):
            ins.efa_qc_pass, ins.qc_flag_reason, ins._is_archival_tag = True, "PASS", False  # type: ignore[attr-defined]
        self.assertEqual(flag_nested_sublobe_duplicates_on_sheet([{"inst": o_i, "area_px_native": 7600.0}, {"inst": i_i, "area_px_native": 3600.0}, {"inst": s_i, "area_px_native": 3100.0}]), {2})
        df_sub = pd.DataFrame([
            {"catalogNumber": "G", "leaf_id": 1, "bbox_x1": 100, "bbox_y1": 100, "bbox_x2": 220, "bbox_y2": 300, "area_px": 9500.0, "solidity": 0.52, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
            {"catalogNumber": "G", "leaf_id": 2, "bbox_x1": 125, "bbox_y1": 108, "bbox_x2": 195, "bbox_y2": 175, "area_px": 3600.0, "solidity": 0.88, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
            {"catalogNumber": "G", "leaf_id": 3, "bbox_x1": 350, "bbox_y1": 100, "bbox_x2": 430, "bbox_y2": 180, "area_px": 4500.0, "solidity": 0.86, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
            {"catalogNumber": "CHIM", "leaf_id": 1, "bbox_x1": 100, "bbox_y1": 100, "bbox_x2": 220, "bbox_y2": 300, "area_px": 9500.0, "solidity": 0.62, "archetype_score": 0.0, "lateral_lobe_count": 0, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
            {"catalogNumber": "CHIM", "leaf_id": 2, "bbox_x1": 125, "bbox_y1": 108, "bbox_x2": 195, "bbox_y2": 175, "area_px": 3600.0, "solidity": 0.93, "archetype_score": 0.88, "lateral_lobe_count": 0, "detector_class_id": 0, "efa_qc_pass": 1, "ect_qc_pass": 1, "qc_flag_reason": "PASS"},
        ])
        self.assertEqual((flag_nested_sublobe_duplicates_in_df(df_sub), list(df_sub["efa_qc_pass"]), list(df_sub["ect_qc_pass"])), (1, [1, 0, 1, 1, 1], [1, 0, 1, 1, 1]))
        from plantmatics.vision.morphology.step02_conservative_quality_gate import evaluate_conservative_leaf_hard_floor
        self.assertIn("NON_ARCHETYPAL_BLADE", evaluate_conservative_leaf_hard_floor(has_lm3_bsym=True, lm3_gates_pass=True, archetype_score=0.0, bilateral_dice=0.62, si_a=0.26, solidity=0.62, lateral_lobe_count=0, sinus_indentation_ratio=0.005, bilateral_lobe_symmetry=True))

        with tempfile.TemporaryDirectory() as td:
            dd = Path(td) / "data"; (dd / "masks").mkdir(parents=True); (dd / "raw_vouchers").mkdir(parents=True)
            tm = np.zeros((160, 100), dtype=np.uint8); cv2.ellipse(tm, (50, 80), (49, 79), 0, 0, 360, 255, -1)
            mp, sp = dd / "masks" / "T1.png", dd / "raw_vouchers" / "T1.png"
            cv2.imwrite(str(mp), tm); cv2.imwrite(str(sp), np.full((300, 300, 3), 245, dtype=np.uint8))
            base = {"catalogNumber": "T1", "mask_path": str(mp), "crop_path": None, "image_path": str(sp), "solidity": 0.96, "circularity": 0.85, "bilateral_dice": 0.96, "si_a": 0.02, "lm3_gates_pass": 1, "n_lamina_components": 1, "detector_class_id": 0, "hole_area_frac": 0.0, "enclosed_void_frac": 0.0, "is_crop_clipped": 0, "mask_is_upright": 1, "midrib_angle_deg": -90.0, "blade_length_px": 160.0, "bbox_x1": 20, "bbox_y1": 20, "bbox_x2": 120, "bbox_y2": 180, "area_px": 12000.0, "efa_qc_pass": 1}
            df_t = pd.DataFrame([{**base, "leaf_id": 1, "qc_flag_reason": "PASS"}, {**base, "leaf_id": 2, "bbox_x1": 150, "bbox_x2": 250, "qc_flag_reason": "PAPER_OR_TAPE_MASK_BLEED"}])
            run_leaf_qc_evaluation(df_t, dd, seg_partial=False, n_workers=1)
            self.assertEqual((int(df_t.at[0, "efa_qc_pass"]), int(df_t.at[0, "is_crop_clipped"]), str(df_t.at[0, "qc_flag_reason"]), int(df_t.at[1, "efa_qc_pass"])), (1, 0, "PASS", 0))

    def test_step02_vestiture_ro_sqlite_thread_local_safety(self) -> None:
        import sqlite3
        from concurrent.futures import ThreadPoolExecutor
        from plantmatics.vision.sidecars.step02_vestiture_resolution_gate import get_cached_ro_sqlite_conn
        with tempfile.TemporaryDirectory() as tmp:
            db_p = Path(tmp) / "tiny.sqlite"
            c0 = sqlite3.connect(str(db_p))
            c0.execute("CREATE TABLE t (x INT);"); c0.execute("INSERT INTO t VALUES (42);"); c0.commit(); c0.close()
            def _read(_i: int) -> int:
                conn = get_cached_ro_sqlite_conn(str(db_p))
                assert conn is not None
                return int(conn.execute("SELECT x FROM t;").fetchone()[0])
            with ThreadPoolExecutor(max_workers=6) as pool:
                self.assertEqual(list(pool.map(_read, range(18))), [42] * 18)

    def test_step02_model_d_vestiture_sidecar_decoder_and_fallback(self) -> None:
        from unittest.mock import patch
        from plantmatics.vision.sidecars.step02_vestiture_sidecar import (
            apply_vestiture_sidecar_to_sheet,
            decode_model_d_axil_logits,
            decode_model_d_leaf_logits,
        )
        d_ab = decode_model_d_leaf_logits(np.array([-2.0, 3.0, -3.0, -4.0, 3.5, 2.5, 1.8], dtype=np.float32))
        self.assertTrue(d_ab["is_abaxial_pressed_leaf"] and not d_ab["is_unusable"] and 2.5 < d_ab["vestiture_score"] <= 3.0 and d_ab["p_vest_ge2"] > 0.85)
        d_un = decode_model_d_leaf_logits(np.array([-2.0, -1.0, -2.0, 4.0, 2.0, 2.0, 2.0], dtype=np.float32))
        self.assertTrue(d_un["is_unusable"] and not d_un["is_abaxial_pressed_leaf"] and np.isnan(d_un["vestiture_score"]))
        a_dn = decode_model_d_axil_logits(np.array([-3.0, 3.0, 2.2], dtype=np.float32))
        a_un = decode_model_d_axil_logits(np.array([3.0, 2.0, 2.0], dtype=np.float32))
        self.assertTrue((not a_dn["is_unusable"]) and 1.7 < a_dn["axil_wool_score"] <= 2.0 and a_un["is_unusable"] and np.isnan(a_un["axil_wool_score"]))
        recs = [{"bbox_x1": 10, "bbox_y1": 10, "bbox_x2": 100, "bbox_y2": 100, "vest_wool_whiteness_idx": -1.0, "vest_white_wool_frac": 0.0, "is_abaxial_pressed_leaf": False, "abaxial_cie_l_sheet_delta": np.nan}]
        by_p = {0: {"axil_wool_gabor_aniso": np.nan, "axil_wool_glcm_contrast": np.nan}}
        self.assertEqual(apply_vestiture_sidecar_to_sheet(np.full((400, 300, 3), 230, dtype=np.uint8), recs, by_p, {0: (150.0, 300.0)}), "heuristic_fallback")
        with patch("plantmatics.vision.sidecars.step02_vestiture_sidecar.predict_leaf_vestiture_sidecar", return_value=[d_ab]), \
             patch("plantmatics.vision.sidecars.step02_vestiture_sidecar.predict_axil_wool_sidecar", return_value=[a_dn]):
            mode = apply_vestiture_sidecar_to_sheet(np.full((400, 300, 3), 230, dtype=np.uint8), recs, by_p, {0: (150.0, 300.0)})
        self.assertEqual(mode, "model_d_sidecar")
        self.assertTrue(recs[0]["is_abaxial_pressed_leaf"] and recs[0]["vest_wool_whiteness_idx"] > 2.5 and by_p[0]["axil_wool_gabor_aniso"] > 1.7)

    def test_step02_model_c_roots_habit_sidecar_decoder_and_cut_quarantine(self) -> None:
        from unittest.mock import patch
        from plantmatics.vision.sidecars.step02_roots_habit_sidecar import (
            apply_roots_habit_sidecar_to_sheet,
            compute_underground_roi_xyxy,
            decode_model_c_root_logits,
        )
        d_stol = decode_model_c_root_logits(np.array([3.5, 0.5, -1.0, -2.5, -3.0], dtype=np.float32))
        d_tap = decode_model_c_root_logits(np.array([-2.5, -2.0, -0.5, 3.2, -3.0], dtype=np.float32))
        d_cut = decode_model_c_root_logits(np.array([-1.5, -1.5, -1.0, -2.0, 3.5], dtype=np.float32))
        self.assertTrue((not d_stol["is_cut_absent"]) and d_stol["habit_label"] == "stoloniferous" and d_stol["stolon_bridge_score"] > 0.85 and d_stol["underground_clonality_index"] > 1.5)
        self.assertTrue((not d_tap["is_cut_absent"]) and d_tap["habit_label"] == "annual_taproot" and d_tap["stolon_bridge_score"] < 0.05 and d_tap["underground_clonality_index"] < -0.7)
        self.assertTrue(d_cut["is_cut_absent"] and np.isnan(d_cut["stolon_bridge_score"]) and np.isnan(d_cut["underground_clonality_index"]))
        x1, y1, x2, y2 = compute_underground_roi_xyxy(2400, 3600, 10.0, [(2600, 900, 3000, 1400)])
        self.assertTrue(0 <= x1 < x2 <= 2400 and 0 <= y1 < y2 <= 3600 and (x2 - x1) >= 1000)
        by_p = {
            0: {"stolon_bridge_score": 0.1, "root_spread_ar": 1.0, "root_branching_density": 0.5, "root_crown_width_mm": 12.0},
            1: {"stolon_bridge_score": 0.4, "root_spread_ar": 2.0, "root_branching_density": 0.7, "root_crown_width_mm": 15.0},
        }
        self.assertEqual(apply_roots_habit_sidecar_to_sheet(np.full((400, 300, 3), 230, dtype=np.uint8), [], by_p, {0: (100.0, 300.0), 1: (200.0, 300.0)}), "heuristic_fallback")
        with patch("plantmatics.vision.sidecars.step02_roots_habit_sidecar.predict_roots_habit_sidecar", return_value=[d_stol, d_cut]):
            mode = apply_roots_habit_sidecar_to_sheet(np.full((400, 300, 3), 230, dtype=np.uint8), [], by_p, {0: (100.0, 300.0), 1: (200.0, 300.0)})
        self.assertEqual(mode, "model_c_sidecar")
        self.assertTrue(by_p[0]["stolon_bridge_score"] > 0.85 and by_p[0]["root_spread_ar"] > 1.5 and by_p[0]["root_branching_density"] == 0.5)
        self.assertTrue(np.isnan(by_p[1]["stolon_bridge_score"]) and np.isnan(by_p[1]["root_spread_ar"]) and np.isnan(by_p[1]["root_branching_density"]) and np.isnan(by_p[1]["root_crown_width_mm"]))

    def test_step02_partial_leaf_vestiture_dedup_and_scoring(self) -> None:
        from unittest.mock import patch
        from plantmatics.vision.sidecars.step02_vestiture_sidecar import (
            decode_model_d_leaf_logits,
            score_partial_leaves_for_sheet,
            select_non_overlapping_partial_leaf_boxes,
        )
        partials = [
            ((100, 100, 220, 220), 0.90),  # overlaps existing whole leaf -> dropped
            ((300, 300, 460, 440), 0.85),  # clean basal partial leaf -> kept
            ((310, 305, 455, 435), 0.70),  # duplicate NMS of above -> dropped
            ((50, 50, 180, 180), 0.80),    # overlaps archival label -> dropped
            ((600, 120, 740, 250), 0.75),  # clean partial leaf -> kept
        ]
        kept = select_non_overlapping_partial_leaf_boxes(
            partials, existing_xyxy=[(102, 102, 218, 218)], archival_boxes=[((40, 40, 200, 200), "Label", 0.99)],
        )
        self.assertEqual(len(kept), 2)
        d_ok = decode_model_d_leaf_logits(np.array([-2.0, 3.0, -3.0, -4.0, 3.5, 2.5, 1.8], dtype=np.float32))
        d_un = decode_model_d_leaf_logits(np.array([-2.0, -1.0, -2.0, 4.0, 2.0, 2.0, 2.0], dtype=np.float32))
        with patch("plantmatics.vision.sidecars.step02_vestiture_sidecar.predict_leaf_vestiture_sidecar", return_value=[d_ok, d_un]):
            out = score_partial_leaves_for_sheet(
                "CAT1", np.zeros((1000, 800, 3), dtype=np.uint8), partials,
                [{"bbox_x1": 102, "bbox_y1": 102, "bbox_x2": 218, "bbox_y2": 218}],
                {0: {}}, {0: (350.0, 750.0)}, archival_boxes=[((40, 40, 200, 200), "Label", 0.99)],
            )
        self.assertEqual(len(out), 1)
        self.assertTrue(out[0]["is_abaxial_pressed_leaf"] and out[0]["vest_wool_whiteness_idx"] > 2.5 and out[0]["partial_id"] == 1)


if __name__ == "__main__":
    unittest.main()
