#!/usr/bin/env python3
"""Step 02 capitulum phenology, radiate/discoid & lateral-vs-top-down gating, phyllary melanism, root habit, corymb, and sheet acuity tests."""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.vision.sidecars.capitulum_phenology_classifier import (
    HEAD_ANTHESIS,
    HEAD_BUD,
    HEAD_FRUIT,
    HEAD_UNKNOWN,
    VOUCHER_ANTHESIS,
    VOUCHER_BUD,
    VOUCHER_FRUIT,
    VOUCHER_STERILE,
    classify_single_capitulum,
    classify_voucher_phenology,
    extract_biomarker_involucre_posture,
    extract_biomarker_pappus_plume,
    extract_biomarker_yellow_corollas,
)
from plantmatics.vision.morphology.step02_botanical_extractors import (
    extract_capitulum_ray_and_phyllary_metrics,
    extract_root_habit_and_corymb_geometry,
)
from plantmatics.vision.sidecars.step02_capitulum_biomarkers_late import compute_capitulum_metrics
from plantmatics.vision.sidecars.step02_vestiture_resolution_gate import compute_sheet_optical_acuity


def create_fixture_a_fresh_flowering_head(h: int = 120, w: int = 120) -> np.ndarray:
    img = np.full((h, w, 3), 240, dtype=np.uint8)
    cup_w = max(4, int(round(w * 0.333)))
    cup_h = int(round(cup_w * 1.2))
    x1, y1 = (w - cup_w) // 2, int(round(h * 0.50))
    cv2.rectangle(img, (x1, y1), (x1 + cup_w, min(h - 2, y1 + cup_h)), color=(35, 95, 30), thickness=-1)
    rgb_col = tuple(int(c) for c in cv2.cvtColor(np.uint8([[[15, int(round(0.60 * 255)), int(round(0.85 * 255))]]]), cv2.COLOR_HSV2RGB)[0, 0])
    cv2.circle(img, (w // 2, int(round(h * 0.32))), max(3, int(round(min(h, w) * 0.233))), color=rgb_col, thickness=-1)
    return img


def create_fixture_b_fruiting_head(h: int = 120, w: int = 120) -> np.ndarray:
    """Vectorized NumPy fruiting head fixture (brown reflexed base + fibrous bright-white pappus dome)."""
    img = np.full((h, w, 3), 240, dtype=np.uint8)
    base_w = max(6, int(round(w * 0.417)))
    target_h = int(round(base_w * 0.70))
    tooth_h = max(2, int(round(target_h * 0.15)))
    bx1, by1 = (w - base_w) // 2, int(round(h * 0.54))
    bx2, by2 = bx1 + base_w, by1 + (target_h - tooth_h)
    cv2.rectangle(img, (bx1, by1), (bx2, by2), color=(70, 48, 25), thickness=-1)
    for i in range(bx1 + 2, bx2 - 4, 4):
        cv2.fillPoly(img, [np.array([[i, by2], [i + 2, by2 + tooth_h], [i + 4, by2]], dtype=np.int32)], color=(65, 42, 20))

    y0, y1 = max(1, int(round(h * 0.08))), min(h - 1, int(round(h * 0.44))) + 1
    x0, x1 = max(1, int(round(w * 0.20))), min(w - 1, int(round(w * 0.80))) + 1
    yy, xx = np.mgrid[y0:y1, x0:x1]
    dome = (((xx - w / 2.0) / (w * 0.30)) ** 2 + ((yy - h * 0.42) / (h * 0.33)) ** 2) <= 1.0
    v_grid = np.clip(int(round(0.85 * 255.0)) + np.where((xx + yy) % 2 == 0, 25, -25), 0, 255).astype(np.uint8)
    hsv_roi = np.zeros((y1 - y0, x1 - x0, 3), dtype=np.uint8)
    hsv_roi[:, :, 1] = int(round(0.08 * 255.0))
    hsv_roi[:, :, 2] = v_grid
    rgb_roi = cv2.cvtColor(hsv_roi, cv2.COLOR_HSV2RGB)
    img[y0:y1, x0:x1][dome] = rgb_roi[dome]
    return img


def create_fixture_c_compact_green_bud(h: int = 120, w: int = 120) -> np.ndarray:
    img = np.full((h, w, 3), 240, dtype=np.uint8)
    cv2.ellipse(img, (w // 2, h // 2), (max(2, int(round(w * 0.133))), max(4, int(round(h * 0.217)))), 0, 0, 360, color=(35, 90, 30), thickness=-1)
    return img


class TestCapitulumPhenologyAndOrganExtractors(unittest.TestCase):
    """Capitulum phenology biomarkers, determinate cyme aggregation, radiate/lateral gating, phyllary melanism, and root/corymb extractors."""

    def test_fixtures_nodding_aged_ochre_bud_and_yellow_thresholds(self) -> None:
        r_a = classify_single_capitulum(create_fixture_a_fresh_flowering_head(120, 120))
        self.assertTrue(r_a["head_state"] == HEAD_ANTHESIS and r_a["has_fresh_yellow_corollas"] and not r_a["has_pappus_plume"])
        self.assertGreaterEqual(r_a["yellow_ratio"], 0.10)

        r_b = classify_single_capitulum(create_fixture_b_fruiting_head(120, 120))
        self.assertTrue(r_b["head_state"] == HEAD_FRUIT and r_b["has_pappus_plume"] and r_b["white_fibrous_ratio"] >= 0.18)

        r_c = classify_single_capitulum(create_fixture_c_compact_green_bud(120, 120))
        self.assertTrue(r_c["head_state"] == HEAD_BUD and not r_c["has_pappus_plume"] and not r_c["has_fresh_yellow_corollas"])

        self.assertEqual(classify_single_capitulum(cv2.rotate(create_fixture_a_fresh_flowering_head(120, 120), cv2.ROTATE_180))["head_state"], HEAD_ANTHESIS)
        self.assertEqual(classify_single_capitulum(cv2.rotate(create_fixture_a_fresh_flowering_head(120, 120), cv2.ROTATE_90_CLOCKWISE))["head_state"], HEAD_ANTHESIS)

        # Aged ochre corolla triggers anthesis for Flower_ONE (class 4) but stays bud for Bud (class 6)
        ochre_img = np.full((120, 120, 3), 240, dtype=np.uint8)
        cv2.rectangle(ochre_img, (40, 60), (80, 108), color=(35, 95, 30), thickness=-1)
        ochre_rgb = tuple(int(c) for c in cv2.cvtColor(np.uint8([[[14, 61, 179]]]), cv2.COLOR_HSV2RGB)[0, 0])
        cv2.circle(ochre_img, (60, 38), 28, color=ochre_rgb, thickness=-1)
        r_och4 = classify_single_capitulum(ochre_img, class_id=4)
        r_och6 = classify_single_capitulum(ochre_img, class_id=6)
        self.assertTrue(r_och4["head_state"] == HEAD_ANTHESIS and r_och4["has_aged_ochre_corollas"])
        self.assertTrue(r_och6["head_state"] == HEAD_BUD and not r_och6["has_aged_ochre_corollas"])

        # Custom min_floret_yellow_ratio & min_anthesis_heads_for_flowering thresholds
        yp = np.full((30, 30, 3), 100, dtype=np.uint8)
        yp[:15, :, :] = (240, 175, 20)
        strict_h, perm_h = classify_single_capitulum(yp, min_floret_yellow_ratio=0.80), classify_single_capitulum(yp, min_floret_yellow_ratio=0.20)
        self.assertTrue((not strict_h["has_fresh_yellow_corollas"]) and perm_h["has_fresh_yellow_corollas"])
        self.assertNotEqual(classify_voucher_phenology("NCU_PHENO", [perm_h], min_anthesis_heads_for_flowering=2)["voucher_phenological_state"], "anthesis")

    def test_voucher_determinate_cyme_cases_radiate_and_fruiting_guard(self) -> None:
        m = classify_voucher_phenology("NCU_MIX", [{"head_state": HEAD_ANTHESIS, "white_fibrous_ratio": 0.02}] * 4 + [{"head_state": HEAD_FRUIT, "white_fibrous_ratio": 0.30}] * 2)
        self.assertEqual((m["voucher_phenological_state"], m["total_capitula"], m["n_anthesis"], m["n_fruiting"]), (VOUCHER_ANTHESIS, 6, 4, 2))
        f = classify_voucher_phenology("NCU_FR", [{"head_state": HEAD_FRUIT, "white_fibrous_ratio": 0.35}] * 5)
        self.assertEqual((f["voucher_phenological_state"], f["total_capitula"], f["n_anthesis"], f["n_fruiting"]), (VOUCHER_FRUIT, 5, 0, 5))
        s = classify_voucher_phenology("NCU_ST", [])
        self.assertEqual((s["voucher_phenological_state"], s["total_capitula"]), (VOUCHER_STERILE, 0))
        b = classify_voucher_phenology("NCU_BD", [{"head_state": HEAD_BUD, "white_fibrous_ratio": 0.01}] * 2)
        self.assertEqual((b["voucher_phenological_state"], b["total_capitula"], b["n_bud"]), (VOUCHER_BUD, 2, 2))

        # Radiate vs discoid ligule detection and 4-fruit + 1-ochre guard
        rad_rgb = np.full((120, 120, 3), 240, dtype=np.uint8)
        cv2.rectangle(rad_rgb, (44, 58), (76, 114), (35, 95, 30), -1)
        cv2.circle(rad_rgb, (60, 44), 14, (235, 175, 20), -1)
        for ang in (0, 30, 60, 120, 150, 180):
            cv2.ellipse(rad_rgb, (60, 44), (50, 7), ang, 0, 360, (235, 175, 20), -1)
        disc_rgb = np.full((100, 100, 3), 240, dtype=np.uint8)
        cv2.rectangle(disc_rgb, (24, 46), (76, 98), (35, 95, 30), -1)
        cv2.ellipse(disc_rgb, (50, 34), (23, 19), 0, 0, 360, (235, 175, 20), -1)
        c_rad, c_disc = classify_single_capitulum(rad_rgb, class_id=4), classify_single_capitulum(disc_rgb, class_id=4)
        self.assertTrue(c_rad["has_radiate_ligules"] and not c_disc["has_radiate_ligules"])
        self.assertAlmostEqual(float(classify_voucher_phenology("RAD_1", [c_rad, c_rad, c_disc])["radiate_head_fraction"]), 2.0 / 3.0, delta=0.02)

        f_heads = [{"head_state": HEAD_FRUIT, "has_pappus_plume": True, "has_fresh_yellow_corollas": False, "has_aged_ochre_corollas": False, "has_radiate_ligules": False, "white_fibrous_ratio": 0.42} for _ in range(4)]
        ochre_fp = {"head_state": HEAD_ANTHESIS, "has_pappus_plume": False, "has_fresh_yellow_corollas": False, "has_aged_ochre_corollas": True, "has_radiate_ligules": False, "white_fibrous_ratio": 0.02}
        self.assertEqual(classify_voucher_phenology("FR_GUARD", f_heads + [ochre_fp])["voucher_phenological_state"], VOUCHER_FRUIT)
        self.assertEqual(classify_voucher_phenology("FR_FRESH", f_heads + [{**ochre_fp, "has_fresh_yellow_corollas": True, "has_aged_ochre_corollas": False, "yellow_ratio": 0.25}])["voucher_phenological_state"], VOUCHER_ANTHESIS)

        df = pd.DataFrame([classify_voucher_phenology("NCU001", [{"head_state": HEAD_ANTHESIS, "white_fibrous_ratio": 0.05}]), classify_voucher_phenology("NCU002", [])])
        self.assertListEqual(list(df.columns), ["catalogNumber", "total_capitula", "n_anthesis", "n_fruiting", "n_bud", "voucher_phenological_state", "dominant_pappus_ratio", "radiate_head_fraction"])

    def test_biomarkers_lateral_vs_topdown_phyllary_melanism_root_corymb_and_acuity(self) -> None:
        ca, cb, cc = create_fixture_a_fresh_flowering_head(), create_fixture_b_fruiting_head(), create_fixture_c_compact_green_bud()
        has_pl, pl_r, pl_d = extract_biomarker_pappus_plume(cb)
        has_pp, _, pp_d = extract_biomarker_pappus_plume(np.full((120, 120, 3), 245, dtype=np.uint8))
        self.assertTrue(has_pl and pl_r > 0.18 and pl_d["laplacian_var"] > 20.0 and not has_pp and pp_d["laplacian_var"] < 10.0)
        has_y, y_r, _ = extract_biomarker_yellow_corollas(ca)
        has_by, by_r, _ = extract_biomarker_yellow_corollas(cc)
        self.assertTrue(has_y and y_r > 0.12 and not has_by and by_r < 0.05)
        erect, reflexed, inv_d = extract_biomarker_involucre_posture(cc)
        self.assertTrue(erect and not reflexed and inv_d["involucre_aspect_ratio"] >= 0.8)
        self.assertEqual((classify_single_capitulum(np.zeros((0, 0, 3), dtype=np.uint8))["head_state"], classify_single_capitulum(np.full((2, 2, 3), 200, dtype=np.uint8))["head_state"]), (HEAD_UNKNOWN, HEAD_UNKNOWN))

        # Lateral ochre vs top-down capitulum metrics
        ochre_bgr = tuple(int(c) for c in cv2.cvtColor(np.uint8([[[14, 64, 180]]]), cv2.COLOR_HSV2BGR)[0, 0])
        lat_crop = np.full((120, 100, 3), 238, dtype=np.uint8)
        cv2.rectangle(lat_crop, (35, 65), (65, 105), (35, 95, 30), -1); cv2.rectangle(lat_crop, (25, 22), (75, 65), ochre_bgr, -1)
        m_lat, m_bud = compute_capitulum_metrics(None, (0, 0, 120, 100), pixels_per_mm=10.0, crop_bgr=lat_crop, class_id=4), compute_capitulum_metrics(None, (0, 0, 120, 100), pixels_per_mm=10.0, crop_bgr=lat_crop, class_id=6)
        self.assertTrue(m_lat is not None and bool(m_lat.get("is_lateral_profile", True)) and float(m_lat["involucre_height_px"]) < 55.0 and float(m_bud["involucre_height_px"]) > float(m_lat["involucre_height_px"]) + 15.0)
        top_crop = np.full((120, 120, 3), 238, dtype=np.uint8)
        yel_bgr = tuple(int(c) for c in cv2.cvtColor(np.uint8([[[25, 220, 235]]]), cv2.COLOR_HSV2BGR)[0, 0])
        cv2.circle(top_crop, (60, 60), 44, yel_bgr, -1); cv2.circle(top_crop, (60, 60), 24, (35, 95, 30), -1)
        m_top = compute_capitulum_metrics(None, (0, 0, 120, 120), pixels_per_mm=10.0, crop_bgr=top_crop, class_id=4)
        self.assertTrue(m_top is not None and not bool(m_top.get("is_lateral_profile", True)) and all(np.isnan(m_top[k]) for k in ("involucre_height_px", "involucre_width_px", "AR_inv")))

        # Exposure-invariant phyllary tip melanism, root habit, corymb flatness, and sheet optical acuity
        def _mk_head(dark_tip: bool, shift: int = 0) -> np.ndarray:
            img = np.full((128, 128, 3), np.clip(235 + shift, 0, 255), dtype=np.uint8)
            cv2.circle(img, (64, 72), 24, (50, 115, 65), -1)
            if dark_tip:
                cv2.rectangle(img, (44, 52), (84, 66), (25, 22, 35), -1)
            return np.clip(img.astype(np.int32) + shift, 0, 255).astype(np.uint8) if shift else img

        m_dk, m_pl, m_hi = extract_capitulum_ray_and_phyllary_metrics(_mk_head(True, 0)), extract_capitulum_ray_and_phyllary_metrics(_mk_head(False, 0)), extract_capitulum_ray_and_phyllary_metrics(_mk_head(True, 18))
        self.assertTrue(m_dk["phyllary_tip_melanism_l"] > m_pl["phyllary_tip_melanism_l"] + 10.0 and abs(m_dk["phyllary_tip_melanism_l"] - m_hi["phyllary_tip_melanism_l"]) < 8.0)

        creep = extract_root_habit_and_corymb_geometry([(400, 100, 440, 380)], [(50, 120, 90, 160), (55, 200, 95, 240), (52, 280, 92, 320)], (220.0, 390.0), 10.0, True, n_rosette_shoots=3)
        tap = extract_root_habit_and_corymb_geometry([(400, 200, 560, 240)], [(40, 180, 80, 220), (140, 210, 180, 250)], (220.0, 390.0), 10.0, True, n_rosette_shoots=1)
        self.assertTrue(creep["root_spread_ar"] > tap["root_spread_ar"] * 3.0 and creep["stolon_bridge_score"] > tap["stolon_bridge_score"] and creep["corymb_flatness_ratio"] < tap["corymb_flatness_ratio"])

        sh = np.full((600, 600, 3), 240, dtype=np.uint8)
        for y0 in range(60, 540, 24):
            cv2.line(sh, (40, y0), (560, y0), (20, 20, 20), 2)
        ac_s, ac_b = compute_sheet_optical_acuity(sh, pixels_per_mm=16.0, target_px_per_mm=15.0), compute_sheet_optical_acuity(cv2.GaussianBlur(sh, (9, 9), 2.5), pixels_per_mm=16.0, target_px_per_mm=15.0)
        self.assertTrue(math.isfinite(ac_s) and ac_s > ac_b * 5.0)


if __name__ == "__main__":
    unittest.main()
