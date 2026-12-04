#!/usr/bin/env python3
"""Unit tests for the Step 02 Uniform Conservative Quality Floor (`step02_conservative_quality_gate.py`)."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.step02_conservative_quality_gate import (
    ConservativeQualityFloor,
    attach_lm3_leaf_quality_attrs,
    compute_sheet_sharpness_10ppm,
    evaluate_conservative_leaf_hard_floor,
)


class TestStep02ConservativeQualityGate(unittest.TestCase):
    """Verify Uniform Hard Floor catches all visual leaks while preserving Quebec, purple, dissected, and Type specimens."""

    def _pristine_simple_kwargs(self) -> dict:
        return dict(
            is_calibrated_mm=True,
            pixels_per_mm=12.4,
            sharpness_10ppm=220.0,
            is_primary_duplicate=True,
            exsiccatae_taxonomic_conflict=False,
            type_status="",
            has_lm3_bsym=True,
            lm3_gates_pass=True,
            det_conf=0.84,
            seg_conf=0.90,
            kpt_conf_min=0.95,
            is_archetypal=True,
            archetype_score=0.88,
            bilateral_dice=0.92,
            si_a=0.09,
            gi_used_frac=0.99,
            lamina_curvature=7.5,
            blade_cie_l_norm=0.58,
            area_px=38000.0,
            blade_length_mm=34.0,
            leaf_zone="basal",
            solidity=0.91,
            bilateral_lobe_symmetry=False,
        )

    def test_pristine_and_quebec_10ppm_pass(self) -> None:
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**self._pristine_simple_kwargs()), [])
        qc = self._pristine_simple_kwargs()
        qc["pixels_per_mm"] = 10.3  # QFA boreal Quebec scan (~262 DPI)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**qc), [])

    def test_gently_curved_symmetric_schweinitziana_passes_while_bent_asymmetric_fails(self) -> None:
        # Matches QFA0282088 intact P. schweinitziana basal leaves (natural slight curve, high symmetry)
        kw = self._pristine_simple_kwargs()
        kw.update(lamina_curvature=28.1, bilateral_dice=0.89, si_a=0.19, archetype_score=0.78)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**kw), [])
        # Asymmetric bent blade at 28 deg still rejected
        kw_bad = dict(kw, bilateral_dice=0.74, si_a=0.27)
        self.assertIn("FOLDED_MIDVEIN_TRACE", evaluate_conservative_leaf_hard_floor(**kw_bad))
        # Extreme U-bend (>35 deg) still rejected even if nominally symmetric
        kw_ubend = dict(kw, lamina_curvature=41.0)
        self.assertIn("FOLDED_MIDVEIN_TRACE", evaluate_conservative_leaf_hard_floor(**kw_ubend))

    def test_low_resolution_blurry_and_uncalibrated_rejected(self) -> None:
        kw = self._pristine_simple_kwargs()
        kw["pixels_per_mm"] = 8.2
        kw["sharpness_10ppm"] = 48.0
        kw["is_calibrated_mm"] = False
        flags = evaluate_conservative_leaf_hard_floor(**kw)
        self.assertNotIn("UNCALIBRATED_RULER", flags)
        self.assertIn("LOW_RESOLUTION_PX_MM", flags)
        self.assertIn("LOW_OPTICAL_SHARPNESS", flags)
        strict_mm_flags = evaluate_conservative_leaf_hard_floor(**kw, floor=ConservativeQualityFloor(require_calibrated_mm=True))
        self.assertIn("UNCALIBRATED_RULER", strict_mm_flags)

    def test_scale_free_uncalibrated_fk1_natural_and_bipinnatisect_rescue(self) -> None:
        # Uncalibrated intact leaf (PAR1/VAL1) passes dimensionless shape/ECT floor
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dict(self._pristine_simple_kwargs(), is_calibrated_mm=False)), [])
        # FK1-like intact natural simple blade (seg>=0.70, dice>=0.72, kpt_mean>=0.72, not clipped) passes
        fk1 = dict(self._pristine_simple_kwargs(), is_archetypal=False, archetype_score=0.66, det_conf=0.80, seg_conf=0.78, bilateral_dice=0.76, kpt_conf_min=0.55, kpt_conf_mean=0.79, is_crop_clipped=False)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**fk1), [])
        self.assertIn("NON_ARCHETYPAL_BLADE", evaluate_conservative_leaf_hard_floor(**dict(fk1, is_crop_clipped=True)))
        # Deeply bipinnatisect leaf (0.12 <= solidity < 0.38 with >=4 lateral lobes) passes; linear sliver fails
        bip = dict(self._pristine_simple_kwargs(), solidity=0.18, lateral_lobe_count=6, sinus_indentation_ratio=0.62, bilateral_lobe_symmetry=True, is_archetypal=False, archetype_score=0.22, det_conf=0.52, seg_conf=0.64, bilateral_dice=0.68, gi_used_frac=0.78)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**bip), [])
        sliv = dict(self._pristine_simple_kwargs(), solidity=0.22, aspect_ratio=7.8, lateral_lobe_count=0, bilateral_lobe_symmetry=False)
        self.assertIn("LINEAR_STEM_OR_TAPE_SLIVER", evaluate_conservative_leaf_hard_floor(**sliv))

    def test_four_gate_trait_audit_adjudication_quarantines(self) -> None:
        import pandas as pd
        from scripts.vision.audit_morphological_traits import _adjudicate_trait_row

        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "abaxial_cie_l_sheet_delta", "eta2_taxon": np.nan, "eta2_tech_total": np.nan, "n_valid": 42}))[0], "QUARANTINE_INSUFFICIENT_COVERAGE")
        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "blade_cie_l_q85_sheet_delta", "eta2_taxon": 0.028, "eta2_tech_total": 0.035, "n_valid": 400}))[0], "QUARANTINE_TECH_NUISANCE")
        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "plant_height_cm", "eta2_taxon": 0.14, "eta2_tech_total": 0.03, "n_valid": 380, "fna_expected_sign": 1, "fna_direction_matches": False, "fna_mw_p": 0.0004, "fna_rank_biserial_r": -0.32}))[0], "QUARANTINE_INVERTED_FNA")
        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "solidity", "eta2_taxon": 0.42, "eta2_tech_total": 0.02, "n_valid": 620, "kw_p_15sp": 1e-18, "fna_bh_q": 1e-12, "fna_direction_matches": True, "fna_mw_p": 1e-12, "fna_rank_biserial_r": 0.68}))[0], "PASS_BIOLOGICAL")

    def test_primary_type_exempt_from_optical_but_not_broken_mask(self) -> None:
        kw = self._pristine_simple_kwargs()
        kw["type_status"] = "HOLOTYPE"
        kw["is_calibrated_mm"] = False
        kw["pixels_per_mm"] = 7.5
        kw["sharpness_10ppm"] = 60.0
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**kw), [])

        kw["det_conf"] = 0.28
        flags = evaluate_conservative_leaf_hard_floor(**kw)
        self.assertIn("LOW_LM3_DET_CONF", flags)

    def test_weak_yolo_missing_bsym_dark_and_duplicates_rejected(self) -> None:
        kw = self._pristine_simple_kwargs()
        kw["det_conf"] = 0.38
        kw["seg_conf"] = 0.45
        kw["has_lm3_bsym"] = False
        kw["blade_cie_l_norm"] = 0.12
        kw["is_primary_duplicate"] = False
        kw["exsiccatae_taxonomic_conflict"] = True
        flags = evaluate_conservative_leaf_hard_floor(**kw)
        for tok in (
            "LOW_LM3_DET_CONF", "LOW_LM3_SEG_CONF", "MISSING_LM3_SYMMETRY",
            "DARK_OXIDIZED_BLADE", "NON_PRIMARY_DUPLICATE", "EXSICCATAE_TAXONOMIC_CONFLICT",
        ):
            self.assertIn(tok, flags)

    def test_dissected_frond_passes_without_archetype_penalty(self) -> None:
        kw = self._pristine_simple_kwargs()
        kw.update(
            solidity=0.52,
            bilateral_lobe_symmetry=True,
            is_archetypal=False,
            archetype_score=0.35,
            det_conf=0.54,
            seg_conf=0.68,
            bilateral_dice=0.71,
            si_a=0.26,
            gi_used_frac=0.80,
            lamina_curvature=17.5,
        )
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**kw), [])

        kw["det_conf"] = 0.34
        self.assertIn("LOW_LM3_DET_CONF", evaluate_conservative_leaf_hard_floor(**kw))

    def test_pristine_dark_purple_and_mid_det_high_arch_leaves_not_false_negatives(self) -> None:
        # Healthy dark purple-backed intact blade (QFA0013004 L=0.31) & high-arch mid-conf blade (barcode-01028397) pass!
        kw = self._pristine_simple_kwargs()
        kw.update(blade_cie_l_norm=0.31, det_conf=0.51, seg_conf=0.57, bilateral_dice=0.95, archetype_score=0.94, sharpness_10ppm=120.0)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**kw), [])
        # Crystal-clean outline (arch>=0.88, dice>=0.90) with strong partner confidence rescues GA079597/v0031150WIS false negatives
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dict(kw, det_conf=0.39, seg_conf=0.92, bilateral_dice=0.94, archetype_score=0.92)), [])
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dict(kw, det_conf=0.90, seg_conf=0.49, bilateral_dice=0.93, archetype_score=0.89)), [])
        # Decayed dark brown/black blade (DOV0065368/NO0022946 L<=0.26) and borderline outline (arch<0.83) caught!
        self.assertIn("DARK_OXIDIZED_BLADE", evaluate_conservative_leaf_hard_floor(**dict(kw, blade_cie_l_norm=0.25)))
        kw_b = dict(kw, archetype_score=0.80, bilateral_dice=0.87, seg_conf=0.72)
        self.assertIn("LOW_LM3_SEG_CONF", evaluate_conservative_leaf_hard_floor(**kw_b))

    def test_attach_lm3_quality_attrs_no_silent_fake_pass(self) -> None:
        inst = SimpleNamespace()
        attach_lm3_leaf_quality_attrs(inst, det_conf=0.81, seg_conf=0.88, b_row=None, g_row=None, ori_ok=True)
        self.assertFalse(inst.has_lm3_bsym)
        self.assertFalse(inst.lm3_gates_pass)
        self.assertAlmostEqual(inst.bilateral_dice, 0.0)
        self.assertAlmostEqual(inst.si_a, 1.0)

    def test_compute_sheet_sharpness_10ppm_separates_crisp_vs_blurry(self) -> None:
        rng = np.random.default_rng(123)
        crisp = np.full((600, 450, 3), 235, dtype=np.uint8)
        for _ in range(180):
            x, y = int(rng.integers(60, 390)), int(rng.integers(80, 520))
            cv2.circle(crisp, (x, y), int(rng.integers(2, 6)), (45, 70, 40), -1)
        blurry = cv2.GaussianBlur(crisp, (15, 15), 4.0)
        _, s_crisp = compute_sheet_sharpness_10ppm(crisp, pixels_per_mm=10.0)
        _, s_blur = compute_sheet_sharpness_10ppm(blurry, pixels_per_mm=10.0)
        self.assertGreater(s_crisp, 120.0)
        self.assertLess(s_blur, 40.0)


if __name__ == "__main__":
    unittest.main()
