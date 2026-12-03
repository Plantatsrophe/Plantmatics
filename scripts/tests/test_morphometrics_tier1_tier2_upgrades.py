#!/usr/bin/env python3
"""Unit and warm-R contract tests for Tier 1 + Tier 2 morphometrics upgrades."""

from __future__ import annotations

import json
import math
import subprocess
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

from scripts.tests._r_session import rscript_available, run_warm_r_cmd
from scripts.vision.step02_botanical_extractors import (
    estimate_sheet_border_paper_lab,
    extract_capitulum_ray_and_phyllary_metrics,
    extract_leaf_sinus_and_lobe_traits,
    extract_leaf_vestiture_texture,
    extract_root_habit_and_corymb_geometry,
)
from scripts.vision.step02_leaf_traits_utils import evaluate_leaf_damage_and_fold_qc
from scripts.vision.step02_lm3_backfill import _unscale_contour_json
from scripts.vision.step02_vestiture_resolution_gate import (
    VestitureResolutionGate,
    compute_sheet_optical_acuity,
    prepare_physical_scale_interior_patch,
)


class TestMorphometricsTier1Tier2Upgrades(unittest.TestCase):
    """Verify Step 02 CPU extractors, Step 03/04 multi-organ upgrades, and Step 07 gates."""

    def test_01_step02_vestiture_sinus_ray_phyllary_root_extractors(self) -> None:
        """Verify all four CPU botanical extractors separate key Packera phenotypes."""
        rng = np.random.default_rng(2026)
        # 1. Glabrous dark-green blade vs. white-lanate textured blade at calibrated high-res focus
        h, w = 160, 120
        mask = np.zeros((h, w), dtype=np.uint8)
        cv2.ellipse(mask, (w // 2, h // 2), (42, 65), 0, 0, 360, 255, -1)
        paper_bgr = np.full((h, w, 3), (232, 238, 242), dtype=np.uint8)
        paper_lab = estimate_sheet_border_paper_lab(paper_bgr)

        glab_rgb = np.full((h, w, 3), (45, 95, 42), dtype=np.uint8)
        lan_rgb = np.full((h, w, 3), (218, 220, 215), dtype=np.uint8)
        # Add fine fibrous directional hairs on lanate blade
        for y_i in range(0, h, 3):
            lan_rgb[y_i, :, :] = np.clip(lan_rgb[y_i, :, :].astype(int) - 38, 0, 255).astype(np.uint8)
        lan_rgb = np.clip(lan_rgb.astype(int) + rng.integers(-12, 13, size=lan_rgb.shape), 0, 255).astype(np.uint8)

        vg = extract_leaf_vestiture_texture(
            glab_rgb, mask, paper_lab=paper_lab, pixels_per_mm=16.0, is_calibrated_mm=True, sheet_acuity=3200.0
        )
        vl = extract_leaf_vestiture_texture(
            lan_rgb, mask, paper_lab=paper_lab, pixels_per_mm=16.0, is_calibrated_mm=True, sheet_acuity=3200.0
        )
        self.assertGreater(vl["vest_white_wool_frac"], vg["vest_white_wool_frac"] + 0.40)
        self.assertGreater(vl["vest_glcm_contrast"], vg["vest_glcm_contrast"])
        self.assertGreater(vl["vest_wool_whiteness_idx"], vg["vest_wool_whiteness_idx"] + 0.15)

    def test_01b_vestiture_resolution_and_acuity_fail_closed_gate(self) -> None:
        """Verify strict fail-closed resolution, calibration, optical acuity, and interior erosion gates."""
        h, w = 160, 120
        mask = np.zeros((h, w), dtype=np.uint8)
        cv2.ellipse(mask, (w // 2, h // 2), (42, 65), 0, 0, 360, 255, -1)
        rgb = np.full((h, w, 3), (200, 205, 198), dtype=np.uint8)
        gate = VestitureResolutionGate(min_px_per_mm=15.0, target_px_per_mm=15.0, min_sheet_acuity=1800.0)

        # Uncalibrated, low-DPI (300 DPI ~ 11.8 px/mm), or soft focus (<1800) must all fail closed (NaN)
        for ppm, cal, ac in ((18.0, False, 3500.0), (11.8, True, 3500.0), (18.0, True, 900.0), (18.0, True, None)):
            out = extract_leaf_vestiture_texture(
                rgb, mask, pixels_per_mm=ppm, is_calibrated_mm=cal, sheet_acuity=ac, gate=gate
            )
            self.assertTrue(all(math.isnan(v) for v in out.values()), f"Expected all NaN for {(ppm, cal, ac)}")

        # Narrow linear segment unable to survive 1.2 mm interior erosion must return None (zero edge fallback)
        narrow = np.zeros((h, w), dtype=np.uint8)
        cv2.rectangle(narrow, (52, 10), (68, 150), 255, -1)
        self.assertIsNone(
            prepare_physical_scale_interior_patch(
                rgb, narrow, pixels_per_mm=16.0, is_calibrated_mm=True, sheet_acuity=3200.0, gate=gate
            )
        )

        # Sharp synthetic herbarium sheet (ruler/text bars) scores much higher optical acuity than blurred copy
        sheet = np.full((800, 800, 3), 240, dtype=np.uint8)
        for y0 in range(60, 740, 24):
            cv2.line(sheet, (40, y0), (760, y0), (20, 20, 20), 2)
        for x0 in range(60, 740, 20):
            cv2.line(sheet, (x0, 40), (x0, 760), (30, 30, 30), 1)
        blurred = cv2.GaussianBlur(sheet, (9, 9), 2.5)
        ac_sharp = compute_sheet_optical_acuity(sheet, pixels_per_mm=16.0, target_px_per_mm=15.0)
        ac_blur = compute_sheet_optical_acuity(blurred, pixels_per_mm=16.0, target_px_per_mm=15.0)
        self.assertTrue(math.isfinite(ac_sharp) and math.isfinite(ac_blur))
        self.assertGreater(ac_sharp, ac_blur * 5.0)

        # Macroscopic head ray/melanism metrics persist on low-DPI scans while phyllary_glcm_contrast fails closed
        head = np.full((128, 128, 3), 235, dtype=np.uint8)
        cv2.circle(head, (64, 72), 24, (50, 115, 65), -1)
        head_low = extract_capitulum_ray_and_phyllary_metrics(
            head, pixels_per_mm=11.0, is_calibrated_mm=True, sheet_acuity=3000.0, gate=gate
        )
        head_hi = extract_capitulum_ray_and_phyllary_metrics(
            head, pixels_per_mm=18.0, is_calibrated_mm=True, sheet_acuity=3000.0, gate=gate
        )
        self.assertTrue(math.isnan(head_low["phyllary_glcm_contrast"]))
        self.assertTrue(math.isfinite(head_low["ray_corona_protrusion"]))
        self.assertTrue(math.isfinite(head_hi["phyllary_glcm_contrast"]))

    def test_01c_step02_sinus_ray_phyllary_root_extractors(self) -> None:
        """Verify sinus/lobe, capitulum ray/melanism, and underground/corymb CPU extractors."""

        # 2. Dissected pinnatifid leaf sinus/lobe traits & EFA vs ECT QC split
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

        # 3. Radiate star-corona vs discoid compact cup + exposure-invariant phyllary melanism
        def _make_head(radiate: bool, dark_tip: bool, bright_shift: int = 0) -> np.ndarray:
            img = np.full((128, 128, 3), np.clip(235 + bright_shift, 0, 255), dtype=np.uint8)
            cv2.circle(img, (64, 72), 24, (50, 115, 65), -1)
            if radiate:
                for ang in np.linspace(0, 2 * math.pi, 11, endpoint=False):
                    x2 = int(64 + 52 * math.cos(ang))
                    y2 = int(72 + 52 * math.sin(ang))
                    cv2.line(img, (64, 72), (x2, y2), (35, 195, 225), 5)
            if dark_tip:
                cv2.rectangle(img, (44, 52), (84, 66), (25, 22, 35), -1)
            if bright_shift != 0:
                img = np.clip(img.astype(np.int32) + bright_shift, 0, 255).astype(np.uint8)
            return img

        rad_m = extract_capitulum_ray_and_phyllary_metrics(_make_head(True, True, 0))
        disc_m = extract_capitulum_ray_and_phyllary_metrics(_make_head(False, False, 0))
        rad_hi = extract_capitulum_ray_and_phyllary_metrics(_make_head(True, True, 18))
        self.assertGreater(rad_m["ray_corona_protrusion"], disc_m["ray_corona_protrusion"] + 0.35)
        self.assertGreater(rad_m["ray_fourier_power"], disc_m["ray_fourier_power"])
        self.assertGreater(rad_m["phyllary_tip_melanism_l"], disc_m["phyllary_tip_melanism_l"] + 10.0)
        self.assertLess(abs(rad_m["phyllary_tip_melanism_l"] - rad_hi["phyllary_tip_melanism_l"]), 8.0)

        # 4. Underground creeping rhizome/stolon vs vertical taproot + corymb geometry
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
        self.assertTrue(math.isfinite(creep["corymb_span_mm"]) and creep["corymb_span_mm"] > 10.0)
        self.assertLess(creep["corymb_flatness_ratio"], tap["corymb_flatness_ratio"])

    def test_02_work_scale_contour_unscaling_idempotence(self) -> None:
        """Verify contour unscaling divides by work_scale and preserves point count."""
        pts = [[float(7 * (i + 1)), float(14 * (i + 1))] for i in range(12)]
        raw_json = json.dumps(pts)
        unscaled = _unscale_contour_json(raw_json, inv_ws=1.0 / 0.70)
        self.assertIsNotNone(unscaled)
        decoded = json.loads(str(unscaled))
        self.assertEqual(len(decoded), 12)
        self.assertAlmostEqual(decoded[0][0], 10.0, places=3)
        self.assertAlmostEqual(decoded[0][1], 20.0, places=3)
        self.assertAlmostEqual(decoded[11][0], 120.0, places=3)
        same = _unscale_contour_json(str(unscaled), inv_ws=1.0)
        self.assertEqual(json.loads(str(same)), decoded)

    def test_03_step04_hgb_friedman_rda_and_student_t_bridge(self) -> None:
        """Verify hybrid HGB+RDA spatial/LOIO CV, rare-taxon LR alert, and Student-t ECM."""
        rng = np.random.default_rng(202612)
        with tempfile.TemporaryDirectory(prefix="t12_bridge_") as td:
            tp = Path(td)
            # 1. Classify mode: 3 imbalanced species (120, 120, 24) + institutional visual offset + native NaN organ
            n_a, n_b, n_c = 120, 120, 24
            y = ["Packera aurea"] * n_a + ["Packera obovata"] * n_b + ["Packera serpenticola"] * n_c
            n_tot = len(y)
            insts = [f"INST_{i % 6}" for i in range(n_tot)]
            inst_off = {f"INST_{k}": (k - 2.5) * 0.6 for k in range(6)}
            blocks = [f"B_{i % 12}" for i in range(n_tot)]
            pc1 = np.concatenate([rng.normal(-2.0, 0.7, n_a), rng.normal(2.0, 0.7, n_b), rng.normal(-0.3, 0.4, n_c)])
            pc2 = np.concatenate([rng.normal(0.0, 0.7, n_a), rng.normal(0.0, 0.7, n_b), rng.normal(2.8, 0.4, n_c)])
            vis_col = np.concatenate([rng.normal(-1.0, 0.5, n_a), rng.normal(1.0, 0.5, n_b), rng.normal(2.2, 0.4, n_c)])
            vis_col += np.array([inst_off[s] for s in insts])
            sparse_caul = np.concatenate([rng.normal(-1.5, 0.5, n_a), rng.normal(1.5, 0.5, n_b), rng.normal(3.2, 0.3, n_c)])
            sparse_caul[rng.random(n_tot) < 0.55] = np.nan

            df_in = pd.DataFrame({
                "is_active": [True] * (n_tot - 1) + [False],
                "species_standardized": y,
                "eff_weight": np.ones(n_tot),
                "institutionCode": insts,
                "spatial_block_id": blocks,
                "PC1": pc1, "PC2": pc2,
                "vest_white_wool_frac_std": vis_col,
                "cauline_solidity_med_std": sparse_caul,
            })
            # Force last passive specimen to look strongly like rare Packera serpenticola while LDA favors aurea
            df_in.loc[n_tot - 1, ["PC1", "PC2", "vest_white_wool_frac_std", "cauline_solidity_med_std"]] = [-0.2, 3.3, 2.5, 3.4]
            df_in["lda_p_0"] = 0.33; df_in["lda_p_1"] = 0.33; df_in["lda_p_2"] = 0.34
            df_in.loc[n_tot - 1, ["lda_p_0", "lda_p_1", "lda_p_2"]] = [0.90, 0.05, 0.05]

            in_csv, meta_js, out_csv, sum_js, bench_csv = (
                tp / "in.csv", tp / "meta.json", tp / "out.csv", tp / "sum.json", tp / "bench.csv"
            )
            df_in.to_csv(in_csv, index=False)
            meta_js.write_text(json.dumps({
                "classes": ["Packera aurea", "Packera obovata", "Packera serpenticola"],
                "hgb_cols": ["PC1", "PC2", "vest_white_wool_frac_std", "cauline_solidity_med_std"],
                "core_cols": ["PC1", "PC2", "vest_white_wool_frac_std"],
                "vis_cols": ["vest_white_wool_frac_std"],
                "prior_alpha": 0.50, "seed": 42, "hgb_blend_weight": 0.65, "rare_taxon_n_max": 100,
            }), encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, "-m", "scripts.morphometrics.step04_hgb_student_t_bridge", "classify",
                 "--input-csv", str(in_csv), "--meta-json", str(meta_js), "--output-csv", str(out_csv),
                 "--summary-json", str(sum_js), "--benchmark-csv", str(bench_csv)],
                cwd=str(PROJECT_ROOT), capture_output=True, text=True, check=False,
            )
            self.assertEqual(proc.returncode, 0, f"Bridge classify failed:\n{proc.stderr}")
            s_out = json.loads(sum_js.read_text(encoding="utf-8"))
            self.assertGreaterEqual(float(s_out["morph_spatial_cv_acc"]), 0.85)
            self.assertGreaterEqual(float(s_out["morph_loio_cv_acc"]), 0.80)
            self.assertTrue(bench_csv.exists())
            p_df = pd.read_csv(out_csv)
            self.assertEqual(str(p_df.loc[n_tot - 1, "complex_local_taxon"]), "Packera serpenticola")

            # 2. Student-t ECM mode: unimodal heavy-tailed t(df=4) -> K=1; bimodal -> K=2
            x_uni = rng.standard_t(df=4.0, size=(120, 3))
            x_bi = np.vstack([rng.normal(-2.4, 0.7, size=(60, 3)), rng.normal(2.4, 0.7, size=(60, 3))])
            for tag, mat, exp_k in (("uni", x_uni, 1), ("bi", x_bi, 2)):
                c_p, j_p = tp / f"{tag}.csv", tp / f"{tag}.json"
                pd.DataFrame(mat, columns=["V1", "V2", "V3"]).to_csv(c_p, index=False)
                p2 = subprocess.run(
                    [sys.executable, "-m", "scripts.morphometrics.step04_hgb_student_t_bridge", "student_t",
                     "--input-csv", str(c_p), "--output-json", str(j_p), "--max-k", "4", "--seed", "42"],
                    cwd=str(PROJECT_ROOT), capture_output=True, text=True, check=False,
                )
                self.assertEqual(p2.returncode, 0, f"Student-t {tag} failed:\n{p2.stderr}")
                st_res = json.loads(j_p.read_text(encoding="utf-8"))
                self.assertEqual(int(st_res["student_t_gmm_k"]), exp_k, f"Unexpected Student-t K for {tag}: {st_res}")

    def test_04_warm_r_step03_step04_step07_upgrades(self) -> None:
        """Verify Step 03 log_centsize_mm, Step 04 batch quarantine & MFA, and Step 07 diagnosability gate."""
        if not rscript_available():
            self.skipTest("Rscript not installed.")
        r_code = r"""
        if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
        source("scripts/morphometrics/step03_multiorgan_export_utils.R")
        source("scripts/morphometrics/step04_batch_quarantine_utils.R")
        source("scripts/analysis/step07_morph_diagnosability_utils.R")
        set.seed(202612L)

        # 1. Step 03 clean physical log_centsize_mm & dispersion aggregation
        leaf_d <- data.frame(
          catalogNumber = rep(c("C1", "C2"), each = 4L), plant_individual_id = 0L, leaf_zone = "basal",
          is_calibrated_mm = c(rep(TRUE, 4L), rep(FALSE, 4L)), scale_source = c(rep("ruler_calibrated", 4L), rep("uncalibrated", 4L)),
          area_mm2 = c(100, 120, 140, 160, 200, 210, 220, 230), blade_width_mm = c(10, 12, 16, 20, 15, 16, 17, 18),
          basal_cordate_index = c(0.1, 0.2, 0.4, 0.5, 0.0, 0.1, 0.1, 0.2), ECT_PC1 = c(-1.0, -0.5, 0.5, 1.0, 0.0, 0.1, 0.2, 0.3),
          C1 = c(-0.08, 0.06, -0.04, 0.02, 0.01, -0.01, 0.02, -0.02), B2 = c(0.05, -0.03, 0.04, -0.02, 0.01, 0.01, 0.01, 0.01),
          vest_white_wool_frac = c(0.02, 0.04, 0.03, 0.05, 0.60, 0.65, 0.70, 0.62), stringsAsFactors = FALSE
        )
        spec_d <- data.frame(catalogNumber = c("C1", "C2"), plant_individual_id = 0L, is_calibrated_mm = c(TRUE, FALSE), scale_source = c("ruler_calibrated", "uncalibrated"), area_mm2 = c(130, 215), stringsAsFactors = FALSE)
        spec_aug <- augment_step03_multiorgan_otu_traits(spec_d, leaf_d)
        stopifnot(is.finite(spec_aug$log_centsize_mm[1L]), is.na(spec_aug$log_centsize_mm[2L]))
        stopifnot(abs(spec_aug$abs_C1_med[1L] - 0.05) < 1e-4, spec_aug$bas_blade_wid_iqr[1L] > 0.0, spec_aug$vest_white_wool_frac[2L] > 0.60)

        # 2. Step 04 Batch Quarantine Gate + Iterative PCA Imputation + Multi-Block MFA
        n_q <- 80L; inst_q <- rep(c("NCU", "DUKE"), each = 40L); sp_q <- rep(c("Packera aurea", "Packera dubia"), 40L)
        df_q <- data.frame(
          species_standardized = sp_q, institutionCode = inst_q, regional_group = "Piedmont",
          authority_weight = 1.0, spatial_balance_weight = 1.0,
          PC1 = ifelse(sp_q == "Packera aurea", -2, 2) + rnorm(n_q, 0, 0.4),
          PC2 = rnorm(n_q, 0, 0.5),
          ECT_PC1_std = ifelse(sp_q == "Packera aurea", -1.5, 1.5) + rnorm(n_q, 0, 0.4),
          log_blade_width_mm_std = ifelse(sp_q == "Packera aurea", 1.2, -1.2) + rnorm(n_q, 0, 0.4),
          vest_bad_batch_std = ifelse(inst_q == "NCU", 2.5, -2.5) + rnorm(n_q, 0, 0.3),
          radiate_head_fraction_std = rnorm(n_q), stringsAsFactors = FALSE
        )
        bq <- evaluate_step04_batch_quarantine(df_q, c("ECT_PC1_std", "log_blade_width_mm_std", "vest_bad_batch_std", "radiate_head_fraction_std"))
        stopifnot("vest_bad_batch_std" %in% bq$quarantined_cols, "radiate_head_fraction_std" %in% bq$quarantined_cols)
        stopifnot("ECT_PC1_std" %in% bq$kept_cols, "log_blade_width_mm_std" %in% bq$kept_cols)
        df_q$log_blade_width_mm_std[c(3L, 17L, 45L)] <- NA_real_
        mfa_p <- project_multiblock_mfa_gmm_space(df_q, list(Outline = c("PC1", "PC2"), ECT = c("ECT_PC1_std"), Size = c("log_blade_width_mm_std")), ref_mask = rep(TRUE, n_q), n_pcs = 4L)
        stopifnot(!is.null(mfa_p), nrow(mfa_p$X_mfa) == n_q, all(is.finite(mfa_p$X_mfa)), length(mfa_p$block_names) == 3L)

        # 3. Step 07 Per-Species Shrinkage Precision Map & Contrast Diagnosability Gate
        X_het <- rbind(matrix(rnorm(120L, 0, 0.25), 40L, 3L), matrix(rnorm(120L, 5, 2.50), 40L, 3L))
        colnames(X_het) <- c("PC1", "PC2", "PC3")
        mus_het <- rbind("Packera serpenticola" = colMeans(X_het[1:40, ]), "Packera paupercula" = colMeans(X_het[41:80, ]))
        s_map <- compute_per_species_shrinkage_s_inv_map(X_het, list("Packera serpenticola" = 1:40, "Packera paupercula" = 41:80), rownames(mus_het), mus_het, cov(X_het))
        stopifnot(mean(diag(s_map[["Packera serpenticola"]])) > 2.0 * mean(diag(s_map[["Packera paupercula"]])))

        # Genuine 20-deme vs 20-deme split -> PASS; pure noise split -> FAIL
        n_c <- 100L; dms <- sprintf("DEME_%02d", rep(1:40, length.out = n_c))
        ia <- which(as.integer(sub("DEME_", "", dms)) <= 20L); ib <- which(as.integer(sub("DEME_", "", dms)) > 20L)
        df_sep <- data.frame(PC1 = ifelse(seq_len(n_c) %in% ia, -1.8, 1.8) + rnorm(n_c, 0, 0.8), PC2 = rnorm(n_c), log_blade_width_mm = ifelse(seq_len(n_c) %in% ia, 1.1, 1.5) + rnorm(n_c, 0, 0.12))
        df_null <- data.frame(PC1 = rnorm(n_c), PC2 = rnorm(n_c), log_blade_width_mm = rnorm(n_c))
        bg_c <- list(morph_coord_cols = c("PC1", "PC2"), morph_X = as.matrix(df_sep[, 1:2]))
        d_pass <- evaluate_step07_contrast_morph_diagnosability(df_sep, bg_c, ia, ib, spatial_deme_vec = dms, n_perm = 199L, seed = 42L)
        d_fail <- evaluate_step07_contrast_morph_diagnosability(df_null, list(morph_coord_cols = c("PC1", "PC2"), morph_X = as.matrix(df_null[, 1:2])), ia, ib, spatial_deme_vec = dms, n_perm = 199L, seed = 42L)
        stopifnot(isTRUE(d_pass$pass), d_pass$cv_auc >= 0.85, d_pass$perm_p < 0.01)
        stopifnot(!isTRUE(d_fail$pass))
        cat("TIER1_TIER2_WARM_R_OK\n")
        """
        with tempfile.TemporaryDirectory(prefix="t12_r_") as td:
            rp = Path(td) / "check_t12.R"
            rp.write_text(r_code, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(rp)], stage_key="step04", cwd=PROJECT_ROOT)
        self.assertEqual(proc.returncode, 0, f"Warm-R Tier1/2 test failed:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("TIER1_TIER2_WARM_R_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
