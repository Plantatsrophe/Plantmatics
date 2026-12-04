#!/usr/bin/env python3
"""Regression suite for Phase C Step 04 zero-leakage OOF ensembles, decoupled 5-fold CV, Mondrian conformal OSR, Student-t weights, nested LRT, RRPP pairwise, and Step 05/Stage 6 polish."""

from __future__ import annotations

import json
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.morphometrics.step04_hgb_student_t_bridge import _build_group_splits
from scripts.morphometrics.step04_student_t_gmm import run_student_t_ecm_file
from scripts.tests._r_session import rscript_available, run_warm_r_cmd


class TestStep04ZeroLeakageOsrOverhaul(unittest.TestCase):
    """Verify Phase C Step 04 + Step 05/Stage 6 polish invariants."""

    def test_01_decoupled_5fold_cv_for_rare_and_single_block_endemics(self) -> None:
        """Verify _build_group_splits preserves k=5 for widespread taxa when a rare taxon has n=2 and gives single-block endemics training rows in every fold."""
        # Widespread classes 0, 1 span 10 spatial blocks; rare class 2 has n=2; narrow endemic class 3 has n=10 in ONE block!
        y = np.array([0] * 50 + [1] * 50 + [2] * 2 + [3] * 10, dtype=np.int32)
        grp = np.array(
            [f"B_{i % 10}" for i in range(50)]
            + [f"B_{i % 10}" for i in range(50)]
            + ["B_R1", "B_R2"]
            + ["B_ENDEMIC_ONLY"] * 10
        )
        splits = _build_group_splits(y, grp, n_splits=5, seed=42)
        self.assertEqual(len(splits), 5, "Rare n=2 taxon must not collapse 5-fold CV to 2-fold")
        # Every fold must have training rows for single-block endemic class 3 AND no block leakage for widespread classes 0, 1
        for tr, te in splits:
            self.assertGreater(int(np.sum(y[tr] == 3)), 0, "Single-block endemic wiped out of training fold")
            w_tr_b = set(grp[tr][np.isin(y[tr], [0, 1])])
            w_te_b = set(grp[te][np.isin(y[te], [0, 1])])
            self.assertEqual(w_tr_b.intersection(w_te_b), set(), "Widespread multi-block species leaked across folds")

    def test_02_calibrated_oas_rare_alert_low_fpr_and_temperature_blending(self) -> None:
        """Verify OAS-regularized rare-taxon alert maintains <= 0.05 OOF FPR on non-rare classes."""
        rng = np.random.default_rng(20261204)
        n_a, n_b, n_rare = 110, 110, 15
        y = ["Packera dubia"] * n_a + ["Packera aurea"] * n_b + ["Packera serpenticola"] * n_rare
        n_tot = len(y)
        df_in = pd.DataFrame({
            "is_active": [True] * n_tot,
            "species_standardized": y,
            "eff_weight": np.ones(n_tot),
            "institutionCode": [f"INST_{i % 6}" for i in range(n_tot)],
            "spatial_block_id": [f"SB_{i % 10}" for i in range(n_a + n_b)] + ["SB_SERP"] * n_rare,
            "PC1": np.concatenate([rng.normal(-1.5, 1.0, n_a), rng.normal(1.5, 1.0, n_b), rng.normal(0.0, 0.35, n_rare)]),
            "PC2": np.concatenate([rng.normal(0.0, 1.0, n_a), rng.normal(0.0, 1.0, n_b), rng.normal(3.0, 0.35, n_rare)]),
            "PC3": rng.normal(0.0, 1.0, n_tot),
            "PC4": rng.normal(0.0, 1.0, n_tot),
            "lda_p_0": [0.85] * n_a + [0.10] * n_b + [0.10] * n_rare,
            "lda_p_1": [0.10] * n_a + [0.85] * n_b + [0.10] * n_rare,
            "lda_p_2": [0.05] * n_a + [0.05] * n_b + [0.80] * n_rare,
        })
        with tempfile.TemporaryDirectory(prefix="t_oas_r_") as td:
            tp = Path(td)
            in_c, mt_j, out_c, sm_j, bn_c = tp / "in.csv", tp / "m.json", tp / "out.csv", tp / "s.json", tp / "b.csv"
            df_in.to_csv(in_c, index=False)
            mt_j.write_text(json.dumps({
                "classes": ["Packera dubia", "Packera aurea", "Packera serpenticola"],
                "hgb_cols": ["PC1", "PC2", "PC3", "PC4"],
                "core_cols": ["PC1", "PC2", "PC3", "PC4"],
                "vis_cols": [], "eb_already_applied": False, "prior_alpha": 0.50,
                "seed": 42, "hgb_blend_weight": 0.65, "rare_taxon_n_max": 50,
            }), encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, "-m", "scripts.morphometrics.step04_hgb_student_t_bridge", "classify",
                 "--input-csv", str(in_c), "--meta-json", str(mt_j), "--output-csv", str(out_c),
                 "--summary-json", str(sm_j), "--benchmark-csv", str(bn_c)],
                cwd=str(PROJECT_ROOT), capture_output=True, text=True, check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            sm = json.loads(sm_j.read_text(encoding="utf-8"))
            out_df = pd.read_csv(out_c)
            self.assertEqual(int(sm["n_spatial_folds"]), 5)
            non_rare_fpr = float(out_df.iloc[: n_a + n_b]["rare_taxon_lr_alert"].mean())
            self.assertLessEqual(non_rare_fpr, 0.055, f"OOF rare-alert FPR too high: {non_rare_fpr}")
            st_in, st_out = tp / "st_in.csv", tp / "st_out.json"
            pd.DataFrame(np.vstack([rng.normal(-3.0, 0.5, (35, 3)), rng.normal(3.0, 0.5, (35, 3))]), columns=["X1", "X2", "X3"]).to_csv(st_in, index=False)
            run_student_t_ecm_file(str(st_in), str(st_out), max_k=3, seed=42)
            st_meta = json.loads(st_out.read_text(encoding="utf-8"))
            self.assertIn("delta_bic_prev_by_k", st_meta)
            self.assertEqual(int(st_meta["student_t_gmm_k"]), 2)
            self.assertGreater(float(st_meta["delta_bic_prev_by_k"]["2"]), 10.0)
            self.assertLess(float(st_meta["delta_bic_prev_by_k"]["3"]), float(st_meta["delta_bic_vs_1"]))

    def test_03_warm_r_conformal_osr_student_t_mfa_nested_lrt_rrpp_and_polish(self) -> None:
        """Verify run-scoped Mondrian conformal OSR, Student-t weights, eigenvalue-preserving MFA, nested LRT, RRPP pairwise, and Step 05/Stage 6 polish."""
        if not rscript_available():
            self.skipTest("Rscript not installed.")
        r_code = r"""
        if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
        source("scripts/morphometrics/04_gmm_morphotools.R")
        source("scripts/analysis/step05_famd_ecotype_utils.R")
        source("scripts/analysis/step07_diagnosability_key_utils.R")

        # 1. Run-scoped OSR resolution never pools across unrelated runs & excludes ECT_PC1..2
        stopifnot(!any(c("ECT_PC1", "ECT_PC2") %in% STEP04_OSR_NON_SVD_COLS))
        td <- tempfile("t_s04_ov_"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
        on.exit(unlink(td, recursive = TRUE), add = TRUE)
        db_p <- file.path(td, "osr_scope.sqlite")
        con <- DBI::dbConnect(RSQLite::SQLite(), db_p)
        DBI::dbWriteTable(con, "pipeline_runs", data.frame(
          run_id = c("old_hist_run", "dubia_test/01_eastern_discovery"),
          start_timestamp = c("2026-01-01T00:00:00", "2026-12-03T10:00:00"),
          end_timestamp = c("2026-01-01T01:00:00", "2026-12-03T11:00:00"),
          stringsAsFactors = FALSE
        ), overwrite = TRUE)
        DBI::dbWriteTable(con, "otu_morphometrics", data.frame(
          run_id = c(rep("old_hist_run", 4L), rep("dubia_test/01_eastern_discovery", 4L)),
          species_standardized = rep(c("Packera aurea", "Packera dubia"), 4L),
          stringsAsFactors = FALSE
        ), overwrite = TRUE)
        rid_hit <- resolve_osr_reference_run_ids_r(con, "dubia_test/03_intraspecific_clean")
        rid_latest <- resolve_osr_reference_run_ids_r(con, "unrelated_run_xyz")
        DBI::dbDisconnect(con)
        stopifnot(identical(rid_hit, "dubia_test/01_eastern_discovery"))
        stopifnot(identical(rid_latest, "dubia_test/01_eastern_discovery"))

        # 2. Mondrian conformal OSR controls Type I error on heavy-tailed t_3 data
        set.seed(101L)
        X_ref <- rbind(matrix(rt(360L, df = 3), 120L, 3L), matrix(rt(360L, df = 3) + 8.0, 120L, 3L))
        y_ref <- c(rep("Packera dubia", 120L), rep("Packera aurea", 120L))
        X_in <- matrix(rt(300L, df = 3), 100L, 3L)
        X_nov <- matrix(rnorm(30L, mean = -14.0, sd = 0.5), 10L, 3L)
        X_ev <- rbind(X_in, X_nov)
        S_i <- diag(3L)
        d2_ev <- cbind(rowSums(X_ev^2), rowSums((X_ev - 8.0)^2))
        p_conf <- compute_mondrian_conformal_osr_p_r(d2_ev, X_ref, y_ref, c("Packera dubia", "Packera aurea"), S_i)
        stopifnot(mean(p_conf[1:100] < 0.05) <= 0.10, all(p_conf[101:110] < 0.05))

        # 3. Soft Student-t weights retain heavy-tailed Gold while hard-excluding extreme p<0.001 anomaly
        set.seed(202L)
        X_t5 <- matrix(rt(240L, df = 5), nrow = 80L, ncol = 3L)
        X_t5[80L, ] <- c(35.0, -30.0, 28.0)
        st_f <- fit_student_t_loc_scatter_r(X_t5, nu = 5.0)
        st_small <- fit_student_t_loc_scatter_r(X_t5[1:4, , drop = FALSE], nu = 5.0)
        stopifnot(!is.null(st_f$scale_mat), !is.null(st_small$scale_mat))
        wt_f <- compute_student_t_anchor_weights_r(X_t5, st_f$center, st_f$scale_mat, nu = 5.0, extreme_p = 0.001)
        stopifnot(mean(!wt_f$is_extreme[1:79]) >= 0.90, isTRUE(wt_f$is_extreme[80L]), wt_f$weights[80L] < 0.05)

        # 4. Eigenvalue-preserving MFA & involucre_width_mm unconditional quarantine
        stopifnot("involucre_width_mm_std" %in% STEP04_UNCONDITIONAL_QUARANTINE_COLS)
        set.seed(303L)
        n_m <- 80L
        z1 <- rnorm(n_m, 0, 3.0); z2 <- rnorm(n_m, 0, 0.8)
        df_m <- data.frame(
          PC1 = z1 + rnorm(n_m, 0, 0.2), PC2 = z2 + rnorm(n_m, 0, 0.2),
          ECT_PC1_std = z1 + rnorm(n_m, 0, 0.2), ECT_PC2_std = rnorm(n_m, 0, 0.3),
          log_centsize_mm_std = z1 * 0.6 + rnorm(n_m, 0, 0.4), log_area_mm2_std = z1 * 0.6 + rnorm(n_m, 0, 0.4)
        )
        blks <- build_step04_mfa_blocks(df_m, c("PC1", "PC2"), c("ECT_PC1_std", "ECT_PC2_std", "log_centsize_mm_std", "log_area_mm2_std"), seq_len(n_m))
        stopifnot(!("log_area_mm2_std" %in% blks$Size))
        mfa_r <- project_multiblock_mfa_gmm_space(df_m, blks, rep(TRUE, n_m), n_pcs = 3L)
        sds_m <- apply(mfa_r$X_mfa, 2L, stats::sd)
        stopifnot(abs(sds_m[1L] - 1.0) < 1e-4, sds_m[1L] > sds_m[2L] * 1.15)

        # 5. Broken-stick descending PC sort (high-variance PC3 retained even if listed after low-variance PC1/PC2)
        set.seed(404L)
        X_bs <- cbind(PC1 = rnorm(60L, 0, 0.10), PC2 = rnorm(60L, 0, 0.12), PC3 = rnorm(60L, 0, 4.0), PC4 = rnorm(60L, 0, 0.05))
        sel_bs <- .select_morphometric_subspace_core(X_bs, min_p = 2L)
        stopifnot("PC3" %in% sel_bs)

        # 6. Nested bootstrap LRT guarantees identical/nested covariance model & non-negative obs_lrt
        set.seed(505L)
        X_lrt <- rbind(matrix(rnorm(90L, -2.5, 0.6), 30L, 3L), matrix(rnorm(90L, 2.5, 0.6), 30L, 3L))
        lrt_r <- run_gmm_pair_bootstrap_lrt(X_lrt, g_null = 1L, g_alt = 2L, modelNames = c("EEI", "VVI", "EEE", "VVV"), B = 19L, seed = 42L)
        stopifnot(lrt_r$lrt_stat > 20.0, lrt_r$p_value < 0.10)
        exp_m1 <- .resolve_nested_null_model_r(lrt_r$alt_model, 1L)
        stopifnot(lrt_r$null_model %in% c(exp_m1, sub("^EE", "XX", exp_m1), sub("^E", "X", exp_m1)))
        lrt_23 <- run_gmm_pair_bootstrap_lrt(X_lrt, g_null = 2L, g_alt = 3L, modelNames = c("EEI", "VVI", "EEE", "VVV"), B = 9L, seed = 42L)
        stopifnot(identical(lrt_23$null_model, lrt_23$alt_model), lrt_23$lrt_stat >= 0.0)

        # 7. Intraspecific K=1 no_efa row does not trigger false Discordant_to_Morphotype_K1
        cda_k1 <- list(is_intraspecific_mode = TRUE, anchor_tier_source = "Passive_Projected", self_morph_mahal_d2 = 4.0, self_morph_df = 3L)
        ar_k1 <- .format_step04_anchor_audit_reason(1L, data.frame(species_standardized = "Packera dubia", determiner_tier = "Tier_3_Bronze", stringsAsFactors = FALSE), cda_k1, "Packera dubia", "Morphotype_K1", 1.0, FALSE)
        stopifnot(!isTRUE(ar_k1$flag), ar_k1$triage == "CLEAN")

        # 8. RRPP::pairwise() + morphol.disparity() works cleanly with non-uniform weights AND singleton taxon (n=1)
        set.seed(606L)
        n_r <- 41L; sp_r <- factor(c(rep("Packera aurea", 20L), rep("Packera dubia", 20L), "Packera memmingeri"))
        lc_r <- rnorm(n_r, 3.0, 0.3); Y_r <- cbind(0.5 * lc_r + ifelse(sp_r == "Packera aurea", 0.3 * lc_r, -0.3 * lc_r) + rnorm(n_r, 0, 0.05), rnorm(n_r, 0, 0.1))
        w_r <- runif(n_r, 0.4, 2.5)
        fit_r <- .run_lm_rrpp_pinned(Y_r, lc_r, sp_r, w_r, permutations = 49L, rr_par = FALSE)
        pw_r <- .run_rrpp_pairwise_and_disparity(fit_r, Y_r, lc_r, sp_r, permutations = 49L, rr_par = FALSE)
        stopifnot(is.data.frame(pw_r), nrow(pw_r) == 1L, is.finite(pw_r$angle_deg[1L]), "disparity_p" %in% names(pw_r))

        # 9. Bundled polish: Step 05 basin ecotype disambiguation & Stage 6 n>=10 key-trait floor
        lbl_w <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", nwi_wetland_system = "Palustrine", soil_silt_pct = 38, decimalLongitude = -93.0, decimalLatitude = 32.0), 1L)
        lbl_s <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", nwi_wetland_system = "Palustrine", fine_soil_sand = 68, decimalLongitude = -81.0, decimalLatitude = 32.5), 2L)
        lbl_m <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", nwi_wetland_system = "Palustrine", fine_soil_sand = 45, soil_silt_pct = 20, decimalLongitude = -76.5, decimalLatitude = 37.5), 3L)
        stopifnot(grepl("Warm_Prairie_Loam_Basin", lbl_w), grepl("Southern_Deep_Sand_Basin", lbl_s), grepl("MidAtlantic_Coastal_Basin", lbl_m))

        df_k6 <- data.frame(
          is_calibrated_mm = TRUE,
          corymb_span_mm = c(rep(20.0, 5L), rep(NA_real_, 25L), rep(80.0, 5L), rep(NA_real_, 25L)),
          blade_width_mm = c(rep(10.0, 20L), rep(NA_real_, 10L), rep(45.0, 20L), rep(NA_real_, 10L))
        )
        lin_k6 <- c(rep("L1", 30L), rep("L2", 30L))
        kt6 <- build_dichotomous_key_table(df_k6, lin_k6)
        stopifnot(!isTRUE(kt6$has_non_overlapping_iqr[kt6$trait_name == "corymb_span_mm"]))
        stopifnot(isTRUE(kt6$has_non_overlapping_iqr[kt6$trait_name == "blade_width_mm"]))

        # 10. Milestone 3: Tier_1b_Author_Hypothesis (0.75), regional 50km Silver retention, G=1:3 sub-mode protection, heterotypic clustering_active_mask, & Wilson-Hilferty z
        df_t1b <- data.frame(
          catalogNumber = paste0("T1B_", 1:20), plant_individual_id = 0L, species_standardized = "Packera dubia",
          determiner_tier = c(rep("Tier_1_Gold", 16L), "Tier_2_Silver", "Tier_2_Silver", "Tier_1b_Author_Hypothesis", "Tier_1b_Author_Hypothesis"),
          stateProvince = c(rep("NC", 18L), "AL", "GA"),
          decimalLatitude = c(rep(35.91, 18L), 33.52, 32.84), decimalLongitude = c(rep(-79.05, 18L), -86.81, -83.63),
          morph_tier_source = "Basal_Rosette", PC1 = rnorm(20L, 0.0, 0.15), PC2 = rnorm(20L, 0.0, 0.15), stringsAsFactors = FALSE
        )
        std_tiers <- .standardize_determiner_tier_vec(df_t1b)
        stopifnot(all(std_tiers[19:20] == "Tier_1b_Author_Hypothesis"))
        anc_reg <- select_adaptive_reference_anchors(df_t1b, feature_matrix = as.matrix(df_t1b[, c("PC1", "PC2")]), taxon_col = "species_standardized")
        stopifnot(!any(anc_reg$active_mask[17:18]), all(anc_reg$active_mask[19:20]))
        w_reg <- compute_authority_precision_weights(df_t1b, active_mask = anc_reg$active_mask)
        stopifnot(all(w_reg[17:18] == 0.0), mean(w_reg[1:16]) > mean(w_reg[19:20]), all(w_reg[19:20] > 0.0))

        set.seed(707L)
        df_mm <- rbind(
          data.frame(catalogNumber = paste0("MM_A_", 1:24), plant_individual_id = 0L, species_standardized = "Packera aurea", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.89, PC1 = rnorm(24L, -2.6, 0.18), PC2 = rnorm(24L, 0.2, 0.18), ECT_PC1 = rnorm(24L, -2.2, 0.18), ECT_PC2 = rnorm(24L, 0.1, 0.18), stringsAsFactors = FALSE),
          data.frame(catalogNumber = paste0("MM_B_", 1:6), plant_individual_id = 0L, species_standardized = "Packera aurea", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.88, PC1 = rnorm(6L, 3.4, 0.18), PC2 = rnorm(6L, -1.6, 0.18), ECT_PC1 = rnorm(6L, 2.9, 0.18), ECT_PC2 = rnorm(6L, -1.2, 0.18), stringsAsFactors = FALSE)
        )
        anc_mm <- select_adaptive_reference_anchors(df_mm, feature_matrix = as.matrix(df_mm[, c("PC1", "PC2", "ECT_PC1", "ECT_PC2")]), taxon_col = "species_standardized")
        stopifnot(sum(anc_mm$active_mask[25:30]) >= 5L)

        df_het <- rbind(
          df_mm[1:10, , drop = FALSE],
          data.frame(catalogNumber = "NY00232445", plant_individual_id = 0L, species_standardized = "Packera aurea", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.86, PC1 = 2.8, PC2 = -1.1, ECT_PC1 = 2.4, ECT_PC2 = -0.9, stringsAsFactors = FALSE)
        )
        df_het$type_status <- c("Holotype of Packera aurea", rep("", 9L), "Holotype of Senecio alabamensis")
        df_het$concept_synonymy_status <- c(rep("Sensu_Stricto", 10L), "Heterotypic_Synonym")
        anc_het <- select_adaptive_reference_anchors(df_het, feature_matrix = as.matrix(df_het[, c("PC1", "PC2")]), taxon_col = "species_standardized")
        stopifnot(!isTRUE(anc_het$active_mask[11L]), isTRUE(anc_het$clustering_active_mask[11L]))

        d2_cf <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 4.5), ncol = 1L)
        cf_mean <- compute_mondrian_conformal_from_d2_r(d2_cf, "SpA", rep("SpA", 10L), active_mask = c(rep(TRUE, 9L), FALSE), min_cal_n = 8L, centroid_is_sample_mean = TRUE)
        cf_ext <- compute_mondrian_conformal_from_d2_r(d2_cf, "SpA", rep("SpA", 10L), active_mask = c(rep(TRUE, 9L), FALSE), min_cal_n = 8L, centroid_is_sample_mean = FALSE)
        stopifnot(cf_mean[10L] > cf_ext[10L])
        zw <- chisq_wilson_hilferty_z_r(stats::qchisq(0.99, df = c(2, 8)), c(2, 8))
        stopifnot(all(is.finite(zw)), abs(zw[1L] - zw[2L]) < 0.08)
        cat("STEP04_OVERHAUL_WARM_R_OK\n")
        """
        with tempfile.TemporaryDirectory(prefix="t_s04_ov_") as td:
            rp = Path(td) / "check_s04_ov.R"
            rp.write_text(r_code, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(rp)], stage_key="step04", cwd=PROJECT_ROOT)
        self.assertEqual(proc.returncode, 0, f"Step 04 overhaul warm-R test failed:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("STEP04_OVERHAUL_WARM_R_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
