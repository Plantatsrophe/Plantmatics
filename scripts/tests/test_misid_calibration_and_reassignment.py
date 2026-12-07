#!/usr/bin/env python3
"""Contract and 1-vs-4 parity tests for calibrated MisID calling and two-wave monograph reassignment."""

from __future__ import annotations

import contextlib, json, subprocess, sys, tempfile, unittest
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


def _run_r_json(code: str) -> Dict[str, object]:
    """Execute an R script file that prints one JSON line prefixed with RESULT_JSON:."""
    full_r = f"suppressPackageStartupMessages({{ library(jsonlite) }})\n{code}\n"
    with tempfile.NamedTemporaryFile("w", suffix=".R", encoding="utf-8", delete=False) as tf:
        tf.write(full_r)
        r_path = Path(tf.name)
    try:
        res = subprocess.run(["Rscript", "--vanilla", str(r_path)], cwd=str(PROJECT_ROOT), capture_output=True, text=True)
    finally:
        r_path.unlink(missing_ok=True)
    if res.returncode != 0:
        raise AssertionError(f"Rscript failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
    for line in reversed(res.stdout.splitlines()):
        if line.startswith("RESULT_JSON:"):
            return json.loads(line[len("RESULT_JSON:"):])
    raise AssertionError(f"Missing RESULT_JSON in R stdout:\n{res.stdout}\nSTDERR:\n{res.stderr}")


class TestMisidCalibrationAndReassignment(unittest.TestCase):
    """End-to-end contract tests across Steps 01, 04, 05, 07, preflight, and monograph ledger."""

    def test_step01_tier2_silver_excludes_major_herbarium_collectors(self) -> None:
        from scripts.core.step01_corpus_authority_tiers import apply_corpus_authority_tiers

        rows: List[Dict[str, object]] = []
        # General collector at major herbarium US (even carrying legacy Tier_2_Silver without habitat col) -> MUST downgrade to Tier_3_Bronze
        for i in range(1, 6):
            rows.append({
                "catalogNumber": f"US_GEN_{i}", "institutionCode": "US", "species_standardized": "Packera aurea",
                "recordedBy": "Jane Collector", "identifiedBy": "Jane Collector", "exsiccatae_key": f"EX_GEN_{i}",
                "determiner_tier": "Tier_2_Silver",
            })
        # Regional flora authority (Sorrie) -> Tier_2_Silver; core monographer (Weakley) -> Tier_1_Gold
        rows.append({
            "catalogNumber": "NCU_SORR_1", "institutionCode": "NCU", "species_standardized": "Packera dubia",
            "recordedBy": "B. Botanist", "identifiedBy": "Bruce A. Sorrie", "exsiccatae_key": "EX_SORR_1",
        })
        rows.append({
            "catalogNumber": "NCU_WEAK_1", "institutionCode": "NCU", "species_standardized": "Packera dubia",
            "recordedBy": "B. Botanist", "identifiedBy": "Alan S. Weakley", "exsiccatae_key": "EX_WEAK_1",
        })
        # Corpus-qualified multi-herbarium specialist (10 vouchers across 3 herbaria) -> Tier_2_Silver
        for i, inst in enumerate(["NCU", "DUKE", "GA", "NCU", "DUKE", "GA", "NCU", "DUKE", "GA", "NCU"], start=1):
            rows.append({
                "catalogNumber": f"SPEC_{i}", "institutionCode": inst, "species_standardized": "Packera anonyma",
                "recordedBy": f"Collector {i}", "identifiedBy": "Z. Q. Asterologist", "exsiccatae_key": f"EX_SPEC_{i}",
            })
        # Gold-corroborated exsiccatae duplicate -> Tier_2_Silver
        rows.append({
            "catalogNumber": "GOLD_EX_1", "institutionCode": "NCU", "species_standardized": "Packera anonyma",
            "recordedBy": "R. Kral", "identifiedBy": "D. K. Trock", "exsiccatae_key": "EX_SHARED_99",
        })
        rows.append({
            "catalogNumber": "DUP_EX_2", "institutionCode": "TENN", "species_standardized": "Packera anonyma",
            "recordedBy": "R. Kral", "identifiedBy": "Unknown Student", "exsiccatae_key": "EX_SHARED_99",
            "exsiccatae_gold_taxon": "Packera anonyma",
        })
        out = apply_corpus_authority_tiers(pd.DataFrame(rows)).set_index("catalogNumber")
        self.assertEqual(out.loc["US_GEN_1", "determiner_tier"], "Tier_3_Bronze")
        self.assertEqual(out.loc["NCU_SORR_1", "determiner_tier"], "Tier_2_Silver")
        self.assertEqual(out.loc["NCU_WEAK_1", "determiner_tier"], "Tier_1_Gold")
        self.assertEqual(out.loc["SPEC_1", "determiner_tier"], "Tier_2_Silver")
        self.assertEqual(out.loc["GOLD_EX_1", "determiner_tier"], "Tier_1_Gold")
        self.assertEqual(out.loc["DUP_EX_2", "determiner_tier"], "Tier_2_Silver")

    def test_step04_prior_free_bf_invariance_to_class_imbalance(self) -> None:
        from scripts.morphometrics.step04_prior_free_bf_utils import (
            build_prior_free_ensemble,
            compute_rare_taxon_lr_alerts,
            remove_class_prior,
        )

        # True likelihood ratio favors rare taxon 1 by 10:1 under 19:1 prevalence skew (95% vs 5%)
        priors = np.array([0.95, 0.05], dtype=float)
        post = np.array([[0.095 / 0.145, 0.05 / 0.145]], dtype=float)
        pf = remove_class_prior(post, priors)
        self.assertAlmostEqual(float(pf[0, 1] / pf[0, 0]), 10.0, places=4)

        y_act = np.array([0] * 19 + [1], dtype=np.int32)
        act_idx = np.arange(20, dtype=np.int32)
        P_hgb = np.vstack([np.tile([0.96, 0.04], (19, 1)), [[0.10, 0.90]], post])
        P_lda = np.vstack([np.tile([0.90, 0.10], (19, 1)), [[0.10, 0.90]], post])
        valid_lda = np.ones(21, dtype=bool)
        res = build_prior_free_ensemble(
            P_hgb, P_lda, valid_lda, act_idx, y_act, n_classes=2,
            hgb_alpha=1.0, lda_active_alpha=0.0, lda_passive_alpha=1.0, blend_w=0.5,
        )
        # Passive row 20 had post=[0.655, 0.345] under 19:1 prior -> prior-free ensemble recovers 10:1 (~0.909)
        self.assertGreater(float(res["P_pf_all"][20, 1]), 0.90)
        self.assertAlmostEqual(float(res["P_pf_all"][20, 1] / res["P_pf_all"][20, 0]), 10.0, places=4)

        P_rda = np.vstack([np.tile([0.97, 0.03], (19, 1)), [[0.05, 0.95]], [[0.04, 0.96]]])
        ens_top = np.array([0] * 19 + [1, 0], dtype=np.int32)
        alerts, lrs = compute_rare_taxon_lr_alerts(P_rda, ens_top, y_act, act_idx, rare_cls_idx=[1])
        self.assertEqual(int(alerts[20]), 1)
        self.assertGreater(float(lrs[20]), 20.0)
        self.assertEqual(int(alerts[0]), 0)

    def test_step04_r_observed_lodo_passive_isolation_native_floor_and_1vs4_parity(self) -> None:
        res = _run_r_json(
            """
            source("scripts/core/db_utils.R")
            source("scripts/morphometrics/authority_weighting_utils.R")
            set.seed(42)
            n_sp <- 64L
            n_tot <- n_sp * 2L + 2L
            sp <- c(rep("Packera aurea", n_sp), rep("Packera anonyma", n_sp), "Packera aurea", "Packera aurea")
            tier <- c(rep("Tier_1_Gold", 34L), rep("Tier_3_Bronze", 30L),
                      rep("Tier_1_Gold", 34L), rep("Tier_3_Bronze", 30L),
                      "Reassigned_Passive", "Tier_3_Bronze")
            X <- rbind(
              matrix(rnorm(n_sp * 8L, mean = 0.0, sd = 0.4), nrow = n_sp, ncol = 8L),
              matrix(rnorm(n_sp * 8L, mean = 5.0, sd = 0.4), nrow = n_sp, ncol = 8L),
              matrix(rnorm(2L * 8L, mean = 5.0, sd = 0.2), nrow = 2L, ncol = 8L)
            )
            colnames(X) <- c("PC1", "PC2", "ECT_PC1", "ECT_PC2", "cauline_solidity_med", "phyllary_tip_melanism_l", "involucre_height_mm", "log_centsize_mm")
            X_raw_obs <- X
            X_raw_obs[n_tot, 3:8] <- NA_real_
            df <- data.frame(
              catalogNumber = paste0("CAT_", seq_len(n_tot)),
              species_standardized = sp,
              determiner_tier = tier,
              is_reassigned_inbound = c(rep(FALSE, n_tot - 2L), TRUE, FALSE),
              is_type_specimen = rep(FALSE, n_tot),
              is_primary_duplicate = rep(TRUE, n_tot),
              spatial_balance_weight = rep(1.0, n_tot),
              stringsAsFactors = FALSE
            )
            for (cn in colnames(X)) df[[cn]] <- X_raw_obs[, cn]
            act <- select_adaptive_reference_anchors(df, feature_matrix = X, min_gold_pure = 10L)
            eb_w <- compute_empirical_bayes_authority_weights(df, mode = "active_passive", anchor_info = act)
            eb_c <- compute_empirical_bayes_authority_weights(df, mode = "continuous_prior_posterior", anchor_info = act)
            act_idx <- which(act$active_mask)
            g_lvls <- c("Packera anonyma", "Packera aurea")
            y_a <- sp[act_idx]; w_a <- rep(1.0, length(act_idx))
            gm <- rbind(colMeans(X[act_idx[y_a == g_lvls[1L]], , drop = FALSE]),
                        colMeans(X[act_idx[y_a == g_lvls[2L]], , drop = FALSE]))
            rownames(gm) <- g_lvls; colnames(gm) <- colnames(X)
            S_reg <- diag(0.25, ncol(X))
            neff_g <- setNames(c(34.0, 34.0), g_lvls)
            deme_v <- paste0("D_", seq_along(act_idx))
            tgt_v <- ifelse(seq_len(n_tot) >= (n_tot - 1L), "Packera anonyma", sp)

            Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
            l1 <- compute_observed_subset_lodo_d2_r(X, X_raw_obs, act_idx, y_a, w_a, g_lvls, gm, S_reg, sp, deme_v, neff_g)
            b1 <- compute_organ_block_concordance_r(df, act_idx, y_a, w_a, g_lvls, sp, tgt_v)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
            l4 <- compute_observed_subset_lodo_d2_r(X, X_raw_obs, act_idx, y_a, w_a, g_lvls, gm, S_reg, sp, deme_v, neff_g)
            b4 <- compute_organ_block_concordance_r(df, act_idx, y_a, w_a, g_lvls, sp, tgt_v)

            sub_fl <- data.frame(
              determiner_tier = c(rep("Tier_2_Silver", 13L), rep("Reassigned_Passive", 5L)),
              is_reassigned_inbound = c(rep(FALSE, 13L), rep(TRUE, 5L)),
              stringsAsFactors = FALSE
            )
            cl_in <- c(rep(1L, 12L), rep(2L, 6L))
            X_fl <- rbind(matrix(rnorm(12L * 3L, 0, 0.3), 12L, 3L), matrix(rnorm(6L * 3L, 3, 0.3), 6L, 3L))
            z_fl <- cbind(ifelse(cl_in == 1L, 0.95, 0.05), ifelse(cl_in == 2L, 0.95, 0.05))
            fl_res <- enforce_native_gmm_cluster_floor_r(sub_fl, X_fl, cl_in, rep(0.05, 18L), z_fl, 2L, "VEE", min_native_n = 4L, min_native_frac = 0.50)
            cat("RESULT_JSON:", toJSON(list(
              reass_in_anchor = act$active_mask[n_tot - 1L],
              reass_tier_src = act$anchor_tier_source[n_tot - 1L],
              reass_eb_w = max(eb_w[n_tot - 1L], eb_c[n_tot - 1L]),
              inc_df_obs = l1$self_df[n_tot],
              full_df_obs = l1$self_df[1L],
              inc_n_blocks = b1$n_observed_organ_blocks[n_tot],
              full_n_blocks = b1$n_observed_organ_blocks[1L],
              lodo_bit_exact = identical(l1$self_d2, l4$self_d2) && identical(l1$self_df, l4$self_df),
              block_bit_exact = identical(b1$n_concordant_organ_blocks, b4$n_concordant_organ_blocks),
              floor_merged_any = fl_res$merged_any,
              floor_k_after = fl_res$best_k
            ), auto_unbox = TRUE), "\\n", sep = "")
            """
        )
        self.assertFalse(bool(res["reass_in_anchor"]))
        self.assertEqual(res["reass_tier_src"], "Reassigned_Passive")
        self.assertAlmostEqual(float(res["reass_eb_w"]), 0.0, places=6)
        self.assertEqual(int(res["inc_df_obs"]), 2)
        self.assertEqual(int(res["full_df_obs"]), 8)
        self.assertEqual(int(res["inc_n_blocks"]), 1)
        self.assertGreaterEqual(int(res["full_n_blocks"]), 4)
        self.assertTrue(bool(res["lodo_bit_exact"]))
        self.assertTrue(bool(res["block_bit_exact"]))
        self.assertTrue(bool(res["floor_merged_any"]))
        self.assertEqual(int(res["floor_k_after"]), 1)

    def test_step05_native_ecotype_cluster_floor(self) -> None:
        res = _run_r_json(
            """
            source("scripts/analysis/step05_famd_ecotype_utils.R")
            set.seed(101)
            # Cluster A: 24 native rows; Cluster B: 2 native + 14 inbound rows (> 50% inbound -> MUST merge before M-null)
            df <- data.frame(
              catalogNumber = paste0("E_", seq_len(40L)),
              species_standardized = rep("Packera dubia", 40L),
              determiner_tier = c(rep("Tier_2_Silver", 26L), rep("Reassigned_Passive", 14L)),
              is_reassigned_inbound = c(rep(FALSE, 26L), rep(TRUE, 14L)),
              decimalLatitude = c(rnorm(24L, 35.5, 0.15), rnorm(16L, 36.4, 0.15)),
              decimalLongitude = c(rnorm(24L, -79.2, 0.15), rnorm(16L, -78.3, 0.15)),
              fine_soil_ph = c(rnorm(24L, 5.1, 0.12), rnorm(16L, 7.8, 0.12)),
              fine_bedrock_depth_cm = c(rnorm(24L, 150, 8), rnorm(16L, 20, 3)),
              fine_soil_sand = c(rnorm(24L, 30, 3), rnorm(16L, 76, 3)),
              stringsAsFactors = FALSE
            )
            out <- discover_famd_gmm_ecotypes(df, num_cols = c("fine_soil_ph", "fine_bedrock_depth_cm", "fine_soil_sand"), min_n_default = 8L)
            cat("RESULT_JSON:", toJSON(list(
              accepted = out$accepted,
              k_opt = out$k_opt
            ), auto_unbox = TRUE), "\\n", sep = "")
            """
        )
        self.assertFalse(bool(res["accepted"]))
        self.assertEqual(int(res["k_opt"]), 1)

    def test_step07_two_tier_misid_adjudication_and_all_guards(self) -> None:
        res = _run_r_json(
            """
            source("scripts/analysis/step07_biogeo_hybrid_utils.R")
            source("scripts/analysis/step07_misid_adjudication_utils.R")
            n <- 25L
            df <- data.frame(
              catalogNumber = c(
                "BRZ_MULTI", "SLV_LOW", "SLV_HIGH", "INC_LOW", "INC_HIGH",
                "OPEN_NOVEL", "TYPE_LOCK", "GOLD_OVRD", "OOR_BRZ", "OOR_MATCH",
                "INB_REJ", "DEME_A1", "DEME_A2", "DEME_A3", "DEME_A4",
                "SING_C1", "SING_C2", "SING_C3", "SING_C4",
                "GOLD_ANC1", "GOLD_ANC2", "MIXED_SHT", "MIXED_SHT", "CONC_SHT", "CONC_SHT"
              ),
              plant_individual_id = c(rep(0L, 21L), 1L, 2L, 1L, 2L),
              species_standardized = rep("Packera aurea", n),
              recordedBy = c(rep("J. Smith", 11L), "A. Alpha", "B. Beta", "C. Gamma", "A. Alpha",
                             rep("Solo Collector", 4L), "D. Trock", "D. Trock", rep("M. Mount", 4L)),
              regional_group = rep("Piedmont", n),
              stringsAsFactors = FALSE
            )
            tier_v <- c("Tier_3_Bronze", "Tier_2_Silver", "Tier_2_Silver", "Tier_3_Bronze", "Tier_3_Bronze",
                        "Tier_3_Bronze", "Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze", "Tier_3_Bronze",
                        "Reassigned_Passive", rep("Tier_3_Bronze", 8L), "Tier_1_Gold", "Tier_1_Gold", rep("Tier_3_Bronze", 4L))
            is_tp <- c(rep(FALSE, 6L), TRUE, rep(FALSE, 18L))
            is_inb <- c(rep(FALSE, 10L), TRUE, rep(FALSE, 14L))
            lat_v <- c(rep(35.9, 8L), 43.0, 43.0, 35.9, rep(36.0, 4L), rep(37.5, 4L), 35.9, 35.8, rep(35.9, 4L))
            lon_v <- c(rep(-79.0, 8L), -72.0, -72.0, -79.0, rep(-79.1, 4L), rep(-80.5, 4L), -79.0, -79.1, rep(-79.0, 4L))
            mv <- list(
              sp_all_vec = df$species_standardized, cat_sheet_vec = df$catalogNumber, tier_dv = tier_v,
              is_type_dv = is_tp, is_reass_in_dv = is_inb,
              usda_stat_dv = c(rep("in_range", 8L), "out_of_range", "out_of_range", rep("in_range", 15L)),
              self_neff_dv = rep(40.0, n), anchor_all = (tier_v == "Tier_1_Gold"),
              rec_by_dv = df$recordedBy, id_by_dv = rep("", n), ph_num_all = rep(6.0, n),
              retains_non_foliar_dv = c(rep(FALSE, 11L), rep(TRUE, 8L), rep(FALSE, 6L)),
              has_geno_dv = rep(FALSE, n), geno_pred_dv = rep(NA_character_, n), geno_tier_dv = rep(NA_character_, n),
              bf_pf_dv = c(9.5, 10.0, 18.0, 12.0, 28.0, 35.0, 500.0, 48.0, 5.0, 0.4, 1.5, rep(14.0, 8L), rep(0.5, 6L)),
              p_pf_given_dv = c(0.04, 0.08, 0.03, 0.03, 0.01, 0.02, 0.001, 0.01, 0.04, 0.72, 0.20, rep(0.04, 8L), rep(0.90, 6L)),
              cda_given_p_dv = rep(0.10, n),
              core_cap_dv = c(1L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, rep(1L, 8L), rep(0L, 6L)),
              n_obs_blk_dv = c(3L, 3L, 3L, 1L, 1L, 3L, 4L, 3L, 3L, 3L, 3L, rep(3L, 8L), rep(3L, 6L)),
              n_conc_blk_dv = c(2L, 2L, 2L, 1L, 1L, 2L, 4L, 2L, 2L, 2L, 1L, rep(2L, 8L), rep(0L, 6L)),
              conformal_set_dv = c(rep("Packera anonyma", 5L), "NONE", rep("Packera anonyma", 19L)),
              rf_given_p_dv = rep(0.50, n),
              pf_hgb_tx_dv = rep("Packera anonyma", n), pf_hgb_p_dv = c(0.90, 0.85, 0.92, 0.88, 0.95, 0.85, 0.99, 0.94, 0.84, 0.28, 0.60, rep(0.88, 8L), rep(0.10, 6L)),
              pf_lda_tx_dv = rep("Packera anonyma", n), pf_lda_p_dv = c(0.88, 0.85, 0.91, 0.88, 0.95, 0.85, 0.99, 0.93, 0.84, 0.28, 0.60, rep(0.88, 8L), rep(0.10, 6L)),
              multiramet_consistent_dv = c(rep(TRUE, 21L), FALSE, FALSE, TRUE, TRUE),
              sheet_idx_list = split(seq_len(n), df$catalogNumber),
              orig_cda_pred_v = rep("Packera anonyma", n), orig_has_obs_morph_v = rep(TRUE, n)
            )
            bg_ctx <- list(
              lat_vec_geo = lat_v, lon_vec_geo = lon_v, active_taxa = c("Packera aurea", "Packera anonyma"),
              has_geo_data = FALSE, taxon_states = list(), taxon_lat_range = list(), taxon_lon_range = list(),
              taxon_ll_pts = list(), state_vec_geo = rep("", n), has_geo_i = rep(FALSE, n), has_st_i = rep(FALSE, n)
            )
            mctx <- build_step07_misid_adjudication_context(df, mv, bg_ctx, is_intra = FALSE)
            run_row <- function(idx, sd2 = 22.0, sdf = 6.0, sym_d2 = 3.0, min_cd2 = 3.0) {
              r <- eval_step07_misid_adjudication_row(
                i = idx, mv = mv, bg_ctx = bg_ctx, misid_ctx = mctx, is_intra = FALSE,
                given_sp = "Packera aurea", det_t = tier_v[idx], morph_sp = "Packera anonyma",
                cda_prob = 0.90, eff_cda_prob = 0.90, cda_marg = 0.50,
                rf_sp = "Packera anonyma", rf_prob = 0.55, edaph_z = 1.0, has_obs_edaph_i = FALSE,
                min_cong_tx_i = "Packera anonyma", min_cong_d2_i = min_cd2, osr_df_i = 6.0,
                sym_tx_i = "Packera anonyma", sym_bf_i = mv$bf_pf_dv[idx], sym_pp_i = 0.90, sym_d2_i = sym_d2, sym_in_95_i = TRUE,
                self_d2_eff = sd2, self_df_i = sdf, is_type_specimen_i = is_tp[idx],
                is_extralimital_st = (mv$usda_stat_dv[idx] == "out_of_range"), is_sensu_stricto_locked_i = FALSE,
                exs_supports_given = FALSE, exs_supports_alt = FALSE, geno_supports_given = FALSE,
                sec_organ_supports_given = FALSE, vestiture_supports_given = FALSE,
                any_non_outline_supports_alt = TRUE, ok_bas_m_i = TRUE
              )
              if (r$inbound_rejected) "Inbound_Reassignment_Rejected"
              else if (r$pf_reassign_pass) "Misidentification_Reassign"
              else if (r$ambiguous_exclude_pass) "Misidentification_Exclude_Ambiguous"
              else "Protected"
            }
            out <- list(
              brz_multi = run_row(1L),
              slv_low = run_row(2L),
              slv_high = run_row(3L),
              inc_low = run_row(4L, sd2 = 12.0, sdf = 2.0, sym_d2 = 1.5),
              inc_high = run_row(5L, sd2 = 14.0, sdf = 2.0, sym_d2 = 1.2),
              open_novel = run_row(6L, sd2 = 35.0, sdf = 6.0, sym_d2 = 30.0, min_cd2 = 30.0),
              type_lock = run_row(7L),
              gold_ovrd = run_row(8L),
              oor_brz = run_row(9L),
              oor_match = run_row(10L, sd2 = 3.0),
              inb_rej = run_row(11L, sd2 = 30.0, sym_d2 = 25.0, min_cd2 = 25.0),
              deme_shield = run_row(12L),
              single_coll = run_row(16L)
            )
            st_c <- rep("Confirmed_Species", n); rc_t <- rep("Packera aurea", n)
            tr_s <- rep("Confirmed_Species", n); tr_b <- rep("Valid_Species_Concept", n)
            tr_s[23L] <- "Misidentification_Reassign"; rc_t[23L] <- "Packera anonyma"
            tr_s[24:25] <- "Misidentification_Reassign"; rc_t[24:25] <- "Packera anonyma"
            cl_ctx <- list(sp_clean_vec = df$species_standardized, t1_pure_all = rep(TRUE, n))
            mg <- apply_step07_mixed_mount_whole_sheet_guard(
              df, mv, cl_ctx, st_c, rc_t, rep("LOW", n), rep("Confirm", n), rep("", n),
              tr_b, tr_s, rep(FALSE, n), rep(NA_character_, n), rep(NA_character_, n)
            )
            out$mixed_sub <- mg$treat_sub[22:23]
            out$conc_sub <- mg$treat_sub[24:25]
            cat("RESULT_JSON:", toJSON(out, auto_unbox = TRUE), "\\n", sep = "")
            """
        )
        self.assertEqual(res["brz_multi"], "Misidentification_Reassign")
        self.assertEqual(res["slv_low"], "Protected")
        self.assertEqual(res["slv_high"], "Misidentification_Reassign")
        self.assertEqual(res["inc_low"], "Misidentification_Exclude_Ambiguous")
        self.assertEqual(res["inc_high"], "Misidentification_Reassign")
        self.assertEqual(res["open_novel"], "Protected")
        self.assertEqual(res["type_lock"], "Protected")
        self.assertEqual(res["gold_ovrd"], "Misidentification_Reassign")
        self.assertEqual(res["oor_brz"], "Misidentification_Reassign")
        self.assertEqual(res["oor_match"], "Protected")
        self.assertEqual(res["inb_rej"], "Inbound_Reassignment_Rejected")
        self.assertEqual(res["deme_shield"], "Protected")
        self.assertEqual(res["single_coll"], "Misidentification_Reassign")
        self.assertEqual(res["mixed_sub"], ["Mixed_Herbarium_Mount_Quarantine", "Mixed_Herbarium_Mount_Quarantine"])
        self.assertEqual(res["conc_sub"], ["Misidentification_Reassign", "Misidentification_Reassign"])

    def test_step05_two_wave_ledger_pingpong_eviction_no085_tierA_protection_and_1vs4_parity(self) -> None:
        from scripts.core.db import get_db_connection, populate_run_active_cohort, upsert_vouchers_records
        from scripts.pipeline.step07_focal_stage_runners import build_six_stage_commands
        from scripts.pipeline.step07_monograph_reassignment_utils import (
            build_monograph_reassignment_ledger,
            inject_passive_reassigned_vouchers,
            resolve_triage_evictions,
        )

        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            db_path = ws / "data" / "plantmatics.sqlite"
            db_path.parent.mkdir(parents=True, exist_ok=True)
            with contextlib.closing(get_db_connection(db_path=db_path, init_schema=True)) as conn:
                upsert_vouchers_records(conn, [
                    {"catalogNumber": "C_LOWCDA", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_PING", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_MIXED", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_AMBIG", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_NATIVE", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "institutionCode": "NCU"},
                ])

            g1_dir = ws / "runs" / "mono_1/00_genus_wide/01_raw_discovery" / "data" / "tables"
            g1_dir.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "C_LOWCDA", "plant_individual_id": 0, "species_standardized": "Packera aurea", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Misidentification_Reassign", "cda_posterior_prob": 0.65, "bf_prior_free_vs_given": 14.2, "p_prior_free_target": 0.89, "n_concordant_organ_blocks": 2, "multiramet_sheet_consistent": "TRUE"},
                {"catalogNumber": "C_PING", "plant_individual_id": 0, "species_standardized": "Packera aurea", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Misidentification_Reassign", "cda_posterior_prob": 0.91, "bf_prior_free_vs_given": 18.0, "p_prior_free_target": 0.91, "n_concordant_organ_blocks": 2, "multiramet_sheet_consistent": "TRUE"},
                {"catalogNumber": "C_MIXED", "plant_individual_id": 1, "species_standardized": "Packera aurea", "recommended_determination": "Packera aurea", "taxonomic_treatment_subtype": "Mixed_Herbarium_Mount_Quarantine", "cda_posterior_prob": 0.50, "bf_prior_free_vs_given": 1.0, "p_prior_free_target": 0.50, "n_concordant_organ_blocks": 1, "multiramet_sheet_consistent": "FALSE"},
                {"catalogNumber": "C_MIXED", "plant_individual_id": 2, "species_standardized": "Packera aurea", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species", "cda_posterior_prob": 0.50, "bf_prior_free_vs_given": 1.0, "p_prior_free_target": 0.50, "n_concordant_organ_blocks": 1, "multiramet_sheet_consistent": "FALSE"},
                {"catalogNumber": "C_AMBIG", "plant_individual_id": 0, "species_standardized": "Packera aurea", "recommended_determination": "Packera aurea", "taxonomic_treatment_subtype": "Misidentification_Exclude_Ambiguous", "cda_posterior_prob": 0.52, "bf_prior_free_vs_given": 3.0, "p_prior_free_target": 0.52, "n_concordant_organ_blocks": 2, "multiramet_sheet_consistent": "TRUE"},
            ]).to_csv(g1_dir / "triage_queue.csv", index=False)

            b1_dir = ws / "runs" / "mono_1/Packera_dubia/02_complex_triage" / "data" / "tables"
            b1_dir.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "C_LOWCDA", "plant_individual_id": 0, "species_standardized": "Packera dubia", "determiner_tier": "Reassigned_Passive", "is_reassigned_inbound": "TRUE", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species"},
                {"catalogNumber": "C_PING", "plant_individual_id": 0, "species_standardized": "Packera dubia", "determiner_tier": "Reassigned_Passive", "is_reassigned_inbound": "TRUE", "recommended_determination": "Packera aurea", "taxonomic_treatment_subtype": "Inbound_Reassignment_Rejected"},
            ]).to_csv(b1_dir / "triage_queue.csv", index=False)

            ev_cats, _, rej_inb, _, _ = resolve_triage_evictions(
                triage_source_raw="mono_1/00_genus_wide/01_raw_discovery",
                run_dir=ws / "runs" / "mono_1/Packera_aurea/03_intraspecific_clean",
                root_data=ws / "data", target_db_path=str(db_path), non_demo_pf=True,
            )
            self.assertEqual(ev_cats, {"C_LOWCDA", "C_PING", "C_MIXED", "C_AMBIG"})
            self.assertIn("C_MIXED", rej_inb)

            l1_csv, rows1 = build_monograph_reassignment_ledger(
                ws=ws, source_runs=["mono_1/00_genus_wide/01_raw_discovery", "mono_1/Packera_dubia/02_complex_triage"],
                ledger_csv=ws / "runs" / "mono_1" / "ledger_1.csv", db_path=db_path, wave_label="Wave_B1_Barrier", max_workers=1,
            )
            l4_csv, _ = build_monograph_reassignment_ledger(
                ws=ws, source_runs=["mono_1/00_genus_wide/01_raw_discovery", "mono_1/Packera_dubia/02_complex_triage"],
                ledger_csv=ws / "runs" / "mono_1" / "ledger_4.csv", db_path=db_path, wave_label="Wave_B1_Barrier", max_workers=4,
            )
            self.assertEqual(l1_csv.read_text(encoding="utf-8"), l4_csv.read_text(encoding="utf-8"))
            by_cat = {r["catalogNumber"]: r for r in rows1}
            self.assertEqual(by_cat["C_LOWCDA"]["ledger_status"], "Verified_Inbound")
            self.assertEqual(by_cat["C_PING"]["ledger_status"], "Rejected_Cycle_or_OSR")
            self.assertNotIn("C_MIXED", by_cat)
            self.assertNotIn("C_AMBIG", by_cat)

            df_dub = pd.DataFrame([{"catalogNumber": "C_NATIVE", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "authority_weight": 3.0}])
            merged, n_inb, inb_set = inject_passive_reassigned_vouchers(
                df_dub, focal_taxon="Packera dubia", reassigned_from=str(l1_csv), db_path=db_path, workspace_root=ws,
            )
            self.assertEqual(n_inb, 1)
            self.assertEqual(inb_set, {"C_LOWCDA"})
            inb_row = merged.set_index("catalogNumber").loc["C_LOWCDA"]
            self.assertEqual(inb_row["determiner_tier"], "Reassigned_Passive")
            self.assertAlmostEqual(float(inb_row["authority_weight"]), 0.0, places=6)
            self.assertEqual(inb_row["original_portal_taxon"], "Packera aurea")
            self.assertEqual(int(inb_row["is_reassigned_inbound"]), 1)

            with contextlib.closing(get_db_connection(db_path=db_path, init_schema=True)) as conn:
                populate_run_active_cohort(conn, run_id="mono_1/Packera_dubia/03_intraspecific_clean", voucher_rows=merged.to_dict(orient="records"), clear_existing=True)
                v_sp, v_tier = conn.execute("SELECT species_standardized, determiner_tier FROM vouchers WHERE catalogNumber = 'C_LOWCDA';").fetchone()
                c_sp, c_tier, c_orig, c_inb = conn.execute(
                    "SELECT species_standardized, determiner_tier, original_portal_taxon, is_reassigned_inbound FROM run_active_cohort WHERE run_id = 'mono_1/Packera_dubia/03_intraspecific_clean' AND catalogNumber = 'C_LOWCDA';"
                ).fetchone()
            self.assertEqual((v_sp, v_tier), ("Packera aurea", "Tier_3_Bronze"))
            self.assertEqual((c_sp, c_tier, c_orig, c_inb), ("Packera dubia", "Reassigned_Passive", "Packera aurea", 1))

            stages = build_six_stage_commands(
                run_script=PROJECT_ROOT / "run_pipeline.sh", focal_taxon="Packera dubia", prefix="mono_1/Packera_dubia/",
                discovery_run_id="mono_1/00_genus_wide/01_raw_discovery", skip_discovery=True,
                reassigned_from=str(l1_csv), extra_triage_sources=("mono_1/00_genus_wide/01_raw_discovery", "mono_1/00_genus_wide/02_purified_genus"),
            )
            cmd3 = dict((lbl, cmd) for lbl, _, cmd in stages)["Stage_3_Intraspecific_Clean"]
            ts_val = cmd3[cmd3.index("--triage-source") + 1]
            self.assertIn("01_raw_discovery", ts_val)
            self.assertIn("02_purified_genus", ts_val)
            self.assertIn("02_complex_triage", ts_val)
            self.assertIn("--reassigned-from", cmd3)


if __name__ == "__main__":
    unittest.main()
