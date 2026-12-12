#!/usr/bin/env python3
"""Consolidated Step 05 core Spatial RF, anti-leakage, EPV budget, morphometric independence, and CLI contract tests."""

from __future__ import annotations

import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.harvest.intake.harvester import standardize_packera_taxon
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd


def _is_fin(v: object) -> bool:
    try:
        return v is not None and not isinstance(v, bool) and math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


class TestMultimodalSpatialRF(unittest.TestCase):
    """Core Step 05 Spatial RF, zero-leakage CV, EPV budget, independence, and --demo CLI suite."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.r_script_path = PROJECT_ROOT / "plantmatics" / "ecology" / "niche_and_sdm" / "05_multimodal_spatial_rf.R"
        cls._tmp_dir = tempfile.TemporaryDirectory(prefix="t_s05_rf_")
        cls._tmp = Path(cls._tmp_dir.name)
        cls.data: dict = {}
        cls.r_err: str | None = None
        if not rscript_available():
            return
        out_json = cls._tmp / "s05_core.json"
        r_file = cls._tmp / "run_s05_core.R"
        r_file.write_text(
            f"""
            suppressPackageStartupMessages({{ library(jsonlite) }})
            if (!exists("screen_predictors_within_cv_fold", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_spatial_rf_cv_utils.R")
            tmp_r <- "{cls._tmp.as_posix()}"
            res <- list()

            # 1. R standardization, organic PCA-env ecotypes, flat fallback, composite join, & RF posterior pooling
            std_ok <- standardize_packera_taxon("Packera streptanthifolia (Greene) W.A.Weber & Á.Löve") == "Packera streptanthifolia" &&
              standardize_packera_taxon("P. sanguisorbae (DC.) C.Jeffrey") == "Packera sanguisorbae" &&
              standardize_packera_taxon("Packera x memmingeri") == "Packera memmingeri"
            set.seed(123L); n_o <- 28L
            df_o <- data.frame(
              catalogNumber = sprintf("INTRA_%03d", seq_len(n_o)), species_standardized = "Packera aurea",
              determiner_tier = rep(c("Tier_1_Gold", "Tier_2_Silver"), length.out = n_o),
              latitude = c(seq(34.0, 35.4, length.out = 14L), seq(40.0, 41.8, length.out = 14L)),
              longitude = c(seq(-83.0, -81.6, length.out = 14L), seq(-76.0, -74.2, length.out = 14L)),
              coordinateUncertaintyInMeters = 200.0,
              fine_bedrock_depth_cm = c(rnorm(14L, 25, 3), rnorm(14L, 175, 5)),
              bio1_temp_mean = c(rnorm(14L, 16.5, 0.4), rnorm(14L, 8.2, 0.4)),
              fine_soil_ph = rnorm(n_o, 5.8, 0.05), fine_soil_sand = rnorm(n_o, 45.0, 0.5),
              topo_twi_30m = c(rnorm(14L, 4.5, 0.3), rnorm(14L, 9.5, 0.3)), doy = 130, delta_doy = rnorm(n_o, 0, 2), stringsAsFactors = FALSE
            )
            res_o <- resolve_analysis_group(df_o, intraspecific_mode = TRUE); u_o <- sort(unique(res_o$analysis_group))
            res_fl <- resolve_analysis_group(data.frame(catalogNumber = sprintf("FL_%02d", 1:8), species_standardized = "Packera aurea", fine_soil_ph = 6.0, stringsAsFactors = FALSE), intraspecific_mode = TRUE)
            ev_o <- c("fine_bedrock_depth_cm", "bio1_temp_mean", "fine_soil_ph", "fine_soil_sand", "topo_twi_30m")
            srf_o <- compute_spatial_rf_mems(res_o, ev_o, n_trees = 40L, intraspecific_mode = TRUE)
            imp_o <- srf_o$importance[!grepl("^MEM[0-9]+$", srf_o$importance$Predictor), , drop = FALSE]
            imp_o <- imp_o[order(imp_o$MeanDecreaseAccuracy, decreasing = TRUE), , drop = FALSE]
            imp_ed <- imp_o[imp_o$Group == "[A] Fine-Grain Edaphic & Outcrop Lithology", , drop = FALSE]
            plbl <- format_predictor_labels("fine_bedrock_depth_cm")

            v_j <- data.frame(catalogNumber = c("NCU_MULTI", "NCU_SINGLE"), species_standardized = c("Packera aurea", "Packera obovata"), latitude = c(35.6, 36.1), longitude = c(-82.5, -79.1), stringsAsFactors = FALSE)
            m_j <- data.frame(catalogNumber = c("NCU_MULTI", "NCU_MULTI", "NCU_SINGLE"), plant_individual_id = c(1L, 2L, 1L), morph_tier_source = "Basal_Rosette", basal_leaf_count = c(3L, 2L, 4L), gmm_cluster = c(1L, 2L, 1L), gmm_uncertainty = c(0.04, 0.18, 0.03), cda_predicted_taxon = c("Packera aurea", "Packera obovata", "Packera obovata"), cda_posterior_prob = c(0.94, 0.88, 0.96), cda_second_taxon = c("Packera obovata", "Packera aurea", "Packera aurea"), cda_second_posterior_prob = c(0.06, 0.12, 0.04), cda_posterior_margin = c(0.88, 0.76, 0.92), PC1 = c(-1.4, 1.3, 1.5), PC2 = c(0.2, -0.3, -0.1), petiole_length_mm = c(28.0, 11.5, 10.0), blade_length_mm = c(25.0, 29.0, 30.0), petiole_to_blade_ratio = c(1.12, 0.3966, 0.3333), plant_height_cm = c(42.0, 35.0, 38.0), scape_to_basal_leaf_ratio = c(7.9, 8.6, 9.5), is_bent_stem = c(FALSE, TRUE, FALSE), capitula_count = c(12L, 8L, 10L), involucre_height_mm = c(6.5, 5.8, 6.0), involucre_width_mm = c(5.2, 4.9, 5.0), AR_inv = c(1.25, 1.18, 1.20), ecoregion_cda_predicted = c("Blue_Ridge", "Piedmont", "Piedmont"), ecoregion_cda_posterior_prob = c(0.84, 0.79, 0.91), stringsAsFactors = FALSE)
            r_j <- data.frame(catalogNumber = c("NCU_MULTI", "NCU_SINGLE"), plant_individual_id = 0L, voucher_phenological_state = c("anthesis", "fruit"), radiate_head_fraction = c(1.0, 0.2), corymb_head_count_est = c(12L, 10L), stringsAsFactors = FALSE)
            mv_j <- left_join_by_voucher_individual(left_join_by_voucher_individual(v_j, m_j, names(m_j)), r_j, names(r_j))

            set.seed(106L); n6 <- 24L; sp6 <- rep(c("Packera aurea", "Packera obovata"), each = 12L)
            df6 <- data.frame(catalogNumber = sprintf("S6_%02d", 1:n6), plant_individual_id = 1L, species_standardized = sp6, analysis_group = sp6, determiner_tier = rep(c("Tier_1_Gold", "Tier_2_Silver"), length.out = n6), latitude = c(seq(35.0, 36.1, length.out = 12L), seq(36.2, 37.3, length.out = 12L)), longitude = c(seq(-82.5, -81.4, length.out = 12L), seq(-80.0, -78.9, length.out = 12L)), coordinateUncertaintyInMeters = 150.0, fine_soil_ph = c(rnorm(12L, 5.2, 0.15), rnorm(12L, 7.1, 0.15)), fine_soil_sand = c(rnorm(12L, 65.0, 3.0), rnorm(12L, 28.0, 3.0)), fine_bedrock_depth_cm = c(rnorm(12L, 120.0, 8.0), rnorm(12L, 35.0, 6.0)), ssurgo_rock_outcrop_pct = c(rep(2.0, 12L), rep(28.0, 12L)), topo_twi_30m = c(rnorm(12L, 9.2, 0.3), rnorm(12L, 4.8, 0.3)), doy = 120, stringsAsFactors = FALSE)
            df6$fine_soil_ph[1L] <- 7.2; df6$fine_soil_sand[1L] <- 26.0; df6$fine_bedrock_depth_cm[1L] <- 33.0; df6$topo_twi_30m[1L] <- 4.7; df6$determiner_tier[1L] <- "Tier_3_Bronze"
            srf6 <- compute_spatial_rf_mems(df6, c("fine_soil_ph", "fine_soil_sand", "fine_bedrock_depth_cm", "topo_twi_30m"), n_trees = 40L)
            cm6 <- execute_crossmodal_consensus(df6, intraspecific_mode = FALSE, rf_res = NULL); cp6 <- execute_crossmodal_consensus(df6, intraspecific_mode = FALSE, rf_res = srf6)
            df_mid <- df6; for (.cc in c("fine_soil_ph", "fine_soil_sand", "fine_bedrock_depth_cm", "ssurgo_rock_outcrop_pct", "topo_twi_30m")) df_mid[[.cc]][2L] <- mean(df6[[.cc]])
            ctb6 <- execute_crossmodal_consensus(df_mid, intraspecific_mode = FALSE, rf_res = list(oof_prob_matrix = matrix(c(0.90, 0.10, 0.03, 0.97, rep(c(0.90, 0.10), 10L), rep(c(0.10, 0.90), 12L)), nrow = n6, ncol = 2L, byrow = TRUE, dimnames = list(NULL, c("Packera aurea", "Packera obovata"))), spatial_block_cv_acc = 0.92))
            res$core <- list(
              std_ok = std_ok,
              org_ok = length(u_o) == 2L && !any(grepl("Acidic_Sand_Coastal|Upland_Piedmont_Outcrop", u_o)) && all(grepl("^Ecotype_[0-9]+_[A-Za-z0-9_]+$", u_o)) && identical(unique(res_fl$analysis_group), "Packera aurea") && imp_o$Predictor[1L] %in% c("fine_bedrock_depth_cm", "bio1_temp_mean", "topo_twi_30m") && imp_ed$Predictor[1L] %in% c("fine_bedrock_depth_cm", "topo_twi_30m") && nzchar(plbl) && plbl != "fine_bedrock_depth_cm",
              join_ok = nrow(mv_j) == 3L && identical(sort(as.integer(mv_j$plant_individual_id[mv_j$catalogNumber == "NCU_MULTI"])), c(1L, 2L)) && all(c("cda_second_taxon", "PC1", "petiole_to_blade_ratio", "plant_height_cm", "AR_inv", "ecoregion_cda_predicted", "voucher_phenological_state", "radiate_head_fraction", "corymb_head_count_est") %in% names(mv_j)) && all(mv_j$voucher_phenological_state[mv_j$catalogNumber == "NCU_MULTI"] == "anthesis"),
              pool_ok = !is.null(srf6$oof_prob_matrix) && nrow(srf6$oof_prob_matrix) == n6 && cm6$edaphic_best_fit_taxon[1L] == "Packera obovata" && cp6$edaphic_best_fit_taxon[1L] == "Packera obovata" && ctb6$edaphic_best_fit_taxon[2L] == "Packera obovata"
            )

            # 2. Held-out OOF-only CV, BIO2 maritime_continentality_idx, YAML config, narrow-endemic CV & Foliar IBE in K>=2
            set.seed(77L)
            df_cv1 <- data.frame(catalogNumber = sprintf("CV_%02d", 1:13), species_standardized = c(rep("Packera aurea", 12L), "Packera dubia"), analysis_group = c(rep("Packera aurea", 12L), "Packera dubia"), determiner_tier = "Tier_1_Gold", is_type_specimen = FALSE, is_confident_label_noise = FALSE, is_centroid_or_inst_coord = FALSE, is_training_eligible_coord = TRUE, is_edaphic_eligible_coord = TRUE, coordinateUncertaintyInMeters = 100.0, latitude = c(seq(34.0, 38.0, length.out = 12L), 42.5), longitude = c(seq(-84.0, -79.0, length.out = 12L), -72.0), bio1_temp_mean = c(rnorm(12L, 14.5, 0.35), 8.0), bio12_precip_annual = c(rnorm(12L, 1320.0, 20.0), 920.0), fine_soil_ph = c(rnorm(12L, 5.4, 0.15), 7.4), stringsAsFactors = FALSE)
            srf_cv1 <- compute_spatial_rf_mems(df_cv1, c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_ph"), n_trees = 60L)
            oof1 <- srf_cv1$rf_prediction_source == "Spatial_Block_OOF_Anchor"
            mc_df <- compute_derived_habitat_predictors(data.frame(catalogNumber = sprintf("MC_%02d", 1:6), bio2_mean_diurnal_range = c(5.5, 5.5, 5.5, 15.5, 15.5, 15.5), bio4_temp_seasonality = 800.0, bio6_min_temp_coldest_month = 2.0, stringsAsFactors = FALSE))
            cfg_s05 <- load_step05_macroecology_config("config/config.yaml")

            set.seed(99L); n_w1 <- 30L; n_w2 <- 30L; n_ne <- 15L; n_cv2 <- n_w1 + n_w2 + n_ne
            df_ne <- data.frame(catalogNumber = sprintf("NE_%03d", 1:n_cv2), species_standardized = c(rep("Packera aurea", n_w1), rep("Packera anonyma", n_w2), rep("Packera serpenticola", n_ne)), determiner_tier = "Tier_1_Gold", is_training_eligible_coord = TRUE, longitude = c(runif(n_w1, -84, -76), runif(n_w2, -84, -76), rnorm(n_ne, -82.45, 0.02)), latitude = c(runif(n_w1, 34, 41), runif(n_w2, 34, 41), rnorm(n_ne, 35.12, 0.02)), bio1_temp_mean = c(rnorm(n_w1, 12.0, 1.0), rnorm(n_w2, 16.5, 1.0), rnorm(n_ne, 13.5, 0.3)), bio12_precip_annual = c(rnorm(n_w1, 1350, 80), rnorm(n_w2, 1100, 80), rnorm(n_ne, 1850, 40)), fine_soil_ph = c(rnorm(n_w1, 6.2, 0.25), rnorm(n_w2, 5.1, 0.25), rnorm(n_ne, 6.9, 0.15)), fine_bedrock_depth_cm = c(rnorm(n_w1, 140, 15), rnorm(n_w2, 120, 15), rnorm(n_ne, 15, 5)), lithic_outcrop_index = c(rnorm(n_w1, 0.05, 0.02), rnorm(n_w2, 0.12, 0.03), rnorm(n_ne, 0.85, 0.05)), PC1 = c(rnorm(n_w1, -2.0, 0.4), rnorm(n_w2, 2.0, 0.4), rnorm(n_ne, 0.1, 0.3)), PC2 = c(rnorm(n_w1, 0.5, 0.4), rnorm(n_w2, -0.5, 0.4), rnorm(n_ne, 2.8, 0.3)), stringsAsFactors = FALSE)
            srf_ne <- compute_spatial_rf_mems(df_ne, c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_ph", "fine_bedrock_depth_cm", "lithic_outcrop_index"), n_trees = 50L, intraspecific_mode = FALSE)
            res$cv_cfg <- list(
              b_src = as.character(srf_cv1$rf_prediction_source[13L]), b_pred = as.character(srf_cv1$rf_predicted_taxon[13L]), a_oof_n = sum(oof1[1:12]),
              cv_acc = as.numeric(srf_cv1$Spatial_Block_CV_Accuracy), oof_acc = mean(as.character(srf_cv1$rf_predicted_taxon[oof1]) == df_cv1$species_standardized[oof1]),
              mc_ok = "maritime_continentality_idx" %in% names(mc_df) && all(is.finite(mc_df$maritime_continentality_idx)) && abs(mc_df$maritime_continentality_idx[1L] - mc_df$maritime_continentality_idx[4L]) > 1.0,
              cfg = cfg_s05, end_taxa = as.character(srf_ne$narrow_endemic_taxa), end_acc = as.numeric(srf_ne$Endemic_WithinRange_CV_Acc),
              has_foliar_ibe = is.data.frame(srf_ne$ibe_summary) && ("Foliar_Morphology_IBE" %in% srf_ne$ibe_summary$Modality)
            )

            # 3. Non-circular K=1 IBE, empty-raster hygiene, physiological whitelist, anti-leakage, Bronze invariance, VIF/EPV, & fold screening
            emp_e <- file.path(tmp_r, "emp_e"); for (.sd in c("polaris_30m", "solus_100m", "dem_3dep_30m")) dir.create(file.path(emp_e, .sd), recursive = TRUE, showWarnings = FALSE)
            df_rl <- data.frame(catalogNumber = c("R1", "R2", "R3", "R4"), latitude = c(35.6, 35.7, 34.2, 33.9), longitude = c(-79.1, -80.2, -78.4, -79.5), coordinateUncertaintyInMeters = c(120, 450, 2500, 14000), muname = c("Rion sandy loam, 8 to 15 percent slopes", "Mecklenburg clay loam, 2 to 8 percent slopes", "Wake-Rock outcrop complex, 2 to 15 percent slopes", "Wagram loamy sand, 0 to 6 percent slopes"), compname = c("Rion", "Mecklenburg", "Wake", "Wagram"), ssurgo_ph = c(5.3, 6.2, 4.8, 5.1), ssurgo_sand_pct = c(66, 38, 76, 84), ssurgo_clay_pct = c(15, 32, 8, 6), ssurgo_cec = c(5.8, 19.5, 4.1, 3.6), ssurgo_aws_0_50cm = c(6.4, 7.2, 2.1, 4.0), ssurgo_bedrock_depth_cm = c(160, 110, 18, 200), ssurgo_rock_outcrop_pct = c(0, 0, 45, 0), is_rock_outcrop = c(FALSE, FALSE, TRUE, FALSE), outcrop_class = c("Non-outcrop matrix", "Non-outcrop matrix", "Granitic flatrock", "Non-outcrop matrix"), stringsAsFactors = FALSE)
            cl_r <- classify_ssurgo_outcrop(muname = df_rl$muname[1L], compname = "Rion", bedrock_depth_cm = 160, rock_outcrop_pct = 0, is_demo = FALSE)
            cl_m <- classify_ssurgo_outcrop(muname = df_rl$muname[2L], compname = "Mecklenburg", bedrock_depth_cm = 110, rock_outcrop_pct = 0, is_demo = FALSE)
            cl_w <- classify_ssurgo_outcrop(muname = df_rl$muname[3L], compname = "Wake", bedrock_depth_cm = 18, rock_outcrop_pct = 45, is_demo = FALSE)
            df_ps <- extract_uncertainty_buffered_predictors(extract_sgmc_lithology(extract_micro_topography_3dep(extract_polaris_and_solus_predictors(df_rl, env_dir = emp_e, demo = FALSE), env_dir = emp_e, demo = FALSE), env_dir = emp_e, demo = FALSE), env_dir = emp_e, demo = FALSE)

            set.seed(2026L); n_k1 <- 56L; bl1 <- rep(seq(32.0, 37.5, length.out = 28L), each = 2L) + rnorm(n_k1, 0, 0.03); blo1 <- rep(seq(-84.0, -77.0, length.out = 28L), each = 2L) + rnorm(n_k1, 0, 0.03)
            df_k1 <- data.frame(catalogNumber = sprintf("DUB_%03d", 1:n_k1), plant_individual_id = 1L, species_standardized = "Packera dubia", determiner_tier = c(rep(c("Tier_1_Gold", "Tier_2_Silver"), 26L), rep("Tier_3_Bronze", 3L), "Tier_1_Gold"), coordinateUncertaintyInMeters = c(rep(180.0, n_k1 - 1L), 16000.0), latitude = bl1, longitude = blo1, gmm_cluster = 1L, PC1 = rnorm(n_k1, 0, 1), PC2 = rnorm(n_k1, 0, 0.8), aspect_ratio = rnorm(n_k1, 2.2, 0.25), doy = round(95 + 4 * (bl1 - 32) + rnorm(n_k1, 0, 6)), delta_doy = rnorm(n_k1, 0, 5.5), fine_soil_ph = rnorm(n_k1, 5.3, 0.35), fine_soil_sand = rnorm(n_k1, 76, 5.5), fine_soil_clay = rnorm(n_k1, 9, 2), fine_soil_cec = rnorm(n_k1, 4.8, 1.1), fine_bedrock_depth_cm = rnorm(n_k1, 135, 22), ssurgo_rock_outcrop_pct = 0.0, ilr_texture_1 = rnorm(n_k1, 1.6, 0.25), ilr_texture_2 = rnorm(n_k1, 0.1, 0.2), is_azonal_lithology = FALSE, bio10_mean_temp_warmest_qtr = 27.2 - 0.55 * (bl1 - 32) + rnorm(n_k1, 0, 0.35), bio12_precip_annual = rnorm(n_k1, 1220, 75), bio15_precip_seasonality = rnorm(n_k1, 16, 2.2), stringsAsFactors = FALSE)
            cv_k1 <- discover_candidate_eco_predictors(df_k1, include_pheno = FALSE); dr_k1 <- resolve_analysis_group(df_k1, intraspecific_mode = TRUE)
            srf_k1 <- compute_spatial_rf_mems(dr_k1, cv_k1, n_trees = 40L, intraspecific_mode = TRUE); nch_k1 <- run_warren_niche_identity_tests(dr_k1, cv_k1, n_perm = 10L, intraspecific_mode = TRUE)

            df_wh <- data.frame(catalogNumber = paste0("W", 1:12), fine_soil_ph = seq(4.5, 6.7, length.out = 12), ilr_texture_1 = seq(-1.2, 1.5, length.out = 12), ilr_texture_2 = seq(-0.6, 0.8, length.out = 12), fine_soil_sand = seq(25, 80, length.out = 12), fine_soil_clay = seq(35, 8, length.out = 12), soil_silt_pct = seq(40, 12, length.out = 12), fine_soil_cec = seq(4, 22, length.out = 12), fine_cfvo_pct = seq(2, 42, length.out = 12), fine_bedrock_depth_cm = seq(20, 180, length.out = 12), polaris_ph_30m = seq(4.5, 6.7, length.out = 12), ssurgo_ph = seq(4.6, 6.8, length.out = 12), ssurgo_rock_outcrop_pct = seq(0, 60, length.out = 12), ssurgo_aws_0_50cm = seq(2, 10, length.out = 12), ph_q10_buffer = seq(4.1, 6.2, length.out = 12), min_bedrock_depth_buffer_cm = seq(10, 140, length.out = 12), elevation_m = seq(100, 1200, length.out = 12), topo_slope_deg = seq(1.5, 24, length.out = 12), topo_tpi_30m = seq(-3, 4, length.out = 12), topo_hli_30m = seq(0.62, 1.02, length.out = 12), topo_twi_30m = seq(4.5, 11.5, length.out = 12), bio1_temp_mean = seq(7, 18, length.out = 12), bio3_isothermality = seq(28, 39, length.out = 12), bio7_temp_annual_range = seq(26, 37, length.out = 12), bio8_mean_temp_wettest_qtr = seq(15, 24, length.out = 12), bio9_mean_temp_driest_qtr = seq(2, 14, length.out = 12), bio12_precip_annual = seq(850, 1450, length.out = 12), bio18_precip_warmest_qtr = seq(240, 420, length.out = 12), bio19_precip_coldest_qtr = seq(180, 340, length.out = 12), delta_doy = seq(-15, 15, length.out = 12), doy = seq(95, 150, length.out = 12), stringsAsFactors = FALSE)
            cw_wh <- discover_candidate_eco_predictors(df_wh)
            forb_w <- c("bio3_isothermality", "bio7_temp_annual_range", "bio8_mean_temp_wettest_qtr", "bio9_mean_temp_driest_qtr", "bio18_precip_warmest_qtr", "bio19_precip_coldest_qtr", "delta_doy", "doy", "elevation_m", "ph_q10_buffer", "min_bedrock_depth_buffer_cm", "polaris_ph_30m", "ssurgo_ph", "ssurgo_rock_outcrop_pct", "ssurgo_aws_0_50cm", "soil_silt_pct", "fine_soil_sand", "fine_soil_clay")
            exp_w <- c("fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "fine_soil_cec", "fine_cfvo_pct", "fine_bedrock_depth_cm", "topo_slope_deg", "topo_tpi_30m", "topo_hli_30m", "topo_twi_30m", "bio1_temp_mean", "bio12_precip_annual")

            set.seed(101L); n_lk <- 80L; sp_lk <- rep(c("Packera dubia", "Packera paupercula"), each = 40L)
            df_lk <- data.frame(catalogNumber = paste0("LK_", 1:n_lk), species_standardized = sp_lk, analysis_group = sp_lk, determiner_tier = "Tier_1_Gold", coordinateUncertaintyInMeters = 200, latitude = rep(seq(36, 47, length.out = 40), 2) + rnorm(n_lk, 0, 0.05), longitude = rep(seq(-84, -76, length.out = 40), 2) + rnorm(n_lk, 0, 0.05), bio1_temp_mean = rnorm(n_lk, 11, 1), bio12_precip_annual = rnorm(n_lk, 1050, 40), fine_bedrock_depth_cm = NA_real_, stringsAsFactors = FALSE)
            df_lk$fine_bedrock_depth_cm[c(1:3, 41:43)] <- c(30, 32, 34, 150, 155, 160)
            rf_nl1 <- compute_spatial_rf_mems(df_lk, c("bio1_temp_mean", "bio12_precip_annual", "fine_bedrock_depth_cm"), n_trees = 60L)
            df_lk55 <- df_lk; df_lk55$fine_bedrock_depth_cm[1:22] <- c(40 + seq(-1.1, 1.1, length.out = 12), 160 + seq(-0.9, 0.9, length.out = 10)); df_lk55$fine_bedrock_depth_cm[41:62] <- c(40 + seq(-0.9, 0.9, length.out = 10), 160 + seq(-1.1, 1.1, length.out = 12))
            rf_nl55 <- compute_spatial_rf_mems(df_lk55, c("bio1_temp_mean", "bio12_precip_annual", "fine_bedrock_depth_cm"), n_trees = 60L)

            df_cln <- data.frame(catalogNumber = paste0("INV_", 1:24), species_standardized = rep(c("Packera dubia", "Packera anonyma"), each = 12), analysis_group = rep(c("Packera dubia", "Packera anonyma"), each = 12), determiner_tier = rep(c(rep("Tier_1_Gold", 5), rep("Tier_2_Silver", 4), rep("Tier_3_Bronze", 2), "Tier_1_Gold"), 2), is_confident_label_noise = rep(c(rep(FALSE, 11), TRUE), 2), coordinateUncertaintyInMeters = 180, latitude = rep(seq(34, 36.5, length.out = 12), 2), longitude = rep(seq(-81, -78.5, length.out = 12), 2), fine_soil_ph = c(rnorm(12, 4.9, 0.2), rnorm(12, 6.3, 0.2)), ilr_texture_1 = c(rnorm(12, 1.6, 0.2), rnorm(12, -0.3, 0.2)), bio1_temp_mean = c(rnorm(12, 16, 0.4), rnorm(12, 13.5, 0.4)), is_verified_anthesis = c(rep(TRUE, 10), FALSE, FALSE, rep(TRUE, 10), FALSE, FALSE), doy = c(rep(108, 10), NA, 260, rep(132, 10), NA, 25), cda_predicted_taxon = rep(c("Packera dubia", "Packera anonyma"), each = 12), cda_posterior_prob = 0.94, stringsAsFactors = FALSE)
            df_cor <- df_cln; br_i <- which(df_cor$determiner_tier == "Tier_3_Bronze" | df_cor$is_confident_label_noise); ar_i <- setdiff(1:24, br_i)
            df_cor$fine_soil_ph[br_i] <- c(9.5, 2.5, 9.8, 2.2, 9.2, 2.8); df_cor$ilr_texture_1[br_i] <- c(-5, 5, -4.8, 4.8, -5.2, 5.2); df_cor$bio1_temp_mean[br_i] <- c(-10, 35, -8, 38, -12, 40)
            rf_i1 <- compute_spatial_rf_mems(df_cln, c("fine_soil_ph", "ilr_texture_1", "bio1_temp_mean"), n_trees = 50L); rf_i2 <- compute_spatial_rf_mems(df_cor, c("fine_soil_ph", "ilr_texture_1", "bio1_temp_mean"), n_trees = 50L)
            ci1 <- execute_crossmodal_consensus(df_cln, rf_res = rf_i1, primary_env_vars = c("fine_soil_ph", "ilr_texture_1", "bio1_temp_mean"), primary_edaph_vars = c("fine_soil_ph", "ilr_texture_1"), primary_clim_vars = "bio1_temp_mean")
            ci2 <- execute_crossmodal_consensus(df_cor, rf_res = rf_i2, primary_env_vars = c("fine_soil_ph", "ilr_texture_1", "bio1_temp_mean"), primary_edaph_vars = c("fine_soil_ph", "ilr_texture_1"), primary_clim_vars = "bio1_temp_mean")
            imp_il <- rf_i1$importance; imp_ed2 <- imp_il[!grepl("^MEM[0-9]+$", imp_il$Predictor) & imp_il$Group == "[A] Fine-Grain Edaphic & Outcrop Lithology", , drop = FALSE]; imp_ed2 <- imp_ed2[order(imp_ed2$MeanDecreaseAccuracy, decreasing = TRUE), , drop = FALSE]

            # Composite-only geochem/wetland, cross-block VIF <= 5, EPV budgets (18 / 45 / 120), & fold-internal screening
            set.seed(202611L); sp_g1 <- rep(c("Packera serpenticola", "Packera aurea"), each = 12L)
            df_g1 <- compute_derived_habitat_predictors(data.frame(catalogNumber = sprintf("G1_%02d", 1:24), species_standardized = sp_g1, determiner_tier = "Tier_1_Gold", latitude = c(seq(35, 35.4, length.out = 12), seq(36.1, 36.6, length.out = 12)), longitude = c(seq(-83.8, -83.4, length.out = 12), seq(-81.6, -81.1, length.out = 12)), coordinateUncertaintyInMeters = 150, fine_soil_ph = c(rnorm(12, 6.4, 0.2), rnorm(12, 5.5, 0.2)), ilr_texture_1 = rnorm(24, 0.2, 0.3), ilr_texture_2 = rnorm(24, -0.1, 0.25), topo_twi_30m = c(rnorm(12, 4.2, 0.4), rnorm(12, 11.4, 0.5)), bio1_temp_mean = c(rnorm(12, 13.8, 0.4), rnorm(12, 12.6, 0.4)), bio12_precip_annual = rnorm(24, 1380, 50), soil_ca_mg_molar_ratio = c(rnorm(12, 0.12, 0.03), rnorm(12, 3.8, 0.4)), soil_ultramafic_ni_cr_index = c(rnorm(12, 2.6, 0.3), rnorm(12, 0.15, 0.05)), soil_carbonate_c_pct = c(rnorm(12, 0.05, 0.01), rnorm(12, 2.2, 0.3)), is_nwi_wetland = c(rep(0L, 12), rep(1L, 12)), nwi_wetland_system = c(rep("UPL", 12), rep("PEM1A", 12)), nwi_wetland_dist_m = c(runif(12, 220, 480), runif(12, 0, 12)), nwpl_indicator_code = c(rep("FACU", 12), rep("FACW", 12)), nwpl_wetland_score = c(rep(4, 12), rep(2, 12)), stringsAsFactors = FALSE))
            cg1 <- discover_candidate_eco_predictors(df_g1, include_pheno = FALSE); ct_g1 <- evaluate_multiclass_substrate_contingency(df_g1)
            sp_g2 <- rep(c("Packera dubia", "Packera anonyma"), each = 15L); s_g2 <- ifelse(sp_g2 == "Packera dubia", -1, 1); u1 <- stats::resid(stats::lm(rnorm(30) ~ s_g2)); u2 <- stats::resid(stats::lm(rnorm(30) ~ u1 + s_g2)); u1 <- u1 / sd(u1); u2 <- u2 / sd(u2)
            df_g2 <- data.frame(fine_soil_ph = c(rnorm(15, 4.9, 0.3), rnorm(15, 6.2, 0.3)), wetland_seepage_index = u1 + 0.6 * s_g2, topo_twi_30m = round(6.5 + 3.2 * (u1 + 0.6 * s_g2), 5), bio1_temp_mean = 14 + u2 - 0.5 * s_g2, elevation_m = round(2500 - 130 * (14 + u2 - 0.5 * s_g2), 5), bio12_precip_annual = rnorm(30, 1200, 90), stringsAsFactors = FALSE)
            bs_g2 <- screen_collinear_predictors_by_block(df_g2, cor.threshold = 0.70, vif.threshold = 5.0, anchor_groups = sp_g2)
            R_g2 <- stats::cor(df_g2[, bs_g2$kept_vars, drop = FALSE])
            mk_epv <- function(na, nb = 0L) {{ nt <- na + nb; nh <- floor(na / 2L); sa <- c(rep("Packera serpenticola", nh), rep("Packera anonyma", na - nh)); sv <- c(sa, rep("Packera anonyma", nb)); sf <- c(ifelse(sa == "Packera serpenticola", 1, -1), rep(-1, nb)); Q <- qr.Q(qr(stats::resid(stats::lm(matrix(rnorm(na * 16L), na, 16L) ~ ifelse(sa == "Packera serpenticola", 1, -1))))) * sqrt(na - 1L); if (nb > 0L) Q <- rbind(Q, matrix(rnorm(nb * 16L), nb, 16L)); d <- as.data.frame(Q, stringsAsFactors = FALSE); names(d) <- c("fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "fine_soil_cec", "fine_cfvo_pct", "fine_bedrock_depth_cm", "lithic_outcrop_index", "wetland_seepage_index", "topo_slope_deg", "topo_tpi_30m", "topo_hli_30m", "bio1_temp_mean", "bio4_temp_seasonality", "bio12_precip_annual", "bio15_precip_seasonality", "summer_moisture_deficit_idx"); d$fine_soil_ph <- d$fine_soil_ph + 1.2 * sf; d$bio1_temp_mean <- d$bio1_temp_mean - 1.2 * sf; d$catalogNumber <- sprintf("E_%d_%03d", na, 1:nt); d$species_standardized <- sv; d$analysis_group <- sv; d$determiner_tier <- c(rep("Tier_1_Gold", na), rep("Tier_3_Bronze", nb)); d$coordinateUncertaintyInMeters <- 200; d$latitude <- seq(34.5, 37.8, length.out = nt) + rnorm(nt, 0, 0.05); d$longitude <- seq(-83.5, -79.0, length.out = nt) + rnorm(nt, 0, 0.05); d }}
            df_e18 <- mk_epv(18L, 4L); srf_e18 <- compute_spatial_rf_mems(df_e18, discover_candidate_eco_predictors(df_e18, include_pheno = FALSE), n_trees = 30L)
            df_e45 <- mk_epv(45L); srf_e45 <- compute_spatial_rf_mems(df_e45, discover_candidate_eco_predictors(df_e45, include_pheno = FALSE), n_trees = 30L)
            df_e120 <- mk_epv(120L); srf_e120 <- compute_spatial_rf_mems(df_e120, discover_candidate_eco_predictors(df_e120, include_pheno = FALSE), n_trees = 30L)

            set.seed(202611L); bid_f <- rep(1:4, each = 12L); y_f <- factor(unlist(lapply(1:4, function(b) sample(c(rep("A", 6L), rep("B", 6L))))))
            c10 <- c("bio1_temp_mean", "bio2_mean_diurnal_range", "bio4_temp_seasonality", "bio5_max_temp_warmest_month", "bio6_min_temp_coldest_month", "bio10_mean_temp_warmest_qtr", "bio11_mean_temp_coldest_qtr", "bio12_precip_annual", "bio14_precip_driest_month", "bio15_precip_seasonality")
            e14 <- c("fine_ph_0_15cm", "fine_clay_pct", "fine_sand_pct", "fine_silt_pct", "fine_soc_g_kg", "fine_cec_cmol_kg", "fine_bdod_kg_dm3", "fine_bedrock_depth_cm", "polaris_ph_0_15cm", "solus_ph_0_15cm", "solus_clay_0_15cm", "ssurgo_aws_150cm", "lithic_outcrop_index", "ultramafic_calcareous_gradient")
            t4 <- c("topo_slope_deg", "topo_tpi_30m", "topo_hli_30m", "elevation_m"); a28 <- c(c10, e14, t4)
            zc <- rnorm(48); ze <- rnorm(48); zt <- rnorm(48); Xb <- as.data.frame(c(setNames(lapply(c10, function(.) 0.85 * zc + 0.35 * rnorm(48)), c10), setNames(lapply(e14, function(.) 0.85 * ze + 0.35 * rnorm(48)), e14), setNames(lapply(t4, function(.) 0.85 * zt + 0.35 * rnorm(48)), t4)), check.names = FALSE)
            for (nm in a28) Xb[[nm]][sample.int(48L, 3L)] <- NA_real_
            oof_p <- rep(NA_character_, 48L); fp_v <- integer(4L); fl_v <- integer(4L); max_tm <- 0; max_md <- 0
            for (f in 1:4) {{ tr <- which(bid_f != f); te <- which(bid_f == f); fl_v[f] <- as.integer(floor(length(tr) / 5)); Xf <- Xb; Xf[te[1L], a28] <- 9e6; s1 <- screen_predictors_within_cv_fold(Xf[tr, , drop = FALSE], a28, c10, e14, t4, y_tr = y_f[tr], cor.threshold = 0.70, vif.threshold = 5.0, intraspecific_mode = FALSE); s2 <- screen_predictors_within_cv_fold(Xb[tr, , drop = FALSE], a28, c10, e14, t4, y_tr = y_f[tr], cor.threshold = 0.70, vif.threshold = 5.0, intraspecific_mode = FALSE); fp_v[f] <- length(s1$selected_vars); max_tm <- max(max_tm, max(abs(s1$train_medians), na.rm = TRUE)); max_md <- max(max_md, max(abs(s1$train_medians - s2$train_medians), na.rm = TRUE)); pr <- stats::predict(ranger::ranger(y ~ ., data = data.frame(y = y_f[tr], s1$X_tr_imp, check.names = FALSE), num.trees = 80L, probability = TRUE, num.threads = 1L, seed = 202611L + f), data = apply_fold_imputation(Xf[te, , drop = FALSE], s1$selected_vars, s1$train_medians), num.threads = 1L)$predictions; oof_p[te] <- colnames(pr)[max.col(pr, ties.method = "first")] }}
            tb <- table(factor(y_f, levels = c("A", "B")), factor(oof_p, levels = c("A", "B"))); po <- sum(diag(tb)) / 48; pe <- sum(rowSums(tb) * colSums(tb)) / (48^2); fk <- if ((1 - pe) > 1e-12) (po - pe) / (1 - pe) else 0

            # 4. Step 05 morphometric independence (zero Step 07 source) & min() bedrock buffer
            sol_d <- file.path(tmp_r, "env_ind", "solus_100m"); dir.create(sol_d, recursive = TRUE, showWarnings = FALSE)
            r_bi <- terra::rast(xmin = -80.04, xmax = -79.96, ymin = 35.96, ymax = 36.04, nrows = 60, ncols = 60, crs = "EPSG:4326"); terra::values(r_bi) <- 180.0; r_bi[terra::cellFromXY(r_bi, cbind(-80.001, 36.000))] <- 18.0
            terra::writeRaster(r_bi, file.path(sol_d, "anylithicdpt_cm_p.tif"), overwrite = TRUE)
            bi_o <- extract_uncertainty_buffered_predictors(data.frame(catalogNumber = "FL_1", latitude = 36.0, longitude = -80.0, coordinateUncertaintyInMeters = 350.0, stringsAsFactors = FALSE), env_dir = file.path(tmp_r, "env_ind"), demo = FALSE)
            set.seed(2027L); hab <- rep(c("Flatrock", "Sandhills", "CoastalDune", "WesternPrairie"), each = 16L); nt_d <- length(hab)
            lv_d <- ifelse(hab == "Flatrock", 34.65 + rnorm(nt_d, 0, 0.04), ifelse(hab == "Sandhills", 34.60 + rnorm(nt_d, 0, 0.04), ifelse(hab == "CoastalDune", 33.85 + rnorm(nt_d, 0, 0.08), 34.10 + rnorm(nt_d, 0, 0.25))))
            lov_d <- ifelse(hab == "Flatrock", -80.55 + rnorm(nt_d, 0, 0.04), ifelse(hab == "Sandhills", -80.48 + rnorm(nt_d, 0, 0.04), ifelse(hab == "CoastalDune", -78.00 + rnorm(nt_d, 0, 0.08), -94.20 + rnorm(nt_d, 0, 0.30))))
            df_d <- data.frame(catalogNumber = sprintf("PD_%03d", 1:nt_d), plant_individual_id = 1L, species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", coordinateUncertaintyInMeters = 200.0, latitude = lv_d, longitude = lov_d, decimalLatitude = lv_d, decimalLongitude = lov_d, gmm_cluster = 1L, cda_predicted_taxon = "Morphotype_K1", morphometric_outlier_flag = FALSE, PC1 = rnorm(nt_d, 0, 0.6), PC2 = rnorm(nt_d, 0, 0.5), doy = round(102 + rnorm(nt_d, 0, 5)), delta_doy = rnorm(nt_d, 0, 4), is_verified_anthesis = TRUE, fine_bedrock_depth_cm = ifelse(hab == "Flatrock", rnorm(nt_d, 22, 6), rnorm(nt_d, 185, 5)), min_bedrock_depth_buffer_cm = ifelse(hab == "Flatrock", rnorm(nt_d, 14, 4), rnorm(nt_d, 178, 8)), fine_cfvo_pct = ifelse(hab == "Flatrock", rnorm(nt_d, 38, 5), rnorm(nt_d, 6, 2)), ssurgo_rock_outcrop_pct = ifelse(hab == "Flatrock", runif(nt_d, 30, 65), 0), ssurgo_aws_0_50cm = ifelse(hab == "Flatrock", rnorm(nt_d, 1.8, 0.3), ifelse(hab == "Sandhills", rnorm(nt_d, 2.9, 0.4), ifelse(hab == "CoastalDune", rnorm(nt_d, 3.4, 0.5), rnorm(nt_d, 10.5, 0.9)))), fine_soil_ph = ifelse(hab %in% c("Flatrock", "Sandhills"), rnorm(nt_d, 4.8, 0.2), ifelse(hab == "CoastalDune", rnorm(nt_d, 6.7, 0.25), rnorm(nt_d, 6.9, 0.3))), fine_soil_cec = ifelse(hab == "WesternPrairie", rnorm(nt_d, 34, 5), rnorm(nt_d, 4.5, 1.2)), ilr_texture_1 = ifelse(hab %in% c("Sandhills", "CoastalDune"), rnorm(nt_d, 2.3, 0.2), ifelse(hab == "Flatrock", rnorm(nt_d, 1.1, 0.2), rnorm(nt_d, -0.8, 0.25))), ilr_texture_2 = ifelse(hab == "WesternPrairie", rnorm(nt_d, 0.9, 0.15), rnorm(nt_d, -0.2, 0.15)), bio4_temp_seasonality = ifelse(hab == "CoastalDune", rnorm(nt_d, 560, 18), ifelse(hab == "WesternPrairie", rnorm(nt_d, 835, 22), rnorm(nt_d, 690, 20))), bio6_min_temp_coldest_month = ifelse(hab == "CoastalDune", rnorm(nt_d, 4.8, 0.5), ifelse(hab == "WesternPrairie", rnorm(nt_d, -2.5, 0.6), rnorm(nt_d, 0.5, 0.5))), bio10_mean_temp_warmest_qtr = ifelse(hab == "WesternPrairie", rnorm(nt_d, 27.8, 0.4), rnorm(nt_d, 25.8, 0.4)), bio14_precip_driest_month = ifelse(hab == "WesternPrairie", rnorm(nt_d, 42, 6), rnorm(nt_d, 88, 7)), stringsAsFactors = FALSE)
            rc_d <- resolve_analysis_group(df_d, intraspecific_mode = TRUE); df_dm <- df_d; df_dm$gmm_cluster <- sample(1:3, nt_d, TRUE); df_dm$PC1 <- rnorm(nt_d, 50, 20); df_dm$cda_predicted_taxon <- sample(c("Packera anonyma", "Packera paupercula"), nt_d, TRUE); df_dm$morphometric_outlier_flag <- sample(c(TRUE, FALSE), nt_d, TRUE)
            rm_d <- resolve_analysis_group(df_dm, intraspecific_mode = TRUE); cd_d <- discover_candidate_eco_predictors(rc_d, include_pheno = FALSE)
            sc_d <- compute_spatial_rf_mems(rc_d, cd_d, n_trees = 40L, intraspecific_mode = TRUE); sm_d <- compute_spatial_rf_mems(rm_d, cd_d, n_trees = 40L, intraspecific_mode = TRUE)

            res$zt <- list(
              emp_ok = !isTRUE(cl_r$is_rock_outcrop) && !isTRUE(cl_m$is_rock_outcrop) && isTRUE(cl_w$is_rock_outcrop) && all(is.na(df_ps$polaris_ph_30m)) && all(is.na(df_ps$topo_tpi_30m)) && all(is.finite(df_ps$topo_slope_deg)) && identical(df_ps$is_edaphic_eligible_coord, c(TRUE, TRUE, FALSE, FALSE)) && identical(df_ps$is_clim_eligible_coord, c(TRUE, TRUE, TRUE, FALSE)) && !df_ps$is_azonal_lithology[1L] && df_ps$is_azonal_lithology[3L],
              k1_ok = !any(c("is_azonal_lithology", "ssurgo_rock_outcrop_pct") %in% cv_k1) && identical(unique(dr_k1$analysis_group), "Packera dubia") && isTRUE(srf_k1$single_lineage_mode) && srf_k1$rf_prediction_source[n_k1] == "Passive_Projection_High_Uncertainty" && srf_k1$rf_prediction_source[n_k1 - 1L] == "Passive_Projection_Bronze" && nrow(srf_k1$ibe_summary) >= 1L && all(srf_k1$ibe_summary$Partial_RDA_p > 0.01) && nch_k1$summary$Schoener_D[1L] == 1.0,
              wl_ok = !any(forb_w %in% cw_wh) && all(exp_w %in% cw_wh) && !("fine_bedrock_depth_cm" %in% rf_nl1$importance$Predictor) && rf_nl1$Spatial_Block_CV_Accuracy < 0.72 && ("fine_bedrock_depth_cm" %in% rf_nl55$importance$Predictor) && rf_nl55$Spatial_Block_CV_Accuracy < 0.72,
              inv_ok = max(abs(rf_i1$oof_prob_matrix[ar_i, ] - rf_i2$oof_prob_matrix[ar_i, ])) < 1e-9 && max(abs(ci1$edaphic_z_score[ar_i] - ci2$edaphic_z_score[ar_i])) < 1e-9 && !any(ci1$triage_category[c(11, 12, 23, 24)] == "Phenological_Anomaly_Outlier") && all(ci1$n_observed_modalities[c(11, 12, 23, 24)] == 2L) && imp_ed2$Predictor[1L] %in% c("fine_soil_ph", "ilr_texture_1"),
              epv_ok = "wetland_seepage_index" %in% cg1 && !any(c("soil_ca_mg_molar_ratio", "ultramafic_calcareous_gradient", "is_nwi_wetland", "nwpl_indicator_code") %in% cg1) && nrow(ct_g1$multiclass_details) >= 1L && "wetland_seepage_index" %in% bs_g2$kept_vars && !("topo_twi_30m" %in% bs_g2$kept_vars) && "bio1_temp_mean" %in% bs_g2$kept_vars && !("elevation_m" %in% bs_g2$kept_vars) && max(diag(solve(R_g2 + diag(1e-6, length(bs_g2$kept_vars))))) <= 5.0001 && ncol(srf_e18$mems) == 2L && length(srf_e18$collinearity_screening$kept_vars) == 4L && nrow(srf_e18$importance) == 6L && length(srf_e45$collinearity_screening$kept_vars) >= 4L && length(srf_e45$collinearity_screening$kept_vars) <= 9L && ncol(srf_e120$mems) == 5L && length(srf_e120$collinearity_screening$kept_vars) == 12L,
              fold_ok = all(fp_v <= fl_v) && max_tm < 100.0 && max_md == 0.0 && fk < 0.20,
              indep_ok = is.finite(bi_o$min_bedrock_depth_buffer_cm[1L]) && bi_o$min_bedrock_depth_buffer_cm[1L] <= 20.0 && length(unique(rc_d$analysis_group)) >= 3L && identical(rc_d$analysis_group, rm_d$analysis_group) && all(c("lithic_outcrop_index", "summer_moisture_deficit_idx", "maritime_continentality_idx") %in% cd_d) && identical(resolve_ecological_authority_weights(rc_d), resolve_ecological_authority_weights(rm_d)) && max(abs(sc_d$oof_prob_matrix - sm_d$oof_prob_matrix), na.rm = TRUE) < 1e-12 && sc_d$Spatial_Block_CV_Accuracy >= 0.75
            )
            jsonlite::write_json(res, "{out_json.as_posix()}", auto_unbox = TRUE, na = "null", digits = 10)
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_file)], stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0 or not out_json.exists():
            cls.r_err = f"Batched Step 05 core Warm-R failed:\n{proc.stderr}\n{proc.stdout}"
        else:
            cls.data = json.loads(out_json.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp_dir.cleanup()

    def test_taxonomic_standardization_python(self) -> None:
        self.assertEqual(standardize_packera_taxon("Packera dubia (Spreng.) Trock & Mabb."), "Packera dubia")
        self.assertEqual(standardize_packera_taxon("Packera anonyma (Alph.Wood) W.A.Weber"), "Packera anonyma")
        self.assertEqual(standardize_packera_taxon("Packera paupercula var. savannarum"), "Packera paupercula")
        self.assertEqual(standardize_packera_taxon("Packera streptanthifolia (Greene) W.A.Weber & Á.Löve"), "Packera streptanthifolia")
        self.assertEqual(standardize_packera_taxon("Packera sanguisorbae (DC.) C.Jeffrey"), "Packera sanguisorbae")
        self.assertEqual(standardize_packera_taxon("Packera x memmingeri"), "Packera memmingeri")

    def test_organic_ecotypes_cv_epv_zero_leakage_and_morph_independence(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript not installed or --fast mode active.")
        self.assertIsNone(self.r_err, self.r_err)
        core, cv, zt = self.data["core"], self.data["cv_cfg"], self.data["zt"]
        for k in ("std_ok", "org_ok", "join_ok", "pool_ok"):
            self.assertTrue(bool(core[k]), f"Core block failed: {k}")
        self.assertEqual(cv["b_src"], "Fallback_OOB_Anchor")
        self.assertNotEqual(cv["b_pred"], "Packera dubia")
        self.assertTrue(int(cv["a_oof_n"]) >= 1 and _is_fin(cv["cv_acc"]) and abs(float(cv["cv_acc"]) - float(cv["oof_acc"])) < 1e-5 and bool(cv["mc_ok"]))
        for k, exp in (("min_flowering_doy", 30.0), ("cor_threshold", 0.70), ("vif_threshold", 5.0), ("cumulative_importance_cutoff", 0.85), ("min_node_size", 12.0), ("max_depth", 6.0), ("sample_fraction", 0.70), ("ecotype_min_silhouette", 0.40), ("ecotype_min_fold_jaccard", 0.60)):
            self.assertAlmostEqual(float(cv["cfg"][k]), exp, places=6)
        end_t = cv["end_taxa"] if isinstance(cv["end_taxa"], list) else [cv["end_taxa"]]
        self.assertTrue("Packera serpenticola" in end_t and float(cv["end_acc"]) >= 0.75 and bool(cv["has_foliar_ibe"]))
        for k in ("emp_ok", "k1_ok", "wl_ok", "inv_ok", "epv_ok", "fold_ok", "indep_ok"):
            self.assertTrue(bool(zt[k]), f"Zero-trust block failed: {k} -> {zt}")

    def test_authority_anchored_demo_cli_zero_synthetic_cache_and_schema(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript not installed or --fast mode active.")
        with tempfile.TemporaryDirectory(prefix="t_s05_cli_") as td:
            tmp = Path(td)
            v_csv, m_csv, ph_csv = tmp / "curated_vouchers.csv", tmp / "morphometric_flags.csv", tmp / "voucher_phenological_states.csv"
            out_fl, out_sm = tmp / "multimodal_conflict_flags.csv", tmp / "multimodal_spatial_rf_summary.csv"
            taxa = ["Packera aurea", "Packera millefolium", "Packera obovata", "Packera schweinitziana"]
            rows = [{
                "catalogNumber": f"ANC_{i:03d}", "institutionCode": "NCU", "scientificName": taxa[i % 4], "species_raw": taxa[i % 4],
                "determiner_tier": "Tier_1_Gold" if i % 4 in (0, 1) else ("Tier_2_Silver" if i % 4 == 2 else "Tier_3_Bronze"),
                "latitude": 33.0 + (i % 8) * 1.05, "longitude": -84.0 + (i % 6) * 0.85,
                "decimalLatitude": 33.0 + (i % 8) * 1.05, "decimalLongitude": -84.0 + (i % 6) * 0.85,
                "coordinateUncertaintyInMeters": 16000.0 if i == 31 else float(120 + (i % 5) * 150),
                "eventDate": f"2022-04-{(i % 20) + 1:02d}", "year": 2022, "month": 4, "day": (i % 20) + 1,
                "doy": int(round(-30.0 + 3.9 * (33.0 + (i % 8) * 1.05))), "reproductiveCondition": "fl",
                "regional_group": "Southeastern_Coastal_Plain", "is_primary_duplicate": True,
            } for i in range(32)]
            pd.DataFrame(rows).to_csv(v_csv, index=False)
            pd.DataFrame([{"catalogNumber": r["catalogNumber"], "plant_individual_id": 1, "morph_tier_source": "Basal_Rosette", "basal_leaf_count": 3, "cda_predicted_taxon": r["species_raw"], "cda_posterior_prob": 0.92, "can1": 1.1, "can2": -0.3, "can3": 0.2, "gmm_cluster": (i % 4) + 1, "gmm_uncertainty": 0.05, "morphometric_outlier_flag": False, "misidentification_flag": False} for i, r in enumerate(rows)]).to_csv(m_csv, index=False)
            pd.DataFrame([{"catalogNumber": r["catalogNumber"], "total_capitula": 4, "n_anthesis": 3, "n_fruiting": 1, "n_bud": 0, "voucher_phenological_state": "anthesis", "dominant_pappus_ratio": 0.10} for r in rows]).to_csv(ph_csv, index=False)
            proc = run_warm_r_cmd([
                "Rscript", str(self.r_script_path), "--vouchers", str(v_csv), "--morphometrics", str(m_csv),
                "--pheno-states", str(ph_csv), "--env-dir", str(tmp / "env"), "--ssurgo-cache", str(tmp / "ssurgo_cache"),
                "--ssurgo-table", str(tmp / "ss.csv"), "--contingency-table", str(tmp / "ct.csv"),
                "--pheno-anomalies", str(tmp / "pa.csv"), "--pheno-summary", str(tmp / "ps.csv"),
                "--pheno-plot", str(tmp / "fig05b.png"), "--output-flags", str(out_fl), "--output-summary", str(out_sm),
                "--output-plot", str(tmp / "fig05a.png"), "--permutations", "10", "--n-trees", "40", "--demo",
            ], stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"Step 05 CLI failed: {proc.stderr}\n{proc.stdout}")
            if (tmp / "ssurgo_cache").exists():
                self.assertEqual(list((tmp / "ssurgo_cache").glob("*.rds")) + list((tmp / "ssurgo_cache").glob("*.csv")), [])
            fl_df, sm_df = pd.read_csv(out_fl), pd.read_csv(out_sm)
            self.assertEqual(len(fl_df), 32)
            for c in ("multimodal_conflict_flag", "triage_category", "edaphic_best_fit_taxon", "rf_predicted_taxon", "rf_predicted_prob", "rf_given_taxon_prob", "rf_prediction_source", "spatial_block_cv_acc", "sgmc_lithology_class", "fine_bedrock_depth_cm", "fine_cfvo_pct", "ilr_texture_1", "ilr_texture_2", "topo_hli_30m", "n_observed_modalities", "ph_q10_buffer", "ph_q90_buffer", "min_bedrock_depth_buffer_cm", "max_cfvo_buffer_pct", "azonal_lithology_presence_buffer"):
                self.assertIn(c, fl_df.columns)
            self.assertTrue((fl_df[fl_df["determiner_tier"].isin(["Tier_1_Gold", "Tier_2_Silver"]) & (~fl_df["high_coord_uncertainty_flag"])]["rf_prediction_source"] == "Spatial_Block_OOF_Anchor").all())
            self.assertTrue((fl_df[(fl_df["determiner_tier"] == "Tier_3_Bronze") & (~fl_df["high_coord_uncertainty_flag"])]["rf_prediction_source"] == "Passive_Projection_Bronze").all())
            self.assertTrue((fl_df[fl_df["catalogNumber"] == "ANC_031"]["rf_prediction_source"] == "Passive_Projection_High_Uncertainty").all())
            for c in ("D_clim", "I_clim", "D_edaph", "I_edaph", "D_joint", "I_joint", "Schoener_D", "Warren_D", "Warren_I"):
                self.assertIn(c, sm_df.columns)


if __name__ == "__main__":
    unittest.main()
