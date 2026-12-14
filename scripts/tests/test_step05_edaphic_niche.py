#!/usr/bin/env python3
"""Consolidated Step 05 Warm-R suite for edaphic pedology, niche overlap, hypervolumes, FAMD ecotypes, and MaxEnt/RF SDMs."""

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

from scripts.tests._r_session import rscript_available, run_warm_r_cmd


def _is_fin(v: object) -> bool:
    try:
        return v is not None and not isinstance(v, bool) and math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


class TestStep05EdaphicNiche(unittest.TestCase):
    """Batched Warm-R tests for Step 05 pedology, niche overlap, hypervolumes, continuous ecotypes, and GeoTIFF SDMs."""

    @classmethod
    def setUpClass(cls) -> None:
        if not rscript_available():
            raise unittest.SkipTest("Rscript not installed or --fast mode active.")
        cls._tmp_dir = tempfile.TemporaryDirectory(prefix="t_s05_edaph_")
        cls._tmp = Path(cls._tmp_dir.name)
        cls.con_out = cls._tmp / "contingency.csv"
        out_json = cls._tmp / "s05_edaph.json"
        r_file = cls._tmp / "run_s05_edaph.R"
        r_file.write_text(
            f"""
            suppressPackageStartupMessages({{ library(jsonlite); library(readr); library(dplyr); library(terra) }})
            for (.f in c("scripts/analysis/step05_hypervolume_niche_utils.R", "scripts/analysis/step05_famd_ecotype_utils.R")) {{
              if (!exists("compute_nd_hypervolume_overlap", mode = "function") || !exists("discover_famd_gmm_ecotypes", mode = "function")) if (file.exists(.f)) source(.f)
            }}
            tmp_r <- "{cls._tmp.as_posix()}"
            res <- list()

            # 1. 0-15 cm rhizosphere, ILR texture, non-blended coalesce, 6-class SGMC, & uncertainty buffering
            rh <- compute_rhizosphere_0_15cm(c(4.5, 6.0, NA, 5.2), c(5.1, 6.6, 5.8, NA))
            tx <- compute_soil_texture_log_ratios(c(70, 30, NA), c(10, 35, 20))
            df_in <- data.frame(catalogNumber = c("V1", "V2", "V3"), latitude = c(35.8, 36.1, 50.5), longitude = c(-79.1, -86.4, -85.0), is_rock_outcrop = c(TRUE, FALSE, FALSE), outcrop_class = c("Granitic flatrock", "Non-outcrop matrix", "Non-outcrop matrix"), ssurgo_rock_outcrop_pct = c(55, 0, NA), ssurgo_bedrock_depth_cm = c(18, 180, NA), ssurgo_sand_pct = c(74, 32, NA), ssurgo_clay_pct = c(8, 28, NA), ssurgo_ph = c(4.7, 6.5, NA), ssurgo_cec = c(4.2, 19.5, NA), ssurgo_aws_0_50cm = c(2.2, 9.0, NA), soil_ph = c(6.9, 4.1, 5.8), soil_sand = c(20, 85, 62), soil_cec = c(30, 3, 14.5), stringsAsFactors = FALSE)
            e_d1 <- file.path(tmp_r, "e1"); dir.create(e_d1, recursive = TRUE, showWarnings = FALSE)
            do1 <- extract_polaris_and_solus_predictors(df_in, env_dir = e_d1, demo = TRUE)
            ag1 <- aggregate_ssurgo_tabular_to_points(data.frame(gid = 1L, catalogNumber = "V1", latitude = 35.8, longitude = -79.1, stringsAsFactors = FALSE), data.frame(gid = 1L, mukey = "101", musym = "WkB", muname = "Wake-Rock outcrop complex", brockdepmin = 18, aws050wta = 2.4, cokey = "101_1", compname = "Wake", comppct_r = 65, compkind = "Series", majcompflag = "Yes", taxsuborder = "Udipsamments", taxgreatgroup = "Quartzipsamments", hzdept_r = 0, hzdepb_r = 15, sandtotal_r = 76, claytotal_r = 8, ph1to1h2o_r = 4.8, om_r = 1.7, cec7_r = 4.1, awc_r = 0.05, resdept_r = 18, reskind = "Lithic bedrock", stringsAsFactors = FALSE))
            exp_sg <- c("Ultramafic_Serpentine", "Mafic_Igneous_Metamorphic", "Carbonate_Calcareous", "Felsic_Granitic_Gneiss", "Siliciclastic_Consolidated", "Unconsolidated_Sedimentary")
            map_sg <- standardize_sgmc_lithology(c("Serpentinite and peridotite", "Diabase and gabbro", "Limestone and dolostone", "Biotite granite gneiss", "Quartzite and sandstone", "Unconsolidated coastal plain sand"), muname = c("Chrome silt loam", "Iredell loam", "Gladeville-Rock outcrop", "Wake-Rock outcrop complex", "Ramsey sandy loam", "Wagram loamy sand"))
            df_geo <- extract_sgmc_lithology(data.frame(catalogNumber = paste0("G", 1:6), latitude = c(39.7, 35.9, 36.1, 35.8, 35.5, 34.2), longitude = c(-76.1, -78.9, -86.4, -80.2, -82.5, -78.1), sgmc_rocktype1 = c("Serpentinite", "Diabase dike", "Ordovician limestone", "Granitic gneiss", "Sandstone", "Alluvial sand"), is_rock_outcrop = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE), ssurgo_rock_outcrop_pct = c(45, 35, 50, 65, 5, 0), fine_bedrock_depth_cm = c(25, 35, 18, 12, 95, 200), stringsAsFactors = FALSE), env_dir = e_d1, demo = TRUE)
            rad_u <- compute_uncertainty_buffer_radius(c(NA, 25, 250, 600, 3500, 25000))
            df_buf <- extract_uncertainty_buffered_predictors(data.frame(catalogNumber = c("U1", "U2", "U3", "U4"), latitude = c(35.8, 35.9, 36.0, 34.5), longitude = c(-80.1, -80.2, -79.8, -78.5), coordinateUncertaintyInMeters = c(NA, 45, 750, 15000), fine_soil_ph = c(4.9, 5.1, 6.2, 5.4), fine_bedrock_depth_cm = c(22, 35, 110, 160), fine_cfvo_pct = c(32, 24, 12, 6), ssurgo_rock_outcrop_pct = c(55, 30, 5, 0), is_rock_outcrop = c(TRUE, TRUE, FALSE, FALSE), stringsAsFactors = FALSE), env_dir = e_d1, demo = TRUE)
            res$ped <- list(
              rh_ok = abs(rh[1L] - 4.9) < 1e-8 && abs(rh[2L] - 6.4) < 1e-8 && abs(rh[3L] - 5.8) < 1e-8 && abs(rh[4L] - 5.2) < 1e-8 && all(c("soil_silt_pct", "ilr_texture_1", "ilr_texture_2") %in% names(tx)) && !any(c("alr_sand_clay", "alr_silt_clay") %in% names(tx)) && tx$ilr_texture_1[1L] > 0 && tx$ilr_texture_1[2L] < 0 && is.na(tx$ilr_texture_1[3L]),
              co_ok = do1$fine_bedrock_depth_cm[1L] < do1$fine_bedrock_depth_cm[2L] && do1$fine_cfvo_pct[1L] > do1$fine_cfvo_pct[2L] && abs(do1$fine_soil_ph[1L] - 4.7) < 1e-6 && abs(do1$fine_soil_ph[3L] - 5.8) < 1e-6 && abs(do1$fine_soil_cec[2L] - 19.5) < 1e-6 && isTRUE(ag1$is_rock_outcrop[1L]) && ag1$outcrop_class[1L] == "Granitic flatrock",
              sg_ok = identical(SGMC_LITHOLOGY_CLASSES, exp_sg) && identical(as.character(map_sg), exp_sg) && !any(c("azonal_contact_dist_m", "azonal_proximity_index") %in% names(df_geo)) && all(df_geo$is_azonal_lithology[1:4]) && !df_geo$is_azonal_lithology[6L],
              bf_ok = identical(as.numeric(rad_u), c(250, 100, 250, 600, 1000, 1000)) && identical(df_buf$high_coord_uncertainty_flag, c(FALSE, FALSE, FALSE, TRUE)) && identical(df_buf$is_training_eligible_coord, c(TRUE, TRUE, TRUE, FALSE)) && all(df_buf$ph_q10_buffer <= df_buf$fine_soil_ph) && all(df_buf$ph_q90_buffer >= df_buf$fine_soil_ph) && all(df_buf$min_bedrock_depth_buffer_cm <= df_buf$fine_bedrock_depth_cm) && all(df_buf$max_cfvo_buffer_pct >= df_buf$fine_cfvo_pct) && isTRUE(df_buf$azonal_lithology_presence_buffer[1L])
            )

            # 2. Partitioned D_clim vs D_edaph, Warren post-selection quarantine & fold re-clustering, non-dubia contingency, & 19-BioClim gating
            set.seed(42L); n4 <- 40L; sp4 <- rep(c("Packera anonyma", "Packera dubia"), each = 20L); is_d4 <- sp4 == "Packera dubia"
            df4 <- data.frame(catalogNumber = sprintf("V_%03d", 1:n4), species_standardized = sp4, analysis_group = sp4, determiner_tier = rep(c("Tier_1_Gold", "Tier_2_Silver", "Tier_3_Bronze"), length.out = n4), latitude = ifelse(is_d4, runif(n4, 33.5, 36), runif(n4, 33.8, 36.2)), longitude = ifelse(is_d4, runif(n4, -81, -78), runif(n4, -81.2, -78.2)), coordinateUncertaintyInMeters = c(rep(200, n4 - 2L), 18000, 25000), bio1_temp_mean = rnorm(n4, 16.5, 0.8), bio4_temp_seasonality = rnorm(n4, 620, 25), bio12_precip_annual = rnorm(n4, 1250, 60), bio15_precip_seasonality = rnorm(n4, 18, 2), delta_doy = ifelse(is_d4, rnorm(n4, -10, 4), rnorm(n4, 8, 4)), fine_soil_ph = ifelse(is_d4, rnorm(n4, 4.6, 0.25), rnorm(n4, 5.9, 0.3)), ilr_texture_1 = ifelse(is_d4, rnorm(n4, 1.8, 0.22), rnorm(n4, 0.2, 0.22)), ilr_texture_2 = ifelse(is_d4, rnorm(n4, -0.3, 0.18), rnorm(n4, 0.4, 0.18)), fine_bedrock_depth_cm = ifelse(is_d4, rnorm(n4, 22, 6), rnorm(n4, 135, 20)), fine_cfvo_pct = ifelse(is_d4, rnorm(n4, 38, 6), rnorm(n4, 9, 3)), topo_hli_30m = ifelse(is_d4, rnorm(n4, 0.96, 0.04), rnorm(n4, 0.72, 0.04)), stringsAsFactors = FALSE)
            df4$bio1_dup <- df4$bio1_temp_mean * 1.01 + rnorm(n4, 0, 0.005)
            ev4 <- c("bio1_temp_mean", "bio1_dup", "bio4_temp_seasonality", "bio12_precip_annual", "bio15_precip_seasonality", "fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "fine_bedrock_depth_cm", "fine_cfvo_pct", "topo_hli_30m")
            bs4 <- screen_collinear_predictors_by_block(df4[, ev4], cor.threshold = 0.70, vif.threshold = 5.0)
            nw4 <- run_warren_niche_identity_tests(df4, ev4, n_perm = 15L)$summary
            exp_n4 <- sum(df4$determiner_tier %in% c("Tier_1_Gold", "Tier_2_Silver") & df4$coordinateUncertaintyInMeters <= 10000)

            set.seed(101L)
            df_ec <- data.frame(catalogNumber = sprintf("EC_%02d", 1:28), plant_individual_id = 0L, species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", is_type_specimen = FALSE, is_centroid_or_inst_coord = c(rep(FALSE, 24L), TRUE, TRUE, FALSE, FALSE), is_confident_label_noise = c(rep(FALSE, 26L), TRUE, TRUE), is_training_eligible_coord = TRUE, coordinateUncertaintyInMeters = 100.0, latitude = c(seq(33.8, 34.3, length.out = 12L), seq(35.6, 36.1, length.out = 12L), 39, 39.2, 31, 31.2), longitude = c(seq(-77.9, -77.4, length.out = 12L), seq(-80.3, -79.8, length.out = 12L), -88, -88.2, -75, -75.2), bio1_temp_mean = c(rnorm(12, 18.6, 0.2), rnorm(12, 14.2, 0.2), -10, 35, -8, 34), bio12_precip_annual = c(rnorm(12, 1390, 15), rnorm(12, 1110, 15), 100, 3900, 150, 3800), fine_soil_ph = c(rnorm(12, 7.0, 0.12), rnorm(12, 4.8, 0.12), 2.5, 9.5, 2.8, 9.2), fine_bedrock_depth_cm = c(rnorm(12, 165, 5), rnorm(12, 18, 3), 200, 1, 200, 2), ssurgo_rock_outcrop_pct = c(runif(12, 0, 1.5), rnorm(12, 58, 4), 98, 0, 95, 0), topo_slope_deg = c(rnorm(12, 1.4, 0.2), rnorm(12, 16.5, 1.2), 45, 0.1, 44, 0.2), topo_twi_30m = c(rnorm(12, 9.2, 0.3), rnorm(12, 3.1, 0.3), 20, 0.5, 19, 0.6), stringsAsFactors = FALSE)
            df_ec$decimalLatitude <- df_ec$latitude; df_ec$decimalLongitude <- df_ec$longitude
            res_ec <- resolve_analysis_group(df_ec, intraspecific_mode = TRUE, allow_unimodal_null = FALSE); w_ec <- run_warren_niche_identity_tests(res_ec, n_perm = 19L, intraspecific_mode = TRUE)$summary
            df_2sp <- df_ec[1:24, , drop = FALSE]; df_2sp$species_standardized <- rep(c("Packera aurea", "Packera dubia"), each = 12L); w_2sp <- run_warren_niche_identity_tests(df_2sp, n_perm = 19L, intraspecific_mode = FALSE)$summary
            set.seed(42L)
            mk_s <- function(k) {{ X <- rbind(cbind(rnorm(k, -4, 0.5), rnorm(k, 0, 0.5), rnorm(k, -3, 0.5), rnorm(k, 0, 0.5), matrix(rnorm(k * 2, 0, 0.5), k, 2)), cbind(rnorm(k, 0, 0.5), rnorm(k, 4, 0.5), rnorm(k, 0, 0.5), rnorm(k, 3, 0.5), matrix(rnorm(k * 2, 0, 0.5), k, 2)), cbind(rnorm(k, 4, 0.5), rnorm(k, -4, 0.5), rnorm(k, 3, 0.5), rnorm(k, -3, 0.5), matrix(rnorm(k * 2, 0, 0.5), k, 2))); colnames(X) <- paste0("V", 1:6); list(X = X, y = rep(c("Ecotype_1", "Ecotype_2", "Ecotype_3"), each = k)) }}
            st_r <- mk_s(20L); st_e <- mk_s(10L); ps_r <- compute_fold_reclustered_ecotype_ref(st_r$X, st_r$y, st_e$X, seed = 42L)
            ps_p <- if (is.list(ps_r) && !is.data.frame(ps_r)) ps_r[[intersect(c("pred", "predictions", "labels", "y_pred"), names(ps_r))[1L]]] else ps_r
            mk_u <- function(k) {{ X <- matrix(rnorm(k * 6L), k, 6L); colnames(X) <- paste0("V", 1:6); a <- atan2(X[, 2], X[, 1]); list(X = X, y = ifelse(a < -pi / 3, "S1", ifelse(a < pi / 3, "S2", "S3"))) }}
            ut_r <- mk_u(90L); ut_e <- mk_u(45L); pu_r <- compute_fold_reclustered_ecotype_ref(ut_r$X, ut_r$y, ut_e$X, seed = 42L)
            pu_p <- if (is.list(pu_r) && !is.data.frame(pu_r)) pu_r[[intersect(c("pred", "predictions", "labels", "y_pred"), names(pu_r))[1L]]] else pu_r

            df_nd <- data.frame(catalogNumber = sprintf("ND_%03d", 1:45), latitude = c(rep(36.15, 15), rep(35.8, 15), rep(42.2, 15)), longitude = c(rep(-81.65, 15), rep(-79.1, 15), rep(-72.8, 15)), species_standardized = c(rep("Packera serpenticola", 15), rep("Packera aurea", 15), rep("Packera schweinitziana", 15)), determiner_tier = rep(c("Tier_1_Gold", "Tier_2_Silver", "Tier_1_Gold"), 15), coordinateUncertaintyInMeters = 150, is_rock_outcrop = c(rep(TRUE, 14), FALSE, rep(FALSE, 15), rep(FALSE, 14), TRUE), outcrop_class = c(rep("Serpentine", 14), "Non-outcrop matrix", rep("Non-outcrop matrix", 15), rep("Non-outcrop matrix", 14), "Sandstone/Siliceous"), taxsuborder = c(rep("Udepts", 15), rep("Aquults", 14), "Udults", rep("Orthents", 15)), sgmc_lithology_class = c(rep("Ultramafic_Serpentine", 14), "Mafic_Igneous_Metamorphic", rep("Unconsolidated_Sedimentary", 15), rep("Siliciclastic_Consolidated", 14), "Carbonate_Calcareous"), is_azonal_lithology = c(rep(TRUE, 15), rep(FALSE, 15), rep(FALSE, 14), TRUE), ssurgo_rock_outcrop_pct = c(rep(55, 14), 5, rep(0, 15), rep(2, 14), 22), fine_bedrock_depth_cm = c(rep(24, 14), 85, rep(180, 15), rep(135, 14), 45), fine_soil_sand = c(rep(42, 15), rep(28, 15), rep(51, 15)), fine_soil_ph = c(rep(6.8, 15), rep(5.4, 15), rep(4.9, 15)), ssurgo_aws_0_50cm = c(rep(3.1, 15), rep(9.4, 15), rep(6.8, 15)), topo_tpi_30m = c(rep(3.6, 15), rep(-1.8, 15), rep(0.4, 15)), topo_twi_30m = c(rep(4.1, 15), rep(9.8, 15), rep(6.2, 15)), doy = 132, stringsAsFactors = FALSE)
            nd_r <- synthesize_multiscale_edaphics(df_nd, ssurgo_out = file.path(tmp_r, "ss_val.csv"), contingency_out = "{cls.con_out.as_posix()}", demo = FALSE)
            nd_c <- execute_crossmodal_consensus(df_nd, intraspecific_mode = FALSE)
            sr_r <- nd_r$contingency[nd_r$contingency$Taxon == "Packera serpenticola", ]; au_r <- nd_r$contingency[nd_r$contingency$Taxon == "Packera aurea", ]

            # Cohort-adaptive 19-BioClim, coordinate-free lithology, Arctic circular phenology, RF primary gating
            set.seed(42L); sp_tb <- rep(c("Packera hyperborea", "Packera contermina"), each = 12L); bt_v <- seq(-4, 4, length.out = 24)
            df_tb <- data.frame(catalogNumber = paste0("TB_", 1:24), species_standardized = sp_tb, determiner_tier = "Tier_1_Gold", latitude = seq(61, 66, length.out = 24), longitude = seq(-150, -140, length.out = 24), bio10_mean_temp_warmest_qtr = bt_v + ifelse(sp_tb == "Packera hyperborea", -2.5, 2.5), fine_soil_cec = ifelse(sp_tb == "Packera hyperborea", 8, 24) + rnorm(24, 0, 0.8), topo_tpi_30m = rnorm(24), stringsAsFactors = FALSE)
            df_tb$bio1_temp_mean <- 0.92 * df_tb$bio10_mean_temp_warmest_qtr + rnorm(24, 0, 0.9)
            blk_tb <- screen_collinear_predictors_by_block(df_tb[, c("bio1_temp_mean", "bio10_mean_temp_warmest_qtr", "fine_soil_cec", "topo_tpi_30m")], cor.threshold = 0.70, vif.threshold = 5.0, anchor_groups = resolve_active_anchor_groups(df_tb))
            rf_tb <- compute_spatial_rf_mems(df_tb, blk_tb$kept_vars, n_trees = 40L, vif_res = blk_tb); pr_tb <- select_primary_predictors_from_rf(rf_tb, blk_tb, df_tb)
            cs_tb <- execute_crossmodal_consensus(df_tb, rf_res = rf_tb, primary_env_vars = pr_tb$primary_env_vars, primary_clim_vars = pr_tb$primary_clim_vars, primary_edaph_vars = pr_tb$primary_edaph_vars, rf_var_weights = pr_tb$rf_var_weights)
            ph_arc <- compute_phenological_anomalies(data.frame(catalogNumber = paste0("ARC_", 1:12), species_standardized = rep(c("Packera hyperborea", "Packera contermina"), each = 6), determiner_tier = "Tier_1_Gold", latitude = seq(62, 67.5, length.out = 12), longitude = seq(-149, -138, length.out = 12), doy = c(228, 232, 235, 238, 241, 245, 236, 240, 244, 248, 252, 255), n_anthesis = c(4, 3, 5, 2, 4, 3, 3, 5, 4, 2, 0, 0), total_capitula = 5, voucher_phenological_state = c(rep("Peak_Anthesis", 10), "Unknown", "Unknown"), stringsAsFactors = FALSE), demo = FALSE)
            g_ec <- as.character(res_ec$analysis_group)
            res$niche <- list(
              part_ok = !(all(c("bio1_temp_mean", "bio1_dup") %in% bs4$climatic_variables)) && (nw4$N1[1L] + nw4$N2[1L]) == exp_n4 && nw4$D_edaph[1L] < nw4$D_clim[1L] && all(c("D_clim", "I_clim", "D_edaph", "I_edaph", "D_joint", "Schoener_D", "Niche_Divergence_Axis") %in% names(nw4)),
              post_sel_ok = length(unique(g_ec)) == 2L && all(grepl("^Ecotype_", g_ec)) && g_ec[1L] != g_ec[13L] && all(g_ec[25:28] %in% unique(g_ec[1:24])) && isTRUE(attr(res_ec, "is_post_selection_ecotype")) && all(is.na(unlist(w_ec[1L, c("p_equiv_D_clim", "p_bg_D_clim", "p_equiv_D_edaph", "p_bg_D_edaph", "p_value_D", "p_value_I", "p_bg_D_joint")]))) && is.finite(w_2sp$p_value_D[1L]) && w_2sp$p_value_D[1L] > 0 && mean(as.character(ps_p) == st_e$y) >= 0.80 && mean(as.character(pu_p) == ut_e$y) < 0.72,
              nd_ok = nrow(nd_r$contingency) == 4L && !any(grepl("dubia|anonyma|paupercula|plattensis", nd_r$contingency$Taxon, ignore.case = TRUE)) && sr_r$Dominant_Lithology_Class == "Ultramafic_Serpentine" && as.numeric(sr_r$Top_Substrate_Odds_Ratio) > 10 && as.numeric(sr_r$P_Value_BH) < 0.01 && au_r$Dominant_Lithology_Class == "Unconsolidated_Sedimentary" && all(c("SGMC_Lithology", "SSURGO_Outcrop", "SSURGO_Drainage_Suborder") %in% unique(nd_r$multiclass_contingency$Substrate_Domain)) && "substrate_specialist_flag" %in% names(nd_c) && !("piedmont_outcrop_specialist_flag" %in% names(nd_c)) && sum(nd_c$substrate_specialist_flag[nd_c$species_standardized == "Packera serpenticola"]) >= 14L && sum(nd_c$substrate_specialist_flag[nd_c$species_standardized == "Packera aurea"]) == 0L,
              tb_ok = length(WC_BIO_LOOKUP) == 19L && identical(unname(WC_BIO_LOOKUP), PACKERA_DB_WC_BIO_COLS) && all(standardize_sgmc_lithology(c("", ""), lat = c(34.7, 35.9), lon = c(-80.5, -79.1), is_demo = FALSE) == "Unknown_Lithology") && !isTRUE(classify_ssurgo_outcrop("", "", lat = 34.7, lon = -80.5, is_demo = FALSE)$is_rock_outcrop) && classify_ssurgo_outcrop("Rock outcrop", "Wake", soil_sand = 82, soil_ph = 5.1, bedrock_depth_cm = 22, rock_outcrop_pct = 28, lat = 64.5, lon = -148, is_demo = FALSE)$outcrop_class == "Granitic flatrock" && sum(ph_arc$df$is_verified_anthesis, na.rm = TRUE) >= 10L && "bio10_mean_temp_warmest_qtr" %in% blk_tb$climatic_variables && length(pr_tb$primary_env_vars) >= 1L && all(is.finite(cs_tb$edaphic_z_score))
            )

            # 3. NA raster crop, MaxEnt/RF GeoTIFF SDM (skip_figures=TRUE), ENMeval IPP AICc, Haversine M, & ocean exclusion
            sdm_e <- file.path(tmp_r, "sdm_e"); sdm_o <- file.path(tmp_r, "sdm_o"); dir.create(sdm_e, recursive = TRUE); dir.create(sdm_o, recursive = TRUE)
            rg <- terra::rast(xmin = -180, xmax = 180, ymin = -60, ymax = 90, res = 2.0, crs = "EPSG:4326"); terra::values(rg) <- seq_len(terra::ncell(rg)) %% 50; names(rg) <- "bio1_temp_mean"
            gtif <- file.path(sdm_e, "wc2.1_bio_1.tif"); terra::writeRaster(rg, gtif, overwrite = TRUE); crop_and_compress_na_rasters(env_dir = sdm_e); ex_a <- terra::ext(terra::rast(gtif))
            set.seed(123L); sp_s <- rep(c("Packera dubia", "Packera anonyma"), each = 15L)
            df_sd <- data.frame(catalogNumber = paste0("SDM_", 1:30), plant_individual_id = 0L, species_standardized = sp_s, analysis_group = sp_s, determiner_tier = c("Tier_1_Gold", rep("Tier_2_Silver", 29L)), type_status = c("Holotype", rep("None", 29L)), is_type_specimen = c(TRUE, rep(FALSE, 29L)), Combined_Prior_Weight = c(1, rep(0.85, 29L)), coordinateUncertaintyInMeters = 250, latitude = ifelse(sp_s == "Packera dubia", seq(32.5, 36.2, length.out = 15), seq(34, 38.5, length.out = 15)) + rnorm(30, 0, 0.15), longitude = ifelse(sp_s == "Packera dubia", seq(-81.5, -78.2, length.out = 15), seq(-83.5, -77.5, length.out = 15)) + rnorm(30, 0, 0.15), bio1_temp_mean = ifelse(sp_s == "Packera dubia", 16.5, 13.2) + rnorm(30, 0, 0.8), bio12_precip_annual = ifelse(sp_s == "Packera dubia", 1180, 1320) + rnorm(30, 0, 45), fine_soil_sand = ifelse(sp_s == "Packera dubia", 82, 44) + rnorm(30, 0, 4), fine_soil_ph = ifelse(sp_s == "Packera dubia", 4.9, 6.1) + rnorm(30, 0, 0.25), stringsAsFactors = FALSE)
            kv_s <- c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_sand", "fine_soil_ph"); srf_sd <- compute_spatial_rf_mems(df_sd, kv_s, n_trees = 40L)
            df_sd$spatial_block_id <- srf_sd$spatial_block_id; df_sd$rf_predicted_taxon <- srf_sd$rf_predicted_taxon; df_sd$rf_predicted_prob <- srf_sd$rf_predicted_prob; df_sd$rf_given_taxon_prob <- srf_sd$rf_given_taxon_prob
            oe <- file.path(tmp_r, "sdm_emp"); suppressWarnings(fit_and_project_maxent_sdm_maps(df_sd, srf_sd, file.path(tmp_r, "no_env"), oe, kept_vars = kv_s, primary_clim_vars = kv_s[1:2], primary_edaph_vars = kv_s[3:4], focal_taxon = "Packera dubia", demo = FALSE))
            rt <- terra::rast(xmin = -90, xmax = -72, ymin = 28, ymax = 42, res = 0.5, crs = "EPSG:4326"); xy_g <- terra::xyFromCell(rt, seq_len(terra::ncell(rt)))
            rb1 <- rt; terra::values(rb1) <- 22 - 0.55 * (xy_g[, 2] - 28); names(rb1) <- "bio1_temp_mean"; rb12 <- rt; terra::values(rb12) <- 1100 + 18 * (xy_g[, 1] + 85); names(rb12) <- "bio12_precip_annual"; rsnd <- rt; terra::values(rsnd) <- pmin(92, pmax(15, 65 + 3.5 * (xy_g[, 1] + 80))); names(rsnd) <- "fine_soil_sand"; rph <- rt; terra::values(rph) <- pmin(7.5, pmax(4.2, 5.4 - 0.12 * (xy_g[, 1] + 80))); names(rph) <- "fine_soil_ph"
            terra::writeRaster(c(rb1, rb12, rsnd, rph), file.path(sdm_e, "regional_predictors.tif"), overwrite = TRUE)
            fit_and_project_maxent_sdm_maps(df_sd, srf_sd, sdm_e, sdm_o, kept_vars = kv_s, primary_clim_vars = kv_s[1:2], primary_edaph_vars = kv_s[3:4], focal_taxon = "Packera dubia", demo = FALSE)
            pf_sd <- readr::read_csv(file.path(sdm_o, "reports", "sdm_model_performance.csv"), show_col_types = FALSE)

            set.seed(202611L); x1p <- rnorm(2000); pid <- sample.int(2000L, 18L, FALSE, prob = exp(1.8 * x1p))
            mx_f <- .fit_single_maxent_model(c(rep(1L, 18L), rep(0L, 200L)), rbind(data.frame(X1 = x1p[pid], X2 = rnorm(18), X3 = rnorm(18)), data.frame(X1 = rnorm(200), X2 = rnorm(200), X3 = rnorm(200))))
            Xfb <- data.frame(X1 = c(rnorm(5, 1.5, 1), rnorm(60)), X2 = rnorm(65), X3 = rnorm(65)); pfb <- as.numeric(.fit_single_maxent_model(c(rep(1L, 5L), rep(0L, 60L)), Xfb)$predict_cloglog(Xfb[1:10, , drop = FALSE]))
            mx_sp <- .fit_single_maxent_model(c(rep(1L, 15L), rep(0L, 15L)), data.frame(bio1_temp_mean = c(rnorm(15, 16.5, 0.3), rnorm(15, 11, 0.3)), fine_soil_ph = c(rnorm(15, 4.8, 0.15), rnorm(15, 6.6, 0.15))), w_vec = c(1, rep(0.85, 14), rep(1, 15)))

            Dkm <- compute_haversine_dist_km_matrix(rbind(c(-80, 45), c(-79, 45), c(-80, 46)))
            g1m <- .resolve_lineage_accessible_glob1(list(scores_glob = data.frame(PC1 = rep(0, 5), PC2 = rep(0, 5)), scores_M_bg = data.frame(PC1 = c(seq(0.1, 2, length.out = 20), 777, rep(-999, 10)), PC2 = c(seq(0.1, 2, length.out = 20), 777, rep(-999, 10))), coords_occ = cbind(longitude = rep(-80, 5), latitude = rep(60, 5)), coords_M_bg = cbind(longitude = c(rep(-80, 20), -78.7, rep(-80, 10)), latitude = c(seq(60.05, 60.4, length.out = 20), 60, seq(55, 55.9, length.out = 10)))), 1:5)
            oc_e <- file.path(tmp_r, "oc_e"); dir.create(oc_e, recursive = TRUE)
            roc <- terra::rast(xmin = -82, xmax = -74, ymin = 32, ymax = 38, nrows = 40, ncols = 50, crs = "EPSG:4326"); xyo <- terra::xyFromCell(roc, seq_len(terra::ncell(roc))); isl <- xyo[, 1] <= -76.5
            ro1 <- roc; terra::values(ro1) <- ifelse(isl, 17.5 - 0.5 * (xyo[, 2] - 32), NA_real_); names(ro1) <- "bio1_temp_mean"; ro12 <- roc; terra::values(ro12) <- ifelse(isl, 1250 + 20 * (xyo[, 1] + 80), NA_real_); names(ro12) <- "bio12_precip_annual"
            terra::writeRaster(ro1, file.path(oc_e, "wc2.1_bio_1.tif"), overwrite = TRUE); terra::writeRaster(ro12, file.path(oc_e, "wc2.1_bio_12.tif"), overwrite = TRUE)
            pxy <- cbind(longitude = seq(-77.4, -76.7, length.out = 10), latitude = seq(34, 36, length.out = 10)); bg_o <- .generate_accessible_background_env(pxy, cbind(bio1_temp_mean = seq(16.5, 15.5, length.out = 10), bio12_precip_annual = seq(1300, 1315, length.out = 10)), n_bg = 100L, seed = 42L, env_dir = oc_e, demo = FALSE)
            bg_nd <- .generate_accessible_background_env(pxy, cbind(bio1_temp_mean = seq(16.5, 15.5, length.out = 10), bio12_precip_annual = seq(1300, 1315, length.out = 10)), n_bg = 60L, seed = 42L, env_dir = file.path(tmp_r, "no_env"), demo = FALSE)
            set.seed(504L); b1s <- rnorm(40, 14, 1); bds <- rnorm(40, 90, 20); bds[seq(1, 40, by = 3)] <- NA_real_; sp_sc <- rep(c("Packera aurea", "Packera dubia"), each = 20L)
            sdm_sc <- suppressWarnings(fit_and_project_maxent_sdm_maps(data.frame(catalogNumber = sprintf("SC_%02d", 1:40), species_standardized = sp_sc, analysis_group = sp_sc, determiner_tier = "Tier_1_Gold", coordinateUncertaintyInMeters = 150, latitude = rep(seq(34, 38, length.out = 20), 2), longitude = rep(seq(-82, -78, length.out = 20), 2), bio1_temp_mean = b1s, bio1_dup = b1s * 1.005 + rnorm(40, 0, 0.001), bio12_precip_annual = rnorm(40, 1250, 60), fine_bedrock_depth_cm = bds, stringsAsFactors = FALSE), NULL, file.path(tmp_r, "no_env"), file.path(tmp_r, "sdm_sc"), kept_vars = c("bio1_temp_mean", "bio1_dup", "bio12_precip_annual", "fine_bedrock_depth_cm"), focal_taxon = "Packera aurea", demo = FALSE))
            res$sdm <- list(
              crop_sdm_ok = terra::xmin(ex_a) >= -168.1 && terra::xmax(ex_a) <= -49.9 && file.exists(file.path(oe, "reports", "sdm_model_performance.csv")) && !file.exists(file.path(oe, "rasters", "sdm_packera_dubia_maxent_cloglog.tif")) && file.exists(file.path(sdm_o, "rasters", "sdm_packera_dubia_maxent_cloglog.tif")) && file.exists(file.path(sdm_o, "rasters", "sdm_packera_dubia_ensemble.tif")) && length(list.files(file.path(sdm_o, "figures"), pattern = "\\\\.pdf$")) == 0L && "Packera dubia" %in% pf_sd$Taxon_or_Morphotype && all(c("AUC_Block_MaxEnt", "CBI_MaxEnt", "AUC_Block_SpatialRF", "CBI_SpatialRF", "AUC_Block_Ensemble", "CBI_Ensemble") %in% names(pf_sd)),
              mx_ok = (mx_f$selected_feature_class %in% c("L", "LQ")) && mx_f$n_nonzero_betas < 17L && is.finite(mx_f$maxent_aicc) && length(pfb) == 10L && all(is.finite(pfb) & pfb > 0 & pfb < 1) && all(is.finite(mx_sp$predict_cloglog(data.frame(bio1_temp_mean = c(16.5, 11), fine_soil_ph = c(4.8, 6.6))))) && (!requireNamespace("glmnet", quietly = TRUE) || glmnet::glmnet.control()$fdev > 0),
              geo_ok = max(abs(Dkm - t(Dkm))) < 1e-10 && Dkm[1L, 2L] >= 77 && Dkm[1L, 2L] <= 80 && Dkm[1L, 3L] >= 110 && Dkm[1L, 3L] <= 112.5 && any(abs(g1m[, 1] - 777) < 1e-6) && !any(abs(g1m[, 1] + 999) < 1e-6) && nrow(bg_o$coords) >= 20L && all(bg_o$coords[, 1] <= -76.5) && max(apply(compute_haversine_dist_km_matrix(bg_o$coords, pxy), 1L, min)) <= 260 && ncol(bg_nd$X_bg) == 0L && identical(as.character(bg_nd$background_source), "No_Rasters_Unavailable") && is.finite(sdm_sc$performance$AUC_Block_Ensemble[1L]) && sdm_sc$performance$AUC_Block_Ensemble[1L] < 0.78
            )

            # 4. 5D hypervolume + Mammola-Cardoso beta, zero-leakage continuous FAMD ecotypes + M-null 1-vs-4, native cluster floor, & ecotype labels
            set.seed(101L); Zh <- rbind(cbind(rnorm(40), rnorm(40), rnorm(40, -3.2, 0.4), rnorm(40, 2.5, 0.4), rnorm(40, 0, 0.5)), cbind(rnorm(40), rnorm(40), rnorm(40, 3.2, 0.4), rnorm(40, -2.5, 0.4), rnorm(40, 0, 0.5)))
            hv <- compute_nd_hypervolume_overlap(Zh[1:40, ], Zh[41:80, ], n_mc = 2500L, seed = 42L, allow_mixture = FALSE)
            ab_hv <- .compute_analytical_bc_nd(Zh[1:40, ], Zh[41:80, ])
            set.seed(2026L); df_az <- data.frame(catalogNumber = sprintf("AZ_%03d", 1:60), species_standardized = "Packera dubia", longitude = c(rnorm(12, -82.5, 0.8), rnorm(48, -81, 1.4)), latitude = c(rnorm(12, 34.4, 0.6), rnorm(48, 33.8, 1)), bio1_temp_mean = rnorm(60, 16, 0.5), bio12_precip_annual = rnorm(60, 1280, 45), fine_bedrock_depth_cm = c(rep(0, 12), rnorm(48, 180, 12)), lithic_outcrop_index = c(rnorm(12, 0.9, 0.04), rnorm(48, 0.04, 0.02)), ssurgo_rock_outcrop_pct = c(rnorm(12, 45, 8), rep(0, 48)), fine_soil_sand = c(rnorm(12, 68, 4), rnorm(48, 74, 5)), fine_soil_ph = c(rnorm(12, 5.1, 0.2), rnorm(48, 5.6, 0.2)), topo_tri_500m = c(rnorm(12, 14, 2), rnorm(48, 1.8, 0.5)), sgmc_lithology_class = c(rep("Granitic_Felsic", 12), rep("Alluvial_Sand", 48)), outcrop_class = c(rep("Granitic flatrock", 12), rep("Non-Outcrop", 48)), is_edaphic_eligible_coord = c(rep(TRUE, 58), FALSE, FALSE), stringsAsFactors = FALSE)
            f_az <- discover_famd_gmm_ecotypes(df_az, c("bio1_temp_mean", "bio12_precip_annual", "fine_bedrock_depth_cm", "lithic_outcrop_index", "ssurgo_rock_outcrop_pct", "fine_soil_sand", "fine_soil_ph", "topo_tri_500m"), cat_cols = c("sgmc_lithology_class", "outcrop_class"), min_n_default = 15L, min_n_azonal = 8L, max_k = 5L)
            set.seed(77L); f_un <- discover_famd_gmm_ecotypes(data.frame(longitude = rnorm(50, -81, 1), latitude = rnorm(50, 34, 0.8), bio1_temp_mean = rnorm(50, 15, 0.8), bio12_precip_annual = rnorm(50, 1250, 60), fine_soil_ph = rnorm(50, 5.5, 0.3), fine_soil_sand = rnorm(50, 55, 8), fine_bedrock_depth_cm = rnorm(50, 150, 15)), c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_ph", "fine_soil_sand", "fine_bedrock_depth_cm"), cat_cols = character(0), min_n_default = 12L, max_k = 5L)

            set.seed(202612L); df_e1 <- data.frame(catalogNumber = sprintf("E_%02d", 1:44), decimalLatitude = c(rnorm(22, 35.5, 0.3), rnorm(22, 35.6, 0.3)), decimalLongitude = c(rnorm(22, -82, 0.3), rnorm(22, -81.9, 0.3)), fine_soil_ph = c(rnorm(22, 4.7, 0.2), rnorm(22, 7.6, 0.2)), fine_soil_sand = c(rnorm(22, 78, 3), rnorm(22, 28, 3)), lithic_outcrop_index = c(rnorm(22, 0.88, 0.05), rnorm(22, 0.12, 0.05)), wetland_seepage_index = c(rnorm(22, 0.08, 0.03), rnorm(22, 0.82, 0.05)), sgmc_lithology_class = c(rep("Felsic_Granitic_Gneiss", 22), rep("Carbonate_Calcareous", 22)), habitat_text_class = c(rep("Granitic_Flatrock", 22), rep("Calcareous_Glade", 22)), outcrop_class = c(rep("Granitic flatrock", 22), rep("Limestone glade", 22)), stringsAsFactors = FALSE)
            df_e2 <- df_e1; df_e2$sgmc_lithology_class <- "Unconsolidated_Sedimentary"; df_e2$habitat_text_class <- "Unrecorded"; df_e2$outcrop_class <- "Non-outcrop matrix"
            ea <- discover_famd_gmm_ecotypes(df_e1, c("fine_soil_ph", "fine_soil_sand", "lithic_outcrop_index", "wetland_seepage_index"), cat_cols = c("sgmc_lithology_class", "habitat_text_class", "outcrop_class"), seed = 42L)
            eb <- discover_famd_gmm_ecotypes(df_e2, c("fine_soil_ph", "fine_soil_sand", "lithic_outcrop_index", "wetland_seepage_index"), cat_cols = c("sgmc_lithology_class", "habitat_text_class", "outcrop_class"), seed = 42L)
            Zm <- matrix(rnorm(44L * 4L), 44L, 4L); cm <- cbind(df_e1$decimalLongitude, df_e1$decimalLatitude)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1"); mn1 <- run_accessible_m_clustering_null(Zm, cm, g_sel = 2L, obs_delta_icl = 18.0, B = 19L, seed = 42L)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4"); mn4 <- run_accessible_m_clustering_null(Zm, cm, g_sel = 2L, obs_delta_icl = 18.0, B = 19L, seed = 42L)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
            if (!exists("run_nunes_pearson_biogeographic_null", mode = "function")) source("scripts/analysis/step05_nunes_pearson_null.R")
            np_g <- c(rep("A", 22L), rep("B", 22L))
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1"); np1 <- run_nunes_pearson_biogeographic_null(as.matrix(df_e1[, c("fine_soil_ph", "fine_soil_sand", "lithic_outcrop_index")]), cm, np_g, mode = "confirmatory", B = 39L, seed = 42L)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4"); np4 <- run_nunes_pearson_biogeographic_null(as.matrix(df_e1[, c("fine_soil_ph", "fine_soil_sand", "lithic_outcrop_index")]), cm, np_g, mode = "confirmatory", B = 39L, seed = 42L)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
            pw_zt <- compute_uncertainty_disk_precision_weights(data.frame(coordinateUncertaintyInMeters = c(200, 1800, 3500, 8000, NA_real_), is_centroid_or_inst_coord = FALSE))
            ler_chk <- compute_uncertainty_disk_ler_r(c(0.50, 0.0), c(0.005, 0.005))
            ari_chk <- compute_adjusted_rand_index_r(c("A", "A", "B", "B"), c("X", "X", "Y", "Y"))

            set.seed(101L)
            f_flr <- discover_famd_gmm_ecotypes(data.frame(catalogNumber = paste0("EF_", 1:40), species_standardized = "Packera dubia", determiner_tier = c(rep("Tier_2_Silver", 26L), rep("Reassigned_Passive", 14L)), is_reassigned_inbound = c(rep(FALSE, 26L), rep(TRUE, 14L)), decimalLatitude = c(rnorm(24, 35.5, 0.15), rnorm(16, 36.4, 0.15)), decimalLongitude = c(rnorm(24, -79.2, 0.15), rnorm(16, -78.3, 0.15)), fine_soil_ph = c(rnorm(24, 5.1, 0.12), rnorm(16, 7.8, 0.12)), fine_bedrock_depth_cm = c(rnorm(24, 150, 8), rnorm(16, 20, 3)), fine_soil_sand = c(rnorm(24, 30, 3), rnorm(16, 76, 3)), stringsAsFactors = FALSE), num_cols = c("fine_soil_ph", "fine_bedrock_depth_cm", "fine_soil_sand"), min_n_default = 8L)

            lw <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", nwi_wetland_system = "Palustrine", soil_silt_pct = 38, decimalLongitude = -93, decimalLatitude = 32), 1L)
            ls <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", nwi_wetland_system = "Palustrine", fine_soil_sand = 68, decimalLongitude = -81, decimalLatitude = 32.5), 2L)
            lm_b <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", nwi_wetland_system = "Palustrine", fine_soil_sand = 45, soil_silt_pct = 20, decimalLongitude = -76.5, decimalLatitude = 37.5), 3L)
            lds <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", is_nwi_wetland = 0L, nwi_wetland_system = "Palustrine", fine_soil_sand = 76, soil_silt_pct = 12, elevation_m = 35, decimalLongitude = -80.8, decimalLatitude = 32.8), 1L)
            lpr <- generate_descriptive_ecotype_label(data.frame(sgmc_lithology_class = "Unconsolidated_Sediments", is_nwi_wetland = 0L, fine_soil_sand = 22, soil_silt_pct = 55, decimalLongitude = -94.2, decimalLatitude = 35.1), 2L)
            urb_clean <- normalize_ssurgo_cols(data.frame(catalogNumber = c("DE1", "VA_W"), latitude = c(38.56, 36.77), longitude = c(-75.06, -76.16), musym = c("BuA", "W"), muname = c("Brockatonorton-Urban land complex, 0 to 2 percent slopes", "Water"), taxsuborder = c("", ""), taxgreatgroup = c("", ""), is_rock_outcrop = c(TRUE, FALSE), outcrop_class = c("Granitic flatrock", "Non-outcrop matrix"), ssurgo_rock_outcrop_pct = c(40, 0), ssurgo_lithic_series_pct = c(0, 0), ssurgo_bedrock_depth_cm = c(38, 200), ssurgo_sand_pct = c(75, 52), stringsAsFactors = FALSE))
            disj_lbl_w <- .resolve_dynamic_disjunct_sector_label(c(34.5, 35.0), c(-93.5, -94.0), c(35.0, 36.0), c(-79.0, -78.0), c("South_Central_Plains", "South_Central_Plains"), c("Piedmont", "Southeastern_Plains"))
            ens_max_v <- max(terra::values(terra::rast(file.path(sdm_o, "rasters", "sdm_packera_dubia_ensemble.tif"))), na.rm = TRUE)
            set.seed(202613L)
            df_halo <- data.frame(
              catalogNumber = sprintf("HL_%03d", 1:84), species_standardized = "Packera dubia",
              decimalLatitude = c(rnorm(18, 34.4, 0.4), rnorm(54, 35.2, 1.1), rnorm(12, 37.2, 0.5)),
              decimalLongitude = c(rnorm(18, -82.2, 0.5), rnorm(54, -78.1, 0.8), rnorm(12, -76.2, 0.4)),
              elevation_m = c(rnorm(18, 265, 35), rnorm(54, 12, 4), rnorm(12, 4, 2)),
              topo_elev_range_500m = c(rnorm(18, 52, 10), rnorm(54, 5, 1.5), rnorm(12, 3, 1)),
              topo_tri_500m = c(rnorm(18, 2.4, 0.3), rnorm(54, 0.28, 0.06), rnorm(12, 0.18, 0.05)),
              topo_slope_deg = c(rnorm(18, 2.6, 0.4), rnorm(54, 0.38, 0.08), rnorm(12, 0.32, 0.08)),
              fine_cfvo_pct = c(rnorm(18, 5.2, 0.8), rep(1.0, 66)),
              fine_bedrock_depth_cm = c(rep(0, 12), rnorm(6, 170, 10), rep(200, 66)),
              lithic_outcrop_index = c(rnorm(12, 0.86, 0.04), rnorm(6, 0.09, 0.02), rnorm(66, 0.02, 0.01)),
              ssurgo_rock_outcrop_pct = c(rnorm(12, 85, 8), rep(0, 72)),
              fine_soil_ph = c(rnorm(18, 5.4, 0.12), rnorm(54, 5.0, 0.10), rnorm(12, 4.9, 0.10)),
              fine_soil_sand = c(rnorm(18, 55, 4), rnorm(54, 72, 4), rnorm(12, 60, 5)),
              ilr_texture_1 = c(rnorm(18, 0.65, 0.15), rnorm(54, 1.45, 0.15), rnorm(12, 1.05, 0.18)),
              fine_soil_cec = c(rnorm(18, 3.8, 0.6), rnorm(54, 7.2, 1.0), c(24, 28, 35, 22, 27, 38, 106, 25, 31, 23, 29, 26)),
              log_soil_om = c(rnorm(18, 0.55, 0.15), rnorm(54, 1.02, 0.18), rnorm(12, 2.85, 0.25)),
              sgmc_lithology_class = c(rep("Felsic_Granitic_Gneiss", 18), rep("Unconsolidated_Sedimentary", 66)),
              is_edaphic_eligible_coord = TRUE, stringsAsFactors = FALSE
            )
            f_halo <- discover_famd_gmm_ecotypes(df_halo, seed = 42L)
            df_2km <- data.frame(
              catalogNumber = sprintf("BC_%02d", 1:26), species_standardized = "Packera serpenticola",
              determiner_tier = "Tier_1_Gold", coordinateUncertaintyInMeters = 120.0,
              latitude = 35.084 + rnorm(26, 0, 0.004), longitude = -83.616 + rnorm(26, 0, 0.004),
              fine_soil_ph = c(rnorm(13, 4.8, 0.05), rnorm(13, 5.1, 0.05)),
              topo_twi_30m = c(rnorm(13, 3.2, 0.2), rnorm(13, 10.8, 0.3)),
              fine_bedrock_depth_cm = c(rnorm(13, 18, 3), rnorm(13, 65, 5)), stringsAsFactors = FALSE
            )
            r_2km <- resolve_analysis_group(df_2km, intraspecific_mode = TRUE, allow_unimodal_null = FALSE)
            if (!exists("evaluate_biological_allopatry_barrier_r", mode = "function")) source("scripts/analysis/step05_allopatry_barrier_test.R")
            set.seed(505L)
            ca_al <- cbind(rnorm(12L, -82.5, 0.06), rnorm(12L, 35.0, 0.06))
            cb_al <- cbind(rnorm(12L, -81.5, 0.06), rnorm(12L, 35.0, 0.06))
            env_occ <- data.frame(bio1_temp_mean = rnorm(12L, 14.0, 0.3), bio12_precip_annual = rnorm(12L, 1200.0, 25.0), fine_soil_ph = rnorm(12L, 5.2, 0.15))
            bg_c_t <- rbind(cbind(seq(-82.3, -81.7, length.out = 20L), rep(35.0, 20L)), cbind(rnorm(30L, -82.5, 0.1), rnorm(30L, 35.0, 0.1)))
            bg_e_trough <- data.frame(bio1_temp_mean = c(rnorm(20L, 26.0, 0.4), rnorm(30L, 14.0, 0.3)), bio12_precip_annual = c(rnorm(20L, 420.0, 20.0), rnorm(30L, 1200.0, 25.0)), fine_soil_ph = c(rnorm(20L, 8.2, 0.15), rnorm(30L, 5.2, 0.15)))
            bg_e_suit <- data.frame(bio1_temp_mean = rnorm(50L, 14.0, 0.3), bio12_precip_annual = rnorm(50L, 1200.0, 25.0), fine_soil_ph = rnorm(50L, 5.2, 0.15))
            tg_real <- rbind(
              data.frame(longitude = c(ca_al[, 1L], cb_al[, 1L]), latitude = c(ca_al[, 2L], cb_al[, 2L]), species_standardized = "Packera testendemic", stringsAsFactors = FALSE),
              data.frame(longitude = seq(-82.32, -81.68, length.out = 12L), latitude = seq(34.92, 35.08, length.out = 12L), species_standardized = "Packera aurea", stringsAsFactors = FALSE)
            )
            tg_hole <- rbind(
              data.frame(longitude = c(ca_al[, 1L], cb_al[, 1L]), latitude = c(ca_al[, 2L], cb_al[, 2L]), species_standardized = "Packera testendemic", stringsAsFactors = FALSE),
              data.frame(longitude = c(rnorm(6L, -82.6, 0.05), rnorm(6L, -81.4, 0.05)), latitude = c(rnorm(6L, 35.15, 0.04), rnorm(6L, 34.85, 0.04)), species_standardized = "Packera aurea", stringsAsFactors = FALSE)
            )
            al_pass <- evaluate_biological_allopatry_barrier_r(ca_al, cb_al, focal_taxon = "Packera testendemic", env_a = env_occ, env_b = env_occ, bg_coords = bg_c_t, bg_env = bg_e_trough, target_group_df = tg_real)
            al_hole <- evaluate_biological_allopatry_barrier_r(ca_al, cb_al, focal_taxon = "Packera testendemic", env_a = env_occ, env_b = env_occ, bg_coords = bg_c_t, bg_env = bg_e_trough, target_group_df = tg_hole)
            al_suit <- evaluate_biological_allopatry_barrier_r(ca_al, cb_al, focal_taxon = "Packera testendemic", env_a = env_occ, env_b = env_occ, bg_coords = bg_c_t, bg_env = bg_e_suit, target_group_df = tg_real)
            # Transboundary spatial-missingness guard & Step 05 Stream A infraspecific_taxon priority
            if (!exists("discover_spatial_edaphic_mixture", mode = "function")) source("scripts/analysis/step05_spatial_edaphic_mixture.R")
            if (!exists("resolve_stream_a_bio_partitions", mode = "function")) source("scripts/analysis/step05_dual_stream_orchestrator.R")
            set.seed(506L); n_tb <- 60L
            df_tb <- data.frame(
              catalogNumber = sprintf("TB_%02d", seq_len(n_tb)), species_standardized = "Packera paupercula",
              infraspecific_taxon = c(rep("var. paupercula", 30L), rep("var. savannarum", 30L)),
              decimalLatitude = seq(40.0, 52.0, length.out = n_tb),
              decimalLongitude = seq(-88.0, -76.0, length.out = n_tb),
              coordinateUncertaintyInMeters = rep(500.0, n_tb), is_edaphic_eligible_coord = TRUE,
              fine_bedrock_depth_cm = ifelse(seq(40.0, 52.0, length.out = n_tb) <= 49.0, seq(20.0, 200.0, length.out = n_tb), NA_real_),
              fine_soil_ph = c(rnorm(30L, 5.2, 0.2), rnorm(30L, 7.3, 0.2)),
              ilr_texture_1 = c(rnorm(30L, -1.2, 0.2), rnorm(30L, 1.2, 0.2)),
              ilr_texture_2 = rnorm(n_tb, 0.0, 0.3), stringsAsFactors = FALSE
            )
            f_tb <- discover_spatial_edaphic_mixture(df_tb, seed = 42L)
            sa_tb <- resolve_stream_a_bio_partitions(df_tb, seed = 42L, demo = TRUE)
            transb_ok <- ("fine_bedrock_depth_cm" %in% f_tb$dropped_geo_censored) && !("fine_bedrock_depth_cm" %in% f_tb$selected_vars) && identical(sa_tb$bio_source, "Recognized_Infraspecific_Taxon") && sa_tb$k_bio == 2L
            # Zero-inflated azonal outcrop retention (82% coastal floor + 18% continuous outcrop tail; claypans must not flip into outcrops)
            set.seed(507L); n_out <- 12L; n_cst <- 54L; n_zi <- n_out + n_cst
            df_zi <- data.frame(
              catalogNumber = sprintf("ZI_%02d", seq_len(n_zi)), species_standardized = "Packera dubia",
              determiner_tier = "Tier_1_Gold", coordinateUncertaintyInMeters = rep(250.0, n_zi), is_edaphic_eligible_coord = TRUE,
              latitude = c(seq(33.4, 34.8, length.out = n_out), seq(36.2, 38.6, length.out = n_cst)),
              longitude = c(seq(-83.5, -80.5, length.out = n_out), seq(-77.2, -75.2, length.out = n_cst)),
              outcrop_ler_10km = c(seq(0.55, 1.85, length.out = n_out), rep(-1.0414, n_cst)),
              ssurgo_disk_outcrop_prob = c(seq(0.08, 0.72, length.out = n_out), rep(0.0, n_cst)),
              ssurgo_disk_lithic_prob = c(seq(0.10, 0.68, length.out = n_out), rep(0.0, n_cst)),
              fine_bedrock_depth_cm = c(rep(155.0, 4L), rnorm(n_out - 4L, 35.0, 6.0), rep(68.0, 4L), rnorm(n_cst - 4L, 195.0, 8.0)),
              fine_soil_cec = rnorm(n_zi, 8.0, 1.2), fine_soil_ph = rnorm(n_zi, 5.2, 0.2),
              surficial_material_class = c(rep("Residual_Crystalline_Saprolite", n_out), rep("Coastal_Marine_Sand", n_cst)),
              sgmc_lithology_class = c(rep("Felsic_Granitic_Gneiss", n_out), rep("Unconsolidated_Sedimentary", n_cst)),
              stringsAsFactors = FALSE
            )
            f_zi <- discover_spatial_edaphic_mixture(df_zi, seed = 42L)
            zi_outcrop_ok <- isTRUE(f_zi$accepted) && f_zi$k_opt == 2L &&
              any(f_zi$selected_vars %in% c("outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob")) &&
              length(unique(f_zi$labels[seq_len(n_out)])) == 1L &&
              length(unique(f_zi$labels[(n_out + 1L):n_zi])) == 1L &&
              !identical(f_zi$labels[1L], f_zi$labels[n_out + 1L])
            # 5. Sector-stratified Stream B cap (max_k = 2 when disjunct exists; min_tr_sec = 60 keeps n_tr = 44 disjunct intact)
            set.seed(508L); n_p1 <- 100L; n_p2 <- 100L; n_p3 <- 40L; n_pri <- n_p1 + n_p2 + n_p3; n_dis <- 44L; n_sec <- n_pri + n_dis
            df_sec <- data.frame(
              catalogNumber = sprintf("SCB_%03d", seq_len(n_sec)), species_standardized = "Packera dubia",
              determiner_tier = "Tier_1_Gold", coordinateUncertaintyInMeters = rep(250.0, n_sec),
              is_centroid_or_inst_coord = FALSE, is_edaphic_eligible_coord = TRUE,
              biogeographic_sector = c(rep("Continuous_Range", n_pri), rep("Western_South_Central_Plains_Disjunct", n_dis)),
              latitude = c(rnorm(n_p1, 35.8, 0.45), rnorm(n_p2, 34.6, 0.45), rnorm(n_p3, 35.2, 0.35), rnorm(22L, 33.6, 0.35), rnorm(22L, 34.4, 0.35)),
              longitude = c(rnorm(n_p1, -76.8, 0.40), rnorm(n_p2, -81.4, 0.45), rnorm(n_p3, -79.1, 0.35), rnorm(22L, -94.2, 0.35), rnorm(22L, -93.3, 0.35)),
              fine_soil_ph = c(rnorm(n_p1, 4.8, 0.16), rnorm(n_p2, 6.4, 0.16), rnorm(n_p3, 5.6, 0.20), rnorm(22L, 4.7, 0.15), rnorm(22L, 7.2, 0.15)),
              fine_bedrock_depth_cm = c(rnorm(n_p1, 192.0, 6.0), rnorm(n_p2, 26.0, 6.0), rnorm(n_p3, 110.0, 12.0), rnorm(22L, 185.0, 6.0), rnorm(22L, 30.0, 5.0)),
              fine_soil_sand = c(rnorm(n_p1, 82.0, 3.0), rnorm(n_p2, 48.0, 3.0), rnorm(n_p3, 65.0, 4.0), rnorm(22L, 78.0, 3.0), rnorm(22L, 26.0, 3.0)),
              lithic_outcrop_index = c(rnorm(n_p1, 0.04, 0.015), rnorm(n_p2, 0.86, 0.04), rnorm(n_p3, 0.42, 0.05), rnorm(22L, 0.05, 0.02), rnorm(22L, 0.82, 0.04)),
              fine_soil_cec = c(rnorm(n_p1, 5.2, 0.7), rnorm(n_p2, 14.5, 1.0), rnorm(n_p3, 9.8, 1.0), rnorm(22L, 6.0, 0.8), rnorm(22L, 18.0, 1.0)),
              sgmc_lithology_class = c(rep("Unconsolidated_Sedimentary", n_p1 + n_p3), rep("Felsic_Granitic_Gneiss", n_p2), rep("Unconsolidated_Sedimentary", n_dis)),
              stringsAsFactors = FALSE
            )
            f_sec <- discover_sector_stratified_ecotypes(df_sec, num_cols = c("fine_soil_ph", "fine_bedrock_depth_cm", "fine_soil_sand", "lithic_outcrop_index", "fine_soil_cec"), seed = 42L)
            pri_sec_lbls <- unique(stats::na.omit(f_sec$labels[seq_len(n_pri)]))
            dis_sec_lbls <- unique(stats::na.omit(f_sec$labels[(n_pri + 1L):n_sec]))
            sec_cap_ok <- isTRUE(f_sec$accepted) && f_sec$k_opt == 3L && length(pri_sec_lbls) <= 2L && length(pri_sec_lbls) == 2L && identical(dis_sec_lbls, "Ecotype_3_Western_South_Central_Plains_Disjunct")

            # 6. Post-CV collapse synchronization (05_multimodal_spatial_rf.R) & fig05d grouping priority (step05d_substrate_figures.R)
            if (!exists(".resolve_05d_groups_and_styles", mode = "function")) source("scripts/figures/step05d_substrate_figures.R")
            df_p1 <- data.frame(
              species_standardized = rep("Packera dubia", 20L),
              ecotype_regime = rep(c("Ecotype_1_A", "Ecotype_2_B"), each = 10L),
              analysis_group = rep(c("Ecotype_1_A", "Ecotype_2_B"), each = 10L),
              stream_b_ecotype_regime = rep(c("Ecotype_1_X", "Ecotype_2_Y", "Ecotype_3_Z", "Ecotype_4_W"), each = 5L),
              stringsAsFactors = FALSE
            )
            g_p1 <- .resolve_05d_groups_and_styles(df_p1)
            set.seed(509L); n_cl <- 35L
            v_col_csv <- file.path(tmp_r, "col_vouchers.csv"); f_col_csv <- file.path(tmp_r, "col_flags.csv"); s_col_csv <- file.path(tmp_r, "col_sum.csv")
            df_cl_in <- data.frame(
              catalogNumber = sprintf("COL_%02d", seq_len(n_cl)), species_standardized = "Packera dubia",
              determiner_tier = "Tier_1_Gold", regional_group = rep(c("Piedmont", "Southeastern_Plains"), length.out = n_cl),
              latitude = runif(n_cl, 33.5, 36.5), longitude = runif(n_cl, -82.0, -77.5),
              coordinateUncertaintyInMeters = rep(200.0, n_cl), doy = rep(120L, n_cl),
              bio1_temp_mean = rnorm(n_cl, 16.0, 1.0), bio12_precip_annual = rnorm(n_cl, 1250.0, 60.0),
              fine_soil_ph = rnorm(n_cl, 5.5, 0.4), fine_soil_sand = rnorm(n_cl, 55.0, 8.0),
              fine_bedrock_depth_cm = rnorm(n_cl, 120.0, 20.0), fine_soil_cec = rnorm(n_cl, 9.0, 1.5),
              lithic_outcrop_index = runif(n_cl, 0.05, 0.30), sgmc_lithology_class = "Unconsolidated_Sedimentary",
              stringsAsFactors = FALSE
            )
            df_cl_in$decimalLatitude <- df_cl_in$latitude; df_cl_in$decimalLongitude <- df_cl_in$longitude
            readr::write_csv(df_cl_in, v_col_csv)
            orig_ds_fn <- run_step05_dual_stream_analysis
            Sys.setenv(PLANTMATICS_SKIP_SDM_PROJECTION = "1", PLANTMATICS_SKIP_FIGURES = "1")
            tryCatch({{
              assign("run_step05_dual_stream_analysis", function(df, ...) {{
                df <- as.data.frame(df, stringsAsFactors = FALSE); nr <- nrow(df)
                rej <- rep(paste0("Ecotype_", 1:5, "_Rejected"), length.out = nr)
                df$analysis_group <- rej; df$ecotype_regime <- rej; df$stream_b_ecotype_regime <- rej
                df$stream_ab_ari <- rep(0.64, nr); df$ecotype_biological_gate_status <- rep("Pending_Stage6_Organismal_Gate", nr)
                attr(df, "is_post_selection_ecotype") <- TRUE; attr(df, "ecotype_engine") <- "Clustvarsel_PottsMRF"
                df
              }}, envir = .GlobalEnv)
              suppressMessages(suppressWarnings(main(c("--vouchers", v_col_csv, "--env-dir", e_d1, "--output-flags", f_col_csv, "--output-summary", s_col_csv, "--ssurgo-table", file.path(tmp_r, "col_ss.csv"), "--contingency-table", file.path(tmp_r, "col_ct.csv"), "--pheno-anomalies", file.path(tmp_r, "col_pa.csv"), "--pheno-summary", file.path(tmp_r, "col_ps.csv"), "--permutations", "5", "--n-trees", "15", "--intraspecific-mode", "--demo"))))
            }}, finally = {{
              assign("run_step05_dual_stream_analysis", orig_ds_fn, envir = .GlobalEnv)
              Sys.unsetenv("PLANTMATICS_SKIP_SDM_PROJECTION")
            }})
            col_out <- readr::read_csv(f_col_csv, show_col_types = FALSE)
            g_col <- .resolve_05d_groups_and_styles(col_out)
            collapse_fig_ok <- identical(sort(g_p1$active), c("Ecotype_1_A", "Ecotype_2_B")) &&
              nrow(col_out) == n_cl && all(col_out$ecotype_regime == "Packera dubia") &&
              all(col_out$stream_b_ecotype_regime == col_out$ecotype_regime) &&
              all(is.na(col_out$stream_ab_ari)) &&
              all(col_out$ecotype_biological_gate_status == "Unimodal_Single_Regime") &&
              !any(grepl("^Ecotype_", g_col$active))
            res$famd <- list(
              hv_ok = hv$BC_nd < 0.25 && hv$Sorensen_HV < 0.25 && abs(hv$HV_Beta_Total - (hv$HV_Beta_Repl + hv$HV_Beta_Rich)) < 1e-3 && hv$HV_Beta_Repl > 0.50 && abs(round(ab_hv$BC_nd, 4) - hv$BC_nd) == 0.0 && abs(round(ab_hv$Mahal_D_nd, 3) - hv$Mahal_D_nd) == 0.0,
              az_ok = all(is.na(f_az$labels[59:60])) && f_az$k_opt == 2L && f_az$metrics$spatial_oof_bal_acc >= 0.70 && min(table(f_az$labels)) >= 8L && length(f_az$metrics$cat_predictors) == 0L && f_un$k_opt == 1L && urb_clean$ssurgo_rock_outcrop_pct[1L] == 0.0 && is.na(urb_clean$ssurgo_bedrock_depth_cm[1L]) && !isTRUE(urb_clean$is_rock_outcrop[1L]) && is.na(urb_clean$ssurgo_sand_pct[2L]) && identical(disj_lbl_w, "Western_South_Central_Plains_Disjunct") && is.finite(ens_max_v) && ens_max_v > 0.15 && isTRUE(f_halo$accepted) && f_halo$k_opt == 2L && length(unique(f_halo$labels[1:18])) == 1L && !(unique(f_halo$labels[1:18]) %in% f_halo$labels[73:84]) && identical(unique(r_2km$analysis_group), "Packera serpenticola"),
              zero_leak_ok = ea$k_opt == 2L && eb$k_opt == 2L && identical(match(as.character(ea$labels), unique(as.character(ea$labels))), match(as.character(eb$labels), unique(as.character(eb$labels)))) && abs(mn1$delta_icl_q95 - mn4$delta_icl_q95) < 1e-12 && abs(mn1$null_p - mn4$null_p) < 1e-12 && abs(np1$p_nunes - np4$p_nunes) < 1e-12 && isTRUE(np1$passes) && identical(pw_zt$is_train_eligible, c(TRUE, TRUE, FALSE, FALSE, FALSE)) && identical(pw_zt$is_passive_eligible, c(FALSE, FALSE, TRUE, FALSE, FALSE)) && pw_zt$precision_weight[5L] == 0.0 && ler_chk[1L] > 1.5 && ler_chk[2L] < -1.0 && abs(ari_chk - 1.0) < 1e-9,
              floor_ok = !isTRUE(f_flr$accepted) && f_flr$k_opt == 1L,
              allopatry_ok = isTRUE(al_pass$is_verified_biological_allopatry) && identical(al_pass$status, "Verified_Biological_Allopatry") && is.finite(al_pass$gap_km) && al_pass$gap_km < 150.0 && isTRUE(al_pass$tg_ok) && isTRUE(al_pass$trough_ok) && !isTRUE(al_hole$is_verified_biological_allopatry) && identical(al_hole$status, "Uncorroborated_Sampling_Gap") && !isTRUE(al_suit$is_verified_biological_allopatry) && identical(al_suit$status, "Continuous_Suitable_Corridor"),
              transb_ok = isTRUE(transb_ok) && isTRUE(zi_outcrop_ok),
              sec_cap_ok = isTRUE(sec_cap_ok),
              collapse_fig_ok = isTRUE(collapse_fig_ok),
              lbl_ok = grepl("Warm_Prairie_Loam_Basin", lw) && grepl("Southern_Deep_Sand_Basin", ls) && grepl("MidAtlantic_Coastal_Basin", lm_b) && grepl("SE_Atlantic_Deep_Sand", lds) && !grepl("Basin", lds) && grepl("Silty_Prairie_Plains", lpr) && !("nwi_wetland_system" %in% VALID_CATEGORICAL_ECO_PREDICTORS)
            )
            jsonlite::write_json(res, "{out_json.as_posix()}", auto_unbox = TRUE, na = "null", digits = 10)
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_file)], stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0 or not out_json.exists():
            raise RuntimeError(f"Batched Step 05 edaphic/niche Warm-R failed:\n{proc.stderr}\n{proc.stdout}")
        cls.data = json.loads(out_json.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp_dir"):
            cls._tmp_dir.cleanup()

    def test_pedology_niche_overlap_contingency_and_19_bioclim_gating(self) -> None:
        ped, nc = self.data["ped"], self.data["niche"]
        for k in ("rh_ok", "co_ok", "sg_ok", "bf_ok"):
            self.assertTrue(bool(ped[k]), f"Pedology check failed: {k}")
        for k in ("part_ok", "post_sel_ok", "nd_ok", "tb_ok"):
            self.assertTrue(bool(nc[k]), f"Niche/contingency check failed: {k}")
        con_df = pd.read_csv(self.con_out)
        self.assertEqual(con_df.loc[0, "Taxon"], "Omnibus_Substrate_Contingency_Across_Active_Groups")
        self.assertTrue({"Dominant_Lithology_Class", "P_Value_BH"}.issubset(con_df.columns))

    def test_sdm_geotiff_maxent_aicc_hypervolume_zero_leakage_famd_and_labels(self) -> None:
        sdm, fm = self.data["sdm"], self.data["famd"]
        for k in ("crop_sdm_ok", "mx_ok", "geo_ok"):
            self.assertTrue(bool(sdm[k]), f"SDM/geo check failed: {k}")
        for k in ("hv_ok", "az_ok", "zero_leak_ok", "floor_ok", "allopatry_ok", "transb_ok", "sec_cap_ok", "collapse_fig_ok", "lbl_ok"):
            self.assertTrue(bool(fm[k]), f"Hypervolume/FAMD/label check failed: {k}")


if __name__ == "__main__":
    unittest.main()
