#!/usr/bin/env python3
"""Regression tests for Stage 6 dynamic diagnosability, key trait floor, shrinkage covariance, joint deduplication, and 4-panel PNG."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.harvest.authority.step01_concept_authority_utils import CURATED_LOCUS_CLASSICUS_BY_TAXON
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd

_R_STAGE6_PROBE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
if (!exists("compute_per_species_shrinkage_s_inv_map", mode = "function")) source("plantmatics/morphometrics/authority/authority_weighting_utils.R")
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]; out_png <- args[2L]; out_single_png <- args[3L]
skip_figs <- identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", ""), "1")

# 1. ss_lin core-size priority (N=30 beats alphabetically-earlier Allopatric_Disjunct_Sector N=8) & joint sector x ecotype dedup
df_ss <- data.frame(
  catalogNumber = sprintf("SC_%02d", 1:38), species_standardized = "Packera schweinitziana",
  decimalLatitude = c(seq(44.0, 46.5, length.out = 30L), seq(36.05, 36.15, length.out = 8L)),
  decimalLongitude = c(seq(-73.0, -70.0, length.out = 30L), seq(-82.15, -82.05, length.out = 8L)),
  biogeographic_sector = c(rep("Continuous_Range", 30L), rep("Southern_Blue_Ridge_Disjunct", 8L)),
  ecotype_regime = "Packera schweinitziana", stringsAsFactors = FALSE
)
lin_ss <- assign_stage06_candidate_lineages(df_ss, min_n = 5L)

df_dedup <- data.frame(
  catalogNumber = sprintf("DD_%02d", 1:48), species_standardized = "Packera dubia",
  decimalLatitude = c(seq(34.0, 34.8, length.out = 12L), seq(32.5, 33.5, length.out = 12L), seq(31.0, 32.0, length.out = 12L), seq(38.0, 39.0, length.out = 12L)),
  decimalLongitude = c(seq(-82.5, -81.5, length.out = 12L), seq(-80.0, -79.0, length.out = 12L), seq(-96.0, -95.0, length.out = 12L), seq(-86.0, -85.0, length.out = 12L)),
  ecotype_regime = c(rep("Ecotype_1_Felsic_Lithic_Upland", 12L), rep("Ecotype_2_Alluvial_Sandy_Matrix", 12L), rep("Ecotype_3_Subhumid_Prairie_Plains", 12L), rep("Ecotype_2_Alluvial_Sandy_Matrix", 12L)),
  sensu_stricto_ecotype_regime = "Ecotype_1_Felsic_Lithic_Upland",
  biogeographic_sector = c(rep("Continuous_Range", 24L), rep("Disjunct_SW_Sector", 12L), rep("Disjunct_NW_Sector", 12L)), stringsAsFactors = FALSE
)
lin_dd <- assign_stage06_candidate_lineages(df_dedup, min_n = 5L)

# 2. Dynamic Panel B (wetland_seepage_index + bio11_temp_coldest_qtr) & 4-panel + single-lineage PNGs
set.seed(123L); n_a <- 24L; n_b <- 24L
df_wet <- data.frame(
  catalogNumber = sprintf("CR_%02d", 1:(n_a + n_b)), species_standardized = "Packera crawfordii",
  decimalLatitude = c(seq(36.5, 39.5, length.out = n_a), seq(42.0, 45.0, length.out = n_b)),
  decimalLongitude = c(seq(-77.5, -75.0, length.out = n_a), seq(-74.0, -71.0, length.out = n_b)),
  is_edaphic_eligible_coord = TRUE, fine_soil_sand = rnorm(n_a + n_b, 45.0, 12.0), lithic_outcrop_index = rnorm(n_a + n_b, 0.01, 0.005),
  wetland_seepage_index = c(rnorm(n_a, 0.85, 0.05), rnorm(n_b, 0.25, 0.05)), bio11_temp_coldest_qtr = c(rnorm(n_a, 4.5, 0.8), rnorm(n_b, -7.5, 0.8)),
  PC1 = c(rnorm(n_a, -1.8, 0.4), rnorm(n_b, 1.8, 0.4)), PC2 = rnorm(n_a + n_b, 0.0, 0.5),
  aspect_ratio = c(rnorm(n_a, 2.8, 0.2), rnorm(n_b, 1.7, 0.2)), solidity = c(rnorm(n_a, 0.88, 0.03), rnorm(n_b, 0.72, 0.03)),
  taxon_reported_cytotypes = "2n=46 (2x)", stringsAsFactors = FALSE
)
lin_w <- c(rep("Sensu_Stricto_Wetland_Seepage_High", n_a), rep("Wetland_Seepage_Low", n_b))
key_w <- build_dichotomous_key_table(df_wet, lin_w)
sep_w <- select_stage06_separating_eco_axes(df_wet, lin_w, key_df = key_w)
oof_w <- run_candidate_lineage_oof_cda(df_wet, lin_w, c("PC1", "PC2", "aspect_ratio", "solidity"))
if (!skip_figs) render_lineage_diagnosability_png(df_wet, lin_w, oof_w, key_w, "Packera crawfordii", out_png, sep_axes_res = sep_w)

# 2b. Stage 6 contour-outlier suppression in passive CV1/CV2 & G=3 2D outlier clipping
df_g3 <- rbind(df_wet, transform(df_wet[1:12, ], catalogNumber = sprintf("CR_C%02d", 1:12), PC1 = rnorm(12L, 0.0, 0.3), PC2 = rnorm(12L, 2.5, 0.3)))
df_g3$is_contour_outlier <- c(TRUE, rep(FALSE, nrow(df_g3) - 1L))
df_g3$PC1[1L] <- 99.0; df_g3$PC2[1L] <- -88.0
lin_g3 <- c(lin_w, rep("Third_Lineage_C", 12L))
oof_g3 <- run_candidate_lineage_oof_cda(df_g3, lin_g3, c("PC1", "PC2", "aspect_ratio", "solidity"))
g3_out_cv_na <- is.na(oof_g3$cv1[1L]) && is.na(oof_g3$cv2[1L]) && all(is.finite(oof_g3$cv1[-1L]))

lbl_clean <- .clean_regime_lbl(c("Ecotype_1_lithic_outcrop_index_Low", "Ecotype_2_lithic_outcrop_index_High"))

df_serp <- data.frame(
  catalogNumber = sprintf("SP_%02d", 1:24), species_standardized = "Packera serpenticola",
  determiner_tier = c(rep("Tier_1_Gold", 14L), rep("Tier_2_Silver", 10L)), is_type_specimen = c(rep(TRUE, 6L), rep(FALSE, 18L)),
  is_edaphic_eligible_coord = TRUE, soil_ca_mg_molar_ratio = rnorm(24L, 0.72, 0.04), soil_ultramafic_ni_cr_index = rnorm(24L, 3.95, 0.03),
  PC1 = rnorm(24L, 0, 0.1), PC2 = rnorm(24L, 0, 0.08), blade_length_mm = rnorm(24L, 29, 4), blade_width_mm = rnorm(24L, 20, 3),
  aspect_ratio = rnorm(24L, 1.3, 0.15), dissection_index = rnorm(24L, 1.16, 0.05), taxon_reported_cytotypes = "3x", stringsAsFactors = FALSE
)
serp_eco_ax <- .select_single_lineage_eco_axes(df_serp)
if (!skip_figs) render_lineage_diagnosability_png(df_serp, rep(NA_character_, 24L), list(available = FALSE), data.frame(), "Packera serpenticola", out_single_png)

# 3. Exclusive 1-to-1 basionym assignment, per-lineage IQR key, NA d_edaph guard, & non-circular Stage 6 rank guards
df_ex <- data.frame(
  catalogNumber = sprintf("EX_%02d", 1:30), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold",
  decimalLatitude = c(rep(34.5, 10L), rep(32.4, 10L), rep(38.6, 10L)), decimalLongitude = c(rep(-81.0, 10L), rep(-86.5, 10L), rep(-76.5, 10L)),
  is_type_specimen = c(TRUE, rep(FALSE, 9L), TRUE, rep(FALSE, 19L)),
  concept_synonymy_status = c("Homotypic_Synonym", rep("", 9L), "Heterotypic_Synonym", rep("", 19L)),
  typified_basionym = c("Senecio tomentosus", rep("", 9L), "Senecio alabamensis", rep("", 19L)),
  nearest_type_niche_basionym = c(rep("", 10L), rep("Senecio alabamensis", 20L)),
  nearest_type_basionym_edaphic_z = c(rep(NA_real_, 10L), rep(0.8, 10L), rep(1.1, 10L)), stringsAsFactors = FALSE
)
lin_ex <- list(lineage = c(rep("Sensu_Stricto_Lithic", 10L), rep("Southern_Sand", 10L), rep("MidAtlantic_Sand", 10L)), ss_lineage = "Sensu_Stricto_Lithic", valid_lineages = c("MidAtlantic_Sand", "Sensu_Stricto_Lithic", "Southern_Sand"))
oof_ex <- list(global_oof_acc = 0.55, recall_by_lin = c(MidAtlantic_Sand = 0.50, Sensu_Stricto_Lithic = 0.60, Southern_Sand = 0.55))
pair_ex <- data.frame(lineage_a = c("Sensu_Stricto_Lithic", "Sensu_Stricto_Lithic", "MidAtlantic_Sand"), lineage_b = c("Southern_Sand", "MidAtlantic_Sand", "Southern_Sand"), d_edaph = c(0.40, NA_real_, NA_real_), min_interlineage_gap_km = c(50.0, 100.0, 150.0), stringsAsFactors = FALSE)
key_ex <- data.frame(trait_name = "aspect_ratio", min_group_n = 10L, has_non_overlapping_iqr = TRUE, non_overlapping_pairs = "MidAtlantic_Sand||Southern_Sand", stringsAsFactors = FALSE)
diag_ex <- adjudicate_lineage_ranks(df_ex, lin_ex, oof_ex, pair_ex, key_ex, "Packera dubia"); rownames(diag_ex) <- diag_ex$candidate_lineage

df_nc <- data.frame(catalogNumber = sprintf("NC_%02d", 1:30), species_standardized = "Packera aurea", determiner_tier = "Tier_1_Gold", is_type_specimen = FALSE, habitat_text_class = c(rep("Granitic_Flatrock", 10L), rep("Unclassified", 10L), rep("Coastal_Plain_Sand", 10L)), stringsAsFactors = FALSE)
diag_mfb <- adjudicate_lineage_ranks(df_nc[1:20, ], list(lineage = c(rep("Morphotype_K1", 10L), rep("Morphotype_K2", 10L)), ss_lineage = "Morphotype_K1", valid_lineages = c("Morphotype_K1", "Morphotype_K2")), list(global_oof_acc = 0.88, recall_by_lin = c(Morphotype_K1 = 0.90, Morphotype_K2 = 0.86)), data.frame(lineage_a = "Morphotype_K1", lineage_b = "Morphotype_K2", d_edaph = NA_real_, min_interlineage_gap_km = 0.0, stringsAsFactors = FALSE), data.frame(trait_name = "PC1", min_group_n = 10L, has_non_overlapping_iqr = TRUE, non_overlapping_pairs = "Morphotype_K1||Morphotype_K2", stringsAsFactors = FALSE), "Packera aurea")
diag_ch <- adjudicate_lineage_ranks(df_nc, list(lineage = c(rep("SS_Core", 10L), rep("Noise_Soil", 10L), rep("Corrob_Sand", 10L)), ss_lineage = "SS_Core", valid_lineages = c("SS_Core", "Noise_Soil", "Corrob_Sand")), list(global_oof_acc = 0.28, recall_by_lin = c(SS_Core = 0.30, Noise_Soil = 0.25, Corrob_Sand = 0.30)), data.frame(lineage_a = c("SS_Core", "SS_Core"), lineage_b = c("Noise_Soil", "Corrob_Sand"), d_edaph = c(0.30, 0.25), min_interlineage_gap_km = c(2.0, 5.0), stringsAsFactors = FALSE), data.frame(trait_name = "stolon_bridge_score", min_group_n = 10L, has_non_overlapping_iqr = TRUE, non_overlapping_pairs = "SS_Core||Noise_Soil", stringsAsFactors = FALSE), "Packera aurea")
rownames(diag_mfb) <- diag_mfb$candidate_lineage; rownames(diag_ch) <- diag_ch$candidate_lineage

# 4. Zero-IQR Schoener D ties, key n>=10 floor, heteroscedastic shrinkage s_inv, & contrast morph diagnosability
M_t <- cbind(c(rep(0, 12), 0.1, 0.2, rep(0, 10), 0.5, 0.8), c(rep(5.0, 14), seq(6.0, 8.2, length.out = 12)))
d2_tie <- .schoener_d_2d(M_t, c(rep("A", 14), rep("B", 12)), "A", "B")
d1_tie <- .schoener_d_2d(matrix(c(rep(0, 10), rep(1, 10)), ncol = 1), c(rep("A", 10), rep("B", 10)), "A", "B")
kt6 <- build_dichotomous_key_table(data.frame(is_calibrated_mm = TRUE, corymb_span_mm = c(rep(20, 5L), rep(NA_real_, 25L), rep(80, 5L), rep(NA_real_, 25L)), blade_width_mm = c(rep(10, 20L), rep(NA_real_, 10L), rep(45, 20L), rep(NA_real_, 10L))), c(rep("L1", 30L), rep("L2", 30L)))
set.seed(42L)
X_het <- rbind(matrix(rnorm(120L, 0, 0.25), 40L, 3L), matrix(rnorm(120L, 5, 2.50), 40L, 3L)); colnames(X_het) <- c("PC1", "PC2", "PC3")
mus_het <- rbind("Packera serpenticola" = colMeans(X_het[1:40, ]), "Packera paupercula" = colMeans(X_het[41:80, ]))
s_map <- compute_per_species_shrinkage_s_inv_map(X_het, list("Packera serpenticola" = 1:40, "Packera paupercula" = 41:80), rownames(mus_het), mus_het, cov(X_het))
n_c <- 100L; dms <- sprintf("DEME_%02d", rep(1:40, length.out = n_c)); ia <- which(as.integer(sub("DEME_", "", dms)) <= 20L); ib <- which(as.integer(sub("DEME_", "", dms)) > 20L)
df_sep <- data.frame(PC1 = ifelse(seq_len(n_c) %in% ia, -1.8, 1.8) + rnorm(n_c, 0, 0.8), PC2 = rnorm(n_c), log_blade_width_mm = ifelse(seq_len(n_c) %in% ia, 1.1, 1.5) + rnorm(n_c, 0, 0.12))
df_null <- data.frame(PC1 = rnorm(n_c), PC2 = rnorm(n_c), log_blade_width_mm = rnorm(n_c))
d_pass <- evaluate_step07_contrast_morph_diagnosability(df_sep, list(morph_coord_cols = c("PC1", "PC2"), morph_X = as.matrix(df_sep[, 1:2])), ia, ib, spatial_deme_vec = dms, n_perm = 199L, seed = 42L)
d_fail <- evaluate_step07_contrast_morph_diagnosability(df_null, list(morph_coord_cols = c("PC1", "PC2"), morph_X = as.matrix(df_null[, 1:2])), ia, ib, spatial_deme_vec = dms, n_perm = 199L, seed = 42L)

# 4b. Intraspecific gdi outgroup filter, state-gated projection, MST cardinal prefix dedup, & Locked Decision 2 Dual-Stream Organismal Gate
gdi_f_out <- filter_intraspecific_gdi_vec_r(data.frame(coalescent_gdi = c(0.85, 0.85, 0.42), nearest_tree_sister_taxon = c("Packera anonyma", "Packera anonyma", "Packera dubia_sub1"), stringsAsFactors = FALSE), c("L1", "L2", "L2"), "Packera dubia")
proj_st <- assign_state_gated_projected_lineages_r(data.frame(stateProvince = c("FL", "NC", "VA", "FL"), stringsAsFactors = FALSE), c("FL_Core", "NC_Core", NA_character_, NA_character_), c(NA, NA, "FL_Core", "FL_Core"))
if (!exists(".resolve_dynamic_disjunct_sector_label", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_mst_disjunction_utils.R")
mst_lbl_dedup <- .resolve_dynamic_disjunct_sector_label(43.0, -88.0, 35.0, -80.0, "Southeastern_Wisconsin_Till_Plains", "Piedmont")
if (!exists("evaluate_stream_b_biological_corroboration_r", mode = "function")) source("plantmatics/synthesis/discovery/step07_dual_stream_gate_utils.R")
df_gt_null <- data.frame(catalogNumber = sprintf("GTN_%02d", 1:30), species_standardized = "Packera aurea", decimalLatitude = c(seq(34.0, 35.5, length.out = 15L), seq(36.0, 37.5, length.out = 15L)), decimalLongitude = c(seq(-82.0, -80.5, length.out = 15L), seq(-78.0, -76.5, length.out = 15L)), habitat_text_class = c(rep("Granitic_Flatrock", 15L), rep("Coastal_Plain_Sand", 15L)), PC1 = rnorm(30L), PC2 = rnorm(30L), stringsAsFactors = FALSE)
gt_null <- evaluate_stream_b_biological_corroboration_r(df_gt_null, c(rep("Ecotype_1_Rock", 15L), rep("Ecotype_2_Sand", 15L)), min_n = 5L, seed = 42L)
df_gt_pheno <- df_gt_null; df_gt_pheno$hopkins_adjusted_doy <- c(rnorm(15L, 95.0, 3.0), rnorm(15L, 128.0, 3.0)); df_gt_pheno$is_active_anthesis <- TRUE
gt_pheno <- evaluate_stream_b_biological_corroboration_r(df_gt_pheno, c(rep("Ecotype_1_Rock", 15L), rep("Ecotype_2_Sand", 15L)), min_n = 5L, seed = 42L)
gt_m_null <- evaluate_cross_modal_stream_b_gate_r(df_gt_null, c(rep("Morphotype_K1", 15L), rep("Morphotype_K2", 15L)), origin_modality = "morph", min_n = 5L, seed = 42L)
gt_g_null <- evaluate_cross_modal_stream_b_gate_r(df_gt_null, c(rep("Geno_Cluster_1", 15L), rep("Geno_Cluster_2", 15L)), origin_modality = "geno", min_n = 5L, seed = 42L)
df_gt_eco_cor <- df_gt_null; df_gt_eco_cor$fine_soil_ph <- c(rnorm(15L, 4.6, 0.12), rnorm(15L, 7.6, 0.12)); df_gt_eco_cor$fine_bedrock_depth_cm <- c(rnorm(15L, 12.0, 2.0), rnorm(15L, 195.0, 4.0)); df_gt_eco_cor$is_edaphic_eligible_coord <- TRUE
gt_m_cor <- evaluate_cross_modal_stream_b_gate_r(df_gt_eco_cor, c(rep("Morphotype_K1", 15L), rep("Morphotype_K2", 15L)), origin_modality = "morph", min_n = 5L, seed = 42L)
pa_s6 <- evaluate_pair_allopatry_for_stage06_r(c(35.0, 35.02, 35.04, 34.98, 35.01), c(-82.5, -82.52, -82.48, -82.51, -82.49), c(35.0, 35.02, 35.04, 34.98, 35.01), c(-81.5, -81.52, -81.48, -81.51, -81.49), focal_taxon = "Packera testsp", tg_vouchers = rbind(data.frame(longitude = c(-82.5, -82.52, -82.48, -81.5, -81.52, -81.48), latitude = rep(35.0, 6L), species_standardized = "Packera testsp", stringsAsFactors = FALSE), data.frame(longitude = seq(-82.3, -81.7, length.out = 15L), latitude = seq(34.95, 35.05, length.out = 15L), species_standardized = "Packera aurea", stringsAsFactors = FALSE)))
# 4c. Rank-stratified Mondrian alpha=0.20 vs 0.10, small-N linear ANCOVA cap, & Regime B NA-safe lat_v/lon_v
cl_small_n <- test_regime_aware_non_clinal_step_r(c(rnorm(60L, -1.2, 0.5), rnorm(22L, 1.4, 0.5)), c(rep(0L, 60L), rep(1L, 22L)), c(seq(36.0, 44.0, length.out = 60L), seq(35.2, 36.2, length.out = 22L)), c(seq(-84.0, -76.0, length.out = 60L), seq(-82.5, -81.5, length.out = 22L)), elev = c(rnorm(60L, 350, 180), rnorm(22L, 650, 220)), deme_ids = paste0("DM_", c(rep(1:20, 3L), rep(21:26, length.out = 22L))), n_perm = 49L, seed = 42L)
cl_allo_na <- test_regime_aware_non_clinal_step_r(c(NA_real_, rnorm(20L, -2.0, 0.5), rnorm(20L, 2.0, 0.5)), c(0L, rep(0L, 20L), rep(1L, 20L)), c(NA_real_, seq(34.0, 35.0, length.out = 20L), seq(34.0, 35.0, length.out = 20L)), c(NA_real_, seq(-82.0, -81.0, length.out = 20L), seq(-94.0, -93.0, length.out = 20L)), deme_ids = paste0("DA_", seq_len(41L)), is_allopatric_barrier = TRUE, n_perm = 49L, seed = 42L)
cg_rank <- extract_lineage_conformal_gate_metrics_r("VarB", "SS", list(recall_by_lin = c(SS = 0.78, VarB = 0.76), conformal_singleton_by_lin = c(SS = 0.52, VarB = 0.52), conformal_singleton_by_lin_a20 = c(SS = 0.70, VarB = 0.68)), data.frame(lineage_a = "SS", lineage_b = "VarB", zj_tol_sep_50 = 0.05, zj_multivar_tol_sep = -0.25, zj_tol_sep_85 = -0.45, morph_deme_perm_p = 0.005, non_clinal_step_p = 0.005, partial_lineage_eta2 = 0.30, non_clinal_pass = TRUE, stringsAsFactors = FALSE), TRUE)
rank_cal_ok <- isTRUE(cg_rank$pass_var) && !isTRUE(cg_rank$pass_sp) && isTRUE(cl_small_n$non_clinal_pass) && isTRUE(cl_allo_na$non_clinal_pass) && identical(cl_allo_na$cline_regime, "Allopatric_Within_Slope_Extrapolation") && all(c("conformal_singleton_sep_rate_a20", "zj_tol_sep_50") %in% names(oof_w$pair_df))

# 5. stream_b_ecotype_regime + Morphotype_K* coalescing, Stage 4 persistence gate + Stage 5 badge, post-join Stream A, & Cytogeography Gigas screen
df_sb <- data.frame(
  catalogNumber = sprintf("SB_%02d", 1:20), species_standardized = "Packera dubia",
  ecotype_regime = rep("Packera dubia", 20L),
  stream_b_ecotype_regime = c(rep("Ecotype_1_Felsic_Outcrop", 10L), rep("Ecotype_2_Alluvial_Sand", 10L)),
  sensu_stricto_ecotype_regime = rep("Ecotype_1_Felsic_Outcrop", 20L),
  gmm_cluster = c(rep(1L, 10L), rep(2L, 10L)), two_delta_bic = rep(18.0, 20L),
  PC1 = c(rnorm(10L, -2.0, 0.3), rnorm(10L, 2.0, 0.3)), PC2 = rnorm(20L, 0, 0.3),
  fine_soil_ph = c(rnorm(10L, 4.9, 0.15), rnorm(10L, 7.2, 0.15)),
  fine_bedrock_depth_cm = c(rnorm(10L, 18.0, 2.5), rnorm(10L, 185.0, 5.0)),
  decimalLatitude = c(seq(34.0, 34.9, length.out = 10L), seq(35.5, 36.4, length.out = 10L)),
  decimalLongitude = c(seq(-82.0, -81.1, length.out = 10L), seq(-80.0, -79.1, length.out = 10L)),
  stringsAsFactors = FALSE
)
lin_sb <- assign_stage06_candidate_lineages(df_sb, min_n = 5L)
df_mk_only <- df_sb; df_mk_only$stream_b_ecotype_regime <- rep("Packera dubia", 20L)
lin_mk <- assign_stage06_candidate_lineages(df_mk_only, min_n = 5L)
sp_tmp <- file.path(dirname(out_json), "sp_gate_tmp")
for (sub_d in c("03_intraspecific_clean", "04_spatial_thin_field_audit", "05_monographer_gold_audit")) {
  dir.create(file.path(sp_tmp, sub_d, "data", "tables"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sp_tmp, sub_d, "outputs", "reports"), recursive = TRUE, showWarnings = FALSE)
}
utils::write.csv(data.frame(catalogNumber = sprintf("S4_%02d", 1:35), stringsAsFactors = FALSE), file.path(sp_tmp, "04_spatial_thin_field_audit/data/tables/triage_queue.csv"), row.names = FALSE)
utils::write.csv(data.frame(K = 1L, optimal_K = 1L, optimal_K_merged = 1L, Two_Delta_BIC = 0.0), file.path(sp_tmp, "04_spatial_thin_field_audit/outputs/reports/gmm_bayes_factors_summary.csv"), row.names = FALSE)
utils::write.csv(data.frame(catalogNumber = sprintf("S5_%02d", 1:12), stringsAsFactors = FALSE), file.path(sp_tmp, "05_monographer_gold_audit/data/tables/triage_queue.csv"), row.names = FALSE)
utils::write.csv(data.frame(K = 2L, optimal_K = 2L, optimal_K_merged = 2L, Two_Delta_BIC = 14.0), file.path(sp_tmp, "05_monographer_gold_audit/outputs/reports/gmm_bayes_factors_summary.csv"), row.names = FALSE)
diag_g4 <- apply_stage4_persistence_and_stage5_badge_r(
  data.frame(candidate_lineage = c("Alluvial_Sand", "Geno_Cluster_2"), recommended_rank = c("Formal_Subspecies_or_Variety", "Formal_Subspecies_or_Variety"), median_coalescent_gdi = c(NA_real_, 0.78), stringsAsFactors = FALSE),
  df_sb, file.path(sp_tmp, "03_intraspecific_clean"), lin_vec = lin_sb$lineage
)
# Regression: uncorroborated Eco Stream B must clear stream_b_ecotype_regime too (collapsing to G=2 with disjunct, never leaking G=3 or ungeoreferenced Morphotype_K*)
set.seed(909L)
df_dub_reg <- data.frame(
  catalogNumber = sprintf("DR_%02d", 1:57), species_standardized = "Packera dubia",
  decimalLatitude = c(seq(33.5, 34.8, length.out = 15L), seq(36.5, 38.5, length.out = 15L), seq(31.5, 33.5, length.out = 15L), rep(NA_real_, 12L)),
  decimalLongitude = c(seq(-83.0, -81.0, length.out = 15L), seq(-77.0, -75.5, length.out = 15L), seq(-95.0, -93.0, length.out = 15L), rep(NA_real_, 12L)),
  ecotype_regime = c(rep("Ecotype_1_Felsic_Lithic_Upland", 15L), rep("Ecotype_2_Unconsolidated_MidAtlantic_Coastal_Sand", 30L), rep(NA_character_, 12L)),
  stream_b_ecotype_regime = c(rep("Ecotype_1_Felsic_Lithic_Upland", 15L), rep("Ecotype_2_Unconsolidated_MidAtlantic_Coastal_Sand", 30L), rep(NA_character_, 12L)),
  sensu_stricto_ecotype_regime = rep("Ecotype_1_Felsic_Lithic_Upland", 57L),
  biogeographic_sector = c(rep("Continuous_Range", 30L), rep("Western_South_Central_Plains_Disjunct", 15L), rep("Continuous_Range", 12L)),
  gmm_cluster = c(rep(1L, 19L), rep(2L, 19L), rep(3L, 19L)),
  PC1 = rnorm(57L, 0, 1), PC2 = rnorm(57L, 0, 1), stringsAsFactors = FALSE
)
lin_dr0 <- assign_stage06_candidate_lineages(df_dub_reg, min_n = 5L)
gate_dr <- apply_stage06_dual_stream_lineage_gate_r(df_dub_reg, lin_dr0, min_n = 5L, seed = 42L)
dub_collapse_ok <- identical(gate_dr$gate_res$gate_status, "Facultative_Edaphic_Breadth_or_Plasticity") &&
  identical(as.integer(gate_dr$lin_res$n_lineages), 2L) &&
  setequal(as.character(gate_dr$lin_res$valid_lineages), c("Sensu_Stricto_Primary_Range_Core", "Western_South_Central_Plains_Disjunct"))
if (!exists("reconcile_post_join_stream_a_r", mode = "function")) source("plantmatics/synthesis/triage/step07_stream_a_reconcile_utils.R")
sa_out <- reconcile_post_join_stream_a_r(df_sb, B = 19L, min_n = 5L, seed = 42L, force = TRUE)
if (!exists("run_stage06_cytogeography_gigas_screen_r", mode = "function")) source("plantmatics/synthesis/genomic_cyto/step07_cytogeography_gigas_utils.R")
db_cg <- file.path(dirname(out_json), "cg_test.sqlite")
con_cg <- DBI::dbConnect(RSQLite::SQLite(), db_cg, synchronous = NULL)
DBI::dbExecute(con_cg, "CREATE TABLE cytological_records (species_standardized TEXT, ploidy_level INTEGER, decimalLatitude REAL, decimalLongitude REAL);")
DBI::dbWriteTable(con_cg, "cytological_records", data.frame(species_standardized = "Packera dubia", ploidy_level = c(2L, 4L), decimalLatitude = c(34.2, 35.8), decimalLongitude = c(-81.8, -79.7)), append = TRUE)
DBI::dbDisconnect(con_cg)
df_cg <- df_sb; df_cg$is_calibrated_mm <- TRUE; df_cg$involucre_height_mm <- c(rnorm(10L, 6.0, 0.2), rnorm(10L, 9.5, 0.2)); df_cg$area_mm2 <- c(rnorm(10L, 120, 10), rnorm(10L, 340, 15)); df_cg$inferred_cytotype <- c(rep("2x", 10L), rep("4x", 10L))
cg_out <- run_stage06_cytogeography_gigas_screen_r(df_cg, "Packera dubia", db_path = db_cg, out_reports = sp_tmp, max_km = 50.0, min_group_n = 5L)
new_s6_ok <- (length(lin_sb$valid_lineages) >= 2L) && any(grepl("Morphotype_K2", lin_mk$valid_lineages)) &&
  identical(diag_g4$recommended_rank[1L], "Clinal_or_Sampling_Density_Artifact") &&
  identical(diag_g4$recommended_rank[2L], "Formal_Subspecies_or_Variety") &&
  identical(diag_g4$stage5_gold_concordance_badge[1L], "Concordant_Gold_Multimodal") &&
  isTRUE(dub_collapse_ok) &&
  is.finite(sa_out$stream_ab_ari[1L]) && sa_out$stream_ab_ari[1L] >= 0.95 &&
  any(nzchar(cg_out$cytogeo_deme_id)) && file.exists(file.path(sp_tmp, "cytogeography_gigas_priority_targets.csv"))

jsonlite::write_json(list(
  ss_lineage = lin_ss$ss_lineage, dd_valid = as.character(lin_dd$valid_lineages),
  sep_axes = sep_w$axes, sep_source = sep_w$source,
  png_exists = file.exists(out_png), png_size = if (file.exists(out_png)) as.integer(file.info(out_png)$size) else 0L,
  single_png_exists = file.exists(out_single_png), single_png_size = if (file.exists(out_single_png)) as.integer(file.info(out_single_png)$size) else 0L,
  serp_eco_axes = serp_eco_ax, lbl_clean = lbl_clean,
  ex_south_bas = as.character(diag_ex["Southern_Sand", "available_basionym"]), ex_mid_bas = as.character(diag_ex["MidAtlantic_Sand", "available_basionym"]),
  ex_mid_iqr = isTRUE(diag_ex["MidAtlantic_Sand", "has_non_overlapping_key_trait"]), ex_mid_rank = as.character(diag_ex["MidAtlantic_Sand", "recommended_rank"]),
  ex_south_rank = as.character(diag_ex["Southern_Sand", "recommended_rank"]), nc_mfb_rank = as.character(diag_mfb["Morphotype_K2", "recommended_rank"]),
  nc_noise_rank = as.character(diag_ch["Noise_Soil", "recommended_rank"]), nc_corrob_rank = as.character(diag_ch["Corrob_Sand", "recommended_rank"]),
  d2_tie = as.numeric(d2_tie), d1_tie = as.numeric(d1_tie),
  kt6_corymb = isTRUE(kt6$has_non_overlapping_iqr[kt6$trait_name == "corymb_span_mm"]), kt6_blade = isTRUE(kt6$has_non_overlapping_iqr[kt6$trait_name == "blade_width_mm"]),
  het_ratio_ok = mean(diag(s_map[["Packera serpenticola"]])) > 2.0 * mean(diag(s_map[["Packera paupercula"]])),
  d_pass_ok = isTRUE(d_pass$pass) && d_pass$cv_auc >= 0.85 && d_pass$perm_p < 0.01 && !isTRUE(d_fail$pass),
  g3_out_cv_na = isTRUE(g3_out_cv_na),
  gdi_outgroup_masked = is.na(gdi_f_out[1L]) && is.na(gdi_f_out[2L]) && abs(gdi_f_out[3L] - 0.42) < 1e-6,
  proj_state_gated = identical(proj_st, c("FL_Core", "NC_Core", "Unassigned", "Projected_FL_Core")),
  mst_lbl_dedup = mst_lbl_dedup,
  gt_null_ok = !isTRUE(gt_null$passes_organismal_gate) && identical(gt_null$gate_status, "Facultative_Edaphic_Breadth_or_Plasticity") && is.finite(gt_null$substrate_label_corroboration_p) && gt_null$substrate_label_corroboration_p < 0.01,
  gt_pheno_ok = isTRUE(gt_pheno$passes_organismal_gate) && identical(gt_pheno$gate_status, "Corroborated_Organismal_Lineage") && grepl("Phenology", gt_pheno$corroborating_barriers),
  gt_sym3_ok = !isTRUE(gt_m_null$passes_organismal_gate) && identical(gt_m_null$gate_status, "Polymorphic_or_Plastic_Morphotype") && !isTRUE(gt_g_null$passes_organismal_gate) && identical(gt_g_null$gate_status, "Neutral_Population_Structure_Pending_Phenotype") && isTRUE(gt_m_cor$passes_organismal_gate) && grepl("Ecology", gt_m_cor$corroborating_barriers) && isTRUE(pa_s6$is_ver) && identical(pa_s6$bt, "Verified_Biological_Allopatry") && pa_s6$tg_n >= 3L,
  rank_cal_ok = isTRUE(rank_cal_ok),
  new_s6_ok = isTRUE(new_s6_ok)
), out_json, auto_unbox = TRUE)
"""


class TestStep07Stage6DynamicDiagnosability(unittest.TestCase):
    """Verify dynamic Stage 6 diagnosability axes, 4-panel PNG rendering, shrinkage/key floors, and dedup."""

    def test_curated_locus_classicus_registry_entry(self) -> None:
        from plantmatics.harvest.authority.step01_concept_authority_utils import _load_curated_locus_classicus
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            (ws / "data" / "taxonomy").mkdir(parents=True, exist_ok=True)
            (ws / "data" / "taxonomy" / "curated_locus_classicus.csv").write_text(
                "species_standardized,locus_classicus_text\nPackera dubia,Flat Rock SC\n",
                encoding="utf-8",
            )
            loaded = _load_curated_locus_classicus(ws)
            self.assertEqual(loaded.get("Packera dubia"), "Flat Rock SC")
        self.assertIsInstance(CURATED_LOCUS_CLASSICUS_BY_TAXON, dict)

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_dynamic_axes_dedup_shrinkage_key_floor_ties_and_4panel_png(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            r_p, out_j, out_p, out_sp = tmp / "p4_probe.R", tmp / "p4_out.json", tmp / "fig_s6_crawfordii.png", tmp / "fig_s6_serpenticola.png"
            r_p.write_text(_R_STAGE6_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j), str(out_p), str(out_sp)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=not figures_enabled())
            self.assertEqual(proc.returncode, 0, f"Stage 6 R probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_j.read_text(encoding="utf-8"))
            self.assertEqual((res["ss_lineage"], res["sep_source"]), ("Sensu_Stricto_Primary_Range_Core", "ecological_significant"))
            self.assertEqual(set(res["sep_axes"]), {"wetland_seepage_index", "bio11_temp_coldest_qtr"})
            self.assertTrue("fine_soil_sand" not in res["sep_axes"] and "lithic_outcrop_index" not in res["sep_axes"])
            dd_set = set(res["dd_valid"])
            self.assertTrue({"Sensu_Stricto_Felsic_Lithic_Upland", "Alluvial_Sandy_Matrix", "Subhumid_Prairie_Plains", "Disjunct_NW_Sector"}.issubset(dd_set))
            self.assertNotIn("Disjunct_SW_Sector", dd_set)
            if figures_enabled():
                self.assertTrue(res["png_exists"] and int(res["png_size"]) > 20000 and out_p.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
                self.assertTrue(res["single_png_exists"] and int(res["single_png_size"]) > 20000 and out_sp.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertEqual(res["serp_eco_axes"], ["soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index"])
            self.assertNotIn("Coastal_Plain_Sand_Matrix", res["lbl_clean"])
            self.assertEqual((res["ex_south_bas"], res["ex_mid_bas"], bool(res["ex_mid_iqr"]), res["ex_mid_rank"], res["ex_south_rank"]),
                             ("Senecio alabamensis", "None_Matched (Untypified_Lineage)", False, "Continuous_Intraspecific_Variant", "Ecotype_Pending_Genomics"))
            self.assertEqual((res["nc_mfb_rank"], res["nc_noise_rank"], res["nc_corrob_rank"]),
                             ("Continuous_Intraspecific_Variant", "Continuous_Intraspecific_Variant", "Continuous_Intraspecific_Variant"))
            self.assertTrue(bool(res["gt_null_ok"]) and bool(res["gt_pheno_ok"]) and bool(res["gt_sym3_ok"]) and bool(res["rank_cal_ok"]) and bool(res["new_s6_ok"]))
            self.assertTrue(np.isfinite(res["d2_tie"]) and 0.0 <= float(res["d2_tie"]) <= 1.0 and np.isfinite(res["d1_tie"]) and 0.0 <= float(res["d1_tie"]) <= 1.0)
            self.assertTrue(not bool(res["kt6_corymb"]) and bool(res["kt6_blade"]) and bool(res["het_ratio_ok"]) and bool(res["d_pass_ok"]) and bool(res["g3_out_cv_na"]))
            self.assertTrue(bool(res["gdi_outgroup_masked"]) and bool(res["proj_state_gated"]) and res["mst_lbl_dedup"] == "Southeastern_Wisconsin_Till_Plains_Disjunct")


if __name__ == "__main__":
    unittest.main()
