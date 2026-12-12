#!/usr/bin/env python3
"""Unified Warm-R contract suite for Step 07 four-tier genomic propagation, deme hulls, Tier-0 calibration, and GDI governance."""

from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any, Dict

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from tests._fixtures._r_session import run_warm_r_cmd

SKIP_R_COND = (
    os.environ.get("PLANTMATICS_FAST_AUDIT") == "1"
    or os.environ.get("PLANTMATICS_FAST_AUDIT") == "1"
    or shutil.which("Rscript") is None
)

_WARM_R_CODE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]; work_dir <- args[2L]
suppressPackageStartupMessages({ library(jsonlite) })
if (!exists("run_step07_genomic_propagation", mode = "function")) source("plantmatics/synthesis/genomic_cyto/step07_genomic_propagation.R")

# Shared 12-row background anchor template for conflict-only deme/cluster scenarios
bg <- data.frame(
  catalogNumber = c(sprintf("BG_DUB_%02d", 1:6), sprintf("BG_AUR_%02d", 1:6)), plant_individual_id = 0L,
  species_standardized = c(rep("Packera dubia", 6L), rep("Packera aurea", 6L)), determiner_tier = "Tier_1_Gold",
  morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L,
  decimalLatitude = c(seq(35.00, 35.05, length.out = 6L), seq(34.50, 34.55, length.out = 6L)),
  decimalLongitude = c(rep(-83.50, 6L), rep(-84.00, 6L)), coordinateUncertaintyInMeters = 200,
  is_azonal_lithology = 0L, fine_soil_ph = c(rep(6.5, 6L), rep(5.2, 6L)), type_edaphic_z_score = 0.3,
  hopkins_adjusted_doy = c(rep(120, 6L), rep(150, 6L)), is_active_anthesis = TRUE,
  PC1 = c(1.4, 1.6, 1.3, 1.7, 1.5, 1.5, -1.4, -1.6, -1.3, -1.7, -1.5, -1.5),
  PC2 = c(-0.3, 0.3, -0.2, 0.2, -0.1, 0.1, -0.3, 0.3, -0.2, 0.2, -0.1, 0.1),
  cda_predicted_taxon = c(rep("Packera dubia", 6L), rep("Packera aurea", 6L)), cda_posterior_prob = 0.92,
  edaphic_best_fit_taxon = c(rep("Packera dubia", 6L), rep("Packera aurea", 6L)), rf_predicted_prob = 0.90,
  geno_linkage_tier = c("G1_Direct_Voucher", "G1_Direct_Voucher", rep(NA_character_, 4L), "G1_Direct_Voucher", "G1_Direct_Voucher", rep(NA_character_, 4L)),
  geno_quality_pass = c(TRUE, TRUE, rep(NA, 4L), TRUE, TRUE, rep(NA, 4L)), is_geno_admixed = FALSE,
  geno_predicted_taxon = c("Packera dubia", "Packera dubia", rep(NA_character_, 4L), "Packera aurea", "Packera aurea", rep(NA_character_, 4L)),
  geno_posterior_prob = c(0.95, 0.94, rep(NA_real_, 4L), 0.95, 0.94, rep(NA_real_, 4L)), geno_margin = 0.85,
  voucher_ploidy_level = NA_integer_, is_multi_cytotype_taxon = 0L, gmm_cluster = 1L, coancestry_cluster = "", coalescent_gdi = NA_real_, stringsAsFactors = FALSE
)

# 1. Conflict-only deme scenarios (S1 ploidy soft discount, S2 allopatric 4x vs mixed conflict, S3 uncertainty/buffer soft decay vs vetoes, S4 Bronze misid vs G1/Gold micro-sympatry, S5 G1_Exsiccatae chaining)
s1_ex <- bg[1:5, ]; s1_ex$catalogNumber <- c("S1_ANC_NA", "S1_REC_NA", "S1_ANC_2X", "S1_REC_NA_2", "S1_REC_4X")
s1_ex$determiner_tier <- c("Tier_1_Gold", "Tier_3_Bronze", "Tier_1_Gold", "Tier_3_Bronze", "Tier_3_Bronze")
s1_ex$decimalLatitude <- c(35.400, 35.403, 35.800, 35.803, 36.202); s1_ex$decimalLongitude <- -82.800
s1_ex$PC1 <- c(1.5, 1.52, 1.5, 1.52, 1.52); s1_ex$PC2 <- c(0.0, 0.02, 0.0, 0.02, 0.02)
s1_ex$geno_linkage_tier <- c("G1_Direct_Voucher", NA, "G1_Direct_Voucher", NA, NA); s1_ex$geno_quality_pass <- c(TRUE, NA, TRUE, NA, NA)
s1_ex$geno_predicted_taxon <- c("Packera dubia", NA, "Packera dubia", NA, NA); s1_ex$geno_posterior_prob <- c(0.94, NA, 0.94, NA, NA)
s1_ex$voucher_ploidy_level <- c(NA_integer_, NA_integer_, 2L, NA_integer_, 4L); s1_ex$is_multi_cytotype_taxon <- 1L
s1_ac <- s1_ex[3L, ]; s1_ac$catalogNumber <- "S1_ANC_C"; s1_ac$decimalLatitude <- 36.200
res_s1 <- propagate_conditional_deme_priors(rbind(bg, s1_ex, s1_ac)); sc_s1 <- compute_probabilistic_consensus_scores(res_s1)
s1_ratio <- function(r, a) sc_s1$w_geno_kappa[sc_s1$catalogNumber == r] / sc_s1$w_geno_kappa[sc_s1$catalogNumber == a]

s2_ex <- bg[1:11, ]
s2_ex$catalogNumber <- c("S2_LOC_ANC1", "S2_LOC_ANC2", "S2_LOC_REC_2X", "S2_LOC_REC_NA", "S2_DISTANT_4X", "S2_CLMIX_2X", "S2_CLMIX_4X", "S2_CLMIX_REC", "S2_DM_ANC", "S2_DM_4X", "S2_DM_REC")
s2_ex$determiner_tier <- c("Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze", "Tier_3_Bronze", "Tier_1_Gold", "Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze", "Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze")
s2_ex$decimalLatitude <- c(35.500, 35.505, 35.502, 35.503, 40.000, 36.200, 36.350, 36.500, 36.800, 36.804, 36.802)
s2_ex$decimalLongitude <- c(rep(-83.000, 5L), rep(-82.000, 3L), rep(-81.000, 3L)); s2_ex$PC1 <- 1.5; s2_ex$PC2 <- 0.0
s2_ex$geno_linkage_tier <- c("G1_Direct_Voucher", "G1_Direct_Voucher", NA, NA, NA, "G1_Direct_Voucher", "G1_Direct_Voucher", NA, "G1_Direct_Voucher", NA, NA)
s2_ex$geno_quality_pass <- ifelse(is.na(s2_ex$geno_linkage_tier), NA, TRUE); s2_ex$geno_predicted_taxon <- ifelse(is.na(s2_ex$geno_linkage_tier), NA_character_, "Packera dubia")
s2_ex$geno_posterior_prob <- ifelse(is.na(s2_ex$geno_linkage_tier), NA_real_, 0.94); s2_ex$voucher_ploidy_level <- c(2L, 2L, 2L, NA, 4L, 2L, 4L, NA, 2L, 4L, NA)
s2_ex$is_multi_cytotype_taxon <- 1L; s2_ex$gmm_cluster <- c(2L, 2L, 2L, 2L, 2L, 4L, 4L, 4L, 5L, 5L, 5L)
s2_ex$coancestry_cluster <- c("CL_LOC", "CL_LOC", "", "", "CL_FAR", "CL_MIX", "CL_MIX", "CL_MIX", "CL_DM", "", "")
s2_ex$coalescent_gdi <- c(0.82, 0.82, NA, NA, NA, 0.80, 0.80, NA, 0.80, NA, NA)
res_s2 <- run_step07_genomic_propagation(rbind(bg, s2_ex))

s3_ex <- bg[1:8, ]
s3_ex$catalogNumber <- c("S3_ANC", "S3_UNC_1600", "S3_UNC_NA_FAR", "S3_UNC_2500", "S3_BUF_EDZ", "S3_BUF_DOY", "S3_VETO_AZONAL", "S3_VETO_DOY50")
s3_ex$determiner_tier <- c("Tier_1_Gold", rep("Tier_3_Bronze", 7L))
s3_ex$decimalLatitude <- c(35.2000, 35.2072, 35.2144, 35.2045, 35.1955, 35.2000, 35.2045, 35.1960)
s3_ex$decimalLongitude <- c(-83.000, -83.000, -83.000, -83.000, -83.000, -83.0055, -83.004, -83.004)
s3_ex$coordinateUncertaintyInMeters <- c(200, 1600, NA_real_, 2500, 200, 200, 200, 200)
s3_ex$is_azonal_lithology <- c(0L, 0L, 0L, 0L, 0L, 0L, 1L, 0L); s3_ex$fine_soil_ph <- c(6.5, 6.5, 6.5, 6.5, 5.5, 6.5, 6.5, 6.5)
s3_ex$type_edaphic_z_score <- c(0.3, 0.3, 0.3, 0.3, 2.15, 0.3, 0.3, 0.3); s3_ex$hopkins_adjusted_doy <- c(120, 120, 120, 120, 120, 143, 120, 170)
s3_ex$PC1 <- 1.5; s3_ex$PC2 <- 0.0; s3_ex$geno_linkage_tier <- c("G1_Direct_Voucher", rep(NA, 7L)); s3_ex$geno_quality_pass <- c(TRUE, rep(NA, 7L))
s3_ex$geno_predicted_taxon <- c("Packera dubia", rep(NA, 7L)); s3_ex$geno_posterior_prob <- c(0.95, rep(NA, 7L))
res_s3 <- propagate_conditional_deme_priors(rbind(bg, s3_ex))

s4_ex <- rbind(bg[1:9, ], bg[1L, ])
s4_ex$catalogNumber <- c("S4_ANC_A", "S4_MISID_BRZ", "S4_MISID_SLV", "S4_REC_A", "S4_ANC_B", "S4_VER_G1_AUR", "S4_REC_B", "S4_ANC_C", "S4_VER_GLD_AUR", "S4_REC_C")
s4_ex$species_standardized <- c("Packera dubia", "Packera aurea", "Packera aurea", "Packera dubia", "Packera dubia", "Packera aurea", "Packera dubia", "Packera dubia", "Packera aurea", "Packera dubia")
s4_ex$determiner_tier <- c("Tier_1_Gold", "Tier_3_Bronze", "Tier_2_Silver", "Tier_3_Bronze", "Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze", "Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze")
s4_ex$decimalLatitude <- c(35.300, 35.3027, 35.2973, 35.301, 36.100, 36.1027, 36.101, 36.900, 36.9027, 36.901)
s4_ex$decimalLongitude <- c(-83.200, -83.200, -83.200, -83.201, -82.500, -82.500, -82.501, -81.800, -81.800, -81.801)
s4_ex$PC1 <- c(1.5, -1.5, -1.5, 0.55, 1.5, -1.5, 0.55, 1.5, -1.5, 0.55); s4_ex$PC2 <- 0.0
s4_ex$geno_linkage_tier <- c("G1_Direct_Voucher", NA, NA, NA, "G1_Direct_Voucher", "G1_Direct_Voucher", NA, "G1_Direct_Voucher", NA, NA)
s4_ex$geno_quality_pass <- ifelse(is.na(s4_ex$geno_linkage_tier), NA, TRUE)
s4_ex$geno_predicted_taxon <- c("Packera dubia", NA, NA, NA, "Packera dubia", "Packera aurea", NA, "Packera dubia", NA, NA)
s4_ex$geno_posterior_prob <- ifelse(is.na(s4_ex$geno_linkage_tier), NA_real_, 0.95)
res_s4 <- propagate_conditional_deme_priors(rbind(bg, s4_ex))

s5_ex <- bg[1:3, ]; s5_ex$catalogNumber <- c("S5_EXS_DONOR", "S5_REC_EXS", "S5_REC_FAR")
s5_ex$determiner_tier <- c("Tier_1_Gold", "Tier_3_Bronze", "Tier_3_Bronze")
s5_ex$decimalLatitude <- c(37.400, 37.405, 37.550); s5_ex$decimalLongitude <- -81.200; s5_ex$PC1 <- c(1.50, 1.52, 1.52); s5_ex$PC2 <- c(0.00, 0.02, 0.02)
s5_ex$geno_linkage_tier <- c("G1_Exsiccatae_Isoduplicate", NA, NA); s5_ex$geno_quality_pass <- c(TRUE, NA, NA)
s5_ex$geno_predicted_taxon <- c("Packera dubia", NA, NA); s5_ex$geno_posterior_prob <- c(0.94, NA, NA)
res_s5 <- propagate_conditional_deme_priors(rbind(bg, s5_ex))

# 2. Four-tier contract (a-e): Tier 1 exsiccatae + vetoes, Tier 2 Buck Creek + non-override, Tier_0 eviction/abstention, Tier 4 gdi (0.09/0.84), Zero-genomics invariance
n_bg <- 36L
df_exs <- data.frame(
  catalogNumber = c(sprintf("BG_%02d", 1:n_bg), "EXS_DONOR", "EXS_DUP_OK", "EXS_MIXED_VETO", "EXS_TYPE_VETO", "EXS_EXP_DONOR", "EXS_EXP_MULTI_MO", "ANC_AUR_1", "ANC_AUR_2"),
  plant_individual_id = 0L, species_standardized = c(rep(c("Packera dubia", "Packera anonyma"), each = 18L), rep("Packera dubia", 4L), rep("Packera aurea", 4L)),
  determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L,
  n_plant_individuals = c(rep(1L, n_bg + 5L), 2L, 1L, 1L), morphometric_outlier_flag = c(rep(FALSE, n_bg + 5L), TRUE, FALSE, FALSE),
  type_status = c(rep("none", n_bg + 3L), "ISOTYPE", rep("none", 4L)), is_type_specimen = c(rep(FALSE, n_bg + 3L), TRUE, rep(FALSE, 4L)),
  recordedBy = c(sprintf("Coll_%02d", 1:n_bg), "J. R. Radford", "Radford, John R.", "J. R. Radford", "J. R. Radford", "E. Weakley", "E. Weakley", "A. Ray", "B. Ray"),
  recordNumber = c(sprintf("%d", 1000L + seq_len(n_bg)), "4421", " 4421 ", "4421", "4421", "901", "901", "801", "802"),
  eventDate = c(rep("1990-05-01", n_bg), "1968-05-14", "1968-05-14T12:00:00Z", "1968-05-14", "1968-05-14", rep("1995-06-01", 4L)),
  exsiccatae_key = c(rep(NA_character_, n_bg + 4L), "explicit_ex_99", "explicit_ex_99", NA_character_, NA_character_),
  PC1 = c(seq(-1.5, 1.5, length.out = n_bg), 0.10, 0.14, 0.10, 0.12, 0.20, 0.22, -0.50, -0.45),
  PC2 = c(rep(c(-0.8, 0.8), 18L), 0.10, 0.12, 12.00, 0.11, 0.15, 0.16, -0.20, -0.25),
  cda_predicted_taxon = c(rep(c("Packera dubia", "Packera anonyma"), each = 18L), rep("Packera dubia", 4L), rep("Packera aurea", 4L)), cda_posterior_prob = 0.88,
  edaphic_best_fit_taxon = c(rep(c("Packera dubia", "Packera anonyma"), each = 18L), rep("Packera dubia", 4L), rep("Packera aurea", 4L)), rf_predicted_prob = 0.85,
  delta_doy_resid = 1.0, is_active_anthesis = TRUE,
  geno_linkage_tier = c("G1_Direct_Voucher", "G1_Direct_Voucher", rep(NA, n_bg - 2L), "G1_Direct_Voucher", NA, NA, NA, "G1_Direct_Voucher", NA, "G1_Direct_Voucher", "G1_Direct_Voucher"),
  geno_quality_pass = c(TRUE, TRUE, rep(NA, n_bg - 2L), TRUE, NA, NA, NA, TRUE, NA, TRUE, TRUE), is_geno_admixed = FALSE,
  geno_predicted_taxon = c("Packera dubia", "Packera anonyma", rep(NA, n_bg - 2L), "Packera serpenticola", NA, NA, NA, "Packera aurea", NA, "Packera aurea", "Packera aurea"),
  geno_posterior_prob = c(0.95, 0.94, rep(NA, n_bg - 2L), 0.96, NA, NA, NA, 0.95, NA, 0.95, 0.95), geno_margin = 0.85, stringsAsFactors = FALSE
)
res_a <- propagate_exsiccatae_isoduplicates(df_exs); sc_a <- compute_probabilistic_consensus_scores(res_a)
ia_d <- which(res_a$catalogNumber == "EXS_DUP_OK")
t1_ok <- identical(res_a$genomic_propagation_tier[ia_d], "G1_Exsiccatae_Isoduplicate") && identical(res_a$geno_predicted_taxon[ia_d], "Packera serpenticola") &&
  all(is.na(res_a$genomic_propagation_tier[res_a$catalogNumber %in% c("EXS_MIXED_VETO", "EXS_TYPE_VETO", "EXS_EXP_MULTI_MO")])) &&
  abs((sc_a$w_geno_kappa[ia_d] / sc_a$w_geno_kappa[sc_a$catalogNumber == "EXS_DONOR"]) - 0.95) < 1e-3

df_deme <- data.frame(
  catalogNumber = c(sprintf("SERP_BG_%02d", 1:6), sprintf("AUR_BG_%02d", 1:6), "SERP_SITE1_ANC", "DEME_MATCH_OK", "DEME_VETO_EDAPH", "DEME_VETO_PHENO", "DEME_VETO_UNC", "SYMP_SERP_ANC", "SYMP_AUR_ANC", "DEME_VETO_SYMP"),
  plant_individual_id = 0L, species_standardized = c(rep("Packera serpenticola", 6L), rep("Packera aurea", 6L), "Packera serpenticola", "Packera aurea", rep("Packera serpenticola", 4L), "Packera aurea", "Packera serpenticola"),
  determiner_tier = c(rep("Tier_1_Gold", 13L), rep("Tier_3_Bronze", 4L), "Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze"), morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L,
  decimalLatitude = c(seq(35.60, 35.65, length.out = 6L), seq(35.80, 35.85, length.out = 6L), 35.100, 35.108, 35.108, 35.108, 35.108, 35.300, 35.301, 35.302),
  decimalLongitude = c(rep(-83.20, 6L), rep(-82.50, 6L), -83.800, -83.808, -83.808, -83.808, -83.808, -83.500, -83.500, -83.501),
  coordinateUncertaintyInMeters = c(rep(200, 16L), 2500, 200, 200, 200), is_azonal_lithology = c(rep(1L, 6L), rep(0L, 6L), 1L, 1L, 0L, 1L, 1L, 1L, 1L, 1L),
  fine_soil_ph = c(rep(7.1, 6L), rep(5.5, 6L), 7.1, 7.0, 5.4, 7.1, 7.1, 7.1, 7.1, 7.1), type_edaphic_z_score = 0.3,
  hopkins_adjusted_doy = c(rep(125, 6L), rep(120, 6L), 125, 132, 125, 175, 125, 125, 125, 125), is_active_anthesis = TRUE,
  PC1 = c(1.4, 1.6, 1.3, 1.7, 1.5, 1.5, -1.4, -1.6, -1.3, -1.7, -1.5, -1.5, 1.5, 1.55, 1.52, 1.52, 1.52, 1.5, -1.5, 0.20),
  PC2 = c(-0.4, 0.4, -0.3, 0.3, -0.2, 0.2, -0.4, 0.4, -0.3, 0.3, -0.2, 0.2, 0, 0.05, 0.02, 0.02, 0.02, 0, 0, 0),
  cda_predicted_taxon = c(rep("Packera serpenticola", 6L), rep("Packera aurea", 6L), "Packera serpenticola", "Packera aurea", rep("Packera serpenticola", 4L), "Packera aurea", "Packera serpenticola"),
  cda_posterior_prob = c(rep(0.92, 13L), 0.72, rep(0.92, 6L)),
  edaphic_best_fit_taxon = c(rep("Packera serpenticola", 6L), rep("Packera aurea", 6L), "Packera serpenticola", "Packera aurea", rep("Packera serpenticola", 4L), "Packera aurea", "Packera serpenticola"),
  rf_predicted_prob = c(rep(0.90, 13L), 0.75, rep(0.90, 6L)),
  geno_linkage_tier = c("G1_Direct_Voucher", "G1_Direct_Voucher", rep(NA, 4L), "G1_Direct_Voucher", "G1_Direct_Voucher", rep(NA, 4L), "G1_Direct_Voucher", rep(NA, 4L), "G1_Direct_Voucher", "G1_Direct_Voucher", NA),
  geno_quality_pass = c(TRUE, TRUE, rep(NA, 4L), TRUE, TRUE, rep(NA, 4L), TRUE, rep(NA, 4L), TRUE, TRUE, NA), is_geno_admixed = FALSE,
  geno_predicted_taxon = c("Packera serpenticola", "Packera serpenticola", rep(NA, 4L), "Packera aurea", "Packera aurea", rep(NA, 4L), "Packera serpenticola", rep(NA, 4L), "Packera serpenticola", "Packera aurea", NA),
  geno_posterior_prob = c(0.94, 0.93, rep(NA, 4L), 0.94, 0.93, rep(NA, 4L), 0.92, rep(NA, 4L), 0.92, 0.92, NA), geno_margin = 0.82, stringsAsFactors = FALSE
)
res_b <- propagate_conditional_deme_priors(df_deme); ib_ok <- which(res_b$catalogNumber == "DEME_MATCH_OK")
sc_b <- compute_probabilistic_consensus_scores(res_b); dec_b <- apply_taxonomic_decision_matrix(res_b)
t2_ok <- identical(res_b$genomic_propagation_tier[ib_ok], "G2_Conditional_Deme_Hull") && identical(res_b$geno_predicted_taxon[ib_ok], "Packera serpenticola") &&
  is.finite(res_b$deme_mahal_d2[ib_ok]) && res_b$geno_posterior_prob[ib_ok] >= 0.65 && res_b$geno_posterior_prob[ib_ok] <= 0.90 &&
  all(is.na(res_b$genomic_propagation_tier[res_b$catalogNumber %in% c("DEME_VETO_EDAPH", "DEME_VETO_PHENO", "DEME_VETO_UNC", "DEME_VETO_SYMP")])) &&
  abs((sc_b$w_geno_kappa[ib_ok] / sc_b$w_geno_kappa[sc_b$catalogNumber == "SERP_SITE1_ANC"]) - 0.75) < 1e-3 &&
  dec_b$taxonomic_treatment_subtype[dec_b$catalogNumber == "DEME_MATCH_OK"] != "Misidentification_Reassign"

df_t0 <- data.frame(
  catalogNumber = c(sprintf("SERP_T0_%02d", 1:4), sprintf("DUB_T0_%02d", 1:4), sprintf("ANO_T0_%02d", 1:4), "MISID_GOLD_EVICT", "F1_ADMIX_EVICT", "UNSEQ_SERP", "UNSEQ_OVERLAP", "UNSEQ_OSR_ABST"),
  plant_individual_id = 0L, species_standardized = c(rep("Packera serpenticola", 4L), rep("Packera dubia", 4L), rep("Packera anonyma", 4L), rep("Packera dubia", 5L)),
  determiner_tier = c(rep("Tier_2_Silver", 12L), "Tier_1_Gold", "Tier_1_Gold", rep("Tier_3_Bronze", 3L)), morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L,
  population_deme_id = c(rep(c("P1", "P2"), 6L), "P3", "P3", "P4", "P4", "P4"),
  PC1 = c(5.8, 6.2, 6.0, 5.9, -2.1, -1.9, -2.0, -2.05, -1.95, -2.05, -2.0, -2.1, 6.1, -0.5, 6.0, -2.02, 22.0),
  PC2 = c(5.9, 6.1, 6.0, 6.05, 0.1, -0.1, 0, 0.05, -0.05, 0.05, 0, -0.1, 6.0, 0, 6.0, 0, 22.0),
  hopkins_adjusted_doy = c(rep(125, 4L), rep(115, 4L), rep(116, 4L), 210, 120, 125, 115, 120), is_active_anthesis = TRUE,
  geno_linkage_tier = c(rep("G1_Direct_Voucher", 14L), rep(NA, 3L)), geno_quality_pass = c(rep(TRUE, 14L), rep(NA, 3L)),
  is_geno_admixed = c(rep(FALSE, 13L), TRUE, rep(FALSE, 3L)),
  geno_predicted_taxon = c(rep("Packera serpenticola", 4L), rep("Packera dubia", 4L), rep("Packera anonyma", 4L), "Packera serpenticola", "Packera dubia", rep(NA, 3L)),
  geno_posterior_prob = c(rep(0.96, 13L), 0.55, rep(NA, 3L)), geno_margin = c(rep(0.88, 13L), 0.10, rep(NA, 3L)),
  interspecific_ancestry_q12 = c(rep(0.02, 13L), 0.72, rep(NA, 3L)), stringsAsFactors = FALSE
)
t0_r <- resolve_tier0_anchor_overrides(df_t0); df_het <- df_t0[1L, , drop = FALSE]; df_het$is_type_specimen <- TRUE; df_het$type_status <- "HOLOTYPE"
df_het$anchor_tier_source <- "Passive_Heterotypic_Type_Audit"; df_het$concept_synonymy_status <- "Heterotypic_Synonym"; t0_h <- resolve_tier0_anchor_overrides(df_het)
proj_c <- fit_tier0_calibrated_projection(df_t0); dec_t0 <- apply_taxonomic_decision_matrix(proj_c)
t3_ok <- isTRUE(t0_r$evict_from_given_anchor[13L]) && isTRUE(t0_r$is_tier0_dna_anchor[13L]) && t0_r$tier0_weight[13L] == 4.0 &&
  isTRUE(t0_r$evict_from_given_anchor[14L]) && !isTRUE(t0_r$is_tier0_dna_anchor[14L]) && !isTRUE(t0_h$is_tier0_dna_anchor[1L]) &&
  identical(proj_c$tier0_abstention_flag[15L], 0L) && identical(proj_c$tier0_calibrated_taxon[15L], "Packera serpenticola") &&
  identical(proj_c$tier0_abstention_flag[16L], 1L) && identical(proj_c$tier0_calibrated_taxon[16L], "Sensu_Lato_DNA_Required") &&
  identical(proj_c$tier0_abstention_flag[17L], 1L) && abs(dec_t0$delta_doy_resid[dec_t0$catalogNumber == "DUB_T0_01"]) < 3.0 &&
  grepl("[Tier_0 Abstention: Phenotypic overlap across genetically distinct lineages; DNA required]", dec_t0$synthesis_rationale[16L], fixed = TRUE)

n_k2 <- 15L
df_k2 <- data.frame(
  catalogNumber = c(sprintf("DUB_C_%02d", 1:5), sprintf("K2_A_%02d", 1:3), sprintf("K2_U_%02d", 1:n_k2)), plant_individual_id = 0L,
  institutionCode = c(rep("NCU", 8L), rep(c("NCU", "DUKE", "US"), 5L)), recordedBy = c(rep("CoreColl", 5L), "AncA", "AncB", "AncA", rep(c("Smith", "Jones", "Brown"), 5L)),
  recordNumber = sprintf("%d", 500L + seq_len(8L + n_k2)), species_standardized = "Packera dubia", determiner_tier = c(rep("Tier_1_Gold", 8L), rep("Tier_3_Bronze", n_k2)),
  morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L, gmm_cluster = c(rep(1L, 5L), rep(2L, 3L + n_k2)), morphometric_outlier_flag = c(rep(FALSE, 5L), rep(TRUE, 3L + n_k2)),
  PC1 = c(seq(-0.3, 0.3, length.out = 5L), 2.3, 2.5, 2.4, seq(2.2, 2.6, length.out = n_k2)), PC2 = c(rep(0, 5L), 0.1, -0.1, 0, rep(c(0.05, -0.05, 0), 5L)),
  cda_predicted_taxon = "Packera dubia", cda_posterior_prob = c(rep(0.92, 5L), rep(0.45, 3L + n_k2)), edaphic_best_fit_taxon = "Packera dubia",
  edaphic_niche_overlap_d = c(rep(0.85, 5L), rep(0.15, 3L + n_k2)), type_edaphic_z_score = c(rep(0.4, 5L), rep(3.2, 3L + n_k2)),
  decimalLatitude = c(rep(35.8, 5L), 35.81, 35.82, 35.95, rep(c(35.81, 35.95, 36.12, 36.30, 36.48), 3L)),
  decimalLongitude = c(rep(-79.0, 5L), -79.01, -79.02, -79.15, rep(c(-79.01, -79.15, -79.35, -79.55, -79.75), 3L)),
  hopkins_adjusted_doy = c(rep(115, 5L), rep(155, 3L + n_k2)), delta_doy_resid = c(rep(1.0, 5L), rep(40.0, 3L + n_k2)),
  is_active_anthesis = TRUE, min_congener_mahal_d2 = c(rep(45.0, 5L), rep(30.0, 3L + n_k2)), open_set_p_value = 0.001,
  geno_linkage_tier = c(rep(NA, 5L), rep("G1_Direct_Voucher", 3L), rep(NA, n_k2)), geno_quality_pass = c(rep(NA, 5L), rep(TRUE, 3L), rep(NA, n_k2)), is_geno_admixed = FALSE,
  geno_predicted_taxon = c(rep(NA, 5L), rep("Packera dubia", 3L), rep(NA, n_k2)), geno_posterior_prob = c(rep(NA, 5L), rep(0.95, 3L), rep(NA, n_k2)),
  geno_margin = c(rep(NA, 5L), rep(0.85, 3L), rep(NA, n_k2)), coalescent_gdi = c(rep(NA, 5L), rep(0.09, 3L), rep(NA, n_k2)), stringsAsFactors = FALSE
)
prop_k2 <- run_step07_genomic_propagation(df_k2); uk2 <- which(grepl("^K2_U_", prop_k2$catalogNumber))
dec_k2 <- apply_taxonomic_decision_matrix(prop_k2, intraspecific_mode = TRUE, gmm_two_delta_bic = 16.0)
df_nov <- data.frame(
  catalogNumber = c(sprintf("ND_%02d", 1:4), sprintf("NA_%02d", 1:4), sprintf("NN_%02d", 1:4), "NOV_OK", "NOV_AB"), plant_individual_id = 0L,
  species_standardized = c(rep("Packera dubia", 4L), rep("Packera anonyma", 4L), rep("Packera dubia", 6L)),
  determiner_tier = c(rep("Tier_2_Silver", 12L), "Tier_3_Bronze", "Tier_3_Bronze"), morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L,
  decimalLatitude = c(seq(35.80, 35.83, length.out = 4L), seq(35.85, 35.88, length.out = 4L), seq(35.90, 35.93, length.out = 4L), 35.94, 35.95),
  decimalLongitude = c(seq(-79.00, -79.03, length.out = 4L), seq(-79.05, -79.08, length.out = 4L), seq(-79.10, -79.13, length.out = 4L), -79.14, -79.15),
  regional_group = "Piedmont", gmm_cluster = c(rep(1L, 8L), rep(3L, 6L)), morphometric_outlier_flag = c(rep(FALSE, 8L), rep(TRUE, 6L)),
  population_deme_id = c(rep(c("PA", "PB"), 6L), "PC", "PC"),
  PC1 = c(-3.1, -2.9, -3.0, -3.05, -2.95, -3.05, -3.0, -2.98, 4.9, 5.1, 5.0, 5.05, 5.0, -3.0),
  PC2 = c(-0.05, 0.05, 0, 0.02, 0.02, -0.02, 0, 0.04, 4.9, 5.1, 5.0, 4.95, 5.0, 0),
  cda_predicted_taxon = c(rep("Packera dubia", 4L), rep("Packera anonyma", 4L), rep("Packera dubia", 6L)), cda_posterior_prob = c(rep(0.90, 8L), rep(0.45, 6L)),
  edaphic_best_fit_taxon = "Packera dubia", edaphic_niche_overlap_d = c(rep(0.80, 8L), rep(0.55, 6L)), type_edaphic_z_score = 0.5, delta_doy_resid = 4.0,
  is_active_anthesis = TRUE, min_congener_mahal_d2 = c(rep(35.0, 8L), rep(30.0, 6L)), open_set_p_value = 0.001,
  geno_linkage_tier = c(rep("G1_Direct_Voucher", 12L), NA, NA), geno_quality_pass = c(rep(TRUE, 12L), NA, NA), is_geno_admixed = FALSE,
  geno_predicted_taxon = c(rep("Packera dubia", 4L), rep("Packera anonyma", 4L), rep("Packera sp. nov. A", 4L), NA, NA),
  geno_posterior_prob = c(rep(0.96, 12L), NA, NA), geno_margin = c(rep(0.88, 12L), NA, NA), coalescent_gdi = c(rep(0.50, 8L), rep(0.84, 4L), NA, NA), stringsAsFactors = FALSE
)
prop_nov <- run_step07_genomic_propagation(df_nov); dec_nov <- apply_taxonomic_decision_matrix(prop_nov, intraspecific_mode = TRUE, gmm_two_delta_bic = 16.0)
t4_ok <- all(abs(prop_k2$cluster_propagated_gdi[uk2] - 0.09) < 1e-4) && !any(dec_k2$taxonomic_treatment_subtype[uk2] == "Putative_Cryptic_Species") &&
  all(grepl("[Cluster Coalescent Oversplit Block: propagated gdi=0.09]", dec_k2$synthesis_rationale[uk2], fixed = TRUE)) &&
  identical(prop_nov$tier0_abstention_flag[13L], 0L) && identical(prop_nov$tier0_calibrated_taxon[13L], "Packera sp. nov. A") &&
  abs(prop_nov$cluster_propagated_gdi[13L] - 0.84) < 1e-4 && identical(prop_nov$tier0_abstention_flag[14L], 1L) && is.na(prop_nov$cluster_propagated_gdi[14L]) &&
  identical(dec_nov$taxonomic_treatment_subtype[13L], "Putative_Cryptic_Species") &&
  grepl("[Candidate Member via Cluster-Propagated gdi=0.84; confirm by targeted sequencing]", dec_nov$synthesis_rationale[13L], fixed = TRUE) &&
  dec_nov$taxonomic_treatment_subtype[14L] != "Putative_Cryptic_Species"

df_zero <- data.frame(
  catalogNumber = sprintf("Z_%02d", 1:6), plant_individual_id = 0L, species_standardized = rep(c("Packera dubia", "Packera anonyma"), each = 3L),
  determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L,
  PC1 = c(-2.0, -2.1, -1.9, 2.0, 2.1, 1.9), PC2 = c(0.1, -0.1, 0, 0.1, -0.1, 0), cda_predicted_taxon = rep(c("Packera dubia", "Packera anonyma"), each = 3L),
  cda_posterior_prob = 0.90, edaphic_best_fit_taxon = rep(c("Packera dubia", "Packera anonyma"), each = 3L), rf_predicted_prob = 0.88, delta_doy_resid = 2.0,
  is_active_anthesis = TRUE, geno_linkage_tier = NA_character_, geno_quality_pass = NA, geno_predicted_taxon = NA_character_, geno_posterior_prob = NA_real_, stringsAsFactors = FALSE
)
zp <- run_step07_genomic_propagation(df_zero); r_b0 <- apply_taxonomic_decision_matrix(df_zero); r_p0 <- apply_taxonomic_decision_matrix(zp)
t5_zero_ok <- isFALSE(attr(zp, "genomic_propagation_summary")$active) &&
  all(vapply(c("genomic_propagation_tier", "tier0_calibrated_taxon", "tier0_calibrated_prob", "tier0_abstention_flag", "deme_mahal_d2", "cluster_propagated_gdi"), function(c) all(is.na(zp[[c]])), logical(1L))) &&
  all(vapply(c("probabilistic_consensus_score", "authority_weight", "taxonomic_treatment_subtype", "taxonomic_status_call", "recommended_determination", "synthesis_rationale"), function(c) identical(r_b0[[c]], r_p0[[c]]), logical(1L)))

# 3. Centroid quarantine on G2_Conditional_Deme_Hull, >150km/diff-ecoregion & ploidy-discordant cluster_gdi block, HybSeq vs Sanger active-mask gate, & 3-vs-4 stream invariance
df_gpc <- data.frame(
  catalogNumber = c("G1_A", "G1_B", "U_CENT", "U_CLEAN", "G1_CDON", "U_DON_C"), species_standardized = "Packera dubia",
  determiner_tier = c("Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze", "Tier_3_Bronze", "Tier_1_Gold", "Tier_3_Bronze"),
  decimalLatitude = c(35.000, 35.002, 35.001, 35.001, 36.200, 36.201), decimalLongitude = c(-80.000, -80.002, -80.001, -80.001, -81.200, -81.201),
  coordinateUncertainty = 100.0, is_centroid_or_inst_coord = c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE), morph_tier_source = "Basal_Rosette",
  PC1 = 0.1, PC2 = 0.2, doy = 120, hopkins_adjusted_doy = 120, geno_predicted_taxon = c("Packera dubia", "Packera dubia", NA, NA, "Packera dubia", NA),
  geno_posterior_prob = c(0.98, 0.97, NA, NA, 0.99, NA), geno_linkage_tier = c("G1_Direct_Voucher", "G1_Direct_Voucher", NA, NA, "G1_Direct_Voucher", NA),
  geno_quality_pass = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE), is_geno_admixed = FALSE, stringsAsFactors = FALSE
)
gpc_t <- stats::setNames(as.character(run_step07_genomic_propagation(df_gpc, opts = list())$genomic_propagation_tier), df_gpc$catalogNumber)

df_p7 <- data.frame(
  catalogNumber = c("SEQ1", "NEAR_OK", "FAR_BLOCK", "PLOIDY_BLOCK"), species_standardized = "Packera dubia", morph_tier_source = "Basal_Rosette",
  PC1 = c(-1.0, -1.02, -1.01, -1.01), PC2 = c(0.5, 0.49, 0.51, 0.50), decimalLatitude = c(35.9, 36.1, 30.2, 36.0), decimalLongitude = c(-79.0, -79.2, -94.5, -79.1),
  regional_group = c("Piedmont", "Piedmont", "South_Central_Plains", "Piedmont"), geno_linkage_tier = c("G1_Direct_Voucher", "", "", ""),
  geno_quality_pass = c(TRUE, FALSE, FALSE, FALSE), geno_predicted_taxon = c("Packera dubia", "", "", ""), geno_posterior_prob = c(0.99, NA, NA, NA),
  coalescent_gdi = c(0.82, NA, NA, NA), inferred_cytotype = c("2x", "2x", "2x", "4x"), voucher_ploidy_level = c(2L, 2L, 2L, 4L), stringsAsFactors = FALSE
)
p7_out <- propagate_cluster_gdi_governance(df_p7, morph_X = as.matrix(df_p7[, c("PC1", "PC2")]), morph_S_inv = diag(2L))

gt_d2 <- file.path(work_dir, "t2_hyb"); gt_d3 <- file.path(work_dir, "t3_san"); dir.create(gt_d2, recursive = TRUE); dir.create(gt_d3, recursive = TRUE)
utils::write.csv(data.frame(genetic_sample_id = "HYB1", catalogNumber = "OBO_V1", linkage_tier = "G1_Direct_Voucher", genomic_tier_active = "Tier_2_Public_HybSeq", geno_quality_pass = TRUE, geno_predicted_taxon = "Packera obovata", geno_posterior_prob = 0.96, stringsAsFactors = FALSE), file.path(gt_d2, "genomic_assignments.csv"), row.names = FALSE)
utils::write.csv(data.frame(genetic_sample_id = "SAN1", catalogNumber = "CRAW_V1", linkage_tier = "G1_Direct_Voucher", genomic_tier_active = "Tier_3_Sanger_Audit", geno_quality_pass = FALSE, geno_predicted_taxon = "Packera crawfordii", geno_posterior_prob = 0.99, stringsAsFactors = FALSE), file.path(gt_d3, "genomic_assignments.csv"), row.names = FALSE)
mk_tier_df <- function(cat_id, sp_id, gdir) {
  df <- data.frame(
    catalogNumber = c(cat_id, sprintf("AN_%02d", 1:8)), plant_individual_id = 0L, species_standardized = c(sp_id, rep("Packera dubia", 4L), rep("Packera obovata", 4L)),
    species_raw = c(sp_id, rep("Packera dubia", 4L), rep("Packera obovata", 4L)), recordedBy = "Fuller", institutionCode = "NCU",
    determiner_tier = c("Tier_2_Silver", rep("Tier_1_Gold", 8L)), decimalLatitude = 35.5, decimalLongitude = -79.2, stateProvince = "NC", county = "Orange",
    eventDate = "2020-05-01", leaf_zone = "Basal_Rosette", basal_leaf_count = 5L, morph_tier_source = "Basal_Rosette", is_morph_outlier = FALSE,
    gmm_cluster = 1L, gmm_bayes_factor = 0.5, PC1 = c(0.1, rep(-1.2, 4L), rep(1.2, 4L)), PC2 = 0.0,
    cda_predicted_taxon = c(sp_id, rep("Packera dubia", 4L), rep("Packera obovata", 4L)), cda_posterior_prob = 0.90,
    cda_second_taxon = "Packera anonyma", cda_second_posterior_prob = 0.05, edaphic_best_fit_taxon = c(sp_id, rep("Packera dubia", 4L), rep("Packera obovata", 4L)),
    rf_predicted_prob = 0.88, type_edaphic_z_score = 0.3, hopkins_adjusted_doy = 120.0, delta_doy_resid = 0.0, is_active_anthesis = TRUE, open_set_df = 4L, min_congener_mahal_d2 = 16.0, stringsAsFactors = FALSE
  )
  dh <- load_step07_genomic_metrics(list(genomic_dir = gdir, output_queue = file.path(gdir, "triage_queue.csv")), df)
  mk <- has_active_genomic_row_mask(dh); attr(dh, "step07_cytology_executed") <- TRUE; dc <- apply_taxonomic_decision_matrix(dh, opts = list())
  list(mask = isTRUE(mk[1L]), sub = as.character(dc$taxonomic_treatment_subtype[1L]), pred = as.character(dh$geno_predicted_taxon[1L]))
}
r_t2m <- mk_tier_df("OBO_V1", "Packera obovata", gt_d2); r_t3m <- mk_tier_df("CRAW_V1", "Packera dubia", gt_d3)
df_hyb_gdi <- df_p7; df_hyb_gdi$coalescent_gdi <- NA_real_
gdi_hyb_only <- data.frame(taxon = "Packera dubia", coalescent_gdi = 0.85, gdi_classification = "Distinct_Coalescent_Lineage", gdi_source = "hybseq_supermatrix_msc", stringsAsFactors = FALSE)
p7_hyb_blk <- propagate_cluster_gdi_governance(df_hyb_gdi, gdi_df = gdi_hyb_only, morph_X = as.matrix(df_hyb_gdi[, c("PC1", "PC2")]), morph_S_inv = diag(2L))
gdi_src_blk_ok <- all(is.na(p7_hyb_blk$cluster_propagated_gdi))

# 3-stream vs 4-stream unsequenced invariance + NCU_F1_HYB -> Hybrid_Introgressant + genomic_field_triage.csv
df_34 <- rbind(bg, data.frame(
  catalogNumber = c("NCU_UNSEQ", "NCU_F1_HYB"), plant_individual_id = 0L, species_standardized = "Packera dubia", determiner_tier = "Tier_2_Silver",
  morph_tier_source = "Basal_Rosette", basal_leaf_count = 3L, decimalLatitude = c(35.02, 35.01), decimalLongitude = c(-83.51, -83.505),
  coordinateUncertaintyInMeters = 150, is_azonal_lithology = 0L, fine_soil_ph = 6.5, type_edaphic_z_score = 0.3, hopkins_adjusted_doy = 120,
  is_active_anthesis = TRUE, PC1 = c(1.5, 0.0), PC2 = c(0.0, 0.0), cda_predicted_taxon = c("Packera dubia", "Packera aurea"), cda_posterior_prob = c(0.92, 0.51),
  edaphic_best_fit_taxon = "Packera dubia", rf_predicted_prob = 0.90, geno_linkage_tier = NA_character_, geno_quality_pass = NA, is_geno_admixed = FALSE,
  geno_predicted_taxon = NA_character_, geno_posterior_prob = NA_real_, geno_margin = NA_real_, voucher_ploidy_level = NA_integer_, is_multi_cytotype_taxon = 0L,
  gmm_cluster = 1L, coancestry_cluster = "", coalescent_gdi = NA_real_, stringsAsFactors = FALSE
))
df_34$can1 <- df_34$PC1; df_34$can2 <- df_34$PC2; df_34$recordedBy <- paste0("C", seq_len(nrow(df_34))); df_34$recordNumber <- as.character(seq_len(nrow(df_34)))
df_34$institutionCode <- "NCU"; df_34$doy <- df_34$hopkins_adjusted_doy; df_34$phenological_state <- "anthesis"
df_34$cda_second_taxon <- ifelse(df_34$cda_predicted_taxon == "Packera dubia", "Packera aurea", "Packera dubia"); df_34$cda_posterior_margin <- ifelse(df_34$catalogNumber == "NCU_F1_HYB", 0.02, 0.84)
df_34$gmm_uncertainty <- ifelse(df_34$catalogNumber == "NCU_F1_HYB", 0.36, 0.02)
df_34_nogen <- df_34; df_34_nogen$geno_linkage_tier <- NA_character_; df_34_nogen$geno_quality_pass <- NA; df_34_nogen$geno_predicted_taxon <- NA_character_; df_34_nogen$geno_posterior_prob <- NA_real_
df_34_4st <- df_34; ih <- which(df_34_4st$catalogNumber == "NCU_F1_HYB")
df_34_4st$geno_linkage_tier[ih] <- "G1_Direct_Voucher"; df_34_4st$geno_quality_pass[ih] <- TRUE; df_34_4st$is_geno_admixed[ih] <- TRUE
df_34_4st$geno_predicted_taxon[ih] <- "Packera dubia"; df_34_4st$geno_posterior_prob[ih] <- 0.52; df_34_4st$interspecific_ancestry_q12 <- NA_real_; df_34_4st$interspecific_ancestry_q12[ih] <- 0.72
df_34_4st$hybrid_generation_class <- NA_character_; df_34_4st$hybrid_generation_class[ih] <- "F1_Hybrid"; df_34_4st$geno_parent_1 <- NA_character_; df_34_4st$geno_parent_2 <- NA_character_
df_34_4st$geno_parent_1[ih] <- "Packera dubia"; df_34_4st$geno_parent_2[ih] <- "Packera aurea"
q3_s <- apply_taxonomic_decision_matrix(df_34_nogen, opts = list(demo = TRUE)); q4_s <- apply_taxonomic_decision_matrix(df_34_4st, opts = list(demo = TRUE))
u3 <- q3_s[q3_s$catalogNumber == "NCU_UNSEQ", ]; u4 <- q4_s[q4_s$catalogNumber == "NCU_UNSEQ", ]; f1r <- q4_s[q4_s$catalogNumber == "NCU_F1_HYB", ]
inv34_ok <- identical(as.character(u3$taxonomic_treatment_subtype), as.character(u4$taxonomic_treatment_subtype)) &&
  abs(as.numeric(u3$probabilistic_consensus_score) - as.numeric(u4$probabilistic_consensus_score)) < 1e-6 &&
  identical(as.character(f1r$taxonomic_treatment_subtype), "Hybrid_Introgressant")

pick_r <- function(tbl, cid) {
  k <- which(tbl$catalogNumber == cid)
  list(tier = if (is.na(tbl$genomic_propagation_tier[k])) NULL else tbl$genomic_propagation_tier[k],
       w = if (is.na(tbl$geno_deme_weight_scale[k])) NULL else as.numeric(tbl$geno_deme_weight_scale[k]),
       gdi = if (is.na(tbl$cluster_propagated_gdi[k])) NULL else as.numeric(tbl$cluster_propagated_gdi[k]))
}
write_json(list(
  s1 = list(rec_na = pick_r(res_s1, "S1_REC_NA"), rec_na2 = pick_r(res_s1, "S1_REC_NA_2"), rec_4x = pick_r(res_s1, "S1_REC_4X"), ratio_na = as.numeric(s1_ratio("S1_REC_NA", "S1_ANC_NA")), ratio_na2 = as.numeric(s1_ratio("S1_REC_NA_2", "S1_ANC_2X"))),
  s2 = list(loc_2x = pick_r(res_s2, "S2_LOC_REC_2X"), loc_na = pick_r(res_s2, "S2_LOC_REC_NA"), clmix = pick_r(res_s2, "S2_CLMIX_REC"), dmmix = pick_r(res_s2, "S2_DM_REC")),
  s3 = list(unc_1600 = pick_r(res_s3, "S3_UNC_1600"), unc_na_far = pick_r(res_s3, "S3_UNC_NA_FAR"), unc_2500 = pick_r(res_s3, "S3_UNC_2500"), buf_edz = pick_r(res_s3, "S3_BUF_EDZ"), buf_doy = pick_r(res_s3, "S3_BUF_DOY"), veto_azonal = pick_r(res_s3, "S3_VETO_AZONAL"), veto_doy50 = pick_r(res_s3, "S3_VETO_DOY50")),
  s4 = list(rec_a = pick_r(res_s4, "S4_REC_A"), rec_b = pick_r(res_s4, "S4_REC_B"), rec_c = pick_r(res_s4, "S4_REC_C")),
  s5 = list(rec_exs = pick_r(res_s5, "S5_REC_EXS"), rec_far = pick_r(res_s5, "S5_REC_FAR")),
  tiers = list(t1 = t1_ok, t2 = t2_ok, t3 = t3_ok, t4 = t4_ok, t5_zero = t5_zero_ok),
  guards = list(
    cent_ok = !identical(gpc_t[["U_CENT"]], "G2_Conditional_Deme_Hull") && !identical(gpc_t[["U_DON_C"]], "G2_Conditional_Deme_Hull") && identical(gpc_t[["U_CLEAN"]], "G2_Conditional_Deme_Hull"),
    p7_gdi_ok = is.finite(p7_out$cluster_propagated_gdi[2L]) && is.na(p7_out$cluster_propagated_gdi[3L]) && is.na(p7_out$cluster_propagated_gdi[4L]),
    t2_hyb_ok = !r_t2m$mask && !identical(r_t2m$sub, "Misidentification_Reassign"),
    t3_san_ok = !r_t3m$mask && !identical(r_t3m$sub, "Misidentification_Reassign"),
    gdi_src_blk_ok = gdi_src_blk_ok,
    inv34_ok = inv34_ok
  )
), out_json, auto_unbox = TRUE, null = "null")
"""


@unittest.skipIf(SKIP_R_COND, "Skipping warm-R genomic propagation suite under fast audit or missing Rscript.")
class TestStep07GenomicPropagation(unittest.TestCase):
    """Unified Warm-R verification of Step 07 deme hulls, 4-tier propagation, Tier-0 calibration, and GDI governance."""

    payload: Dict[str, Any] = {}

    @classmethod
    def setUpClass(cls) -> None:
        with tempfile.TemporaryDirectory(prefix="step07_gprop_") as td:
            tmp = Path(td)
            r_p, out_j = tmp / "probe.R", tmp / "out.json"
            r_p.write_text(_WARM_R_CODE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j), str(tmp)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=True)
            if proc.returncode != 0 or not out_j.exists():
                raise AssertionError(f"Warm R genomic propagation suite failed ({proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
            cls.payload = json.loads(out_j.read_text(encoding="utf-8"))

    def test_conflict_only_deme_cytotype_uncertainty_microsympatry_and_chaining(self) -> None:
        s1, s2, s3, s4, s5 = (self.payload[k] for k in ("s1", "s2", "s3", "s4", "s5"))
        for key, rkey in (("rec_na", "ratio_na"), ("rec_na2", "ratio_na2")):
            self.assertEqual(s1[key]["tier"], "G2_Conditional_Deme_Hull")
            self.assertAlmostEqual(s1[key]["w"], 0.6375, places=4)
            self.assertAlmostEqual(s1[rkey], 0.6375, places=4)
        self.assertIsNone(s1["rec_4x"]["tier"])
        for key in ("loc_2x", "loc_na"):
            self.assertEqual(s2[key]["tier"], "G2_Conditional_Deme_Hull")
            self.assertAlmostEqual(s2[key]["gdi"], 0.82, places=4)
        self.assertIsNone(s2["clmix"]["gdi"])
        self.assertNotIn(s2["dmmix"]["tier"], ("G2_Conditional_Deme_Hull", "Cluster_GDI_Governed"))
        self.assertIsNone(s2["dmmix"]["w"]); self.assertIsNone(s2["dmmix"]["gdi"])
        for key in ("unc_1600", "unc_na_far"):
            self.assertEqual(s3[key]["tier"], "G2_Conditional_Deme_Hull"); self.assertAlmostEqual(s3[key]["w"], 0.6375, places=4)
        for key in ("buf_edz", "buf_doy"):
            self.assertEqual(s3[key]["tier"], "G2_Conditional_Deme_Hull"); self.assertAlmostEqual(s3[key]["w"], 0.66, places=4)
        for key in ("unc_2500", "veto_azonal", "veto_doy50"):
            self.assertIsNone(s3[key]["tier"])
        self.assertEqual(s4["rec_a"]["tier"], "G2_Conditional_Deme_Hull")
        self.assertIsNone(s4["rec_b"]["tier"]); self.assertIsNone(s4["rec_c"]["tier"])
        self.assertEqual(s5["rec_exs"]["tier"], "G2_Conditional_Deme_Hull"); self.assertIsNone(s5["rec_far"]["tier"])

    def test_four_tier_contract_centroid_ecoregion_ploidy_and_stream_invariance(self) -> None:
        for grp in ("tiers", "guards"):
            for k, val in self.payload[grp].items():
                self.assertTrue(bool(val), f"Genomic propagation contract failed: {grp}.{k} = {val}")


if __name__ == "__main__":
    unittest.main()
