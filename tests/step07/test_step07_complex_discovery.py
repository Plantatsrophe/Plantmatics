#!/usr/bin/env python3
"""Warm-R & Python tests for Step 07 taxon-complex discovery, 4-stream genomic affinity, eco hygiene, and fig07b PNG."""

from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any, Dict
from unittest import mock

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import plantmatics.harvest.intake.harvester as _harv
from plantmatics.harvest.intake.harvester import standardize_packera_taxon
from plantmatics.harvest.spatial.step01_neighbor_calibration import select_calibrated_complex_neighbors
from tests._fixtures._r_session import figures_enabled, run_warm_r_cmd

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

# 1. Pure POSIX partition_taxon_complexes() on mixed Packera & P. [K#] labels + RNG preservation
set.seed(123L)
seed_before <- .Random.seed
lbl_mix <- c("Packera dubia", "P. anonyma [K1]", "P. anonyma [K2]", "Packera aurea", "P. obovata [K1]", "Packera paupercula")
W_mix <- matrix(0.05, nrow = 6L, ncol = 6L, dimnames = list(lbl_mix, lbl_mix))
W_mix[1:3, 1:3] <- 0.85; W_mix[4:5, 4:5] <- 0.85; diag(W_mix) <- 0.0
nv_m <- stats::setNames(rep(12L, 6L), lbl_mix); ng_m <- stats::setNames(rep(8L, 6L), lbl_mix)
part_mix <- partition_taxon_complexes(W_mix, lbl_mix, nv_m, ng_m)
seed_after <- .Random.seed
rng_preserved <- identical(seed_before, seed_after)

# 2. 8-species 3-complex discovery + fig07b 300-DPI PNG + zero PDFs
set.seed(42L)
sp8 <- c("Packera dubia", "Packera anonyma", "Packera millefolium",
         "Packera aurea", "Packera obovata", "Packera schweinitziana",
         "Packera paupercula", "Packera plattensis")
centers8 <- list(
  "Packera dubia" = c(-5.0, 0.0, 5.2, 115), "Packera anonyma" = c(-4.6, 0.2, 5.4, 118), "Packera millefolium" = c(-4.8, -0.2, 5.3, 120),
  "Packera aurea" = c(0.0, 5.0, 6.8, 130), "Packera obovata" = c(0.3, 4.7, 6.9, 133), "Packera schweinitziana" = c(-0.2, 5.2, 6.7, 132),
  "Packera paupercula" = c(5.0, -4.0, 7.6, 155), "Packera plattensis" = c(5.2, -3.8, 7.8, 158)
)
rows8 <- do.call(rbind, lapply(sp8, function(sp) {
  cc <- centers8[[sp]]; n_i <- 8L
  data.frame(
    catalogNumber = sprintf("%s_%02d", gsub("[^A-Za-z]", "", sp), seq_len(n_i)),
    species_standardized = rep(sp, n_i),
    determiner_tier = rep("Tier_1_Gold", n_i),
    morph_tier_source = rep("Basal_Rosette", n_i),
    basal_leaf_count = rep(3L, n_i),
    PC1 = rnorm(n_i, cc[1L], 0.25), PC2 = rnorm(n_i, cc[2L], 0.25), PC3 = rnorm(n_i, 0.0, 0.15),
    can1 = rnorm(n_i, cc[1L], 0.25), can2 = rnorm(n_i, cc[2L], 0.25),
    cda_predicted_taxon = rep(sp, n_i), cda_posterior_prob = rep(0.92, n_i),
    edaphic_best_fit_taxon = rep(sp, n_i), rf_predicted_taxon = rep(sp, n_i), rf_predicted_prob = rep(0.90, n_i),
    fine_soil_ph = rnorm(n_i, cc[3L], 0.15),
    lithic_outcrop_index = rnorm(n_i, if (cc[1L] < -2) 0.8 else 0.2, 0.05),
    wetland_seepage_index = rnorm(n_i, if (cc[2L] > 2) 0.8 else 0.1, 0.05),
    summer_moisture_deficit_idx = rnorm(n_i, if (cc[1L] > 2) 0.75 else 0.25, 0.05),
    maritime_continentality_idx = rnorm(n_i, if (cc[1L] > 2) 0.80 else 0.35, 0.05),
    decimalLatitude = rnorm(n_i, 36.0, 0.2), decimalLongitude = rnorm(n_i, -80.0, 0.2),
    phenological_state = rep("anthesis", n_i),
    doy = rnorm(n_i, cc[4L], 2.0), hopkins_adjusted_doy = rnorm(n_i, cc[4L], 2.0),
    gmm_cluster = rep(1L, n_i),
    stringsAsFactors = FALSE
  )
}))
c_dir <- file.path(work_dir, "complex_out")
dir.create(c_dir, recursive = TRUE, showWarnings = FALSE)
opts_c <- list(
  focal_taxon = "Packera dubia", min_affinity = 0.03, demo = TRUE,
  output_complexes = file.path(c_dir, "empirical_taxon_complexes.csv"),
  output_affinity = file.path(c_dir, "pairwise_taxon_affinity_matrix.csv"),
  output_neighbors = file.path(c_dir, "focal_auto_neighbors.txt"),
  output_complex_plot = ""
)
comp8 <- run_step07_complex_discovery(rows8, opts_c)
cdf8 <- comp8$complexes_df
cid_map <- stats::setNames(as.integer(cdf8$consensus_complex_id), cdf8$species_standardized)
morph_aff_csv <- file.path(c_dir, "pairwise_morphometric_affinity_matrix.csv")
morph_aff_exists <- file.exists(morph_aff_csv) && (file.info(morph_aff_csv)$size > 50)
morph_aff_tbl <- if (morph_aff_exists) utils::read.csv(morph_aff_csv, check.names = FALSE, stringsAsFactors = FALSE) else NULL
morph_aff_max_err <- if (!is.null(morph_aff_tbl)) max(abs(as.matrix(morph_aff_tbl[, -1L, drop = FALSE]) - comp8$morph_res$S_morph)) else 999.0
comp_pm <- run_step07_complex_discovery(rows8, list(focal_taxon = "Packera dubia", min_affinity = 0.03, demo = TRUE, pure_morph = TRUE))
pm_w_ok <- isTRUE(all.equal(as.numeric(comp_pm$complexes_df$w_morph_kappa[1L]), 1.0)) && isTRUE(all.equal(as.numeric(comp_pm$complexes_df$w_edaphic_kappa[1L]), 0.0)) && isTRUE(all.equal(as.numeric(comp_pm$complexes_df$w_pheno_kappa[1L]), 0.0)) && isTRUE(all.equal(as.numeric(comp_pm$w_geno), 0.0)) && (as.numeric(cdf8$w_edaphic_kappa[1L]) > 0.0)

# 3. Subcluster mode (2 species with K1/K2 -> TRUE preserving base_species) vs multi-species suppression (4 species -> FALSE)
df_sub2 <- rows8[rows8$species_standardized %in% c("Packera dubia", "Packera anonyma"), , drop = FALSE]
df_sub2$gmm_cluster <- rep(c(rep(1L, 5L), rep(2L, 3L)), 2L)
df_sub2 <- rbind(df_sub2, df_sub2[df_sub2$gmm_cluster == 2L, , drop = FALSE])
sub2_res <- build_taxon_morphotype_subclusters(df_sub2, min_vouchers = 5L)
df_sub4 <- rows8[rows8$species_standardized %in% sp8[1:4], , drop = FALSE]
df_sub4$gmm_cluster <- rep(c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L), 4L)
sub4_res <- build_taxon_morphotype_subclusters(df_sub4, min_vouchers = 4L)

# 4. 4-stream genomic affinity vs exact 3-stream invariance when genomics absent
df_4s <- rows8[rows8$species_standardized %in% c("Packera dubia", "Packera anonyma", "Packera aurea", "Packera paupercula"), , drop = FALSE]
t4 <- sort(unique(df_4s$species_standardized))
anc4 <- select_taxon_anchors(df_4s)
mr4 <- compute_morphometric_affinity(df_4s, anc4$anchor_df, t4)
er4 <- compute_ecological_affinity(df_4s, t4, anc4$anchor_mask)
pr4 <- compute_hopkins_phenological_affinity(df_4s, t4, anc4$anchor_mask)
kw3 <- compute_modality_kappa_weights(df_4s, anc4$anchor_mask)
gr_none <- compute_genomic_complex_affinity(df_4s, t4, anc4$anchor_mask)
W_3_null <- compute_multimodal_complex_affinity(mr4, er4, pr4, kw3, t4, geno_res = NULL)
W_3_none <- compute_multimodal_complex_affinity(mr4, er4, pr4, kw3, t4, geno_res = gr_none)
max_diff_no_geno <- max(abs(W_3_null - W_3_none))

df_4g <- df_4s
df_4g$geno_quality_pass <- TRUE
df_4g$geno_predicted_taxon <- df_4g$species_standardized
df_4g$coancestry_cluster <- ifelse(df_4g$species_standardized %in% c("Packera dubia", "Packera anonyma"), "C_DUB_ANO", ifelse(df_4g$species_standardized == "Packera aurea", "C_AUR", "C_PAU"))
df_4g$public_backbone_clade <- ifelse(df_4g$species_standardized %in% c("Packera dubia", "Packera anonyma"), "Clade_East_A", "Clade_East_B")
df_4g$coalescent_gdi <- ifelse(df_4g$species_standardized %in% c("Packera dubia", "Packera anonyma"), 0.25, 0.85)
kw4 <- compute_modality_kappa_weights(df_4g, anc4$anchor_mask)
gr_yes <- compute_genomic_complex_affinity(df_4g, t4, anc4$anchor_mask)
W_4_yes <- compute_multimodal_complex_affinity(mr4, er4, pr4, kw4, t4, geno_res = gr_yes)

# 4b. Continuous patristic affinity matrix (no nextRAD geno_predicted_taxon) + symmetric clade canonicalization
df_pat <- df_4s
pat_m <- matrix(c(0.0, 0.04, 0.30, 0.60, 0.04, 0.0, 0.32, 0.62, 0.30, 0.32, 0.0, 0.55, 0.60, 0.62, 0.55, 0.0), nrow = 4L, dimnames = list(t4, t4))
attr(df_pat, "public_backbone_patristic_matrix") <- pat_m
gr_pat <- compute_genomic_complex_affinity(df_pat, t4, anc4$anchor_mask)
W_pat <- compute_multimodal_complex_affinity(mr4, er4, pr4, kw3, t4, geno_res = gr_pat)
df_asym <- df_4s; df_asym$public_backbone_clade <- ifelse(df_asym$species_standardized == "Packera dubia", "MO:Packera dubia+Packera anonyma", ifelse(df_asym$species_standardized == "Packera anonyma", "MO:Packera anonyma+Packera dubia", "MO:Packera aurea+Packera paupercula"))
gr_asym <- compute_genomic_complex_affinity(df_asym, t4, anc4$anchor_mask)

# 5. Banned cartographic/buffer exclusion + smooth index inclusion in resolve_step07_complex_eco_predictors()
df_eco_hyg <- df_4s
n_eh <- nrow(df_eco_hyg); ph_idx <- seq_len(n_eh)
df_eco_hyg$lithic_outcrop_index <- 0.5 + 0.4 * sin(2 * pi * ph_idx / 4)
df_eco_hyg$wetland_seepage_index <- 0.5 + 0.4 * cos(2 * pi * ph_idx / 4)
df_eco_hyg$summer_moisture_deficit_idx <- 0.5 + 0.4 * sin(2 * pi * ph_idx / 7)
df_eco_hyg$maritime_continentality_idx <- 0.5 + 0.4 * cos(2 * pi * ph_idx / 11)
df_eco_hyg$ssurgo_rock_outcrop_pct <- seq(0, 100, length.out = n_eh)
df_eco_hyg$ssurgo_aws_0_50cm <- seq(1, 15, length.out = n_eh)
df_eco_hyg$ssurgo_lithic_series_pct <- seq(0, 90, length.out = n_eh)
df_eco_hyg$ultramafic_calcareous_gradient <- seq(-1, 1, length.out = n_eh)
df_eco_hyg$min_bedrock_depth_buffer_cm <- seq(5, 200, length.out = n_eh)
eco_hyg_cols <- resolve_step07_complex_eco_predictors(df_eco_hyg)

# 6. Single-taxon ungeoreferenced NA ecotype_regime must NEVER create a phantom 3rd subcluster,
#    complete-linkage ridgeline prevents 3-component domino collapse, & MST disjunction detects >=250 km barrier
df_1sp_ug <- rows8[rows8$species_standardized == "Packera dubia", , drop = FALSE]
df_1sp_ug <- rbind(df_1sp_ug, df_1sp_ug)
df_1sp_ug$gmm_cluster <- 1L
df_1sp_ug$ecotype_regime <- c(rep("Ecotype_1_lithic_Low", 8L), rep("Ecotype_2_lithic_High", 8L), rep(NA_character_, nrow(df_1sp_ug) - 16L))
sub_ug <- build_taxon_morphotype_subclusters(df_1sp_ug, min_vouchers = 5L)
ug_sub_taxa <- sort(unique(as.character(sub_ug$morph_df$species_standardized)))

if (!exists("merge_plastic_gmm_components_ridgeline", mode = "function")) source("plantmatics/morphometrics/gmm_cda/plasticity_mitigation_utils.R")
set.seed(303L)
X_dom <- rbind(cbind(rnorm(40L, -3.2, 0.7), rnorm(40L, 0, 0.7)), cbind(rnorm(30L, -1.6, 0.9), rnorm(30L, 0, 0.7)), cbind(rnorm(40L, 2.2, 0.7), rnorm(40L, 0, 0.7)))
P_dom <- exp(-0.5 * cbind((X_dom[, 1L] + 3.2)^2 / 0.49, (X_dom[, 1L] + 1.6)^2 / 0.81, (X_dom[, 1L] - 2.2)^2 / 0.49))
P_dom <- sweep(P_dom, 1L, rowSums(P_dom), "/")
dom_mrg <- merge_plastic_gmm_components_ridgeline(X_dom, X_dom, P_dom, P_dom, intraspecific_mode = TRUE)

if (!exists("compute_haversine_dist_km_matrix", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_config_geo_utils.R")
if (!exists(".step05_anchor_flags", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_phenology_ecotypes.R")
df_disj <- data.frame(
  catalogNumber = sprintf("DJ_%02d", 1:22), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold",
  is_type_specimen = FALSE, is_centroid_or_inst_coord = FALSE, is_confident_label_noise = FALSE,
  decimalLatitude = c(seq(33.5, 35.5, length.out = 14L), seq(31.2, 32.6, length.out = 6L), NA_real_, NA_real_),
  decimalLongitude = c(seq(-81.5, -78.5, length.out = 14L), seq(-95.2, -93.8, length.out = 6L), NA_real_, NA_real_),
  stateProvince = c(rep("SC", 14L), rep("TX", 6L), "TX", "SC"), stringsAsFactors = FALSE
)
dj_out <- compute_geographic_disjunction_audit(df_disj, demo = TRUE)

# 7. Stage 06 supervised candidate lineage diagnosability, 3-way niche overlap, & calibrated-mm key traits
set.seed(707L)
df_s6 <- rbind(
  data.frame(catalogNumber = sprintf("CP_%02d", 1:12), plant_individual_id = 0L, species_standardized = "Packera dubia",
             determiner_tier = "Tier_1_Gold", is_type_specimen = c(TRUE, rep(FALSE, 11L)), typified_basionym = c("Senecio alabamensis", rep("", 11L)),
             morph_tier_source = "Basal_Rosette", is_calibrated_mm = TRUE, taxonomic_treatment_subtype = "Subspecies_Ecotype",
             biogeographic_sector = "", ecotype_regime = "Ecotype_1_lithic_outcrop_index_Low", sensu_stricto_ecotype_regime = "Ecotype_2_lithic_outcrop_index_High",
             gmm_cluster = 1L, decimalLatitude = seq(31.0, 33.5, length.out = 12L), decimalLongitude = seq(-83.0, -79.5, length.out = 12L),
             stateProvince = "GA", institutionCode = "NCU", is_edaphic_eligible_coord = TRUE, is_active_anthesis = TRUE,
             PC1 = rnorm(12L, -3.5, 0.35), PC2 = rnorm(12L, 0.2, 0.35), aspect_ratio = rnorm(12L, 3.4, 0.15), petiole_to_blade_ratio = rnorm(12L, 1.35, 0.08),
             blade_length_mm = rnorm(12L, 58.0, 2.5), blade_width_mm = rnorm(12L, 17.0, 1.2),
             fine_soil_sand = rnorm(12L, 70.0, 3.0), fine_soil_ph = rnorm(12L, 5.1, 0.15), lithic_outcrop_index = rnorm(12L, 0.02, 0.01),
             bio1 = rnorm(12L, 18.5, 0.4), bio12 = rnorm(12L, 1220, 35), hopkins_adjusted_doy = rnorm(12L, 106, 3), coalescent_gdi = 0.0, stringsAsFactors = FALSE),
  data.frame(catalogNumber = sprintf("FR_%02d", 1:12), plant_individual_id = 0L, species_standardized = "Packera dubia",
             determiner_tier = "Tier_2_Silver", is_type_specimen = FALSE, typified_basionym = "",
             morph_tier_source = "Basal_Rosette", is_calibrated_mm = TRUE, taxonomic_treatment_subtype = "Confirmed_Species",
             biogeographic_sector = "", ecotype_regime = "Ecotype_2_lithic_outcrop_index_High", sensu_stricto_ecotype_regime = "Ecotype_2_lithic_outcrop_index_High",
             gmm_cluster = 1L, decimalLatitude = seq(34.2, 35.1, length.out = 12L), decimalLongitude = seq(-81.2, -80.1, length.out = 12L),
             stateProvince = "SC", institutionCode = "CLEMS", is_edaphic_eligible_coord = TRUE, is_active_anthesis = TRUE,
             PC1 = rnorm(12L, 0.0, 0.35), PC2 = rnorm(12L, 2.8, 0.35), aspect_ratio = rnorm(12L, 2.2, 0.15), petiole_to_blade_ratio = rnorm(12L, 0.85, 0.08),
             blade_length_mm = rnorm(12L, 38.0, 2.5), blade_width_mm = rnorm(12L, 17.5, 1.2),
             fine_soil_sand = rnorm(12L, 54.0, 2.5), fine_soil_ph = rnorm(12L, 5.4, 0.10), lithic_outcrop_index = rnorm(12L, 0.18, 0.02),
             bio1 = rnorm(12L, 16.2, 0.4), bio12 = rnorm(12L, 1330, 35), hopkins_adjusted_doy = rnorm(12L, 108, 3), coalescent_gdi = 0.0, stringsAsFactors = FALSE),
  data.frame(catalogNumber = sprintf("TM_%02d", 1:12), plant_individual_id = 0L, species_standardized = "Packera dubia",
             determiner_tier = "Tier_1_Gold", is_type_specimen = FALSE, typified_basionym = "",
             morph_tier_source = "Basal_Rosette", is_calibrated_mm = FALSE, taxonomic_treatment_subtype = "Subspecies_Ecotype",
             biogeographic_sector = "Trans_Mississippi_Disjunct", ecotype_regime = "Ecotype_1_lithic_outcrop_index_Low", sensu_stricto_ecotype_regime = "Ecotype_2_lithic_outcrop_index_High",
             gmm_cluster = 1L, decimalLatitude = seq(31.2, 33.4, length.out = 12L), decimalLongitude = seq(-95.4, -93.2, length.out = 12L),
             stateProvince = "TX", institutionCode = "BRIT", is_edaphic_eligible_coord = TRUE, is_active_anthesis = TRUE,
             PC1 = rnorm(12L, 3.6, 0.35), PC2 = rnorm(12L, -2.5, 0.35), aspect_ratio = rnorm(12L, 1.5, 0.12), petiole_to_blade_ratio = rnorm(12L, 0.48, 0.06),
             blade_length_mm = rnorm(12L, 999.0, 5.0), blade_width_mm = rnorm(12L, 999.0, 5.0),
             fine_soil_sand = rnorm(12L, 42.0, 3.0), fine_soil_ph = rnorm(12L, 5.3, 0.15), lithic_outcrop_index = rnorm(12L, 0.02, 0.01),
             bio1 = rnorm(12L, 18.8, 0.4), bio12 = rnorm(12L, 1290, 35), hopkins_adjusted_doy = rnorm(12L, 111, 3), coalescent_gdi = 0.0, stringsAsFactors = FALSE)
)
lin_s6 <- assign_stage06_candidate_lineages(df_s6, min_n = 5L)
mc_s6 <- select_stage06_morph_features(df_s6)
oof_s6 <- run_candidate_lineage_oof_cda(df_s6, lin_s6$lineage, mc_s6)
pw_s6 <- augment_pairwise_niche_and_pheno(df_s6, lin_s6$lineage, oof_s6$pair_df)
key_s6 <- build_dichotomous_key_table(df_s6, lin_s6$lineage)
diag_s6 <- adjudicate_lineage_ranks(df_s6, lin_s6, oof_s6, pw_s6, key_s6, "Packera dubia")
s6_fig_ok <- NA; s6_morph_fig_ok <- NA
if (!nzchar(Sys.getenv("PLANTMATICS_SKIP_FIGURES", "")) && !nzchar(Sys.getenv("PLANTMATICS_FORCE_SKIP_FIGURES", ""))) {
  if (!exists("render_lineage_diagnosability_png", mode = "function")) source("plantmatics/figures/synth_plates/step07_diagnosability_figures.R")
  s6_out_png <- file.path(c_dir, "Figure_Lineage_Diagnosability_Packera_dubia.png")
  render_lineage_diagnosability_png(df_s6, lin_s6$lineage, oof_s6, key_s6, "Packera dubia", s6_out_png)
  s6_morph_png <- file.path(c_dir, "fig_stage6a_pure_morphology_diagnosability.png")
  s6_fig_ok <- file.exists(s6_out_png) && (file.info(s6_out_png)$size > 5000)
  s6_morph_fig_ok <- file.exists(s6_morph_png) && (file.info(s6_morph_png)$size > 5000)
}
pdf_files <- list.files(c_dir, pattern = "\\.pdf$", recursive = TRUE, ignore.case = TRUE)

write_json(list(
  rng_preserved = rng_preserved,
  mix_labels = as.character(part_mix$complexes_df$complex_label),
  comp8_subcluster = isTRUE(comp8$subcluster_mode),
  cid_map = as.list(cid_map),
  n_complexes_8 = length(unique(cdf8$consensus_complex_id)),
  focal_neighbors = as.character(comp8$selected_neighbors),
  sub2_active = isTRUE(sub2_res$subcluster_mode),
  sub2_has_base_sp = "base_species" %in% names(sub2_res$morph_df),
  sub4_suppressed = !isTRUE(sub4_res$subcluster_mode),
  gr_none_avail = isTRUE(gr_none$available),
  max_diff_no_geno = max_diff_no_geno,
  gr_yes_avail = isTRUE(gr_yes$available),
  gr_yes_n_taxa = as.integer(gr_yes$n_taxa),
  geno_aff_sisters = as.numeric(gr_yes$mat["Packera dubia", "Packera anonyma"]),
  geno_aff_distant = as.numeric(gr_yes$mat["Packera dubia", "Packera paupercula"]),
  w4_sisters = as.numeric(W_4_yes["Packera dubia", "Packera anonyma"]),
  w4_distant = as.numeric(W_4_yes["Packera dubia", "Packera paupercula"]),
  w4_w_geno = as.numeric(attr(W_4_yes, "w_geno")),
  pat_avail = isTRUE(gr_pat$available), pat_phylo_prior = isTRUE(gr_pat$has_phylo_prior),
  pat_sisters = as.numeric(gr_pat$mat["Packera dubia", "Packera anonyma"]),
  pat_distant = as.numeric(gr_pat$mat["Packera dubia", "Packera paupercula"]),
  pat_w_geno = as.numeric(attr(W_pat, "w_geno")),
  asym_sisters = as.numeric(gr_asym$mat["Packera dubia", "Packera anonyma"]),
  eco_hyg_cols = eco_hyg_cols,
  n_pdfs = length(pdf_files),
  ug_sub_active = isTRUE(sub_ug$subcluster_mode),
  ug_sub_taxa = ug_sub_taxa,
  dom_best_k = as.integer(dom_mrg$best_k),
  dj_has = isTRUE(dj_out$summary_df$Has_Major_Disjunction[1L]),
  dj_sec_tx = as.character(dj_out$sector_vec[21L]),
  dj_sec_sc_na = is.na(dj_out$sector_vec[22L]),
  s6_n_lin = as.integer(lin_s6$n_lineages),
  s6_oof_acc = as.numeric(oof_s6$global_oof_acc),
  s6_n_pairs = nrow(pw_s6),
  s6_mm_masked = !("blade_length_mm" %in% key_s6$trait_name),
  s6_ranks = as.character(diag_s6$recommended_rank),
  morph_aff_exists = morph_aff_exists,
  morph_aff_max_err = morph_aff_max_err,
  pm_w_ok = pm_w_ok,
  s6_fig_ok = s6_fig_ok,
  s6_morph_fig_ok = s6_morph_fig_ok
), out_json, auto_unbox = TRUE, na = "null")
"""


class TestStep07ComplexDiscovery(unittest.TestCase):
    """Contract tests for taxon standardization, 8-species complex discovery, 4-stream genomic affinity, and fig07b."""

    res: Dict[str, Any] = {}

    @classmethod
    def setUpClass(cls) -> None:
        if SKIP_R_COND:
            return
        with tempfile.TemporaryDirectory(prefix="step07_complex_") as td:
            tmp = Path(td)
            r_p, out_j = tmp / "probe.R", tmp / "out.json"
            r_p.write_text(_WARM_R_CODE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j), str(tmp)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=not figures_enabled())
            if proc.returncode != 0:
                raise AssertionError(f"Warm R probe failed ({proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
            cls.res = json.loads(out_j.read_text(encoding="utf-8"))

    def test_standardize_packera_taxon_eastern_species_and_basionyms(self) -> None:
        direct_cases = {
            "Packera dubia (Spreng.) Trock & Mabb.": "Packera dubia",
            "Packera x memmingeri": "Packera memmingeri",
            "Packera millefolia": "Packera millefolium",
            "Packera paupercula var. appalachiana": "Packera paupercula",
            "Packera serpenticola": "Packera serpenticola",
            "Packera glabella": "Packera glabella",
        }
        basionym_cases = {
            "Senecio tomentosus": "Packera dubia",
            "Senecio anonymus": "Packera anonyma",
            "Senecio smallii": "Packera anonyma",
            "Senecio aureus": "Packera aurea",
            "Senecio obovatus": "Packera obovata",
            "Senecio pauperculus": "Packera paupercula",
            "Senecio millefolium": "Packera millefolium",
            "Senecio plattensis": "Packera plattensis",
            "Senecio schweinitzianus": "Packera schweinitziana",
        }

        def _fake_backbone(name: str = "", rank: str = "species", **kwargs: Any) -> Dict[str, Any]:
            acc = basionym_cases.get(str(name).strip())
            if not acc:
                return {"matchType": "NONE"}
            return {
                "matchType": "EXACT",
                "status": "SYNONYM",
                "scientificName": name,
                "canonicalName": name,
                "species": acc,
                "accepted": acc,
                "usageKey": 1000,
                "acceptedUsageKey": 1000,
            }

        with (
            mock.patch.dict(_harv._DYNAMIC_SYNONYM_TO_CANONICAL, {}, clear=True),
            mock.patch.dict(_harv._GBIF_BACKBONE_SYNONYM_FLAG, {}, clear=True),
            mock.patch.object(_harv.species, "name_backbone", side_effect=_fake_backbone),
            mock.patch.object(_harv.species, "name_usage", return_value={"results": []}),
        ):
            for raw, expected in direct_cases.items():
                self.assertEqual(standardize_packera_taxon(raw), expected, f"Failed standardization for {raw}")
            for raw, expected in basionym_cases.items():
                self.assertEqual(standardize_packera_taxon(raw), expected, f"Failed standardization for {raw}")

    @unittest.skipIf(SKIP_R_COND, "Fast audit or Rscript unavailable")
    def test_posix_partitioning_8_species_3_complexes_and_subcluster_suppression(self) -> None:
        r = self.res
        self.assertTrue(bool(r["rng_preserved"]))
        self.assertTrue(all(lbl.startswith("Complex_") and "Packera " not in lbl and "P. " not in lbl for lbl in r["mix_labels"]))
        self.assertFalse(bool(r["comp8_subcluster"]))
        self.assertEqual(int(r["n_complexes_8"]), 3)
        cids = r["cid_map"]
        self.assertEqual(len({cids["Packera dubia"], cids["Packera anonyma"], cids["Packera millefolium"]}), 1)
        self.assertEqual(len({cids["Packera aurea"], cids["Packera obovata"], cids["Packera schweinitziana"]}), 1)
        self.assertEqual(len({cids["Packera paupercula"], cids["Packera plattensis"]}), 1)
        self.assertEqual(len({cids["Packera dubia"], cids["Packera aurea"], cids["Packera paupercula"]}), 3)
        self.assertIn("Packera anonyma", r["focal_neighbors"])
        self.assertTrue(bool(r["sub2_active"]) and bool(r["sub2_has_base_sp"]))
        self.assertTrue(bool(r["sub4_suppressed"]))

    @unittest.skipIf(SKIP_R_COND, "Fast audit or Rscript unavailable")
    def test_four_stream_genomic_affinity_eco_hygiene_and_fig07b_png(self) -> None:
        r = self.res
        self.assertFalse(bool(r["gr_none_avail"]))
        self.assertAlmostEqual(float(r["max_diff_no_geno"]), 0.0, places=9)
        self.assertTrue(bool(r["gr_yes_avail"]))
        self.assertEqual(int(r["gr_yes_n_taxa"]), 4)
        self.assertGreater(float(r["geno_aff_sisters"]), float(r["geno_aff_distant"]))
        self.assertGreater(float(r["w4_sisters"]), float(r["w4_distant"]))
        self.assertGreater(float(r["w4_w_geno"]), 0.0)
        self.assertTrue(bool(r["pat_avail"]) and bool(r["pat_phylo_prior"]))
        self.assertGreater(float(r["pat_sisters"]), float(r["pat_distant"]))
        self.assertGreater(float(r["pat_w_geno"]), 0.0)
        self.assertAlmostEqual(float(r["asym_sisters"]), 1.0, places=6)
        banned = {
            "ssurgo_rock_outcrop_pct",
            "ssurgo_aws_0_50cm",
            "ssurgo_lithic_series_pct",
            "ultramafic_calcareous_gradient",
            "min_bedrock_depth_buffer_cm",
        }
        eco_set = set(r["eco_hyg_cols"])
        self.assertTrue(banned.isdisjoint(eco_set), f"Banned complex eco predictors leaked: {eco_set & banned}")
        self.assertTrue(
            {"lithic_outcrop_index", "wetland_seepage_index", "summer_moisture_deficit_idx", "maritime_continentality_idx"}.issubset(eco_set)
        )
        self.assertEqual(int(r["n_pdfs"]), 0)
        self.assertTrue(bool(r["ug_sub_active"]))
        self.assertEqual(r["ug_sub_taxa"], ["Ecotype_1_lithic_Low", "Ecotype_2_lithic_High"])
        self.assertGreaterEqual(int(r["dom_best_k"]), 2)
        self.assertTrue(bool(r["dj_has"]))
        self.assertEqual(str(r["dj_sec_tx"]), "Western_Disjunct_Sector")
        self.assertTrue(bool(r["dj_sec_sc_na"]))
        self.assertEqual(int(r["s6_n_lin"]), 3)
        self.assertGreaterEqual(float(r["s6_oof_acc"]), 0.85)
        self.assertEqual(int(r["s6_n_pairs"]), 3)
        self.assertTrue(bool(r["s6_mm_masked"]))
        self.assertIn("Formal_Subspecies_or_Variety", r["s6_ranks"])
        self.assertTrue(bool(r["morph_aff_exists"]))
        self.assertLess(float(r["morph_aff_max_err"]), 1e-5)
        self.assertTrue(bool(r["pm_w_ok"]))
        if figures_enabled():
            self.assertTrue(bool(r["s6_fig_ok"]))
            self.assertTrue(bool(r["s6_morph_fig_ok"]))

    def test_pure_morphology_neighbor_calibration_and_fallback(self) -> None:
        import pandas as pd

        with tempfile.TemporaryDirectory(prefix="pure_morph_nbr_") as td:
            tp = Path(td)
            aff_p = tp / "pairwise_taxon_affinity_matrix.csv"
            morph_p = tp / "pairwise_morphometric_affinity_matrix.csv"
            comp_p = tp / "empirical_taxon_complexes.csv"
            pd.DataFrame([{"species_standardized": "Packera dubia", "Packera glabella": 0.78, "Packera anonyma": 0.30, "Packera plattensis": 0.28, "Packera aurea": 0.12}]).to_csv(aff_p, index=False)
            pd.DataFrame([{"species_standardized": "Packera dubia", "Packera glabella": 0.06, "Packera anonyma": 0.48, "Packera plattensis": 0.24, "Packera aurea": 0.10}]).to_csv(morph_p, index=False)
            pd.DataFrame({"species_standardized": ["Packera dubia", "Packera glabella", "Packera plattensis", "Packera anonyma", "Packera aurea"], "consensus_complex_id": ["C1", "C1", "C1", "C2", "C3"], "silhouette_width": [0.4, 0.35, 0.32, 0.4, 0.4]}).to_csv(comp_p, index=False)
            with mock.patch.dict(os.environ, {}, clear=False):
                os.environ.pop("PLANTMATICS_STAGE2_PURE_MORPH_NEIGHBORS", None)
                sel_pm = select_calibrated_complex_neighbors("Packera dubia", aff_file=aff_p, comp_file=comp_p, standardize_fn=lambda s: str(s).strip())
            self.assertIn("Packera anonyma", sel_pm)
            self.assertIn("Packera plattensis", sel_pm)
            self.assertNotIn("Packera glabella", sel_pm)
            with mock.patch.dict(os.environ, {"PLANTMATICS_STAGE2_PURE_MORPH_NEIGHBORS": "0"}, clear=False):
                sel_mm = select_calibrated_complex_neighbors("Packera dubia", aff_file=aff_p, comp_file=comp_p, standardize_fn=lambda s: str(s).strip())
            self.assertIn("Packera glabella", sel_mm)


if __name__ == "__main__":
    unittest.main()
