#!/usr/bin/env python3
"""End-to-end Stage 7 regression suite for Packera sp. nov. entity consensus and open-set novel queries."""

from __future__ import annotations

import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.genomics.coalescent.step06_coalescent_delimitation import run_coalescent_delimitation
from plantmatics.core.db.store.db import ensure_pipeline_run, upsert_rows_generic, upsert_vouchers_records
from plantmatics.harvest.curation.step01_novel_entity_utils import (
    assign_novel_entity_ids,
    detect_sympatric_novel_context,
    resolve_novel_population_override,
)
from plantmatics.harvest.curation.step01_novel_query_utils import (
    NOVEL_CONCEPT_STATUS,
    NOVEL_SPECIES_LABEL,
    load_user_query_vouchers,
    route_novel_queries_to_focal_cohort,
)
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
from tests.integration.test_cli_run_pipeline_preflight import _run_preflight_bash


_R_NOVEL_TAXA_PROBE = r"""
if (!exists("standardize_taxon_name", mode = "function")) source("plantmatics/figures/shared/pub_taxon_label_utils.R")
if (!exists(".identify_type_specimen_vec", mode = "function")) source("plantmatics/morphometrics/authority/auth_concept_type_masks.R")
if (!exists("classify_type_plot_tier_r", mode = "function")) source("plantmatics/figures/shared/icn_palette_utils.R")
if (!exists(".build_cytology_fig_subtitle", mode = "function")) source("plantmatics/figures/synth_plates/step07_figures.R")
if (!exists("evaluate_step03_lm3_efa_qc", mode = "function")) source("plantmatics/core/r_bridge/db_r_step03_qc_fetch.R")
if (!exists("compute_mondrian_conformal_osr_p_r", mode = "function")) source("plantmatics/morphometrics/gmm_cda/step04_conformal_osr_utils.R")
if (!exists("render_novel_taxa_consensus_plate_png", mode = "function")) source("plantmatics/figures/synth_plates/step07_novel_taxa_figures.R")
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]; out_png <- args[2L]

# 1. Taxon label preservation + zero Type status on Packera sp. nov.
lbl_nov <- standardize_taxon_name("Packera sp. nov."); lbl_bare <- standardize_taxon_name("Packera sp.")
df_typ <- data.frame(
  catalogNumber = c("NOV_1", "REF_TYPE"), species_standardized = c("Packera sp. nov.", "Packera dubia"),
  concept_synonymy_status = c("Putative_Novel_Query", "Accepted"), type_status = c("HOLOTYPE", "HOLOTYPE"),
  is_type_specimen = c(TRUE, TRUE), determiner_tier = c("Tier_0_Type", "Tier_0_Type"), stringsAsFactors = FALSE
)
t_info <- .identify_type_specimen_vec(df_typ)
t_tier_nov <- classify_type_plot_tier_r(df_typ[1L, , drop = FALSE])
t_tier_ref <- classify_type_plot_tier_r(df_typ[2L, , drop = FALSE])

# 2. Cytology subtitle excludes Putative_Novel_Query placeholder 4x & passive shape rescue on sp. nov.
cyto_sub <- .build_cytology_fig_subtitle(data.frame(
  species_standardized = c("Packera dubia", "Packera sp. nov."), concept_synonymy_status = c("Accepted", "Putative_Novel_Query"),
  inferred_cytotype = c("2x", "4x"), voucher_ploidy_level = c(2, 4), cytology_reproductive_barrier = c(FALSE, FALSE), stringsAsFactors = FALSE
))
qc_res <- evaluate_step03_lm3_efa_qc(data.frame(
  catalogNumber = c("PAR1_OK", "PAR1_CLUMP", "REF_UNCAL"), species_standardized = c("Packera sp. nov.", "Packera sp. nov.", "Packera dubia"),
  concept_synonymy_status = c("Putative_Novel_Query", "Putative_Novel_Query", "Accepted"), lm3_gates_pass = c(1L, 1L, 1L),
  is_crop_clipped = c(0L, 0L, 0L), hole_area_frac = c(0.01, 0.01, 0.01), bilateral_dice = c(0.92, 0.90, 0.92),
  si_a = c(0.08, 0.08, 0.08), n_lamina_components = c(1L, 1L, 1L),
  qc_flag_reason = c("UNCALIBRATED_RULER;DARK_OXIDIZED_BLADE", "UNRESOLVED_CLUMP;UNCALIBRATED_RULER", "UNCALIBRATED_RULER"), stringsAsFactors = FALSE
))

# 3. Conformal prediction sets ("NONE" when empty vs species list when matched)
set.seed(7L)
X_tr <- rbind(matrix(rnorm(60L, 0.0, 0.3), ncol = 3L), matrix(rnorm(60L, 6.0, 0.3), ncol = 3L))
y_tr <- c(rep("Packera dubia", 20L), rep("Packera aurea", 20L)); sp_lv <- c("Packera dubia", "Packera aurea")
S_inv <- diag(1.0 / 0.09, 3L); X_te <- rbind(c(0, 0, 0), c(20, -20, 20))
c_dub <- colMeans(X_tr[1:20, ]); c_aur <- colMeans(X_tr[21:40, ])
d2_ev <- cbind(apply(X_te, 1L, function(v) sum((v - c_dub)^2 / 0.09)), apply(X_te, 1L, function(v) sum((v - c_aur)^2 / 0.09)))
cps_vec <- attr(compute_mondrian_conformal_osr_p_r(d2_ev, X_tr, y_tr, sp_lv, S_inv), "conformal_prediction_set")

# 4. Step 07 open-set novel query CCS / UCS / Match & genomic coancestry exclusivity
nq_out1 <- evaluate_step07_novel_query_vouchers(data.frame(
  catalogNumber = c("Q_CCS", "Q_UCS", "Q_MATCH"), species_standardized = rep("Packera sp. nov.", 3L),
  concept_synonymy_status = rep("Putative_Novel_Query", 3L), min_congener_mahal_d2 = c(28, 22, 2), osr_df = c(5, 5, 5),
  min_congener_taxon = c("Packera aurea", "Packera paupercula", "Packera aurea"), cda_predicted_taxon = c("Packera aurea", "Packera paupercula", "Packera aurea"),
  cda_posterior_prob = c(0.60, 0.55, 0.94), edaphic_z_score = c(3.2, 1.1, 0.5), geno_quality_pass = c(TRUE, FALSE, TRUE),
  geno_predicted_taxon = c("Packera aurea", "", "Packera aurea"), geno_posterior_prob = c(0.55, NA_real_, 0.96), coalescent_gdi = c(0.82, NA_real_, 0.12),
  taxonomic_status_call = rep("Ambiguous", 3L), taxonomic_treatment_broad = rep("Review", 3L), taxonomic_treatment_subtype = rep("Misidentification_Reassign", 3L),
  synthesis_triage_priority = rep("MEDIUM", 3L), synthesis_triage_action = rep("Review", 3L), recommended_determination = rep("Packera aurea", 3L), synthesis_rationale = rep("", 3L), stringsAsFactors = FALSE
))
nq_out2 <- evaluate_step07_novel_query_vouchers(data.frame(
  catalogNumber = c("REF_SER", "Q_EXCL_UCS", "Q_EXCL_CCS", "Q_SHARED_MATCH"), species_standardized = c("Packera serpenticola", rep("Packera sp. nov.", 3L)),
  concept_synonymy_status = c("Accepted", rep("Putative_Novel_Query", 3L)), min_congener_mahal_d2 = c(1, 9, 32, 2.5), open_set_df = rep(10, 4L),
  open_set_novelty_p = c(0.95, 0.55, 0.004, 0.90), min_congener_taxon = c("Packera serpenticola", "Packera paupercula", "Packera aurea", "Packera serpenticola"),
  cda_predicted_taxon = c("Packera serpenticola", "Packera dubia", "Packera aurea", "Packera serpenticola"), cda_posterior_prob = c(0.99, 0.42, 0.65, 0.92),
  edaphic_z_score = c(0.4, 0, 0, 0.6), nearest_type_basionym_edaphic_z = c(0.4, 0.52, 2.45, 0.6), geno_quality_pass = rep(TRUE, 4L),
  geno_predicted_taxon = c("Packera serpenticola", "Packera serpenticola", "Open_Set_Novel_Lineage", "Packera serpenticola"),
  geno_posterior_prob = c(1, 1, NA_real_, 0.98), coancestry_cluster = c("Coanc_Cluster_2", "Coanc_Cluster_6", "Coanc_Cluster_1", "Coanc_Cluster_2"),
  hybrid_generation_class = c("Pure_Parent_1", "Divergent_NonHybrid_Lineage", "Divergent_NonHybrid_Lineage", "Pure_Parent_1"),
  nearest_tree_sister_taxon = c("Packera aurea", "Packera aurea", "Packera aurea", "Packera serpenticola"), geno_open_set_rejected = c(0L, 0L, 1L, 0L),
  taxonomic_status_call = rep("Ambiguous", 4L), taxonomic_treatment_broad = rep("Review", 4L), taxonomic_treatment_subtype = rep("Confirmed_Species", 4L),
  synthesis_triage_priority = rep("MEDIUM", 4L), synthesis_triage_action = rep("Review", 4L), recommended_determination = rep("Packera serpenticola", 4L), synthesis_rationale = rep("", 4L), stringsAsFactors = FALSE
))

# 5. Full 5-stream entity consensus: all 9 entities + zero-drop 0-leaf voucher + non-zero cross-congener edaphic Z
set.seed(11L)
mk_ref <- function(sp, n, lat0, lon0, ph0, sand0, bd0, doy0, pc1, pc2, lith, cyto) {
  data.frame(
    catalogNumber = sprintf("%s_%02d", gsub("[^A-Za-z]", "", sp), seq_len(n)), species_standardized = rep(sp, n),
    concept_synonymy_status = rep("Accepted", n), stateProvince = rep("NC", n), county = rep("Orange", n),
    decimalLatitude = lat0 + rnorm(n, 0, 0.08), decimalLongitude = lon0 + rnorm(n, 0, 0.08),
    coordinateUncertainty = rep(200, n), is_centroid_or_inst_coord = rep(FALSE, n), is_type_specimen = rep(FALSE, n), type_status = rep(NA_character_, n),
    PC1 = rnorm(n, pc1, 0.25), PC2 = rnorm(n, pc2, 0.25), PC3 = rnorm(n, 0, 0.2), solidity = rnorm(n, 0.85, 0.03), dissection_index = rnorm(n, 1.2, 0.1),
    can1 = rnorm(n, pc1, 0.25), can2 = rnorm(n, pc2, 0.25), min_congener_mahal_d2 = rep(2.0, n), min_congener_taxon = rep(sp, n),
    cda_predicted_taxon = rep(sp, n), open_set_novelty_p = rep(0.50, n), open_set_df = rep(5, n), conformal_prediction_set = rep(sp, n),
    fine_soil_ph = rnorm(n, ph0, 0.2), fine_soil_sand = rnorm(n, sand0, 4.0), fine_soil_clay = rnorm(n, 20, 2.0), soil_silt_pct = rnorm(n, 30, 3.0),
    fine_soil_cec = rnorm(n, 12, 1.5), fine_cfvo_pct = rnorm(n, 8, 2.0), fine_bedrock_depth_cm = rnorm(n, bd0, 10), elevation_m = rnorm(n, 200, 30),
    topo_slope_deg = rnorm(n, 5, 1.5), topo_tri_500m = rnorm(n, 10, 2.0), bio1_temp_mean = rnorm(n, 15, 0.5), bio5_max_temp_warmest_month = rnorm(n, 30, 0.5),
    bio6_min_temp_coldest_month = rnorm(n, 1, 0.5), bio12_precip_annual = rnorm(n, 1200, 40), bio15_precip_seasonality = rnorm(n, 15, 2),
    bio18_precip_warmest_qtr = rnorm(n, 320, 15), sgmc_lithology_class = rep(lith, n), habitat_text_class = rep("Matrix_Mesic", n),
    is_rock_outcrop = rep(FALSE, n), is_nwi_wetland = rep(FALSE, n), is_active_anthesis = rep(TRUE, n), hopkins_adjusted_doy = rnorm(n, doy0, 4.0),
    geno_quality_pass = rep(TRUE, n), geno_predicted_taxon = rep(sp, n), nearest_tree_sister_taxon = rep(sp, n), geno_posterior_prob = rep(0.98, n),
    interspecific_ancestry_q12 = rep(0.02, n), f_branch_max = rep(0.01, n), is_geno_admixed = rep(FALSE, n), hybrid_generation_class = rep("Pure_Species", n),
    geno_parent_1 = rep("", n), geno_parent_2 = rep("", n), coancestry_cluster = rep(paste0("CL_", gsub(" ", "_", sp)), n),
    geno_open_set_rejected = rep(FALSE, n), coalescent_gdi = rep(0.15, n), inferred_cytotype = rep(cyto, n), voucher_ploidy_level = rep(2L, n),
    taxon_reported_cytotypes = rep(cyto, n), novel_entity_id = rep("", n), cytology_linkage_tier = rep(NA_character_, n), stringsAsFactors = FALSE
  )
}
ref_df <- rbind(
  mk_ref("Packera aurea", 15L, 35.9, -79.0, 5.2, 40, 140, 110, 0.0, 0.0, "Felsic_Granitic_Gneiss", "2x"),
  mk_ref("Packera paupercula", 15L, 37.0, -83.0, 6.8, 35, 110, 130, 4.0, 3.0, "Carbonate_Calcareous", "2x")
)
ref_df$cauline_dissection_index <- ifelse(ref_df$species_standardized == "Packera aurea", rnorm(nrow(ref_df), 1.3, 0.08), rnorm(nrow(ref_df), 1.9, 0.08))
ref_df$vest_peak_wool_frac <- ifelse(ref_df$species_standardized == "Packera aurea", rnorm(nrow(ref_df), 0.12, 0.02), rnorm(nrow(ref_df), 0.18, 0.02))
ref_df$involucre_height_mm <- ifelse(ref_df$species_standardized == "Packera aurea", rnorm(nrow(ref_df), 6.2, 0.25), rnorm(nrow(ref_df), 5.8, 0.25))
ref_df$is_calibrated_mm <- TRUE
ref_df$infraspecific_taxon <- ifelse(seq_len(nrow(ref_df)) %in% 24:30, "Packera paupercula var. appalachiana", "")
ref_df$PC1[24:30] <- rnorm(7L, 5.8, 0.15); ref_df$PC2[24:30] <- rnorm(7L, 4.6, 0.15)
ref_df$fine_soil_ph[24:30] <- rnorm(7L, 7.2, 0.10); ref_df$fine_bedrock_depth_cm[24:30] <- rnorm(7L, 35.0, 3.0)
mk_nov <- function(cat, eid, lat, lon, has_m, osr_p, cps, ph, bd, lith, anth, doy, has_g, gdi, q12, coanc, cyto, sis, p1 = "", p2 = "", emp_pl = NA_integer_) {
  row <- ref_df[1L, , drop = FALSE]; row$catalogNumber <- cat; row$species_standardized <- "Packera sp. nov."
  row$concept_synonymy_status <- "Putative_Novel_Query"; row$novel_entity_id <- eid; row$decimalLatitude <- lat; row$decimalLongitude <- lon
  row$is_type_specimen <- TRUE; row$type_status <- "HOLOTYPE"
  row$PC1 <- if (!has_m) NA_real_ else if (osr_p < 0.05) 9.5 else 0.05; row$PC2 <- if (!has_m) NA_real_ else if (osr_p < 0.05) -8.5 else -0.05
  row$PC3 <- if (!has_m) NA_real_ else if (osr_p < 0.05) 5.0 else 0.0; row$solidity <- if (!has_m) NA_real_ else if (osr_p < 0.05) 0.45 else 0.85
  row$dissection_index <- if (!has_m) NA_real_ else if (osr_p < 0.05) 3.8 else 1.2; row$can1 <- row$PC1; row$can2 <- row$PC2
  row$min_congener_mahal_d2 <- if (has_m) (if (osr_p < 0.05) 45.0 else 2.2) else NA_real_
  row$min_congener_taxon <- if (has_m) sis else ""; row$cda_predicted_taxon <- if (has_m) sis else ""
  row$open_set_novelty_p <- if (has_m) osr_p else NA_real_; row$conformal_prediction_set <- if (has_m) cps else ""
  row$fine_soil_ph <- ph; row$fine_bedrock_depth_cm <- bd; row$sgmc_lithology_class <- lith; row$is_rock_outcrop <- (bd < 25)
  row$is_active_anthesis <- anth; row$hopkins_adjusted_doy <- doy; row$geno_quality_pass <- has_g
  row$geno_predicted_taxon <- if (has_g && q12 < 0.25 && is.finite(gdi) && gdi > 0.70) "Open_Set_Novel_Lineage" else if (has_g) sis else ""
  row$nearest_tree_sister_taxon <- if (has_g) sis else ""; row$coalescent_gdi <- if (has_g) gdi else NA_real_
  row$interspecific_ancestry_q12 <- if (has_g) q12 else NA_real_; row$is_geno_admixed <- has_g && is.finite(q12) && q12 >= 0.35
  row$hybrid_generation_class <- if (has_g && is.finite(q12) && q12 >= 0.35) "F1_Hybrid" else if (has_g && is.finite(gdi) && gdi > 0.70) "Divergent_NonHybrid_Lineage" else ""
  row$geno_parent_1 <- p1; row$geno_parent_2 <- p2; row$coancestry_cluster <- if (has_g) coanc else ""
  row$geno_open_set_rejected <- has_g && is.finite(gdi) && gdi > 0.70; row$inferred_cytotype <- cyto
  row$voucher_ploidy_level <- as.integer(emp_pl); row$taxon_reported_cytotypes <- ""
  row$cytology_linkage_tier <- if (!is.na(emp_pl)) "C1_Direct_Cytovoucher" else NA_character_
  row$cauline_dissection_index <- NA_real_; row$vest_peak_wool_frac <- NA_real_; row$involucre_height_mm <- NA_real_; row$infraspecific_taxon <- ""
  row
}
nov_rows <- rbind(
  mk_nov("N_SP", "ENT_NEWSP", 30.5, -84.5, TRUE, 0.002, "NONE", 7.8, 12, "Carbonate_Calcareous", TRUE, 70, TRUE, 0.85, 0.04, "CL_EXCL_1", "4x", "Packera aurea"),
  mk_nov("N_PEND", "ENT_PENDDNA", 34.5, -84.0, TRUE, 0.004, "NONE", 8.0, 15, "Ultramafic_Serpentine", TRUE, 75, FALSE, NA_real_, NA_real_, "", "", "Packera aurea"),
  mk_nov("N_HYB", "ENT_HYB", 36.8, -83.1, FALSE, NA_real_, "", 6.7, 105, "Carbonate_Calcareous", FALSE, NA_real_, TRUE, NA_real_, 0.52, "CL_HYB", "3x", "Packera paupercula", "Packera aurea", "Packera paupercula", 3L),
  mk_nov("N_VAR", "ENT_VAR", 35.1, -80.2, TRUE, 0.10, "Packera aurea", 8.1, 10, "Ultramafic_Serpentine", FALSE, NA_real_, TRUE, 0.35, 0.03, "CL_Packera_aurea", "2x", "Packera aurea"),
  mk_nov("N_CON", "ENT_CONSP", 35.8, -79.2, TRUE, 0.55, "Packera aurea", 5.2, 138, "Felsic_Granitic_Gneiss", TRUE, 111, TRUE, 0.08, 0.02, "CL_Packera_aurea", "2x", "Packera aurea"),
  mk_nov("N_PROV", "ENT_PROV", 36.0, -79.5, FALSE, NA_real_, "", 8.2, 12, "Ultramafic_Serpentine", FALSE, NA_real_, FALSE, NA_real_, NA_real_, "", "", "Packera aurea"),
  mk_nov("N_3X", "ENT_3X_CLONE", 36.6, -83.1, FALSE, NA_real_, "", 6.8, 108, "Carbonate_Calcareous", FALSE, NA_real_, TRUE, NA_real_, 0.10, "CL_Packera_paupercula", "3x", "Packera paupercula", "", "", 3L),
  mk_nov("N_INDET", "ENT_INDET_0DIV", 35.7, -79.1, TRUE, 0.12, "Packera aurea", 5.3, 135, "Felsic_Granitic_Gneiss", FALSE, NA_real_, FALSE, NA_real_, NA_real_, "", "", "Packera aurea"),
  mk_nov("N_3PART", "ENT_3PART_0NEST", 35.85, -79.05, TRUE, 0.09, "Packera aurea", 5.35, 136, "Unconsolidated_Sedimentary", FALSE, NA_real_, TRUE, 0.42, 0.05, "CL_Packera_aurea", "2x", "Packera aurea"),
  { u_r <- mk_nov("N_UNSEQ_INT", "ENT_UNSEQ_INT", 35.9, -79.0, TRUE, 0.50, "Packera aurea", 8.0, 15, "Felsic_Granitic_Gneiss", FALSE, NA_real_, FALSE, NA_real_, NA_real_, "", "", "Packera aurea"); u_r$PC1 <- 2.0; u_r$PC2 <- 1.5; u_r }
)
sym_pau <- ref_df[16L, , drop = FALSE]; sym_pau$catalogNumber <- "PAU_SYM_01"; sym_pau$decimalLatitude <- 35.901; sym_pau$decimalLongitude <- -79.001
sym_rare <- sym_pau; sym_rare$catalogNumber <- "MEM_SYM_01"; sym_rare$species_standardized <- "Packera memmingeri"; sym_rare$PC1 <- NA_real_; sym_rare$PC2 <- NA_real_; sym_rare$PC3 <- NA_real_; sym_rare$solidity <- NA_real_; sym_rare$dissection_index <- NA_real_
res <- evaluate_novel_entity_consensus(rbind(ref_df, sym_pau, sym_rare, nov_rows), user_q_csv = "")
es <- res$entity_summary

# 5b. Secondary-organ fallback (unsequenced single-stream cap vs corroborated) & Two-tier Stage 6B variety matching
sec_solo <- mk_nov("N_SEC_SOLO", "ENT_SEC_SOLO", NA_real_, NA_real_, FALSE, NA_real_, "", NA_real_, NA_real_, "", FALSE, NA_real_, FALSE, NA_real_, NA_real_, "", "", "Packera aurea")
sec_solo$cauline_dissection_index <- 4.2; sec_solo$vest_peak_wool_frac <- 0.88; sec_solo$involucre_height_mm <- 11.5
sec_corr <- mk_nov("N_SEC_CORR", "ENT_SEC_CORR", 35.2, -83.2, FALSE, NA_real_, "", 8.1, 10, "Ultramafic_Serpentine", FALSE, NA_real_, FALSE, NA_real_, NA_real_, "", "", "Packera aurea")
sec_corr$cauline_dissection_index <- 4.3; sec_corr$vest_peak_wool_frac <- 0.90; sec_corr$involucre_height_mm <- 11.8
var_cand <- mk_nov("N_VAR_APP", "ENT_VAR_APP", 37.05, -83.05, TRUE, 0.35, "Packera paupercula", 7.2, 35, "Carbonate_Calcareous", TRUE, 130, FALSE, NA_real_, NA_real_, "", "", "Packera paupercula")
var_cand$PC1 <- 5.82; var_cand$PC2 <- 4.58; var_cand$solidity <- 0.85; var_cand$dissection_index <- 1.2
s6b_df <- data.frame(parent_species = "Packera paupercula", historical_taxon = "Packera paupercula var. appalachiana", audit_verdict = "Retain_Recognized_Variety", catalogNumber = ref_df$catalogNumber[24:30], stringsAsFactors = FALSE)
cmp_df <- data.frame(species_standardized = c("Packera aurea", "Packera paupercula"), consensus_complex_id = c(1L, 1L), silhouette_width = c(0.42, 0.48), stringsAsFactors = FALSE)
res_c2 <- evaluate_novel_entity_consensus(rbind(ref_df, sec_solo, sec_corr, var_cand), user_q_csv = "", stage6b_varieties_df = s6b_df, complex_peers_df = cmp_df)
es_c2 <- res_c2$entity_summary; rownames(es_c2) <- es_c2$novel_entity_id
if (!identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", ""), "1")) {
  render_novel_taxa_consensus_plate_png(ref_df, res$voucher_details, es, out_png = out_png)
}
p_c <- .build_novel_panel_c_grid(es); pc_x_lbls <- p_c$scales$get_scales("x")$labels

ranks <- stats::setNames(as.character(es$recommended_rank), as.character(es$novel_entity_id))
ed_zs <- stats::setNames(as.numeric(es$edaphic_z_vs_sister), as.character(es$novel_entity_id))
morph_st <- stats::setNames(as.character(es$stream_morphology), as.character(es$novel_entity_id))
cyto_st <- stats::setNames(as.character(es$stream_cytology), as.character(es$novel_entity_id))
eval_cnt <- stats::setNames(as.integer(es$n_evaluable_streams), as.character(es$novel_entity_id))

jsonlite::write_json(list(
  lbl_nov = as.character(lbl_nov), lbl_bare_is_na = is.na(lbl_bare),
  nov_is_type = isTRUE(t_info$is_type_specimen[1L]), ref_is_type = isTRUE(t_info$is_type_specimen[2L]),
  nov_plot_tier = as.character(t_tier_nov[1L]), ref_plot_tier = as.character(t_tier_ref[1L]),
  cyto_sub = as.character(cyto_sub), qc_par1_ok = isTRUE(qc_res[1L]), qc_par1_clump = isTRUE(qc_res[2L]), qc_ref_uncal = isTRUE(qc_res[3L]),
  cps_match = as.character(cps_vec[1L]), cps_novel = as.character(cps_vec[2L]),
  nq1 = as.list(stats::setNames(nq_out1$taxonomic_treatment_subtype, nq_out1$catalogNumber)),
  nq2_sub = as.list(stats::setNames(nq_out2$taxonomic_treatment_subtype, nq_out2$catalogNumber)),
  nq2_act = as.list(stats::setNames(nq_out2$synthesis_triage_action, nq_out2$catalogNumber)),
  n_entities = nrow(es), n_vouchers = nrow(res$voucher_details), nov_types_any = any(as.logical(res$voucher_details$is_type_specimen)),
  ranks = as.list(ranks), ed_z_newsp = unname(ed_zs["ENT_NEWSP"]), morph_hyb = unname(morph_st["ENT_HYB"]),
  cyto_uncounted_missing = all(cyto_st[c("ENT_NEWSP", "ENT_VAR", "ENT_CONSP")] == "MISSING"),
  eval_hyb = unname(eval_cnt["ENT_HYB"]), eval_prov = unname(eval_cnt["ENT_PROV"]),
  panel_c_x_labels = as.character(pc_x_lbls), png_exists = file.exists(out_png) && file.info(out_png)$size > 10000L,
  sec_solo_tier = as.character(es_c2["ENT_SEC_SOLO", "morph_evidence_tier"]),
  sec_solo_rank = as.character(es_c2["ENT_SEC_SOLO", "recommended_rank"]),
  sec_corr_rank = as.character(es_c2["ENT_SEC_CORR", "recommended_rank"]),
  var_match_rank = as.character(es_c2["ENT_VAR_APP", "recommended_rank"]),
  var_match_name = as.character(es_c2["ENT_VAR_APP", "matched_confirmed_variety"]),
  var_loc_set = as.character(es_c2["ENT_VAR_APP", "local_complex_conformal_set"])
), out_json, auto_unbox = TRUE)
"""


class TestStep07NovelTaxaConsensus(unittest.TestCase):
    """Comprehensive verification for Packera sp. nov. entity routing, coalescent guards, and 5-stream consensus."""

    def test_val1_val2_separation_zero_geo_merging_and_sympatry_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp)
            uq_path = ws / "data" / "taxonomy" / "user_query_vouchers.csv"
            uq_path.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "NCU00445867", "population_id": "PACPAUVAL1", "nearest_reference_taxon_hint": "Packera paupercula"},
                {"catalogNumber": "NCU00445858", "population_id": "PACMILVAL1", "nearest_reference_taxon_hint": "Packera millefolia"},
                {"catalogNumber": "NCU00445611", "population_id": "NCU00445611+5855", "nearest_reference_taxon_hint": "Packera paupercula"},
                {"catalogNumber": "NCU00445855", "population_id": "NCU00445611+5855", "nearest_reference_taxon_hint": "Packera paupercula"},
            ]).to_csv(uq_path, index=False)

            uq_map = load_user_query_vouchers(ws)
            self.assertEqual((resolve_novel_population_override("NCU00445867", uq_map), resolve_novel_population_override("NCU00445858", uq_map)), ("PACPAUVAL1", "PACMILVAL1"))
            df = pd.DataFrame([
                {"catalogNumber": "NCU00445867", "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "decimalLatitude": 36.680, "decimalLongitude": -83.140},
                {"catalogNumber": "NCU00445858", "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "decimalLatitude": 36.680, "decimalLongitude": -83.140},
                {"catalogNumber": "NCU00441996", "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "decimalLatitude": 35.610, "decimalLongitude": -81.720},
                {"catalogNumber": "NCU00441997", "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "decimalLatitude": 35.610, "decimalLongitude": -81.720},
                {"catalogNumber": "NCU00445611", "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "decimalLatitude": 34.870, "decimalLongitude": -85.150},
                {"catalogNumber": "NCU00445855", "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "decimalLatitude": 34.872, "decimalLongitude": -85.152},
                {"catalogNumber": "REF_JOE", "species_standardized": "Packera anonyma", "concept_synonymy_status": "Accepted", "decimalLatitude": 35.611, "decimalLongitude": -81.721},
            ])
            df = detect_sympatric_novel_context(assign_novel_entity_ids(df, workspace_root=ws), max_km=5.0, workspace_root=ws)
            eids, sym = dict(zip(df["catalogNumber"], df["novel_entity_id"])), dict(zip(df["catalogNumber"], df["sympatric_context_flag"]))
            self.assertEqual((eids["NCU00441996"], eids["NCU00441997"], eids["NCU00445867"], eids["NCU00445858"], eids["NCU00445611"], eids["NCU00445855"]),
                             ("NCU00441996", "NCU00441997", "PACPAUVAL1", "PACMILVAL1", "NCU00445611+5855", "NCU00445611+5855"))
            self.assertTrue(sym["NCU00441996"] and sym["NCU00441997"] and sym["NCU00445867"] and sym["NCU00445858"] and not sym["NCU00445611"])

    def test_intraspecific_preflight_excludes_sp_nov_and_run_id_scoped_routing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve(); root_data = ws / "root_data"; run_dir = ws / "runs" / "dubia_05_monographer_gold_audit"
            (run_dir / "data" / "tables").mkdir(parents=True, exist_ok=True); db_path = root_data / "plantmatics.sqlite"
            conn = open_cloned_test_db(db_path)
            try:
                upsert_vouchers_records(conn, [
                    {"catalogNumber": "DUB_1", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "decimalLatitude": 33.8, "decimalLongitude": -84.1, "stateProvince": "GA"},
                    {"catalogNumber": "NOV_1", "scientificName": NOVEL_SPECIES_LABEL, "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "determiner_tier": "Tier_2_Silver", "decimalLatitude": 30.5, "decimalLongitude": -84.5, "stateProvince": "FL"},
                ])
                ensure_pipeline_run(conn, run_id="stale_old_run"); ensure_pipeline_run(conn, run_id="current_clean_run")
                upsert_rows_generic(conn, "genomic_samples", [{"genetic_sample_id": "G_NOV_1", "catalogNumber": "NOV_1", "species_standardized": NOVEL_SPECIES_LABEL, "is_putative_novel_or_hybrid_query": 1, "geno_quality_pass": 1}], ("genetic_sample_id",))
                upsert_rows_generic(conn, "genetic_lineage_assignments", [{"run_id": "stale_old_run", "genetic_sample_id": "G_NOV_1", "catalogNumber": "NOV_1", "geno_predicted_taxon": "Packera dubia", "nearest_tree_sister_taxon": "Packera dubia"}], ("run_id", "genetic_sample_id"))
            finally:
                conn.close()

            df_q = pd.DataFrame([
                {"catalogNumber": "DUB_1", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold"},
                {"catalogNumber": "NOV_1", "scientificName": NOVEL_SPECIES_LABEL, "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "determiner_tier": "Tier_2_Silver"},
            ])
            self.assertNotIn("NOV_1", set(route_novel_queries_to_focal_cohort(df_q, focal_taxon="Packera dubia", workspace_root=ws, db_path=db_path, source_run_id="current_clean_run")["catalogNumber"]))
            self.assertIn("NOV_1", set(route_novel_queries_to_focal_cohort(df_q, focal_taxon="Packera dubia", workspace_root=ws, db_path=db_path, source_run_id="stale_old_run")["catalogNumber"]))
            df_q.to_csv(run_dir / "data" / "tables" / "curated_vouchers.csv", index=False)
            _run_preflight_bash(run_dir, root_data, {"FOCAL_TAXON": "Packera dubia", "INTRASPECIFIC_MODE": "true", "GOLD_ONLY": "true", "EXCLUDE_MISIDENTIFIED": "false", "REUSE_CANONICAL_DATA": "false", "PLANTMATICS_INCLUDE_NOVEL_QUERIES": "0"}, check=True)
            self.assertEqual(set(pd.read_csv(run_dir / "data" / "tables" / "curated_vouchers.csv")["catalogNumber"]), {"DUB_1"})

    def test_step06_coalescent_single_individual_guard_and_sister_theta_proxy(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp); rng = np.random.default_rng(123); loci = [f"L{i:03d}" for i in range(60)]
            p_base = rng.choice([0.0, 2.0], size=60)
            p_pau = np.clip(p_base[None, :] + rng.choice([0.0, 0.0, 0.0, 1.0], size=(4, 60)), 0.0, 2.0)
            v1_vec = np.where(np.arange(60) < 18, 2.0 - p_base, p_base); v2_vec = np.where(np.arange(60) >= 35, 2.0 - p_base, p_base)
            dos = pd.DataFrame(np.vstack([p_pau, v1_vec, v1_vec, v2_vec]), columns=loci)
            dos.insert(0, "genetic_sample_id", ["PAU1", "PAU2", "PAU3", "PAU4", "V1M", "V1P", "V2M"])
            dos_path, parsed_path = td / "dosage.tsv", td / "parsed.csv"
            dos.to_csv(dos_path, sep="\t", index=False)
            pd.DataFrame([
                *[{"genetic_sample_id": f"PAU{i}", "species_standardized": "Packera paupercula", "population_id": f"P{i}", "replicate_pair_id": "", "geno_quality_pass": True, "inferred_cytotype": "2x"} for i in range(1, 5)],
                {"genetic_sample_id": "V1M", "species_standardized": NOVEL_SPECIES_LABEL, "population_id": "VAL1", "replicate_pair_id": "REP_V1", "geno_quality_pass": True, "inferred_cytotype": "4x"},
                {"genetic_sample_id": "V1P", "species_standardized": NOVEL_SPECIES_LABEL, "population_id": "VAL1", "replicate_pair_id": "REP_V1", "geno_quality_pass": True, "inferred_cytotype": "4x"},
                {"genetic_sample_id": "V2M", "species_standardized": NOVEL_SPECIES_LABEL, "population_id": "VAL2", "replicate_pair_id": "", "geno_quality_pass": True, "inferred_cytotype": "3x"},
            ]).to_csv(parsed_path, index=False)
            old_skip = os.environ.get("PLANTMATICS_SKIP_BPP"); os.environ["PLANTMATICS_SKIP_BPP"] = "1"
            try:
                run_coalescent_delimitation(genomics_dir=td, out_dir=td / "out", parsed_samples_csv=parsed_path, dosage_tsv=dos_path, n_boot=25)
            finally:
                os.environ.pop("PLANTMATICS_SKIP_BPP", None) if old_skip is None else os.environ.__setitem__("PLANTMATICS_SKIP_BPP", old_skip)
            by_tx = {r["taxon"]: r for _, r in pd.read_csv(td / "out" / "coalescent_gdi_delimitation.csv").iterrows()}
            for key in ("Packera sp. nov._VAL1", "Packera sp. nov._VAL2"):
                row = by_tx[key]
                self.assertTrue(pd.isna(row["coalescent_gdi"]) and row["gdi_classification"] == "Undetermined_Single_Individual" and row["nearest_sister_taxon"] == "Packera paupercula")
                self.assertTrue(np.isfinite(row["sister_theta_gdi_proxy"]) and row["sister_theta_gdi_proxy"] > 0.0 and np.isfinite(row["dxy_to_sister_theta_ratio"]) and row["dxy_to_sister_theta_ratio"] > 0.0)

    def test_r_novel_entity_consensus_open_set_queries_and_plate(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript unavailable or fast audit active")
        with tempfile.TemporaryDirectory() as tmp:
            out_json, out_png, r_p = Path(tmp) / "probe.json", Path(tmp) / "plate.png", Path(tmp) / "probe.R"
            r_p.write_text(_R_NOVEL_TAXA_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_json), str(out_png)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=not figures_enabled())
            self.assertEqual(proc.returncode, 0, f"R novel taxa probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual((res["lbl_nov"], res["lbl_bare_is_na"], res["nov_is_type"], res["ref_is_type"]), ("Packera sp. nov.", True, False, True))
            self.assertEqual((res["nov_plot_tier"], res["ref_plot_tier"]), ("None", "Confirmed_Type_Control"))
            self.assertNotIn("4x", res["cyto_sub"])
            self.assertEqual((res["qc_par1_ok"], res["qc_par1_clump"], res["qc_ref_uncal"]), (True, False, False))
            self.assertTrue("Packera dubia" in res["cps_match"] and res["cps_novel"] == "NONE")
            self.assertEqual((res["nq1"]["Q_CCS"], res["nq1"]["Q_UCS"], res["nq1"]["Q_MATCH"]), ("Candidate_Novel_Species_CCS", "Unconfirmed_Candidate_Species_UCS", "Conspecific_Morphological_Match"))
            self.assertEqual((res["nq2_sub"]["Q_EXCL_UCS"], res["nq2_act"]["Q_EXCL_UCS"], res["nq2_sub"]["Q_EXCL_CCS"], res["nq2_sub"]["Q_SHARED_MATCH"]),
                             ("Unconfirmed_Candidate_Species_UCS", "Evaluate_OpenSet_Genomic_Divergent_UCS", "Candidate_Novel_Species_CCS", "Conspecific_Morphological_Match"))
            self.assertEqual((res["n_entities"], res["n_vouchers"], res["nov_types_any"], res["morph_hyb"], res["cyto_uncounted_missing"], res["eval_hyb"], res["eval_prov"]),
                             (10, 10, False, "MISSING", True, 3, 1))
            self.assertGreater(res["ed_z_newsp"], 2.0)
            ranks = res["ranks"]
            for k, exp in (
                ("ENT_NEWSP", "Recommended_New_Species"), ("ENT_PENDDNA", "Candidate_New_Species_Pending_DNA"),
                ("ENT_HYB", "Recommended_Hybrid_or_Allopolyploid"), ("ENT_VAR", "Recommended_Infraspecific_Variety"),
                ("ENT_CONSP", "Conspecific_Synonym"), ("ENT_PROV", "Provisional_Single_Stream_Pending_Evidence"),
                ("ENT_3X_CLONE", "Putative_Triploid_Clone_or_Hybrid"), ("ENT_INDET_0DIV", "Indeterminate_Pending_Sampling"),
                ("ENT_3PART_0NEST", "Indeterminate_Pending_Sampling"),
                ("ENT_UNSEQ_INT", "Recommended_Infraspecific_Variety"),
            ):
                self.assertEqual(ranks[k], exp, f"Unexpected rank for {k}")
            self.assertEqual(res["panel_c_x_labels"], ["1. Morph", "2. Eco", "3. Pheno", "4. Geno", "5. Taxonomic Call & Parent/Sister"])
            self.assertEqual((res["sec_solo_tier"], res["sec_solo_rank"], res["sec_corr_rank"]), ("SECONDARY_ORGAN_ONLY", "Provisional_Single_Stream_Pending_Evidence", "Candidate_New_Species_Pending_DNA"))
            self.assertEqual((res["var_match_rank"], res["var_match_name"]), ("Matches_Confirmed_Variety", "Packera paupercula var. appalachiana"))
            self.assertIn("Packera paupercula", str(res["var_loc_set"]))
            if figures_enabled():
                self.assertTrue(res["png_exists"])


if __name__ == "__main__":
    unittest.main()
