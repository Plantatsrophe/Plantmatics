#!/usr/bin/env python3
"""Unit and Warm-R 1-vs-4 parity tests for Historical Slip Parsing, Gabriel Co-Deme Bridge, ICN Priority, and Stage 9 Scalar CDA."""

from __future__ import annotations

import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
from typing import Any, Dict

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.step01_historical_infraspecific_utils import extract_voucher_historical_concept_links
from scripts.data_prep.build_historical_infraspecific_registry import build_genus_historical_registry_from_db
from scripts.pipeline.step07_followup_corpus_utils import collect_delimited_taxa_concepts
from scripts.pipeline.step07_followup_sqlite_supplement import supplement_and_hydrate_tier_a_organs
from scripts.tests._r_session import rscript_available, run_warm_r_cmd
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db

SKIP_R = not rscript_available()


class TestPillar1And5PythonContracts(unittest.TestCase):
    """Fast hermetic tests for Symbiota slip parsing, homonym de-conflation, exsiccatae propagation, and SQLite hydration."""

    def test_full_pipe_symbiota_slip_exsiccatae_propagation_and_homonym_separation(self) -> None:
        with tempfile.TemporaryDirectory(prefix="p1_hist_bridge_") as td:
            db_p = Path(td) / "test.sqlite"
            con = open_cloned_test_db(db_p)
            try:
                con.execute(
                    "INSERT INTO taxon_backbone_profiles (species_standardized, heterotypic_synonyms_json) VALUES (?, ?)",
                    ("Packera aurea", json.dumps([
                        "Senecio aureus var. fastigiatus Chapm.",
                        "Senecio fastigiatus Schwein. ex Elliott",
                    ])),
                )
                con.executemany(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, species_raw, scientificName, "
                    "verbatim_identification_history, identifiedBy, determiner_tier, stateProvince, county, "
                    "exsiccatae_key, is_primary_duplicate, exsiccatae_taxonomic_conflict, qc_status) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    [
                        ("FLAS_82514", "Packera aurea", "Packera aurea", "Packera aurea",
                         "Packera aurea | det. K. Perkins | 2005 | [Ann.:] This is Senecio aureus var. fastigiatus of Chapman's Flora (Ed. 1 & 2) [Det.:] R.B. Channell [Det. date:] Sept. 1956",
                         "K. Perkins", "Tier_3_Bronze", "Florida", "Gadsden", "godfrey_52912_1955-02-28", 0, 0, "PASS"),
                        ("BRIT231528", "Packera aurea", "Packera aurea", "Packera aurea",
                         "", "R.K. Godfrey", "Tier_2_Silver", "Florida", "Gadsden", "godfrey_52912_1955-02-28", 1, 0, "PASS"),
                        ("NC_SCHW_01", "Packera aurea", "Senecio fastigiatus", "Senecio fastigiatus",
                         "", "L.D. Schweinitz", "Tier_2_Silver", "North Carolina", "Forsyth", "schw_101_1822", 1, 0, "PASS"),
                        ("CONFLICT_DUP", "Packera aurea", "Packera aurea", "Packera aurea",
                         "", "Unknown", "Tier_3_Bronze", "Florida", "Gadsden", "godfrey_52912_1955-02-28", 0, 1, "PASS"),
                    ],
                )
                con.commit()
                concepts, vhc_rows = build_genus_historical_registry_from_db(con, workspace_root=Path(td))
            finally:
                con.close()

            by_cid = {c["concept_id"]: c for c in concepts}
            self.assertIn("packera_aurea__fastigiata", by_cid)
            self.assertIn("packera_aurea__fastigiata_schwein", by_cid)
            chap = by_cid["packera_aurea__fastigiata"]
            schw = by_cid["packera_aurea__fastigiata_schwein"]
            self.assertEqual(chap["original_rank"], "var.")
            self.assertEqual(int(chap["publication_year"]), 1860)
            self.assertEqual(chap["locus_classicus_state"], "FL")
            self.assertEqual(schw["original_rank"], "species_basionym")
            self.assertEqual(int(schw["publication_year"]), 1823)
            self.assertEqual(schw["locus_classicus_state"], "NC")

            vhc_by_cat = {r["catalogNumber"]: r for r in vhc_rows}
            self.assertEqual(vhc_by_cat["FLAS_82514"]["concept_id"], "packera_aurea__fastigiata")
            self.assertEqual(int(vhc_by_cat["FLAS_82514"]["annotation_year"]), 1956)
            self.assertEqual(vhc_by_cat["BRIT231528"]["concept_id"], "packera_aurea__fastigiata")
            self.assertEqual(vhc_by_cat["BRIT231528"]["assignment_source"], "Exsiccatae_Duplicate_Propagation")
            self.assertEqual(vhc_by_cat["NC_SCHW_01"]["concept_id"], "packera_aurea__fastigiata_schwein")
            self.assertNotIn("CONFLICT_DUP", vhc_by_cat)

    def test_tier_a_sqlite_supplementation_and_phase_c2_historical_unification(self) -> None:
        with tempfile.TemporaryDirectory(prefix="p5_supp_unify_") as td:
            root = Path(td)
            db_p = root / "test.sqlite"
            con = open_cloned_test_db(db_p)
            try:
                con.executemany(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, stateProvince, county, "
                    "exsiccatae_key, is_primary_duplicate, exsiccatae_taxonomic_conflict, is_calibrated_mm, qc_status) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    [
                        ("BRIT231528", "Packera aurea", "Florida", "Gadsden", "godfrey_52912_1955-02-28", 1, 0, 1, "PASS"),
                        ("FLAS_82514", "Packera aurea", "Florida", "Gadsden", "godfrey_52912_1955-02-28", 0, 0, 1, "PASS"),
                        ("UF_120935", "Packera aurea", "Florida", "Gadsden", "godfrey_73310_1974-03-22", 1, 0, 1, "PASS"),
                    ],
                )
                con.execute(
                    "INSERT INTO plant_individuals (catalogNumber, plant_individual_id, blade_length_mm, stolon_bridge_score, plant_height_cm) "
                    "VALUES ('BRIT231528', 0, 64.0, 0.852, 62.0)"
                )
                con.execute(
                    "INSERT INTO extracted_leaves (catalogNumber, plant_individual_id, leaf_id, blade_length_mm, blade_width_mm, "
                    "aspect_ratio, solidity, basal_cordate_index, contour_xy_json, leaf_zone) "
                    "VALUES ('BRIT231528', 0, 1, 64.0, 52.1, 1.23, 0.94, 0.42, '[]', 'basal')"
                )
                con.commit()
            finally:
                con.close()

            base_df = pd.DataFrame([{"catalogNumber": "BRIT231528", "species_standardized": "Packera aurea", "PC1": float("nan")}])
            supp = supplement_and_hydrate_tier_a_organs(base_df, db_p, target_parents=["Packera aurea"])
            cats = set(supp["catalogNumber"].tolist())
            self.assertEqual(cats, {"BRIT231528", "FLAS_82514", "UF_120935"})
            b_row = supp.loc[supp["catalogNumber"] == "BRIT231528"].iloc[0]
            self.assertAlmostEqual(float(b_row["blade_length_mm"]), 64.0, places=2)
            self.assertAlmostEqual(float(b_row["blade_width_mm"]), 52.1, places=2)
            self.assertAlmostEqual(float(b_row["stolon_bridge_score"]), 0.852, places=3)

            # Verify Phase C2 Resurrect_Historical_Variety unifies as published concept while keeping CoDeme siblings out of anchors
            nov_d = root / "08_novel_taxa_evaluation"
            nov_d.mkdir(parents=True)
            pd.DataFrame([{
                "novel_entity_id": "PACAURFK1", "recommended_rank": "Resurrect_Historical_Variety",
                "target_parent_or_sister": "Packera aurea", "catalog_numbers": "NCU00470035",
                "matched_historical_concept_id": "packera_aurea__fastigiata",
                "matched_historical_basionym": "Senecio aureus var. fastigiatus Chapm.",
                "recommended_packera_comb": "Packera aurea var. fastigiata",
                "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
            }]).to_csv(nov_d / "Novel_Taxa_Consensus_Summary.csv", index=False)
            pd.DataFrame([
                {"novel_entity_id": "PACAURFK1", "catalogNumber": "NCU00470035", "membership_role": "Seed_Query_Voucher"},
                {"novel_entity_id": "PACAURFK1", "catalogNumber": "NCU00457405", "membership_role": "CoDeme_Corroborated_Sibling"},
            ]).to_csv(nov_d / "Novel_Taxa_Voucher_Details.csv", index=False)

            concepts = collect_delimited_taxa_concepts(novel_dir=nov_d, db_path=db_p)
            self.assertEqual(len(concepts), 1)
            c0 = concepts[0]
            self.assertEqual(c0["concept_id"], "packera_aurea__fastigiata")
            self.assertTrue(bool(c0["is_published_name"]))
            self.assertEqual(c0["provenance_novel_entity_id"], "PACAURFK1")
            anc_set = set(c0["anchor_catalog_numbers"].split(";"))
            self.assertIn("NCU00470035", anc_set)
            self.assertNotIn("NCU00457405", anc_set)


_WARM_R_BRIDGE_PROBE = r"""
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]
suppressPackageStartupMessages(library(jsonlite))
source("scripts/analysis/step07_scale_free_spatial_gate.R")
source("scripts/analysis/step07_infraspecific_pu_utils.R")
source("scripts/analysis/step07_infraspecific_unify_utils.R")
source("scripts/analysis/step07_novel_historical_bridge.R")
source("scripts/analysis/step07_novel_entity_consensus.R")
source("scripts/analysis/step07_followup_voucher_recruitment.R")

set.seed(42L)
n_ss <- 40L
# Northern GA / Appalachian parent sensu stricto grid (34.5..38.0 N, -84.5..-80.0 W, ~25 km spacing)
ss_lat <- rep(seq(34.8, 37.8, length.out = 8L), each = 5L) + rnorm(n_ss, 0, 0.04)
ss_lon <- rep(seq(-84.2, -80.4, length.out = 5L), times = 8L) + rnorm(n_ss, 0, 0.04)
df_ss <- data.frame(
  catalogNumber = sprintf("SS_%02d", seq_len(n_ss)), plant_individual_id = 0L,
  institutionCode = "NCU", species_standardized = "Packera aurea",
  determiner_tier = "Tier_2_Silver", stateProvince = "North Carolina", county = sprintf("NC_%02d", seq_len(n_ss)),
  locality = "upland moist woods", regional_group = "Blue Ridge", epa_l4_code = "66d",
  decimalLatitude = ss_lat, decimalLongitude = ss_lon, is_centroid_or_inst_coord = FALSE,
  is_sensitive_locality = FALSE, is_type_specimen = FALSE, type_status = "",
  concept_synonymy_status = "Accepted_Taxon", novel_entity_id = "", exsiccatae_key = sprintf("ss_g_%02d", seq_len(n_ss)),
  exsiccatae_taxonomic_conflict = FALSE, is_primary_duplicate = 1L, is_calibrated_mm = TRUE,
  recordedBy = "Collector A", recordNumber = as.character(seq_len(n_ss)),
  PC1 = rnorm(n_ss, 0.0, 0.55), PC2 = rnorm(n_ss, 0.0, 0.55), PC3 = rnorm(n_ss, 0.0, 0.55),
  blade_length_mm = rnorm(n_ss, 32.0, 4.0), blade_width_mm = rnorm(n_ss, 26.0, 3.5),
  aspect_ratio = rnorm(n_ss, 1.25, 0.12), solidity = rnorm(n_ss, 0.86, 0.03),
  basal_cordate_index = rnorm(n_ss, 0.12, 0.05), stolon_bridge_score = rnorm(n_ss, 0.10, 0.05),
  plant_height_cm = rnorm(n_ss, 36.0, 5.0),
  bio1_temp_mean = rnorm(n_ss, 12.5, 1.0), bio12_precip_annual = rnorm(n_ss, 1300.0, 90.0),
  fine_soil_ph = rnorm(n_ss, 5.6, 0.3), fine_soil_sand = rnorm(n_ss, 42.0, 5.0),
  fine_bedrock_depth_cm = rnorm(n_ss, 110.0, 15.0), elevation_m = rnorm(n_ss, 550.0, 80.0),
  sgmc_lithology_class = "crystalline", surficial_material_class = "Residual_Crystalline_Saprolite",
  is_nwi_wetland = FALSE, nwi_wetland_system = "", nwi_wetland_dist_m = 600.0,
  ssurgo_disk_hydric_prob = 0.05, ssurgo_disk_outcrop_prob = 0.05, is_rock_outcrop = FALSE,
  topo_tpi_100m = 2.0, topo_tpi_30m = 0.5, topo_twi_30m = 6.0,
  doy = round(rnorm(n_ss, 128.0, 7.0)), hopkins_adjusted_doy = round(rnorm(n_ss, 128.0, 6.0)),
  is_active_anthesis = TRUE, geno_quality_pass = TRUE, geno_predicted_taxon = "Packera aurea",
  geno_posterior_prob = 0.99, geno_open_set_rejected = FALSE, nearest_tree_sister_taxon = "Packera aurea",
  coancestry_cluster = "C_AUREA", interspecific_ancestry_q12 = 0.02, is_geno_admixed = FALSE,
  hybrid_generation_class = "Pure_Species", f_branch_max = 0.01, coalescent_gdi = 0.05,
  open_set_novelty_p = 0.65, min_congener_mahal_d2 = 2.5, conformal_prediction_set = "Packera aurea",
  geno_linkage_tier = "G1_Direct_Voucher", voucher_ploidy_level = 2L, cytology_linkage_tier = "C1_Direct",
  stringsAsFactors = FALSE
)

# Allopatric FL Panhandle floodplain cohort (~470 km south of NC grid)
mk_fl <- function(cat, sp, la, lo, cty, exs, prim, pc_ok, fl_doy, g_rej = FALSE, loc = "Little River floodplain", st = "Florida") {
  r <- df_ss[1L, , drop = FALSE]
  r$catalogNumber <- cat; r$species_standardized <- sp; r$stateProvince <- st; r$county <- cty
  r$locality <- loc; r$regional_group <- "Southeastern Plains"; r$epa_l4_code <- "65h"
  r$decimalLatitude <- la; r$decimalLongitude <- lo; r$exsiccatae_key <- exs; r$is_primary_duplicate <- prim
  r$PC1 <- if (pc_ok) 1.55 else NA_real_; r$PC2 <- if (pc_ok) -1.45 else NA_real_; r$PC3 <- if (pc_ok) 1.10 else NA_real_
  r$blade_length_mm <- 40.5; r$blade_width_mm <- 35.0; r$aspect_ratio <- 1.16; r$solidity <- 0.94
  r$basal_cordate_index <- 0.42; r$stolon_bridge_score <- 0.86; r$plant_height_cm <- 68.0
  r$bio1_temp_mean <- 15.2; r$bio12_precip_annual <- 1420.0; r$fine_soil_ph <- 6.0; r$fine_soil_sand <- 50.0
  r$fine_bedrock_depth_cm <- 140.0; r$elevation_m <- 250.0; r$sgmc_lithology_class <- "unconsolidated_alluvial"
  r$surficial_material_class <- "Alluvial_Floodplain"; r$is_nwi_wetland <- TRUE; r$nwi_wetland_system <- "Riverine"
  r$nwi_wetland_dist_m <- 20.0; r$ssurgo_disk_hydric_prob <- 0.85; r$topo_tpi_100m <- -4.0; r$topo_twi_30m <- 14.0
  r$doy <- fl_doy; r$hopkins_adjusted_doy <- NA_real_; r$is_active_anthesis <- is.finite(fl_doy)
  r$geno_quality_pass <- g_rej; r$geno_open_set_rejected <- g_rej; r$coancestry_cluster <- if (g_rej) "C_FL_NOV" else ""
  r$geno_predicted_taxon <- if (g_rej) "Open_Set_Novel_Lineage" else ""; r$coalescent_gdi <- if (g_rej) 0.35 else NA_real_
  r$open_set_novelty_p <- if (pc_ok) 0.09 else NA_real_; r$min_congener_mahal_d2 <- if (pc_ok) 8.5 else NA_real_
  r$conformal_prediction_set <- if (pc_ok) "Packera aurea" else ""; r$voucher_ploidy_level <- NA_integer_
  r$concept_synonymy_status <- if (sp == "Packera sp. nov.") "Putative_Novel_Query" else "Accepted_Taxon"
  r$novel_entity_id <- if (sp == "Packera sp. nov.") "PACAURFK1" else ""
  r
}

df_fl <- rbind(
  mk_fl("NCU00470035", "Packera sp. nov.", 30.5134, -84.5243, "Gadsden", "fuller_101_2024", 1L, TRUE, NA_real_, g_rej = TRUE),
  mk_fl("NCU00457405", "Packera aurea", 30.5135, -84.5243, "Gadsden", "fuller_102_2022", 1L, TRUE, NA_real_),
  mk_fl("NCU00445863", "Packera aurea", 30.4993, -84.3151, "Leon", "fuller_201_2020", 1L, TRUE, NA_real_),
  mk_fl("BRIT231528", "Packera aurea", NA_real_, NA_real_, "Gadsden", "godfrey_52912_1955", 1L, FALSE, 59.0),
  mk_fl("FLAS_82514", "Packera aurea", NA_real_, NA_real_, "Gadsden", "godfrey_52912_1955", 0L, FALSE, 59.0),
  mk_fl("BRIT231529", "Packera aurea", NA_real_, NA_real_, "Gadsden", "godfrey_84055_1991", 1L, TRUE, 69.0),
  mk_fl("UF_160689", "Packera aurea", NA_real_, NA_real_, "Gadsden", "gholson_10281_1983", 1L, TRUE, 84.0, loc = "")
)
# Sympatric query inside NC grid (must NOT sweep distant sympatric parent sheets)
r_sym <- df_ss[1L, , drop = FALSE]
r_sym$catalogNumber <- "SYM_Q1"; r_sym$exsiccatae_key <- "sym_q1_2024"; r_sym$species_standardized <- "Packera sp. nov."; r_sym$concept_synonymy_status <- "Putative_Novel_Query"
r_sym$novel_entity_id <- "SYM_TEST"; r_sym$decimalLatitude <- 36.2; r_sym$decimalLongitude <- -82.2
r_sym$PC1 <- -3.5; r_sym$PC2 <- 3.2; r_sym$open_set_novelty_p <- 0.02; r_sym$conformal_prediction_set <- "NONE"
r_sym$geno_open_set_rejected <- TRUE; r_sym$coancestry_cluster <- "C_SYM"; r_sym$coalescent_gdi <- 0.30
# Sympatric rival congener (Packera obovata) + misidentified parent sheets + Mixed Mount sheet matching FL variety
df_riv <- df_ss[1:8, , drop = FALSE]
df_riv$catalogNumber <- sprintf("RIV_OB_%02d", 1:8); df_riv$species_standardized <- "Packera obovata"
df_riv$stateProvince <- "Florida"; df_riv$county <- "Gadsden"; df_riv$decimalLatitude <- 30.52; df_riv$decimalLongitude <- -84.50
df_riv$PC1 <- -2.2; df_riv$PC2 <- 2.1; df_riv$PC3 <- -1.8; df_riv$aspect_ratio <- 0.85; df_riv$blade_width_mm <- 48.0; df_riv$basal_cordate_index <- -0.35
r_mis1 <- mk_fl("MIS_CDA_OB", "Packera aurea", 30.5136, -84.5242, "Gadsden", "mis_1", 1L, TRUE, 70.0)
r_mis1$PC1 <- -2.1; r_mis1$PC2 <- 2.0; r_mis1$PC3 <- -1.7; r_mis1$aspect_ratio <- 0.86; r_mis1$blade_width_mm <- 47.0; r_mis1$basal_cordate_index <- -0.30
r_mis1$cda_predicted_taxon <- "Packera obovata"; r_mis1$cda_posterior_prob <- 0.94; r_mis1$pf_hgb_predicted_taxon <- "Packera obovata"; r_mis1$pf_lda_predicted_taxon <- "Packera obovata"; r_mis1$bf_prior_free_vs_given <- 45.0
r_mis2 <- r_mis1; r_mis2$catalogNumber <- "MIS_HIDDEN_OB"; r_mis2$exsiccatae_key <- "mis_2"
r_mis2$cda_predicted_taxon <- "Packera aurea"; r_mis2$pf_hgb_predicted_taxon <- ""; r_mis2$pf_lda_predicted_taxon <- ""; r_mis2$bf_prior_free_vs_given <- NA_real_
r_mm <- mk_fl("MIXED_MATCH_FL", "Packera aurea", 30.5050, -84.4200, "Gadsden", "mm_1", 1L, TRUE, 72.0)
r_mm$taxonomic_treatment_subtype <- "Mixed_Herbarium_Mount_Quarantine"
for (dnm in c("cda_predicted_taxon", "pf_hgb_predicted_taxon", "pf_lda_predicted_taxon", "taxonomic_treatment_subtype")) {
  for (obj_nm in c("df_ss", "df_fl", "r_sym", "df_riv", "r_mis1", "r_mis2", "r_mm")) {
    o <- get(obj_nm); if (!(dnm %in% names(o))) { o[[dnm]] <- if (dnm == "taxonomic_treatment_subtype") "Confirmed_Species" else ""; assign(obj_nm, o) }
  }
}
for (dnm in c("cda_posterior_prob", "bf_prior_free_vs_given")) {
  for (obj_nm in c("df_ss", "df_fl", "r_sym", "df_riv", "r_mis1", "r_mis2", "r_mm")) {
    o <- get(obj_nm); if (!(dnm %in% names(o))) { o[[dnm]] <- NA_real_; assign(obj_nm, o) }
  }
}
df_all <- rbind(df_ss, df_fl, r_sym, df_riv, r_mis1, r_mis2, r_mm)
df_all$novel_entity_id[is.na(df_all$novel_entity_id)] <- ""

hc_df <- rbind(
  data.frame(
    concept_id = "packera_aurea__fastigiata_schwein", parent_species = "Packera aurea",
    canonical_concept = "Senecio fastigiatus Schwein. ex Elliott", epithet_key = "fastigiata_schwein",
    original_rank = "species_basionym", concept_eval_tier = "Full_Resurrection_Test",
    basionym_name = "Senecio fastigiatus Schwein. ex Elliott", publication_year = 1823L,
    recommended_packera_var_name = "Senecio fastigiatus Schwein. ex Elliott",
    nomenclatural_action_needed = "Requires_Packera_Comb_Nov_or_Nom_Nov_at_Var_Rank",
    type_catalog_numbers = "", locus_classicus_state = "FL", locus_classicus_counties = "Gadsden",
    locus_classicus_lat = 30.5134, locus_classicus_lon = -84.5243, locus_classicus_radius_km = 55.0,
    protologue_ecoregions = "Southeastern Plains", protologue_substrate = "Alluvial_Floodplain",
    stringsAsFactors = FALSE
  ),
  data.frame(
    concept_id = "packera_aurea__fastigiata", parent_species = "Packera aurea",
    canonical_concept = "Packera aurea var. fastigiata", epithet_key = "fastigiata",
    original_rank = "var.", concept_eval_tier = "Full_Resurrection_Test",
    basionym_name = "Senecio aureus var. fastigiatus Chapm.", publication_year = 1860L,
    recommended_packera_var_name = "Packera aurea var. fastigiata",
    nomenclatural_action_needed = "Requires_Packera_Comb_Nov",
    type_catalog_numbers = "", locus_classicus_state = "FL", locus_classicus_counties = "Gadsden;Leon",
    locus_classicus_lat = 30.5134, locus_classicus_lon = -84.5243, locus_classicus_radius_km = 55.0,
    protologue_ecoregions = "Southeastern Plains", protologue_substrate = "Alluvial_Floodplain",
    stringsAsFactors = FALSE
  )
)
vhc_df <- data.frame(
  catalogNumber = c("FLAS_82514", "BRIT231528"), concept_id = "packera_aurea__fastigiata",
  parent_species = "Packera aurea", assignment_role = "Candidate_Concept",
  assignment_source = c("Historical_Annotation_Slip", "Exsiccatae_Duplicate_Propagation"),
  authority_tier = "Tier_2_Silver", authority_weight = 0.85, annotation_year = 1956L,
  is_nomenclatural_type = 0L, is_superseded_by_specialist = 0L, is_recognized_rival = FALSE,
  stringsAsFactors = FALSE
)

# 1. Stage 6B multi-substrate & Zahn-allopatric county rescue + Hopkins baseline recovery
pu_fl <- build_concept_pu_partition(df_all, hc_df[2L, , drop = FALSE], vhc_df, "Packera aurea")
hop_imp <- impute_locus_classicus_hopkins_doy_r(df_all, pu_fl$idx_cand, hc_df[2L, , drop = FALSE])
b29_i <- which(df_all$catalogNumber == "BRIT231529")

# 2. Phase C2 consensus (1 vs 4 workers bit-exact parity)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
c2_w1 <- evaluate_novel_entity_consensus(df_all, user_q_csv = "", historical_concepts_df = hc_df, vhc_df = vhc_df)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
c2_w4 <- evaluate_novel_entity_consensus(df_all, user_q_csv = "", historical_concepts_df = hc_df, vhc_df = vhc_df)
parity_ok <- identical(c2_w1$entity_summary, c2_w4$entity_summary)
fl_sum <- c2_w1$entity_summary[c2_w1$entity_summary$novel_entity_id == "PACAURFK1", , drop = FALSE]
sym_sum <- c2_w1$entity_summary[c2_w1$entity_summary$novel_entity_id == "SYM_TEST", , drop = FALSE]

# Also verify species-rank ICN Art. 11.2 selects species_basionym FIRST when want_sp = TRUE
sp_icn <- match_novel_entity_to_historical_synonym_r(
  df_all, which(df_all$novel_entity_id == "PACAURFK1"), seq_len(n_ss), "Packera aurea",
  "Recommended_New_Species", hist_concepts_df = hc_df, vhc_df = vhc_df
)

# 3. Stage 9 scalar organ CDA fallback + Zahn-allopatric county promotion + exsiccatae propagation
# Make FLAS_82514 completely unmeasured (0 traits) to prove exsiccatae duplicate propagation from BRIT231528
df_s9 <- df_all
flas_i <- which(df_s9$catalogNumber == "FLAS_82514")
for (mc in c("PC1", "PC2", "PC3", "blade_length_mm", "blade_width_mm", "aspect_ratio", "solidity", "basal_cordate_index", "stolon_bridge_score", "plant_height_cm")) {
  df_s9[[mc]][flas_i] <- NA_real_
}
c_reg <- data.frame(
  concept_id = "packera_aurea__fastigiata", source_stage = "Phase_C2_Historical_Priority",
  target_taxon_label = "Packera aurea var. fastigiata", formal_or_provisional_name = "Packera aurea var. fastigiata",
  parent_species = "Packera aurea", taxonomic_verdict = "Resurrect_Historical_Variety",
  is_published_name = TRUE, anchor_catalog_numbers = "NCU00470035;NCU00457405",
  type_catalog_numbers = "", post_pub_autonym_catalog_numbers = "", entity_cytotype = "",
  protologue_ecoregions = "Southeastern Plains", complex_peer_species = "", stringsAsFactors = FALSE
)
s9_res <- run_followup_voucher_recruitment_r(df_s9, c_reg, rival_vhc_df = vhc_df, seed = 42L)
q9 <- s9_res$annotation_queue
q9_by_cat <- stats::setNames(as.list(as.character(q9$annotation_tier)), as.character(q9$catalogNumber))
q9_stat <- stats::setNames(as.list(as.character(q9$spatial_gate_status)), as.character(q9$catalogNumber))
q9_eoo <- stats::setNames(as.list(as.logical(q9$enter_verified_eoo)), as.character(q9$catalogNumber))

write_json(list(
  pu_rescued_blank_uf = "UF_160689" %in% df_all$catalogNumber[pu_fl$idx_label_topo],
  hopkins_imputed_b29 = is.finite(hop_imp[b29_i]),
  parity_ok = parity_ok,
  fl_rank = as.character(fl_sum$recommended_rank[1L]),
  fl_matched_cid = as.character(fl_sum$matched_historical_concept_id[1L]),
  fl_codeme_n = as.integer(fl_sum$n_codeme_augmented_vouchers[1L]),
  fl_codeme_cats = as.character(fl_sum$codeme_recruited_catalogs[1L]),
  sp_icn_cid = as.character(sp_icn$concept_id),
  sp_icn_rank = as.character(sp_icn$upgraded_rank),
  sym_codeme_n = as.integer(sym_sum$n_codeme_augmented_vouchers[1L]),
  q9_tiers = q9_by_cat,
  q9_stats = q9_stat,
  q9_eoo = q9_eoo,
  q9_reasons = stats::setNames(as.list(as.character(q9$review_reason)), as.character(q9$catalogNumber))
), out_json, auto_unbox = TRUE)
"""


@unittest.skipIf(SKIP_R, "Skipping Warm-R bridge test under fast audit or missing Rscript.")
class TestWarmRGabrielPriorityAndStage9ScalarCDA(unittest.TestCase):
    """End-to-end Warm-R verification of Pillars 2 to 5 with 1-vs-4 worker parity."""

    res: Dict[str, Any] = {}

    @classmethod
    def setUpClass(cls) -> None:
        with tempfile.TemporaryDirectory(prefix="warm_r_nhb_") as td:
            r_p, out_j = Path(td) / "probe_nhb.R", Path(td) / "out.json"
            r_p.write_text(_WARM_R_BRIDGE_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=True)
            if proc.returncode != 0:
                raise AssertionError(f"Warm-R bridge probe failed ({proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
            cls.res = json.loads(out_j.read_text(encoding="utf-8"))

    def test_stage6b_allopatric_topotype_and_hopkins_recovery(self) -> None:
        self.assertTrue(self.res["pu_rescued_blank_uf"])
        self.assertTrue(self.res["hopkins_imputed_b29"])

    def test_phase_c2_gabriel_codeme_icn_rank_first_priority_and_parity(self) -> None:
        self.assertTrue(self.res["parity_ok"])
        self.assertEqual(self.res["fl_rank"], "Resurrect_Historical_Variety")
        # Must select 1860 var. fastigiatus over older 1823 species_basionym at varietal rank (ICN Art. 11.2)
        self.assertEqual(self.res["fl_matched_cid"], "packera_aurea__fastigiata")
        # At species rank, ICN Art. 11.2 selects species_basionym first
        self.assertEqual(self.res["sp_icn_cid"], "packera_aurea__fastigiata_schwein")
        self.assertEqual(self.res["sp_icn_rank"], "Resurrect_Historical_Species")
        self.assertGreaterEqual(int(self.res["fl_codeme_n"]), 4)
        self.assertIn("NCU00445863", str(self.res["fl_codeme_cats"]))
        # Sympatric query inside NC grid must NOT absorb unrelated parent sensu stricto
        self.assertEqual(int(self.res["sym_codeme_n"]), 0)
        # Pillar 8: Misidentified sympatric congeners must NEVER be absorbed into FL Gabriel co-deme
        self.assertNotIn("MIS_CDA_OB", str(self.res["fl_codeme_cats"]))
        self.assertNotIn("MIS_HIDDEN_OB", str(self.res["fl_codeme_cats"]))
        self.assertNotIn("MIXED_MATCH_FL", str(self.res["fl_codeme_cats"]))

    def test_stage9_scalar_cda_zahn_allopatric_county_and_exsiccatae_propagation(self) -> None:
        tiers = self.res["q9_tiers"]
        stats = self.res["q9_stats"]
        eoos = self.res["q9_eoo"]
        # Ungeoreferenced single-leaf BRIT231528 (PC1 = NA, 6 scalar organ traits) -> High Confidence via scalar CDA / slip
        self.assertEqual(tiers.get("BRIT231528"), "High_Confidence_Annotation_Reassign")
        self.assertFalse(bool(eoos.get("BRIT231528")))
        # Ungeoreferenced BRIT231529 & UF_160689 in Zahn-allopatric Gadsden County -> High Confidence (EOO stays FALSE)
        self.assertEqual(tiers.get("BRIT231529"), "High_Confidence_Annotation_Reassign")
        self.assertEqual(stats.get("BRIT231529"), "Allopatric_Anchor_County_Verified")
        self.assertFalse(bool(eoos.get("BRIT231529")))
        # Unmeasured sister duplicate FLAS_82514 (0 traits, is_primary_duplicate = 0) -> Exsiccatae_Duplicate_Propagated
        self.assertEqual(tiers.get("FLAS_82514"), "High_Confidence_Annotation_Reassign")
        # Georeferenced Leon Co. corridor sibling -> High Confidence & enters verified EOO
        self.assertEqual(tiers.get("NCU00445863"), "High_Confidence_Annotation_Reassign")
        self.assertTrue(bool(eoos.get("NCU00445863")))
        # Pillar 8: Infraspecific variety Stage 9 rejects misidentified congeners & caps Mixed Mount at Manual Review
        self.assertNotIn("MIS_CDA_OB", tiers)
        self.assertNotIn("MIS_HIDDEN_OB", tiers)
        self.assertEqual(tiers.get("MIXED_MATCH_FL"), "Candidate_Paratype_Manual_Review")
        self.assertIn("Mixed_Mount_Quarantine_Manual_Review", str(self.res["q9_reasons"].get("MIXED_MATCH_FL", "")))
        self.assertFalse(bool(eoos.get("MIXED_MATCH_FL")))

    def test_phase_c2_historical_priority_slip_label_and_gis_scales(self) -> None:
        from scripts.pipeline.step07_followup_gis_and_export import format_icn_slip_determination_label
        lbl = format_icn_slip_determination_label({
            "concept_id": "packera_aurea__fastigiata",
            "source_stage": "Phase_C2_Historical_Priority",
            "target_taxon_label": "Packera aurea var. fastigiata",
            "formal_or_provisional_name": "Packera aurea var. fastigiata",
            "parent_species": "Packera aurea",
            "taxonomic_verdict": "Resurrect_Historical_Variety",
            "is_published_name": True,
            "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
        })
        self.assertEqual(lbl, "Packera aurea var. fastigiata [comb. nov. ined.]")


if __name__ == "__main__":
    unittest.main()
