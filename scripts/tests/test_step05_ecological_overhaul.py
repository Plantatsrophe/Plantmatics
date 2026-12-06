#!/usr/bin/env python3
"""Regression & contract tests for the Phases 1-3 Ecological Analysis Overhaul."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.data_prep.repair_environmental_cache import _classify_outcrop_row
from scripts.tests._r_session import rscript_available, run_warm_r_cmd

_R_ECO_OVERHAUL_PROBE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
source("scripts/core/db_utils.R")
source("scripts/analysis/step05_config_geo_utils.R")
source("scripts/analysis/step05_layer_hygiene_utils.R")
source("scripts/analysis/edaphic_collinearity_contingency_utils.R")
source("scripts/analysis/edaphic_ssurgo_sda_utils.R")
source("scripts/analysis/edaphic_solus_3dep_utils.R")
source("scripts/analysis/edaphic_fine_grain_utils.R")
source("scripts/analysis/step05_env_raster_extract_utils.R")
source("scripts/analysis/step05_habitat_text_utils.R")
source("scripts/analysis/step05_hypervolume_niche_utils.R")
source("scripts/analysis/step05_famd_ecotype_utils.R")
source("scripts/analysis/step05_spatial_rf_cv_utils.R")
source("scripts/analysis/step07_diagnosability_key_utils.R")

args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]
empty_env_dir <- args[2L]

# 1. Safe SSURGO logical coercion & continuous lithic_outcrop_index
lg_res <- .safe_ssurgo_logical(c("1", "0", "TRUE", "FALSE", "true", NA))
df_loi_in <- data.frame(
  fine_bedrock_depth_cm = c(200.0, 200.0, 200.0),
  fine_cfvo_pct = c(35.0, 2.0, 4.0),
  ssurgo_rock_outcrop_pct = c(40.0, 0.0, 0.0),
  ssurgo_bedrock_depth_cm = c(200.0, 200.0, 200.0),
  stringsAsFactors = FALSE
)
loi_flatrock <- compute_derived_habitat_predictors(df_loi_in, env_dir = empty_env_dir)$lithic_outcrop_index

# 2. Azonal point-mass tie-filter exemption
n_pm <- 100L
X_pm <- cbind(
  fine_bedrock_depth_cm = c(rep(200.0, 86L), seq(0.0, 45.0, length.out = 14L)),
  lithic_outcrop_index = c(rep(0.01, 86L), seq(0.65, 0.98, length.out = 14L)),
  ssurgo_rock_outcrop_pct = c(rep(0.0, 86L), seq(15.0, 85.0, length.out = 14L)),
  nwi_wetland_dist_m = c(rep(0.0, 86L), seq(50.0, 400.0, length.out = 14L)),
  bio1_temp_mean = seq(10.0, 18.0, length.out = n_pm),
  dummy_flat_col = c(rep(5.0, 86L), seq(6.0, 7.0, length.out = 14L))
)
pm_scr <- screen_edaphic_point_mass_columns(X_pm, max_tie_frac = 0.25)

# 3. Zero-leakage herbarium habitat-text parsing (including Savannah, GA city guard)
df_ht <- data.frame(
  catalogNumber = paste0("HT_", 1:7),
  habitat = c(
    "Granite flatrock outcrop depressions in thin soil",
    "Blackland calcareous prairie over chalk",
    "Coastal plain longleaf pine sandhills",
    "Serpentine barren ultramafic talus",
    "Sphagnum bog seepage fen margin",
    "Roadside ditch",
    "Roadside near Savannah, GA, Savannah National Wildlife Refuge"
  ),
  locality = rep("", 7L),
  stringsAsFactors = FALSE
)
ht_cls <- parse_herbarium_habitat_text(df_ht)
df_ht$habitat_text_class <- ht_cls
df_ht$bio1_temp_mean <- seq(12, 18, length.out = 7L)
eco_cands_ht <- discover_candidate_eco_predictors(df_ht, include_pheno = FALSE, min_finite = 2L)

# 3b. SSURGO corestrictions bedrock filter (Natric claypan excluded) & >1000m coarse abstention
nat_agg <- aggregate_ssurgo_tabular_to_points(
  data.frame(gid = 1L, catalogNumber = "NAT1", latitude = 34.77, longitude = -91.20, stringsAsFactors = FALSE),
  data.frame(gid = 1L, mukey = "99", musym = "Lf", muname = "Lafe-Bonn complex, 0 to 1 percent slopes", brockdepmin = NA_real_, aws050wta = 6.0, cokey = "99_1", compname = "Lafe", comppct_r = 65, compkind = "Series", majcompflag = "Yes", taxsuborder = "Alfisols", taxgreatgroup = "Natraqualfs", taxsubgrp = "Glossic Natraqualfs", hzdept_r = 0, hzdepb_r = 15, sandtotal_r = 18, claytotal_r = 22, ph1to1h2o_r = 6.1, om_r = 1.5, cec7_r = 14, resdept_r = 13, reskind = "Natric", stringsAsFactors = FALSE)
)

# 4. Mixed FAMD + mclust single-domain azonal ecotype discovery & rare azonal floor
set.seed(2026L)
n_az <- 12L; n_mx <- 48L; n_tot <- n_az + n_mx
df_az <- data.frame(
  catalogNumber = sprintf("AZ_%03d", seq_len(n_tot)),
  species_standardized = rep("Packera dubia", n_tot),
  longitude = c(rnorm(n_az, -82.5, 0.8), rnorm(n_mx, -81.0, 1.4)),
  latitude = c(rnorm(n_az, 34.4, 0.6), rnorm(n_mx, 33.8, 1.0)),
  bio1_temp_mean = rnorm(n_tot, 16.0, 0.5),
  bio12_precip_annual = rnorm(n_tot, 1280.0, 45.0),
  fine_bedrock_depth_cm = c(rep(0.0, n_az), rnorm(n_mx, 180.0, 12.0)),
  lithic_outcrop_index = c(rnorm(n_az, 0.90, 0.04), rnorm(n_mx, 0.04, 0.02)),
  ssurgo_rock_outcrop_pct = c(rnorm(n_az, 45.0, 8.0), rep(0.0, n_mx)),
  fine_soil_sand = c(rnorm(n_az, 68.0, 4.0), rnorm(n_mx, 74.0, 5.0)),
  fine_soil_ph = c(rnorm(n_az, 5.1, 0.2), rnorm(n_mx, 5.6, 0.2)),
  topo_tri_500m = c(rnorm(n_az, 14.0, 2.0), rnorm(n_mx, 1.8, 0.5)),
  sgmc_lithology_class = c(rep("Granitic_Felsic", n_az), rep("Alluvial_Sand", n_mx)),
  outcrop_class = c(rep("Granitic flatrock", n_az), rep("Non-Outcrop", n_mx)),
  is_edaphic_eligible_coord = c(rep(TRUE, n_tot - 2L), FALSE, FALSE),
  stringsAsFactors = FALSE
)
famd_az <- discover_famd_gmm_ecotypes(
  df_az,
  num_cols = c("bio1_temp_mean", "bio12_precip_annual", "fine_bedrock_depth_cm", "lithic_outcrop_index", "ssurgo_rock_outcrop_pct", "fine_soil_sand", "fine_soil_ph", "topo_tri_500m"),
  cat_cols = c("sgmc_lithology_class", "outcrop_class"),
  min_n_default = 15L, min_n_azonal = 8L, max_k = 5L
)

# 4b. Unimodal null cohort stays K = 1
set.seed(77L)
df_uni <- data.frame(
  longitude = rnorm(50L, -81.0, 1.0), latitude = rnorm(50L, 34.0, 0.8),
  bio1_temp_mean = rnorm(50L, 15.0, 0.8), bio12_precip_annual = rnorm(50L, 1250.0, 60.0),
  fine_soil_ph = rnorm(50L, 5.5, 0.3), fine_soil_sand = rnorm(50L, 55.0, 8.0),
  fine_bedrock_depth_cm = rnorm(50L, 150.0, 15.0),
  stringsAsFactors = FALSE
)
famd_uni <- discover_famd_gmm_ecotypes(
  df_uni,
  num_cols = c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_ph", "fine_soil_sand", "fine_bedrock_depth_cm"),
  cat_cols = character(0), min_n_default = 12L, max_k = 5L
)

# 5. 5D Hypervolume overlap vs 2D compression + Mammola-Cardoso beta decomposition
set.seed(101L)
n_h <- 40L
Z_hv <- rbind(
  cbind(rnorm(n_h, 0, 1.0), rnorm(n_h, 0, 1.0), rnorm(n_h, -3.2, 0.4), rnorm(n_h, 2.5, 0.4), rnorm(n_h, 0, 0.5)),
  cbind(rnorm(n_h, 0, 1.0), rnorm(n_h, 0, 1.0), rnorm(n_h, 3.2, 0.4), rnorm(n_h, -2.5, 0.4), rnorm(n_h, 0, 0.5))
)
hv_res <- compute_nd_hypervolume_overlap(Z_hv[1:n_h, ], Z_hv[(n_h + 1L):(2L * n_h), ], n_mc = 4000L, seed = 42L)

# 6. Zero presence-to-background copying or synthetic noise in non-demo background generator
bg_nodemo <- .generate_accessible_background_env(
  coords_pres = as.matrix(df_az[, c("longitude", "latitude")]),
  X_pres = as.matrix(df_az[, c("bio1_temp_mean", "fine_bedrock_depth_cm")]),
  n_bg = 60L, seed = 42L, env_dir = empty_env_dir, demo = FALSE
)
bg_no_leak_empty <- (ncol(bg_nodemo$X_bg) == 0L) && identical(as.character(bg_nodemo$background_source), "No_Rasters_Unavailable")
famd_cat_stripped <- length(famd_az$metrics$cat_predictors) == 0L

# 7. Narrow-endemic within-range spatial CV & Foliar IBE in K >= 2 mode
set.seed(99L)
n_w1 <- 30L; n_w2 <- 30L; n_ne <- 15L; n_cv <- n_w1 + n_w2 + n_ne
df_cv <- data.frame(
  catalogNumber = sprintf("CV_%03d", seq_len(n_cv)),
  species_standardized = c(rep("Packera aurea", n_w1), rep("Packera anonyma", n_w2), rep("Packera serpenticola", n_ne)),
  determiner_tier = rep("Tier_1_Gold", n_cv),
  is_training_eligible_coord = rep(TRUE, n_cv),
  longitude = c(runif(n_w1, -84, -76), runif(n_w2, -84, -76), rnorm(n_ne, -82.45, 0.02)),
  latitude = c(runif(n_w1, 34, 41), runif(n_w2, 34, 41), rnorm(n_ne, 35.12, 0.02)),
  bio1_temp_mean = c(rnorm(n_w1, 12.0, 1.0), rnorm(n_w2, 16.5, 1.0), rnorm(n_ne, 13.5, 0.3)),
  bio12_precip_annual = c(rnorm(n_w1, 1350, 80), rnorm(n_w2, 1100, 80), rnorm(n_ne, 1850, 40)),
  fine_soil_ph = c(rnorm(n_w1, 6.2, 0.25), rnorm(n_w2, 5.1, 0.25), rnorm(n_ne, 6.9, 0.15)),
  fine_bedrock_depth_cm = c(rnorm(n_w1, 140, 15), rnorm(n_w2, 120, 15), rnorm(n_ne, 15, 5)),
  lithic_outcrop_index = c(rnorm(n_w1, 0.05, 0.02), rnorm(n_w2, 0.12, 0.03), rnorm(n_ne, 0.85, 0.05)),
  PC1 = c(rnorm(n_w1, -2.0, 0.4), rnorm(n_w2, 2.0, 0.4), rnorm(n_ne, 0.1, 0.3)),
  PC2 = c(rnorm(n_w1, 0.5, 0.4), rnorm(n_w2, -0.5, 0.4), rnorm(n_ne, 2.8, 0.3)),
  stringsAsFactors = FALSE
)
srf_cv <- compute_spatial_rf_mems(
  df_cv,
  env_vars = c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_ph", "fine_bedrock_depth_cm", "lithic_outcrop_index"),
  intraspecific_mode = FALSE
)

# 8. Stage 6 Joint Sector x Ecotype Deduplication (>= 85% mutual overlap)
df_dedup <- data.frame(
  catalogNumber = sprintf("DD_%02d", 1:48),
  species_standardized = rep("Packera dubia", 48L),
  decimalLatitude = c(seq(34.0, 34.8, length.out = 12L), seq(32.5, 33.5, length.out = 12L), seq(31.0, 32.0, length.out = 12L), seq(38.0, 39.0, length.out = 12L)),
  decimalLongitude = c(seq(-82.5, -81.5, length.out = 12L), seq(-80.0, -79.0, length.out = 12L), seq(-96.0, -95.0, length.out = 12L), seq(-86.0, -85.0, length.out = 12L)),
  ecotype_regime = c(
    rep("Ecotype_1_Felsic_Lithic_Upland", 12L),
    rep("Ecotype_2_Alluvial_Sandy_Matrix", 12L),
    rep("Ecotype_3_Subhumid_Prairie_Plains", 12L),
    rep("Ecotype_2_Alluvial_Sandy_Matrix", 12L)
  ),
  sensu_stricto_ecotype_regime = rep("Ecotype_1_Felsic_Lithic_Upland", 48L),
  biogeographic_sector = c(
    rep("Continuous_Range", 24L),
    rep("Disjunct_SW_Sector", 12L),
    rep("Disjunct_NW_Sector", 12L)
  ),
  stringsAsFactors = FALSE
)
lin_dd <- assign_stage06_candidate_lineages(df_dedup, min_n = 5L)

# 9. Step 05 dry coastal sand (is_nwi_wetland = 0 despite nearby NWI system) & silty prairie disambiguation
lbl_dry_sand <- generate_descriptive_ecotype_label(data.frame(
  sgmc_lithology_class = "Unconsolidated_Sediments", is_nwi_wetland = 0L, nwi_wetland_system = "Palustrine",
  fine_soil_sand = 76.0, soil_silt_pct = 12.0, elevation_m = 35.0, decimalLongitude = -80.8, decimalLatitude = 32.8
), 1L)
lbl_prairie <- generate_descriptive_ecotype_label(data.frame(
  sgmc_lithology_class = "Unconsolidated_Sediments", is_nwi_wetland = 0L,
  fine_soil_sand = 22.0, soil_silt_pct = 55.0, decimalLongitude = -94.2, decimalLatitude = 35.1
), 2L)
nwi_sys_in_valid <- "nwi_wetland_system" %in% VALID_CATEGORICAL_ECO_PREDICTORS

jsonlite::write_json(list(
  lg_res = as.logical(lg_res),
  loi_flatrock = as.numeric(loi_flatrock),
  pm_kept = as.character(pm_scr),
  ht_cls = as.character(ht_cls),
  ht_leaked = "habitat_text_class" %in% eco_cands_ht,
  nat_is_ro = isTRUE(nat_agg$is_rock_outcrop[1L]),
  nat_bd_na = is.na(nat_agg$ssurgo_bedrock_depth_cm[1L]),
  famd_coarse_na = all(is.na(famd_az$labels[(n_tot - 1L):n_tot])),
  famd_az_k = as.integer(famd_az$k_opt),
  famd_az_oof = as.numeric(if (!is.null(famd_az$metrics$spatial_oof_bal_acc)) famd_az$metrics$spatial_oof_bal_acc else NA_real_),
  famd_az_labels = as.character(unique(stats::na.omit(famd_az$labels))),
  famd_az_min_tab = as.integer(if (any(!is.na(famd_az$labels))) min(table(famd_az$labels)) else 0L),
  famd_uni_k = as.integer(famd_uni$k_opt),
  hv_bc = as.numeric(hv_res$BC_nd),
  hv_sor = as.numeric(hv_res$Sorensen_HV),
  hv_beta_tot = as.numeric(hv_res$HV_Beta_Total),
  hv_beta_repl = as.numeric(hv_res$HV_Beta_Repl),
  hv_beta_rich = as.numeric(hv_res$HV_Beta_Rich),
  bg_no_leak_empty = isTRUE(bg_no_leak_empty),
  famd_cat_stripped = isTRUE(famd_cat_stripped),
  cv_endemic_acc = as.numeric(srf_cv$Endemic_WithinRange_CV_Acc),
  cv_endemic_taxa = as.character(srf_cv$narrow_endemic_taxa),
  cv_has_foliar_ibe = is.data.frame(srf_cv$ibe_summary) && ("Foliar_Morphology_IBE" %in% srf_cv$ibe_summary$Modality),
  dedup_lineages = as.character(lin_dd$valid_lineages),
  lbl_dry_sand = as.character(lbl_dry_sand),
  lbl_prairie = as.character(lbl_prairie),
  nwi_sys_in_valid = isTRUE(nwi_sys_in_valid)
), out_json, auto_unbox = TRUE, na = "null")
"""


class TestStep05EcologicalOverhaul(unittest.TestCase):
    """Verify Phases 1-3 ecological analysis fixes across Python and R."""

    def test_python_ssurgo_repair_classify_outcrop(self) -> None:
        is_o, cls_o = _classify_outcrop_row(
            muname="Rock outcrop-Wake complex", taxsuborder="", taxgreatgroup="",
            sgmc_lith="Felsic_Granitic_Gneiss", ro_pct=42.0, ss_bed=0.0,
            ph=5.2, sand=65.0, cec=8.0,
        )
        self.assertEqual(is_o, 1)
        self.assertEqual(cls_o, "Granitic flatrock")
        is_n, cls_n = _classify_outcrop_row(
            muname="Lakeland sand", taxsuborder="Psamments", taxgreatgroup="Quartzipsamments",
            sgmc_lith="Unconsolidated_Coastal_Plain", ro_pct=0.0, ss_bed=200.0,
            ph=5.5, sand=92.0, cec=3.0,
        )
        self.assertEqual(is_n, 0); self.assertEqual(cls_n, "Non-outcrop matrix")
        is_u, cls_u = _classify_outcrop_row(
            muname="Urban land-Udorthents complex", taxsuborder="", taxgreatgroup="",
            sgmc_lith="Felsic_Granitic_Gneiss", ro_pct=0.0, ss_bed=10.0, ph=5.5, sand=60.0, cec=8.0,
        )
        self.assertEqual((is_u, cls_u), (0, "Non-outcrop matrix"))

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_r_ecological_overhaul_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "eco_overhaul.json"
            empty_env = Path(td) / "empty_env"
            empty_env.mkdir(parents=True, exist_ok=True)
            r_script = Path(td) / "probe.R"
            r_script.write_text(_R_ECO_OVERHAUL_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_script), str(out_json), str(empty_env)], stage_key="step05", cwd=PROJECT_ROOT)
            self.assertEqual(proc.returncode, 0, msg=f"R probe failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
            data = json.loads(out_json.read_text(encoding="utf-8"))

        # 1. Safe logical coercion & continuous lithic outcrop index
        self.assertEqual(data["lg_res"], [True, False, True, False, True, False])
        self.assertGreaterEqual(float(data["loi_flatrock"][0]), 0.85)
        self.assertLessEqual(float(data["loi_flatrock"][1]), 0.10)

        # 2. Azonal point-mass tie-filter exemption
        kept = set(data["pm_kept"])
        self.assertTrue({"fine_bedrock_depth_cm", "lithic_outcrop_index", "ssurgo_rock_outcrop_pct", "nwi_wetland_dist_m"}.issubset(kept))
        self.assertNotIn("dummy_flat_col", kept)

        # 3. Zero-leakage habitat-text parsing, Natric non-bedrock exclusion, & >1000m coarse abstention
        self.assertEqual(data["ht_cls"], ["Granitic_Flatrock", "Calcareous_Glade", "Coastal_Plain_Sand", "Serpentine_Ultramafic", "Wetland_Seep", "Unclassified", "Unclassified"])
        self.assertFalse(bool(data["ht_leaked"]))
        self.assertFalse(bool(data["nat_is_ro"]))
        self.assertTrue(bool(data["nat_bd_na"]))
        self.assertTrue(bool(data["famd_coarse_na"]))

        # 4. Mixed FAMD + mclust azonal discovery & unimodal null conservation
        self.assertEqual(int(data["famd_az_k"]), 2)
        self.assertGreaterEqual(float(data["famd_az_oof"]), 0.70)
        self.assertGreaterEqual(int(data["famd_az_min_tab"]), 8)
        self.assertTrue(all(str(lbl).startswith("Ecotype_") for lbl in data["famd_az_labels"]))
        self.assertEqual(int(data["famd_uni_k"]), 1)

        # 5. 5D hypervolume overlap & Mammola-Cardoso beta decomposition
        self.assertLess(float(data["hv_bc"]), 0.25)
        self.assertLess(float(data["hv_sor"]), 0.25)
        self.assertAlmostEqual(
            float(data["hv_beta_tot"]),
            float(data["hv_beta_repl"]) + float(data["hv_beta_rich"]),
            places=3,
        )
        self.assertGreater(float(data["hv_beta_repl"]), 0.50)

        # 6. Zero presence-copy leakage in non-demo background & categorical stripping in continuous FAMD ecotypes
        self.assertTrue(bool(data["bg_no_leak_empty"]))
        self.assertTrue(bool(data["famd_cat_stripped"]))

        # 7. Narrow-endemic within-range spatial CV & Foliar IBE in K >= 2
        end_taxa = data["cv_endemic_taxa"]
        if isinstance(end_taxa, str):
            end_taxa = [end_taxa]
        self.assertIn("Packera serpenticola", end_taxa)
        self.assertGreaterEqual(float(data["cv_endemic_acc"]), 0.75)
        self.assertTrue(bool(data["cv_has_foliar_ibe"]))

        # 8. Stage 6 Joint Sector x Ecotype Deduplication
        lins = set(data["dedup_lineages"])
        self.assertIn("Sensu_Stricto_Felsic_Lithic_Upland", lins)
        self.assertIn("Alluvial_Sandy_Matrix", lins)
        self.assertIn("Subhumid_Prairie_Plains", lins)
        self.assertNotIn("Disjunct_SW_Sector", lins)
        self.assertIn("Disjunct_NW_Sector", lins)

        # 9. Dry coastal sand vs silty prairie labels & NWI system excluded from valid categorical predictors
        self.assertIn("SE_Atlantic_Deep_Sand", str(data["lbl_dry_sand"]))
        self.assertNotIn("Basin", str(data["lbl_dry_sand"]))
        self.assertIn("Silty_Prairie_Plains", str(data["lbl_prairie"]))
        self.assertFalse(bool(data["nwi_sys_in_valid"]))


if __name__ == "__main__":
    unittest.main()
