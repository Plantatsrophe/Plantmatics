#!/usr/bin/env python3
"""Regression tests for genus-wide de-dubia-fication, ss_lin rank-inversion, Zahn-MST disjunction, Schoener D ties, and Stage 6 figure."""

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

from scripts.core.step01_concept_authority_utils import CURATED_LOCUS_CLASSICUS_BY_TAXON
from scripts.tests._r_session import rscript_available, run_warm_r_cmd

_R_MST_PROBE = r"""
source("scripts/analysis/step05_config_geo_utils.R")
source("scripts/analysis/step05_phenology_ecotypes.R")
out_json <- commandArgs(trailingOnly = TRUE)[1L]

df_s <- data.frame(
  catalogNumber = sprintf("S_%02d", 1:35),
  species_standardized = rep("Packera schweinitziana", 35L),
  stateProvince = c(rep("Vermont", 30L), rep("North Carolina", 5L)),
  regional_group = c(rep("Northeastern Highlands", 30L), rep("Blue Ridge", 5L)),
  decimalLatitude = c(seq(43.8, 45.2, length.out = 30L), 36.10, 36.11, 36.09, 36.08, 36.12),
  decimalLongitude = c(seq(-73.0, -71.5, length.out = 30L), -82.11, -82.08, -82.09, -82.07, -82.10),
  stringsAsFactors = FALSE
)
res_s <- compute_geographic_disjunction_audit(df_s)

df_c <- data.frame(
  catalogNumber = sprintf("C_%02d", 1:30),
  species_standardized = rep("Packera aurea", 30L),
  stateProvince = rep("North Carolina", 30L),
  regional_group = rep("Piedmont", 30L),
  decimalLatitude = seq(33.0, 42.0, length.out = 30L),
  decimalLongitude = seq(-82.0, -75.0, length.out = 30L),
  stringsAsFactors = FALSE
)
res_c <- compute_geographic_disjunction_audit(df_c)

jsonlite::write_json(list(
  sch_has_disj = isTRUE(res_s$summary_df$Has_Major_Disjunction[1L]),
  sch_sector = as.character(res_s$summary_df$Disjunction_Sector[1L]),
  sch_zahn = isTRUE(res_s$summary_df$Zahn_Inconsistent[1L]),
  cont_has_disj = isTRUE(res_c$summary_df$Has_Major_Disjunction[1L]),
  cont_sector = as.character(res_c$summary_df$Disjunction_Sector[1L])
), out_json, auto_unbox = TRUE)
"""

_R_STAGE6_PROBE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
source("scripts/figures/theme_packera_pub.R")
source("scripts/analysis/step07_diagnosability_key_utils.R")
source("scripts/figures/step07_diagnosability_figures.R")
source("scripts/figures/step07_diagnosability_single_fig.R")
source("scripts/analysis/step07_lineage_diagnosability.R")
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]; out_png <- args[2L]; out_single_png <- args[3L]

# 1. Verify ss_lin bug fix: core lineage (N=30) beats alphabetically-earlier Allopatric_Disjunct_Sector (N=8)
df_ss <- data.frame(
  catalogNumber = sprintf("SC_%02d", 1:38),
  species_standardized = rep("Packera schweinitziana", 38L),
  decimalLatitude = c(seq(44.0, 46.5, length.out = 30L), seq(36.05, 36.15, length.out = 8L)),
  decimalLongitude = c(seq(-73.0, -70.0, length.out = 30L), seq(-82.15, -82.05, length.out = 8L)),
  biogeographic_sector = c(rep("Continuous_Range", 30L), rep("Southern_Blue_Ridge_Disjunct", 8L)),
  ecotype_regime = rep("Packera schweinitziana", 38L),
  stringsAsFactors = FALSE
)
lin_ss <- assign_stage06_candidate_lineages(df_ss, min_n = 5L)

# 2. Verify dynamic Panel B selects wetland_seepage_index + bio11_temp_coldest_qtr (NOT sand/outcrop!)
set.seed(123L)
n_a <- 24L; n_b <- 24L
df_wet <- data.frame(
  catalogNumber = sprintf("CR_%02d", 1:(n_a + n_b)),
  species_standardized = rep("Packera crawfordii", n_a + n_b),
  decimalLatitude = c(seq(36.5, 39.5, length.out = n_a), seq(42.0, 45.0, length.out = n_b)),
  decimalLongitude = c(seq(-77.5, -75.0, length.out = n_a), seq(-74.0, -71.0, length.out = n_b)),
  is_edaphic_eligible_coord = rep(TRUE, n_a + n_b),
  fine_soil_sand = rnorm(n_a + n_b, 45.0, 12.0),
  lithic_outcrop_index = rnorm(n_a + n_b, 0.01, 0.005),
  wetland_seepage_index = c(rnorm(n_a, 0.85, 0.05), rnorm(n_b, 0.25, 0.05)),
  bio11_temp_coldest_qtr = c(rnorm(n_a, 4.5, 0.8), rnorm(n_b, -7.5, 0.8)),
  PC1 = c(rnorm(n_a, -1.8, 0.4), rnorm(n_b, 1.8, 0.4)),
  PC2 = rnorm(n_a + n_b, 0.0, 0.5),
  aspect_ratio = c(rnorm(n_a, 2.8, 0.2), rnorm(n_b, 1.7, 0.2)),
  solidity = c(rnorm(n_a, 0.88, 0.03), rnorm(n_b, 0.72, 0.03)),
  taxon_reported_cytotypes = rep("2n=46 (2x)", n_a + n_b),
  stringsAsFactors = FALSE
)
lin_w <- c(rep("Sensu_Stricto_Wetland_Seepage_High", n_a), rep("Wetland_Seepage_Low", n_b))
key_w <- build_dichotomous_key_table(df_wet, lin_w)
sep_w <- select_stage06_separating_eco_axes(df_wet, lin_w, key_df = key_w)
oof_w <- run_candidate_lineage_oof_cda(df_wet, lin_w, c("PC1", "PC2", "aspect_ratio", "solidity"))
render_lineage_diagnosability_png(df_wet, lin_w, oof_w, key_w, "Packera crawfordii", out_png, sep_axes_res = sep_w)

# 3. Verify clean regime labels carry zero Coastal_Plain_Sand_Matrix / Piedmont_Upland_Outcrop hardcoding
lbl_clean <- .clean_regime_lbl(c("Ecotype_1_lithic_outcrop_index_Low", "Ecotype_2_lithic_outcrop_index_High"))

# 4. Verify single-lineage (G = 1) Uniform_Single_Species renders 4-panel cohesion plate (e.g., Packera serpenticola)
df_serp <- data.frame(
  catalogNumber = sprintf("SP_%02d", 1:24),
  species_standardized = rep("Packera serpenticola", 24L),
  determiner_tier = c(rep("Tier_1_Gold", 14L), rep("Tier_2_Silver", 10L)),
  is_type_specimen = c(rep(TRUE, 6L), rep(FALSE, 18L)),
  is_edaphic_eligible_coord = rep(TRUE, 24L),
  soil_ca_mg_molar_ratio = rnorm(24L, 0.72, 0.04),
  soil_ultramafic_ni_cr_index = rnorm(24L, 3.95, 0.03),
  PC1 = rnorm(24L, 0.0, 0.1), PC2 = rnorm(24L, 0.0, 0.08),
  blade_length_mm = rnorm(24L, 29.0, 4.0), blade_width_mm = rnorm(24L, 20.0, 3.0),
  aspect_ratio = rnorm(24L, 1.3, 0.15), dissection_index = rnorm(24L, 1.16, 0.05),
  taxon_reported_cytotypes = rep("3x", 24L),
  stringsAsFactors = FALSE
)
serp_eco_ax <- .select_single_lineage_eco_axes(df_serp)
render_lineage_diagnosability_png(df_serp, rep(NA_character_, 24L), list(available = FALSE), data.frame(), "Packera serpenticola", out_single_png)

# 5. Exclusive 1-to-1 basionym assignment, per-lineage IQR key, and NA d_edaph guard in adjudicate_lineage_ranks
df_ex <- data.frame(
  catalogNumber = sprintf("EX_%02d", 1:30),
  species_standardized = rep("Packera dubia", 30L),
  determiner_tier = rep("Tier_1_Gold", 30L),
  decimalLatitude = c(rep(34.5, 10L), rep(32.4, 10L), rep(38.6, 10L)),
  decimalLongitude = c(rep(-81.0, 10L), rep(-86.5, 10L), rep(-76.5, 10L)),
  is_type_specimen = c(TRUE, rep(FALSE, 9L), TRUE, rep(FALSE, 19L)),
  concept_synonymy_status = c("Homotypic_Synonym", rep("", 9L), "Heterotypic_Synonym", rep("", 19L)),
  typified_basionym = c("Senecio tomentosus", rep("", 9L), "Senecio alabamensis", rep("", 19L)),
  nearest_type_niche_basionym = c(rep("", 10L), rep("Senecio alabamensis", 20L)),
  nearest_type_basionym_edaphic_z = c(rep(NA_real_, 10L), rep(0.8, 10L), rep(1.1, 10L)),
  stringsAsFactors = FALSE
)
lin_ex <- list(
  lineage = c(rep("Sensu_Stricto_Lithic", 10L), rep("Southern_Sand", 10L), rep("MidAtlantic_Sand", 10L)),
  ss_lineage = "Sensu_Stricto_Lithic",
  valid_lineages = c("MidAtlantic_Sand", "Sensu_Stricto_Lithic", "Southern_Sand")
)
oof_ex <- list(global_oof_acc = 0.55, recall_by_lin = c(MidAtlantic_Sand = 0.50, Sensu_Stricto_Lithic = 0.60, Southern_Sand = 0.55))
pair_ex <- data.frame(
  lineage_a = c("Sensu_Stricto_Lithic", "Sensu_Stricto_Lithic", "MidAtlantic_Sand"),
  lineage_b = c("Southern_Sand", "MidAtlantic_Sand", "Southern_Sand"),
  d_edaph = c(0.40, NA_real_, NA_real_), min_interlineage_gap_km = c(50.0, 100.0, 150.0), stringsAsFactors = FALSE
)
key_ex <- data.frame(
  trait_name = "aspect_ratio", min_group_n = 10L, has_non_overlapping_iqr = TRUE,
  non_overlapping_pairs = "MidAtlantic_Sand||Southern_Sand", stringsAsFactors = FALSE
)
diag_ex <- adjudicate_lineage_ranks(df_ex, lin_ex, oof_ex, pair_ex, key_ex, "Packera dubia")
rownames(diag_ex) <- diag_ex$candidate_lineage

# 6. Non-circular Stage 6 rank guards: reject Morphotype_K* double-dipping & chance-level soil splits; accept habitat-text corroborated ecotype
df_nc <- data.frame(
  catalogNumber = sprintf("NC_%02d", 1:30), species_standardized = rep("Packera aurea", 30L),
  determiner_tier = rep("Tier_1_Gold", 30L), is_type_specimen = rep(FALSE, 30L),
  habitat_text_class = c(rep("Granitic_Flatrock", 10L), rep("Unclassified", 10L), rep("Coastal_Plain_Sand", 10L)),
  stringsAsFactors = FALSE
)
diag_mfb <- adjudicate_lineage_ranks(
  df_nc[1:20, ], list(lineage = c(rep("Morphotype_K1", 10L), rep("Morphotype_K2", 10L)), ss_lineage = "Morphotype_K1", valid_lineages = c("Morphotype_K1", "Morphotype_K2")),
  list(global_oof_acc = 0.88, recall_by_lin = c(Morphotype_K1 = 0.90, Morphotype_K2 = 0.86)),
  data.frame(lineage_a = "Morphotype_K1", lineage_b = "Morphotype_K2", d_edaph = NA_real_, min_interlineage_gap_km = 0.0, stringsAsFactors = FALSE),
  data.frame(trait_name = "PC1", min_group_n = 10L, has_non_overlapping_iqr = TRUE, non_overlapping_pairs = "Morphotype_K1||Morphotype_K2", stringsAsFactors = FALSE), "Packera aurea"
)
diag_ch <- adjudicate_lineage_ranks(
  df_nc, list(lineage = c(rep("SS_Core", 10L), rep("Noise_Soil", 10L), rep("Corrob_Sand", 10L)), ss_lineage = "SS_Core", valid_lineages = c("SS_Core", "Noise_Soil", "Corrob_Sand")),
  list(global_oof_acc = 0.28, recall_by_lin = c(SS_Core = 0.30, Noise_Soil = 0.25, Corrob_Sand = 0.30)),
  data.frame(lineage_a = c("SS_Core", "SS_Core"), lineage_b = c("Noise_Soil", "Corrob_Sand"), d_edaph = c(0.30, 0.25), min_interlineage_gap_km = c(2.0, 5.0), stringsAsFactors = FALSE),
  data.frame(trait_name = "stolon_bridge_score", min_group_n = 10L, has_non_overlapping_iqr = TRUE, non_overlapping_pairs = "SS_Core||Noise_Soil", stringsAsFactors = FALSE), "Packera aurea"
)
rownames(diag_mfb) <- diag_mfb$candidate_lineage; rownames(diag_ch) <- diag_ch$candidate_lineage

jsonlite::write_json(list(
  ss_lineage = lin_ss$ss_lineage,
  sep_axes = sep_w$axes,
  sep_source = sep_w$source,
  png_exists = file.exists(out_png),
  png_size = if (file.exists(out_png)) as.integer(file.info(out_png)$size) else 0L,
  single_png_exists = file.exists(out_single_png),
  single_png_size = if (file.exists(out_single_png)) as.integer(file.info(out_single_png)$size) else 0L,
  serp_eco_axes = serp_eco_ax,
  lbl_clean = lbl_clean,
  ex_south_bas = as.character(diag_ex["Southern_Sand", "available_basionym"]),
  ex_mid_bas = as.character(diag_ex["MidAtlantic_Sand", "available_basionym"]),
  ex_mid_iqr = isTRUE(diag_ex["MidAtlantic_Sand", "has_non_overlapping_key_trait"]),
  ex_mid_rank = as.character(diag_ex["MidAtlantic_Sand", "recommended_rank"]),
  ex_south_rank = as.character(diag_ex["Southern_Sand", "recommended_rank"]),
  nc_mfb_rank = as.character(diag_mfb["Morphotype_K2", "recommended_rank"]),
  nc_noise_rank = as.character(diag_ch["Noise_Soil", "recommended_rank"]),
  nc_corrob_rank = as.character(diag_ch["Corrob_Sand", "recommended_rank"])
), out_json, auto_unbox = TRUE)
"""


class TestStep07Stage6DynamicDiagnosability(unittest.TestCase):
    """Verify dynamic Stage 6 diagnosability axes, 4-panel PNG rendering, de-dubia-fication, and disjunction gates."""

    def test_zero_hardcoded_dubia_defaults_in_active_stage5_and_stage6(self) -> None:
        self.assertIn("Packera dubia", CURATED_LOCUS_CLASSICUS_BY_TAXON)
        for rel in (
            "scripts/analysis/step07_diagnosability_key_utils.R",
            "scripts/analysis/step07_lineage_diagnosability.R",
            "scripts/figures/step07_diagnosability_figures.R",
            "scripts/figures/step07_diagnosability_single_fig.R",
            "scripts/pipeline/step07_focal_report_writer.py",
            "scripts/analysis/step05_type_niche_utils.R",
        ):
            txt = (PROJECT_ROOT / rel).read_text(encoding="utf-8")
            self.assertNotIn("Coastal_Plain_Sand_Matrix", txt, f"Hardcoded dubia label in {rel}")
            self.assertNotIn("Piedmont_Upland_Outcrop", txt, f"Hardcoded dubia label in {rel}")
            self.assertNotIn("Forty Acre Rock", txt, f"Hardcoded locus classicus in {rel}")
            self.assertNotIn('default = "Packera dubia"', txt, f"Hardcoded dubia CLI default in {rel}")

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_dynamic_axes_ss_lin_fix_and_4panel_png(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            r_p, out_j, out_p, out_sp = tmp / "p4_probe.R", tmp / "p4_out.json", tmp / "fig_s6_crawfordii.png", tmp / "fig_s6_serpenticola.png"
            r_p.write_text(_R_STAGE6_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j), str(out_p), str(out_sp)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=False)
            self.assertEqual(proc.returncode, 0, f"P4 R probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_j.read_text(encoding="utf-8"))
            self.assertEqual(res["ss_lineage"], "Sensu_Stricto_Primary_Range_Core")
            self.assertEqual(res["sep_source"], "ecological_significant")
            self.assertEqual(set(res["sep_axes"]), {"wetland_seepage_index", "bio11_temp_coldest_qtr"})
            self.assertNotIn("fine_soil_sand", res["sep_axes"])
            self.assertNotIn("lithic_outcrop_index", res["sep_axes"])
            self.assertTrue(res["png_exists"])
            self.assertGreater(int(res["png_size"]), 20000)
            self.assertTrue(out_p.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertTrue(res["single_png_exists"])
            self.assertGreater(int(res["single_png_size"]), 20000)
            self.assertTrue(out_sp.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertEqual(res["serp_eco_axes"], ["soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index"])
            self.assertNotIn("Coastal_Plain_Sand_Matrix", res["lbl_clean"])
            self.assertEqual(res["ex_south_bas"], "Senecio alabamensis")
            self.assertEqual(res["ex_mid_bas"], "None_Matched (Untypified_Lineage)")
            self.assertFalse(bool(res["ex_mid_iqr"]))
            self.assertEqual(res["ex_mid_rank"], "Continuous_Intraspecific_Variant")
            self.assertEqual(res["ex_south_rank"], "Ecotype_Pending_Genomics")
            self.assertEqual(res["nc_mfb_rank"], "Continuous_Intraspecific_Variant")
            self.assertEqual(res["nc_noise_rank"], "Continuous_Intraspecific_Variant")
            self.assertEqual(res["nc_corrob_rank"], "Ecotype_Pending_Genomics")

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_schoener_d_2d_handles_zero_iqr_ties(self) -> None:
        """Verify .schoener_d_2d returns finite D in [0, 1] when >= 75% of values are tied (zero IQR)."""
        r_code = (
            'source("scripts/analysis/step07_diagnosability_key_utils.R"); '
            'M <- cbind(c(rep(0, 12), 0.1, 0.2, rep(0, 10), 0.5, 0.8), '
            '           c(rep(5.0, 14), seq(6.0, 8.2, length.out = 12))); '
            'g <- c(rep("A", 14), rep("B", 12)); '
            'd <- .schoener_d_2d(M, g, "A", "B"); '
            'M1 <- matrix(c(rep(0, 10), rep(1, 10)), ncol = 1); '
            'd1 <- .schoener_d_2d(M1, c(rep("A", 10), rep("B", 10)), "A", "B"); '
            'cat(sprintf("D2=%.4f D1=%.4f\\n", d, d1))'
        )
        res = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step07")
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        tokens = dict(tok.split("=") for tok in res.stdout.strip().split() if "=" in tok)
        d2, d1 = float(tokens["D2"]), float(tokens["D1"])
        self.assertTrue(np.isfinite(d2) and 0.0 <= d2 <= 1.0, res.stdout)
        self.assertTrue(np.isfinite(d1) and 0.0 <= d1 <= 1.0, res.stdout)

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_zahn_mst_dynamic_sector_and_continuous_gradient_rejection(self) -> None:
        """Verify Zahn-MST detects real disjunctions with dynamic sectors and rejects continuous gradients."""
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            r_p, out_j = tmp / "mst_probe.R", tmp / "mst_out.json"
            r_p.write_text(_R_MST_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j)], stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"MST R probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_j.read_text(encoding="utf-8"))
            self.assertTrue(res["sch_has_disj"])
            self.assertTrue(res["sch_zahn"])
            self.assertIn("Blue_Ridge", res["sch_sector"])
            self.assertNotIn("Trans_Mississippi", res["sch_sector"])
            self.assertFalse(res["cont_has_disj"])
            self.assertEqual(res["cont_sector"], "Continuous_Range")


if __name__ == "__main__":
    unittest.main()
