#!/usr/bin/env python3
"""Regression tests for P4: genus-wide de-dubia-fication, ss_lin rank-inversion fix, and dynamic 4-panel Stage 6 figure."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.step01_concept_authority_utils import CURATED_LOCUS_CLASSICUS_BY_TAXON
from scripts.tests._r_session import rscript_available, run_warm_r_cmd

_R_STAGE6_PROBE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
source("scripts/figures/theme_packera_pub.R")
source("scripts/analysis/step07_diagnosability_key_utils.R")
source("scripts/figures/step07_diagnosability_figures.R")
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]; out_png <- args[2L]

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

jsonlite::write_json(list(
  ss_lineage = lin_ss$ss_lineage,
  sep_axes = sep_w$axes,
  sep_source = sep_w$source,
  png_exists = file.exists(out_png),
  png_size = if (file.exists(out_png)) as.integer(file.info(out_png)$size) else 0L,
  lbl_clean = lbl_clean
), out_json, auto_unbox = TRUE)
"""


class TestStep07Stage6DynamicDiagnosability(unittest.TestCase):
    """Verify P4 dynamic Stage 6 diagnosability axes, 4-panel PNG rendering, and de-dubia-fication."""

    def test_zero_hardcoded_dubia_defaults_in_active_stage5_and_stage6(self) -> None:
        self.assertIn("Packera dubia", CURATED_LOCUS_CLASSICUS_BY_TAXON)
        for rel in (
            "scripts/analysis/step07_diagnosability_key_utils.R",
            "scripts/analysis/step07_lineage_diagnosability.R",
            "scripts/figures/step07_diagnosability_figures.R",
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
            r_p, out_j, out_p = tmp / "p4_probe.R", tmp / "p4_out.json", tmp / "fig_s6_crawfordii.png"
            r_p.write_text(_R_STAGE6_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j), str(out_p)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=False)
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
            self.assertNotIn("Coastal_Plain_Sand_Matrix", res["lbl_clean"])


if __name__ == "__main__":
    unittest.main()
