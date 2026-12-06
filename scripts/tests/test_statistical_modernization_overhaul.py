#!/usr/bin/env python3
"""Targeted regression & 1-vs-N worker parity suite for the Steps 01 to 07 statistical modernization."""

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

from scripts.analysis import step06_bidirectional_gdi_utils as bgdi
from scripts.tests._r_session import run_warm_r_cmd

SKIP_R_COND = (
    os.environ.get("PLANTMATICS_FAST_AUDIT") == "1"
    or os.environ.get("PACKERA_FAST_AUDIT") == "1"
    or shutil.which("Rscript") is None
)

_WARM_R_MODERNIZATION_PROBE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]
suppressPackageStartupMessages({ library(jsonlite) })

for (f in c(
  "scripts/core/db_utils.R",
  "scripts/morphometrics/authority_weighting_utils.R",
  "scripts/morphometrics/pub_ecoregion_manova_utils.R",
  "scripts/analysis/step05_background_null_utils.R",
  "scripts/analysis/step05_famd_ecotype_utils.R",
  "scripts/analysis/step06_msr_mlpe_utils.R",
  "scripts/analysis/step06_fbranch_quartets.R",
  "scripts/analysis/step07_conformal_cline_utils.R"
)) source(f)

res <- list()

# 1. Step 07: Mondrian conformal, Zapata-Jimenez tolerance, & regime-aware non-clinal step tests
set.seed(202612L)
n_c <- 40L
probs_sep <- rbind(cbind(runif(20L, 0.85, 0.99), runif(20L, 0.01, 0.15)), cbind(runif(20L, 0.01, 0.15), runif(20L, 0.85, 0.99)))
probs_sep <- probs_sep / rowSums(probs_sep); colnames(probs_sep) <- c("LinA", "LinB")
probs_ovl <- matrix(0.5, nrow = n_c, ncol = 2L, dimnames = list(NULL, c("LinA", "LinB"))) + matrix(rnorm(2L * n_c, 0, 0.05), nrow = n_c)
probs_ovl <- pmax(probs_ovl, 0.01); probs_ovl <- probs_ovl / rowSums(probs_ovl)
y_ab <- c(rep("LinA", 20L), rep("LinB", 20L))
cf_sep <- compute_mondrian_conformal_separation_r(probs_sep, y_ab, classes = c("LinA", "LinB"), alpha = 0.10)
cf_ovl <- compute_mondrian_conformal_separation_r(probs_ovl, y_ab, classes = c("LinA", "LinB"), alpha = 0.10)
zj_sep <- compute_zapata_jimenez_multivar_tolerance_r(c(rnorm(20L, -4.0, 0.6), rnorm(20L, 4.0, 0.6)), y_ab, "LinA", "LinB", beta = 0.75, gamma = 0.95)
zj_ovl <- compute_zapata_jimenez_multivar_tolerance_r(c(rnorm(20L, -0.2, 1.0), rnorm(20L, 0.2, 1.0)), y_ab, "LinA", "LinB", beta = 0.75, gamma = 0.95)

lat_allo <- c(seq(33.0, 35.0, length.out = 10L), seq(38.0, 41.0, length.out = 10L))
lon_allo <- c(seq(-82.0, -81.0, length.out = 10L), seq(-78.0, -76.0, length.out = 10L))
g_allo <- c(rep(0L, 10L), rep(1L, 10L))
dm_allo <- sprintf("DM_%02d", seq_len(20L))
y_cline_allo <- seq(-3.0, 4.5, length.out = 20L)
y_step_allo <- c(rnorm(10L, -3.0, 0.15), rnorm(10L, 3.0, 0.15))
cl_allo_cline <- test_regime_aware_non_clinal_step_r(y_cline_allo, g_allo, lat_allo, lon_allo, deme_ids = dm_allo, n_perm = 199L, seed = 42L)
cl_allo_step <- test_regime_aware_non_clinal_step_r(y_step_allo, g_allo, lat_allo, lon_allo, deme_ids = dm_allo, n_perm = 199L, seed = 42L)

lat_para <- c(seq(35.0, 35.4, length.out = 10L), seq(35.5, 35.9, length.out = 10L))
lon_para <- rep(-80.0, 20L) + rnorm(20L, 0, 0.05)
cl_para_step <- test_regime_aware_non_clinal_step_r(y_step_allo, g_allo, lat_para, lon_para, deme_ids = dm_allo, n_perm = 199L, seed = 42L)
cl_para_cline <- test_regime_aware_non_clinal_step_r(seq(-2.0, 2.0, length.out = 20L) + rnorm(20L, 0, 0.02), g_allo, lat_para, lon_para, deme_ids = dm_allo, n_perm = 199L, seed = 42L)

res$step07 <- list(
  cf_sep_rate = as.numeric(cf_sep$global_singleton_rate),
  cf_ovl_rate = as.numeric(cf_ovl$global_singleton_rate),
  zj_sep_disj = isTRUE(zj_sep$disjoint),
  zj_ovl_disj = isTRUE(zj_ovl$disjoint),
  allo_cline_pass = isTRUE(cl_allo_cline$non_clinal_pass),
  allo_step_pass = isTRUE(cl_allo_step$non_clinal_pass),
  allo_step_p = as.numeric(cl_allo_step$non_clinal_step_p),
  para_step_pass = isTRUE(cl_para_step$non_clinal_pass),
  para_cline_pass = isTRUE(cl_para_cline$non_clinal_pass)
)

# 2. Step 06: MLPE GLS node random effects, MSR partial RDA 1-vs-4 parity, & Solis-Lemus level-1 gamma
set.seed(202612L)
m_n <- 14L
lat_g <- seq(34.0, 39.5, length.out = m_n); lon_g <- seq(-83.0, -77.0, length.out = m_n) + rnorm(m_n, 0, 0.4)
eco_g <- cbind(ph = sin(seq(0, 4 * pi, length.out = m_n)) + rnorm(m_n, 0, 0.2), sand = cos(seq(0, 3 * pi, length.out = m_n)))
dg_g <- as.matrix(stats::dist(cbind(lat_g * 0.2, eco_g[, 1L] * 1.5, rnorm(m_n, 0, 0.1))))
ut_g <- upper.tri(dg_g); iu_g <- row(dg_g)[ut_g]; ju_g <- col(dg_g)[ut_g]
node_u <- rnorm(m_n, 0, 1.5); y_mlpe <- 0.6 * scale(as.matrix(stats::dist(lat_g))[ut_g])[, 1L] + node_u[iu_g] + node_u[ju_g] + rnorm(sum(ut_g), 0, 0.3)
mlpe_f <- fit_mlpe_gls_r(cbind(Intercept = 1.0, IBD = scale(as.matrix(stats::dist(lat_g))[ut_g])[, 1L]), y_mlpe, iu_g, ju_g, m_n)

Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
rda_1 <- compute_msr_partial_rda_r(eco_g, lat_g, lon_g, dg_g, min_localities = 10L, n_perm = 99L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
rda_4 <- compute_msr_partial_rda_r(eco_g, lat_g, lon_g, dg_g, min_localities = 10L, n_perm = 99L, seed = 42L)

dos_ret <- cbind(
  matrix(rep(c(1, 1, 0, 0), 65L), nrow = 4L, ncol = 65L),
  matrix(rep(c(1, 0, 1, 0), 27L), nrow = 4L, ncol = 27L),
  matrix(rep(c(1, 0, 0, 1), 8L), nrow = 4L, ncol = 8L)
)
pass_ret <- data.frame(genetic_sample_id = c("QA", "QB", "QC", "QD"), species_standardized = c("TA", "TB", "TC", "TD"), stringsAsFactors = FALSE)
rownames(dos_ret) <- pass_ret$genetic_sample_id
cf_ret <- compute_quartet_concordance_snps2cf(pass_ret, dos_ret)$cf_df

res$step06 <- list(
  mlpe_rho = as.numeric(mlpe_f$rho),
  rda_p_1 = as.numeric(rda_1$msr_p_ibe),
  rda_p_4 = as.numeric(rda_4$msr_p_ibe),
  rda_r2_diff = abs(as.numeric(rda_1$r2_nonspatial) - as.numeric(rda_4$r2_nonspatial)),
  ret_gamma = as.numeric(cf_ret$snaq_gamma_minor[1L]),
  ret_g_p = as.numeric(cf_ret$g_test_p[1L])
)

# 3. Step 05: Zero-leakage continuous ecotypes (SGMC/habitat_text invariant) & accessible-M null 1-vs-4 parity
set.seed(202612L)
n_e <- 44L
df_ec1 <- data.frame(
  catalogNumber = sprintf("EC_%02d", seq_len(n_e)),
  decimalLatitude = c(rnorm(22L, 35.5, 0.3), rnorm(22L, 35.6, 0.3)),
  decimalLongitude = c(rnorm(22L, -82.0, 0.3), rnorm(22L, -81.9, 0.3)),
  fine_soil_ph = c(rnorm(22L, 4.7, 0.2), rnorm(22L, 7.6, 0.2)),
  fine_soil_sand = c(rnorm(22L, 78.0, 3.0), rnorm(22L, 28.0, 3.0)),
  lithic_outcrop_index = c(rnorm(22L, 0.88, 0.05), rnorm(22L, 0.12, 0.05)),
  wetland_seepage_index = c(rnorm(22L, 0.08, 0.03), rnorm(22L, 0.82, 0.05)),
  sgmc_lithology_class = c(rep("Felsic_Granitic_Gneiss", 22L), rep("Carbonate_Calcareous", 22L)),
  habitat_text_class = c(rep("Granitic_Flatrock", 22L), rep("Calcareous_Glade", 22L)),
  outcrop_class = c(rep("Granitic flatrock", 22L), rep("Limestone glade", 22L)),
  stringsAsFactors = FALSE
)
df_ec2 <- df_ec1
df_ec2$sgmc_lithology_class <- rep("Unconsolidated_Sedimentary", n_e)
df_ec2$habitat_text_class <- rep("Unrecorded", n_e)
df_ec2$outcrop_class <- rep("Non-outcrop matrix", n_e)
ec_a <- discover_famd_gmm_ecotypes(df_ec1, c("fine_soil_ph", "fine_soil_sand", "lithic_outcrop_index", "wetland_seepage_index"), cat_cols = c("sgmc_lithology_class", "habitat_text_class", "outcrop_class"), seed = 42L)
ec_b <- discover_famd_gmm_ecotypes(df_ec2, c("fine_soil_ph", "fine_soil_sand", "lithic_outcrop_index", "wetland_seepage_index"), cat_cols = c("sgmc_lithology_class", "habitat_text_class", "outcrop_class"), seed = 42L)

Z_m <- matrix(rnorm(44L * 4L), nrow = 44L, ncol = 4L)
coords_m <- cbind(df_ec1$decimalLongitude, df_ec1$decimalLatitude)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
mn_1 <- run_accessible_m_clustering_null(Z_m, coords_m, g_sel = 2L, obs_delta_icl = 18.0, B = 19L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
mn_4 <- run_accessible_m_clustering_null(Z_m, coords_m, g_sel = 2L, obs_delta_icl = 18.0, B = 19L, seed = 42L)

part_a <- match(as.character(ec_a$labels), unique(as.character(ec_a$labels)))
part_b <- match(as.character(ec_b$labels), unique(as.character(ec_b$labels)))
res$step05 <- list(
  ec_k_a = as.integer(ec_a$k_opt),
  ec_k_b = as.integer(ec_b$k_opt),
  ec_labels_invariant = identical(part_a, part_b),
  m_null_q95_diff = abs(as.numeric(mn_1$delta_icl_q95) - as.numeric(mn_4$delta_icl_q95)),
  m_null_p_diff = abs(as.numeric(mn_1$null_p) - as.numeric(mn_4$null_p))
)

# 4. Step 04: Deflated Horn PA (shadowed hierarchical + 6-PC plateau) & species-conditioned deme-RRPP MANOVA
set.seed(202612L)
X_hier <- cbind(
  PC1 = rnorm(60L, 0, 9.0), PC2 = rnorm(60L, 0, 3.8), PC3 = rnorm(60L, 0, 2.0),
  PC4 = rnorm(60L, 0, 0.5), PC5 = rnorm(60L, 0, 0.5), PC6 = rnorm(60L, 0, 0.5), PC7 = rnorm(60L, 0, 0.5), PC8 = rnorm(60L, 0, 0.5)
)
sel_hier <- suppressMessages(select_morphometric_subspace(X_hier, min_p = 2L, allow_supervised_f = FALSE))
X_plat <- cbind(
  matrix(rnorm(60L * 6L, 0, 4.0), nrow = 60L, ncol = 6L),
  matrix(rnorm(60L * 2L, 0, 0.03), nrow = 60L, ncol = 2L)
)
colnames(X_plat) <- paste0("PC", 1:8)
sel_plat <- suppressMessages(select_morphometric_subspace(X_plat, min_p = 2L, allow_supervised_f = FALSE))

df_man <- data.frame(
  catalogNumber = sprintf("M_%02d", 1:36),
  species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 18L),
  regional_group = rep(c(rep("Blue_Ridge", 9L), rep("Piedmont", 9L)), 2L),
  determiner_tier = "Tier_1_Gold", authority_weight = 2.0, morph_tier_source = "Basal_Rosette",
  is_centroid_or_inst_coord = FALSE, is_type_specimen = FALSE,
  decimalLatitude = rep(c(seq(35.1, 35.9, length.out = 9L), seq(36.1, 36.9, length.out = 9L)), 2L),
  decimalLongitude = rep(c(seq(-82.9, -82.1, length.out = 9L), seq(-79.9, -79.1, length.out = 9L)), 2L),
  PC1 = rep(c(-2.0, 2.0), each = 18L) + rep(c(rep(-1.2, 9L), rep(1.2, 9L)), 2L) + rnorm(36L, 0, 0.25),
  PC2 = rnorm(36L, 0, 0.3), PC3 = rnorm(36L, 0, 0.3),
  stringsAsFactors = FALSE
)
man_out <- run_multivariate_manova_audit(df_man, c("PC1", "PC2", "PC3"), include_gmm_clusters = FALSE)
rg_m <- man_out$group_table[man_out$group_table$grouping_factor == "regional_group", , drop = FALSE]
res$step04 <- list(
  sel_hier = as.character(sel_hier),
  sel_plat = as.character(sel_plat),
  rg_cond = as.character(rg_m$model_conditioning[1L]),
  rg_perm_p = as.numeric(rg_m$perm_p[1L]),
  has_unbiased_d = "mahalanobis_d_unbiased" %in% names(man_out$pairwise_table)
)

jsonlite::write_json(res, out_json, auto_unbox = TRUE, na = "null", digits = 10)
"""


class TestStatisticalModernizationOverhaul(unittest.TestCase):
    """End-to-end verification of modernized Steps 01 to 07 statistical methods and 1-vs-N parity."""

    r_res: Dict[str, Any] = {}

    @classmethod
    def setUpClass(cls) -> None:
        if SKIP_R_COND:
            return
        with tempfile.TemporaryDirectory(prefix="stat_mod_r_") as td:
            tmp = Path(td)
            r_p, out_j = tmp / "probe.R", tmp / "out.json"
            r_p.write_text(_WARM_R_MODERNIZATION_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=True)
            if proc.returncode != 0 or not out_j.is_file():
                raise AssertionError(f"Modernization warm-R probe failed ({proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
            cls.r_res = json.loads(out_j.read_text(encoding="utf-8"))

    def test_01_bottleneck_safe_bidirectional_gdi_governance(self) -> None:
        """Verify tau=0 founder bottleneck -> gdi=0, budding classification, symmetric species, and abstention guards."""
        bn = bgdi.compute_bidirectional_gdi(d_xy=0.010, theta_a=0.001, theta_b=0.010)
        self.assertEqual(bn["tau_net"], 0.0)
        self.assertEqual(bn["gdi_min"], 0.0)
        self.assertEqual(bgdi.classify_budding_aware_gdi(bn["gdi_taxon"], bn["gdi_sister"], bn["theta_ratio_min"]), "Single_Lineage_Oversplit")

        bud = bgdi.compute_bidirectional_gdi(d_xy=0.013, theta_a=0.001, theta_b=0.010)
        self.assertGreaterEqual(bud["gdi_taxon"], 0.70)
        self.assertLess(bud["gdi_sister"], 0.30)
        self.assertEqual(bgdi.classify_budding_aware_gdi(bud["gdi_taxon"], bud["gdi_sister"], bud["theta_ratio_min"]), "Budding_or_Bottleneck_Isolate")

        sym = bgdi.compute_bidirectional_gdi(d_xy=0.030, theta_a=0.010, theta_b=0.010)
        self.assertGreaterEqual(sym["gdi_min"], 0.50)
        self.assertEqual(bgdi.classify_budding_aware_gdi(sym["gdi_taxon"], sym["gdi_sister"], sym["theta_ratio_min"]), "Distinct_Coalescent_Lineage")

        self.assertEqual(bgdi.classify_budding_aware_gdi(0.9, 0.9, 1.0, is_circular_cluster=True), "Undetermined_Circular_Unsupervised_Cluster")
        self.assertEqual(bgdi.classify_budding_aware_gdi(0.9, 0.9, 1.0, is_unphased_polyploid=True), "Undetermined_Unphased_Polyploid")

    @unittest.skipIf(SKIP_R_COND, "Skipping warm-R modernization suite under fast audit or missing Rscript.")
    def test_02_warm_r_conformal_cline_mlpe_msr_zero_leakage_ecotypes_and_horn_pa(self) -> None:
        """Verify Step 04 Horn PA/MANOVA, Step 05 zero-leakage ecotypes/M-null, Step 06 MLPE/MSR/gamma, and Step 07 conformal/clines."""
        s7 = self.r_res["step07"]
        self.assertGreaterEqual(float(s7["cf_sep_rate"]), 0.85)
        self.assertLess(float(s7["cf_ovl_rate"]), 0.50)
        self.assertTrue(bool(s7["zj_sep_disj"]))
        self.assertFalse(bool(s7["zj_ovl_disj"]))
        self.assertFalse(bool(s7["allo_cline_pass"]))
        self.assertTrue(bool(s7["allo_step_pass"]))
        self.assertLess(float(s7["allo_step_p"]), 0.05)
        self.assertTrue(bool(s7["para_step_pass"]))
        self.assertFalse(bool(s7["para_cline_pass"]))

        s6 = self.r_res["step06"]
        self.assertGreater(float(s6["mlpe_rho"]), 0.10)
        self.assertEqual(float(s6["rda_p_1"]), float(s6["rda_p_4"]))
        self.assertLess(float(s6["rda_r2_diff"]), 1e-9)
        self.assertGreater(float(s6["ret_gamma"]), 0.05)
        self.assertLessEqual(float(s6["ret_gamma"]), 0.50)
        self.assertLess(float(s6["ret_g_p"]), 0.01)

        s5 = self.r_res["step05"]
        self.assertGreaterEqual(int(s5["ec_k_a"]), 2)
        self.assertEqual(int(s5["ec_k_a"]), int(s5["ec_k_b"]))
        self.assertTrue(bool(s5["ec_labels_invariant"]))
        self.assertLess(float(s5["m_null_q95_diff"]), 1e-9)
        self.assertLess(float(s5["m_null_p_diff"]), 1e-9)

        s4 = self.r_res["step04"]
        self.assertEqual(s4["sel_hier"], ["PC1", "PC2", "PC3"])
        self.assertEqual(s4["sel_plat"], ["PC1", "PC2", "PC3", "PC4", "PC5", "PC6"])
        self.assertEqual(s4["rg_cond"], "conditioned_on_species")
        self.assertLess(float(s4["rg_perm_p"]), 0.05)
        self.assertTrue(bool(s4["has_unbiased_d"]))


if __name__ == "__main__":
    unittest.main()
