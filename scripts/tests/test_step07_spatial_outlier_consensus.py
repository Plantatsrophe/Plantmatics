#!/usr/bin/env python3
"""Regression tests for species-adaptive spatial outlier detection and 4-block consensus (zero Tier_1_Gold exemption)."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.tests._r_session import rscript_available, run_warm_r_cmd

_R_PROBE = r"""
source("scripts/morphometrics/authority_weighting_utils.R")
source("scripts/analysis/step07_spatial_outlier_utils.R")
out_json <- commandArgs(trailingOnly = TRUE)[1L]

# 1. Tier_1_Gold Quebec outlier in a Mid-Atlantic/Plains P. pseudaurea cohort MUST be flagged and quarantined
set.seed(42L)
n_core <- 20L
df_pseu <- data.frame(
  catalogNumber = c(sprintf("PS_%02d", 1:n_core), "PS_QC_GOLD", "PS_TYPE_OUT"),
  exsiccatae_key = c(sprintf("k_%02d", 1:n_core), "k_qc", "k_type"),
  species_standardized = rep("Packera pseudaurea", n_core + 2L),
  determiner_tier = c(rep("Tier_1_Gold", n_core + 1L), "Tier_0_Type"),
  type_status = c(rep("none", n_core + 1L), "HOLOTYPE"),
  is_type_specimen = c(rep(FALSE, n_core + 1L), TRUE),
  decimalLatitude = c(seq(38.0, 41.5, length.out = n_core), 50.8, 51.2),
  decimalLongitude = c(seq(-95.0, -90.0, length.out = n_core), -65.5, -65.2),
  cda_predicted_taxon = c(rep("Packera pseudaurea", n_core), "Packera paupercula", "Packera pseudaurea"),
  cda_posterior_prob = c(rep(0.95, n_core), 0.92, 0.95),
  edaphic_best_fit_taxon = c(rep("Packera pseudaurea", n_core), "Packera paupercula", "Packera pseudaurea"),
  rf_predicted_prob = c(rep(0.90, n_core), 0.88, 0.90),
  rf_given_taxon_prob = c(rep(0.90, n_core), 0.05, 0.90),
  climatic_z_score = c(rep(0.5, n_core), 4.8, 0.8),
  PC1 = c(rnorm(n_core, 0, 0.2), 3.0, 0.1),
  PC2 = c(rnorm(n_core, 0, 0.2), 2.5, 0.1),
  morph_tier_source = rep("Basal_Rosette", n_core + 2L),
  stringsAsFactors = FALSE
)
det_p <- detect_species_adaptive_spatial_outliers(df_pseu)
adj_p <- adjudicate_spatial_outlier_consensus(df_pseu, sp_out_res = det_p, is_intra = FALSE)
anc_p <- select_adaptive_reference_anchors(df_pseu, feature_matrix = as.matrix(df_pseu[, c("PC1", "PC2")]))

# 2. Documented multi-gathering Southern Appalachian disjunction in P. schweinitziana (4 independent Roan Mtn gatherings)
df_sch <- data.frame(
  catalogNumber = c(sprintf("NE_%02d", 1:24), sprintf("ROAN_%02d", 1:4)),
  exsiccatae_key = c(sprintf("ne_%02d", 1:24), sprintf("roan_%02d", 1:4)),
  species_standardized = rep("Packera schweinitziana", 28L),
  determiner_tier = rep("Tier_1_Gold", 28L),
  usda_county_status = rep("in_range", 28L),
  decimalLatitude = c(seq(43.5, 46.8, length.out = 24L), 36.10, 36.11, 36.09, 36.12),
  decimalLongitude = c(seq(-73.5, -69.5, length.out = 24L), -82.11, -82.08, -82.09, -82.10),
  stringsAsFactors = FALSE
)
det_s <- detect_species_adaptive_spatial_outliers(df_sch)

# 3. Single genuine disjunct (n=1) corroborated by morph + eco + DNA -> Verified_Disjunct_Range_Extension
df_disj <- df_pseu[1:(n_core + 1L), , drop = FALSE]
df_disj$cda_predicted_taxon[n_core + 1L] <- "Packera pseudaurea"
df_disj$cda_posterior_prob[n_core + 1L] <- 0.94
df_disj$edaphic_best_fit_taxon[n_core + 1L] <- "Packera pseudaurea"
df_disj$rf_given_taxon_prob[n_core + 1L] <- 0.65
df_disj$climatic_z_score[n_core + 1L] <- 1.2
adj_d <- adjudicate_spatial_outlier_consensus(df_disj, is_intra = FALSE)

# 4. Direct G1 DNA confirmation vetoes morph+eco contradiction -> Verified_Disjunct_Range_Extension, whereas G4 proxy cannot confirm
df_dna <- df_pseu[1:(n_core + 1L), , drop = FALSE]
df_dna$geno_linkage_tier <- c(rep("", n_core), "G1_Direct_Voucher")
df_dna$geno_quality_pass <- c(rep(FALSE, n_core), TRUE)
df_dna$geno_predicted_taxon <- c(rep("", n_core), "Packera pseudaurea")
df_dna$geno_posterior_prob <- c(rep(NA_real_, n_core), 0.99)
adj_g1 <- adjudicate_spatial_outlier_consensus(df_dna, is_intra = FALSE)
df_dna$geno_linkage_tier[n_core + 1L] <- "G4_Species_Prior"
adj_g4 <- adjudicate_spatial_outlier_consensus(df_dna, is_intra = FALSE)

jsonlite::write_json(list(
  qc_gold_flagged = isTRUE(det_p$spatial_outlier_flag[n_core + 1L]),
  qc_gold_quarantined = isTRUE(det_p$spatial_outlier_anchor_quarantine[n_core + 1L]),
  qc_gold_not_active_anchor = !isTRUE(anc_p$active_mask[n_core + 1L]),
  qc_gold_verdict = as.character(adj_p$spatial_outlier_verdict[n_core + 1L]),
  qc_gold_alt = as.character(adj_p$spatial_outlier_alt_taxon[n_core + 1L]),
  type_flagged = isTRUE(det_p$spatial_outlier_flag[n_core + 2L]),
  type_immune_quarantine = !isTRUE(det_p$spatial_outlier_anchor_quarantine[n_core + 2L]),
  type_verdict = as.character(adj_p$spatial_outlier_verdict[n_core + 2L]),
  roan_flagged_n = sum(det_s$spatial_outlier_flag[25:28]),
  genuine_disj_verdict = as.character(adj_d$spatial_outlier_verdict[n_core + 1L]),
  g1_dna_veto_verdict = as.character(adj_g1$spatial_outlier_verdict[n_core + 1L]),
  g4_proxy_verdict = as.character(adj_g4$spatial_outlier_verdict[n_core + 1L])
), out_json, auto_unbox = TRUE)
"""


class TestStep07SpatialOutlierConsensus(unittest.TestCase):
    """Verify P3 species-adaptive outlier flagging, zero Gold exemption, type immunity, and consensus verdicts."""

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_zero_gold_exemption_type_immunity_and_consensus_verdicts(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            r_p, out_j = tmp / "p3_probe.R", tmp / "p3_out.json"
            r_p.write_text(_R_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"P3 R probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_j.read_text(encoding="utf-8"))
            self.assertTrue(res["qc_gold_flagged"])
            self.assertTrue(res["qc_gold_quarantined"])
            self.assertTrue(res["qc_gold_not_active_anchor"])
            self.assertEqual(res["qc_gold_verdict"], "Misidentification_Reassign")
            self.assertEqual(res["qc_gold_alt"], "Packera paupercula")
            self.assertTrue(res["type_flagged"])
            self.assertTrue(res["type_immune_quarantine"])
            self.assertEqual(res["type_verdict"], "Type_Spatial_Anomaly_Check")
            self.assertEqual(int(res["roan_flagged_n"]), 0)
            self.assertEqual(res["genuine_disj_verdict"], "Verified_Disjunct_Range_Extension")
            self.assertEqual(res["g1_dna_veto_verdict"], "Verified_Disjunct_Range_Extension")
            self.assertEqual(res["g4_proxy_verdict"], "Misidentification_Reassign")


if __name__ == "__main__":
    unittest.main()
