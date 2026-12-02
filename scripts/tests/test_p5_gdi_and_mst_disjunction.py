#!/usr/bin/env python3
"""Regression tests for P5: n=1/polyploid gdi guards (P5A) and Zahn-MST disjunction + min_cl_n cap (P5B)."""

from __future__ import annotations

import importlib
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.tests._r_session import rscript_available, run_warm_r_cmd

COAL_MOD = importlib.import_module("scripts.analysis.step06_coalescent_delimitation")

_R_MST_PROBE = r"""
source("scripts/analysis/step05_config_geo_utils.R")
source("scripts/analysis/step05_phenology_ecotypes.R")
out_json <- commandArgs(trailingOnly = TRUE)[1L]

# 1. P. schweinitziana: 30 New England + 5 Southern Appalachian Blue Ridge sheets (~1100 km gap)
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

# 2. Continuous latitudinal gradient (1000 km total, ~35 km uniform steps): Zahn local depth-2 MUST NOT flag false disjunction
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


class TestP5GdiAndMstDisjunction(unittest.TestCase):
    """Verify P5A single-individual/polyploid gdi guards and P5B Zahn-MST disjunction + dynamic sector naming."""

    def test_p5a_single_individual_gdi_is_undetermined_and_fixed_homeologs_masked(self) -> None:
        # Lineage A has n=1 (e.g. Packera serpenticola); Lineage B has n=2; Lineage C has n=2
        # Loci 0..39 are fixed-heterozygous homeologs (0.5 across all 5 samples); loci 40..79 are divergent (0.0 vs 1.0)
        mat = np.zeros((5, 80), dtype=np.float64)
        mat[:, :40] = 0.5
        mat[0, 40:] = 0.0
        mat[1:3, 40:] = 0.0
        mat[3:5, 40:] = 1.0
        blk_cols = [cols for cols in np.array_split(np.arange(80), 8)]
        n_blk = len(blk_cols)
        diff_blk = np.zeros((n_blk, 5, 5), dtype=np.float64)
        call_blk = np.zeros((n_blk, 5, 5), dtype=np.float64)
        w_het = np.zeros((n_blk, 5), dtype=np.float64)
        w_call = np.zeros((n_blk, 5), dtype=np.float64)
        for bi, cols in enumerate(blk_cols):
            sub = mat[:, cols]
            ok = np.isfinite(sub)
            ok_f = ok.astype(np.float64)
            xs, omx = np.where(ok, sub, 0.0), np.where(ok, 1.0 - sub, 0.0)
            call_blk[bi] = (ok_f @ ok_f.T) * 50.0
            diff_blk[bi] = xs @ omx.T + omx @ xs.T
            w_call[bi] = np.sum(ok_f, axis=1) * 50.0
            w_het[bi] = np.sum(2.0 * xs * omx, axis=1)
        sh_ctx = {"mode": "dosage", "mat": mat, "ok_all": np.isfinite(mat), "blk_cols": blk_cols, "site_scale": 50.0}
        gdi_df, _ = COAL_MOD.compute_coalescent_gdi_delimitation(
            ["SER1", "B1", "B2", "C1", "C2"],
            ["Packera serpenticola", "Packera B", "Packera B", "Packera C", "Packera C"],
            diff_blk, call_blk, w_het, w_call, n_boot=40, shared_ctx=sh_ctx,
        )
        by_tx = gdi_df.set_index("taxon")
        # Single-individual P. serpenticola MUST be Undetermined (NaN), NEVER Single_Lineage_Oversplit
        self.assertEqual(by_tx.loc["Packera serpenticola", "gdi_classification"], "Undetermined_Single_Individual")
        self.assertTrue(math.isnan(float(by_tx.loc["Packera serpenticola", "coalescent_gdi"])))
        # Multi-individual Packera B vs C has fixed homeologs masked -> high phi_st & high gdi
        self.assertIn("dosage_amova_phi_st", gdi_df.columns)
        self.assertGreater(float(by_tx.loc["Packera C", "dosage_amova_phi_st"]), 0.80)
        self.assertGreater(float(by_tx.loc["Packera C", "coalescent_gdi"]), 0.70)

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_p5b_zahn_mst_dynamic_sector_and_continuous_gradient_rejection(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            r_p, out_j = tmp / "p5b_probe.R", tmp / "p5b_out.json"
            r_p.write_text(_R_MST_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j)], stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"P5B R probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_j.read_text(encoding="utf-8"))
            self.assertTrue(res["sch_has_disj"])
            self.assertTrue(res["sch_zahn"])
            self.assertIn("Blue_Ridge", res["sch_sector"])
            self.assertNotIn("Trans_Mississippi", res["sch_sector"])
            self.assertFalse(res["cont_has_disj"])
            self.assertEqual(res["cont_sector"], "Continuous_Range")


if __name__ == "__main__":
    unittest.main()
