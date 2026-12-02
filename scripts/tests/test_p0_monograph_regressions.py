#!/usr/bin/env python3
"""Regression tests for P0 monograph completion blockers (P0a-P0d)."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.analysis.step06_coalescent_models import select_nucleotide_substitution_model
from scripts.tests._r_session import rscript_available, run_warm_r_cmd
from scripts.tests.test_cli_run_pipeline_preflight import _run_preflight_bash


class TestP0MonographRegressions(unittest.TestCase):
    """Verify P0a zero-IQR KDE, P0b cauline cov.wt, P0c nested triage isolation, and P0d fork-safe CTMC."""

    def test_p0a_schoener_d_2d_handles_zero_iqr_ties(self) -> None:
        """P0a: .schoener_d_2d must return finite D in [0, 1] when >=75% of values are tied (zero IQR)."""
        if not rscript_available():
            self.skipTest("Rscript not installed.")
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
        self.assertIn("D2=", res.stdout)
        tokens = dict(tok.split("=") for tok in res.stdout.strip().split() if "=" in tok)
        d2 = float(tokens["D2"])
        d1 = float(tokens["D1"])
        self.assertTrue(np.isfinite(d2) and 0.0 <= d2 <= 1.0, res.stdout)
        self.assertTrue(np.isfinite(d1) and 0.0 <= d1 <= 1.0, res.stdout)

    def test_p0b_cauline_track_single_positive_weight_fallback(self) -> None:
        """P0b: compute_separate_cauline_otu_track must fall back to uniform weights when Kish Neff <= 1."""
        if not rscript_available():
            self.skipTest("Rscript not installed.")
        r_code = (
            'source("scripts/morphometrics/dissected_leaf_utils.R"); '
            'spec_df <- data.frame('
            '  otu_id = c("S1", "S2", "S3", "S4"), '
            '  catalogNumber = c("C1", "C2", "C3", "C4"), '
            '  authority_weight = c(3.0, 0.0, 0.0, 0.0), '
            '  spatial_balance_weight = c(1.0, 1.0, 1.0, 1.0), '
            '  stringsAsFactors = FALSE'
            '); '
            'efa_df <- data.frame('
            '  otu_id = c("S1", "S2", "S3", "S4"), '
            '  catalogNumber = c("C1", "C2", "C3", "C4"), '
            '  leaf_zone = rep("cauline", 4), '
            '  efa_qc_pass = rep(1L, 4), '
            '  is_contour_outlier = rep(FALSE, 4), '
            '  authority_weight = c(3.0, 0.0, 0.0, 0.0), '
            '  A1 = c(1.0, 1.2, 0.8, 1.5), D1 = c(0.4, 0.2, 0.6, 0.3), '
            '  A2 = c(0.1, 0.3, -0.1, 0.2), D2 = c(-0.2, 0.1, 0.0, 0.3), '
            '  dissection_index = c(0.3, 0.5, 0.2, 0.7), '
            '  stringsAsFactors = FALSE'
            '); '
            'out <- compute_separate_cauline_otu_track(efa_df, spec_df); '
            'cat(sprintf("N=%d FIN=%d\\n", nrow(out), sum(is.finite(out$Cauline_PC1))))'
        )
        res = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step03")
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertIn("N=4 FIN=4", res.stdout)

    def test_p0c_nested_triage_source_isolated_per_species(self) -> None:
        """P0c: multi-segment --triage-source must not leak misids from sibling species 02_complex_triage runs."""
        from scripts.core.db import ensure_pipeline_run, get_db_connection, upsert_rows_generic, upsert_vouchers_records

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_p = Path(tmpdir)
            root_data = tmp_p / "root_data"
            root_data.mkdir(parents=True, exist_ok=True)
            run_dir = tmp_p / "runs" / "monograph_test" / "Packera_schweinitziana" / "03_intraspecific_clean"
            tables_dir = run_dir / "data" / "tables"
            tables_dir.mkdir(parents=True, exist_ok=True)

            cats = ["SCH_OK", "SCH_MISID", "SIB_LEAK"]
            conn = get_db_connection(db_path=root_data / "plantmatics.sqlite", init_schema=True)
            try:
                upsert_vouchers_records(conn, [
                    {"catalogNumber": c, "scientificName": "Packera schweinitziana", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_2_Silver"}
                    for c in cats
                ])
                rid_a = "monograph_test/Packera_schweinitziana/02_complex_triage"
                rid_b = "monograph_test/Packera_aurea/02_complex_triage"
                ensure_pipeline_run(conn, run_id=rid_a)
                ensure_pipeline_run(conn, run_id=rid_b)
                upsert_rows_generic(
                    conn,
                    table_name="curation_triage",
                    rows=[
                        {"run_id": rid_a, "catalogNumber": "SCH_OK", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Confirmed_Species"},
                        {"run_id": rid_a, "catalogNumber": "SCH_MISID", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Misidentification_Reassign"},
                        {"run_id": rid_a, "catalogNumber": "SIB_LEAK", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Confirmed_Species"},
                        {"run_id": rid_b, "catalogNumber": "SIB_LEAK", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Misidentification_Reassign"},
                    ],
                    pk_cols=("run_id", "catalogNumber", "plant_individual_id"),
                )
            finally:
                conn.close()

            pd.DataFrame({
                "catalogNumber": cats,
                "scientificName": ["Packera schweinitziana"] * len(cats),
                "species_standardized": ["Packera schweinitziana"] * len(cats),
                "determiner_tier": ["Tier_2_Silver"] * len(cats),
                "authority_weight": [1.5] * len(cats),
            }).to_csv(tables_dir / "curated_vouchers.csv", index=False)

            res = _run_preflight_bash(
                run_dir,
                root_data,
                {
                    "FOCAL_TAXON": "Packera schweinitziana",
                    "EXCLUDE_TAXON_CSV": "",
                    "INTRASPECIFIC_MODE": "true",
                    "GOLD_ANCHORS": "30",
                    "GOLD_ONLY": "false",
                    "DETERMINER_TIER": "",
                    "EXCLUDE_MISIDENTIFIED": "true",
                    "TRIAGE_SOURCE": "runs/monograph_test/Packera_schweinitziana/02_complex_triage",
                    "REUSE_CANONICAL_DATA": "false",
                },
                check=True,
            )
            self.assertIn("SQLite runs=1", res.stdout)
            kept = set(pd.read_csv(tables_dir / "curated_vouchers.csv")["catalogNumber"])
            self.assertEqual(kept, {"SCH_OK", "SIB_LEAK"})

    def test_p0d_ctmc_model_selection_no_fork_in_thread_and_bounded_sites(self) -> None:
        """P0d: select_nucleotide_substitution_model must avoid fork inside threads and finish fast on 5kb unaligned FASTAs."""
        rng = np.random.default_rng(42)
        bases = np.array(list("ACGT"))
        seqs = {f"S{i}": "".join(rng.choice(bases, size=5000)) for i in range(6)}
        sids = list(seqs.keys())

        with mock.patch.dict(os.environ, {"PLANTMATICS_SKIP_IQTREE2": "1", "PLANTMATICS_MAX_WORKERS": "4"}):
            t0 = time.monotonic()
            with ThreadPoolExecutor(max_workers=2) as pool:
                futs = [pool.submit(select_nucleotide_substitution_model, seqs, sids, f"t{i}.fa") for i in range(2)]
                outs = [f.result() for f in futs]
            dt = time.monotonic() - t0
        self.assertLess(dt, 15.0)
        for out in outs:
            self.assertIn("best_model", out)
            self.assertEqual(out["n_sites"], 5000)


if __name__ == "__main__":
    unittest.main()
