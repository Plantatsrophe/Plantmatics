#!/usr/bin/env python3
"""Regression tests for P1: direct voucher linkage, casing hygiene, curated overrides, and G1 re-routing."""

from __future__ import annotations

import csv
import importlib
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.db import get_db_connection
from scripts.core.step01_novel_query_utils import (
    NOVEL_SPECIES_LABEL,
    apply_curated_overrides_and_g1_rerouting,
    load_curated_voucher_overrides,
    load_user_query_vouchers,
)

INGEST_MOD = importlib.import_module("scripts.data_prep.06_ingest_genetic_data")


class TestP1LinkageAndOverrides(unittest.TestCase):
    """Verify P1 metadata linkage, case-insensitive catalog matching, and preflight overrides."""

    def test_user_genetic_metadata_casing_and_novel_queries(self) -> None:
        meta_csv = PROJECT_ROOT / "data" / "genomics" / "snpsaurus_nextrad" / "user_genetic_metadata.csv"
        self.assertTrue(meta_csv.is_file())
        with open(meta_csv, "r", encoding="utf-8", newline="") as fh:
            rows = {r["genetic_sample_id"]: r for r in csv.DictReader(fh)}

        # Case-normalized NCU00470036
        self.assertEqual(rows["PACAURNCHSM"]["catalogNumber"], "NCU00470036")
        self.assertEqual(rows["PACAURNCHSP"]["catalogNumber"], "NCU00470036")
        self.assertEqual(rows["PACSCHNCB1M"]["catalogNumber"], "NCU00445952")

        # All 7 Packera sp. nov. samples linked directly to NCU vouchers with novel query flag
        expected_novel = {
            "PACAURFK1M": "NCU00470035",
            "PACAURFK1P": "NCU00470035",
            "PACPAUPAR1P": "NCU00438250",
            "PACPAUVAL1M": "NCU00445867",
            "PACPAUVAL1P": "NCU00445867",
            "PACMILVAL1M": "NCU00445858",
            "PACMILVAL1P": "NCU00445858",
        }
        for sid, cat in expected_novel.items():
            self.assertIn(sid, rows)
            self.assertEqual(rows[sid]["catalogNumber"], cat)
            self.assertEqual(rows[sid]["species_standardized"], NOVEL_SPECIES_LABEL)
            self.assertEqual(rows[sid]["linkage_tier"], "G1_Direct_Voucher")
            self.assertEqual(rows[sid]["is_putative_novel_or_hybrid_query"], "1")

    def test_case_insensitive_g1_voucher_linking_preserves_db_key(self) -> None:
        vouchers = [
            {
                "catalogNumber": "NCu00470036 ",
                "species_standardized": "Packera aurea",
                "decimalLatitude": 35.085209,
                "decimalLongitude": -83.617856,
                "determiner_tier": "Tier_1_Gold",
                "type_status": "none",
                "image_path": "data/raw_vouchers/NCu00470036.webp",
                "is_primary_duplicate": 1,
            }
        ]
        parsed = {"population_id": "NCHS", "taxon_code": "AUR", "species_standardized": "Packera aurea"}
        res = INGEST_MOD._link_sample_to_voucher(
            "PACAURNCHSM",
            parsed,
            {"catalogNumber": "NCU00470036", "linkage_tier": "G1_Direct_Voucher"},
            None,
            vouchers,
        )
        self.assertEqual(res["linkage_tier"], "G1_Direct_Voucher")
        self.assertEqual(res["catalogNumber"].strip(), "NCu00470036")

    def test_curated_overrides_and_g1_rerouting_workspace_and_db(self) -> None:
        overrides = load_curated_voucher_overrides(PROJECT_ROOT)
        self.assertIn("NCU00445952", overrides)
        self.assertEqual(overrides["NCU00445952"]["curated_species_standardized"], "Packera schweinitziana")

        uq = load_user_query_vouchers(PROJECT_ROOT)
        for cat in ("NCU00470035", "NCU00438250", "NCU00445867", "NCU00445858", "NCU00445611", "NCU00445855"):
            self.assertIn(cat, uq)

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db_path = tmp / "p1_reroute.sqlite"
            conn = get_db_connection(db_path=db_path, init_schema=True, workspace_root=tmp)
            try:
                conn.execute("INSERT INTO pipeline_runs (run_id, run_dir, intraspecific_mode) VALUES ('r1', ?, 0);", (str(tmp),))
                conn.execute(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, determiner_tier) VALUES ('NCU_G1_LAG', 'Packera dubia', 'Tier_1_Gold');"
                )
                conn.execute(
                    "INSERT INTO genomic_samples (genetic_sample_id, catalogNumber, linkage_tier, species_standardized, geno_quality_pass, is_putative_novel_or_hybrid_query) "
                    "VALUES ('SG1_1', 'NCU_G1_LAG', 'G1_Direct_Voucher', 'Packera schweinitziana', 1, 0);"
                )
                conn.execute(
                    "INSERT INTO genetic_lineage_assignments (run_id, genetic_sample_id, catalogNumber, geno_predicted_taxon, geno_posterior_prob, geno_margin, is_geno_admixed) "
                    "VALUES ('r1', 'SG1_1', 'NCU_G1_LAG', 'Packera schweinitziana', 0.99, 0.98, 0);"
                )
                conn.commit()
            finally:
                conn.close()

            df_in = pd.DataFrame([
                {"catalogNumber": "NCU00445952", "scientificName": "Packera dubia", "species_standardized": "Packera dubia"},
                {"catalogNumber": "NCU_G1_LAG", "scientificName": "Packera dubia", "species_standardized": "Packera dubia"},
                {"catalogNumber": "NCU_STAY", "scientificName": "Packera dubia", "species_standardized": "Packera dubia"},
            ])
            df_out, stats = apply_curated_overrides_and_g1_rerouting(
                df_in, workspace_root=PROJECT_ROOT, db_path=db_path, focal_taxon="Packera schweinitziana"
            )
            by_cat = df_out.set_index("catalogNumber")
            self.assertEqual(stats["curated_overrides"], 1)
            self.assertEqual(stats["g1_rerouted"], 1)
            self.assertEqual(by_cat.loc["NCU00445952", "species_standardized"], "Packera schweinitziana")
            self.assertTrue(bool(by_cat.loc["NCU00445952", "portal_metadata_lag_flag"]))
            self.assertEqual(by_cat.loc["NCU_G1_LAG", "species_standardized"], "Packera schweinitziana")
            self.assertEqual(by_cat.loc["NCU_STAY", "species_standardized"], "Packera dubia")

    def test_preflight_applies_curated_override_and_exempts_from_stale_misid(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            run_dir = tmp / "runs" / "focal_schweinitziana"
            prev_triage = tmp / "runs" / "phase_a" / "data" / "tables" / "triage_queue.csv"
            (run_dir / "data" / "tables").mkdir(parents=True, exist_ok=True)
            prev_triage.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {
                    "catalogNumber": "NCU00445952",
                    "scientificName": "Packera dubia",
                    "species_standardized": "Packera dubia",
                    "determiner_tier": "Tier_1_Gold",
                    "stateProvince": "North Carolina",
                    "decimalLatitude": 36.10642,
                    "decimalLongitude": -82.11087,
                },
                {
                    "catalogNumber": "NCU_SCH_1",
                    "scientificName": "Packera schweinitziana",
                    "species_standardized": "Packera schweinitziana",
                    "determiner_tier": "Tier_1_Gold",
                    "stateProvince": "Vermont",
                    "decimalLatitude": 44.88907,
                    "decimalLongitude": -72.69119,
                },
            ]).to_csv(run_dir / "data" / "tables" / "curated_vouchers.csv", index=False)
            pd.DataFrame([
                {
                    "catalogNumber": "NCU00445952",
                    "plant_individual_id": 1,
                    "taxonomic_treatment_subtype": "Misidentification_Reassign",
                    "recommended_determination": "Packera schweinitziana",
                }
            ]).to_csv(prev_triage, index=False)

            cmd = (
                f'set -euo pipefail; '
                f'PROJECT_ROOT="{PROJECT_ROOT}"; PYTHON_MAIN="{sys.executable}"; '
                f'RUN_DIR="{run_dir}"; FOCAL_TAXON="Packera schweinitziana"; '
                f'INTRASPECIFIC_MODE="true"; EXCLUDE_MISIDENTIFIED="true"; '
                f'TRIAGE_SOURCE="{prev_triage}"; PLANTMATICS_DEMO_MODE="1"; '
                f'source "{PROJECT_ROOT}/scripts/pipeline/sh/pipe_preflight_cohort_a.sh"; '
                f'run_preflight_subset_filter "{tmp / "data"}"'
            )
            proc = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, f"Preflight failed:\n{proc.stdout}\n{proc.stderr}")
            res_df = pd.read_csv(run_dir / "data" / "tables" / "curated_vouchers.csv")
            self.assertIn("NCU00445952", set(res_df["catalogNumber"]))
            row = res_df[res_df["catalogNumber"] == "NCU00445952"].iloc[0]
            self.assertEqual(row["species_standardized"], "Packera schweinitziana")


if __name__ == "__main__":
    unittest.main()
