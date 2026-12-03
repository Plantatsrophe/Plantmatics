#!/usr/bin/env python3
"""Unit tests for Step 01 portal metadata-lag conflict detection, exsiccatae DB reconciliation, and outgroup balancing."""

import subprocess
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts.core.taxonomy_authority import stratify_duplicates

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class TestPortalMetadataLagPythonGates(unittest.TestCase):
    """Test Gates 1 & 2 Python metadata-lag conflict detection, exsiccatae DB reconciliation, and outgroup balancing."""

    def test_verbatim_conflict_detection_and_duplicate_reconciliation(self):
        from scripts.core.db import get_db_connection
        from scripts.core.harvester import _detect_verbatim_identification_conflict
        from scripts.core.taxonomy_authority import reconcile_cross_taxon_exsiccatae_with_db

        # 1. _detect_verbatim_identification_conflict detects stale vs updated identification
        self.assertEqual(
            _detect_verbatim_identification_conflict(
                {"verbatimIdentification": "Packera schweinitziana", "identifiedBy": "T.M. Barkley"},
                "Packera dubia",
                "Tier_1_Gold",
            ),
            (True, "Packera schweinitziana"),
        )
        self.assertEqual(
            _detect_verbatim_identification_conflict(
                {"identifications": [{"scientificName": "Packera anonyma", "identifiedBy": "T.M. Barkley", "isCurrent": True}]},
                "Packera dubia",
                "Tier_1_Gold",
            ),
            (True, "Packera anonyma"),
        )
        self.assertEqual(
            _detect_verbatim_identification_conflict(
                {"previousIdentifications": "Packera anonyma", "verbatimIdentification": "Packera anonyma"},
                "Packera dubia",
                "Tier_1_Gold",
            ),
            (False, ""),
        )

        # 2. stratify_duplicates prioritizes in-range Tier_1_Gold over extralimital Tier_1_Gold
        df = pd.DataFrame([
            {
                "catalogNumber": "DUP_NY_OOR",
                "species_standardized": "Packera dubia",
                "scientificName": "Packera dubia",
                "recordedBy": "House",
                "recordNumber": "26514",
                "eventDate": "1939-06-20",
                "identifiedBy": "T.M. Barkley",
                "determiner_tier": "Tier_1_Gold",
                "usda_county_status": "out_of_range",
                "exsiccatae_key": "house_26514_1939-06-20",
                "specimen_completeness_score": 0.9,
            },
            {
                "catalogNumber": "DUP_PA_INR",
                "species_standardized": "Packera schweinitziana",
                "scientificName": "Packera schweinitziana",
                "recordedBy": "House",
                "recordNumber": "26514",
                "eventDate": "1939-06-20",
                "identifiedBy": "T.M. Barkley",
                "determiner_tier": "Tier_1_Gold",
                "usda_county_status": "in_range",
                "exsiccatae_key": "house_26514_1939-06-20",
                "specimen_completeness_score": 0.85,
            },
        ])
        strat = stratify_duplicates(df)
        self.assertEqual(int(strat["exsiccatae_taxonomic_conflict"].iloc[0]), 1)
        self.assertEqual(int(strat["exsiccatae_taxonomic_conflict"].iloc[1]), 0)
        self.assertTrue(bool(strat["is_primary_duplicate"].iloc[1]))
        self.assertEqual(strat["exsiccatae_gold_taxon"].iloc[0], "Packera schweinitziana")
        self.assertEqual(strat["exsiccatae_gold_taxon"].iloc[1], "Packera schweinitziana")

        # Unanimous in-range disagreement vs stale duplicate
        df_unam = pd.DataFrame([
            {
                "catalogNumber": "U1",
                "species_standardized": "Packera dubia",
                "recordedBy": "Stone",
                "recordNumber": "10",
                "eventDate": "1930-06-01",
                "determiner_tier": "Tier_3_Bronze",
                "usda_county_status": "out_of_range",
                "exsiccatae_key": "stone_10_1930-06-01",
                "specimen_completeness_score": 0.8,
            },
            {
                "catalogNumber": "U2",
                "species_standardized": "Packera schweinitziana",
                "recordedBy": "Stone",
                "recordNumber": "10",
                "eventDate": "1930-06-01",
                "determiner_tier": "Tier_1_Gold",
                "usda_county_status": "in_range",
                "exsiccatae_key": "stone_10_1930-06-01",
                "specimen_completeness_score": 0.9,
            },
        ])
        with tempfile.TemporaryDirectory() as tmpdir:
            db_p = Path(tmpdir) / "plantmatics.sqlite"
            conn = get_db_connection(db_p, init_schema=True)
            with conn:
                conn.execute(
                    """
                    INSERT INTO vouchers (
                        catalogNumber, species_standardized, scientificName, determiner_tier,
                        usda_county_status, exsiccatae_key, exsiccatae_taxonomic_conflict, exsiccatae_gold_taxon
                    ) VALUES ('U2', 'Packera schweinitziana', 'Packera schweinitziana', 'Tier_1_Gold',
                              'in_range', 'stone_10_1930-06-01', 0, 'Packera schweinitziana');
                    """
                )
            conn.close()
            conn_r = get_db_connection(db_p, init_schema=False, read_only=True)
            try:
                rec = reconcile_cross_taxon_exsiccatae_with_db(df_unam.iloc[[0]].copy(), conn_r)
            finally:
                conn_r.close()
            self.assertEqual(int(rec["exsiccatae_taxonomic_conflict"].iloc[0]), 1)
            self.assertEqual(rec["exsiccatae_gold_taxon"].iloc[0], "Packera schweinitziana")

    def test_outgroup_anchor_prioritizes_focal_states_with_tier_cascade(self):
        from scripts.core.taxonomy_authority import select_cascading_outgroup_anchors

        focal_df = pd.DataFrame([
            {"catalogNumber": "F1", "species_standardized": "Packera dubia", "stateProvince": "New York"},
            {"catalogNumber": "F2", "species_standardized": "Packera dubia", "stateProvince": "North Carolina"},
        ])
        cands = []
        for k in range(4):
            cands.append({
                "catalogNumber": f"OG_NY_G_{k}",
                "species_standardized": "Packera schweinitziana",
                "determiner_tier": "Tier_1_Gold",
                "stateProvince": "New York",
                "image_url": f"https://example.org/ny_{k}.jpg",
                "specimen_completeness_score": 0.9,
            })
        for k in range(6):
            cands.append({
                "catalogNumber": f"OG_NH_G_{k}",
                "species_standardized": "Packera schweinitziana",
                "determiner_tier": "Tier_1_Gold",
                "stateProvince": "New Hampshire",
                "image_url": f"https://example.org/nh_{k}.jpg",
                "specimen_completeness_score": 0.9,
            })
        out_dfs, counts, _ = select_cascading_outgroup_anchors(
            pd.DataFrame(cands),
            outgroup_taxa=["Packera schweinitziana"],
            max_anchors=5,
            focal_df=focal_df,
        )
        self.assertEqual(counts["Packera schweinitziana"], 5)
        out_df = out_dfs[0]
        self.assertEqual(len(out_df), 5)
        # Round-robin across states guarantees both NY (focal overlap) and NH Gold anchors appear
        self.assertGreaterEqual(int((out_df["stateProvince"] == "New York").sum()), 2)

    def test_curated_overrides_and_g1_rerouting_workspace_and_db(self) -> None:
        from scripts.core.db import get_db_connection
        from scripts.core.step01_novel_query_utils import (
            apply_curated_overrides_and_g1_rerouting, load_curated_voucher_overrides, load_user_query_vouchers,
        )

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
                conn.execute("INSERT INTO vouchers (catalogNumber, species_standardized, determiner_tier) VALUES ('NCU_G1_LAG', 'Packera dubia', 'Tier_1_Gold');")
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
            df_out, stats = apply_curated_overrides_and_g1_rerouting(df_in, workspace_root=PROJECT_ROOT, db_path=db_path, focal_taxon="Packera schweinitziana")
            by_cat = df_out.set_index("catalogNumber")
            self.assertEqual((stats["curated_overrides"], stats["g1_rerouted"]), (1, 1))
            self.assertEqual(by_cat.loc["NCU00445952", "species_standardized"], "Packera schweinitziana")
            self.assertTrue(bool(by_cat.loc["NCU00445952", "portal_metadata_lag_flag"]))
            self.assertEqual(by_cat.loc["NCU_G1_LAG", "species_standardized"], "Packera schweinitziana")
            self.assertEqual(by_cat.loc["NCU_STAY", "species_standardized"], "Packera dubia")

    def test_preflight_applies_curated_override_and_exempts_from_stale_misid(self) -> None:
        from pathlib import Path as _P
        proj_root = _P(__file__).resolve().parents[2]
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            run_dir = tmp / "runs" / "focal_schweinitziana"
            prev_triage = tmp / "runs" / "phase_a" / "data" / "tables" / "triage_queue.csv"
            (run_dir / "data" / "tables").mkdir(parents=True, exist_ok=True)
            prev_triage.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "NCU00445952", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "North Carolina", "decimalLatitude": 36.10642, "decimalLongitude": -82.11087},
                {"catalogNumber": "NCU_SCH_1", "scientificName": "Packera schweinitziana", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_1_Gold", "stateProvince": "Vermont", "decimalLatitude": 44.88907, "decimalLongitude": -72.69119},
            ]).to_csv(run_dir / "data" / "tables" / "curated_vouchers.csv", index=False)
            pd.DataFrame([
                {"catalogNumber": "NCU00445952", "plant_individual_id": 1, "taxonomic_treatment_subtype": "Misidentification_Reassign", "recommended_determination": "Packera schweinitziana"}
            ]).to_csv(prev_triage, index=False)
            cmd = (
                f'set -euo pipefail; PROJECT_ROOT="{proj_root}"; PYTHON_MAIN="{Path(__file__).resolve()}"; '
            )
            import sys as _sys
            cmd = (
                f'set -euo pipefail; PROJECT_ROOT="{proj_root}"; PYTHON_MAIN="{_sys.executable}"; '
                f'RUN_DIR="{run_dir}"; FOCAL_TAXON="Packera schweinitziana"; INTRASPECIFIC_MODE="true"; '
                f'EXCLUDE_MISIDENTIFIED="true"; TRIAGE_SOURCE="{prev_triage}"; PLANTMATICS_DEMO_MODE="1"; '
                f'source "{proj_root}/scripts/pipeline/sh/pipe_preflight_cohort_a.sh"; run_preflight_subset_filter "{tmp / "data"}"'
            )
            proc = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, f"Preflight failed:\n{proc.stdout}\n{proc.stderr}")
            res_df = pd.read_csv(run_dir / "data" / "tables" / "curated_vouchers.csv")
            self.assertEqual(res_df[res_df["catalogNumber"] == "NCU00445952"].iloc[0]["species_standardized"], "Packera schweinitziana")


if __name__ == "__main__":
    unittest.main()
