#!/usr/bin/env python3
"""Unit tests for Step 01 dynamic synonym unification, portal metadata-lag overrides, outgroup balancing, and Eastern cohort pruning."""

from __future__ import annotations

import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import pandas as pd

from scripts.core import harvester as ch
from scripts.core.db import get_db_connection
from scripts.core.harvester import VoucherHarvester, _detect_verbatim_identification_conflict
from scripts.core.step01_novel_query_utils import (
    apply_curated_overrides_and_g1_rerouting,
    load_curated_voucher_overrides,
    load_user_query_vouchers,
)
from scripts.core.taxonomy_authority import (
    reconcile_cross_taxon_exsiccatae_with_db,
    select_cascading_outgroup_anchors,
    stratify_duplicates,
)
from scripts.data_prep.prune_eastern_cohort import prune_workspace_cohort
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db
from scripts.tests.test_cli_run_pipeline_preflight import _run_preflight_inprocess

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class TestStep01SynonymsAndPortalLag(unittest.TestCase):
    """Dynamic synonym unification, verbatim conflict detection, curated overrides, and Cis-Mississippi cohort pruning."""

    def test_verbatim_conflict_detection_exsiccatae_reconciliation_and_outgroup_balancing(self):
        self.assertEqual(
            _detect_verbatim_identification_conflict({"verbatimIdentification": "Packera schweinitziana", "identifiedBy": "T.M. Barkley"}, "Packera dubia", "Tier_1_Gold"),
            (True, "Packera schweinitziana"),
        )
        self.assertEqual(
            _detect_verbatim_identification_conflict({"identifications": [{"scientificName": "Packera anonyma", "identifiedBy": "T.M. Barkley", "isCurrent": True}]}, "Packera dubia", "Tier_1_Gold"),
            (True, "Packera anonyma"),
        )
        self.assertEqual(
            _detect_verbatim_identification_conflict({"previousIdentifications": "Packera anonyma", "verbatimIdentification": "Packera anonyma"}, "Packera dubia", "Tier_1_Gold"),
            (False, ""),
        )

        df = pd.DataFrame([
            {"catalogNumber": "DUP_NY_OOR", "species_standardized": "Packera dubia", "scientificName": "Packera dubia", "recordedBy": "House", "recordNumber": "26514", "eventDate": "1939-06-20", "identifiedBy": "T.M. Barkley", "determiner_tier": "Tier_1_Gold", "usda_county_status": "out_of_range", "exsiccatae_key": "house_26514_1939-06-20", "specimen_completeness_score": 0.9},
            {"catalogNumber": "DUP_PA_INR", "species_standardized": "Packera schweinitziana", "scientificName": "Packera schweinitziana", "recordedBy": "House", "recordNumber": "26514", "eventDate": "1939-06-20", "identifiedBy": "T.M. Barkley", "determiner_tier": "Tier_1_Gold", "usda_county_status": "in_range", "exsiccatae_key": "house_26514_1939-06-20", "specimen_completeness_score": 0.85},
        ])
        strat = stratify_duplicates(df)
        self.assertEqual((int(strat["exsiccatae_taxonomic_conflict"].iloc[0]), int(strat["exsiccatae_taxonomic_conflict"].iloc[1]), bool(strat["is_primary_duplicate"].iloc[1])), (1, 0, True))
        self.assertEqual(list(strat["exsiccatae_gold_taxon"]), ["Packera schweinitziana", "Packera schweinitziana"])

        df_unam = pd.DataFrame([
            {"catalogNumber": "U1", "species_standardized": "Packera dubia", "recordedBy": "Stone", "recordNumber": "10", "eventDate": "1930-06-01", "determiner_tier": "Tier_3_Bronze", "usda_county_status": "out_of_range", "exsiccatae_key": "stone_10_1930-06-01", "specimen_completeness_score": 0.8},
        ])
        with tempfile.TemporaryDirectory() as tmpdir:
            db_p = Path(tmpdir) / "plantmatics.sqlite"
            conn = open_cloned_test_db(db_p)
            with conn:
                conn.execute(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, scientificName, determiner_tier, usda_county_status, exsiccatae_key, exsiccatae_taxonomic_conflict, exsiccatae_gold_taxon) "
                    "VALUES ('U2', 'Packera schweinitziana', 'Packera schweinitziana', 'Tier_1_Gold', 'in_range', 'stone_10_1930-06-01', 0, 'Packera schweinitziana');"
                )
            conn.close()
            conn_r = get_db_connection(db_p, init_schema=False, read_only=True)
            try:
                rec = reconcile_cross_taxon_exsiccatae_with_db(df_unam.copy(), conn_r)
            finally:
                conn_r.close()
            self.assertEqual((int(rec["exsiccatae_taxonomic_conflict"].iloc[0]), rec["exsiccatae_gold_taxon"].iloc[0]), (1, "Packera schweinitziana"))

        focal_df = pd.DataFrame([
            {"catalogNumber": "F1", "species_standardized": "Packera dubia", "stateProvince": "New York"},
            {"catalogNumber": "F2", "species_standardized": "Packera dubia", "stateProvince": "North Carolina"},
        ])
        cands = [
            {"catalogNumber": f"OG_NY_{k}", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_1_Gold", "stateProvince": "New York", "image_url": f"https://example.org/ny_{k}.jpg", "specimen_completeness_score": 0.9}
            for k in range(4)
        ] + [
            {"catalogNumber": f"OG_NH_{k}", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_1_Gold", "stateProvince": "New Hampshire", "image_url": f"https://example.org/nh_{k}.jpg", "specimen_completeness_score": 0.9}
            for k in range(6)
        ]
        out_dfs, counts, _ = select_cascading_outgroup_anchors(pd.DataFrame(cands), outgroup_taxa=["Packera schweinitziana"], max_anchors=5, focal_df=focal_df)
        self.assertEqual((counts["Packera schweinitziana"], len(out_dfs[0])), (5, 5))
        self.assertGreaterEqual(int((out_dfs[0]["stateProvince"] == "New York").sum()), 2)

    def test_curated_overrides_g1_rerouting_and_preflight_exemption(self):
        overrides = load_curated_voucher_overrides(PROJECT_ROOT)
        self.assertEqual(overrides["NCU00445952"]["curated_species_standardized"], "Packera schweinitziana")
        uq = load_user_query_vouchers(PROJECT_ROOT)
        for cat in ("NCU00470035", "NCU00438250", "NCU00445867", "NCU00445858", "NCU00445611", "NCU00445855"):
            self.assertIn(cat, uq)

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            db_path = tmp / "p1_reroute.sqlite"
            conn = open_cloned_test_db(db_path)
            try:
                with conn:
                    conn.execute("INSERT INTO pipeline_runs (run_id, run_dir, intraspecific_mode) VALUES ('r1', ?, 0);", (str(tmp),))
                    conn.execute("INSERT INTO vouchers (catalogNumber, species_standardized, determiner_tier) VALUES ('NCU_G1_LAG', 'Packera dubia', 'Tier_1_Gold');")
                    conn.execute("INSERT INTO genomic_samples (genetic_sample_id, catalogNumber, linkage_tier, species_standardized, geno_quality_pass, is_putative_novel_or_hybrid_query) VALUES ('SG1_1', 'NCU_G1_LAG', 'G1_Direct_Voucher', 'Packera schweinitziana', 1, 0);")
                    conn.execute("INSERT INTO genetic_lineage_assignments (run_id, genetic_sample_id, catalogNumber, geno_predicted_taxon, geno_posterior_prob, geno_margin, is_geno_admixed) VALUES ('r1', 'SG1_1', 'NCU_G1_LAG', 'Packera schweinitziana', 0.99, 0.98, 0);")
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
            self.assertEqual((by_cat.loc["NCU00445952", "species_standardized"], bool(by_cat.loc["NCU00445952", "portal_metadata_lag_flag"]), by_cat.loc["NCU_G1_LAG", "species_standardized"], by_cat.loc["NCU_STAY", "species_standardized"]),
                             ("Packera schweinitziana", True, "Packera schweinitziana", "Packera dubia"))

            # In-process preflight verifies curated override exempts voucher from stale Misidentification_Reassign eviction
            run_dir = tmp / "runs" / "focal_schweinitziana"
            prev_triage = tmp / "runs" / "phase_a" / "data" / "tables" / "triage_queue.csv"
            (run_dir / "data" / "tables").mkdir(parents=True, exist_ok=True)
            prev_triage.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "NCU00445952", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "North Carolina", "decimalLatitude": 36.10642, "decimalLongitude": -82.11087},
                {"catalogNumber": "NCU_SCH_1", "scientificName": "Packera schweinitziana", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_1_Gold", "stateProvince": "Vermont", "decimalLatitude": 44.88907, "decimalLongitude": -72.69119},
            ]).to_csv(run_dir / "data" / "tables" / "curated_vouchers.csv", index=False)
            pd.DataFrame([{"catalogNumber": "NCU00445952", "plant_individual_id": 1, "taxonomic_treatment_subtype": "Misidentification_Reassign", "recommended_determination": "Packera schweinitziana"}]).to_csv(prev_triage, index=False)
            proc = _run_preflight_inprocess(run_dir, tmp / "data", {"FOCAL_TAXON": "Packera schweinitziana", "INTRASPECIFIC_MODE": "true", "EXCLUDE_MISIDENTIFIED": "true", "TRIAGE_SOURCE": str(prev_triage)})
            self.assertEqual(proc.returncode, 0, f"Preflight failed:\n{proc.stdout}\n{proc.stderr}")
            res_df = pd.read_csv(run_dir / "data" / "tables" / "curated_vouchers.csv")
            self.assertEqual(res_df[res_df["catalogNumber"] == "NCU00445952"].iloc[0]["species_standardized"], "Packera schweinitziana")

    def test_dynamic_packera_tomentosa_dubia_unification_and_cli_flags(self):
        import main as root_main

        for k in ("packera dubia", "packera tomentosa", "senecio tomentosus", "cineraria dubia", "cineraria tomentosa", "senecio dubius"):
            ch._DYNAMIC_SYNONYM_TO_CANONICAL.pop(k, None)
            ch._GBIF_SYNONYM_CACHE.pop(k, None)
            ch._GBIF_BACKBONE_SYNONYM_FLAG.pop(k, None)

        mock_sp = MagicMock()
        mock_sp.name_backbone.side_effect = lambda **kw: (
            {"matchType": "EXACT", "status": "ACCEPTED", "usageKey": 5387757, "canonicalName": "Packera dubia", "scientificName": "Packera dubia (Spreng.) Trock & Mabb.", "species": "Packera dubia"}
            if "packera dubia" in str(kw.get("name") or kw.get("scientificName") or "").lower()
            else {"matchType": "EXACT", "status": "SYNONYM", "usageKey": 3109265, "acceptedUsageKey": 5387757, "canonicalName": "Packera tomentosa", "scientificName": "Packera tomentosa (Michx.) C. Jeffrey", "accepted": "Packera dubia (Spreng.) Trock & Mabb.", "species": "Packera dubia"}
            if "packera tomentosa" in str(kw.get("name") or kw.get("scientificName") or "").lower()
            else {"matchType": "NONE"}
        )
        mock_sp.name_usage.side_effect = lambda **kw: (
            {"results": [
                {"canonicalName": "Packera tomentosa", "scientificName": "Packera tomentosa (Michx.) C. Jeffrey", "taxonomicStatus": "SYNONYM"},
                {"canonicalName": "Senecio tomentosus", "scientificName": "Senecio tomentosus Michx.", "taxonomicStatus": "SYNONYM"},
                {"canonicalName": "Cineraria dubia", "scientificName": "Cineraria dubia Spreng.", "taxonomicStatus": "HOMOTYPIC_SYNONYM"},
                {"canonicalName": "Senecio dubius", "scientificName": "Senecio dubius (Spreng.)", "taxonomicStatus": "HOMOTYPIC_SYNONYM"},
                {"canonicalName": "Packera aurea", "scientificName": "Packera aurea auct. non (L.)", "taxonomicStatus": "MISAPPLIED"},
            ]} if kw.get("data") == "synonyms" else {}
        )

        occ_by_q = {
            "Packera dubia": [{"key": 90101, "scientificName": "Packera dubia (Spreng.) Trock & Mabb.", "taxonomicStatus": "ACCEPTED", "species": "Packera dubia", "stateProvince": "North Carolina", "decimalLatitude": 35.91, "decimalLongitude": -79.05, "year": 2021, "month": 4, "day": 18, "recordedBy": "B. Fuller", "recordNumber": "401", "identifiedBy": "A.S. Weakley", "media": [{"identifier": "https://example.org/d1.jpg", "type": "StillImage"}], "catalogNumber": "NCU_DUBIA_01", "institutionCode": "NCU"}],
            "Packera tomentosa": [{"key": 90102, "scientificName": "Packera tomentosa (Michx.) C. Jeffrey", "taxonomicStatus": "SYNONYM", "acceptedScientificName": "Packera dubia (Spreng.) Trock & Mabb.", "species": "Packera dubia", "stateProvince": "South Carolina", "decimalLatitude": 34.00, "decimalLongitude": -81.03, "year": 1998, "month": 4, "day": 12, "recordedBy": "J.B. Nelson", "recordNumber": "19200", "identifiedBy": "T.M. Barkley", "media": [{"identifier": "https://example.org/t1.jpg", "type": "StillImage"}], "catalogNumber": "USCH_TOM_02", "institutionCode": "USCH"}],
            "Senecio tomentosus": [{"key": 90103, "scientificName": "Senecio tomentosus Michx.", "taxonomicStatus": "SYNONYM", "acceptedScientificName": "Packera dubia (Spreng.) Trock & Mabb.", "species": "Packera dubia", "stateProvince": "Virginia", "decimalLatitude": 36.85, "decimalLongitude": -76.29, "year": 1968, "month": 5, "day": 3, "recordedBy": "A.E. Radford", "recordNumber": "45012", "identifiedBy": "A.E. Radford", "media": [{"identifier": "https://example.org/s1.jpg", "type": "StillImage"}], "catalogNumber": "NCU_SENTOM_03", "institutionCode": "NCU"}],
        }
        _gbif_occ = lambda **kw: {"results": [], "count": 0} if ("typeStatus" in kw or kw.get("country") == "CA") else {"results": occ_by_q.get(str(kw.get("scientificName") or ""), []), "count": len(occ_by_q.get(str(kw.get("scientificName") or ""), []))}

        with patch("scripts.core.harvester.species", mock_sp), patch("scripts.core.harvester.occ.search", side_effect=_gbif_occ):
            hd = VoucherHarvester(taxa=["Packera dubia"], expand_synonyms=True)
            self.assertTrue("Packera tomentosa" in hd.taxa and "Senecio tomentosus" in hd.taxa and "Packera aurea" not in hd.taxa)
            df_c = hd.harvest()
        self.assertEqual((set(df_c["catalogNumber"]), set(df_c["species_standardized"])), ({"NCU_DUBIA_01", "USCH_TOM_02", "NCU_SENTOM_03"}, {"Packera dubia"}))
        tom_r = df_c[df_c["catalogNumber"] == "USCH_TOM_02"].iloc[0]
        self.assertEqual((tom_r["scientificName"], tom_r["species_raw"]), ("Packera dubia", "Packera tomentosa (Michx.) C. Jeffrey"))

        for k in ("packera dubia", "packera tomentosa", "senecio tomentosus", "cineraria dubia", "senecio dubius"):
            ch._DYNAMIC_SYNONYM_TO_CANONICAL.pop(k, None); ch._GBIF_SYNONYM_CACHE.pop(k, None); ch._GBIF_BACKBONE_SYNONYM_FLAG.pop(k, None)
        with patch("scripts.core.harvester.species", mock_sp), patch("scripts.core.harvester.occ.search", side_effect=_gbif_occ):
            df_ft = VoucherHarvester(taxa=["Packera tomentosa"], expand_synonyms=True).harvest()
        self.assertEqual((set(df_ft["catalogNumber"]), set(df_ft["species_standardized"])), ({"NCU_DUBIA_01", "USCH_TOM_02", "NCU_SENTOM_03"}, {"Packera dubia"}))

        mixed = occ_by_q["Packera dubia"] + occ_by_q["Packera tomentosa"]
        with patch("scripts.core.harvester.occ.search", side_effect=lambda **kw: {"results": [] if ("typeStatus" in kw or kw.get("country") == "CA") else mixed, "count": 2}):
            self.assertEqual(set(VoucherHarvester(taxa=["Packera dubia"], expand_synonyms=False).harvest()["species_standardized"]), {"Packera dubia"})

        args_f = root_main.build_parser().parse_args(["harvest", "--no-harvest-full-continental-range", "--spatial-thin-km", "12.5", "--max-per-state", "40", "--max-per-region", "80"])
        cfg_stub = {"paths": {"raw_vouchers_dir": "/tmp/r", "curated_vouchers_csv": "/tmp/c.csv"}, "harvesting": {"max_records_per_taxon": 100, "max_uncertainty_meters": 5000, "min_megapixels": 8.0, "min_file_size_kb": 500, "download_concurrency": 5}}
        with patch("subprocess.run") as m_sub, patch("main.verify_file_exists"):
            root_main.run_harvest(args_f, cfg_stub)
            sent = m_sub.call_args[0][0]
            self.assertIn("--no-harvest-full-continental-range", sent)
            for omitted in ("--spatial-thin-km", "--max-per-state", "--max-per-region"):
                self.assertNotIn(omitted, sent)

    def test_cis_mississippi_disjunct_filter_and_prune_eastern_cohort(self):
        """Verify Cis-Mississippi pruning retains <= -100W disjuncts + types, drops western strays/P. cana, and reconstructs leaf manifest."""
        with tempfile.TemporaryDirectory() as tmp_d:
            ws = Path(tmp_d)
            tables_dir = ws / "data" / "tables"
            tables_dir.mkdir(parents=True, exist_ok=True)
            db_p = ws / "data" / "plantmatics.sqlite"
            conn = open_cloned_test_db(db_p)
            rows = [
                ("NCU_DUBIA_NC", "NCU", "Packera dubia", "Cineraria dubia", "North Carolina", 35.9, -79.0, "Tier_1_Gold", ""),
                ("TEX_DUBIA_ETX", "TEX", "Packera dubia", "Senecio tomentosus", "Texas", 31.2, -95.2, "Tier_2_Silver", ""),
                ("BRIT_OBOVATA_TX", "BRIT", "Packera obovata", "Packera obovata", "Texas", 30.1, -98.6, "Tier_1_Gold", ""),
                ("SRSC_OBOVATA_WTX", "SRSC", "Packera obovata", "Packera obovata", "Texas", 30.6, -103.9, "Tier_3_Bronze", ""),
                ("NY_OBOVATA_TYPE", "NY", "Packera obovata", "Packera obovata", "New Mexico", 35.1, -104.5, "Tier_1_Gold", "Holotype"),
                ("NCU_PAUP_NC", "NCU", "Packera paupercula", "Packera paupercula", "North Carolina", 36.1, -81.2, "Tier_1_Gold", ""),
                ("ISC_PAUP_IA", "ISC", "Packera paupercula", "Packera paupercula", "Iowa", 42.9, -91.5, "Tier_2_Silver", ""),
                ("RM_PAUP_SD", "RM", "Packera paupercula", "Packera paupercula", "South Dakota", 43.8, -103.5, "Tier_2_Silver", ""),
                ("TEX_PAUP_TX", "TEX", "Packera paupercula", "Packera paupercula", "Texas", 30.4, -98.0, "Tier_3_Bronze", ""),
                ("UBC_PAUP_BC", "UBC", "Packera paupercula", "Packera paupercula", "British Columbia", 50.2, -120.5, "Tier_2_Silver", ""),
                ("ILL_CANA_STRAY", "ILL", "Packera cana", "Packera cana", "Illinois", 40.1, -89.2, "Tier_3_Bronze", ""),
                ("COLO_CANA_1", "COLO", "Packera cana", "Packera cana", "Colorado", 40.0, -105.3, "Tier_1_Gold", ""),
                ("COLO_CANA_2", "COLO", "Packera cana", "Packera cana", "Wyoming", 43.1, -108.2, "Tier_1_Gold", ""),
                ("MONT_CANA_3", "MONT", "Packera cana", "Packera cana", "Montana", 46.5, -112.0, "Tier_2_Silver", ""),
            ]
            with conn:
                for cat, inst, sn, sr, st, lat, lon, tier, tstat in rows:
                    conn.execute("INSERT INTO vouchers (catalogNumber, institutionCode, scientificName, species_raw, species_standardized, stateProvince, decimalLatitude, decimalLongitude, determiner_tier, type_status) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?);", (cat, inst, sn, sr, sn, st, lat, lon, tier, tstat))
                    conn.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id) VALUES (?, 0);", (cat,))
                    conn.execute("INSERT INTO extracted_leaves (leaf_id, catalogNumber, plant_individual_id, leaf_zone, contour_xy_json) VALUES (?, ?, 0, 'basal', '[]');", (f"{cat}_L1", cat))
            pd.read_sql_query("SELECT * FROM vouchers;", conn).to_csv(tables_dir / "curated_vouchers.csv", index=False)
            conn.close()

            res = prune_workspace_cohort(workspace_root=ws, db_path=db_p, vacuum=False, dry_run=False)
            expected = {"NCU_DUBIA_NC", "TEX_DUBIA_ETX", "BRIT_OBOVATA_TX", "NY_OBOVATA_TYPE", "NCU_PAUP_NC", "ISC_PAUP_IA", "RM_PAUP_SD", "UBC_PAUP_BC"}
            self.assertEqual((res["keep_catalog_count"], "Packera cana" in res["dropped_species"]), (len(expected), True))
            with sqlite3.connect(str(db_p)) as chk:
                self.assertEqual({r[0] for r in chk.execute("SELECT catalogNumber FROM vouchers;").fetchall()}, expected)
                self.assertEqual({r[0] for r in chk.execute("SELECT catalogNumber FROM extracted_leaves;").fetchall()}, expected)
            cur_df = pd.read_csv(tables_dir / "curated_vouchers.csv")
            self.assertEqual(set(cur_df["catalogNumber"]), expected)
            self.assertEqual(set(pd.read_csv(tables_dir / "extracted_leaf_manifest.csv")["catalogNumber"]), expected)
            res_strict = prune_workspace_cohort(workspace_root=ws, db_path=db_p, vacuum=False, dry_run=True, western_ss_anchor_cap=0)
            self.assertEqual(res_strict["keep_catalog_count"], 6)


if __name__ == "__main__":
    unittest.main()
