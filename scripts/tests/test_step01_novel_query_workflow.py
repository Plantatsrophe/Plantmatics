#!/usr/bin/env python3
"""Regression tests for P2A: Packera sp. nov. multi-field Symbiota detection, passive routing, Step 06 & Step 07 open-set calls."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.harvester import standardize_packera_taxon
from scripts.core.step01_eastern_cohort_scope import evaluate_eastern_na_cohort_filter
from scripts.core.step01_harvester_record_ingest import ingest_gbif_occurrence_record
from scripts.core.step01_novel_query_utils import (
    NOVEL_CONCEPT_STATUS,
    NOVEL_SPECIES_LABEL,
    attach_routed_novel_queries,
    parse_putative_novel_qualifier,
)
from scripts.core.step01_usda_voucher_filter import filter_vouchers_by_usda_county_range
from scripts.data_prep.step06_public_cohort_ingestor import resolve_and_stage_dynamic_genomic_cohort
from scripts.data_prep.step06_sample_metadata_utils import StagedGenomicAssets
from scripts.tests._r_session import rscript_available, run_warm_r_cmd


def _mock_harvester(workspace: Path) -> MagicMock:
    h = MagicMock()
    h.workspace_dir = workspace
    h.geographic_scope = "eastern_na"
    h.exclude_western = True
    h.harvest_full_continental_range = False
    h.western_longitude_threshold = -100.0
    h.max_uncertainty_meters = 5000.0
    h.is_genus_wide = True
    h.expand_synonyms = True
    h._protected_packera_taxa = set()
    h._cached_user_query_cats = set()
    return h


class TestStep01NovelQueryWorkflow(unittest.TestCase):
    """Verify P2A multi-field Packera sp. nov. handling across Steps 01, 06, and 07."""

    def test_parse_putative_novel_qualifier_symbiota_vs_bare_sp(self) -> None:
        # 1. Symbiota SERNEC pattern: scientificName='Packera sp.' + taxonRemarks='Packera nov. sp.'
        ok1, tok1, fld1 = parse_putative_novel_qualifier({
            "genus": "Packera",
            "scientificName": "Packera sp.",
            "taxonRemarks": "[verbatim label taxon:] Packera nov. sp.",
        })
        self.assertTrue(ok1)
        self.assertEqual(fld1, "taxonRemarks")
        self.assertIn("nov", tok1.lower())

        # 2. Explicit scientificName='Packera sp. nov.'
        ok2, _, fld2 = parse_putative_novel_qualifier({"scientificName": "Packera sp. nov."})
        self.assertTrue(ok2)
        self.assertEqual(fld2, "scientificName")

        # 3. Bare undetermined herbarium backlog 'Packera sp.' MUST be rejected
        ok3, _, _ = parse_putative_novel_qualifier({
            "genus": "Packera",
            "scientificName": "Packera sp.",
            "taxonRemarks": "sterile basal leaves only",
            "occurrenceRemarks": "roadside ditch",
        })
        self.assertFalse(ok3)

        # 4. Non-Packera genus rejected
        ok4, _, _ = parse_putative_novel_qualifier({"genus": "Solidago", "scientificName": "Solidago sp. nov."})
        self.assertFalse(ok4)

    def test_step01_ingest_retains_sernec_sp_nov_and_rejects_bare_sp(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            h = _mock_harvester(Path(td))
            out_recs, seen, cat_inst = [], set(), {}
            counters = {"harvested": 0, "retained": 0, "western_excluded": 0}
            base = {
                "genus": "Packera", "decimalLatitude": 30.51337, "decimalLongitude": -84.52428,
                "stateProvince": "Florida", "county": "Gadsden", "year": 2023, "month": 2, "day": 13,
                "institutionCode": "NCU", "media": [{"type": "StillImage", "identifier": "https://img.example/a.jpg"}],
            }
            # Bare Packera sp. dropped
            ingest_gbif_occurrence_record(
                h, dict(base, key="1", catalogNumber="NCU_BARE_SP", scientificName="Packera sp."),
                "Packera", True, 2026, {}, out_recs, seen, cat_inst, counters,
            )
            self.assertEqual(len(out_recs), 0)

            # SERNEC Packera sp. + taxonRemarks='Packera nov. sp.' retained as Putative_Novel_Query
            ingest_gbif_occurrence_record(
                h, dict(base, key="2", catalogNumber="NCU_NOV_1", scientificName="Packera sp.", taxonRemarks="Packera nov. sp."),
                "Packera", True, 2026, {}, out_recs, seen, cat_inst, counters,
            )
            self.assertEqual(len(out_recs), 1)
            self.assertEqual(out_recs[0]["scientificName"], NOVEL_SPECIES_LABEL)
            self.assertEqual(out_recs[0]["concept_synonymy_status"], NOVEL_CONCEPT_STATUS)
            self.assertTrue(bool(out_recs[0]["is_open_or_hybrid_concept"]))

    def test_eastern_scope_usda_exemption_and_focal_routing(self) -> None:
        df = pd.DataFrame([
            {"catalogNumber": "NCU00470035", "scientificName": NOVEL_SPECIES_LABEL, "species_standardized": NOVEL_SPECIES_LABEL,
             "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "is_open_or_hybrid_concept": 1,
             "stateProvince": "Florida", "county": "Gadsden", "decimalLatitude": 30.51337, "decimalLongitude": -84.52428, "determiner_tier": "Tier_1_Gold"},
            {"catalogNumber": "NCU_WEST_NOV", "scientificName": NOVEL_SPECIES_LABEL, "species_standardized": NOVEL_SPECIES_LABEL,
             "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "is_open_or_hybrid_concept": 1,
             "stateProvince": "California", "county": "Mono", "decimalLatitude": 38.0, "decimalLongitude": -119.0, "determiner_tier": "Tier_1_Gold"},
            {"catalogNumber": "NCU_AUR_1", "scientificName": "Packera aurea", "species_standardized": "Packera aurea",
             "concept_synonymy_status": "Accepted_Sensu_Stricto", "is_open_or_hybrid_concept": 0,
             "stateProvince": "North Carolina", "county": "Orange", "decimalLatitude": 35.9, "decimalLongitude": -79.05, "determiner_tier": "Tier_1_Gold"},
        ])
        keep_e, _ = evaluate_eastern_na_cohort_filter(df, standardize_packera_taxon)
        self.assertTrue(bool(keep_e.iloc[0]))
        self.assertFalse(bool(keep_e.iloc[1]))
        self.assertTrue(bool(keep_e.iloc[2]))

        df_u, u_stats = filter_vouchers_by_usda_county_range(
            df.iloc[[0, 2]].copy(), standardize_taxon_fn=standardize_packera_taxon, allow_network=False, drop_out_of_range=True,
        )
        self.assertEqual(len(df_u), 2)
        self.assertEqual(df_u.iloc[0]["usda_county_status"], "putative_novel_query_exempt")
        self.assertEqual(u_stats.get("putative_novel_query_exempt"), 1)

        # Focal routing via user_query_vouchers.csv attaches NCU00470035 to Packera aurea passively
        focal_only = df.iloc[[2]].copy()
        merged, n_att = attach_routed_novel_queries(focal_only, df.iloc[[0, 2]].copy(), "Packera aurea", PROJECT_ROOT)
        self.assertEqual(n_att, 1)
        self.assertIn("NCU00470035", set(merged["catalogNumber"]))

    def test_step06_retains_disjunct_500km_novel_query_in_stage2_and_stage3(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            assets = StagedGenomicAssets([], [], [], [], [], [], [], [], [], [])
            global_recs = [
                {"genetic_sample_id": f"AUR_{i}", "catalogNumber": f"NCU_A{i}", "species_standardized": "Packera aurea",
                 "decimalLatitude": 35.9, "decimalLongitude": -79.05, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0}
                for i in range(4)
            ] + [
                {"genetic_sample_id": f"OBO_{i}", "catalogNumber": f"NCU_O{i}", "species_standardized": "Packera obovata",
                 "decimalLatitude": 36.0, "decimalLongitude": -81.1, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0}
                for i in range(3)
            ] + [
                # >700 km disjunct FL Panhandle Packera sp. nov. sample
                {"genetic_sample_id": "PACAURFK1M", "catalogNumber": "NCU00470035", "species_standardized": NOVEL_SPECIES_LABEL,
                 "decimalLatitude": 30.51337, "decimalLongitude": -84.52428, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 1}
            ]
            dosage_df = pd.DataFrame([
                {"genetic_sample_id": f"AUR_{i}", "L1": 0.0, "L2": 0.0, "L3": 0.0} for i in range(4)
            ] + [
                {"genetic_sample_id": f"OBO_{i}", "L1": 1.0, "L2": 1.0, "L3": 1.0} for i in range(3)
            ] + [
                {"genetic_sample_id": "PACAURFK1M", "L1": 0.1, "L2": 0.0, "L3": 0.2}
            ])
            vouchers = [{"catalogNumber": "NCU00470035", "species_standardized": NOVEL_SPECIES_LABEL}]
            for intra in (False, True):
                res = resolve_and_stage_dynamic_genomic_cohort(
                    genomics_dir=tmp, out_dir=tmp / f"out_{intra}", assets=assets, global_records=global_recs,
                    global_dosage_df=dosage_df, vouchers=vouchers, exsiccatae_index={}, db_priors={},
                    focal_taxon="Packera aurea", intraspecific_mode=intra, genomic_tier="tier1",
                )
                roles = {r["genetic_sample_id"]: r["role_in_run"] for r in res["records"]}
                self.assertEqual(roles.get("PACAURFK1M"), "query", f"Failed to retain >700 km query when intraspecific={intra}")

    def test_step07_open_set_novel_query_ccs_ucs_and_match_calls(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript unavailable or fast audit active")
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out_json = tmp / "nq_out.json"
            r_script = tmp / "check_nq.R"
            r_script.write_text(
                'source("scripts/analysis/step07_novel_query_utils.R")\n'
                'df <- data.frame(\n'
                '  catalogNumber = c("Q_CCS", "Q_UCS", "Q_MATCH"),\n'
                '  species_standardized = rep("Packera sp. nov.", 3L),\n'
                '  concept_synonymy_status = rep("Putative_Novel_Query", 3L),\n'
                '  min_congener_mahal_d2 = c(28.0, 22.0, 2.0),\n'
                '  osr_df = c(5.0, 5.0, 5.0),\n'
                '  min_congener_taxon = c("Packera aurea", "Packera paupercula", "Packera aurea"),\n'
                '  cda_predicted_taxon = c("Packera aurea", "Packera paupercula", "Packera aurea"),\n'
                '  cda_posterior_prob = c(0.60, 0.55, 0.94),\n'
                '  edaphic_z_score = c(3.2, 1.1, 0.5),\n'
                '  geno_quality_pass = c(TRUE, FALSE, TRUE),\n'
                '  geno_predicted_taxon = c("Packera aurea", "", "Packera aurea"),\n'
                '  geno_posterior_prob = c(0.55, NA_real_, 0.96),\n'
                '  coalescent_gdi = c(0.82, NA_real_, 0.12),\n'
                '  taxonomic_status_call = rep("Ambiguous", 3L),\n'
                '  taxonomic_treatment_broad = rep("Review", 3L),\n'
                '  taxonomic_treatment_subtype = rep("Misidentification_Reassign", 3L),\n'
                '  synthesis_triage_priority = rep("MEDIUM", 3L),\n'
                '  synthesis_triage_action = rep("Review", 3L),\n'
                '  recommended_determination = rep("Packera aurea", 3L),\n'
                '  synthesis_rationale = rep("", 3L),\n'
                '  stringsAsFactors = FALSE\n'
                ')\n'
                'out <- evaluate_step07_novel_query_vouchers(df)\n'
                f'jsonlite::write_json(as.list(stats::setNames(out$taxonomic_treatment_subtype, out$catalogNumber)), {json.dumps(str(out_json))}, auto_unbox = TRUE)\n',
                encoding="utf-8",
            )
            proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"R open-set probe failed:\n{proc.stdout}\n{proc.stderr}")
            calls = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(calls["Q_CCS"], "Candidate_Novel_Species_CCS")
            self.assertEqual(calls["Q_UCS"], "Unconfirmed_Candidate_Species_UCS")
            self.assertEqual(calls["Q_MATCH"], "Conspecific_Morphological_Match")

    def test_step07_open_set_genomic_rejection_coancestry_exclusivity(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript unavailable or fast audit active")
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out_json, r_script = tmp / "osr_geno.json", tmp / "check_osr_geno.R"
            r_script.write_text(
                'source("scripts/analysis/step07_novel_query_utils.R")\n'
                'df <- data.frame(\n'
                '  catalogNumber = c("REF_SER", "Q_EXCL_UCS", "Q_EXCL_CCS", "Q_SHARED_MATCH"),\n'
                '  species_standardized = c("Packera serpenticola", rep("Packera sp. nov.", 3L)),\n'
                '  concept_synonymy_status = c("Accepted", rep("Putative_Novel_Query", 3L)),\n'
                '  min_congener_mahal_d2 = c(1.0, 9.0, 32.0, 2.5),\n'
                '  open_set_df = c(10.0, 10.0, 10.0, 10.0),\n'
                '  open_set_novelty_p = c(0.95, 0.55, 0.004, 0.90),\n'
                '  min_congener_taxon = c("Packera serpenticola", "Packera paupercula", "Packera aurea", "Packera serpenticola"),\n'
                '  cda_predicted_taxon = c("Packera serpenticola", "Packera dubia", "Packera aurea", "Packera serpenticola"),\n'
                '  cda_posterior_prob = c(0.99, 0.42, 0.65, 0.92),\n'
                '  edaphic_z_score = c(0.4, 0.0, 0.0, 0.6),\n'
                '  nearest_type_basionym_edaphic_z = c(0.4, 0.52, 2.45, 0.6),\n'
                '  geno_quality_pass = c(TRUE, TRUE, TRUE, TRUE),\n'
                '  geno_predicted_taxon = c("Packera serpenticola", "Packera serpenticola", "Open_Set_Novel_Lineage", "Packera serpenticola"),\n'
                '  geno_posterior_prob = c(1.0, 1.0, NA_real_, 0.98),\n'
                '  coancestry_cluster = c("Coanc_Cluster_2", "Coanc_Cluster_6", "Coanc_Cluster_1", "Coanc_Cluster_2"),\n'
                '  hybrid_generation_class = c("Pure_Parent_1", "Divergent_NonHybrid_Lineage", "Divergent_NonHybrid_Lineage", "Pure_Parent_1"),\n'
                '  nearest_tree_sister_taxon = c("Packera aurea", "Packera aurea", "Packera aurea", "Packera serpenticola"),\n'
                '  geno_open_set_rejected = c(0L, 0L, 1L, 0L),\n'
                '  taxonomic_status_call = rep("Ambiguous", 4L),\n'
                '  taxonomic_treatment_broad = rep("Review", 4L),\n'
                '  taxonomic_treatment_subtype = rep("Confirmed_Species", 4L),\n'
                '  synthesis_triage_priority = rep("MEDIUM", 4L),\n'
                '  synthesis_triage_action = rep("Review", 4L),\n'
                '  recommended_determination = rep("Packera serpenticola", 4L),\n'
                '  synthesis_rationale = rep("", 4L),\n'
                '  stringsAsFactors = FALSE\n'
                ')\n'
                'out <- evaluate_step07_novel_query_vouchers(df)\n'
                f'jsonlite::write_json(list(sub = as.list(stats::setNames(out$taxonomic_treatment_subtype, out$catalogNumber)), act = as.list(stats::setNames(out$synthesis_triage_action, out$catalogNumber))), {json.dumps(str(out_json))}, auto_unbox = TRUE)\n',
                encoding="utf-8",
            )
            proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"R open-set genomic rejection probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(res["sub"]["Q_EXCL_UCS"], "Unconfirmed_Candidate_Species_UCS")
            self.assertEqual(res["act"]["Q_EXCL_UCS"], "Evaluate_OpenSet_Genomic_Divergent_UCS")
            self.assertEqual(res["sub"]["Q_EXCL_CCS"], "Candidate_Novel_Species_CCS")
            self.assertEqual(res["sub"]["Q_SHARED_MATCH"], "Conspecific_Morphological_Match")


if __name__ == "__main__":
    unittest.main()
