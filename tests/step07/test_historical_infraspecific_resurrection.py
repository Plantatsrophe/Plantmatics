#!/usr/bin/env python3
"""Regression tests for Stage 6B historical infraspecific & heterotypic resurrection engine."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import sys
import tempfile
import unittest
from typing import Any, Dict

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import (
    PLANTMATICS_SCHEMA_USER_VERSION, get_db_connection, replace_voucher_historical_concepts,
    upsert_historical_infraspecific_concepts, upsert_taxon_backbone_profiles, upsert_taxon_synonyms, upsert_vouchers_records,
)
from plantmatics.core.db.schema.db_schema import _CANONICAL_VOUCHERS_COLS
from plantmatics.harvest.curation.step01_exsiccatae_fingerprint import resolve_gold_exsiccatae_consensus
from plantmatics.harvest.authority.step01_historical_infraspecific_utils import _match_text_to_concept_or_autonym, extract_voucher_historical_concept_links
from plantmatics.harvest.authority.taxonomy_authority import stratify_duplicates
from plantmatics.harvest.authority.build_historical_infraspecific_registry import build_genus_historical_registry_from_db
from plantmatics.pipeline.campaigns.step07_infraspecific_monograph_utils import build_focal_stage6b_markdown_section, compute_stage6_aligned_verdict_text
from tests._fixtures._r_session import figures_enabled, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

SKIP_R_COND = (
    os.environ.get("PLANTMATICS_FAST_AUDIT") == "1"
    or os.environ.get("PLANTMATICS_FAST_AUDIT") == "1"
    or shutil.which("Rscript") is None
)

_PERL_ESC_RE = re.compile(r"(\\[sdwbSDWB]|\(\?:)")


class TestHistoricalInfraspecificRegistryAndParser(unittest.TestCase):
    """Verify Tier-A SQLite invariance, pre-lumping slip recovery, superseding rules, and pure POSIX ERE."""

    def test_sqlite_invariance_and_prelumping_slip_recovery(self) -> None:
        with tempfile.TemporaryDirectory(prefix="hist_infra_db_") as td:
            db_p = Path(td) / "test_plantmatics.sqlite"
            conn = open_cloned_test_db(db_p)
            try:
                v_cols = [r[1] for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()]
                self.assertEqual(tuple(v_cols), tuple(_CANONICAL_VOUCHERS_COLS))
                self.assertEqual(len(v_cols), 54)
                u_ver = conn.execute("PRAGMA user_version;").fetchone()[0]
                self.assertEqual(u_ver, PLANTMATICS_SCHEMA_USER_VERSION)

                upsert_taxon_backbone_profiles(conn, [
                    {
                        "species_standardized": "Packera obovata",
                        "target_genus": "Packera",
                        "heterotypic_synonyms_json": json.dumps([
                            "Senecio rotundus (Britton) Small",
                            "Senecio obovatus var. rotundus Britton",
                            "Senecio elliottii Torr. & A.Gray",
                        ]),
                    },
                    {"species_standardized": "Packera anonyma", "target_genus": "Packera", "heterotypic_synonyms_json": json.dumps(["Senecio smallii f. tristis Fernald"])},
                    {"species_standardized": "Packera aurea", "target_genus": "Packera", "heterotypic_synonyms_json": json.dumps(["Senecio aureus f. ecoronatus Fernald"])},
                    {
                        "species_standardized": "Packera dubia", "target_genus": "Packera",
                        "heterotypic_synonyms_json": json.dumps([
                            "Senecio tomentosus Michx.", "Cineraria heterophylla Pursh",
                            "Senecio integrifolius var. heterophyllus Nutt.",
                            "Cineraria integrifolius var. heterophyllus Nutt.",
                            "Cineraria integrifolia var. minor Pursh",
                            "Senecio alabamensis Britton ex Small",
                            "Senecio tomentosus f. alabamensis (Britton ex Small) Fernald",
                        ]),
                    },
                ])
                upsert_taxon_synonyms(conn, {
                    "packera paupercula var. balsamitae (muhl. ex willd.) mohlenbr.": "Packera paupercula",
                    "packera paupercula var. savannarum r.r.kowal": "Packera paupercula",
                    "senecio gaspensis var. victorinii j.rousseau": "Packera paupercula",
                })
                upsert_vouchers_records(conn, [
                    # 1. Bare binomial folder hiding a 1978 Kowal var. balsamitae slip -> active Candidate_Concept
                    {
                        "catalogNumber": "NCU_BALS_1", "institutionCode": "NCU",
                        "species_standardized": "Packera paupercula", "species_raw": "Packera paupercula",
                        "scientificName": "Packera paupercula", "identifiedBy": "",
                        "determiner_tier": "Tier_3_Bronze", "qc_status": "PASS",
                        "verbatim_identification_history": "Senecio pauperculus var. balsamitae | det. R. R. Kowal | 1978-06-10; Packera paupercula | det. Folder Move | 2015",
                    },
                    # 2. Older balsamitae slip superseded by newer 2006 Kowal var. savannarum slip
                    {
                        "catalogNumber": "WIS_SAV_1", "institutionCode": "WIS",
                        "species_standardized": "Packera paupercula", "species_raw": "Packera paupercula var. savannarum",
                        "scientificName": "Packera paupercula", "identifiedBy": "R. R. Kowal",
                        "determiner_tier": "Tier_1_Gold", "identification_year": 2006, "qc_status": "PASS",
                        "verbatim_identification_history": "Senecio pauperculus var. balsamitae | det. Collector | 1952",
                    },
                    # 3. Modernized heterotypic type -> links strictly to victorinii; forma holotype stays isolated; georef type hydrates LC
                    {"catalogNumber": "CAN_VICT_TYPE", "institutionCode": "CAN", "species_standardized": "Packera paupercula", "species_raw": "Packera paupercula var. paupercula", "scientificName": "Packera paupercula var. paupercula", "type_status": "Isotype", "determiner_tier": "Tier_0_Type", "year": 1945, "qc_status": "PASS", "verbatim_identification_history": "Senecio gaspensis var. victorini | det. J. Rousseau | 1950"},
                    {"catalogNumber": "NY_ALAB_HOLO", "institutionCode": "NY", "species_standardized": "Packera dubia", "species_raw": "Senecio alabamensis Britton", "scientificName": "Packera dubia", "typified_basionym": "Senecio alabamensis", "type_status": "Holotype", "determiner_tier": "Tier_0_Type", "stateProvince": "Alabama", "county": "Houston", "decimalLatitude": 31.2167, "decimalLongitude": -85.3833, "qc_status": "PASS"},
                    {"catalogNumber": "GH_TRIST_HOLO", "institutionCode": "GH", "species_standardized": "Packera anonyma", "species_raw": "Senecio smallii f. tristis Fernald", "scientificName": "Packera anonyma", "typified_basionym": "Senecio smallii", "type_status": "Holotype", "determiner_tier": "Tier_0_Type", "stateProvince": "Virginia", "county": "Brunswick County", "qc_status": "PASS"},
                ])

                concepts, vhc = build_genus_historical_registry_from_db(conn, workspace_root=Path(td))
                upsert_historical_infraspecific_concepts(conn, concepts)
                replace_voucher_historical_concepts(conn, vhc)

                c_by_id = {c["concept_id"]: c for c in concepts}
                # Pure forma vs basionym-backed forma + current vs historical status differentiation
                self.assertEqual(c_by_id["packera_aurea__ecoronatus"]["concept_eval_tier"], "Sporadic_Forma_Polymorphism")
                self.assertEqual(c_by_id["packera_dubia__alabamensis"]["concept_eval_tier"], "Full_Resurrection_Test")
                self.assertEqual(c_by_id["packera_paupercula__savannarum"]["current_taxonomic_status"], "Currently_Recognized_Variety")
                self.assertEqual(c_by_id["packera_paupercula__appalachiana"]["current_taxonomic_status"], "Currently_Recognized_Variety")
                self.assertEqual(c_by_id["packera_paupercula__balsamitae"]["current_taxonomic_status"], "Historical_Synonym")
                self.assertEqual(c_by_id["packera_dubia__alabamensis"]["current_taxonomic_status"], "Historical_Synonym")
                # Replaced homotypic core synonyms of Packera dubia must NOT become candidate segregates
                for excl_cid in ("packera_dubia__tomentosa", "packera_dubia__tomentosus", "packera_dubia__heterophylla", "packera_dubia__minor"):
                    self.assertNotIn(excl_cid, c_by_id)
                fake_comp = [({"concept_id": "packera_dubia__heterophylla", "canonical_concept": "Packera dubia var. heterophylla", "concept_eval_tier": "Full_Resurrection_Test"}, {"heterophylla", "heterophyllus", "minor"}, {("cineraria", "heterophylla")})]
                for excl_txt in ("Cineraria heterophylla Pursh", "Senecio integrifolius var. heterophyllus Nutt.", "Cineraria integrifolia var. minor Pursh"):
                    self.assertIsNone(_match_text_to_concept_or_autonym(excl_txt, "Packera dubia", fake_comp))
                # Zero Perl regex escapes across all generated POSIX ERE strings
                for c in concepts:
                    ere = str(c.get("synonym_regex_posix") or "")
                    self.assertIsNone(_PERL_ESC_RE.search(ere), f"Perl escape leaked into {c['concept_id']}: {ere}")

                vhc_map = {(r["catalogNumber"], r["concept_id"]): r for r in vhc}
                r_bals = vhc_map[("NCU_BALS_1", "packera_paupercula__balsamitae")]
                self.assertEqual(r_bals["is_superseded_by_specialist"], 0)
                self.assertAlmostEqual(float(r_bals["authority_weight"]), 0.85, places=2)

                self.assertEqual(vhc_map[("WIS_SAV_1", "packera_paupercula__balsamitae")]["is_superseded_by_specialist"], 1)
                self.assertEqual(vhc_map[("WIS_SAV_1", "packera_paupercula__savannarum")]["is_superseded_by_specialist"], 0)

                self.assertIn(("CAN_VICT_TYPE", "packera_paupercula__victorinii"), vhc_map)
                self.assertNotIn(("CAN_VICT_TYPE", "packera_paupercula__autonym_paupercula"), vhc_map)
                self.assertAlmostEqual(float(c_by_id["packera_dubia__alabamensis"]["locus_classicus_lat"]), 31.2167, places=3)
                self.assertIn("Houston", str(c_by_id["packera_dubia__alabamensis"]["locus_classicus_counties"]))
                self.assertNotIn("GH_TRIST_HOLO", str(c_by_id["packera_anonyma__smallii"]["type_catalog_numbers"]))
            finally:
                conn.close()

    def test_post_collection_specialist_exsiccatae_priority_over_collector_self_id(self) -> None:
        import pandas as pd

        df_uttal = pd.DataFrame([
            {
                "catalogNumber": "NCU00040582", "institutionCode": "NCU",
                "species_standardized": "Packera paupercula", "species_raw": "Packera paupercula var. appalachiana A.M.Mahoney",
                "recordedBy": "Uttal, Leonard J.", "recordNumber": "6413", "eventDate": "1969-05-08",
                "identifiedBy": "McKenzie Mahoney, Alison", "determiner_tier": "Tier_1_Gold", "usda_county_status": "in_range",
            },
            {
                "catalogNumber": "VPI-V-0016606", "institutionCode": "VPI",
                "species_standardized": "Packera plattensis", "species_raw": "Packera plattensis",
                "recordedBy": "L.J. Uttal", "recordNumber": "6413", "eventDate": "1969-05-08",
                "identifiedBy": "L.J. Uttal", "determiner_tier": "Tier_1_Gold", "usda_county_status": "in_range",
            },
            {
                "catalogNumber": "VPI-V-0016614", "institutionCode": "VPI",
                "species_standardized": "Packera plattensis", "species_raw": "Packera plattensis",
                "recordedBy": "L. J. Uttal", "recordNumber": "6413", "eventDate": "1969-05-08",
                "identifiedBy": "L. J. Uttal", "determiner_tier": "Tier_1_Gold", "usda_county_status": "in_range",
            },
        ])
        strat = stratify_duplicates(df_uttal).set_index("catalogNumber")
        self.assertFalse(bool(strat.loc["NCU00040582", "exsiccatae_taxonomic_conflict"]))
        self.assertTrue(bool(strat.loc["VPI-V-0016606", "exsiccatae_taxonomic_conflict"]))
        self.assertTrue(bool(strat.loc["VPI-V-0016614", "exsiccatae_taxonomic_conflict"]))
        self.assertEqual(strat.loc["NCU00040582", "exsiccatae_gold_taxon"], "Packera paupercula")
        self.assertEqual(strat.loc["VPI-V-0016606", "exsiccatae_gold_taxon"], "Packera paupercula")
        best_tx, multi_g, _ = resolve_gold_exsiccatae_consensus([
            {"tx": "Packera paupercula", "tier": "Tier_1_Gold", "extra": False, "pre_conf": False, "recordedBy": "L. J. Uttal", "identifiedBy": "R. R. Kowal", "species_raw": "Packera paupercula var. appalachiana"},
            {"tx": "Packera plattensis", "tier": "Tier_1_Gold", "extra": False, "pre_conf": False, "recordedBy": "L. J. Uttal", "identifiedBy": "L. J. Uttal", "species_raw": "Packera plattensis"},
        ])
        self.assertEqual((best_tx, multi_g), ("Packera paupercula", False))

    def test_stage6b_markdown_differentiates_currently_recognized_vs_historical_varieties(self) -> None:
        import csv

        with tempfile.TemporaryDirectory(prefix="stage6b_md_") as td:
            rep_dir = Path(td) / "06_lineage_diagnosability" / "outputs" / "reports"
            rep_dir.mkdir(parents=True, exist_ok=True)
            rows = [
                {
                    "parent_species": "Packera paupercula", "concept_id": "packera_paupercula__balsamitae",
                    "canonical_concept": "Packera paupercula var. balsamitae", "current_taxonomic_status": "Historical_Synonym",
                    "recommended_packera_var_name": "Packera paupercula var. balsamitae (Muhl. ex Willd.) Mohlenbr.",
                    "nomenclatural_action_needed": "Existing_Packera_Comb_Available", "publication_year": "1803",
                    "anchor_mode": "Physical_Types_and_Slips", "n_physical_sheets": "126", "n_cand_anchors": "172",
                    "n_ss_anchors": "484", "min_group_oof_recall": "0", "d_edaph": "0.516",
                    "taxonomic_verdict": "Retain_in_Synonymy",
                },
                {
                    "parent_species": "Packera paupercula", "concept_id": "packera_paupercula__appalachiana",
                    "canonical_concept": "Packera paupercula var. appalachiana", "current_taxonomic_status": "Currently_Recognized_Variety",
                    "recommended_packera_var_name": "Packera paupercula var. appalachiana A.M.Mahoney",
                    "nomenclatural_action_needed": "Existing_Packera_Comb_Available", "publication_year": "2008",
                    "anchor_mode": "Physical_Types_and_Slips", "n_physical_sheets": "28", "n_cand_anchors": "36",
                    "n_ss_anchors": "607", "min_group_oof_recall": "0.6944", "d_edaph": "",
                    "taxonomic_verdict": "Retain_Recognized_Variety_Pending_Evidence",
                },
                {
                    "parent_species": "Packera paupercula", "concept_id": "packera_paupercula__savannarum",
                    "canonical_concept": "Packera paupercula var. savannarum", "current_taxonomic_status": "Currently_Recognized_Variety",
                    "recommended_packera_var_name": "Packera paupercula var. savannarum R.R.Kowal",
                    "nomenclatural_action_needed": "Existing_Packera_Comb_Available", "publication_year": "2008",
                    "anchor_mode": "Physical_Types_and_Slips", "n_physical_sheets": "162", "n_cand_anchors": "235",
                    "n_ss_anchors": "576", "min_group_oof_recall": "0.5200", "d_edaph": "0.720",
                    "taxonomic_verdict": "Reduce_to_Synonymy",
                },
                {
                    "parent_species": "Packera paupercula", "concept_id": "packera_paupercula__flavovirens",
                    "canonical_concept": "Packera paupercula var. flavovirens", "current_taxonomic_status": "Historical_Synonym",
                    "recommended_packera_var_name": "Packera paupercula var. flavovirens",
                    "nomenclatural_action_needed": "Requires_Packera_Comb_Nov", "publication_year": "1900",
                    "anchor_mode": "Physical_Under_8", "n_physical_sheets": "1", "n_cand_anchors": "1",
                    "n_ss_anchors": "623", "min_group_oof_recall": "", "d_edaph": "",
                    "taxonomic_verdict": "Data_Deficient_Needs_Types_or_Topotypes",
                },
            ]
            with (rep_dir / "historical_infraspecific_audit.csv").open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
            lines, parsed = build_focal_stage6b_markdown_section(focal_std="Packera paupercula", s6_rep_dir=rep_dir, section_num=4)
            md_txt = "\n".join(lines)
            self.assertIn("Currently Recognized Variety", md_txt)
            self.assertIn("Historical Synonym", md_txt)
            self.assertIn("`Retain_Recognized_Variety_Pending_Evidence` (keep current varietal rank; pending further evidence)", md_txt)
            self.assertIn("`Reduce_to_Synonymy` (demote into synonymy; equivalence confirmed)", md_txt)
            self.assertIn("`Retain_in_Synonymy` (keep in synonymy)", md_txt)
            self.assertLess(md_txt.index("var. *appalachiana*"), md_txt.index("var. *balsamitae*"))
            call_txt = compute_stage6_aligned_verdict_text(
                focal_std="Packera paupercula", s3={"gmm_optimal_k": 1, "n_cohesive_cryptic_otus": 0, "n_subspecies_ecotype": 0},
                s6_diag_rows=[], s6b_audit_rows=parsed, n_purged_otus=10, n_purged_sheets=5,
            )
            self.assertIn("retained it at varietal rank pending targeted verification", call_txt)
            self.assertIn("affirmative morphological and ecological equivalence bar", call_txt)


_WARM_R_STAGE6B_CODE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]; work_dir <- args[2L]
suppressPackageStartupMessages({ library(jsonlite); library(DBI); library(RSQLite) })

# A. Verify Stage 3 retired blind `has_infra` noise when GMM K=1 and niche/phenology are uniform
df_k1_noise <- data.frame(
  catalogNumber = sprintf("OBO_%02d", 1:16),
  plant_individual_id = 0L,
  species_standardized = rep("Packera obovata", 16L),
  species_raw = c(rep("Packera obovata", 14L), "Packera obovata var. rotundus", "Packera obovata var. elliottii"),
  determiner_tier = c(rep("Tier_1_Gold", 14L), "Tier_3_Bronze", "Tier_3_Bronze"),
  decimalLatitude = seq(35.5, 36.2, length.out = 16L),
  decimalLongitude = seq(-80.5, -79.8, length.out = 16L),
  phenological_state = rep("anthesis", 16L),
  doy = rep(112.0, 16L), delta_doy_resid = rep(0.5, 16L),
  PC1 = seq(-0.3, 0.3, length.out = 16L), PC2 = rep(0.02, 16L),
  can1 = seq(-0.3, 0.3, length.out = 16L), can2 = rep(0.02, 16L),
  cda_predicted_taxon = rep("Packera obovata", 16L), cda_posterior_prob = rep(0.95, 16L),
  self_morph_mahal_d2 = rep(0.8, 16L),
  edaphic_best_fit_taxon = rep("Packera obovata", 16L),
  edaphic_niche_overlap_d = rep(0.92, 16L), edaphic_z_score = rep(0.4, 16L),
  gmm_cluster = rep(1L, 16L), morphometric_outlier_flag = rep(FALSE, 16L),
  morph_tier_source = rep("Basal_Rosette", 16L), basal_leaf_count = rep(3L, 16L),
  stringsAsFactors = FALSE
)
res_s3_k1 <- apply_taxonomic_decision_matrix(df_k1_noise, intraspecific_mode = TRUE, gmm_two_delta_bic = 0.0, opts = list(demo = TRUE))

# B. Synthetic SQLite DB & cohort testing PU holdout, Species vs Variety vs Priority Merge vs Synonymy, & Stage 6A/6B unification
db_file <- file.path(work_dir, "stage6b_test.sqlite")
con <- DBI::dbConnect(RSQLite::SQLite(), db_file)
DBI::dbExecute(con, "CREATE TABLE vouchers (catalogNumber TEXT PRIMARY KEY, species_standardized TEXT, qc_status TEXT, type_status TEXT, decimalLongitude REAL, determiner_tier TEXT);")
DBI::dbExecute(con, "CREATE TABLE historical_infraspecific_concepts (
  concept_id TEXT PRIMARY KEY, parent_species TEXT, canonical_concept TEXT, epithet_key TEXT,
  original_rank TEXT, concept_eval_tier TEXT, current_taxonomic_status TEXT, basionym_name TEXT, publication_year INTEGER,
  recommended_packera_var_name TEXT, nomenclatural_action_needed TEXT, synonyms_json TEXT,
  synonym_regex_posix TEXT, type_catalog_numbers TEXT, locus_classicus_state TEXT,
  locus_classicus_counties TEXT, locus_classicus_lat REAL, locus_classicus_lon REAL,
  locus_classicus_radius_km REAL, protologue_ecoregions TEXT, protologue_substrate TEXT,
  diagnostic_organs_note TEXT, updated_at TEXT
);")
DBI::dbExecute(con, "CREATE TABLE voucher_historical_concepts (
  catalogNumber TEXT, concept_id TEXT, parent_species TEXT, canonical_concept TEXT,
  assignment_role TEXT, assignment_source TEXT, authority_tier TEXT, authority_weight REAL,
  matched_raw_text TEXT, annotation_year INTEGER, is_nomenclatural_type INTEGER,
  is_superseded_by_specialist INTEGER, superseded_to_concept TEXT, updated_at TEXT,
  PRIMARY KEY (catalogNumber, concept_id)
);")

set.seed(123L)
N <- 108L
# 1..20: Sensu stricto core (Piedmont, 2x, stoloniferous, low wool)
# 21..36: Concept A (1898 species candidate: Coastal Savanna, 4x cytotype barrier + gdi=0.82)
# 37..50: Concept B1 (1902 valid recognized variety: Ozark Highlands carbonate, no DNA -> Candidate_Species_Pending_DNA)
# 51..60: Concept B2 (2006 younger duplicate of B1 -> merges into 1902 B1 by affirmative equivalence & ICN priority)
# 61..70: Concept C (1930 plastic historical synonym overlapping sensu stricto in Piedmont -> Retain_in_Synonymy)
# 71..80: Unannotated sympatric Ozark sheets -> held out in U_sym & high-posterior ones enter ledger
# 81..94: Concept D (1985 currently recognized variety with moderate partial divergence -> Retain_Recognized_Variety_Pending_Evidence)
# 95..108: Concept E (1960 currently recognized variety indistinguishable from ss -> affirmative Reduce_to_Synonymy)
cats <- sprintf("V_%03d", seq_len(N))
reg_grp <- c(rep("Piedmont", 20L), rep("Southeastern_Plains", 16L), rep("Ozark_Highlands", 24L), rep("Piedmont", 10L), rep("Ozark_Highlands", 10L), rep("Piedmont", 28L))
lats <- c(runif(20L, 35.5, 36.3), runif(16L, 31.8, 32.5), runif(24L, 37.0, 37.6), runif(10L, 35.6, 36.2), runif(10L, 37.1, 37.5), runif(14L, 35.5, 36.3), runif(14L, 35.5, 36.3))
lons <- c(runif(20L, -80.5, -79.5), runif(16L, -84.5, -83.8), runif(24L, -92.8, -91.8), runif(10L, -80.4, -79.6), runif(10L, -92.6, -92.0), runif(14L, -80.5, -79.5), runif(14L, -80.5, -79.5))

pc1 <- c(rnorm(20L, -2.5, 0.30), rnorm(16L, 3.8, 0.28), rnorm(24L, 0.2, 0.30), rnorm(10L, -2.4, 0.35), rnorm(10L, 0.25, 0.25), rnorm(14L, -2.25, 0.45), rnorm(14L, -2.5, 0.30))
pc2 <- c(rnorm(20L, -1.5, 0.30), rnorm(16L, -1.2, 0.30), rnorm(24L, 3.4, 0.28), rnorm(10L, -1.4, 0.35), rnorm(10L, 3.45, 0.22), rnorm(14L, -1.30, 0.45), rnorm(14L, -1.5, 0.30))
ect1 <- pc1 * 0.9 + rnorm(N, 0, 0.15)
stolon <- c(rnorm(20L, 0.85, 0.05), rnorm(16L, 0.05, 0.03), rnorm(24L, 0.12, 0.04), rnorm(10L, 0.83, 0.06), rnorm(10L, 0.11, 0.04), rnorm(14L, 0.82, 0.07), rnorm(14L, 0.85, 0.05))
wool <- c(rnorm(20L, -2.0, 0.4), rnorm(16L, -1.8, 0.4), rnorm(24L, 6.5, 0.5), rnorm(10L, -1.9, 0.4), rnorm(10L, 6.6, 0.4), rnorm(14L, -1.75, 0.55), rnorm(14L, -2.0, 0.4))
ph <- c(rnorm(20L, 5.2, 0.2), rnorm(16L, 4.5, 0.2), rnorm(24L, 7.5, 0.2), rnorm(10L, 5.3, 0.2), rnorm(10L, 7.5, 0.2), rnorm(14L, 5.65, 0.25), rnorm(14L, 5.2, 0.2))
sand <- c(rnorm(20L, 45, 5), rnorm(16L, 88, 3), rnorm(24L, 22, 4), rnorm(10L, 46, 5), rnorm(10L, 21, 4), rnorm(14L, 52, 6), rnorm(14L, 45, 5))
ploidy <- c(rep(2L, 20L), rep(4L, 16L), rep(NA_integer_, 72L))
gdi <- c(rep(0.10, 20L), rep(0.82, 16L), rep(NA_real_, 72L))
eco6a <- c(rep("Ecotype_1_fine_soil_ph_Low", 20L), rep("Ecotype_3_fine_soil_sand_High", 16L), rep("Ecotype_2_fine_soil_ph_High", 24L), rep("Ecotype_1_fine_soil_ph_Low", 10L), rep("Ecotype_2_fine_soil_ph_High", 10L), rep("Ecotype_1_fine_soil_ph_Low", 28L))

df_sim <- data.frame(
  catalogNumber = cats, plant_individual_id = 0L, institutionCode = rep(c("NCU", "MO", "NY", "US"), length.out = N),
  species_standardized = rep("Packera testtaxon", N), species_raw = rep("Packera testtaxon", N),
  determiner_tier = rep("Tier_1_Gold", N), is_type_specimen = seq_len(N) %in% c(1L, 21L, 37L),
  type_status = ifelse(seq_len(N) %in% c(1L, 21L, 37L), "Holotype", ""),
  typified_basionym = ifelse(seq_len(N) == 1L, "Packera testtaxon", ifelse(seq_len(N) == 21L, "Senecio alpha", ifelse(seq_len(N) == 37L, "Packera testtaxon var. beta", ""))),
  concept_synonymy_status = ifelse(seq_len(N) == 21L, "Heterotypic_Synonym", ifelse(seq_len(N) == 37L, "Infraspecific_Taxon", "Homotypic_Synonym")),
  exsiccatae_key = paste0("coll_", seq_len(N)), stateProvince = rep("NC", N), county = rep("Wake", N),
  regional_group = reg_grp, decimalLatitude = lats, decimalLongitude = lons,
  is_calibrated_mm = TRUE, is_centroid_or_inst_coord = 0L, is_edaphic_eligible_coord = TRUE,
  is_active_anthesis = TRUE, hopkins_adjusted_doy = c(rep(110, 20L), rep(138, 16L), rep(112, 72L)),
  PC1 = pc1, PC2 = pc2, PC3 = rnorm(N, 0, 0.4), ECT_PC1 = ect1, ECT_PC2 = pc2 * 0.8,
  solidity = plogis(pc1 * 0.3), circularity = plogis(-pc2 * 0.2), aspect_ratio = exp(pc1 * 0.15),
  stolon_bridge_score = stolon, blade_cie_l_q85_sheet_delta = wool, log1p_capitulum_count = rep(2.2, N),
  fine_soil_ph = ph, fine_soil_sand = sand, lithic_outcrop_index = plogis((ph - 6.0) * 1.5),
  bio1_temp_mean = rnorm(N, 15, 1.2), bio12_precip_annual = rnorm(N, 1150, 80),
  voucher_ploidy_level = ploidy, coalescent_gdi = gdi, ecotype_regime = eco6a,
  sensu_stricto_ecotype_regime = rep("Ecotype_1_fine_soil_ph_Low", N),
  morph_tier_source = rep("Basal_Rosette", N), stringsAsFactors = FALSE
)

DBI::dbWriteTable(con, "vouchers", data.frame(
  catalogNumber = cats, species_standardized = "Packera testtaxon", qc_status = "PASS",
  type_status = df_sim$type_status, decimalLongitude = lons, determiner_tier = "Tier_1_Gold", stringsAsFactors = FALSE
), append = TRUE)

c_tbl <- data.frame(
  concept_id = c("packera_testtaxon__alpha", "packera_testtaxon__beta", "packera_testtaxon__beta_young", "packera_testtaxon__gamma", "packera_testtaxon__delta", "packera_testtaxon__epsilon", "packera_testtaxon__ecoronata"),
  parent_species = rep("Packera testtaxon", 7L),
  canonical_concept = c("Packera testtaxon var. alpha", "Packera testtaxon var. beta", "Packera testtaxon var. beta_young", "Packera testtaxon var. gamma", "Packera testtaxon var. delta", "Packera testtaxon var. epsilon", "Packera testtaxon f. ecoronata"),
  epithet_key = c("alpha", "beta", "beta_young", "gamma", "delta", "epsilon", "ecoronata"),
  original_rank = c("species_basionym", "var.", "var.", "var.", "var.", "var.", "f."),
  concept_eval_tier = c(rep("Full_Resurrection_Test", 6L), "Sporadic_Forma_Polymorphism"),
  current_taxonomic_status = c("Historical_Synonym", "Currently_Recognized_Variety", "Currently_Recognized_Variety", "Historical_Synonym", "Currently_Recognized_Variety", "Currently_Recognized_Variety", "Historical_Synonym"),
  basionym_name = c("Senecio alpha", "Packera testtaxon var. beta", "Packera testtaxon var. beta_young", "Senecio gamma", "Packera testtaxon var. delta", "Packera testtaxon var. epsilon", "Senecio testtaxon f. ecoronata"),
  publication_year = c(1898L, 1902L, 2006L, 1930L, 1985L, 1960L, 1945L),
  recommended_packera_var_name = c("Packera testtaxon var. alpha", "Packera testtaxon var. beta", "Packera testtaxon var. beta_young", "Packera testtaxon var. gamma", "Packera testtaxon var. delta", "Packera testtaxon var. epsilon", "Packera testtaxon f. ecoronata"),
  nomenclatural_action_needed = c("Requires_Packera_Comb_et_Stat_Nov", "Existing_Packera_Comb_Available", "Existing_Packera_Comb_Available", "Requires_Packera_Comb_Nov", "Existing_Packera_Comb_Available", "Existing_Packera_Comb_Available", "Sporadic_Forma_No_Varietal_Transfer"),
  synonyms_json = rep("[]", 7L), synonym_regex_posix = rep("^$", 7L),
  type_catalog_numbers = c("V_021", "V_037", "", "", "", "", ""),
  locus_classicus_state = c("GA", "MO", "MO", "NC", "NC", "NC", "NC"), locus_classicus_counties = rep("", 7L),
  locus_classicus_lat = c(32.1, 37.3, 37.3, 35.9, 35.9, 35.9, 35.9), locus_classicus_lon = c(-84.1, -92.3, -92.3, -80.0, -80.0, -80.0, -80.0),
  locus_classicus_radius_km = rep(35.0, 7L),
  protologue_ecoregions = c("Southeastern Plains", "Ozark Highlands", "Ozark Highlands", "Piedmont", "Piedmont", "Piedmont", "Piedmont"),
  protologue_substrate = c("Coastal_Sand", "Carbonate_Limestone", "Carbonate_Limestone", "Upland", "Upland", "Upland", "Upland"),
  diagnostic_organs_note = rep("test", 7L), updated_at = rep("2026-12-05", 7L), stringsAsFactors = FALSE
)
DBI::dbWriteTable(con, "historical_infraspecific_concepts", c_tbl, append = TRUE)

vhc_tbl <- rbind(
  data.frame(catalogNumber = "V_001", concept_id = "packera_testtaxon__autonym", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon var. testtaxon", assignment_role = "Homotypic_Parent_Type", assignment_source = "Nomenclatural_Type", authority_tier = "Tier_0_Type", authority_weight = 1.0, matched_raw_text = "Packera testtaxon", annotation_year = 1850L, is_nomenclatural_type = 1L, is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE),
  data.frame(catalogNumber = cats[21:36], concept_id = "packera_testtaxon__alpha", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon var. alpha", assignment_role = "Candidate_Concept", assignment_source = "Specialist_Annotation", authority_tier = "Tier_1_Gold", authority_weight = c(1.0, rep(0.85, 15L)), matched_raw_text = "Senecio alpha", annotation_year = 1990L, is_nomenclatural_type = c(1L, rep(0L, 15L)), is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE),
  data.frame(catalogNumber = cats[37:50], concept_id = "packera_testtaxon__beta", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon var. beta", assignment_role = "Candidate_Concept", assignment_source = "Specialist_Annotation", authority_tier = "Tier_1_Gold", authority_weight = c(1.0, rep(0.85, 13L)), matched_raw_text = "var. beta", annotation_year = 2002L, is_nomenclatural_type = c(1L, rep(0L, 13L)), is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE),
  data.frame(catalogNumber = cats[51:60], concept_id = "packera_testtaxon__beta_young", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon var. beta_young", assignment_role = "Candidate_Concept", assignment_source = "Specialist_Annotation", authority_tier = "Tier_1_Gold", authority_weight = 0.85, matched_raw_text = "var. beta_young", annotation_year = 2006L, is_nomenclatural_type = 0L, is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE),
  data.frame(catalogNumber = cats[61:70], concept_id = "packera_testtaxon__gamma", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon var. gamma", assignment_role = "Candidate_Concept", assignment_source = "Historical_Annotation_Slip", authority_tier = "Tier_2_Silver", authority_weight = 0.85, matched_raw_text = "var. gamma", annotation_year = 1940L, is_nomenclatural_type = 0L, is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE),
  data.frame(catalogNumber = cats[81:94], concept_id = "packera_testtaxon__delta", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon var. delta", assignment_role = "Candidate_Concept", assignment_source = "Specialist_Annotation", authority_tier = "Tier_1_Gold", authority_weight = 0.85, matched_raw_text = "var. delta", annotation_year = 1995L, is_nomenclatural_type = 0L, is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE),
  data.frame(catalogNumber = cats[95:108], concept_id = "packera_testtaxon__epsilon", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon var. epsilon", assignment_role = "Candidate_Concept", assignment_source = "Specialist_Annotation", authority_tier = "Tier_1_Gold", authority_weight = 0.85, matched_raw_text = "var. epsilon", annotation_year = 1995L, is_nomenclatural_type = 0L, is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE),
  data.frame(catalogNumber = "V_005", concept_id = "packera_testtaxon__ecoronata", parent_species = "Packera testtaxon", canonical_concept = "Packera testtaxon f. ecoronata", assignment_role = "Forma_Polymorphism", assignment_source = "Primary_Voucher_Label", authority_tier = "Tier_2_Silver", authority_weight = 0.85, matched_raw_text = "f. ecoronata", annotation_year = 1950L, is_nomenclatural_type = 0L, is_superseded_by_specialist = 0L, superseded_to_concept = "", updated_at = "2026", stringsAsFactors = FALSE)
)
DBI::dbWriteTable(con, "voucher_historical_concepts", vhc_tbl, append = TRUE)
DBI::dbDisconnect(con)

# Verify PU sympatric holdout directly on beta (including underscore ecoregion & accepted varietal type mask)
anc_sim <- select_adaptive_reference_anchors(df_sim)
acc_var_type_active <- (anc_sim$anchor_tier_source[37L] == "Tier_0_Type_Anchor") && (anc_sim$anchor_tier_source[21L] == "Passive_Heterotypic_Type_Audit")
pu_beta <- build_concept_pu_partition(df_sim, c_tbl[c_tbl$concept_id == "packera_testtaxon__beta", , drop = FALSE], vhc_tbl, "Packera testtaxon")
df_lt <- df_sim[1:6, , drop = FALSE]; df_lt$catalogNumber <- paste0("LT_", 1:6); df_lt$decimalLatitude <- NA_real_; df_lt$decimalLongitude <- NA_real_; df_lt$stateProvince <- "MO"; df_lt$county <- "Taney"; df_lt$locality <- "dolomite limestone glade"; df_lt$habitat_text_class <- "Calcareous_Glade"
c_lt <- c_tbl[c_tbl$concept_id == "packera_testtaxon__beta", , drop = FALSE]; c_lt$locus_classicus_counties <- "Taney"
pu_lt <- build_concept_pu_partition(df_lt, c_lt, vhc_tbl[0L, , drop = FALSE], "Packera testtaxon")
df_tf <- df_sim[1:8, , drop = FALSE]; df_tf$catalogNumber <- paste0("TF_", 1:8); df_tf$decimalLatitude <- 31.22 + seq(0, 0.25, length.out = 8L); df_tf$decimalLongitude <- -85.38; df_tf$county <- c("Houston", rep("", 7L)); df_tf$is_type_specimen <- c(TRUE, rep(FALSE, 7L))
c_tf <- c_tbl[c_tbl$concept_id == "packera_testtaxon__alpha", , drop = FALSE]; c_tf$locus_classicus_lat <- 32.8; c_tf$locus_classicus_lon <- -86.2; c_tf$locus_classicus_counties <- "Autauga"; c_tf$locus_classicus_radius_km <- 50.0
vhc_tf <- vhc_tbl[1L, , drop = FALSE]; vhc_tf$catalogNumber <- "TF_1"; vhc_tf$concept_id <- "packera_testtaxon__alpha"; vhc_tf$assignment_role <- "Candidate_Concept"; vhc_tf$is_nomenclatural_type <- 1L
pu_tf <- build_concept_pu_partition(df_tf, c_tf, vhc_tf, "Packera testtaxon")
pu_no_leak <- acc_var_type_active && (length(intersect(pu_beta$idx_usym, pu_beta$idx_ss)) == 0L) && all(71:80 %in% pu_beta$idx_usym) && (length(pu_lt$idx_label_topo) == 6L) && all(abs(pu_lt$w_cand[match(pu_lt$idx_label_topo, pu_lt$idx_cand)] - 0.50) < 1e-6) && (length(pu_tf$idx_topo) == 7L)

lin6a <- assign_stage06_candidate_lineages(df_sim, min_n = 5L)
mc6a <- select_stage06_morph_features(df_sim, lineage_vec = lin6a$lineage)
oof6a <- run_candidate_lineage_oof_cda(df_sim, lin6a$lineage, mc6a)
pw6a <- augment_pairwise_niche_and_pheno(df_sim, lin6a$lineage, oof6a$pair_df)
key6a <- build_dichotomous_key_table(df_sim, lin6a$lineage)
diag6a <- adjudicate_lineage_ranks(df_sim, lin6a, oof6a, pw6a, key6a, "Packera testtaxon")

rep_dir <- file.path(work_dir, "reports"); fig_dir <- file.path(work_dir, "figures")
dir.create(rep_dir, recursive = TRUE); dir.create(fig_dir, recursive = TRUE)
s6b <- run_stage06b_historical_resurrection(df_sim, lin6a, diag6a, "Packera testtaxon", rep_dir, fig_dir, db_path = db_file)

aud <- s6b$audit_6b
png_p <- file.path(fig_dir, "Figure_Infraspecific_Resurrection_Packera_testtaxon.png")
det_p <- file.path(rep_dir, "curatorial_infraspecific_determinations.csv")
forma_p <- file.path(rep_dir, "forma_polymorphism_audit.csv")

# Verify equal-prior Platt calibration does not collapse minority recall under 1:15 class imbalance
pl_imb <- calibrate_oof_platt_probs_r(c(rnorm(150L, -1.6, 0.9), rnorm(10L, 1.6, 0.9)), c(rep(0L, 150L), rep(1L, 10L)))
platt_bal_ok <- mean(pl_imb$probs_oof[151:160] >= 0.50) >= 0.70 && mean(pl_imb$probs_oof[1:150] < 0.50) >= 0.70

write_json(list(
  s3_k1_calls = unique(as.character(res_s3_k1$taxonomic_treatment_subtype)),
  pu_no_leak = pu_no_leak, platt_bal_ok = platt_bal_ok,
  has_a20_cols = all(c("conformal_singleton_sep_rate_a20", "zj_tol_sep_50") %in% names(aud)),
  verdicts = stats::setNames(as.list(as.character(aud$taxonomic_verdict)), as.character(aud$concept_id)),
  pending_dna = stats::setNames(as.list(as.logical(aud$candidate_species_pending_dna)), as.character(aud$concept_id)),
  merged_into = stats::setNames(as.list(as.character(aud$merged_into_priority_concept)), as.character(aud$concept_id)),
  matched_6a = stats::setNames(as.list(as.character(aud$matched_stage6a_ecotype)), as.character(aud$concept_id)),
  diag6a_bas = stats::setNames(as.list(as.character(s6b$diag_6a$available_basionym)), as.character(s6b$diag_6a$candidate_lineage)),
  has_key_md = nzchar(s6b$key_md),
  png_exists = file.exists(png_p) && (file.info(png_p)$size > 5000),
  det_count = if (file.exists(det_p)) nrow(utils::read.csv(det_p)) else 0L,
  forma_exists = file.exists(forma_p)
), out_json, auto_unbox = TRUE)
"""


@unittest.skipIf(SKIP_R_COND, "Skipping warm-R Stage 6B resurrection suite under fast audit or missing Rscript.")
class TestWarmRStage06BResurrectionEngine(unittest.TestCase):
    """End-to-end warm-R tests for PU holdout, 4-tier verdicts, priority merging, Stage 6A/6B unification, and 300-DPI plate."""

    res: Dict[str, Any] = {}

    @classmethod
    def setUpClass(cls) -> None:
        with tempfile.TemporaryDirectory(prefix="stage6b_warm_r_") as td:
            tmp = Path(td)
            r_p, out_j = tmp / "probe_s6b.R", tmp / "out.json"
            r_p.write_text(_WARM_R_STAGE6B_CODE, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(r_p), str(out_j), str(tmp)], stage_key="step07", cwd=PROJECT_ROOT, skip_figures=not figures_enabled())
            if proc.returncode != 0:
                raise AssertionError(f"Warm R Stage 6B probe failed ({proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
            cls.res = json.loads(out_j.read_text(encoding="utf-8"))

    def test_retired_stage3_has_infra_and_pu_non_circularity(self) -> None:
        s3_c = self.res["s3_k1_calls"]
        s3_list = [s3_c] if isinstance(s3_c, str) else list(s3_c)
        self.assertEqual(s3_list, ["Confirmed_Species"])
        self.assertTrue(self.res["pu_no_leak"])

    def test_four_tier_verdicts_priority_merge_stage6a_unification_and_outputs(self) -> None:
        self.assertTrue(self.res["has_a20_cols"])
        v = self.res["verdicts"]
        self.assertEqual(v["packera_testtaxon__alpha"], "Resurrect_as_Distinct_Species")
        self.assertEqual(v["packera_testtaxon__beta"], "Retain_Recognized_Variety")
        self.assertTrue(self.res["pending_dna"]["packera_testtaxon__beta"])
        # Younger currently recognized sister variety (2006) merges into elder 1902 variety by ICN priority -> Reduce_to_Synonymy
        self.assertEqual(v["packera_testtaxon__beta_young"], "Reduce_to_Synonymy")
        self.assertEqual(self.res["merged_into"]["packera_testtaxon__beta_young"], "Packera testtaxon var. beta")
        # Historical plastic synonym fails 75% rule & niche shift -> Retain_in_Synonymy
        self.assertEqual(v["packera_testtaxon__gamma"], "Retain_in_Synonymy")
        # Currently recognized variety with partial divergence stays retained pending evidence (symmetric burden of proof)
        self.assertEqual(v["packera_testtaxon__delta"], "Retain_Recognized_Variety_Pending_Evidence")
        # Currently recognized variety clearing all 4 affirmative equivalence gates reduces to synonymy
        self.assertEqual(v["packera_testtaxon__epsilon"], "Reduce_to_Synonymy")
        self.assertTrue(self.res["platt_bal_ok"])
        # Unsupervised Stage 6A ecotypes adopt validated Stage 6B ICN names
        self.assertTrue(nz := bool(self.res["matched_6a"]["packera_testtaxon__beta"]))
        self.assertTrue(nz)
        self.assertTrue(self.res["has_key_md"])
        if figures_enabled():
            self.assertTrue(self.res["png_exists"])
        self.assertGreaterEqual(int(self.res["det_count"]), 5)
        self.assertTrue(self.res["forma_exists"])


if __name__ == "__main__":
    unittest.main()
