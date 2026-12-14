#!/usr/bin/env python3
"""Unit tests for Step 01 authority leakage, Tier 2 Silver caps, monographer loans, exsiccatae conflict auditing, and type priority."""

from __future__ import annotations

import sqlite3
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

from plantmatics.harvest.intake import harvester as ch
from plantmatics.harvest.authority import taxonomy_authority as ta
from plantmatics.harvest.spatial.coord_hygiene_utils import evaluate_coordinate_centroid_quarantine
from plantmatics.harvest.intake.harvester import EXPORT_COLUMNS, export_curated_table
from plantmatics.harvest.authority.step01_concept_authority_utils import (
    _load_post1980_segregate_specs,
    apply_post1980_segregate_recency_caps,
)
from plantmatics.harvest.authority.taxonomy_authority import (
    apply_corpus_authority_tiers,
    classify_nomenclatural_type_rank,
    classify_nomenclatural_type_subrank,
    discover_corpus_authorities,
    is_excluded_western_region,
    parse_determiner_tier,
    select_cascading_outgroup_anchors,
    stratify_duplicates,
)


class TestStep01AuthorityConflictLoansAndTypes(unittest.TestCase):
    """Authority leakage prevention, Tier 2 Silver guards, monographer loan protection, conflict auditing, and type priority."""

    def test_collector_as_determiner_leakage_decircularization_and_silver_guards(self):
        """Prevent collector leakage, Fuller self-gold circularity, multilingual missing-det promotion, and major-herbarium Silver inflation."""
        self.assertFalse(hasattr(ta, "extract_" + "protologue_authors"))
        t1, _, d1 = parse_determiner_tier("", "J. Undergrad Student", "T.M. Barkley", "", "UNCC", "Granite outcrop", "Shallow sandy soil")
        self.assertEqual((t1, d1), ("Tier_3_Bronze", "J. Undergrad Student"))
        t2, _, _ = parse_determiner_tier("", "J. Generalist", "T.M. Barkley", "", "NCU", "Wake Co., granite flatrock", "Seepage", dynamic_specialists={"mahoney", "kowal"})
        self.assertEqual(t2, "Tier_3_Bronze")
        t3, _, _ = parse_determiner_tier("", "Field Intern", "A.M. Mahoney", "", "UNCC", "Roadside meadow", "", dynamic_specialists={"mahoney"})
        self.assertNotEqual(t3, "Tier_1_Gold")
        tb, _, db = parse_determiner_tier("", "", "T.M. Barkley", "", "UNCC", "Prairie slope", "")
        self.assertEqual((tb, db), ("Tier_3_Bronze", ""))
        for id_by in ("collector", "id. by collector", "det. by collector", "same"):
            self.assertEqual(parse_determiner_tier("", id_by, "T.M. Barkley", "", "UNCC", "Prairie slope", "")[0], "Tier_1_Gold")

        for det_name in ("J. Brandon Fuller", "B. Fuller", "Fuller, J. Brandon"):
            self.assertEqual(parse_determiner_tier(None, det_name, "Field Collector", None, "NCU", "Granite flatrock", None)[0], "Tier_1b_Author_Hypothesis")
            self.assertEqual(parse_determiner_tier(None, det_name, "Field Collector", None, "UNKNOWN_HERB", "Roadside", None)[0], "Tier_1b_Author_Hypothesis")
            self.assertEqual(parse_determiner_tier("Holotype", det_name, "Field Collector", None, "NCU", "Granite flatrock", None)[0], "Tier_0_Type_Anchor")
            self.assertEqual(parse_determiner_tier(None, det_name, "Field Collector", None, "NCU", "Granite flatrock", None, is_open_or_hybrid=True)[0], "Tier_3_Bronze")
        for det_name in ("K. Sprengel", "F. Michaux", "T. O. Fuller"):
            self.assertEqual(parse_determiner_tier(None, det_name, "Field Collector", None, "NCU", "Granite flatrock", None)[0], "Tier_3_Bronze")
            self.assertEqual(parse_determiner_tier(None, det_name, "Field Collector", None, "UNKNOWN_HERB", "Roadside", None)[0], "Tier_3_Bronze")
        for unspec in ("non précisé", "non precise", "indéterminé", "sin determinar"):
            self.assertEqual(parse_determiner_tier(None, unspec, "Field Collector", None, "QFA", "Calcareous riverbank", None)[0], "Tier_3_Bronze")

        # Corpus specialist cap at Tier_2_Silver + major-herbarium general collectors downgraded to Tier_3_Bronze
        rows = [
            {"catalogNumber": f"US_GEN_{i}", "institutionCode": "US", "species_standardized": "Packera aurea",
             "recordedBy": "Jane Collector", "identifiedBy": "Jane Collector", "exsiccatae_key": f"EX_GEN_{i}", "determiner_tier": "Tier_2_Silver"}
            for i in range(1, 6)
        ] + [
            {"catalogNumber": "NCU_SORR_1", "institutionCode": "NCU", "species_standardized": "Packera dubia", "recordedBy": "B. Botanist", "identifiedBy": "Bruce A. Sorrie", "exsiccatae_key": "EX_SORR_1"},
            {"catalogNumber": "NCU_WEAK_1", "institutionCode": "NCU", "species_standardized": "Packera dubia", "recordedBy": "B. Botanist", "identifiedBy": "Alan S. Weakley", "exsiccatae_key": "EX_WEAK_1"},
            {"catalogNumber": "GOLD_EX_1", "institutionCode": "NCU", "species_standardized": "Packera anonyma", "recordedBy": "R. Kral", "identifiedBy": "D. K. Trock", "exsiccatae_key": "EX_SHARED_99"},
            {"catalogNumber": "DUP_EX_2", "institutionCode": "TENN", "species_standardized": "Packera anonyma", "recordedBy": "R. Kral", "identifiedBy": "Unknown Student", "exsiccatae_key": "EX_SHARED_99", "exsiccatae_gold_taxon": "Packera anonyma"},
        ] + [
            {"catalogNumber": f"SPEC_{i}", "institutionCode": inst, "species_standardized": "Packera anonyma", "recordedBy": f"Collector {i}", "identifiedBy": "Z. Q. Asterologist", "exsiccatae_key": f"EX_SPEC_{i}"}
            for i, inst in enumerate(["NCU", "DUKE", "GA", "NCU", "DUKE", "GA", "NCU", "DUKE", "GA", "NCU"], start=1)
        ]
        out = apply_corpus_authority_tiers(pd.DataFrame(rows)).set_index("catalogNumber")
        self.assertEqual(
            (out.loc["US_GEN_1", "determiner_tier"], out.loc["NCU_SORR_1", "determiner_tier"], out.loc["NCU_WEAK_1", "determiner_tier"],
             out.loc["SPEC_1", "determiner_tier"], out.loc["GOLD_EX_1", "determiner_tier"], out.loc["DUP_EX_2", "determiner_tier"]),
            ("Tier_3_Bronze", "Tier_2_Silver", "Tier_1_Gold", "Tier_2_Silver", "Tier_1_Gold", "Tier_2_Silver"),
        )

    def test_discover_corpus_authorities_disqualifies_high_duplicate_disagreement(self):
        """Candidate corpus specialists with >25% cross-duplicate taxonomic disagreement are disqualified."""
        insts = ["NCU", "NY", "MO", "GH", "US", "BRIT"]
        rows = [
            {"catalogNumber": f"CONS-{i:02d}", "institutionCode": insts[i], "scientificName": "Packera obovata",
             "identifiedBy": "E.R. Consistent", "recordedBy": "R. Collector", "recordNumber": str(100 + (i // 2)), "eventDate": "2020-05-10"}
            for i in range(6)
        ] + [
            {"catalogNumber": f"NOISY-{i:02d}", "institutionCode": insts[i], "scientificName": "Packera aurea",
             "identifiedBy": "B.L. Noisy", "recordedBy": "R. Collector", "recordNumber": str(200 + (i % 3)), "eventDate": "2021-04-18"}
            for i in range(6)
        ] + [
            {"catalogNumber": "DUP-PARTNER-200", "institutionCode": "TENN", "scientificName": "Packera obovata", "identifiedBy": "T.M. Barkley", "recordedBy": "R. Collector", "recordNumber": "200", "eventDate": "2021-04-18"},
            {"catalogNumber": "DUP-PARTNER-201", "institutionCode": "DUKE", "scientificName": "Packera obovata", "identifiedBy": "T.M. Barkley", "recordedBy": "R. Collector", "recordNumber": "201", "eventDate": "2021-04-18"},
        ]
        dyn_specs, _ = discover_corpus_authorities(pd.DataFrame(rows))
        self.assertIn("consistent", dyn_specs)
        self.assertNotIn("noisy", dyn_specs)

    def test_stratify_duplicates_conflict_elevation_sqlite_persistence_and_csv(self):
        """Conflicting Bronze home-herbarium duplicate elevates Gold determination without silent relabeling."""
        df_in = pd.DataFrame([
            {"catalogNumber": "NCU-DUP-1", "institutionCode": "NCU", "scientificName": "Packera aurea", "species_raw": "Packera aurea",
             "recordedBy": "J. B. Fuller", "recordNumber": "1042", "identifiedBy": "Field Student", "determiner_tier": "Tier_3_Bronze",
             "type_status": "", "county": "Wake", "stateProvince": "North Carolina", "decimalLatitude": 35.85, "decimalLongitude": -78.55,
             "coordinateUncertainty": 50.0, "year": 2022, "month": 5, "day": 1, "eventDate": "2022-05-01", "regional_group": "Piedmont", "image_path": ""},
            {"catalogNumber": "MO-DUP-2", "institutionCode": "MO", "scientificName": "Packera obovata", "species_raw": "Packera obovata",
             "recordedBy": "J. B. Fuller", "recordNumber": "1042", "identifiedBy": "T.M. Barkley", "determiner_tier": "Tier_1_Gold",
             "type_status": "", "county": "Wake", "stateProvince": "North Carolina", "decimalLatitude": 35.85, "decimalLongitude": -78.55,
             "coordinateUncertainty": 50.0, "year": 2022, "month": 5, "day": 1, "eventDate": "2022-05-01", "regional_group": "Piedmont", "image_path": ""},
        ])
        strat_df = stratify_duplicates(df_in, home_herbarium="NCU")
        self.assertTrue((strat_df["exsiccatae_gold_taxon"] == "Packera obovata").all())
        mo_gold = strat_df[strat_df["catalogNumber"] == "MO-DUP-2"].iloc[0]
        brz_dup = strat_df[strat_df["catalogNumber"] == "NCU-DUP-1"].iloc[0]
        self.assertTrue(bool(mo_gold["is_primary_duplicate"]) and not bool(mo_gold["exsiccatae_taxonomic_conflict"]))
        self.assertTrue(bool(brz_dup["exsiccatae_taxonomic_conflict"]) and not bool(brz_dup["is_primary_duplicate"]))
        self.assertEqual((brz_dup["scientificName"], brz_dup["determiner_tier"], brz_dup["species_raw"], brz_dup["identifiedBy"]),
                         ("Packera aurea", "Tier_3_Bronze", "Packera aurea", "Field Student"))

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            out_csv, db_path = tmp_p / "curated_vouchers.csv", tmp_p / "test_packera.sqlite"
            export_curated_table(strat_df, out_csv, home_herbarium="NCU", db_path=db_path)
            csv_df = pd.read_csv(out_csv)
            self.assertEqual((len(EXPORT_COLUMNS), list(csv_df.columns[: len(EXPORT_COLUMNS)])), (23, EXPORT_COLUMNS))
            self.assertTrue({"exsiccatae_taxonomic_conflict", "exsiccatae_gold_taxon"}.issubset(csv_df.columns))
            with sqlite3.connect(str(db_path)) as conn:
                row_db = conn.execute(
                    "SELECT scientificName, determiner_tier, exsiccatae_taxonomic_conflict, exsiccatae_gold_taxon FROM vouchers WHERE catalogNumber = 'NCU-DUP-1'"
                ).fetchone()
            self.assertEqual((row_db[0], row_db[1], int(row_db[2]), row_db[3]), ("Packera aurea", "Tier_3_Bronze", 1, "Packera obovata"))

    def test_nomenclatural_type_rank_outgroup_priority_and_canadian_western_provinces(self):
        """Verify ICN type ranks, single-sheet type-annotator guard, outgroup type priority, and western province exclusion."""
        self.assertEqual(classify_nomenclatural_type_rank("Holotype of Senecio dubius")[0], 2)
        self.assertEqual(classify_nomenclatural_type_rank("Isolectotype")[0], 2)
        self.assertEqual(classify_nomenclatural_type_rank("Paratype")[0], 1)
        self.assertEqual(classify_nomenclatural_type_rank("Syntype")[0], 1)
        self.assertEqual(classify_nomenclatural_type_rank("Not a type"), (0, "None"))
        self.assertEqual(classify_nomenclatural_type_rank(None), (0, "None"))
        self.assertGreater(classify_nomenclatural_type_subrank("Holotype"), classify_nomenclatural_type_subrank("Isotype"))
        self.assertGreater(classify_nomenclatural_type_subrank("Syntype"), classify_nomenclatural_type_subrank("Paratype"))
        self.assertEqual(classify_nomenclatural_type_subrank("Not a type"), 0.0)

        leak_rows = [
            {"catalogNumber": "TYPE-SINGLE-1", "institutionCode": "NCU", "scientificName": "Packera aurea", "identifiedBy": "Q.Z. Singleannotator", "recordedBy": "A", "recordNumber": "10", "type_status": "Holotype", "eventDate": "1950-05-01"},
            {"catalogNumber": "TYPE-MULTI-1", "institutionCode": "NCU", "scientificName": "Packera aurea", "identifiedBy": "M.K. Multiannotator", "recordedBy": "B", "recordNumber": "20", "type_status": "Holotype", "eventDate": "1960-05-01"},
            {"catalogNumber": "NONTYPE-MULTI-2", "institutionCode": "NY", "scientificName": "Packera aurea", "identifiedBy": "M.K. Multiannotator", "recordedBy": "C", "recordNumber": "21", "type_status": "None", "eventDate": "1962-05-01"},
        ]
        dyn_leak, _ = discover_corpus_authorities(pd.DataFrame(leak_rows))
        self.assertTrue("singleannotator" not in dyn_leak and "multiannotator" in dyn_leak)

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            holo_img, para_img = tmp_p / "holo.jpg", tmp_p / "para.jpg"
            Image.new("RGB", (400, 400), color=(120, 120, 120)).save(holo_img)
            Image.new("RGB", (420, 420), color=(120, 120, 120)).save(para_img)
            rows = [
                {"catalogNumber": "HOLO-01", "scientificName": "Packera aurea", "species_raw": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_1_Gold", "type_status": "Holotype", "is_primary_duplicate": True, "image_path": str(holo_img)},
                {"catalogNumber": "PARA-01", "scientificName": "Packera aurea", "species_raw": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_1_Gold", "type_status": "Paratype", "is_primary_duplicate": True, "image_path": str(para_img)},
            ]
            for idx in range(5):
                hi_img = tmp_p / f"gold_{idx}.jpg"
                Image.new("RGB", (600, 600), color=(120, 120, 120)).save(hi_img)
                rows.append({"catalogNumber": f"GOLD-NONTYPE-{idx:02d}", "scientificName": "Packera aurea", "species_raw": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_1_Gold", "type_status": "None", "is_primary_duplicate": True, "image_path": str(hi_img)})
            out_dfs, counts, brk = select_cascading_outgroup_anchors(pd.DataFrame(rows), outgroup_taxa=["Packera aurea"], max_anchors=3, workspace_dir=tmp_p)
            self.assertEqual((counts["Packera aurea"], list(out_dfs[0]["catalogNumber"])[:2]), (3, ["HOLO-01", "PARA-01"]))
            self.assertEqual((brk["Packera aurea"]["Type_Specimens"], brk["Packera aurea"]["Tier_0_Primary_Type"], brk["Packera aurea"]["Tier_0_Secondary_Type"]), (2, 1, 1))

        for prov in ("BC", "British Columbia", "AB", "Alberta", "SK", "Saskatchewan", "YT", "Yukon", "Yukon Territory", "NT", "Northwest Territories", "NU", "Nunavut"):
            self.assertTrue(is_excluded_western_region(prov, exclude_western=True))
        self.assertTrue(is_excluded_western_region(None, lat=None, lon=None, exclude_western=True, is_type_specimen=False))
        self.assertTrue(is_excluded_western_region("", lat=np.nan, lon=np.nan, exclude_western=True, is_type_specimen=False))
        self.assertFalse(is_excluded_western_region(None, lat=None, lon=None, exclude_western=True, is_type_specimen=True))
        self.assertFalse(is_excluded_western_region("North Carolina", lat=None, lon=None, exclude_western=True, is_type_specimen=False))
        self.assertFalse(is_excluded_western_region("Ontario", lat=None, lon=None, exclude_western=True, is_type_specimen=False))

    def test_monographer_loans_batch_demotion_segregate_caps_and_coord_quarantine(self):
        """Verify nomenclatural adjustment isolation, monographer loan protection, per-institution batch demotion, segregate caps, and coord quarantine."""
        self.assertNotEqual(parse_determiner_tier("None", "Nomenclatural Adjustment", "D. K. Trock", "", "NCU", "Orange Co.", "Forest", dynamic_specialists={"trock", "weakley"}, dynamic_herbaria={"NCU"})[0], "Tier_1_Gold")

        for spec in ("A.M. Mahoney", "R.R. Kowal", "D.K. Trock", "T.M. Barkley 2002", "J.F. Bain", "J.L. Golden", "C.C. Freeman", "G.L. Nesom", "E.R. Moore", "A.S. Weakley", "D.E. Boufford"):
            self.assertEqual(parse_determiner_tier("None", spec, "J. Collector", "", "NCU", "Chapel Hill", "Forest")[0], "Tier_1_Gold")
        self.assertEqual(parse_determiner_tier("None", "L.J. Uttal", "J. Collector", "", "VPI", "Blacksburg", "Glade")[0], "Tier_3_Bronze")
        self.assertEqual(parse_determiner_tier("Holotype", "L.J. Uttal", "J. Collector", "", "VPI", "Blacksburg", "Glade")[0], "Tier_1_Gold")
        self.assertEqual(parse_determiner_tier("None", "E.L. Greene", "J. Collector", "", "NCU", "Chapel Hill", "Forest")[0], "Tier_2_Silver")

        batch_rows = [
            {"catalogNumber": "NCU_NOM_ADJ_01", "institutionCode": "NCU", "scientificName": "Packera dubia", "species_raw": "Packera dubia", "type_status": "None", "identifiedBy": "Nomenclatural Adjustment", "recordedBy": "A. S. Weakley", "dateIdentified": "", "locality": "Chapel Hill", "habitat": "Woods"},
            {"catalogNumber": "NCU_BATCH_PERSONAL_01", "institutionCode": "NCU", "scientificName": "Packera dubia", "species_raw": "Packera dubia", "type_status": "None", "identifiedBy": "D. K. Trock", "recordedBy": "D. K. Trock", "dateIdentified": "", "locality": "Chapel Hill", "habitat": "Woods"},
            {"catalogNumber": "TENN_DATED", "institutionCode": "TENN", "scientificName": "Packera anonyma", "species_raw": "Packera anonyma", "type_status": "None", "identifiedBy": "T.M. Barkley", "recordedBy": "Coll 99", "dateIdentified": "2002-05-01", "locality": "Rocky slope", "habitat": "Woods"},
            {"catalogNumber": "MO_SINGLE", "institutionCode": "MO", "scientificName": "Packera anonyma", "species_raw": "Packera anonyma", "type_status": "None", "identifiedBy": "T.M. Barkley", "recordedBy": "Coll 98", "dateIdentified": "", "locality": "Rocky slope", "habitat": "Woods"},
        ] + [
            {"catalogNumber": f"NCU_BATCH_HIST_{i:02d}", "institutionCode": "NCU", "scientificName": "Packera dubia", "species_raw": "Packera dubia", "type_status": "None", "identifiedBy": "D. K. Trock", "recordedBy": f"Hist{i:02d}", "dateIdentified": "", "locality": "Chapel Hill", "habitat": "Woods"}
            for i in range(26)
        ] + [
            {"catalogNumber": f"TENN_UND_{i:02d}", "institutionCode": "TENN", "scientificName": "Packera anonyma", "species_raw": "Packera anonyma", "type_status": "None", "identifiedBy": "T.M. Barkley", "recordedBy": f"Batch{i:02d}", "dateIdentified": "", "locality": "Knox Co.", "habitat": "Meadow"}
            for i in range(28)
        ] + [
            {"catalogNumber": f"LOAN_MAHONEY_{i:02d}", "institutionCode": ["NCU", "WIS", "MO", "NY"][i % 4], "scientificName": ["Packera paupercula", "Packera plattensis", "Packera aurea", "Packera obovata"][i % 4],
             "species_raw": ["Packera paupercula", "Packera plattensis", "Packera aurea", "Packera obovata"][i % 4], "type_status": "None", "identifiedBy": "A.M. Mahoney", "recordedBy": f"Loan{i:02d}", "dateIdentified": "", "locality": "Bluff", "habitat": "Glade"}
            for i in range(32)
        ]
        tm = dict(zip(*(apply_corpus_authority_tiers(pd.DataFrame(batch_rows))[["catalogNumber", "determiner_tier"]].values.T)))
        self.assertNotEqual(tm["NCU_NOM_ADJ_01"], "Tier_1_Gold")
        self.assertEqual((tm["NCU_BATCH_HIST_00"], tm["NCU_BATCH_PERSONAL_01"], tm["TENN_UND_00"], tm["TENN_DATED"], tm["MO_SINGLE"], tm["LOAN_MAHONEY_00"]),
                         ("Tier_2_Silver", "Tier_1_Gold", "Tier_2_Silver", "Tier_1_Gold", "Tier_1_Gold", "Tier_1_Gold"))

        with tempfile.TemporaryDirectory() as td:
            db_p = Path(td) / "seg.sqlite"
            with sqlite3.connect(str(db_p)) as c:
                c.execute("CREATE TABLE taxon_backbone_profiles (species_standardized TEXT, publication_year INT, basionym_name TEXT, accepted_authorship TEXT, homotypic_synonyms_json TEXT, publication_citation TEXT);")
                c.execute("INSERT INTO taxon_backbone_profiles VALUES ('Packera dubia', 1999, 'Cineraria dubia', '(Spreng.) Trock & Mabb.', '[\"Cineraria dubia Spreng.\"]', '');")
                c.execute("INSERT INTO taxon_backbone_profiles VALUES ('Packera serpenticola', 2014, '', 'Boufford, Kartesz, S.H.Shi & R.Zhou', '[]', 'Phytoneuron 2014');")
            segs = _load_post1980_segregate_specs(db_p)
            self.assertTrue("Packera dubia" not in segs and "clay" in segs["Packera serpenticola"][2])
            df_s = pd.DataFrame([
                {"catalogNumber": "MODERN_NO_IDYR", "species_standardized": "Packera anonyma", "species_raw": "Packera anonyma", "determiner_tier": "Tier_1_Gold", "stateProvince": "NC", "county": "Clay", "year": 2019},
                {"catalogNumber": "OLD_BUF_50KM", "species_standardized": "Packera anonyma", "species_raw": "Senecio anonymus", "determiner_tier": "Tier_1_Gold", "stateProvince": "NC", "county": "Macon", "decimalLatitude": 35.12, "decimalLongitude": -83.55, "year": 1985},
            ])
            cs = apply_post1980_segregate_recency_caps(df_s, db_path=db_p).set_index("catalogNumber")
            self.assertEqual((cs.loc["MODERN_NO_IDYR", "determiner_tier"], cs.loc["OLD_BUF_50KM", "determiner_tier"]), ("Tier_1_Gold", "Tier_2_Silver"))

        ch._DYNAMIC_SYNONYM_TO_CANONICAL["packera millefolia"] = "Packera millefolia"
        try:
            self.assertEqual((ch.standardize_packera_taxon("Packera millefolia"), ch.standardize_packera_taxon("Packera millefolium")), ("Packera millefolium", "Packera millefolium"))
        finally:
            ch._DYNAMIC_SYNONYM_TO_CANONICAL["packera millefolia"] = "Packera millefolium"
        sg = {"counties": {"north carolina|orange": {"centroid_lat": 36.0610, "centroid_lon": -79.1205}}}
        self.assertEqual(evaluate_coordinate_centroid_quarantine(35.9108, -79.0505, locality="Morgan Creek bluff", is_type_specimen=True), (True, "herbarium_institution_rooftop"))
        self.assertEqual(evaluate_coordinate_centroid_quarantine(36.0610, -79.1205, locality="Rocky ridge along Eno River", county="Orange", state_prov="NC", is_type_specimen=True, us_spatial_graph=sg), (True, "county_centroid_suspect"))
        self.assertEqual(evaluate_coordinate_centroid_quarantine(35.5000, -80.0000, locality="Granite outcrop ridge", issues={"COORDINATE_ROUNDED"}), (False, ""))


if __name__ == "__main__":
    unittest.main()
