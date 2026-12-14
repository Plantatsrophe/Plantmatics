#!/usr/bin/env python3
"""Unit tests for Step 01 dynamic authority engine, concept tracking, backbone lumping guards, and geographic scopes."""

from __future__ import annotations

import importlib
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import pandas as pd

from plantmatics.harvest.intake import harvester as ch
from plantmatics.harvest.authority import taxonomy_authority as ta
from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.core.db.schema.db_schema import PLANTMATICS_SCHEMA_USER_VERSION
from plantmatics.harvest.intake.harvester import (
    EXPORT_COLUMNS,
    VoucherHarvester,
    _GBIF_SYNONYM_CACHE,
    expand_taxon_synonyms_gbif,
    export_curated_table,
    harvest_taxa_occurrences,
    standardize_packera_taxon,
)
from plantmatics.harvest.authority.step01_concept_authority_utils import (
    apply_concept_and_segregate_recency_caps,
    backfill_sqlite_voucher_concepts,
    extract_identification_year,
    extract_typified_basionym,
    has_open_nomenclature_qualifier,
    is_interspecific_hybrid_formula,
    parse_voucher_taxonomic_concept,
)
from plantmatics.harvest.authority.taxonomy_authority import (
    apply_corpus_authority_tiers,
    discover_corpus_authorities,
    parse_determiner_tier,
    select_cascading_outgroup_anchors,
    stratify_duplicates,
)
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

CONCEPT_COLUMNS = (
    "typified_basionym", "verbatim_taxon_concept", "concept_synonymy_status",
    "identification_year", "is_open_or_hybrid_concept",
)


def _occ_rec(key: int, cat: str, sci: str, state: str = "North Carolina", lat=35.9, lon=-79.0, **extra) -> dict:
    rec = {
        "key": key, "catalogNumber": cat, "institutionCode": "NCU", "scientificName": sci, "stateProvince": state,
        "county": "Orange", "decimalLatitude": lat, "decimalLongitude": lon, "coordinateUncertaintyInMeters": 50.0,
        "year": 2020, "month": 5, "day": 10, "recordedBy": f"Collector {key}", "recordNumber": str(key),
        "identifiedBy": "T.M. Barkley", "media": [{"identifier": f"https://example.org/{cat}.jpg", "type": "StillImage", "format": "image/jpeg"}],
    }
    rec.update(extra)
    return rec


class TestDynamicAuthorityConceptsAndBackbone(unittest.TestCase):
    """Dynamic authority engine, checklist blocking, concept tracking, rescue passes, and geographic scopes."""

    def test_layer1_monographers_checklist_blocking_surname_qualification_and_self_id(self):
        """Verify core Gold, bare-surname/flora Bronze blocking, regional Silver (+Holotype Gold), and Layer 3 self-ID/multi-institution rules."""
        for det in ("C. C. Freeman", "W. A. Weber", "G. L. Nesom", "J. L. Golden", "L. D. Estes", "Dwayne Estes", "T.M. Barkley", "Debra K. Trock", "R.R. Kowal", "J.F. Bain"):
            self.assertEqual(parse_determiner_tier(None, det, "Collector", None, "SMALL", "Meadow", None)[0], "Tier_1_Gold")
        for non_gold in ("L. J. Uttal", "Uttal, Leonard J."):
            self.assertEqual(parse_determiner_tier(None, non_gold, "Collector", None, "VPI", "Glade", None)[0], "Tier_3_Bronze")
        for bare in ("J. Estes", "S. Freeman", "J. Packer", "S. Fuller", "M. Turner", "K. Weber"):
            self.assertEqual(parse_determiner_tier(None, bare, bare, None, "SMALL", "Meadow", None)[0], "Tier_3_Bronze")
        for flora in ("Weakley 2015", "Flora of Virginia (Weakley)", "FNA", "Kartesz", "BONAP", "sensu T.M. Barkley"):
            self.assertEqual(parse_determiner_tier(None, flora, "Field Collector", None, "NCU", "Rich calcareous slope", "Seepage")[0], "Tier_3_Bronze")
        for reg in ("A. Cronquist", "J. M. Greenman", "Á. Löve", "R. Spellenberg", "R. W. Pippen", "M. L. Fernald", "P. A. Rydberg", "A. A. Heller", "R. Kral", "R. K. Godfrey", "B. A. Sorrie", "J. L. Strother", "B. L. Turner", "A. Gray", "C. Jeffrey", "J. K. Small"):
            self.assertEqual(parse_determiner_tier(None, reg, "Collector", None, "SMALL", "Meadow", None)[0], "Tier_2_Silver")
            self.assertEqual(parse_determiner_tier("Holotype", reg, "Collector", None, "SMALL", "Meadow", None)[0], "Tier_1_Gold")
        # Verbatim history cannot override explicit generalist; regional collector-ref promotes only when explicitly referenced
        self.assertEqual(parse_determiner_tier(None, "Undergraduate Botany Class", "Collector", "Det. T.M. Barkley, 1978", "NCU", "Cliff", "Limestone")[0], "Tier_3_Bronze")
        self.assertEqual(parse_determiner_tier(None, "", "Julian Campbell", None, "EKY", "Limestone glade", None)[0], "Tier_3_Bronze")
        self.assertEqual(parse_determiner_tier(None, "det. by collector", "Julian Campbell", None, "EKY", "Limestone glade", None)[0], "Tier_2_Silver")

        # Multi-institution specialist promotes to Tier_2_Silver; local/generic/self-ID collectors stay Bronze
        rows = [
            {"catalogNumber": f"LOAN_{i:02d}", "institutionCode": inst, "scientificName": "Packera streptanthifolia", "species_raw": "Packera streptanthifolia", "identifiedBy": "Dr. Elena V. Monographia, 2019", "recordedBy": f"C{i}", "type_status": "None", "determiner_tier": "Tier_3_Bronze", "locality": "Subalpine meadow", "habitat": "Talus"}
            for i, inst in enumerate(["COLO", "RM", "UTC", "COLO", "RM"])
        ] + [
            {"catalogNumber": f"LOCAL_NCU_{i:02d}", "institutionCode": "NCU", "scientificName": "Packera streptanthifolia", "species_raw": "Packera streptanthifolia", "identifiedBy": "M. Localcollector", "recordedBy": "M. Localcollector", "type_status": "None", "determiner_tier": "Tier_2_Silver", "locality": "Roadside clearing", "habitat": "Woods"}
            for i in range(6)
        ] + [
            {"catalogNumber": f"GENERIC_{i:02d}", "institutionCode": inst, "scientificName": "Packera streptanthifolia", "species_raw": "Packera streptanthifolia", "identifiedBy": "Herbarium Staff", "recordedBy": "Unknown", "type_status": "None", "determiner_tier": "Tier_3_Bronze", "locality": "Detailed locality", "habitat": "Slope"}
            for i, inst in enumerate(["NCU", "MO", "NY", "US", "GH"])
        ] + [
            {"catalogNumber": f"REG_UNIV_{i:02d}", "institutionCode": "REG_UNIV", "scientificName": "Packera streptanthifolia", "species_raw": "Packera streptanthifolia", "identifiedBy": f"Curator Person{i}", "recordedBy": "Regional Collector", "type_status": "None", "determiner_tier": "Tier_3_Bronze", "locality": "Limestone bluff", "habitat": "Outcrop"}
            for i in range(12)
        ] + [
            {"catalogNumber": f"SELF_{inst}_{i}", "institutionCode": inst, "scientificName": "Packera aurea" if i % 2 == 0 else "Packera anonyma", "identifiedBy": "H.E. Generalcollector", "recordedBy": "H.E. Generalcollector", "recordNumber": str(100 + i), "type_status": "None", "eventDate": "2018-05-10"}
            for i, inst in enumerate(["NCU", "NY", "MO", "US", "GH", "DUKE"])
        ]
        df = pd.DataFrame(rows)
        dyn_specs, dyn_herbs = discover_corpus_authorities(df)
        self.assertTrue("monographia" in dyn_specs and "REG_UNIV" in dyn_herbs)
        for blocked in ("localcollector", "staff", "herbarium", "generalcollector"):
            self.assertNotIn(blocked, dyn_specs)
        tm = dict(zip(*(apply_corpus_authority_tiers(df, dynamic_specialists=dyn_specs, dynamic_herbaria=dyn_herbs)[["catalogNumber", "determiner_tier"]].values.T)))
        self.assertEqual((tm["LOAN_00"], tm["LOAN_04"], tm["LOCAL_NCU_00"], tm["GENERIC_00"], tm["REG_UNIV_00"]),
                         ("Tier_2_Silver", "Tier_2_Silver", "Tier_3_Bronze", "Tier_3_Bronze", "Tier_3_Bronze"))

    def test_gbif_synonym_expansion_no_packera_lumping_and_infraspecific_persistence(self):
        """Verify GBIF synonym expansion, no Packera->Packera heterotypic lumping, barcode namespacing, and infraspecific persistence."""
        mock_sp = MagicMock()
        mock_sp.name_backbone.return_value = {"usageKey": 999123, "acceptedUsageKey": 999123, "canonicalName": "Packera neomexicana", "scientificName": "Packera neomexicana (A.Gray) W.A.Weber & Á.Löve"}
        mock_sp.name_usage.return_value = {"results": [
            {"canonicalName": "Senecio neomexicanus", "scientificName": "Senecio neomexicanus A.Gray"},
            {"canonicalName": "Cineraria neomexicana", "scientificName": "Cineraria neomexicana Hort."},
        ]}
        _GBIF_SYNONYM_CACHE.pop("packera neomexicana", None)
        with patch("plantmatics.harvest.intake.harvester.species", mock_sp):
            expanded = expand_taxon_synonyms_gbif("Packera neomexicana")
        self.assertTrue({"Packera neomexicana", "Senecio neomexicanus", "Cineraria neomexicana"}.issubset(expanded))
        self.assertEqual(standardize_packera_taxon("Senecio neomexicanus A.Gray"), "Packera neomexicana")
        self.assertEqual(standardize_packera_taxon("Cineraria neomexicana"), "Packera neomexicana")
        self.assertEqual(standardize_packera_taxon("Packera cana (Hook.) W.A.Weber & Á.Löve"), "Packera cana")

        for k in ("packera pseudaurea", "senecio aureus", "senecio streptanthifolius"):
            ch._DYNAMIC_SYNONYM_TO_CANONICAL.pop(k, None)
            _GBIF_SYNONYM_CACHE.pop(k, None)
        mock_bb = MagicMock()
        mock_bb.name_backbone.side_effect = lambda **kw: (
            {"canonicalName": "Packera pseudaurea", "species": "Packera aurea", "accepted": "Packera aurea"} if "pseudaurea" in str(kw.get("name", "")).lower()
            else {"canonicalName": "Senecio aureus", "species": "Packera aurea", "accepted": "Packera aurea"} if "senecio aureus" in str(kw.get("name", "")).lower()
            else {"usageKey": 888456, "acceptedUsageKey": 888000, "canonicalName": "Senecio streptanthifolius", "species": "Packera streptanthifolia", "accepted": "Packera streptanthifolia"}
        )
        mock_bb.name_usage.return_value = {"results": []}
        with patch("plantmatics.harvest.intake.harvester.species", mock_bb):
            self.assertEqual(standardize_packera_taxon("Packera pseudaurea var. semicordata"), "Packera pseudaurea")
            self.assertEqual(standardize_packera_taxon("Senecio aureus L."), "Packera aurea")
            self.assertEqual(standardize_packera_taxon("Senecio streptanthifolius Greene"), "Packera streptanthifolia")

        var_recs = [
            {"key": 55101, "scientificName": "Packera pseudaurea (Rydb.) W.A.Weber & Á.Löve var. semicordata", "infraspecificEpithet": "semicordata", "taxonRank": "VARIETY", "stateProvince": "Wisconsin", "decimalLatitude": 43.1, "decimalLongitude": -89.4, "year": 1995, "month": 5, "recordedBy": "T.M. Barkley", "identifiedBy": "Debra K. Trock", "recordNumber": "2022-014", "media": [{"identifier": "https://example.com/s1.jpg", "type": "StillImage"}], "catalogNumber": "12345", "institutionCode": "WIS"},
            {"key": 55102, "scientificName": "Packera pseudaurea var. semicordata", "stateProvince": "Minnesota", "decimalLatitude": 44.9, "decimalLongitude": -93.2, "eventDate": "1988-01-01", "year": 1988, "month": 1, "day": 1, "recordedBy": "T.M. Barkley", "identifiedBy": "Debra K. Trock", "recordNumber": "2022-015", "media": [{"identifier": "https://example.com/s2.jpg", "type": "StillImage"}], "catalogNumber": "12345", "institutionCode": "MIN"},
        ]
        with patch("plantmatics.harvest.intake.harvester.occ.search", side_effect=lambda **kw: {"results": [] if ("typeStatus" in kw or kw.get("country") == "CA") else var_recs, "count": 2}):
            df_v = VoucherHarvester(taxa=["Packera pseudaurea"], expand_synonyms=False).harvest()
        self.assertEqual((set(df_v["catalogNumber"]), set(df_v["infraspecific_taxon"])), ({"WIS_12345", "MIN_12345"}, {"var. semicordata"}))
        self.assertTrue(df_v["coordinateUncertainty"].isna().all())
        min_row = df_v[df_v["catalogNumber"] == "MIN_12345"].iloc[0]
        self.assertTrue(pd.isna(min_row["month"]) and pd.isna(min_row["day"]))
        with tempfile.TemporaryDirectory() as td:
            db_p, csv_p = Path(td) / "var.sqlite", Path(td) / "curated.csv"
            export_curated_table(df_v, csv_p, db_path=db_p)
            with sqlite3.connect(str(db_p)) as conn:
                self.assertEqual(dict(conn.execute("SELECT catalogNumber, infraspecific_taxon FROM vouchers").fetchall()), {"WIS_12345": "var. semicordata", "MIN_12345": "var. semicordata"})

    def test_geographic_scopes_outgroup_cascade_home_herbarium_and_cli_flags(self):
        """Verify north_america/include_western scopes, Silver->Bronze outgroup cascade, home_herbarium override, and Step 01 CLI flags."""
        recs = [
            _occ_rec(5001, "COLO_WEST_01", "Packera cana (Hook.) W.A.Weber & Á.Löve", "Colorado", 39.74, -108.50, institutionCode="COLO", identifiedBy="W. A. Weber"),
            _occ_rec(5002, "UC_WEST_02", "Packera breweri (Burtt Davy) W.A.Weber & Á.Löve", "California", 36.80, -120.40, institutionCode="UC", identifiedBy="J. L. Strother"),
            _occ_rec(5003, "NCU_EAST_03", "Packera paupercula (Michx.) Á.Löve & D.Löve", "North Carolina", 35.91, -79.05, institutionCode="NCU", identifiedBy="A. S. Weakley"),
        ]
        with patch("plantmatics.harvest.intake.harvester.occ.search", side_effect=lambda **kw: {"results": recs, "count": len(recs)} if kw.get("country") in (None, "US") else {"results": [], "count": 0}):
            self.assertEqual(set(harvest_taxa_occurrences(taxa_list=["Packera cana"], max_records_per_taxon=10)["catalogNumber"]), {"NCU_EAST_03"})
            harv_na = VoucherHarvester(taxa=["Packera cana"], max_records_per_taxon=10, geographic_scope="north_america")
            self.assertTrue((not harv_na.exclude_western) and harv_na.countries == ["US", "CA", "MX"])
            self.assertEqual(set(harv_na.harvest()["catalogNumber"]), {"COLO_WEST_01", "UC_WEST_02", "NCU_EAST_03"})
            self.assertEqual(set(harvest_taxa_occurrences(taxa_list=["Packera cana"], max_records_per_taxon=10, include_western=True)["catalogNumber"]), {"COLO_WEST_01", "UC_WEST_02", "NCU_EAST_03"})

        df_pool = pd.DataFrame([
            {"catalogNumber": "OG_B1", "species_standardized": "Packera fendleri", "determiner_tier": "Tier_3_Bronze", "image_path": "a.jpg", "is_primary_duplicate": True},
            {"catalogNumber": "OG_S1", "species_standardized": "Packera fendleri", "determiner_tier": "Tier_2_Silver", "image_path": "b.jpg", "is_primary_duplicate": True},
            {"catalogNumber": "OG_S2", "species_standardized": "Packera fendleri", "determiner_tier": "Tier_2_Silver", "image_path": "c.jpg", "is_primary_duplicate": True},
            {"catalogNumber": "OG_B2", "species_standardized": "Packera fendleri", "determiner_tier": "Tier_3_Bronze", "image_path": "d.jpg", "is_primary_duplicate": True},
        ])
        out_dfs, counts, tiers = select_cascading_outgroup_anchors(df_pool, outgroup_taxa=["Packera fendleri"], max_anchors=3)
        self.assertEqual((counts["Packera fendleri"], out_dfs[0]["catalogNumber"].tolist()[:2], tiers["Packera fendleri"]["Tier_2_Silver"], tiers["Packera fendleri"]["Tier_3_Bronze"]), (3, ["OG_S1", "OG_S2"], 2, 1))

        df_dups = pd.DataFrame([
            {"catalogNumber": "NCU_DUP", "institutionCode": "NCU", "recordedBy": "W. A. Weber", "recordNumber": "4401", "eventDate": "1988-07-10", "determiner_tier": "Tier_2_Silver", "type_status": "None"},
            {"catalogNumber": "COLO_DUP", "institutionCode": "COLO", "recordedBy": "W. A. Weber", "recordNumber": "4401", "eventDate": "1988-07-10", "determiner_tier": "Tier_2_Silver", "type_status": "None"},
        ])
        sc = stratify_duplicates(df_dups, home_herbarium="COLO").set_index("catalogNumber")
        self.assertTrue(bool(sc.loc["COLO_DUP", "is_primary_duplicate"]) and not bool(sc.loc["NCU_DUP", "is_primary_duplicate"]))

        parser = importlib.import_module("plantmatics.harvest.intake.01_voucher_harvester").build_cli_parser()
        d0 = parser.parse_args([])
        self.assertEqual((d0.geographic_scope, d0.include_western, d0.expand_synonyms, d0.exclude_western), ("eastern_na", False, True, True))
        na = parser.parse_args(["--geographic-scope", "north_america", "--countries", "US", "CA", "MX", "--include-western"])
        self.assertEqual((na.geographic_scope, na.include_western, na.countries), ("north_america", True, ["US", "CA", "MX"]))

    def test_concepts_hybrids_type_rescue_autonyms_backfill_and_singletons(self):
        """Verify hybrid formulas, open nomenclature, global type rescue, hasCoordinate=False rescue, autonyms, concept backfill, and singleton guards."""
        for f_str, exp_norm, exp_p1 in (
            ("Packera anonyma × Packera dubia", "Packera anonyma × Packera dubia", "Packera anonyma"),
            ("Packera aurea x obovata", "Packera aurea × Packera obovata", "Packera aurea"),
            ("Packera anonyma x P. paupercula", "Packera anonyma × Packera paupercula", "Packera anonyma"),
            ("Senecio tomentosus × anonymus", "Senecio tomentosus × Senecio anonymus", "Senecio tomentosus"),
        ):
            self.assertEqual(is_interspecific_hybrid_formula(f_str), (True, exp_norm, exp_p1))
        for notho in ("Packera ×memmingeri", "Packera x memmingeri"):
            self.assertEqual(is_interspecific_hybrid_formula(notho), (False, "", None))
        self.assertTrue(has_open_nomenclature_qualifier(raw_name="Packera cf. dubia") and has_open_nomenclature_qualifier(identification_qualifier="aff."))
        self.assertFalse(has_open_nomenclature_qualifier(raw_name="Packera ×memmingeri"))
        for q_name in ("Packera cf. dubia", "Packera dubia ?"):
            ci = parse_voucher_taxonomic_concept({"scientificName": q_name}, None, False, {"Packera", "Senecio", "Cineraria"})
            self.assertEqual((ci["species_standardized_hint"], ci["concept_synonymy_status"], ci["is_open_or_hybrid_concept"]), ("Packera dubia", "Open_Nomenclature", True))

        df_q = pd.DataFrame([
            {"catalogNumber": "Q1", "scientificName": "Packera cf. dubia", "species_standardized": "Packera dubia", "identifiedBy": "T. M. Barkley", "type_status": "", "institutionCode": "NCU", "concept_synonymy_status": "Open_Nomenclature", "is_open_or_hybrid_concept": True},
            {"catalogNumber": "H1", "scientificName": "Packera anonyma × Packera dubia", "species_standardized": "Packera anonyma", "identifiedBy": "T. M. Barkley", "type_status": "", "institutionCode": "NCU", "concept_synonymy_status": "Hybrid_Formula", "is_open_or_hybrid_concept": True},
            {"catalogNumber": "T1", "scientificName": "Packera cf. dubia", "species_standardized": "Packera dubia", "identifiedBy": "T. M. Barkley", "type_status": "Holotype", "institutionCode": "NCU", "concept_synonymy_status": "Open_Nomenclature", "is_open_or_hybrid_concept": True},
        ])
        tq = apply_corpus_authority_tiers(df_q).set_index("catalogNumber")
        self.assertEqual((tq.loc["Q1", "determiner_tier"], tq.loc["H1", "determiner_tier"], tq.loc["T1", "determiner_tier"]), ("Tier_3_Bronze", "Tier_3_Bronze", "Tier_1_Gold"))

        # Typified basionym + country=None type rescue + hasCoordinate=False cis-Mississippi rescue
        self.assertEqual(extract_typified_basionym({"typifiedName": "Senecio tomentosus", "scientificName": "Packera dubia"}, True), "Senecio tomentosus")
        self.assertEqual(extract_typified_basionym({"typeStatus": "Holotype of Senecio alabamensis Britton", "scientificName": "Packera dubia"}, True), "Senecio alabamensis")
        self.assertEqual(extract_typified_basionym({"typifiedName": "Senecio tomentosus"}, False), "")
        nt = _occ_rec(4001, "NT_01", "Packera dubia", identifiedBy="Unknown Collector")
        gh = _occ_rec(4002, "TYPE_GLOBAL_01", "Packera dubia", state="Alabama", lat=None, lon=None, typeStatus="Holotype of Senecio alabamensis Britton", identifiedBy="N. L. Britton", countryCode=None)
        nc_u, or_u = _occ_rec(5001, "NC_UNG_1", "Packera dubia", state="North Carolina", lat=None, lon=None), _occ_rec(5002, "OR_UNG_1", "Packera dubia", state="Oregon", lat=None, lon=None)

        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            with patch("plantmatics.harvest.intake.harvester.occ.search", side_effect=lambda **kw: ({"results": [gh], "count": 1} if (kw.get("typeStatus") == "*" and "country" not in kw) else ({"results": [nt], "count": 1} if (kw.get("typeStatus") != "*" and kw.get("hasCoordinate") is not False and kw.get("country") == "US") else ({"results": [nc_u, or_u], "count": 2} if (kw.get("hasCoordinate") is False and kw.get("country") == "US") else {"results": [], "count": 0})))):
                df_h = VoucherHarvester(taxa=["Packera dubia"], max_records_per_taxon=5, expand_synonyms=False, workspace_dir=ws, db_path=ws / "p.sqlite", raw_dir=ws / "raw", output_csv=ws / "c.csv", check_sharpness=False, usda_county_filter=False, include_ungeoreferenced_state_vouchers=True).harvest()
            cats = set(df_h["catalogNumber"])
            self.assertTrue({"NT_01", "TYPE_GLOBAL_01", "NC_UNG_1"}.issubset(cats) and "OR_UNG_1" not in cats)
            rt = df_h.set_index("catalogNumber").loc["TYPE_GLOBAL_01"]
            self.assertEqual((rt["typified_basionym"], rt["determiner_tier"], rt["concept_synonymy_status"]), ("Senecio alabamensis", "Tier_1_Gold", "Heterotypic_Synonym"))

            # Autonyms, recency caps, legacy 20261127 concept column migration, backfill_sqlite_voucher_concepts, and 23-col CSV boundary
            aut = parse_voucher_taxonomic_concept({"scientificName": "Packera aurea var. aurea", "dateIdentified": "2018-06-15"}, "Packera aurea", False, {"Packera"})
            self.assertEqual((aut["infraspecific_taxon"], aut["verbatim_taxon_concept"], aut["concept_synonymy_status"], aut["identification_year"]), ("", "Packera aurea", "Accepted_Sensu_Stricto", 2018))
            var = parse_voucher_taxonomic_concept({"scientificName": "Packera aurea var. aquilonius"}, "Packera aurea", False, {"Packera"})
            self.assertEqual((var["infraspecific_taxon"], var["concept_synonymy_status"], parse_voucher_taxonomic_concept({"scientificName": "Packera aurea f. tristis"}, "Packera aurea", False, {"Packera"})["infraspecific_taxon"], extract_identification_year(identified_by_raw="T. M. Barkley, 1988")), ("var. aquilonius", "Infraspecific_Taxon", "", 1988))
            df_cap = pd.DataFrame([
                {"catalogNumber": "PRE_NC", "species_standardized": "Packera anonyma", "determiner_tier": "Tier_1_Gold", "stateProvince": "North Carolina", "county": "Clay County", "identification_year": 1990, "year": 1990, "type_status": "", "concept_synonymy_status": "Accepted_Sensu_Stricto", "is_open_or_hybrid_concept": False},
                {"catalogNumber": "POST_NC", "species_standardized": "Packera anonyma", "determiner_tier": "Tier_1_Gold", "stateProvince": "North Carolina", "county": "Clay County", "identification_year": 2016, "year": 2016, "type_status": "", "concept_synonymy_status": "Accepted_Sensu_Stricto", "is_open_or_hybrid_concept": False},
                {"catalogNumber": "WAKE_NC", "species_standardized": "Packera anonyma", "determiner_tier": "Tier_1_Gold", "stateProvince": "North Carolina", "county": "Wake County", "identification_year": 1990, "year": 1990, "type_status": "", "concept_synonymy_status": "Accepted_Sensu_Stricto", "is_open_or_hybrid_concept": False},
                {"catalogNumber": "HET_S", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "Georgia", "county": "Clarke", "identification_year": 2019, "year": 2019, "type_status": "", "concept_synonymy_status": "Heterotypic_Synonym", "is_open_or_hybrid_concept": False},
            ])
            cap = apply_concept_and_segregate_recency_caps(df_cap).set_index("catalogNumber")
            self.assertEqual((cap.loc["PRE_NC", "determiner_tier"], cap.loc["POST_NC", "determiner_tier"], cap.loc["WAKE_NC", "determiner_tier"], cap.loc["HET_S", "determiner_tier"]), ("Tier_2_Silver", "Tier_1_Gold", "Tier_1_Gold", "Tier_2_Silver"))

            db_leg = ws / "legacy_20261127.sqlite"
            c_pre = open_cloned_test_db(db_leg)
            try:
                old_cols = [r[1] for r in c_pre.execute("PRAGMA table_info(vouchers);").fetchall() if r[1] not in CONCEPT_COLUMNS]
                c_pre.executescript(f"PRAGMA foreign_keys=OFF; DROP VIEW IF EXISTS v_integrative_triage_master; CREATE TABLE _vp AS SELECT {', '.join(old_cols)} FROM vouchers; DROP TABLE vouchers; ALTER TABLE _vp RENAME TO vouchers; CREATE VIEW v_integrative_triage_master AS SELECT catalogNumber FROM vouchers; PRAGMA user_version={PLANTMATICS_SCHEMA_USER_VERSION};")
            finally:
                c_pre.close()
            c2 = get_db_connection(db_path=db_leg, init_schema=True, workspace_root=ws)
            try:
                self.assertTrue(set(CONCEPT_COLUMNS).issubset({r[1] for r in c2.execute("PRAGMA table_info(vouchers);").fetchall()}))
                self.assertTrue(set(CONCEPT_COLUMNS).issubset({r[1] for r in c2.execute("PRAGMA table_info(v_integrative_triage_master);").fetchall()}))
                c2.execute("INSERT OR REPLACE INTO taxon_backbone_profiles (species_standardized, locus_classicus_text) VALUES ('Packera dubia', '');")
                upsert_vouchers_records(c2, [{"catalogNumber": "NY00232445", "institutionCode": "NY", "scientificName": "Packera dubia", "species_raw": "Senecio alabamensis Britton", "species_standardized": "Packera dubia", "type_status": "Holotype", "determiner_tier": "Tier_1_Gold"}])
                c2.execute("UPDATE vouchers SET concept_synonymy_status = '', typified_basionym = '' WHERE catalogNumber = 'NY00232445';")
                c2.commit()
                (ws / "data" / "taxonomy").mkdir(parents=True, exist_ok=True)
                pd.DataFrame([{"species_standardized": "Packera dubia", "locus_classicus_text": "Flat Rock and Hanging Rock granite belt, Kershaw and Lancaster Counties, South Carolina"}]).to_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", index=False)
                bf_csv = ws / "bf.csv"
                pd.DataFrame([{"catalogNumber": "NY00232445", "typified_basionym": "", "concept_synonymy_status": "", "determiner_tier": "Tier_1_Gold"}]).to_csv(bf_csv, index=False)
                bf = backfill_sqlite_voucher_concepts(c2, [bf_csv], workspace_root=ws)
                self.assertEqual((bf["vouchers_updated"], bf["locus_classicus_updated"], bf["csvs_updated"]), (1, 1, 1))
                self.assertEqual(backfill_sqlite_voucher_concepts(c2, [bf_csv], workspace_root=ws)["vouchers_updated"], 0)
            finally:
                c2.close()

            out_csv = ws / "curated_exp.csv"
            row_exp = {col: "" for col in EXPORT_COLUMNS}
            row_exp.update({"catalogNumber": "EXP_1", "institutionCode": "NCU", "scientificName": "Packera dubia", "species_raw": "Senecio tomentosus", "species_standardized": "Packera dubia", "typified_basionym": "Senecio tomentosus", "verbatim_taxon_concept": "Senecio tomentosus", "concept_synonymy_status": "Homotypic_Synonym", "identification_year": 2021, "is_open_or_hybrid_concept": False, "usda_symbol": "PATO4", "usda_county_status": "in_range"})
            export_curated_table(pd.DataFrame([row_exp]), output_path=out_csv, db_path=db_leg)
            edf = pd.read_csv(out_csv)
            self.assertTrue(list(edf.columns[: len(EXPORT_COLUMNS)]) == EXPORT_COLUMNS and "usda_symbol" not in edf.columns and "usda_county_status" not in edf.columns)

        # Duplicate tier > USDA range, in_range Gold tie-breaker, and Pass-2 singleton guards
        df_s = pd.DataFrame([
            {"catalogNumber": "D1_G_OOR", "institutionCode": "NCU", "recordedBy": "A. Collector", "recordNumber": "101", "eventDate": "2010-05-01", "year": 2010, "decimalLatitude": 35.90, "decimalLongitude": -79.05, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "usda_county_status": "out_of_range"},
            {"catalogNumber": "D1_B_IN", "institutionCode": "US", "recordedBy": "A. Collector", "recordNumber": "101", "eventDate": "2010-05-01", "year": 2010, "decimalLatitude": 35.90, "decimalLongitude": -79.05, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze", "usda_county_status": "in_range"},
            {"catalogNumber": "D2_G_OOR", "institutionCode": "DUKE", "recordedBy": "B. Collector", "recordNumber": "202", "eventDate": "2011-05-01", "year": 2011, "decimalLatitude": 35.95, "decimalLongitude": -79.15, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "usda_county_status": "out_of_range"},
            {"catalogNumber": "D2_G_IN", "institutionCode": "NY", "recordedBy": "B. Collector", "recordNumber": "202", "eventDate": "2011-05-01", "year": 2011, "decimalLatitude": 35.95, "decimalLongitude": -79.15, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "usda_county_status": "in_range"},
            {"catalogNumber": "S_UNK1", "institutionCode": "NCU", "recordedBy": "unknown", "recordNumber": "s.n.", "eventDate": "1965-05-01", "year": 1965, "decimalLatitude": 36.0000, "decimalLongitude": -79.0000, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze"},
            {"catalogNumber": "S_UNK2", "institutionCode": "US", "recordedBy": "unknown", "recordNumber": "s.n.", "eventDate": "1965-05-01", "year": 1965, "decimalLatitude": 36.0001, "decimalLongitude": -79.0000, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze"},
            {"catalogNumber": "S_DT1", "institutionCode": "NCU", "recordedBy": "J. Doe", "recordNumber": "s.n.", "eventDate": "1965-00-00", "year": 1965, "decimalLatitude": 36.1000, "decimalLongitude": -79.1000, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze"},
            {"catalogNumber": "S_DT2", "institutionCode": "US", "recordedBy": "J. Doe", "recordNumber": "s.n.", "eventDate": "1965-00-00", "year": 1965, "decimalLatitude": 36.1001, "decimalLongitude": -79.1000, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze"},
            {"catalogNumber": "S_CEN1", "institutionCode": "NCU", "recordedBy": "R. Roe", "recordNumber": "s.n.", "eventDate": "1972-04-12", "year": 1972, "decimalLatitude": 36.2000, "decimalLongitude": -79.2000, "is_centroid_or_inst_coord": True, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze"},
            {"catalogNumber": "S_CEN2", "institutionCode": "US", "recordedBy": "R. Roe", "recordNumber": "s.n.", "eventDate": "1972-04-12", "year": 1972, "decimalLatitude": 36.2001, "decimalLongitude": -79.2000, "is_centroid_or_inst_coord": True, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze"},
            {"catalogNumber": "EX_NCU_UNG", "institutionCode": "NCU", "recordedBy": "C. Chapman", "recordNumber": "29", "eventDate": "1969-04-20", "year": 1969, "stateProvince": "South Carolina", "decimalLatitude": None, "decimalLongitude": None, "coordinateUncertainty": None, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold"},
            {"catalogNumber": "EX_GA_GEO", "institutionCode": "GA", "recordedBy": "C. Chapman", "recordNumber": "29", "eventDate": "1969-04-20", "year": 1969, "stateProvince": "South Carolina", "decimalLatitude": 34.6712, "decimalLongitude": -80.5540, "coordinateUncertainty": 800.0, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold"},
        ])
        st = stratify_duplicates(df_s).set_index("catalogNumber")
        self.assertTrue(bool(st.loc["D1_G_OOR", "is_primary_duplicate"]) and not bool(st.loc["D1_B_IN", "is_primary_duplicate"]))
        self.assertTrue(bool(st.loc["D2_G_IN", "is_primary_duplicate"]) and not bool(st.loc["D2_G_OOR", "is_primary_duplicate"]))
        self.assertAlmostEqual(float(st.loc["EX_NCU_UNG", "decimalLatitude"]), 34.6712, places=4)
        self.assertEqual(st.loc[["S_UNK1", "S_UNK2", "S_DT1", "S_DT2", "S_CEN1", "S_CEN2"], "exsiccatae_key"].nunique(), 6)


if __name__ == "__main__":
    unittest.main()
