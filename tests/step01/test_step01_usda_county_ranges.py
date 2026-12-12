#!/usr/bin/env python3
"""Unit tests for Step 01 USDA PLANTS county ranges, VA/East TX aliases, and Packera sp. nov. multi-field intake & routing."""

from __future__ import annotations

import json
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import pandas as pd

from plantmatics.harvest.authority import taxonomy_authority as ta
from plantmatics.harvest.intake.harvester import EXPORT_COLUMNS, VoucherHarvester, standardize_packera_taxon
from plantmatics.harvest.spatial.step01_eastern_cohort_scope import evaluate_eastern_na_cohort_filter
from plantmatics.harvest.intake.step01_harvester_record_ingest import ingest_gbif_occurrence_record
from plantmatics.harvest.curation.step01_novel_query_utils import (
    NOVEL_CONCEPT_STATUS,
    NOVEL_SPECIES_LABEL,
    attach_routed_novel_queries,
    parse_putative_novel_qualifier,
)
from plantmatics.harvest.spatial.usda_plants_ranges import (
    _persist_taxon_range_to_sqlite,
    fetch_or_load_usda_taxon_range,
    filter_vouchers_by_usda_county_range,
    normalize_virginia_independent_city,
    parse_usda_distribution_csv,
    reset_usda_network_state,
    resolve_usda_symbols_for_taxon,
)
from plantmatics.genomics.ingest.step06_public_cohort_ingestor import resolve_and_stage_dynamic_genomic_cohort
from plantmatics.genomics.ingest.step06_sample_metadata_utils import StagedGenomicAssets
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _mock_harvester(workspace: Path) -> MagicMock:
    h = MagicMock()
    h.workspace_dir, h.geographic_scope, h.exclude_western, h.harvest_full_continental_range = workspace, "eastern_na", True, False
    h.western_longitude_threshold, h.max_uncertainty_meters, h.is_genus_wide, h.expand_synonyms = -100.0, 5000.0, True, True
    h._protected_packera_taxa, h._cached_user_query_cats = set(), set()
    return h


class TestStep01UsdaRangesAndNovelQueries(unittest.TestCase):
    """USDA PLANTS symbol resolution, buffered county filters, VA/TX aliases, and Packera sp. nov. intake/routing."""

    def test_usda_symbol_resolution_csv_v3_and_sqlite_caching(self):
        raw_csv = (
            '"Symbol","Scientific Name","Common Name","State","County","FIPS Code","Native Status"\n'
            '"PATO4","Packera tomentosa (Michx.) C. Jeffrey","woolly ragwort","NC","Orange","37135","L48 (N)"\n'
            '"PATO4","Packera tomentosa (Michx.) C. Jeffrey","woolly ragwort","NC","Wake","37183","L48 (N)"\n'
            '"PATO4","Packera tomentosa (Michx.) C. Jeffrey","woolly ragwort","DE","","10","L48 (N)"\n'
            '"PATO4","Packera tomentosa (Michx.) C. Jeffrey","woolly ragwort","NY","Essex","36031","L48 (X) Excluded"\n'
        )
        parsed = parse_usda_distribution_csv(raw_csv, default_symbol="PATO4")
        self.assertEqual((parsed["counties"], parsed["state_only_states"]), ({"north carolina|orange", "north carolina|wake"}, {"delaware"}))
        self.assertNotIn("new york", parsed["documented_states"])

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            cache_dir, db_file = tmp_p / "usda_cache", tmp_p / "usda_test.sqlite"
            cache_dir.mkdir(parents=True, exist_ok=True)
            plantlst = (
                '"Symbol","Synonym Symbol","Scientific Name with Author","Common Name","Family"\n'
                '"PATO4","","Packera tomentosa (Michx.) C. Jeffrey","woolly ragwort","Asteraceae"\n'
                '"PATO4","SETO2","Senecio tomentosus Michx.","","Asteraceae"\n'
                '"PAAN6","","Senecio smallii Britton","Small\'s ragwort","Asteraceae"\n'
                '"PACR11","","Senecio crawfordii (Britton) G.W. Douglas & Ruyle-Douglas","Crawford\'s ragwort","Asteraceae"\n'
            )
            (cache_dir / "plantlst.txt").write_text(plantlst, encoding="utf-8")
            self.assertEqual(resolve_usda_symbols_for_taxon("Packera crawfordii", cache_dir=cache_dir, allow_network=False), ["PACR11"])

            mock_sp = MagicMock()
            mock_sp.name_backbone.side_effect = lambda **kw: (
                {"matchType": "EXACT", "status": "ACCEPTED", "usageKey": 3109240, "canonicalName": "Packera anonyma", "species": "Packera anonyma"}
                if "anonyma" in str(kw.get("name", "")).lower()
                else {"matchType": "EXACT", "status": "ACCEPTED", "usageKey": 5387757, "canonicalName": "Packera dubia", "species": "Packera dubia"}
            )
            mock_sp.name_usage.side_effect = lambda **kw: (
                {"results": [{"canonicalName": "Senecio smallii", "scientificName": "Senecio smallii Britton", "taxonomicStatus": "SYNONYM"}]}
                if kw.get("key") == 3109240
                else {"results": [{"canonicalName": "Packera tomentosa", "scientificName": "Packera tomentosa (Michx.) C. Jeffrey", "taxonomicStatus": "SYNONYM"}, {"canonicalName": "Senecio tomentosus", "scientificName": "Senecio tomentosus Michx.", "taxonomicStatus": "SYNONYM"}]}
            )
            with patch("plantmatics.harvest.intake.harvester.species", mock_sp):
                self.assertEqual(resolve_usda_symbols_for_taxon("Packera dubia", cache_dir=cache_dir, allow_network=False), ["PATO4"])
                self.assertEqual(resolve_usda_symbols_for_taxon("Packera anonyma", cache_dir=cache_dir, allow_network=False), ["PAAN6"])

            reset_usda_network_state()
            with patch("plantmatics.harvest.intake.harvester.species", mock_sp), patch("plantmatics.harvest.spatial.usda_plants_ranges._http_get_text", return_value=raw_csv) as m_get:
                r_live = fetch_or_load_usda_taxon_range("Packera dubia", cache_dir=cache_dir, db_path=db_file, workspace_dir=tmp_p, allow_network=True)
                self.assertEqual((m_get.call_count, r_live["symbols"]), (1, ["PATO4"]))
                self.assertTrue("north carolina|orange" in r_live["counties"] and (cache_dir / "distributions" / "PATO4.csv").is_file())
            (cache_dir / "distributions" / "PATO4.csv").unlink()
            r_sql = fetch_or_load_usda_taxon_range("Packera dubia", cache_dir=cache_dir, db_path=db_file, workspace_dir=tmp_p, allow_network=False)
            self.assertEqual((r_sql["symbols"], r_sql["counties"], r_sql["state_only_states"]), (["PATO4"], {"north carolina|orange", "north carolina|wake"}, {"delaware"}))

            # USDA PLANTS 3.0 two-step GET/POST schema
            v3_csv = "Symbol,Scientific Name,Common Name,State and Province,County Name,FIPS Code,Distribution Status\nPATO4,Packera tomentosa,woolly ragwort,Alabama,Autauga County,01001,Native\nPATO4,Packera tomentosa,woolly ragwort,North Carolina,Durham County,37063,Native\nPATO4,Packera tomentosa,woolly ragwort,Michigan,Washtenaw County,26161,Excluded\n"
            self.assertEqual(parse_usda_distribution_csv(v3_csv, default_symbol="PATO4")["counties"], {"alabama|autauga", "north carolina|durham"})
            cache_v3 = tmp_p / "usda_v3"
            cache_v3.mkdir(parents=True, exist_ok=True)
            (cache_v3 / "plantlst.txt").write_text(plantlst, encoding="utf-8")
            reset_usda_network_state()
            with patch("plantmatics.harvest.intake.harvester.species", mock_sp), patch("plantmatics.harvest.spatial.usda_plants_ranges._http_get_text", return_value='{"Id": 38530, "Symbol": "PATO4"}') as m_p, patch("plantmatics.harvest.spatial.usda_plants_ranges._http_post_text", return_value=v3_csv) as m_post:
                r_v3 = fetch_or_load_usda_taxon_range("Packera dubia", cache_dir=cache_v3, db_path=tmp_p / "v3.sqlite", workspace_dir=tmp_p, allow_network=True)
                payload = m_post.call_args.kwargs.get("payload") or m_post.call_args[0][1]
                self.assertEqual((m_p.call_count, m_post.call_count, payload["MasterId"], payload["Symbol"], r_v3["counties"]), (1, 1, 38530, "PATO4", {"alabama|autauga", "north carolina|durham"}))

    def test_buffered_usda_filter_exemptions_va_city_and_east_tx(self):
        self.assertEqual((ta.normalize_record_number("PACTOM01-MDC2"), ta.normalize_record_number("Coll. No. 1042-A"), ta.normalize_record_number("2022.014")), ("pactom01-mdc2", "1042a", "2022-014"))
        self.assertNotEqual(ta.normalize_record_number("PACTOM01-MDC2"), ta.normalize_record_number("PACTOM01-VAC3"))
        strat_al = ta.stratify_duplicates(pd.DataFrame([
            {"catalogNumber": "WILLI_19398", "institutionCode": "WILLI", "recordedBy": "M.T. Strong", "recordNumber": "19398", "eventDate": "2001-05-10", "decimalLatitude": 37.3, "decimalLongitude": -76.7, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold"},
            {"catalogNumber": "19398", "institutionCode": "WILLI", "recordedBy": "Strong", "recordNumber": "19398", "eventDate": "2001-05-10", "decimalLatitude": 37.3, "decimalLongitude": -76.7, "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver"},
        ]))
        self.assertEqual((strat_al["exsiccatae_key"].nunique(), int(strat_al["is_primary_duplicate"].sum())), (1, 1))
        self.assertEqual(normalize_virginia_independent_city("Chesapeake", "VA"), "Chesapeake City")

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            db_w2 = tmp_p / "usda_w2.sqlite"
            c_w2 = open_cloned_test_db(db_w2)
            try:
                _persist_taxon_range_to_sqlite(c_w2, "Packera dubia", [
                    {"usda_symbol": "PATO4", "state_norm": "texas", "county_norm": "polk", "state_abbr": "TX", "county_raw": "Polk", "is_state_only": 0},
                    {"usda_symbol": "PATO4", "state_norm": "virginia", "county_norm": "norfolk city", "state_abbr": "VA", "county_raw": "Norfolk City", "is_state_only": 0},
                ])
            finally:
                c_w2.close()
            df_u = pd.DataFrame([
                {"catalogNumber": "VA_CH", "species_standardized": "Packera dubia", "stateProvince": "Virginia", "county": "Chesapeake", "determiner_tier": "Tier_1_Gold"},
                {"catalogNumber": "TX_SM", "species_standardized": "Packera dubia", "stateProvince": "Texas", "county": "Smith", "determiner_tier": "Tier_2_Silver"},
                {"catalogNumber": "TX_UP", "species_standardized": "Packera dubia", "stateProvince": "TX", "county": "Upshur", "determiner_tier": "Tier_2_Silver"},
            ])
            res_u, _ = filter_vouchers_by_usda_county_range(df_u, standardize_taxon_fn=standardize_packera_taxon, cache_dir=tmp_p / "usda", db_path=db_w2, workspace_dir=tmp_p, allow_network=False, drop_out_of_range=True)
            self.assertEqual(list(res_u["usda_county_status"]), ["in_range", "in_range", "in_range"])

            # 1-ring adjacent county buffer + Type & Gold exemptions + SQLite/CSV boundary
            usda_dir, db_file, out_csv = tmp_p / "usda_plants", tmp_p / "harvester_usda.sqlite", tmp_p / "curated_vouchers.csv"
            (usda_dir / "distributions").mkdir(parents=True, exist_ok=True)
            cnty_geojson = tmp_p / "us_counties_test.geojson"
            cnty_geojson.write_text(json.dumps({"type": "FeatureCollection", "features": [
                {"type": "Feature", "properties": {"state_name": "north carolina", "county_norm": "orange", "centroid_lon": -79.10, "centroid_lat": 36.05}, "geometry": {"type": "Polygon", "coordinates": [[[-79.25, 35.90], [-78.95, 35.90], [-78.95, 36.20], [-79.25, 36.20], [-79.25, 35.90]]]}},
                {"type": "Feature", "properties": {"state_name": "north carolina", "county_norm": "durham", "centroid_lon": -78.85, "centroid_lat": 36.05}, "geometry": {"type": "Polygon", "coordinates": [[[-78.95, 35.90], [-78.70, 35.90], [-78.70, 36.20], [-78.95, 36.20], [-78.95, 35.90]]]}},
                {"type": "Feature", "properties": {"state_name": "new york", "county_norm": "essex", "centroid_lon": -73.90, "centroid_lat": 44.10}, "geometry": {"type": "Polygon", "coordinates": [[[-74.20, 43.80], [-73.50, 43.80], [-73.50, 44.40], [-74.20, 44.40], [-74.20, 43.80]]]}},
            ]}), encoding="utf-8")
            (usda_dir / "plantlst.txt").write_text('"Symbol","Synonym Symbol","Scientific Name with Author","Common Name","Family"\n"PATO4","","Packera tomentosa (Michx.) C. Jeffrey","woolly ragwort","Asteraceae"\n', encoding="utf-8")
            (usda_dir / "distributions" / "PATO4.csv").write_text('"Symbol","Scientific Name","Common Name","State","County","FIPS Code","Native Status"\n"PATO4","Packera tomentosa","woolly ragwort","NC","Orange","37135","L48 (N)"\n', encoding="utf-8")

            gbif_recs = [
                {"catalogNumber": "NCU-INRANGE-01", "institutionCode": "NCU", "scientificName": "Packera dubia", "recordedBy": "A", "recordNumber": "101", "identifiedBy": "Local", "stateProvince": "North Carolina", "county": "Orange", "decimalLatitude": 36.05, "decimalLongitude": -79.10, "coordinateUncertaintyInMeters": 100.0, "eventDate": "2021-04-20", "year": 2021, "month": 4, "day": 20, "media": [{"type": "StillImage", "identifier": "https://example.org/1.jpg"}]},
                {"catalogNumber": "DUKE-ADJ-02", "institutionCode": "DUKE", "scientificName": "Packera dubia", "recordedBy": "B", "recordNumber": "102", "identifiedBy": "Local", "stateProvince": "North Carolina", "county": "Durham", "decimalLatitude": 36.05, "decimalLongitude": -78.85, "coordinateUncertaintyInMeters": 100.0, "eventDate": "2021-04-22", "year": 2021, "month": 4, "day": 22, "media": [{"type": "StillImage", "identifier": "https://example.org/2.jpg"}]},
                {"catalogNumber": "NY-MISID-03", "institutionCode": "NY", "scientificName": "Packera dubia", "recordedBy": "C", "recordNumber": "103", "identifiedBy": "Student", "stateProvince": "New York", "county": "Essex", "decimalLatitude": 44.10, "decimalLongitude": -73.90, "coordinateUncertaintyInMeters": 250.0, "eventDate": "2020-06-15", "year": 2020, "month": 6, "day": 15, "media": [{"type": "StillImage", "identifier": "https://example.org/3.jpg"}]},
                {"catalogNumber": "NCU-GOLD-EXT-04", "institutionCode": "NCU", "scientificName": "Packera dubia", "recordedBy": "D", "recordNumber": "104", "identifiedBy": "A.S. Weakley", "stateProvince": "New York", "county": "Essex", "decimalLatitude": 44.12, "decimalLongitude": -73.92, "coordinateUncertaintyInMeters": 100.0, "eventDate": "2022-05-30", "year": 2022, "month": 5, "day": 30, "media": [{"type": "StillImage", "identifier": "https://example.org/4.jpg"}]},
                {"catalogNumber": "US-TYPE-05", "institutionCode": "US", "scientificName": "Packera dubia", "typeStatus": "Holotype", "recordedBy": "A. Michaux", "recordNumber": "1", "identifiedBy": "Unknown", "stateProvince": "New York", "county": "Essex", "decimalLatitude": 44.05, "decimalLongitude": -73.88, "coordinateUncertaintyInMeters": 500.0, "eventDate": "1803-05-10", "year": 1803, "month": 5, "day": 10, "media": [{"type": "StillImage", "identifier": "https://example.org/5.jpg"}]},
            ]
            mock_occ, mock_sp2 = MagicMock(), MagicMock()
            mock_occ.search.side_effect = lambda **kw: {"results": [], "endOfRecords": True} if "typeStatus" in kw else {"results": gbif_recs, "endOfRecords": True}
            mock_sp2.name_backbone.return_value = {"matchType": "EXACT", "status": "ACCEPTED", "usageKey": 5387757, "canonicalName": "Packera dubia", "species": "Packera dubia"}
            mock_sp2.name_usage.return_value = {"results": [{"canonicalName": "Packera tomentosa", "scientificName": "Packera tomentosa (Michx.) C. Jeffrey", "taxonomicStatus": "SYNONYM"}]}
            with patch("plantmatics.harvest.intake.harvester.occ", mock_occ), patch("plantmatics.harvest.intake.harvester.species", mock_sp2):
                harv = VoucherHarvester(taxa=["Packera dubia"], expand_synonyms=False, output_csv=out_csv, raw_dir=tmp_p / "raw", workspace_dir=tmp_p, db_path=db_file, usda_county_filter=True, usda_county_buffer_km=50.0, usda_exempt_gold=True, usda_cache_dir=usda_dir, usda_county_geojson_path=cnty_geojson)
                df_res = harv.harvest()
                harv.export(df_res)
            self.assertEqual(set(df_res["catalogNumber"]), {"NCU-INRANGE-01", "DUKE-ADJ-02", "NCU-GOLD-EXT-04", "US-TYPE-05"})
            self.assertEqual((harv.last_usda_filter_stats["dropped_out_of_range"], harv.last_usda_filter_stats["buffered_adjacent"], harv.last_usda_filter_stats["exempt_retained"]), (1, 1, 2))
            csv_df = pd.read_csv(out_csv)
            self.assertTrue(list(csv_df.columns[: len(EXPORT_COLUMNS)]) == EXPORT_COLUMNS and "usda_symbol" not in csv_df.columns and "usda_county_status" not in csv_df.columns)
            with sqlite3.connect(str(db_file)) as conn:
                rows_sql = dict(conn.execute("SELECT catalogNumber, usda_county_status FROM vouchers;").fetchall())
                cnt_r = int(conn.execute("SELECT COUNT(*) FROM usda_county_ranges WHERE canonical_packera = 'Packera dubia';").fetchone()[0])
            self.assertEqual((rows_sql["NCU-INRANGE-01"], rows_sql["DUKE-ADJ-02"], rows_sql["NCU-GOLD-EXT-04"], rows_sql["US-TYPE-05"], cnt_r), ("in_range", "buffered_adjacent", "out_of_range", "out_of_range", 1))

    def test_putative_novel_qualifier_ingest_usda_exemption_and_step06_query_retention(self):
        ok1, tok1, fld1 = parse_putative_novel_qualifier({"genus": "Packera", "scientificName": "Packera sp.", "taxonRemarks": "[verbatim label taxon:] Packera nov. sp."})
        self.assertTrue(ok1 and fld1 == "taxonRemarks" and "nov" in tok1.lower())
        self.assertEqual(parse_putative_novel_qualifier({"scientificName": "Packera sp. nov."})[:3:2], (True, "scientificName"))
        self.assertFalse(parse_putative_novel_qualifier({"genus": "Packera", "scientificName": "Packera sp.", "taxonRemarks": "sterile basal leaves only", "occurrenceRemarks": "roadside ditch"})[0])
        self.assertFalse(parse_putative_novel_qualifier({"genus": "Solidago", "scientificName": "Solidago sp. nov."})[0])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            h = _mock_harvester(tmp)
            out_recs, seen, cat_inst, ctrs = [], set(), {}, {"harvested": 0, "retained": 0, "western_excluded": 0}
            base = {"genus": "Packera", "decimalLatitude": 30.51337, "decimalLongitude": -84.52428, "stateProvince": "Florida", "county": "Gadsden", "year": 2023, "month": 2, "day": 13, "institutionCode": "NCU", "media": [{"type": "StillImage", "identifier": "https://img.example/a.jpg"}]}
            ingest_gbif_occurrence_record(h, dict(base, key="1", catalogNumber="NCU_BARE_SP", scientificName="Packera sp."), "Packera", True, 2026, {}, out_recs, seen, cat_inst, ctrs)
            self.assertEqual(len(out_recs), 0)
            ingest_gbif_occurrence_record(h, dict(base, key="2", catalogNumber="NCU_NOV_1", scientificName="Packera sp.", taxonRemarks="Packera nov. sp."), "Packera", True, 2026, {}, out_recs, seen, cat_inst, ctrs)
            self.assertEqual((len(out_recs), out_recs[0]["scientificName"], out_recs[0]["concept_synonymy_status"], bool(out_recs[0]["is_open_or_hybrid_concept"])), (1, NOVEL_SPECIES_LABEL, NOVEL_CONCEPT_STATUS, True))

            df = pd.DataFrame([
                {"catalogNumber": "NCU00470035", "scientificName": NOVEL_SPECIES_LABEL, "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "is_open_or_hybrid_concept": 1, "stateProvince": "Florida", "county": "Gadsden", "decimalLatitude": 30.51337, "decimalLongitude": -84.52428, "determiner_tier": "Tier_1_Gold"},
                {"catalogNumber": "NCU_WEST_NOV", "scientificName": NOVEL_SPECIES_LABEL, "species_standardized": NOVEL_SPECIES_LABEL, "concept_synonymy_status": NOVEL_CONCEPT_STATUS, "is_open_or_hybrid_concept": 1, "stateProvince": "California", "county": "Mono", "decimalLatitude": 38.0, "decimalLongitude": -119.0, "determiner_tier": "Tier_1_Gold"},
                {"catalogNumber": "NCU_AUR_1", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "concept_synonymy_status": "Accepted_Sensu_Stricto", "is_open_or_hybrid_concept": 0, "stateProvince": "North Carolina", "county": "Orange", "decimalLatitude": 35.9, "decimalLongitude": -79.05, "determiner_tier": "Tier_1_Gold"},
            ])
            keep_e, _ = evaluate_eastern_na_cohort_filter(df, standardize_packera_taxon)
            self.assertEqual([bool(x) for x in keep_e], [True, False, True])
            df_u, u_st = filter_vouchers_by_usda_county_range(df.iloc[[0, 2]].copy(), standardize_taxon_fn=standardize_packera_taxon, allow_network=False, drop_out_of_range=True)
            self.assertEqual((len(df_u), df_u.iloc[0]["usda_county_status"], u_st.get("putative_novel_query_exempt")), (2, "putative_novel_query_exempt", 1))
            (tmp / "data" / "taxonomy").mkdir(parents=True, exist_ok=True)
            pd.DataFrame([{"catalogNumber": "NCU00470035", "query_label": NOVEL_SPECIES_LABEL, "nearest_reference_taxon_hint": "Packera aurea", "population_id": "FL_PANHANDLE", "notes": "Test query"}]).to_csv(tmp / "data" / "taxonomy" / "user_query_vouchers.csv", index=False)
            merged, n_att = attach_routed_novel_queries(df.iloc[[2]].copy(), df.iloc[[0, 2]].copy(), "Packera aurea", tmp)
            self.assertTrue(n_att == 1 and "NCU00470035" in set(merged["catalogNumber"]))

            # Step 06 retains >700 km disjunct FL Panhandle Packera sp. nov. sample as role='query'
            assets = StagedGenomicAssets([], [], [], [], [], [], [], [], [], [])
            g_recs = (
                [{"genetic_sample_id": f"AUR_{i}", "catalogNumber": f"NCU_A{i}", "species_standardized": "Packera aurea", "decimalLatitude": 35.9, "decimalLongitude": -79.05, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0} for i in range(4)]
                + [{"genetic_sample_id": f"OBO_{i}", "catalogNumber": f"NCU_O{i}", "species_standardized": "Packera obovata", "decimalLatitude": 36.0, "decimalLongitude": -81.1, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0} for i in range(3)]
                + [{"genetic_sample_id": "PACAURFK1M", "catalogNumber": "NCU00470035", "species_standardized": NOVEL_SPECIES_LABEL, "decimalLatitude": 30.51337, "decimalLongitude": -84.52428, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 1}]
            )
            dosage = pd.DataFrame([{"genetic_sample_id": f"AUR_{i}", "L1": 0.0, "L2": 0.0, "L3": 0.0} for i in range(4)] + [{"genetic_sample_id": f"OBO_{i}", "L1": 1.0, "L2": 1.0, "L3": 1.0} for i in range(3)] + [{"genetic_sample_id": "PACAURFK1M", "L1": 0.1, "L2": 0.0, "L3": 0.2}])
            for intra in (False, True):
                res = resolve_and_stage_dynamic_genomic_cohort(genomics_dir=tmp, out_dir=tmp / f"out_{intra}", assets=assets, global_records=g_recs, global_dosage_df=dosage, vouchers=[{"catalogNumber": "NCU00470035", "species_standardized": NOVEL_SPECIES_LABEL}], exsiccatae_index={}, db_priors={}, focal_taxon="Packera aurea", intraspecific_mode=intra, genomic_tier="tier1")
                self.assertEqual({r["genetic_sample_id"]: r["role_in_run"] for r in res["records"]}.get("PACAURFK1M"), "query")


if __name__ == "__main__":
    unittest.main()
