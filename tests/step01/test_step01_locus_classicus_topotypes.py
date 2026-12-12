#!/usr/bin/env python3
"""Hermetic Python, Warm-R, and 1-vs-N worker parity tests for locus classicus topotype harvesting and resolution."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import sqlite3
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import main as root_main
from plantmatics.core.db.store.db import upsert_vouchers_records
from plantmatics.harvest.authority.step01_locus_classicus_topotypes import (
    evaluate_locus_classicus_topotype_mask,
    harvest_missing_locus_classicus_topotypes,
    load_curated_locus_classicus_specs,
    resolve_preserved_cohort_catalog_numbers,
)
from plantmatics.harvest.authority.taxonomy_authority import spatially_balance_and_thin_vouchers
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _write_synthetic_sernec_zip(zip_path: Path) -> None:
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    occ_csv = "\n".join([
        "id,institutionCode,catalogNumber,scientificName,acceptedScientificName,genus,identifiedBy,recordedBy,recordNumber,eventDate,year,month,day,countryCode,stateProvince,county,locality,habitat,decimalLatitude,decimalLongitude,coordinateUncertaintyInMeters,localitySecurity",
        "101,USCH,USCH_SENS_FR1,Senecio tomentosus,Packera tomentosa,Senecio,A. S. Weakley,J. Nelson,9101,2018-04-12,2018,4,12,US,South Carolina,Kershaw,Flat Rock SC Hwy 58 granite outcrop,Granite flatrock,34.4772,-80.6578,120,1",
        "102,NCU,NCU_SENS_HEND,Packera dubia,Packera dubia,Packera,Collector,J. Doe,9102,2018-04-15,2018,4,15,US,North Carolina,Henderson,Flat Rock roadside,Granite ledge,35.2710,-82.4410,120,0",
    ]) + "\n"
    mm_csv = "\n".join([
        "coreid,accessURI",
        "101,https://example.org/sernec/usch_sens_fr1.jpg",
        "102,https://example.org/sernec/ncu_sens_hend.jpg",
    ]) + "\n"
    with zipfile.ZipFile(zip_path, "w") as zf:
        zf.writestr("occurrences.csv", occ_csv)
        zf.writestr("multimedia.csv", mm_csv)


def _make_fake_http_get(call_log: list[str]):
    def _fake_http(url: str, **_kwargs):
        call_log.append(url)
        if "search.idigbio.org" in url:
            body = json.loads((_kwargs.get("data") or b"{}").decode("utf-8"))
            sci = str((body.get("rq") or {}).get("scientificname") or "")
            items = []
            if sci == "packera dubia":
                items = [{
                    "uuid": "idb-far-1",
                    "indexTerms": {"mediarecords": ["media-far-1"], "geopoint": {"lat": 34.6660, "lon": -80.5250}},
                    "data": {
                        "dwc:institutionCode": "CLEMS", "dwc:catalogNumber": "CLEMS_FAR1",
                        "dwc:scientificName": "Packera dubia", "dwc:recordedBy": "P. McMillan",
                        "dwc:recordNumber": "4421", "dwc:identifiedBy": "D. K. Trock",
                        "dwc:stateProvince": "South Carolina", "dwc:county": "Lancaster",
                        "dwc:locality": "Forty Acre Rock Heritage Preserve", "dwc:habitat": "Granite flatrock",
                        "dwc:eventDate": "2010-04-18", "dwc:year": 2010, "dwc:month": 4, "dwc:day": 18,
                    },
                }]
            return json.dumps({"items": items}).encode("utf-8")
        if "hasCoordinate=false" in url and "Senecio+tomentosus" in url:
            return json.dumps({"endOfRecords": True, "results": [
                {
                    "key": 9001, "institutionCode": "NCU", "catalogNumber": "NCU_PREGPS_FR",
                    "scientificName": "Senecio tomentosus", "recordedBy": "A. E. Radford", "recordNumber": "11201",
                    "identifiedBy": "T. M. Barkley", "countryCode": "US", "stateProvince": "South Carolina",
                    "county": "Kershaw", "locality": "Flat Rock, 8 mi S of Heath Springs", "habitat": "Granite outcrop",
                    "eventDate": "1956-04-20", "year": 1956, "month": 4, "day": 20,
                    "media": [{"type": "StillImage", "identifier": "https://example.org/gbif/ncu_pregps.jpg"}],
                },
                {
                    "key": 9002, "institutionCode": "NCU", "catalogNumber": "NCU_TRAP_HEND",
                    "scientificName": "Senecio tomentosus", "recordedBy": "C. Pittillo", "recordNumber": "222",
                    "countryCode": "US", "stateProvince": "North Carolina", "county": "Henderson",
                    "locality": "Flat Rock", "habitat": "Granite outcrop",
                    "eventDate": "1968-04-22", "year": 1968, "month": 4, "day": 22,
                    "media": [{"type": "StillImage", "identifier": "https://example.org/gbif/ncu_hend.jpg"}],
                },
            ]}).encode("utf-8")
        if "decimalLatitude=" in url and "Packera+dubia" in url:
            return json.dumps({"endOfRecords": True, "results": [
                {
                    "key": 9003, "institutionCode": "USCH", "catalogNumber": "USCH_BBOX_HR",
                    "scientificName": "Packera dubia", "recordedBy": "J. B. Nelson", "recordNumber": "31044",
                    "identifiedBy": "J. B. Nelson", "countryCode": "US", "stateProvince": "South Carolina",
                    "county": "Lancaster", "locality": "Hanging Rock Creek flatrock", "habitat": "Granitic outcrop",
                    "decimalLatitude": 34.5350, "decimalLongitude": -80.6250, "coordinateUncertaintyInMeters": 150.0,
                    "eventDate": "2014-04-11", "year": 2014, "month": 4, "day": 11,
                    "media": [{"type": "StillImage", "identifier": "https://example.org/gbif/usch_hr.jpg"}],
                },
                {
                    "key": 9004, "institutionCode": "CLEMS", "catalogNumber": "CLEMS_TRAP_PICK",
                    "scientificName": "Packera dubia", "recordedBy": "R. Smith", "recordNumber": "81",
                    "countryCode": "US", "stateProvince": "South Carolina", "county": "Pickens",
                    "locality": "Flat Rock near Liberty", "habitat": "Granite outcrop",
                    "decimalLatitude": 34.7900, "decimalLongitude": -82.7000, "coordinateUncertaintyInMeters": 200.0,
                    "eventDate": "2014-04-12", "year": 2014, "month": 4, "day": 12,
                    "media": [{"type": "StillImage", "identifier": "https://example.org/gbif/clems_pick.jpg"}],
                },
            ]}).encode("utf-8")
        return json.dumps({"endOfRecords": True, "results": []}).encode("utf-8")
    return _fake_http


def _write_sample_locus_classicus_csv(ws: Path) -> Path:
    csv_p = ws / "data" / "taxonomy" / "curated_locus_classicus.csv"
    csv_p.parent.mkdir(parents=True, exist_ok=True)
    hdr = "species_standardized,locus_classicus_text,topotype_note,locus_classicus_state,locus_classicus_counties,locus_classicus_lat,locus_classicus_lon,core_radius_km,locus_classicus_radius_km,query_synonyms,locality_keywords,substrate_keywords,exclude_false_localities,locus_classicus_country"
    rows = [
        "Packera dubia,Flat Rock and Hanging Rock to Forty Acre Rock granite belt Kershaw and Lancaster SC,Granite flatrock topotypes,SC,Kershaw;Lancaster,34.4770,-80.6580,10.0,28.0,Packera tomentosa;Senecio tomentosus,flatrock;hanging rock;forty acre rock,granite;flatrock;outcrop,NC:Henderson;SC:Pickens,US",
        "Packera obovata,Conestoga Creek calcareous woods Lancaster County PA,Calcareous woods topotype,PA,Lancaster,40.0200,-76.3100,10.0,28.0,Senecio obovatus,conestoga,limestone;calcareous,SC:Lancaster,US",
        "Packera pauciflora,Nain Labrador calcareous fen NL,Labrador calcareous fen,NL,,56.5420,-61.6930,15.0,40.0,Senecio pauciflorus,nain;labrador,calcareous;fen;bog,,CA",
        "Packera plattensis,Platte River prairie Platte County NE,Platte River prairie,NE,Platte,41.4300,-97.3600,15.0,40.0,Senecio plattensis,platte,prairie;sandy,MO:Platte,US",
    ]
    csv_p.write_text("\n".join([hdr, *rows]) + "\n", encoding="utf-8")
    return csv_p


class TestLocusClassicusTopotypes(unittest.TestCase):
    """Verify Python filtering, thinning preservation, multi-portal 1-vs-4 parity, CLI flags, and Warm-R resolution."""

    def test_evaluate_topotype_mask_accepts_kershaw_lancaster_and_rejects_traps(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            _write_sample_locus_classicus_csv(ws)
            specs = load_curated_locus_classicus_specs(ws)
            self.assertIn("Packera dubia", specs)
            self.assertEqual(specs["Packera dubia"]["locus_classicus_state"], "SC")
            self.assertEqual(set(specs["Packera dubia"]["locus_classicus_counties"]), {"kershaw", "lancaster"})

            df = pd.DataFrame([
                {"catalogNumber": "FR_CORE", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "South Carolina", "county": "Kershaw", "locality": "SC Hwy 58 Flat Rock Rd", "habitat": "Granite flatrock", "decimalLatitude": 34.4770, "decimalLongitude": -80.6580, "coordinateUncertainty": 100.0},
                {"catalogNumber": "HR_CORE", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver", "stateProvince": "SC", "county": "Lancaster", "locality": "Hanging Rock Creek", "habitat": "Granitic outcrop", "decimalLatitude": 34.5350, "decimalLongitude": -80.6250, "coordinateUncertainty": 250.0},
                {"catalogNumber": "FAR_BELT", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1b_Author_Hypothesis", "stateProvince": "SC", "county": "Lancaster", "locality": "Forty Acre Rock", "habitat": "Granite outcrop", "decimalLatitude": 34.6660, "decimalLongitude": -80.5250, "coordinateUncertainty": 300.0},
                {"catalogNumber": "PREGPS_KERSH", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze", "stateProvince": "South Carolina", "county": "Kershaw", "locality": "Flat Rock, granite outcrop", "habitat": "", "decimalLatitude": None, "decimalLongitude": None, "coordinateUncertainty": None},
                {"catalogNumber": "TRAP_HEND_NC", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "North Carolina", "county": "Henderson", "locality": "Flat Rock", "habitat": "Granite outcrop", "decimalLatitude": 35.2700, "decimalLongitude": -82.4400, "coordinateUncertainty": 100.0},
                {"catalogNumber": "TRAP_PICK_SC", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "South Carolina", "county": "Pickens", "locality": "Flat Rock near Liberty", "habitat": "Granite flatrock", "decimalLatitude": 34.7900, "decimalLongitude": -82.7000, "coordinateUncertainty": 100.0},
                {"catalogNumber": "NY00232445", "species_standardized": "Packera dubia", "determiner_tier": "Tier_0_Type", "type_status": "Holotype", "stateProvince": "South Carolina", "county": "Kershaw", "locality": "Flat Rock", "habitat": "Granite", "decimalLatitude": 34.4770, "decimalLongitude": -80.6580, "coordinateUncertainty": 100.0},
                {"catalogNumber": "TRAP_CENT", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "is_centroid_or_inst_coord": True, "stateProvince": "SC", "county": "Kershaw", "locality": "Flat Rock", "habitat": "Granite", "decimalLatitude": 34.4770, "decimalLongitude": -80.6580, "coordinateUncertainty": 100.0},
                {"catalogNumber": "TRAP_SAND", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "SC", "county": "Kershaw", "locality": "Camden longleaf pine woods", "habitat": "Deep coastal sandhills", "decimalLatitude": 34.1800, "decimalLongitude": -80.6000, "coordinateUncertainty": 100.0},
                {"catalogNumber": "TRAP_UNC", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "stateProvince": "SC", "county": "Kershaw", "locality": "Flat Rock", "habitat": "Granite", "decimalLatitude": 34.4770, "decimalLongitude": -80.6580, "coordinateUncertainty": 15000.0},
                {"catalogNumber": "OBOV_LANC_PA", "species_standardized": "Packera obovata", "determiner_tier": "Tier_1_Gold", "stateProvince": "Pennsylvania", "county": "Lancaster", "locality": "Conestoga Creek limestone bluff", "habitat": "Calcareous woods", "decimalLatitude": 40.0200, "decimalLongitude": -76.3100, "coordinateUncertainty": 200.0},
                {"catalogNumber": "OBOV_TRAP_SC", "species_standardized": "Packera obovata", "determiner_tier": "Tier_1_Gold", "stateProvince": "South Carolina", "county": "Lancaster", "locality": "Lancaster woods", "habitat": "Limestone slope", "decimalLatitude": 34.7200, "decimalLongitude": -80.7700, "coordinateUncertainty": 200.0},
                {"catalogNumber": "PAUC_LAB_NL", "species_standardized": "Packera pauciflora", "determiner_tier": "Tier_2_Silver", "stateProvince": "Newfoundland & Labrador", "county": "", "locality": "Nain, Labrador calcareous fen", "habitat": "Tundra bog", "decimalLatitude": 56.5420, "decimalLongitude": -61.6930, "coordinateUncertainty": 500.0},
                {"catalogNumber": "PLAT_NE_OK", "species_standardized": "Packera plattensis", "determiner_tier": "Tier_1_Gold", "stateProvince": "Nebraska", "county": "Platte", "locality": "Platte River prairie near Columbus", "habitat": "Sandy prairie", "decimalLatitude": 41.4300, "decimalLongitude": -97.3600, "coordinateUncertainty": 300.0},
                {"catalogNumber": "PLAT_TRAP_MO", "species_standardized": "Packera plattensis", "determiner_tier": "Tier_1_Gold", "stateProvince": "Missouri", "county": "Platte", "locality": "Platte River bluff", "habitat": "Prairie", "decimalLatitude": 39.3700, "decimalLongitude": -94.7800, "coordinateUncertainty": 300.0},
            ])
            m_all = evaluate_locus_classicus_topotype_mask(df, workspace_root=ws)
            self.assertEqual(set(df.loc[m_all, "catalogNumber"]), {"FR_CORE", "HR_CORE", "FAR_BELT", "PREGPS_KERSH", "OBOV_LANC_PA", "PAUC_LAB_NL", "PLAT_NE_OK"})
            m_fig = evaluate_locus_classicus_topotype_mask(df, workspace_root=ws, allowed_tiers=("Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"))
            self.assertEqual(set(df.loc[m_fig, "catalogNumber"]), {"FR_CORE", "HR_CORE", "FAR_BELT", "OBOV_LANC_PA", "PAUC_LAB_NL", "PLAT_NE_OK"})

    def test_preflight_preservation_retains_colocated_and_ungeoref_topotypes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            _write_sample_locus_classicus_csv(ws)
            rows = [
                {"catalogNumber": f"FR_GEO_{i}", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver", "stateProvince": "SC", "county": "Kershaw", "locality": "Flat Rock SC 58", "habitat": "Granite flatrock", "decimalLatitude": 34.4770 + 0.001 * i, "decimalLongitude": -80.6580, "is_primary_duplicate": True, "is_rock_outcrop": True}
                for i in range(4)
            ] + [
                {"catalogNumber": f"FR_UNG_{i}", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze", "stateProvince": "SC", "county": "Kershaw", "locality": "Flat Rock granite outcrop", "habitat": "", "decimalLatitude": None, "decimalLongitude": None, "recordedBy": f"Coll{i}", "recordNumber": str(100 + i), "is_primary_duplicate": True}
                for i in range(4)
            ] + [
                {"catalogNumber": f"WAKE_GEO_{i}", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver", "stateProvince": "NC", "county": "Wake", "locality": "Roadside", "habitat": "Sandy slope", "decimalLatitude": 35.7800 + 0.001 * i, "decimalLongitude": -78.6400, "is_primary_duplicate": True}
                for i in range(4)
            ] + [
                {"catalogNumber": f"WAKE_UNG_{i}", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze", "stateProvince": "NC", "county": "Wake", "locality": "Roadside", "habitat": "", "decimalLatitude": None, "decimalLongitude": None, "recordedBy": f"WColl{i}", "recordNumber": str(200 + i), "is_primary_duplicate": True}
                for i in range(4)
            ]
            df = pd.DataFrame(rows)
            pres = resolve_preserved_cohort_catalog_numbers(df, set(), "Packera sp. nov.", workspace_root=ws)
            self.assertIsNotNone(pres)
            thinned = spatially_balance_and_thin_vouchers(
                df, spatial_thin_km=15.0, azonal_thin_km=5.0, max_ungeoref_per_county=2,
                primary_duplicates_only=True, preserve_all_gold=False, preserve_catalog_numbers=pres,
            )
            kept = set(thinned["catalogNumber"])
            for i in range(4):
                self.assertIn(f"FR_GEO_{i}", kept)
                self.assertIn(f"FR_UNG_{i}", kept)
            self.assertEqual(len([c for c in kept if c.startswith("WAKE_GEO_")]), 1)
            self.assertEqual(len([c for c in kept if c.startswith("WAKE_UNG_")]), 2)

    def test_multi_portal_harvest_worker_parity_and_short_circuit(self) -> None:
        results_by_w = {}
        for workers in (1, 4):
            with tempfile.TemporaryDirectory(prefix=f"topo_w{workers}_") as td:
                ws = Path(td)
                _write_sample_locus_classicus_csv(ws)
                _write_synthetic_sernec_zip(ws / "data" / "local_private" / "sernec_dwca" / "sernec_sc.zip")
                db_p = ws / "data" / "plantmatics.sqlite"
                conn = open_cloned_test_db(db_p)
                try:
                    # Heterotypic Senecio alabamensis holotype must NOT short-circuit Packera dubia topotype harvesting
                    upsert_vouchers_records(conn, [{
                        "catalogNumber": "NY00232445", "institutionCode": "NY", "species_standardized": "Packera dubia",
                        "scientificName": "Packera dubia", "species_raw": "Senecio alabamensis Britton",
                        "typified_basionym": "Senecio alabamensis", "concept_synonymy_status": "Heterotypic_Synonym",
                        "type_status": "Holotype", "determiner_tier": "Tier_0_Type", "stateProvince": "Alabama", "county": "Houston",
                    }])
                    conn.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id) VALUES ('NY00232445', 0);")
                    conn.execute("INSERT INTO extracted_leaves (catalogNumber, plant_individual_id, leaf_id, shape_id, contour_xy_json, leaf_zone) VALUES ('NY00232445', 0, 1, 'NY_1', '[[0,0],[1,1]]', 'basal');")
                    conn.commit()
                finally:
                    conn.close()

                calls: list[str] = []
                with patch("plantmatics.harvest.authority.step01_locus_classicus_topotypes.default_http_get", new=_make_fake_http_get(calls)):
                    st = harvest_missing_locus_classicus_topotypes(
                        db_path=db_p, target_taxa=["Packera dubia"], min_topotypes=12,
                        concurrency=workers, download_images=False, workspace_root=ws,
                    )
                results_by_w[workers] = (st["n_topotypes_ingested"], st["ingested_catalog_numbers"], st["affected_species"])
                self.assertEqual(set(st["ingested_catalog_numbers"]), {"CLEMS_FAR1", "NCU_PREGPS_FR", "USCH_BBOX_HR", "USCH_SENS_FR1"})
                with sqlite3.connect(str(db_p)) as c2:
                    row_s = c2.execute("SELECT is_sensitive_locality, species_standardized FROM vouchers WHERE catalogNumber = 'USCH_SENS_FR1';").fetchone()
                    self.assertEqual((int(row_s[0]), str(row_s[1])), (1, "Packera dubia"))
                    self.assertEqual(int(c2.execute("SELECT COUNT(*) FROM vouchers WHERE species_standardized = 'Packera tomentosa';").fetchone()[0]), 0)

                # Short-circuit #1: min_topotypes met -> 0 HTTP calls
                calls_sc1: list[str] = []
                with patch("plantmatics.harvest.authority.step01_locus_classicus_topotypes.default_http_get", new=_make_fake_http_get(calls_sc1)):
                    st_sc1 = harvest_missing_locus_classicus_topotypes(db_path=db_p, target_taxa=["Packera dubia"], min_topotypes=4, concurrency=workers, download_images=False, workspace_root=ws)
                self.assertEqual((calls_sc1, st_sc1["skipped_taxa"]["Packera dubia"]["reason"]), ([], "min_topotypes_met"))

                # Short-circuit #2: homotypic primary type with Step 02 basal contours -> 0 HTTP calls
                with sqlite3.connect(str(db_p)) as c3:
                    upsert_vouchers_records(c3, [{"catalogNumber": "PMICH_HOLO", "institutionCode": "P", "species_standardized": "Packera dubia", "scientificName": "Packera dubia", "species_raw": "Senecio tomentosus Michx.", "typified_basionym": "Senecio tomentosus", "concept_synonymy_status": "Homotypic_Synonym", "type_status": "Holotype", "determiner_tier": "Tier_0_Type", "stateProvince": "SC", "county": "Kershaw"}])
                    c3.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id) VALUES ('PMICH_HOLO', 0);")
                    c3.execute("INSERT INTO extracted_leaves (catalogNumber, plant_individual_id, leaf_id, shape_id, contour_xy_json, leaf_zone) VALUES ('PMICH_HOLO', 0, 1, 'PM_1', '[[0,0],[1,1]]', 'basal');")
                    c3.commit()
                calls_sc2: list[str] = []
                with patch("plantmatics.harvest.authority.step01_locus_classicus_topotypes.default_http_get", new=_make_fake_http_get(calls_sc2)):
                    st_sc2 = harvest_missing_locus_classicus_topotypes(db_path=db_p, target_taxa=["Packera dubia"], min_topotypes=20, concurrency=workers, download_images=False, workspace_root=ws)
                self.assertEqual((calls_sc2, st_sc2["skipped_taxa"]["Packera dubia"]["reason"]), ([], "homotypic_primary_type_present"))

        self.assertEqual(results_by_w[1], results_by_w[4])

    def test_cli_harvest_topotypes_flag_parsing(self) -> None:
        import importlib
        h_mod = importlib.import_module("plantmatics.harvest.intake.01_voucher_harvester")
        ns_root = root_main.build_parser().parse_args(["harvest", "--taxon", "Packera dubia", "--harvest-topotypes", "--download-images"])
        self.assertTrue(ns_root.harvest_topotypes)
        self.assertEqual(ns_root.taxa, ["Packera dubia"])
        ns_sub = h_mod.build_cli_parser().parse_args(["--taxon", "Packera dubia", "--harvest-topotypes"])
        self.assertTrue(ns_sub.harvest_topotypes)
        self.assertEqual(ns_sub.taxa, ["Packera dubia"])
        from plantmatics.harvest.intake.step01_harvester_media import optimize_herbarium_image_url
        from plantmatics.harvest.intake.step01_harvester_synonyms import _store_synonym_entry
        from plantmatics.harvest.authority.harvest_historical_infraspecific_types import _fetch_gbif_query
        self.assertEqual(optimize_herbarium_image_url("http://sweetgum.nybg.org/images3/518/020/00233203.jpg"), "https://sweetgum.nybg.org/images3/518/020/00233203.jpg")
        syn_t: dict[str, str] = {}
        _store_synonym_entry(syn_t, "senecio aureus var. angustifolius britton", "Packera anonyma", overwrite=True)
        self.assertEqual((syn_t.get("senecio aureus var. angustifolius"), "senecio aureus" in syn_t), ("Packera anonyma", False))
        seen_urls: list[str] = []
        def _fake_tp(url: str, **_kw):
            seen_urls.append(url)
            return json.dumps({"results": [
                {"catalogNumber": "NY_115271", "family": "Asteraceae", "countryCode": "US", "scientificName": "Senecio earlei Small", "typeStatus": "Holotype"},
                {"catalogNumber": "BAD_NONAST", "family": "Fabaceae", "countryCode": "US", "typeStatus": "Holotype"},
            ]}).encode("utf-8")
        with patch("plantmatics.harvest.authority.harvest_historical_infraspecific_types.default_http_get", new=_fake_tp):
            got = _fetch_gbif_query("Packera anonyma", types_only=True)
        self.assertEqual([(r["catalogNumber"], r["verbatimScientificName"]) for r in got], [("NY_115271", "Senecio earlei Small")])
        self.assertIn("typeStatus=Holotype", seen_urls[0])
        self.assertIn("typeStatus=Lectotype", seen_urls[0])
        self.assertNotIn("typeStatus=%2A", seen_urls[0])

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or fast audit active")
    def test_warm_r_topotype_resolution_and_overlay_highlighting(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            _write_sample_locus_classicus_csv(ws)
            r_code = (
                f'old_pr <- Sys.getenv("PLANTMATICS_ROOT", unset = ""); Sys.setenv(PLANTMATICS_ROOT = "{ws.as_posix()}"); '
                'on.exit(if (nzchar(old_pr)) Sys.setenv(PLANTMATICS_ROOT = old_pr) else Sys.unsetenv("PLANTMATICS_ROOT"), add = TRUE)\n'
            ) + r"""
        if (!exists(".resolve_locus_classicus_topotype_rows", mode = "function")) source("plantmatics/morphometrics/authority/auth_type_basionym_utils.R")
        if (!exists(".is_locus_classicus_topotype_r", mode = "function")) source("plantmatics/figures/shared/pub_label_math_utils.R")
        df_r <- data.frame(
          catalogNumber = c("FR_CORE", "HR_CORE", "FAR_OUTCROP", "KERSH_SAND1", "KERSH_SAND2", "HEND_NC", "PICK_SC", "CENT_FR", "HOLO_ALAB"),
          species_standardized = rep("Packera dubia", 9L),
          determiner_tier = c("Tier_1_Gold", "Tier_2_Silver", "Tier_1b_Author_Hypothesis", "Tier_1_Gold", "Tier_1_Gold", "Tier_1_Gold", "Tier_1_Gold", "Tier_1_Gold", "Tier_0_Type"),
          type_status = c(rep("", 8L), "Holotype"),
          is_type_specimen = c(rep(FALSE, 8L), TRUE),
          is_centroid_or_inst_coord = c(rep(FALSE, 7L), TRUE, FALSE),
          stateProvince = c("South Carolina", "SC", "South Carolina", "South Carolina", "South Carolina", "North Carolina", "South Carolina", "South Carolina", "South Carolina"),
          county = c("Kershaw", "Lancaster", "Lancaster", "Kershaw", "Kershaw", "Henderson", "Pickens", "Kershaw", "Kershaw"),
          locality = c("Flat Rock SC Hwy 58", "Hanging Rock", "Forty Acre Rock", "Camden sandhills", "Lugoff pine woods", "Flat Rock", "Flat Rock near Liberty", "Flat Rock", "Flat Rock"),
          habitat = c("Granite flatrock", "Granitic outcrop", "Granite outcrop", "Dry coastal sand", "Deep sandhills", "Granite ledge", "Granite outcrop", "Granite", "Granite"),
          decimalLatitude = c(34.4770, 34.5350, 34.6660, 34.1800, 34.1900, 35.2700, 34.7900, 34.4770, 34.4770),
          decimalLongitude = c(-80.6580, -80.6250, -80.5250, -80.6000, -80.6900, -82.4400, -82.7000, -80.6580, -80.6580),
          stringsAsFactors = FALSE
        )
        sel <- .resolve_locus_classicus_topotype_rows(df_r, 1:8, "Packera dubia")
        ov <- .is_locus_classicus_topotype_r(df_r)
        df_m <- data.frame(
          catalogNumber = c("OBOV_PA", "OBOV_SC", "PAUC_NL"), species_standardized = c("Packera obovata", "Packera obovata", "Packera pauciflora"),
          determiner_tier = c("Tier_1_Gold", "Tier_1_Gold", "Tier_2_Silver"), is_type_specimen = c(FALSE, FALSE, FALSE),
          is_centroid_or_inst_coord = c(FALSE, FALSE, FALSE), stateProvince = c("Pennsylvania", "South Carolina", "Newfoundland & Labrador"),
          county = c("Lancaster", "Lancaster", ""), locality = c("Conestoga Creek bluff", "Lancaster woods", "Nain, Labrador fen"),
          habitat = c("Limestone woods", "Limestone", "Calcareous bog"), decimalLatitude = c(40.02, 34.72, 56.542),
          decimalLongitude = c(-76.31, -80.77, -61.693), stringsAsFactors = FALSE
        )
        ov_m <- .is_locus_classicus_topotype_r(df_m)
        cat(jsonlite::toJSON(list(sel = df_r$catalogNumber[sel], ov = df_r$catalogNumber[ov], ov_m = df_m$catalogNumber[ov_m]), auto_unbox = FALSE))
        """
            proc = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step04", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"Warm-R topotype check failed:\n{proc.stderr}\n{proc.stdout}")
            res = json.loads(proc.stdout.strip().splitlines()[-1])
            self.assertEqual(set(res["sel"]), {"FR_CORE", "HR_CORE", "FAR_OUTCROP"})
            self.assertEqual(set(res["ov"]), {"FR_CORE", "HR_CORE", "FAR_OUTCROP"})
            self.assertEqual(set(res["ov_m"]), {"OBOV_PA", "PAUC_NL"})


if __name__ == "__main__":
    unittest.main()
