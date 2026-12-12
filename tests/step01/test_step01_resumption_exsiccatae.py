#!/usr/bin/env python3
"""Unit tests for Step 01 download resumption, exsiccatae stratification, retention hardening, SERNEC DwC-A intake, and herbarium sheet gate."""

from __future__ import annotations

import asyncio
import sqlite3
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import MagicMock, patch

import cv2
import numpy as np
import pandas as pd

import plantmatics.harvest.intake.harvester as _harv
from plantmatics.harvest.intake.harvester import download_all_voucher_images, download_single_image, export_curated_table
from plantmatics.harvest.intake.step01_harvester_media import extract_high_res_image_url
from plantmatics.harvest.intake.step01_harvester_record_ingest import ingest_gbif_occurrence_record
from plantmatics.harvest.intake.step01_herbarium_sheet_gate import evaluate_herbarium_sheet_gate, is_non_voucher_occurrence_record
from plantmatics.harvest.intake.step01_media_qc_cache import _inherit_concordant_primary_metadata
from plantmatics.harvest.intake.step01_sernec_dwca_intake import hydrate_sqlite_vouchers_from_sernec_dwca, load_sernec_dwca_occurrence_records
from plantmatics.harvest.authority.taxonomy_authority import (
    generate_exsiccatae_key,
    haversine_distance_meters,
    normalize_collector,
    normalize_event_date,
    normalize_record_number,
    stratify_duplicates,
)
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _mock_harvester(workspace: Path) -> MagicMock:
    h = MagicMock()
    h.workspace_dir, h.geographic_scope, h.exclude_western, h.harvest_full_continental_range = workspace, "eastern_na", True, False
    h.western_longitude_threshold, h.max_uncertainty_meters, h.is_genus_wide, h.expand_synonyms = -100.0, 5000.0, True, True
    h._protected_packera_taxa, h._cached_user_query_cats = set(), set()
    return h


class TestVoucherResumptionExsiccataeAndRetention(unittest.TestCase):
    """Download resumption, atomic CSV merge, exsiccatae stratification, retention, SERNEC DwC-A, and sheet gates."""

    def test_download_resumption_force_counters_and_atomic_merge(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            dest = d / "NCU000123.jpg"
            dest.write_bytes(b"\xff\xd8\xff" + b"A" * 2048)
            mock_sess, mock_log = MagicMock(), MagicMock()
            ok, skipped = asyncio.run(download_single_image(mock_sess, "https://example.com/sheet.jpg", dest, asyncio.Semaphore(1), force=False, logger=mock_log))
            self.assertEqual((ok, skipped), (True, True))
            mock_sess.get.assert_not_called()
            self.assertIn("Skipping download for existing voucher", mock_log.info.call_args[0][0])

            # force=True redownloads atomically
            dest2 = d / "NCU000456.jpg"
            dest2.write_bytes(b"old_data")
            payload = b"\xff\xd8\xff" + b"X" * 2048
            m_resp = MagicMock(status=200, headers={"Content-Type": "image/jpeg"})
            async def _read():
                return payload
            m_resp.read = _read
            class _Ctx:
                async def __aenter__(self): return m_resp
                async def __aexit__(self, *_a): pass
            m_sess2 = MagicMock()
            m_sess2.get.return_value = _Ctx()
            ok2, sk2 = asyncio.run(download_single_image(m_sess2, "https://example.com/sheet.jpg", dest2, asyncio.Semaphore(1), force=True))
            self.assertEqual((ok2, sk2, dest2.read_bytes()), (True, False, payload))

            # download_all_voucher_images counters
            img1 = d / "NCU_EXISTING.jpg"
            img1.write_bytes(b"\xff\xd8\xff" + b"Z" * 1500)
            with patch("plantmatics.harvest.intake.harvester.download_single_image", return_value=(True, False)):
                st = asyncio.run(download_all_voucher_images([("https://example.com/1.jpg", img1), ("https://example.com/2.jpg", d / "NCU_PENDING.jpg")], concurrency_limit=2, force=False, logger=mock_log))
            self.assertEqual((st["total"], st["skipped"], st["success"]), (2, 1, 1))

            # export_curated_table deduplicated merge keeping latest
            csv_p = d / "curated_vouchers.csv"
            export_curated_table(pd.DataFrame([{"catalogNumber": "NCU001", "scientificName": "Packera dubia", "year": 2020}, {"catalogNumber": "NCU002", "scientificName": "Packera dubia", "year": 2021}]), csv_p)
            export_curated_table(pd.DataFrame([{"catalogNumber": "NCU002", "scientificName": "Packera dubia", "year": 2022}, {"catalogNumber": "NCU003", "scientificName": "Packera dubia", "year": 2023}]), csv_p)
            df_m = pd.read_csv(csv_p)
            self.assertEqual((list(df_m["catalogNumber"]), int(df_m[df_m["catalogNumber"] == "NCU002"]["year"].iloc[0])), (["NCU001", "NCU002", "NCU003"], 2022))

    def test_exsiccatae_normalization_keys_and_haversine(self):
        for raw, exp in [("J. Brandon Fuller", "fuller"), ("J.B. Fuller", "fuller"), ("Fuller, J. Brandon", "fuller"), ("Fuller, J. B.", "fuller"), ("Fuller", "fuller"), ("A. Cronquist", "cronquist"), ("R. R. Kowal & J. B. Fuller", "kowal"), ("Robert R. Kowal with J. Brandon Fuller", "kowal"), ("Radford, Ahles & Bell", "radford"), ("J. B.", "jb"), ("Unknown", "unknown"), ("", "unknown"), (None, "unknown")]:
            self.assertEqual(normalize_collector(raw), exp)
        for raw, exp in [("#1042", "1042"), ("1042", "1042"), ("No. 1042", "1042"), ("No. 1042b", "1042b"), ("1042-A", "1042a"), ("2022-014", "2022-014"), ("2022-015", "2022-015"), ("Coll #5821", "5821"), ("s.n.", ""), ("s. n.", ""), ("sn", ""), ("unnumbered", ""), ("", ""), (None, "")]:
            self.assertEqual(normalize_record_number(raw), exp)
        for kw, exp in [({"event_date_raw": "1984-05-12"}, "1984-05-12"), ({"event_date_raw": "1984-05-12T00:00:00Z"}, "1984-05-12"), ({"event_date_raw": "1984/05/12"}, "1984-05-12"), ({"year": 1984, "month": 5, "day": 12}, "1984-05-12"), ({"year": 1984}, "1984-00-00"), ({"event_date_raw": "1984"}, "1984-00-00"), ({}, "unknown_date")]:
            self.assertEqual(normalize_event_date(**kw), exp)
        self.assertEqual(generate_exsiccatae_key("J. Brandon Fuller", "#1042", "1984-05-12"), "fuller_1042_1984-05-12")
        self.assertAlmostEqual(haversine_distance_meters(35.9123, -79.0512, 35.9123, -79.0512), 0.0, places=1)
        self.assertTrue(25.0 < haversine_distance_meters(35.9123, -79.0512, 35.9126, -79.0512) < 40.0)
        self.assertTrue(100.0 < haversine_distance_meters(35.9123, -79.0512, 35.9133, -79.0512) < 125.0)

    def test_stratify_duplicates_numbered_proximity_and_institutional_priority(self):
        s_num = stratify_duplicates(pd.DataFrame([
            {"catalogNumber": "NCU001", "institutionCode": "NCU", "recordedBy": "J. Brandon Fuller", "recordNumber": "1042", "eventDate": "1984-05-12", "determiner_tier": "Tier_2_Silver", "type_status": "None"},
            {"catalogNumber": "GA002", "institutionCode": "GA", "recordedBy": "J.B. Fuller", "recordNumber": "#1042", "eventDate": "1984-05-12", "determiner_tier": "Tier_3_Bronze", "type_status": "None"},
            {"catalogNumber": "US003", "institutionCode": "US", "recordedBy": "Fuller, J. Brandon", "recordNumber": "No. 1042", "eventDate": "1984-05-12", "determiner_tier": "Tier_3_Bronze", "type_status": "None"},
        ])).set_index("catalogNumber")
        self.assertEqual((s_num["exsiccatae_key"].nunique(), s_num.loc["NCU001", "exsiccatae_key"], int(s_num["is_primary_duplicate"].sum())), (1, "fuller_1042_1984-05-12", 1))
        self.assertTrue((s_num["duplicate_count"] == 3).all() and bool(s_num.loc["NCU001", "is_primary_duplicate"]))

        s_prox = stratify_duplicates(pd.DataFrame([
            {"catalogNumber": "SHEET_A", "institutionCode": "NCU", "recordedBy": "J. Brandon Fuller", "recordNumber": "s.n.", "eventDate": "1984-05-12", "decimalLatitude": 35.91230, "decimalLongitude": -79.05120, "determiner_tier": "Tier_2_Silver"},
            {"catalogNumber": "SHEET_B", "institutionCode": "GA", "recordedBy": "Fuller", "recordNumber": "", "eventDate": "1984-05-12", "decimalLatitude": 35.91245, "decimalLongitude": -79.05125, "determiner_tier": "Tier_3_Bronze"},
            {"catalogNumber": "SHEET_C", "institutionCode": "MO", "recordedBy": "Fuller", "recordNumber": "s.n.", "eventDate": "1984-05-12", "decimalLatitude": 36.50000, "decimalLongitude": -79.05120, "determiner_tier": "Tier_3_Bronze"},
        ]), max_distance_meters=50.0).set_index("catalogNumber")
        self.assertEqual(s_prox.loc["SHEET_A", "exsiccatae_key"], s_prox.loc["SHEET_B", "exsiccatae_key"])
        self.assertNotEqual(s_prox.loc["SHEET_A", "exsiccatae_key"], s_prox.loc["SHEET_C", "exsiccatae_key"])
        self.assertEqual((int(s_prox.loc["SHEET_A", "duplicate_count"]), int(s_prox.loc["SHEET_C", "duplicate_count"]), bool(s_prox.loc["SHEET_A", "is_primary_duplicate"]), bool(s_prox.loc["SHEET_B", "is_primary_duplicate"]), bool(s_prox.loc["SHEET_C", "is_primary_duplicate"])), (2, 1, True, False, True))

        # Priority: Type > Home Herbarium (NCU) > Tier 1 Specialist
        r1 = stratify_duplicates(pd.DataFrame([
            {"catalogNumber": "NCU_NORM", "institutionCode": "NCU", "recordedBy": "Fuller", "recordNumber": "100", "eventDate": "1990-06-01", "determiner_tier": "Tier_1_Gold", "type_status": "None"},
            {"catalogNumber": "GA_ISOTYPE", "institutionCode": "GA", "recordedBy": "Fuller", "recordNumber": "100", "eventDate": "1990-06-01", "determiner_tier": "Tier_2_Silver", "type_status": "Isotype"},
        ])).set_index("catalogNumber")
        self.assertTrue(bool(r1.loc["GA_ISOTYPE", "is_primary_duplicate"]) and not bool(r1.loc["NCU_NORM", "is_primary_duplicate"]))
        r2 = stratify_duplicates(pd.DataFrame([
            {"catalogNumber": "NCU_SHEET", "institutionCode": "NCU", "recordedBy": "Fuller", "recordNumber": "200", "eventDate": "1990-06-01", "determiner_tier": "Tier_2_Silver", "type_status": "None"},
            {"catalogNumber": "MO_SHEET", "institutionCode": "MO", "recordedBy": "Fuller", "recordNumber": "200", "eventDate": "1990-06-01", "determiner_tier": "Tier_2_Silver", "type_status": "None"},
        ])).set_index("catalogNumber")
        self.assertTrue(bool(r2.loc["NCU_SHEET", "is_primary_duplicate"]) and not bool(r2.loc["MO_SHEET", "is_primary_duplicate"]))
        r3 = stratify_duplicates(pd.DataFrame([
            {"catalogNumber": "GA_T1", "institutionCode": "GA", "recordedBy": "Fuller", "recordNumber": "300", "eventDate": "1990-06-01", "determiner_tier": "Tier_1_Gold", "type_status": "None"},
            {"catalogNumber": "MO_T3", "institutionCode": "MO", "recordedBy": "Fuller", "recordNumber": "300", "eventDate": "1990-06-01", "determiner_tier": "Tier_3_Bronze", "type_status": "None"},
        ])).set_index("catalogNumber")
        self.assertTrue(bool(r3.loc["GA_T1", "is_primary_duplicate"]) and not bool(r3.loc["MO_T3", "is_primary_duplicate"]))

    def test_undated_retention_secondary_inheritance_sernec_dwca_and_sheet_gate(self):
        """Verify undated/high-uncertainty retention, concordant secondary inheritance, SERNEC DwC-A hydration, and herbarium sheet gate."""
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            h = _mock_harvester(tmp)
            out_recs, seen, cat_inst, ctrs = [], set(), {}, {"harvested": 0, "retained": 0, "western_excluded": 0}
            ingest_gbif_occurrence_record(
                h, {"key": "101", "catalogNumber": "GA247856", "institutionCode": "GA", "scientificName": "Packera schweinitziana", "stateProvince": "North Carolina", "county": "Mitchell", "decimalLatitude": 36.106, "decimalLongitude": -82.111, "coordinateUncertaintyInMeters": 12000.0, "media": [{"type": "StillImage", "identifier": "https://img.example/ga.jpg"}]},
                "Packera schweinitziana", False, 2026, {}, out_recs, seen, cat_inst, ctrs,
            )
            self.assertEqual((len(out_recs), out_recs[0]["year"], out_recs[0]["georef_qc_status"]), (1, None, "high_uncertainty_retained"))
            self.assertAlmostEqual(float(out_recs[0]["coordinateUncertainty"]), 12000.0, places=1)

            # Concordant secondary rescue inherits metadata; conflicting duplicate blocked
            failed_gold = pd.Series({"catalogNumber": "CAS637206", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_1_Gold", "identifiedBy": "Debra Trock", "identification_year": 1999, "county": "Mitchell", "stateProvince": "North Carolina", "regional_group": "Blue Ridge", "locality": "Roan Mountain", "decimalLatitude": 36.1064, "decimalLongitude": -82.1109, "coordinateUncertainty": 500.0, "georef_qc_status": "valid", "is_centroid_or_inst_coord": False, "exsiccatae_taxonomic_conflict": False})
            promoted = pd.Series({"catalogNumber": "BRYV0273934", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_3_Bronze", "identifiedBy": "", "identification_year": None, "county": "", "stateProvince": "North Carolina", "regional_group": "", "locality": "", "decimalLatitude": None, "decimalLongitude": None, "coordinateUncertainty": None, "georef_qc_status": "ungeoreferenced", "exsiccatae_taxonomic_conflict": False})
            _inherit_concordant_primary_metadata(promoted, failed_gold, _harv)
            self.assertEqual((promoted["determiner_tier"], promoted["identifiedBy"], promoted["county"], promoted["regional_group"]), ("Tier_1_Gold", "Debra Trock", "Mitchell", "Blue Ridge"))
            self.assertAlmostEqual(float(promoted["decimalLatitude"]), 36.1064, places=4)
            p_conf = pd.Series({"catalogNumber": "CONF_DUP", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_3_Bronze", "identifiedBy": "", "county": "", "exsiccatae_taxonomic_conflict": True})
            _inherit_concordant_primary_metadata(p_conf, failed_gold, _harv)
            self.assertEqual((p_conf["determiner_tier"], p_conf["county"]), ("Tier_3_Bronze", ""))

            # SERNEC DwC-A zip parsing & SQLite hydration
            dwca_dir = tmp / "data" / "local_private" / "sernec_dwca"
            dwca_dir.mkdir(parents=True, exist_ok=True)
            zip_p = dwca_dir / "SymbOutput_test_DwC-A.zip"
            with zipfile.ZipFile(zip_p, "w") as zf:
                zf.writestr("occurrences.csv", "id,institutionCode,catalogNumber,scientificName,genus,family,recordedBy,recordNumber,eventDate,year,month,day,stateProvince,county,locality,decimalLatitude,decimalLongitude,coordinateUncertaintyInMeters,localitySecurity,identifiedBy,taxonRemarks\n1,NCU,NCU_ROAN_1,Packera schweinitziana,Packera,Asteraceae,B. Fuller,101,2023-06-20,2023,6,20,North Carolina,Mitchell,Roan Mountain High Knob,36.10642,-82.11087,100,1,D. Trock,\n2,NCU,NCU_NOV_GA,Packera sp.,Packera,Asteraceae,J. Irick,202,2023-05-04,2023,5,4,Georgia,Catoosa,Chickamauga cedar glade,34.94238,-85.23328,100,0,A. Weakley,Packera nov. sp.\n")
                zf.writestr("images.csv", "coreid,goodQualityAccessURI,accessURI\n1,https://sernec.example/roan_hi.jpg,https://sernec.example/roan.jpg\n2,https://sernec.example/nov_hi.jpg,https://sernec.example/nov.jpg\n")
                zf.writestr("identifications.csv", "coreid,identifiedBy,dateIdentified,scientificName\n1,Debra K. Trock,2024-01-10,Packera schweinitziana\n")
            recs = load_sernec_dwca_occurrence_records(zip_p, require_image=True)
            by_cat = {r["catalogNumber"]: r for r in recs}
            self.assertTrue(len(recs) == 2 and bool(by_cat["NCU_ROAN_1"]["is_sensitive_locality"]) and by_cat["NCU_ROAN_1"]["media"][0]["identifier"] == "https://sernec.example/roan.jpg")
            db_p = tmp / "sernec_hyd.sqlite"
            conn = open_cloned_test_db(db_p)
            try:
                with conn:
                    conn.executemany("INSERT INTO vouchers (catalogNumber, species_standardized, stateProvince, decimalLatitude, decimalLongitude) VALUES (?, ?, ?, NULL, NULL);", [("NCU_ROAN_1", "Packera schweinitziana", "North Carolina"), ("NCU_NOV_GA", "Packera sp. nov.", "Georgia")])
            finally:
                conn.close()
            hs = hydrate_sqlite_vouchers_from_sernec_dwca(db_p, workspace_root=tmp)
            self.assertEqual((hs["coords_hydrated"], hs["counties_hydrated"], hs["novel_tagged"]), (2, 2, 1))
            with sqlite3.connect(str(db_p)) as chk:
                r1 = chk.execute("SELECT decimalLatitude, decimalLongitude, county, is_sensitive_locality FROM vouchers WHERE catalogNumber='NCU_ROAN_1';").fetchone()
                r2 = chk.execute("SELECT concept_synonymy_status, is_open_or_hybrid_concept FROM vouchers WHERE catalogNumber='NCU_NOV_GA';").fetchone()
            self.assertTrue(abs(float(r1[0]) - 36.10642) < 1e-4 and r1[2] == "Mitchell" and int(r1[3]) == 1 and r2 == ("Putative_Novel_Query", 1))

        # Herbarium voucher-only sheet gate
        self.assertTrue(is_non_voucher_occurrence_record({"basisOfRecord": "HUMAN_OBSERVATION"}) and is_non_voucher_occurrence_record({"basisOfRecord": "PRESERVED_SPECIMEN", "institutionCode": "iNaturalist"}))
        self.assertFalse(is_non_voucher_occurrence_record({"basisOfRecord": "PRESERVED_SPECIMEN", "institutionCode": "NCU"}))
        self.assertIn("midwestherbaria.org", str(extract_high_res_image_url([{"type": "StillImage", "identifier": "https://static.inaturalist.org/photos/12345/original.jpg", "title": "Living plant"}, {"type": "StillImage", "identifier": "https://midwestherbaria.org/imglib/IND/IND-0157722_lg.jpg", "title": "Herbarium sheet"}])))
        rng = np.random.default_rng(11)
        field_bgr = np.stack([rng.integers(15, 55, (300, 300)), rng.integers(110, 185, (300, 300)), rng.integers(25, 75, (300, 300))], axis=-1).astype(np.uint8)
        ok_f, r_f, _ = evaluate_herbarium_sheet_gate(field_bgr)
        self.assertTrue((not ok_f) and "NON_HERBARIUM" in r_f)
        aged_bgr = np.full((300, 220, 3), (155, 195, 212), dtype=np.uint8)
        cv2.line(aged_bgr, (110, 40), (110, 250), (45, 72, 95), 8)
        self.assertTrue(evaluate_herbarium_sheet_gate(aged_bgr)[0] and evaluate_herbarium_sheet_gate(aged_bgr, archival_boxes=[((10, 180, 290, 215), "Ruler", 0.92)], sheet_hw=(300, 220))[0])
        table_bgr = np.full((900, 900, 3), (235, 238, 240), dtype=np.uint8)
        table_bgr[200:650, 320:580] = (35, 155, 50)
        ok_t, r_t, _ = evaluate_herbarium_sheet_gate(table_bgr, archival_boxes=[], sheet_hw=(900, 900))
        self.assertTrue((not ok_t) and "UNPRESSED" in r_t)


if __name__ == "__main__":
    unittest.main()
