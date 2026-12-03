#!/usr/bin/env python3
"""Regression tests for Step 01 undated & high-uncertainty retention, exsiccatae fallback inheritance, SERNEC DwC-A intake, and herbarium voucher gate."""

from __future__ import annotations

import cv2
import numpy as np
import sqlite3
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import MagicMock

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import scripts.core.harvester as _harv
from scripts.core.db import get_db_connection
from scripts.core.step01_harvester_record_ingest import ingest_gbif_occurrence_record
from scripts.core.step01_media_qc_cache import _inherit_concordant_primary_metadata
from scripts.core.step01_sernec_dwca_intake import (
    hydrate_sqlite_vouchers_from_sernec_dwca,
    load_sernec_dwca_occurrence_records,
)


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


class TestStep01RetentionAndExsiccatae(unittest.TestCase):
    """Verify Step 01 retention hardening, concordant exsiccatae inheritance, SERNEC DwC-A hydration, and herbarium sheet gates."""

    def test_undated_and_high_uncertainty_vouchers_are_retained(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            h = _mock_harvester(Path(td))
            out_recs, seen, cat_inst = [], set(), {}
            counters = {"harvested": 0, "retained": 0, "western_excluded": 0}
            # 1. Undated non-type sheet (e.g. GA247856 Southern Appalachian P. schweinitziana)
            ingest_gbif_occurrence_record(
                h,
                {
                    "key": "101", "catalogNumber": "GA247856", "institutionCode": "GA",
                    "scientificName": "Packera schweinitziana", "stateProvince": "North Carolina",
                    "county": "Mitchell", "decimalLatitude": 36.106, "decimalLongitude": -82.111,
                    "coordinateUncertaintyInMeters": 12000.0,
                    "media": [{"type": "StillImage", "identifier": "https://img.example/ga.jpg"}],
                },
                "Packera schweinitziana", False, 2026, {}, out_recs, seen, cat_inst, counters,
            )
            self.assertEqual(len(out_recs), 1)
            self.assertIsNone(out_recs[0]["year"])
            self.assertIsNone(out_recs[0]["month"])
            self.assertIsNone(out_recs[0]["day"])
            self.assertEqual(out_recs[0]["georef_qc_status"], "high_uncertainty_retained")
            self.assertAlmostEqual(float(out_recs[0]["coordinateUncertainty"]), 12000.0, places=1)

    def test_concordant_secondary_rescue_inherits_primary_metadata_and_blocks_conflict(self) -> None:
        # Concordant gathering (CAS 637206 -> BRYV0273934)
        failed_gold = pd.Series({
            "catalogNumber": "CAS637206",
            "species_standardized": "Packera schweinitziana",
            "determiner_tier": "Tier_1_Gold",
            "identifiedBy": "Debra Trock",
            "identification_year": 1999,
            "county": "Mitchell",
            "stateProvince": "North Carolina",
            "regional_group": "Blue Ridge",
            "locality": "Roan Mountain bald",
            "decimalLatitude": 36.1064,
            "decimalLongitude": -82.1109,
            "coordinateUncertainty": 500.0,
            "georef_qc_status": "valid",
            "is_centroid_or_inst_coord": False,
            "exsiccatae_taxonomic_conflict": False,
        })
        promoted = pd.Series({
            "catalogNumber": "BRYV0273934",
            "species_standardized": "Packera schweinitziana",
            "determiner_tier": "Tier_3_Bronze",
            "identifiedBy": "",
            "identification_year": None,
            "county": "",
            "stateProvince": "North Carolina",
            "regional_group": "",
            "locality": "",
            "decimalLatitude": None,
            "decimalLongitude": None,
            "coordinateUncertainty": None,
            "georef_qc_status": "ungeoreferenced",
            "exsiccatae_taxonomic_conflict": False,
        })
        _inherit_concordant_primary_metadata(promoted, failed_gold, _harv)
        self.assertEqual(promoted["determiner_tier"], "Tier_1_Gold")
        self.assertEqual(promoted["identifiedBy"], "Debra Trock")
        self.assertEqual(promoted["county"], "Mitchell")
        self.assertEqual(promoted["regional_group"], "Blue Ridge")
        self.assertAlmostEqual(float(promoted["decimalLatitude"]), 36.1064, places=4)

        # Conflicting exsiccatae gathering MUST NOT inherit primary tier or coordinates
        promoted_conflict = pd.Series({
            "catalogNumber": "CONF_DUP",
            "species_standardized": "Packera schweinitziana",
            "determiner_tier": "Tier_3_Bronze",
            "identifiedBy": "",
            "county": "",
            "exsiccatae_taxonomic_conflict": True,
        })
        _inherit_concordant_primary_metadata(promoted_conflict, failed_gold, _harv)
        self.assertEqual(promoted_conflict["determiner_tier"], "Tier_3_Bronze")
        self.assertEqual(promoted_conflict["county"], "")

    def test_sernec_dwca_zip_parsing_and_sqlite_in_place_hydration(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            dwca_dir = tmp / "data" / "local_private" / "sernec_dwca"
            dwca_dir.mkdir(parents=True, exist_ok=True)
            zip_path = dwca_dir / "SymbOutput_test_DwC-A.zip"
            with zipfile.ZipFile(zip_path, "w") as zf:
                zf.writestr(
                    "occurrences.csv",
                    "id,institutionCode,catalogNumber,scientificName,genus,family,recordedBy,recordNumber,eventDate,year,month,day,"
                    "stateProvince,county,locality,decimalLatitude,decimalLongitude,coordinateUncertaintyInMeters,localitySecurity,"
                    "identifiedBy,taxonRemarks\n"
                    "1,NCU,NCU_ROAN_1,Packera schweinitziana,Packera,Asteraceae,B. Fuller,101,2023-06-20,2023,6,20,"
                    "North Carolina,Mitchell,Roan Mountain High Knob,36.10642,-82.11087,100,1,D. Trock,\n"
                    "2,NCU,NCU_NOV_GA,Packera sp.,Packera,Asteraceae,J. Irick,202,2023-05-04,2023,5,4,"
                    "Georgia,Catoosa,Chickamauga cedar glade,34.94238,-85.23328,100,0,A. Weakley,Packera nov. sp.\n",
                )
                zf.writestr(
                    "images.csv",
                    "coreid,goodQualityAccessURI,accessURI\n"
                    "1,https://sernec.example/roan_hi.jpg,https://sernec.example/roan.jpg\n"
                    "2,https://sernec.example/nov_hi.jpg,https://sernec.example/nov.jpg\n",
                )
                zf.writestr(
                    "identifications.csv",
                    "coreid,identifiedBy,dateIdentified,scientificName\n"
                    "1,Debra K. Trock,2024-01-10,Packera schweinitziana\n",
                )

            recs = load_sernec_dwca_occurrence_records(zip_path, require_image=True)
            self.assertEqual(len(recs), 2)
            by_cat = {r["catalogNumber"]: r for r in recs}
            self.assertAlmostEqual(float(by_cat["NCU_ROAN_1"]["decimalLatitude"]), 36.10642, places=4)
            self.assertTrue(bool(by_cat["NCU_ROAN_1"]["is_sensitive_locality"]))
            self.assertEqual(by_cat["NCU_ROAN_1"]["media"][0]["identifier"], "https://sernec.example/roan.jpg")
            self.assertEqual(by_cat["NCU_NOV_GA"]["taxonRemarks"], "Packera nov. sp.")

            db_path = tmp / "sernec_hyd.sqlite"
            conn = get_db_connection(db_path=db_path, init_schema=True, workspace_root=tmp)
            try:
                conn.executemany(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, stateProvince, decimalLatitude, decimalLongitude) VALUES (?, ?, ?, NULL, NULL);",
                    [("NCU_ROAN_1", "Packera schweinitziana", "North Carolina"), ("NCU_NOV_GA", "Packera sp. nov.", "Georgia")],
                )
                conn.commit()
            finally:
                conn.close()

            h_stats = hydrate_sqlite_vouchers_from_sernec_dwca(db_path, workspace_root=tmp)
            self.assertEqual(h_stats["coords_hydrated"], 2)
            self.assertEqual(h_stats["counties_hydrated"], 2)
            self.assertEqual(h_stats["novel_tagged"], 1)

            with sqlite3.connect(str(db_path)) as c_chk:
                row1 = c_chk.execute(
                    "SELECT decimalLatitude, decimalLongitude, county, is_sensitive_locality FROM vouchers WHERE catalogNumber='NCU_ROAN_1';"
                ).fetchone()
                self.assertAlmostEqual(float(row1[0]), 36.10642, places=4)
                self.assertAlmostEqual(float(row1[1]), -82.11087, places=4)
                self.assertEqual(row1[2], "Mitchell")
                self.assertEqual(int(row1[3]), 1)
                row2 = c_chk.execute(
                    "SELECT concept_synonymy_status, is_open_or_hybrid_concept FROM vouchers WHERE catalogNumber='NCU_NOV_GA';"
                ).fetchone()
                self.assertEqual(row2, ("Putative_Novel_Query", 1))

    def test_herbarium_voucher_only_gate_blocks_field_photos_and_keeps_historic_sheets(self) -> None:
        from scripts.core.step01_harvester_media import extract_high_res_image_url
        from scripts.core.step01_herbarium_sheet_gate import (
            evaluate_herbarium_sheet_gate,
            is_non_voucher_occurrence_record,
        )

        self.assertTrue(is_non_voucher_occurrence_record({"basisOfRecord": "HUMAN_OBSERVATION"}))
        self.assertTrue(is_non_voucher_occurrence_record({"basisOfRecord": "PRESERVED_SPECIMEN", "institutionCode": "iNaturalist"}))
        self.assertFalse(is_non_voucher_occurrence_record({"basisOfRecord": "PRESERVED_SPECIMEN", "institutionCode": "NCU"}))

        media = [
            {"type": "StillImage", "identifier": "https://static.inaturalist.org/photos/12345/original.jpg", "title": "Living plant in situ"},
            {"type": "StillImage", "identifier": "https://midwestherbaria.org/imglib/IND/IND-0157722_lg.jpg", "title": "Herbarium specimen sheet"},
        ]
        self.assertIn("midwestherbaria.org", str(extract_high_res_image_url(media)))

        rng = np.random.default_rng(11)
        field_bgr = np.zeros((300, 300, 3), dtype=np.uint8)
        field_bgr[:, :, 0] = rng.integers(15, 55, size=(300, 300))
        field_bgr[:, :, 1] = rng.integers(110, 185, size=(300, 300))
        field_bgr[:, :, 2] = rng.integers(25, 75, size=(300, 300))
        ok_f, r_f, _ = evaluate_herbarium_sheet_gate(field_bgr)
        self.assertFalse(ok_f)
        self.assertIn("NON_HERBARIUM", r_f)

        aged_bgr = np.full((300, 220, 3), (155, 195, 212), dtype=np.uint8)
        cv2.line(aged_bgr, (110, 40), (110, 250), (45, 72, 95), 8)
        self.assertTrue(evaluate_herbarium_sheet_gate(aged_bgr)[0])
        self.assertTrue(evaluate_herbarium_sheet_gate(aged_bgr, archival_boxes=[((10, 180, 290, 215), "Ruler", 0.92)], sheet_hw=(300, 220))[0])

        table_bgr = np.full((900, 900, 3), (235, 238, 240), dtype=np.uint8)
        table_bgr[200:650, 320:580] = (35, 155, 50)
        ok_t, r_t, _ = evaluate_herbarium_sheet_gate(table_bgr, archival_boxes=[], sheet_hw=(900, 900))
        self.assertFalse(ok_t)
        self.assertIn("UNPRESSED", r_t)


if __name__ == "__main__":
    unittest.main()
