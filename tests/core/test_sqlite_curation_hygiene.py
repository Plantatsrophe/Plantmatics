#!/usr/bin/env python3
"""
Regression test suite for the 6-Phase Database Curation & Hardening overhaul:
  - 54-column canonical `vouchers` schema rebuild, `CHECK` constraints, `doy` calc, and overwrite-safe UPSERT.
  - Symbiota `YYYY-00-00` study-author stamp reversion and non-person `identifiedBy` blocking.
  - Non-adjacent county polygon quarantine, empirical multi-collector centroids, and exsiccatae coord consensus.
  - Bare-numeric `<INST>_<id>` deduplication, identical SHA-256 scan merging, `doctor --strict-db`, and live DB audit.
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import pandas as pd
from PIL import Image

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import main
from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.core.db.schema.db_schema_vouchers_rebuild import _CANONICAL_VOUCHERS_COLS
from plantmatics.harvest.curation.step01_catalog_dedup_utils import (
    canonicalize_voucher_catalog_number,
    resolve_symbiota_prior_physical_determination,
)
from plantmatics.harvest.spatial.step01_coord_consensus_utils import (
    detect_dms_concatenation_error,
    detect_empirical_multicollector_centroids,
    evaluate_polygon_admin_mismatch,
    reconcile_exsiccatae_duplicate_coordinates,
)
from plantmatics.harvest.authority.taxonomy_authority import apply_corpus_authority_tiers, parse_determiner_tier
from plantmatics.harvest.spatial.usda_plants_ranges import load_us_county_spatial_graph
from plantmatics.harvest.curation.curate_and_harden_sqlite_db import curate_sqlite_database
from plantmatics.harvest.curation.sqlite_curation_audit_utils import audit_sqlite_database_integrity


class TestSQLiteCurationAndHardening(unittest.TestCase):
    """End-to-end verification of SQLite schema constraints, Step 01 gates, and strict DB curation."""

    def test_vouchers_canonical_rebuild_checks_doy_and_overwrite_upsert(self) -> None:
        """Verify zombie column stripping, CHECK constraints, auto-DOY, and None overwrite preserving Step 02."""
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            db_p = ws / "data" / "plantmatics.sqlite"
            db_p.parent.mkdir(parents=True, exist_ok=True)
            raw = sqlite3.connect(db_p)
            raw.executescript(
                """
                PRAGMA user_version = 20261127;
                CREATE TABLE vouchers (
                    catalogNumber TEXT PRIMARY KEY,
                    scientificName TEXT,
                    decimalLatitude REAL,
                    decimalLongitude REAL,
                    legacy_extra_zombie_col TEXT
                );
                INSERT INTO vouchers VALUES ('NCU_Z1', 'Packera aurea', 0.0, 0.0, 'stale');
                """
            )
            raw.commit()
            raw.close()

            conn = get_db_connection(db_p, init_schema=True, workspace_root=ws)
            try:
                cols = [r[1] for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()]
                self.assertEqual(tuple(cols), _CANONICAL_VOUCHERS_COLS)
                self.assertNotIn("legacy_extra_zombie_col", cols)
                # (0, 0) Null Island sanitized to NULL during canonical rebuild
                z_row = conn.execute("SELECT decimalLatitude, decimalLongitude FROM vouchers WHERE catalogNumber='NCU_Z1';").fetchone()
                self.assertEqual((z_row[0], z_row[1]), (None, None))

                # Direct SQL CHECK constraint blocks (0, 0) and invalid DOY
                with self.assertRaises(sqlite3.IntegrityError):
                    with conn:
                        conn.execute("INSERT INTO vouchers (catalogNumber, decimalLatitude, decimalLongitude) VALUES ('BAD_0', 0.0, 0.0);")
                with self.assertRaises(sqlite3.IntegrityError):
                    with conn:
                        conn.execute("INSERT INTO vouchers (catalogNumber, doy) VALUES ('BAD_DOY', 400.0);")

                # Upsert computes DOY and preserves Step 02 pixels_per_mm while allowing Step 01 None overwrite
                upsert_vouchers_records(conn, [{
                    "catalogNumber": "NCU_UP_1", "institutionCode": "NCU", "scientificName": "Packera serpenticola",
                    "identifiedBy": "Wrong Batch Stamp", "decimalLatitude": 35.53, "decimalLongitude": -83.37,
                    "year": 2000, "month": 5, "day": 14, "pixels_per_mm": 24.5, "is_calibrated_mm": 1, "qc_status": "PASS",
                }])
                r1 = conn.execute("SELECT doy, identifiedBy, decimalLatitude, pixels_per_mm, qc_status FROM vouchers WHERE catalogNumber='NCU_UP_1';").fetchone()
                self.assertEqual((r1[0], r1[1], r1[2], r1[3], r1[4]), (135.0, "Wrong Batch Stamp", 35.53, 24.5, "PASS"))

                upsert_vouchers_records(conn, [{
                    "catalogNumber": "NCU_UP_1", "identifiedBy": "", "decimalLatitude": None, "decimalLongitude": None,
                }])
                r2 = conn.execute("SELECT identifiedBy, decimalLatitude, pixels_per_mm, qc_status FROM vouchers WHERE catalogNumber='NCU_UP_1';").fetchone()
                self.assertEqual((r2[0], r2[1], r2[2], r2[3]), (None, None, 24.5, "PASS"))
            finally:
                conn.close()

    def test_symbiota_batch_stamp_reversion_and_non_person_identified_by_gates(self) -> None:
        """Verify NCU00368491-style 2022-00-00 reversion, folder-move clearing, and bare-taxon identifiedBy blocking."""
        rev_mahoney = resolve_symbiota_prior_physical_determination(
            identified_by="Fuller, J. Brandon",
            date_identified="2022-00-00",
            recorded_by="H. E. Ahles",
            scientific_name="Packera serpenticola",
            ident_rows_for_coreid=[
                {"scientificName": "Packera serpenticola", "identifiedBy": "Fuller, J. Brandon", "dateIdentified": "2022-00-00"},
                {"scientificName": "Packera obovata", "identifiedBy": "Mahoney, Alison McKenzie", "dateIdentified": "1997"},
            ],
        )
        self.assertIsNotNone(rev_mahoney)
        assert rev_mahoney is not None
        self.assertEqual(rev_mahoney["scientificName"], "Packera obovata")
        self.assertEqual(rev_mahoney["identifiedBy"], "Mahoney, Alison McKenzie")
        self.assertEqual(rev_mahoney["audit_flag"], "sernec_symbiota_batch_stamp_reverted")

        rev_folder = resolve_symbiota_prior_physical_determination(
            identified_by="Fuller, J. Brandon",
            date_identified="2022-00-00",
            recorded_by="A. E. Radford",
            scientific_name="Packera dubia",
            ident_rows_for_coreid=[
                {"scientificName": "Packera dubia", "identifiedBy": "Fuller, J. Brandon", "dateIdentified": "2022-00-00"},
            ],
        )
        assert rev_folder is not None
        self.assertEqual(rev_folder["identifiedBy"], "")
        self.assertEqual(rev_folder["audit_flag"], "sernec_symbiota_folder_stamp_cleared")

        # Personal collection by Fuller is never reverted
        self.assertIsNone(resolve_symbiota_prior_physical_determination(
            "Fuller, J. Brandon", "2022-00-00", "J. Brandon Fuller", "Packera dubia", []
        ))

        for bad_det in ("Packera aurea (L.) Á. & D. Löve", "Senecio aureus | det. unknown | s.d.", "not specified", "s.d."):
            tier, _, clean_det = parse_determiner_tier(None, bad_det, "Collector", bad_det, "NCU", "Rich rocky woods along creek", "Woods")
            self.assertEqual(tier, "Tier_3_Bronze")
            self.assertEqual(clean_det, "")

        df_stamp = pd.DataFrame([
            {"catalogNumber": "STAMP_1", "institutionCode": "NCU", "scientificName": "Packera dubia", "identifiedBy": "Fuller, J. Brandon", "recordedBy": "H. E. Ahles", "dateIdentified": "2022-00-00", "locality": "Woods"},
            {"catalogNumber": "SELF_1", "institutionCode": "NCU", "scientificName": "Packera dubia", "identifiedBy": "Fuller, J. Brandon", "recordedBy": "J. Brandon Fuller", "dateIdentified": "2022-00-00", "locality": "Woods"},
            {"catalogNumber": "DATED_1", "institutionCode": "NCU", "scientificName": "Packera dubia", "identifiedBy": "Fuller, J. Brandon", "recordedBy": "H. E. Ahles", "dateIdentified": "2025-04-19", "locality": "Woods"},
        ])
        scored = apply_corpus_authority_tiers(df_stamp).set_index("catalogNumber")
        self.assertEqual(scored.loc["STAMP_1", "determiner_tier"], "Tier_3_Bronze")
        self.assertEqual(scored.loc["SELF_1", "determiner_tier"], "Tier_1b_Author_Hypothesis")
        self.assertEqual(scored.loc["DATED_1", "determiner_tier"], "Tier_1b_Author_Hypothesis")

    def test_polygon_mismatch_dms_centroids_and_exsiccatae_coord_consensus(self) -> None:
        """Verify Swain-vs-Clay county mismatch, 1-ring adjacency tolerance, DMS detection, and UF_267433-style snapping."""
        us_sg = load_us_county_spatial_graph(allow_download=False)
        if us_sg.get("is_complete_national_layer"):
            # Swain Co. (35.53, -83.37) is non-adjacent to Clay Co., NC -> quarantined
            bad_sw, reas_sw = evaluate_polygon_admin_mismatch(35.53, -83.37, county="Clay", state_prov="North Carolina", us_spatial_graph=us_sg)
            self.assertTrue(bad_sw)
            self.assertEqual(reas_sw, "county_polygon_non_adjacent_mismatch")
            # Durham Co. (35.90, -79.00) is 1-ring adjacent to Orange Co., NC -> allowed
            bad_adj, _ = evaluate_polygon_admin_mismatch(35.90, -79.00, county="Orange", state_prov="North Carolina", us_spatial_graph=us_sg)
            self.assertFalse(bad_adj)

        is_dms, dms_r = detect_dms_concatenation_error(35.3530, -83.4530, "35°35'30\"N, 83°45'30\"W, rocky slope")
        self.assertTrue(is_dms)
        self.assertEqual(dms_r, "dms_entered_as_decimal")

        surnames_6 = ("Ahles", "Radford", "Bell", "Bozeman", "Leonard", "Massey")
        mc_rows = [
            {"catalogNumber": f"TOWN_{i}", "decimalLatitude": 35.9102, "decimalLongitude": -79.0558, "recordedBy": surnames_6[i], "year": 1970 + i, "locality": "Chapel Hill", "county": "Orange", "stateProvince": "NC"}
            for i in range(6)
        ] + [
            {"catalogNumber": f"BUCK_{i}", "decimalLatitude": 35.0842, "decimalLongitude": -83.6167, "recordedBy": surnames_6[i], "year": 1990 + i, "locality": "Buck Creek serpentine barren", "county": "Clay", "stateProvince": "NC"}
            for i in range(6)
        ]
        flagged_mc = detect_empirical_multicollector_centroids(mc_rows)
        self.assertEqual(flagged_mc, {f"TOWN_{i}" for i in range(6)})

        dup_rows = [
            {"catalogNumber": "GH_28228", "exsiccatae_key": "boufford_28228_2000-05-14", "recordNumber": "28228", "decimalLatitude": 35.0842, "decimalLongitude": -83.6167, "county": "Clay", "stateProvince": "NC", "is_centroid_or_inst_coord": 0},
            {"catalogNumber": "NY_28228", "exsiccatae_key": "boufford_28228_2000-05-14", "recordNumber": "28228", "decimalLatitude": 35.0840, "decimalLongitude": -83.6165, "county": "Clay", "stateProvince": "NC", "is_centroid_or_inst_coord": 0},
            {"catalogNumber": "UF_267433", "exsiccatae_key": "boufford_28228_2000-05-14", "recordNumber": "28228", "decimalLatitude": 35.5300, "decimalLongitude": -83.3700, "county": "Clay", "stateProvince": "NC", "is_centroid_or_inst_coord": 1},
        ]
        c_stats = reconcile_exsiccatae_duplicate_coordinates(dup_rows, us_spatial_graph=us_sg)
        self.assertEqual(c_stats["snapped"], 1)
        self.assertAlmostEqual(float(dup_rows[2]["decimalLatitude"]), 35.0841, places=3)
        self.assertEqual(int(dup_rows[2]["is_centroid_or_inst_coord"]), 0)
        self.assertIn("exsiccatae_coord_consensus_snapped", dup_rows[2]["curation_audit_flags"])

    def test_end_to_end_curate_sqlite_doctor_strict_db_and_live_canonical_db(self) -> None:
        """Verify curate_sqlite_database(), check-env --strict-db, and canonical data/plantmatics.sqlite integrity."""
        self.assertEqual(canonicalize_voucher_catalog_number("267433", "UF"), "UF_267433")

        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            raw_v = ws / "data" / "raw_vouchers"
            tables_d = ws / "data" / "tables"
            raw_v.mkdir(parents=True, exist_ok=True)
            tables_d.mkdir(parents=True, exist_ok=True)
            for d_rel in ("data/contours", "outputs/figures"):
                (ws / d_rel).mkdir(parents=True, exist_ok=True)
            db_p = ws / "data" / "plantmatics.sqlite"

            img_a = raw_v / "UF_267433.webp"
            img_b = raw_v / "GH_001.webp"
            img_b_dup = raw_v / "GH_002.webp"
            Image.new("RGB", (64, 64), (40, 90, 50)).save(img_a, format="WEBP")
            Image.new("RGB", (64, 64), (90, 40, 50)).save(img_b, format="WEBP")
            img_b_dup.write_bytes(img_b.read_bytes())

            conn = get_db_connection(db_p, init_schema=True, workspace_root=ws)
            try:
                upsert_vouchers_records(conn, [
                    {"catalogNumber": "267433", "institutionCode": "UF", "scientificName": "Packera serpenticola", "species_standardized": "Packera serpenticola", "recordedBy": "D. E. Boufford", "recordNumber": "28228", "year": 2000, "month": 5, "day": 14, "eventDate": "2000-05-14", "county": "Clay", "stateProvince": "North Carolina", "decimalLatitude": 35.0842, "decimalLongitude": -83.6167},
                    {"catalogNumber": "UF_267433", "institutionCode": "UF", "scientificName": "Packera serpenticola", "species_standardized": "Packera serpenticola", "recordedBy": "D. E. Boufford", "recordNumber": "28228", "year": 2000, "month": 5, "day": 14, "eventDate": "2000-05-14", "county": "Clay", "stateProvince": "North Carolina", "decimalLatitude": 35.0842, "decimalLongitude": -83.6167, "image_path": "data/raw_vouchers/UF_267433.webp"},
                    {"catalogNumber": "GH_001", "institutionCode": "GH", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "identifiedBy": "Packera aurea", "year": 2010, "month": 6, "day": 1, "eventDate": "2010-06-01", "county": "Orange", "stateProvince": "North Carolina", "decimalLatitude": 36.02, "decimalLongitude": -79.10, "image_path": "data/raw_vouchers/GH_001.webp"},
                    {"catalogNumber": "GH_002", "institutionCode": "GH", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "year": 2010, "month": 6, "day": 1, "eventDate": "2010-06-01", "county": "Orange", "stateProvince": "North Carolina", "decimalLatitude": 36.02, "decimalLongitude": -79.10, "image_path": "data/raw_vouchers/GH_002.webp"},
                    {"catalogNumber": "GHOST_NO_IMG", "institutionCode": "NCU", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "stateProvince": "North Carolina"},
                ])
            finally:
                conn.close()

            pre_audit = audit_sqlite_database_integrity(db_p, workspace_root=ws)
            self.assertFalse(pre_audit["passed"])

            res = curate_sqlite_database(db_p, workspace_root=ws, prune_old_runs=False)
            self.assertTrue(res["post_audit"]["passed"], f"Post-curation violations: {res['post_audit']}")
            self.assertEqual(res["bare_numeric_merged"], 1)
            self.assertEqual(res["identical_scans_deduped"], 1)
            self.assertEqual(res["imageless_ghost_rows_deleted"], 1)
            self.assertEqual(res["final_vouchers"], 2)

            dummy_w = ws / "w.onnx"
            dummy_w.write_bytes(b"ONNX" * 32)
            cfg_f = ws / "config.yaml"
            cfg_f.write_text(f"paths:\n  model_weights: {dummy_w}\n", encoding="utf-8")
            doc_args = argparse.Namespace(strict=False, strict_db=True, db=db_p, config=str(cfg_f))
            probe_ok = MagicMock(returncode=0, stdout="ALL_INSTALLED\n", stderr="")
            with patch("shutil.which", return_value="/usr/bin/Rscript"), \
                 patch("subprocess.run", return_value=probe_ok), \
                 patch("importlib.import_module", return_value=MagicMock(__version__="1.0")), \
                 patch("main.PROJECT_ROOT", ws), \
                 patch("plantmatics.pipeline.cli.cli_env_doctor.PROJECT_ROOT", ws):
                self.assertTrue(main.check_environment(doc_args))

        from tests._fixtures._r_session import live_data_enabled
        canon_db = PROJECT_ROOT / "data" / "plantmatics.sqlite"
        if live_data_enabled() and canon_db.is_file():
            live_audit = audit_sqlite_database_integrity(canon_db, workspace_root=PROJECT_ROOT)
            self.assertTrue(live_audit["passed"], f"Canonical data/plantmatics.sqlite failed strict audit: {live_audit}")


if __name__ == "__main__":
    unittest.main()
