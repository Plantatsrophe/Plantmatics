#!/usr/bin/env python3
"""Unit tests for Step 01 spatial balancing/thinning and EPA Level III ecoregion assignment."""

import importlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from plantmatics.harvest.authority import taxonomy_authority as ta
from plantmatics.harvest.spatial.epa_ecoregions import _normalize_us_county_name, infer_regional_group
from plantmatics.harvest.intake.harvester import VoucherHarvester
from plantmatics.harvest.spatial.step01_biogeography_utils import (
    evaluate_transcontinental_ecoregion_gate,
    normalize_packera_orthography,
    resolve_eastern_resident_whitelist,
    resolve_synonym_genera,
)
from plantmatics.harvest.authority.taxonomy_authority import spatially_balance_and_thin_vouchers
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


class TestSpatialBalancingAndThinning(unittest.TestCase):
    """Test suite for Milestone 1/4 spatial grid thinning, state/region quotas, and inverse-density weights."""

    def test_spatially_balance_and_thin_vouchers_nc_cluster_vs_ar_spread(self):
        """
        Verify that 200 NC vouchers clustered in 2 counties and 15 AR vouchers across 10 counties
        are thinned by spatial_thin_km=15.0, max_per_state=25 to at most 25 NC vouchers while
        retaining all Tier_1_Gold vouchers and computing valid spatial_balance_weight in [0.20, 3.00].
        """
        rng = np.random.default_rng(42)
        records = []

        # 200 NC vouchers clustered across 2 counties (Wake & Franklin), including 6 Tier_1_Gold anchors
        # and 10 secondary duplicate sheets
        gold_catalog_numbers = set()
        for i in range(200):
            is_gold = i < 6
            cat = f"NC_VOUCHER_{i:03d}"
            if is_gold:
                gold_catalog_numbers.add(cat)
            county = "Wake" if i % 2 == 0 else "Franklin"
            # Spread across ~30 grid cells in Wake/Franklin so grid thinning leaves >25 before max_per_state=25 caps at 25
            base_lat = 35.78 + (i % 10) * 0.16
            base_lon = -78.64 + ((i // 10) % 6) * 0.18
            records.append({
                "catalogNumber": cat,
                "institutionCode": "NCU",
                "scientificName": "Packera anonyma",
                "species_raw": "Packera anonyma",
                "determiner_tier": "Tier_1_Gold" if is_gold else ("Tier_2_Silver" if i % 5 == 0 else "Tier_3_Bronze"),
                "type_status": "Holotype" if i == 0 else "None",
                "county": county,
                "stateProvince": "NC",
                "decimalLatitude": float(base_lat + rng.normal(0.0, 0.005)),
                "decimalLongitude": float(base_lon + rng.normal(0.0, 0.005)),
                "coordinateUncertainty": 50.0 if is_gold else 500.0,
                "regional_group": "Piedmont_Granite_Flatrocks",
                "is_primary_duplicate": False if i >= 190 else True,
            })

        # 15 AR vouchers spread across 10 counties, separated by >25 km each
        for j in range(15):
            cat = f"AR_VOUCHER_{j:03d}"
            if j == 0:
                gold_catalog_numbers.add(cat)
            records.append({
                "catalogNumber": cat,
                "institutionCode": "UARK",
                "scientificName": "Packera anonyma",
                "species_raw": "Packera anonyma",
                "determiner_tier": "Tier_1_Gold" if j == 0 else "Tier_2_Silver",
                "type_status": "None",
                "county": f"AR_County_{j % 10}",
                "stateProvince": "AR",
                "decimalLatitude": float(34.20 + (j % 5) * 0.35),
                "decimalLongitude": float(-94.10 + (j // 5) * 0.45),
                "coordinateUncertainty": 100.0,
                "regional_group": "Interior_Prairie_Midwest",
                "is_primary_duplicate": True,
            })

        df_in = pd.DataFrame(records)
        manifest_df = pd.DataFrame([
            {"catalogNumber": "NC_VOUCHER_010", "leaf_id": 1, "efa_qc_pass": True},
            {"catalogNumber": "NC_VOUCHER_010", "leaf_id": 2, "efa_qc_pass": True},
        ])

        thinned = spatially_balance_and_thin_vouchers(
            df_in,
            spatial_thin_km=15.0,
            max_per_state=25,
            primary_duplicates_only=True,
            preserve_all_gold=True,
            manifest_df=manifest_df,
        )

        # 1. Secondary duplicates must be excluded
        self.assertTrue(thinned["is_primary_duplicate"].all())
        for i in range(190, 200):
            self.assertNotIn(f"NC_VOUCHER_{i:03d}", set(thinned["catalogNumber"]))

        # 2. NC vouchers capped at max_per_state=25
        nc_retained = thinned[thinned["stateProvince"] == "NC"]
        ar_retained = thinned[thinned["stateProvince"] == "AR"]
        self.assertLessEqual(len(nc_retained), 25)
        self.assertEqual(len(nc_retained), 25)
        self.assertEqual(len(ar_retained), 15)

        # 3. Both NC counties represented evenly and 100% of Tier_1_Gold vouchers retained
        self.assertEqual(set(nc_retained["county"].unique()), {"Wake", "Franklin"})
        self.assertTrue(gold_catalog_numbers.issubset(set(thinned["catalogNumber"])))

        # 4. Continuous spatial_balance_weight bounded in [0.20, 3.00] and normalized around 1.0
        self.assertIn("spatial_balance_weight", thinned.columns)
        weights = thinned["spatial_balance_weight"].to_numpy(dtype=float)
        self.assertTrue(np.all(np.isfinite(weights)))
        self.assertTrue(np.all((weights >= 0.20) & (weights <= 3.00)))
        self.assertAlmostEqual(float(np.mean(weights)), 1.0, delta=0.15)

        # Under-represented, spatially dispersed AR vouchers should have higher mean weight than dense NC vouchers
        mean_w_ar = float(ar_retained["spatial_balance_weight"].mean())
        mean_w_nc = float(nc_retained["spatial_balance_weight"].mean())
        self.assertGreater(mean_w_ar, mean_w_nc)

    def test_max_per_region_and_cli_arguments(self):
        """Verify max_per_region quota balancing on Tier B thinning."""
        df_reg = pd.DataFrame([
            {
                "catalogNumber": f"REG_R1_{i}",
                "species_standardized": "Packera dubia",
                "determiner_tier": "Tier_2_Silver",
                "regional_group": "Piedmont",
                "stateProvince": "NC" if i % 2 == 0 else "VA",
                "decimalLatitude": 35.5 + i * 0.2,
                "decimalLongitude": -79.0 - i * 0.2,
                "is_primary_duplicate": True,
            }
            for i in range(6)
        ])
        thinned_reg = spatially_balance_and_thin_vouchers(df_reg, max_per_region=3, primary_duplicates_only=True)
        self.assertEqual(len(thinned_reg), 3)


class TestEPALevel3EcoregionAssignment(unittest.TestCase):
    """Test suite for official US EPA Level III Ecoregion polygon assignment & county-containment fallback."""

    def test_point_in_polygon_epa_level3_ecoregion_assignment(self):
        """Verify georeferenced points map strictly by polygon intersection across Atlantic, Gulf, TX/AR, and Interior ecoregions."""
        cases = [
            # (label, lat, lon, expected_ecoregion)
            ("Chapel Hill, NC (Piedmont)", 35.9132, -79.0558, "Piedmont"),
            ("Wilmington, NC (Middle Atlantic Coastal Plain)", 34.2257, -77.9447, "Middle_Atlantic_Coastal_Plain"),
            ("Dublin, GA (Southeastern Plains)", 32.5404, -82.9037, "Southeastern_Plains"),
            ("Gainesville, FL (Southern Coastal Plain)", 29.6516, -82.3248, "Southern_Coastal_Plain"),
            ("Nacogdoches, TX (South Central Plains)", 31.6035, -94.6555, "South_Central_Plains"),
            ("Camden, AR (South Central Plains)", 33.5846, -92.8343, "South_Central_Plains"),
            ("College Station, TX (East Central Texas Plains)", 30.6280, -96.3344, "East_Central_Texas_Plains"),
            ("Greenville, MS (Mississippi Alluvial Plain)", 33.4101, -91.0618, "Mississippi_Alluvial_Plain"),
            ("Asheville, NC (Blue Ridge)", 35.5951, -82.5515, "Blue_Ridge"),
            ("Knoxville, TN (Ridge and Valley)", 35.9606, -83.9207, "Ridge_and_Valley"),
            ("Sewanee, TN (Southwestern Appalachians)", 35.2031, -85.9211, "Southwestern_Appalachians"),
            ("Nashville, TN (Interior Plateau)", 36.1627, -86.7816, "Interior_Plateau"),
            ("Harrison, AR (Ozark Highlands)", 36.2298, -93.1077, "Ozark_Highlands"),
            ("Hot Springs, AR (Ouachita Mountains)", 34.5037, -93.0552, "Ouachita_Mountains"),
        ]
        for desc, lat, lon, expected in cases:
            with self.subTest(desc=desc):
                # Also pass misleading habitat/state text to prove text heuristics and state lumping are ignored
                got = infer_regional_group(
                    lat=lat,
                    lon=lon,
                    state_province="Florida",
                    habitat="sandhills granite flatrock",
                    locality="Blue Ridge mountains",
                )
                self.assertEqual(got, expected, f"Failed for {desc}: got {got!r}, expected {expected!r}")
                self.assertNotEqual(got, "Other_US")

        # Offshore / Null Island points outside all US EPA Level III polygons must return None (NA), never 'Other_US'
        self.assertIsNone(infer_regional_group(0.0, 0.0, state_province="Tennessee", county="Cheatham"))
        self.assertIsNone(infer_regional_group(35.16, -22.28, state_province="South Carolina", county="Greenville"))

    def test_county_containment_fallback_and_straddling_county_na(self):
        """Verify ungeoreferenced single-ecoregion counties resolve via centroid while straddling/missing counties return None (NA)."""
        # Single-ecoregion (>= 95% share) counties
        self.assertEqual(
            infer_regional_group(None, None, state_province="North Carolina", county="Orange County"),
            "Piedmont",
        )
        self.assertEqual(
            infer_regional_group(np.nan, np.nan, state_province="NC", county="New Hanover"),
            "Middle_Atlantic_Coastal_Plain",
        )
        self.assertEqual(
            infer_regional_group(None, None, state_province="TX", county="Nacogdoches Co."),
            "South_Central_Plains",
        )
        self.assertEqual(
            infer_regional_group(None, None, state_province="Arkansas", county="Baxter County"),
            "Ozark_Highlands",
        )
        self.assertEqual(
            infer_regional_group(None, None, state_province="AR", county="Garland"),
            "Ouachita_Mountains",
        )

        # Multi-ecoregion straddling counties (Fall Line & Blue Ridge Escarpment) must return None (NA)
        self.assertIsNone(infer_regional_group(None, None, state_province="North Carolina", county="Wake County"))
        self.assertIsNone(infer_regional_group(None, None, state_province="South Carolina", county="Richland"))
        self.assertIsNone(infer_regional_group(None, None, state_province="Georgia", county="Bibb County"))
        self.assertIsNone(infer_regional_group(None, None, state_province="North Carolina", county="Burke"))

        # Missing, ambiguous, or unmatched counties must return None (NA), never 'Other_US'
        self.assertIsNone(infer_regional_group(None, None, state_province="North Carolina", county=None))
        self.assertIsNone(infer_regional_group(None, None, state_province="Texas", county=""))
        self.assertIsNone(infer_regional_group(None, None, state_province="Tennessee", county="Sevier or Blount"))
        self.assertIsNone(infer_regional_group(None, None, state_province="Ontario", county="Bruce"))

    def test_deterministic_offline_fallback_and_curated_vouchers_integrity(self):
        """Verify deterministic offline polygon mode and zero 'Other_US' in curated_vouchers.csv."""
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_eco = Path(tmpdir) / "nonexistent_eco.geojson"
            missing_cnty = Path(tmpdir) / "nonexistent_cnty.geojson"
            self.assertEqual(
                infer_regional_group(35.91, -79.05, ecoregion_path=missing_eco, county_path=missing_cnty),
                "Piedmont",
            )
            self.assertEqual(
                infer_regional_group(31.60, -94.65, ecoregion_path=missing_eco, county_path=missing_cnty),
                "South_Central_Plains",
            )
            self.assertEqual(
                infer_regional_group(None, None, state_province="NC", county="Orange", ecoregion_path=missing_eco, county_path=missing_cnty),
                "Piedmont",
            )
            self.assertIsNone(
                infer_regional_group(None, None, state_province="NC", county="Wake", ecoregion_path=missing_eco, county_path=missing_cnty),
            )
            # Offline fallback must never write synthetic files to disk
            self.assertFalse(missing_eco.exists())
            self.assertFalse(missing_cnty.exists())

        from tests._fixtures._r_session import live_data_enabled
        prod_csv = Path(__file__).resolve().parents[2] / "data" / "tables" / "curated_vouchers.csv"
        if live_data_enabled() and prod_csv.exists():
            df = pd.read_csv(prod_csv, low_memory=False)
            vals = set(df["regional_group"].dropna().astype(str))
            self.assertNotIn("Other_US", vals)
            self.assertNotIn("Coastal_Plain_Sandhills", vals)
            self.assertNotIn("Piedmont_Granite_Flatrocks", vals)
            self.assertIn("Piedmont", vals)
            self.assertIn("Middle_Atlantic_Coastal_Plain", vals)
            self.assertIn("South_Central_Plains", vals)

    def test_habitat_stratified_thinning_preserves_azonal_outcrop_islands(self):
        """Verify patch-aware cKDTree thinning (5 km azonal vs 15 km matrix) and max_ungeoref_per_county=2 cap."""
        df_hab = pd.DataFrame([
            {"catalogNumber": "SAND_1", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold",
             "stateProvince": "SC", "county": "Lancaster", "recordedBy": "C1", "recordNumber": "1",
             "decimalLatitude": 34.6650, "decimalLongitude": -80.5200, "coordinateUncertainty": 50.0, "lithic_outcrop_index": 0.05},
            {"catalogNumber": "SAND_7KM", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver",
             "stateProvince": "SC", "county": "Lancaster", "recordedBy": "C2", "recordNumber": "2",
             "decimalLatitude": 34.7280, "decimalLongitude": -80.5200, "coordinateUncertainty": 80.0, "lithic_outcrop_index": 0.05},
            {"catalogNumber": "ROCK_1", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold",
             "stateProvince": "SC", "county": "Lancaster", "recordedBy": "C3", "recordNumber": "3",
             "decimalLatitude": 34.6690, "decimalLongitude": -80.5273, "coordinateUncertainty": 100.0, "lithic_outcrop_index": 0.82},
            {"catalogNumber": "ROCK_2", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver",
             "stateProvince": "SC", "county": "Lancaster", "recordedBy": "C4", "recordNumber": "4",
             "decimalLatitude": 34.6705, "decimalLongitude": -80.5280, "coordinateUncertainty": 200.0, "lithic_outcrop_index": 0.78},
            {"catalogNumber": "ROCK_7KM", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver",
             "stateProvince": "SC", "county": "Lancaster", "recordedBy": "C5", "recordNumber": "5",
             "decimalLatitude": 34.7320, "decimalLongitude": -80.5273, "coordinateUncertainty": 120.0, "lithic_outcrop_index": 0.85},
            *[{"catalogNumber": f"NOGEO_{k}", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold" if k == 0 else "Tier_3_Bronze",
               "stateProvince": "SC", "county": "Lancaster", "recordedBy": f"PreGPS_{k}", "recordNumber": str(k),
               "decimalLatitude": np.nan, "decimalLongitude": np.nan, "coordinateUncertainty": np.nan, "lithic_outcrop_index": np.nan} for k in range(5)],
        ])
        res = spatially_balance_and_thin_vouchers(df_hab, spatial_thin_km=15.0, azonal_thin_km=5.0, max_ungeoref_per_county=2, preserve_all_gold=False)
        kept = set(res["catalogNumber"].tolist())
        self.assertTrue({"SAND_1", "ROCK_1", "ROCK_7KM", "NOGEO_0"}.issubset(kept))
        self.assertTrue("SAND_7KM" not in kept and "ROCK_2" not in kept)
        self.assertEqual(len([c for c in kept if c.startswith("NOGEO_")]), 2)

    def test_ecoregion_transcontinental_gate_whitelist_and_lossless_weights(self):
        """Verify Boreal Shield retention vs Plains exclusion, SQLite resident whitelist, CLI removal, and active-anchor spatial weights."""
        self.assertEqual(resolve_synonym_genera(), {"Packera", "Senecio", "Cineraria"})
        self.assertEqual(normalize_packera_orthography("Packera millefolia"), "Packera millefolium")
        self.assertEqual(normalize_packera_orthography("Packera ×memmingeri"), "Packera memmingeri")
        self.assertEqual(evaluate_transcontinental_ecoregion_gate("Minnesota", lat=48.5, lon=-96.2, regional_group="Boreal_Shield"), (False, "boreal_ecoregion_extension"))
        self.assertEqual(evaluate_transcontinental_ecoregion_gate("South Dakota", lat=43.8, lon=-103.5, regional_group="Northwestern_Great_Plains"), (True, "excluded_plains_cordilleran"))

        df_coh = pd.DataFrame([
            {"catalogNumber": "NC_P", "scientificName": "Packera paupercula", "stateProvince": "North Carolina", "decimalLatitude": 36.1, "decimalLongitude": -81.2},
            {"catalogNumber": "MN_B", "scientificName": "Packera paupercula", "stateProvince": "Minnesota", "decimalLatitude": 48.5, "decimalLongitude": -96.2, "regional_group": "Northern_Lakes_and_Forests"},
            {"catalogNumber": "SD_P", "scientificName": "Packera paupercula", "stateProvince": "South Dakota", "decimalLatitude": 43.8, "decimalLongitude": -103.5, "regional_group": "Northwestern_Great_Plains"},
            {"catalogNumber": "TX_P", "scientificName": "Packera paupercula", "stateProvince": "Texas", "decimalLatitude": 30.4, "decimalLongitude": -98.0, "regional_group": "Edwards_Plateau"},
            {"catalogNumber": "BC_P", "scientificName": "Packera paupercula", "stateProvince": "British Columbia", "decimalLatitude": 50.2, "decimalLongitude": -120.5},
        ])
        keep_m, stats = ta.evaluate_eastern_na_cohort_filter(df_coh, lambda x: str(x).strip())
        self.assertEqual(set(df_coh.loc[keep_m, "catalogNumber"]), {"NC_P", "MN_B"})
        self.assertGreater(stats["biogeographic_boundary_status"].get("boreal_ecoregion_extension", 0), 0)

        with tempfile.TemporaryDirectory() as tmp_d:
            db_p = Path(tmp_d) / "test.sqlite"
            conn = open_cloned_test_db(db_p)
            try:
                with conn:
                    conn.execute("INSERT INTO taxon_backbone_profiles (species_standardized, tdwg_native_codes_json) VALUES (?, ?);", ("Packera eurycephala", '["NCA"]'))
                    conn.execute("INSERT INTO natureserve_subnational_ranges (species_standardized, country_code, subnation_code, is_native) VALUES (?, 'US', 'VA', 1);", ("Packera rosei",))
            finally:
                conn.close()
            wl = resolve_eastern_resident_whitelist(db_path=db_p)
            self.assertTrue({"Packera eurycephala", "Packera rosei", "Packera millefolium"}.issubset(wl))

        parser = importlib.import_module("plantmatics.harvest.intake.01_voucher_harvester").build_cli_parser()
        for removed_flag in ("--spatial-thin-km", "--max-per-state", "--max-per-region"):
            with self.assertRaises(SystemExit):
                parser.parse_args([removed_flag, "10"])

        recs = [
            {"key": 3001, "scientificName": "Packera dubia", "stateProvince": "North Carolina", "decimalLatitude": 35.90, "decimalLongitude": -79.05, "year": 2020, "month": 5, "day": 10, "recordedBy": "C1", "recordNumber": "1", "identifiedBy": "T.M. Barkley", "media": [{"identifier": "https://example.org/1.jpg", "type": "StillImage"}], "catalogNumber": "NCU_G1", "institutionCode": "NCU"},
            {"key": 3002, "scientificName": "Packera dubia", "stateProvince": "North Carolina", "decimalLatitude": 35.91, "decimalLongitude": -79.06, "year": 2020, "month": 5, "day": 10, "recordedBy": "C2", "recordNumber": "2", "identifiedBy": "T.M. Barkley", "media": [{"identifier": "https://example.org/2.jpg", "type": "StillImage"}], "catalogNumber": "NCU_G2", "institutionCode": "NCU"},
            {"key": 3003, "scientificName": "Packera dubia", "stateProvince": "Arkansas", "decimalLatitude": 35.50, "decimalLongitude": -93.80, "year": 2020, "month": 5, "day": 10, "recordedBy": "C3", "recordNumber": "3", "identifiedBy": "T.M. Barkley", "media": [{"identifier": "https://example.org/3.jpg", "type": "StillImage"}], "catalogNumber": "AR_G3", "institutionCode": "UARK"},
        ]
        with patch("plantmatics.harvest.intake.harvester.occ.search", side_effect=lambda **kw: {"results": [] if ("typeStatus" in kw or kw.get("country") == "CA") else recs, "count": 3}):
            df_h = VoucherHarvester(taxa=["Packera dubia"], max_records_per_taxon=10, expand_synonyms=False).harvest()
        self.assertTrue(len(df_h) == 3 and (df_h["spatial_balance_weight"] == 1.0).all())

        df_tb = pd.DataFrame([
            {"catalogNumber": "A1", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "decimalLatitude": 35.90, "decimalLongitude": -79.05, "is_centroid_or_inst_coord": False, "authority_weight": 2.0},
            {"catalogNumber": "A2", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "decimalLatitude": 35.91, "decimalLongitude": -79.06, "is_centroid_or_inst_coord": False, "authority_weight": 2.0},
            {"catalogNumber": "A3", "species_standardized": "Packera dubia", "determiner_tier": "Tier_2_Silver", "decimalLatitude": 35.50, "decimalLongitude": -93.80, "is_centroid_or_inst_coord": False, "authority_weight": 0.75},
            {"catalogNumber": "CENT", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "decimalLatitude": 35.50, "decimalLongitude": -93.80, "is_centroid_or_inst_coord": True, "authority_weight": 2.0},
            {"catalogNumber": "BRZ", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze", "decimalLatitude": 35.50, "decimalLongitude": -93.80, "is_centroid_or_inst_coord": False, "authority_weight": 0.0},
        ])
        py_w = spatially_balance_and_thin_vouchers(df_tb, primary_duplicates_only=False).set_index("catalogNumber")
        self.assertEqual((float(py_w.loc["CENT", "spatial_balance_weight"]), float(py_w.loc["BRZ", "spatial_balance_weight"])), (1.0, 1.0))
        self.assertGreater(float(py_w.loc["A3", "spatial_balance_weight"]), float(py_w.loc["A1", "spatial_balance_weight"]))

    def test_chesapeake_canadian_cec_and_coordinate_cleaner_cultivated_filter(self):
        """Verify Chesapeake VA county consolidation, Eastern Canadian CEC fallback, CoordinateCleaner, and cultivated exclusion."""
        self.assertEqual(_normalize_us_county_name("Chesapeake", "virginia"), "chesapeake")
        self.assertEqual(_normalize_us_county_name("South Norfolk", "virginia"), "chesapeake")
        with tempfile.TemporaryDirectory() as tmp_eco_d:
            conus_geojson = Path(tmp_eco_d) / "us_eco_l3.geojson"
            conus_geojson.write_text(json.dumps({
                "type": "FeatureCollection",
                "features": [{
                    "type": "Feature",
                    "properties": {"US_L3CODE": "45", "US_L3NAME": "Piedmont", "ecoregion_label": "Piedmont"},
                    "geometry": {"type": "Polygon", "coordinates": [[[-80.0, 35.0], [-78.5, 35.0], [-78.5, 36.5], [-80.0, 36.5], [-80.0, 35.0]]]},
                }],
            }), encoding="utf-8")
            with patch("plantmatics.harvest.spatial.epa_ecoregions.DEFAULT_EPA_L3_GEOJSON", conus_geojson), \
                 patch("plantmatics.harvest.spatial.epa_ecoregions._ensure_epa_level3_cache_files", return_value=False):
                self.assertEqual(infer_regional_group(lat=45.42, lon=-75.69, state_province="Ontario"), "Eastern_Great_Lakes_Lowlands")
                self.assertEqual(infer_regional_group(lat=42.98, lon=-81.25, state_province="Ontario"), "Lake_Erie_Lowland")
                self.assertEqual(infer_regional_group(lat=35.91, lon=-79.05, state_province="North Carolina"), "Piedmont")

        hygiene_recs = [
            {"key": 66001, "scientificName": "Packera anonyma", "stateProvince": "North Carolina", "decimalLatitude": 35.9, "decimalLongitude": -79.05, "year": 2015, "recordedBy": "R. Collector", "recordNumber": "101", "media": [{"identifier": "https://example.com/valid.jpg", "type": "StillImage"}], "catalogNumber": "NCU_VALID_1", "institutionCode": "NCU"},
            {"key": 66002, "scientificName": "Packera anonyma", "stateProvince": "North Carolina", "decimalLatitude": 0.0, "decimalLongitude": 0.0, "year": 2015, "media": [{"identifier": "https://example.com/zero.jpg", "type": "StillImage"}], "catalogNumber": "BAD_ZERO_2", "institutionCode": "NCU"},
            {"key": 66003, "scientificName": "Packera anonyma", "stateProvince": "North Carolina", "decimalLatitude": 35.9, "decimalLongitude": 79.05, "year": 2015, "media": [{"identifier": "https://example.com/poslon.jpg", "type": "StillImage"}], "catalogNumber": "BAD_POSLON_3", "institutionCode": "NCU"},
            {"key": 66004, "scientificName": "Packera anonyma", "stateProvince": "North Carolina", "decimalLatitude": 39.5, "decimalLongitude": -111.5, "year": 2015, "media": [{"identifier": "https://example.com/utah.jpg", "type": "StillImage"}], "catalogNumber": "BAD_STATEMISMATCH_4", "institutionCode": "NCU"},
            {"key": 66005, "scientificName": "Packera anonyma", "stateProvince": "North Carolina", "decimalLatitude": 35.9, "decimalLongitude": -79.03, "locality": "Cultivated in Sarah P. Duke Gardens ornamental bed", "year": 2018, "media": [{"identifier": "https://example.com/cult.jpg", "type": "StillImage"}], "catalogNumber": "BAD_CULT_5", "institutionCode": "DUKE"},
            {"key": 66006, "scientificName": "Packera anonyma", "stateProvince": "", "decimalLatitude": 0.0, "decimalLongitude": 0.0, "year": 2015, "media": [{"identifier": "https://example.com/zeronostate.jpg", "type": "StillImage"}], "catalogNumber": "BAD_ZERO_NOSTATE_6", "institutionCode": "NCU"},
        ]
        with patch("plantmatics.harvest.intake.harvester.occ.search", side_effect=lambda **kw: {"results": [] if ("typeStatus" in kw or kw.get("country") == "CA") else hygiene_recs, "count": len(hygiene_recs)}):
            df_h = VoucherHarvester(taxa=["Packera anonyma"], expand_synonyms=False).harvest().set_index("catalogNumber")
        self.assertNotIn("BAD_CULT_5", df_h.index)
        self.assertNotIn("BAD_ZERO_NOSTATE_6", df_h.index)
        self.assertEqual(df_h.loc["NCU_VALID_1", "georef_qc_status"], "valid")
        for bad_cat, exp_qc in [("BAD_ZERO_2", "zero_coord_nullified"), ("BAD_POSLON_3", "hemisphere_sign_mismatch_nullified"), ("BAD_STATEMISMATCH_4", "state_polygon_mismatch_nullified")]:
            self.assertTrue(pd.isna(df_h.loc[bad_cat, "decimalLatitude"]) and pd.isna(df_h.loc[bad_cat, "decimalLongitude"]))
            self.assertEqual(df_h.loc[bad_cat, "georef_qc_status"], exp_qc)

    def test_centroid_institution_quarantine_and_thinning_1_vs_4_parity(self):
        """Verify Step 01 centroid/institution quarantine SQLite round-trip and 1-vs-4 spatial thinning parity."""
        import os
        import numpy as np
        from plantmatics.harvest.spatial.coord_hygiene_utils import evaluate_coordinate_centroid_quarantine
        from plantmatics.core.db.store.db import upsert_vouchers_records
        from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

        sg = {"counties": {"north carolina|orange": {"centroid_lat": 36.0610, "centroid_lon": -79.1205}}}
        for lat, lon, kw, exp in (
            (35.9108, -79.0505, {"locality": "Chapel Hill, Orange Co."}, (True, "herbarium_institution_rooftop")),
            (36.0610, -79.1205, {"uncertainty_m": None, "locality": "Orange County", "county": "Orange", "state_prov": "North Carolina", "us_spatial_graph": sg}, (True, "county_centroid_suspect")),
            (35.8500, -79.0500, {"locality": "", "uncertainty_m": None, "issues": set()}, (False, "")),
            (35.9108, -79.0505, {"locality": "diabase flatrock outcrop along Morgan Creek, 0.4 mi S of Hwy 54"}, (True, "herbarium_institution_rooftop")),
            (35.9108, -79.0505, {"locality": "Chapel Hill, Orange Co.", "is_type_specimen": True}, (True, "herbarium_institution_rooftop")),
        ):
            self.assertEqual(evaluate_coordinate_centroid_quarantine(lat, lon, **kw), exp)

        with tempfile.TemporaryDirectory() as tmpdir:
            conn = open_cloned_test_db(Path(tmpdir) / "quarantine_test.sqlite")
            try:
                recs = [
                    {"catalogNumber": "NCU_ROOFTOP_1", "species_standardized": "Packera dubia", "raw_scientificName": "Packera dubia", "decimalLatitude": 35.9108, "decimalLongitude": -79.0505, "locality": "Chapel Hill, Orange Co.", "georef_qc_status": "valid", "is_centroid_or_inst_coord": 1, "coord_quarantine_reason": "herbarium_institution_rooftop", "is_type_specimen": 0},
                    {"catalogNumber": "NCU_CENTROID_1", "species_standardized": "Packera dubia", "raw_scientificName": "Packera dubia", "decimalLatitude": 36.0610, "decimalLongitude": -79.1205, "locality": "Orange County", "county": "Orange", "stateProvince": "North Carolina", "georef_qc_status": "valid", "is_centroid_or_inst_coord": 1, "coord_quarantine_reason": "county_centroid_suspect", "is_type_specimen": 0},
                    {"catalogNumber": "NCU_VALID_1", "species_standardized": "Packera dubia", "raw_scientificName": "Packera dubia", "decimalLatitude": 35.9000, "decimalLongitude": -79.0500, "locality": "", "georef_qc_status": "valid", "is_centroid_or_inst_coord": 0, "coord_quarantine_reason": "", "is_type_specimen": 0},
                ]
                upsert_vouchers_records(conn, recs)
                with conn:
                    conn.execute("INSERT OR REPLACE INTO pipeline_runs (run_id, run_dir, start_timestamp) VALUES ('test_run_q', ?, '2026-11-15T00:00:00Z');", (tmpdir,))
                    for rec in recs:
                        conn.execute("INSERT OR REPLACE INTO plant_individuals (catalogNumber, plant_individual_id) VALUES (?, 1);", (rec["catalogNumber"],))
                        conn.execute("INSERT OR REPLACE INTO run_active_cohort (run_id, catalogNumber, plant_individual_id, species_standardized, determiner_tier, is_type_specimen, authority_weight) VALUES ('test_run_q', ?, 1, 'Packera dubia', 'Tier_1_Gold', 0, 2.0);", (rec["catalogNumber"],))
                for tbl in ("vouchers", "v_integrative_triage_master"):
                    by_id = {r[0]: r for r in conn.execute(f"SELECT catalogNumber, decimalLatitude, decimalLongitude, georef_qc_status, is_centroid_or_inst_coord, coord_quarantine_reason FROM {tbl} WHERE catalogNumber IN ('NCU_ROOFTOP_1','NCU_CENTROID_1','NCU_VALID_1');").fetchall()}
                    for cid, ef, er in (("NCU_ROOFTOP_1", 1, "herbarium_institution_rooftop"), ("NCU_CENTROID_1", 1, "county_centroid_suspect"), ("NCU_VALID_1", 0, "")):
                        _, la, lo, qc, qf, qr = by_id[cid]
                        self.assertTrue(la is not None and lo is not None and qc == "valid" and int(qf) == ef and (qr or "") == er)
            finally:
                conn.close()

        rng = np.random.default_rng(7)
        df_p = pd.DataFrame({
            "catalogNumber": [f"CAT_{i:03d}" for i in range(60)],
            "species_standardized": ["Packera aurea"] * 30 + ["Packera dubia"] * 30,
            "decimalLatitude": np.concatenate([rng.uniform(34.5, 36.5, 30), rng.uniform(33.5, 35.5, 30)]),
            "decimalLongitude": np.concatenate([rng.uniform(-82.5, -79.5, 30), rng.uniform(-81.0, -78.0, 30)]),
            "determiner_tier": ["Tier_3_Bronze"] * 60, "stateProvince": ["NC"] * 60,
        })
        with patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1"}):
            t1 = spatially_balance_and_thin_vouchers(df_p.copy(), spatial_thin_km=5.0, preserve_all_gold=False)
        with patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4"}):
            t4 = spatially_balance_and_thin_vouchers(df_p.copy(), spatial_thin_km=5.0, preserve_all_gold=False)
        pd.testing.assert_frame_equal(t1.reset_index(drop=True), t4.reset_index(drop=True))
        self.assertIn("spatial_balance_weight", t1.columns)


if __name__ == "__main__":
    unittest.main()
