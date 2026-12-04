#!/usr/bin/env python3
"""Unit tests for Step 01 nomenclatural adjustment isolation, institutional batch demotion, and monographer loan protection."""

import unittest

import pandas as pd


class TestPhase1MonographerLoanAndBatchHygiene(unittest.TestCase):
    """Tests for nomenclatural adjustment isolation, institutional batch demotion, and monographer loan protection."""

    def test_nomenclatural_adjustment_isolation_and_institutional_batch_demotion(self):
        """
        Verify that:
          1. `identifiedBy = 'Nomenclatural Adjustment'` is not promoted to `Tier_1_Gold`
             even when `recordedBy` contains a specialist surname.
          2. Undated institutional batch determinations (`>= 25` sheets across `>= 10`
             collectors at one herbarium) are demoted to `Tier_2_Silver` for historical
             collectors while personal collections (`recordedBy == identifiedBy`) remain
             `Tier_1_Gold`.
        """
        from scripts.core.taxonomy_authority import apply_corpus_authority_tiers, parse_determiner_tier

        tier_adj, _, _ = parse_determiner_tier(
            type_status_raw="None",
            identified_by_raw="Nomenclatural Adjustment",
            recorded_by_raw="D. K. Trock",
            history_raw="",
            institution_code_raw="NCU",
            locality_raw="Orange County, Chapel Hill, rich mesic slope",
            habitat_raw="Deciduous forest",
            dynamic_specialists={"trock", "weakley"},
            dynamic_herbaria={"NCU"},
        )
        self.assertNotEqual(tier_adj, "Tier_1_Gold")

        batch_rows = [
            {
                "catalogNumber": "NCU_NOM_ADJ_01",
                "institutionCode": "NCU",
                "scientificName": "Packera dubia (Spreng.) Trock & Mabb.",
                "species_raw": "Packera dubia",
                "type_status": "None",
                "identifiedBy": "Nomenclatural Adjustment",
                "recordedBy": "A. S. Weakley",
                "dateIdentified": "",
                "locality": "Orange County, Chapel Hill, rich mesic slope",
                "habitat": "Deciduous forest",
            }
        ]
        for idx in range(26):
            batch_rows.append(
                {
                    "catalogNumber": f"NCU_BATCH_HIST_{idx:02d}",
                    "institutionCode": "NCU",
                    "scientificName": "Packera dubia (Spreng.) Trock & Mabb.",
                    "species_raw": "Packera dubia",
                    "type_status": "None",
                    "identifiedBy": "D. K. Trock",
                    "recordedBy": f"J. HistoricalCollector{idx:02d}",
                    "dateIdentified": "",
                    "locality": "Orange County, North Carolina, alluvial woodland",
                    "habitat": "Bottomland forest",
                }
            )
        batch_rows.append(
            {
                "catalogNumber": "NCU_BATCH_PERSONAL_01",
                "institutionCode": "NCU",
                "scientificName": "Packera dubia (Spreng.) Trock & Mabb.",
                "species_raw": "Packera dubia",
                "type_status": "None",
                "identifiedBy": "D. K. Trock",
                "recordedBy": "D. K. Trock",
                "dateIdentified": "",
                "locality": "Orange County, North Carolina, alluvial woodland",
                "habitat": "Bottomland forest",
            }
        )

        df_scored = apply_corpus_authority_tiers(pd.DataFrame(batch_rows))
        tier_by_cat = dict(zip(df_scored["catalogNumber"], df_scored["determiner_tier"]))

        self.assertNotEqual(tier_by_cat["NCU_NOM_ADJ_01"], "Tier_1_Gold")
        for idx in range(26):
            self.assertEqual(tier_by_cat[f"NCU_BATCH_HIST_{idx:02d}"], "Tier_2_Silver")
        self.assertEqual(tier_by_cat["NCU_BATCH_PERSONAL_01"], "Tier_1_Gold")

    def test_north_american_packera_specialists_and_monographer_loan_protection(self):
        """
        Verify that:
          1. Newly added North American Packera specialists are classified as Tier_1_Gold.
          2. apply_corpus_authority_tiers() preserves Tier_1_Gold for a specialist
             annotating >= 30 sheets across multiple species or herbaria even when
             dateIdentified is missing, while demoting an undated single-herbarium,
             single-species batch transfer (>= 25 sheets, >= 10 collectors, >= 85%
             in 1 species at 1 institution where recordedBy != identifiedBy) to Tier_2_Silver.
        """
        import inspect
        import scripts.core.taxonomy_authority as tax_auth
        from scripts.core.taxonomy_authority import apply_corpus_authority_tiers, parse_determiner_tier

        classify_fn = getattr(tax_auth, "classify_determiner_tier", None)

        def _eval_tier(det_str: str) -> str:
            if callable(classify_fn):
                sig = inspect.signature(classify_fn)
                if "identified_by_raw" in sig.parameters:
                    res = classify_fn(
                        type_status_raw="None",
                        identified_by_raw=det_str,
                        recorded_by_raw="J. Collector",
                        history_raw="",
                        institution_code_raw="NCU",
                        locality_raw="Orange County, Chapel Hill, rich mesic slope",
                        habitat_raw="Deciduous forest",
                    )
                else:
                    res = classify_fn(det_str)
                return res[0] if isinstance(res, tuple) else str(res)
            tier_out, _, _ = parse_determiner_tier(
                type_status_raw="None",
                identified_by_raw=det_str,
                recorded_by_raw="J. Collector",
                history_raw="",
                institution_code_raw="NCU",
                locality_raw="Orange County, Chapel Hill, rich mesic slope",
                habitat_raw="Deciduous forest",
            )
            return tier_out

        specialists = [
            "A.M. Mahoney",
            "R.R. Kowal",
            "D.K. Trock",
            "T.M. Barkley 2002",
            "L.J. Uttal",
            "J.F. Bain",
            "J.L. Golden",
            "C.C. Freeman",
            "G.L. Nesom",
            "E.R. Moore",
            "A.S. Weakley",
            "D.E. Boufford",
        ]
        for spec_name in specialists:
            with self.subTest(specialist=spec_name):
                self.assertEqual(_eval_tier(spec_name), "Tier_1_Gold")
        self.assertEqual(_eval_tier("E.L. Greene"), "Tier_2_Silver")

        rows = []
        loan_species = [
            "Packera paupercula",
            "Packera plattensis",
            "Packera aurea",
            "Packera obovata",
        ]
        loan_herbaria = ["NCU", "WIS", "MO", "NY"]
        for idx in range(32):
            sp = loan_species[idx % len(loan_species)]
            inst = loan_herbaria[idx % len(loan_herbaria)]
            rows.append(
                {
                    "catalogNumber": f"LOAN_MAHONEY_{idx:02d}",
                    "institutionCode": inst,
                    "scientificName": sp,
                    "species_raw": sp,
                    "type_status": "None",
                    "identifiedBy": "A.M. Mahoney",
                    "recordedBy": f"M. LoanCollector{idx:02d}",
                    "dateIdentified": "",
                    "locality": "Calcareous bluff along river valley",
                    "habitat": "Limestone glade",
                }
            )

        for idx in range(28):
            rows.append(
                {
                    "catalogNumber": f"SINGLE_BATCH_{idx:02d}",
                    "institutionCode": "TENN",
                    "scientificName": "Packera anonyma (Wood) W.A. Weber & A. Love",
                    "species_raw": "Packera anonyma",
                    "type_status": "None",
                    "identifiedBy": "T.M. Barkley",
                    "recordedBy": f"H. BatchCollector{idx:02d}",
                    "dateIdentified": "",
                    "locality": "Knox County, Tennessee, roadside clay bank",
                    "habitat": "Disturbed meadow",
                }
            )

        df_out = apply_corpus_authority_tiers(pd.DataFrame(rows))
        tier_map = dict(zip(df_out["catalogNumber"], df_out["determiner_tier"]))

        for idx in range(32):
            self.assertEqual(tier_map[f"LOAN_MAHONEY_{idx:02d}"], "Tier_1_Gold")
        for idx in range(28):
            self.assertEqual(tier_map[f"SINGLE_BATCH_{idx:02d}"], "Tier_2_Silver")

    def test_per_institution_batch_demotion_basionym_caps_millefolium_and_coord_quarantine(self):
        """Verify per-institution batch demotion across >=2 herbaria, basionym-year segregate caps, millefolium unification, and coord quarantine."""
        import sqlite3, tempfile
        from pathlib import Path
        import scripts.core.harvester as ch
        from scripts.core.coord_hygiene_utils import evaluate_coordinate_centroid_quarantine
        from scripts.core.step01_concept_authority_utils import _load_post1980_segregate_specs, apply_post1980_segregate_recency_caps
        from scripts.core.taxonomy_authority import apply_corpus_authority_tiers

        rows = [
            {"catalogNumber": f"TENN_UND_{i:02d}", "institutionCode": "TENN", "scientificName": "Packera anonyma", "species_raw": "Packera anonyma", "type_status": "None", "identifiedBy": "T.M. Barkley", "recordedBy": f"Coll {i}", "dateIdentified": "", "locality": "Rocky slope", "habitat": "Woods"}
            for i in range(26)
        ] + [
            {"catalogNumber": "TENN_DATED", "institutionCode": "TENN", "scientificName": "Packera anonyma", "species_raw": "Packera anonyma", "type_status": "None", "identifiedBy": "T.M. Barkley", "recordedBy": "Coll 99", "dateIdentified": "2002-05-01", "locality": "Rocky slope", "habitat": "Woods"},
            {"catalogNumber": "MO_SINGLE", "institutionCode": "MO", "scientificName": "Packera anonyma", "species_raw": "Packera anonyma", "type_status": "None", "identifiedBy": "T.M. Barkley", "recordedBy": "Coll 98", "dateIdentified": "", "locality": "Rocky slope", "habitat": "Woods"},
        ]
        scored_b = apply_corpus_authority_tiers(pd.DataFrame(rows))
        tm = dict(zip(scored_b["catalogNumber"], scored_b["determiner_tier"]))
        self.assertEqual((tm["TENN_UND_00"], tm["TENN_DATED"], tm["MO_SINGLE"]), ("Tier_2_Silver", "Tier_1_Gold", "Tier_1_Gold"))

        with tempfile.TemporaryDirectory() as td:
            db_p = Path(td) / "seg.sqlite"
            with sqlite3.connect(str(db_p)) as c:
                c.execute("CREATE TABLE taxon_backbone_profiles (species_standardized TEXT, publication_year INT, basionym_name TEXT, accepted_authorship TEXT, homotypic_synonyms_json TEXT, publication_citation TEXT);")
                c.execute("INSERT INTO taxon_backbone_profiles VALUES ('Packera dubia', 1999, 'Cineraria dubia', '(Spreng.) Trock & Mabb.', '[\"Cineraria dubia Spreng.\"]', '');")
                c.execute("INSERT INTO taxon_backbone_profiles VALUES ('Packera serpenticola', 2014, '', 'Boufford, Kartesz, S.H.Shi & R.Zhou', '[]', 'Phytoneuron 2014');")
            segs = _load_post1980_segregate_specs(db_p)
            self.assertNotIn("Packera dubia", segs)
            self.assertIn("clay", segs["Packera serpenticola"][2])
            df_s = pd.DataFrame([
                {"catalogNumber": "MODERN_NO_IDYR", "species_standardized": "Packera anonyma", "species_raw": "Packera anonyma", "determiner_tier": "Tier_1_Gold", "stateProvince": "NC", "county": "Clay", "year": 2019},
                {"catalogNumber": "OLD_BUF_50KM", "species_standardized": "Packera anonyma", "species_raw": "Senecio anonymus", "determiner_tier": "Tier_1_Gold", "stateProvince": "NC", "county": "Macon", "decimalLatitude": 35.12, "decimalLongitude": -83.55, "year": 1985},
            ])
            cs = apply_post1980_segregate_recency_caps(df_s, db_path=db_p).set_index("catalogNumber")
            self.assertEqual((cs.loc["MODERN_NO_IDYR", "determiner_tier"], cs.loc["OLD_BUF_50KM", "determiner_tier"]), ("Tier_1_Gold", "Tier_2_Silver"))

        ch._DYNAMIC_SYNONYM_TO_CANONICAL["packera millefolia"] = "Packera millefolia"
        try:
            self.assertEqual(ch.standardize_packera_taxon("Packera millefolia"), "Packera millefolium")
            self.assertEqual(ch.standardize_packera_taxon("Packera millefolium"), "Packera millefolium")
        finally:
            ch._DYNAMIC_SYNONYM_TO_CANONICAL["packera millefolia"] = "Packera millefolium"
        sg = {"counties": {"north carolina|orange": {"centroid_lat": 36.0610, "centroid_lon": -79.1205}}}
        self.assertEqual(evaluate_coordinate_centroid_quarantine(35.9108, -79.0505, locality="Morgan Creek bluff", is_type_specimen=True), (True, "herbarium_institution_rooftop"))
        self.assertEqual(evaluate_coordinate_centroid_quarantine(36.0610, -79.1205, locality="Rocky ridge along Eno River", county="Orange", state_prov="NC", is_type_specimen=True, us_spatial_graph=sg), (True, "county_centroid_suspect"))
        self.assertEqual(evaluate_coordinate_centroid_quarantine(35.5000, -80.0000, locality="Granite outcrop ridge", issues={"COORDINATE_ROUNDED"}), (False, ""))


if __name__ == "__main__":
    unittest.main()
