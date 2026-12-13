#!/usr/bin/env python3
"""Unit and FastAPI integration tests for GUI ICN Type Specimen Designation."""

from __future__ import annotations

import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
import zipfile

from fastapi.testclient import TestClient
import numpy as np
import pandas as pd
from PIL import Image

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import upsert_vouchers_records
from plantmatics.gui_backend.annotation_slip_renderer import render_archival_annotation_slips
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.curation_exporters import export_herbarium_dwc_writeback
from plantmatics.gui_backend.study_hydration import load_study_vouchers
from plantmatics.pipeline.campaigns.step07_followup_corpus_utils import collect_delimited_taxa_concepts
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _seed_type_designation_workspace(root: Path) -> dict:
    """Create an isolated study DB + Stage 9 followup directory with realistic vouchers."""
    study_dir = root / "studies" / "packera_type_test"
    study_dir.mkdir(parents=True, exist_ok=True)
    db_p = study_dir / "plantmatics.sqlite"
    (study_dir / "study.json").write_text(
        json.dumps({
            "study_id": "packera_type_test", "name": "Packera Type Test", "target_genus": "Packera",
            "db_path": str(db_p), "determiner_name": "J. Brandon Fuller",
            "determiner_orcid": "0000-0002-1234-5678", "herbarium_header": "NCU HERBARIUM | ANNOTATION SLIP",
        }),
        encoding="utf-8",
    )

    conn = open_cloned_test_db(db_p)
    try:
        upsert_vouchers_records(conn, [
            {
                "catalogNumber": "NCU00445611", "institutionCode": "NCU", "species_standardized": "Packera sp. nov.",
                "species_raw": "Packera sp. nov.", "scientificName": "Packera sp. nov.",
                "recordedBy": "J. Brandon Fuller", "recordNumber": "2041", "eventDate": "2024-05-12",
                "countryCode": "US", "stateProvince": "North Carolina", "county": "Rowan",
                "locality": "Secret Granitic Flatrock Ledge, 0.3 mi S of Quarry",
                "decimalLatitude": 35.61234, "decimalLongitude": -80.41234,
                "determiner_tier": "Putative_Novel_Query", "is_centroid_or_inst_coord": 0, "qc_status": "PASS",
                "exsiccatae_key": "FULLER_2041",
            },
            {
                "catalogNumber": "DUKE00991122", "institutionCode": "DUKE", "species_standardized": "Packera sp. nov.",
                "species_raw": "Packera sp. nov.", "scientificName": "Packera sp. nov.",
                "recordedBy": "J. Brandon Fuller", "recordNumber": "2041", "eventDate": "2024-05-12",
                "countryCode": "US", "stateProvince": "North Carolina", "county": "Rowan",
                "locality": "Secret Granitic Flatrock Ledge, 0.3 mi S of Quarry",
                "decimalLatitude": 35.61234, "decimalLongitude": -80.41234,
                "determiner_tier": "Putative_Novel_Query", "is_centroid_or_inst_coord": 0, "qc_status": "PASS",
                "exsiccatae_key": "FULLER_2041",
            },
            {
                "catalogNumber": "NCU00445855", "institutionCode": "NCU", "species_standardized": "Packera sp. nov.",
                "species_raw": "Packera sp. nov.", "scientificName": "Packera sp. nov.",
                "recordedBy": "A. Weakley", "recordNumber": "9812", "eventDate": "2023-05-04",
                "countryCode": "US", "stateProvince": "North Carolina", "county": "Stanly",
                "locality": "Rocky outcrop bench", "decimalLatitude": 35.4201, "decimalLongitude": -80.2104,
                "determiner_tier": "Putative_Novel_Query", "is_centroid_or_inst_coord": 0, "qc_status": "PASS",
            },
            {
                "catalogNumber": "MULTI_RAMET_01", "institutionCode": "NCU", "species_standardized": "Packera sp. nov.",
                "species_raw": "Packera sp. nov.", "scientificName": "Packera sp. nov.",
                "recordedBy": "B. Collector", "recordNumber": "55", "eventDate": "2022-05-01",
                "stateProvince": "North Carolina", "county": "Rowan", "decimalLatitude": 35.6, "decimalLongitude": -80.4,
                "determiner_tier": "Tier_2_Silver", "qc_status": "PASS",
            },
            {
                "catalogNumber": "NO_INST_01", "institutionCode": "", "species_standardized": "Packera sp. nov.",
                "species_raw": "Packera sp. nov.", "scientificName": "Packera sp. nov.",
                "recordedBy": "C. Collector", "recordNumber": "88", "eventDate": "2021-05-01",
                "stateProvince": "North Carolina", "county": "Rowan", "decimalLatitude": 35.61, "decimalLongitude": -80.41,
                "determiner_tier": "Tier_2_Silver", "qc_status": "PASS",
            },
            {
                "catalogNumber": "HIST_VAR_01", "institutionCode": "GH", "species_standardized": "Packera paupercula",
                "species_raw": "Packera paupercula", "scientificName": "Packera paupercula",
                "recordedBy": "M.L. Fernald", "recordNumber": "4102", "eventDate": "1936-06-11",
                "countryCode": "US", "stateProvince": "Virginia", "county": "Wythe",
                "locality": "Dolomite glade", "decimalLatitude": 36.94, "decimalLongitude": -81.08,
                "determiner_tier": "Tier_1_Gold", "qc_status": "PASS", "exsiccatae_key": "FERNALD_4102",
            },
            {
                "catalogNumber": "HIST_VAR_ISO_02", "institutionCode": "US", "species_standardized": "Packera paupercula",
                "species_raw": "Packera paupercula", "scientificName": "Packera paupercula",
                "recordedBy": "M.L. Fernald", "recordNumber": "4102", "eventDate": "1936-06-11",
                "countryCode": "US", "stateProvince": "Virginia", "county": "Wythe",
                "locality": "Dolomite glade", "decimalLatitude": 36.94, "decimalLongitude": -81.08,
                "determiner_tier": "Tier_1_Gold", "qc_status": "PASS", "exsiccatae_key": "FERNALD_4102",
            },
            {
                "catalogNumber": "LOCAL_SCAN_99", "institutionCode": "UNCW", "species_standardized": "Packera aurea",
                "species_raw": "Packera aurea", "scientificName": "Packera aurea",
                "recordedBy": "S. Local", "recordNumber": "12", "eventDate": "2025-04-20",
                "stateProvince": "North Carolina", "county": "New Hanover", "decimalLatitude": 34.22, "decimalLongitude": -77.91,
                "determiner_tier": "Tier_2_Silver", "qc_status": "PASS",
            },
            {
                "catalogNumber": "INAT_OBS_777", "institutionCode": "iNaturalist", "species_standardized": "Packera sp. nov.",
                "species_raw": "Packera sp. nov.", "scientificName": "Packera sp. nov.",
                "basisOfRecord": "HumanObservation", "data_source": "iNaturalist",
                "recordedBy": "Citizen", "recordNumber": "1", "eventDate": "2025-04-20",
                "stateProvince": "North Carolina", "county": "Rowan", "decimalLatitude": 35.6, "decimalLongitude": -80.4,
                "qc_status": "PASS",
            },
        ])
        conn.commit()
    finally:
        conn.close()

    fup_dir = study_dir / "runs" / "run_01" / "09_followup_annotation_and_ranges"
    (fup_dir / "_inputs").mkdir(parents=True, exist_ok=True)
    (fup_dir / "followup_recruitment_manifest.json").write_text(json.dumps({"n_concepts": 2}) + "\n", encoding="utf-8")
    pd.DataFrame([
        {
            "concept_id": "nov_flatrock_01", "source_stage": "Phase_C2_Novel", "target_taxon_label": "nov_flatrock_01",
            "formal_or_provisional_name": "Packera sp. nov. [ined.: nov_flatrock_01]", "parent_species": "Packera paupercula",
            "taxonomic_verdict": "Recommended_New_Species", "is_published_name": False,
            "nomenclatural_action_needed": "New_Taxon_Description_Required",
            "anchor_catalog_numbers": "NCU00445611;NCU00445855;MULTI_RAMET_01;NO_INST_01", "type_catalog_numbers": "",
        },
        {
            "concept_id": "packera_paupercula__var_glade", "source_stage": "Stage_6B_Historical",
            "target_taxon_label": "Packera paupercula var. glade", "formal_or_provisional_name": "Packera paupercula var. glade",
            "parent_species": "Packera paupercula", "taxonomic_verdict": "Resurrect_as_Valid_Variety",
            "is_published_name": True, "nomenclatural_action_needed": "Existing_Packera_Comb_Available",
            "anchor_catalog_numbers": "HIST_VAR_01;HIST_VAR_ISO_02", "type_catalog_numbers": "",
        },
    ]).to_csv(fup_dir / "_inputs" / "delimited_concepts_registry.csv", index=False)

    pd.DataFrame([
        {
            "catalogNumber": "NCU00445611", "plant_individual_id": 0, "institutionCode": "NCU", "species_standardized": "Packera sp. nov.",
            "recordedBy": "J. Brandon Fuller", "recordNumber": "2041", "eventDate": "2024-05-12", "exsiccatae_key": "FULLER_2041",
            "stateProvince": "North Carolina", "county": "Rowan", "decimalLatitude": 35.61234, "decimalLongitude": -80.41234,
            "is_verified_anthesis": True, "is_calibrated_mm": True, "PC1": 5.2, "geno_linkage_tier": "G1_Direct_Voucher",
            "is_centroid_or_inst_coord": False,
        },
        {
            "catalogNumber": "NCU00445855", "plant_individual_id": 0, "institutionCode": "NCU", "species_standardized": "Packera sp. nov.",
            "recordedBy": "A. Weakley", "recordNumber": "9812", "eventDate": "2023-05-04",
            "stateProvince": "North Carolina", "county": "Stanly", "decimalLatitude": 35.4201, "decimalLongitude": -80.2104,
            "is_verified_anthesis": False, "is_calibrated_mm": False, "PC1": 5.0, "is_centroid_or_inst_coord": False,
        },
        {
            "catalogNumber": "MULTI_RAMET_01", "plant_individual_id": 1, "institutionCode": "NCU", "species_standardized": "Packera sp. nov.",
            "recordedBy": "B. Collector", "recordNumber": "55", "stateProvince": "North Carolina", "county": "Rowan",
            "decimalLatitude": 35.6, "decimalLongitude": -80.4, "is_verified_anthesis": True, "PC1": 5.1,
        },
        {
            "catalogNumber": "MULTI_RAMET_01", "plant_individual_id": 2, "institutionCode": "NCU", "species_standardized": "Packera sp. nov.",
            "recordedBy": "B. Collector", "recordNumber": "55", "stateProvince": "North Carolina", "county": "Rowan",
            "decimalLatitude": 35.6, "decimalLongitude": -80.4, "is_verified_anthesis": False, "PC1": 0.2,
        },
        {
            "catalogNumber": "NO_INST_01", "plant_individual_id": 0, "institutionCode": "", "species_standardized": "Packera sp. nov.",
            "recordedBy": "C. Collector", "recordNumber": "88", "stateProvince": "North Carolina", "county": "Rowan",
            "decimalLatitude": 35.61, "decimalLongitude": -80.41, "is_verified_anthesis": True, "PC1": 4.9,
        },
        {
            "catalogNumber": "HIST_VAR_01", "plant_individual_id": 0, "institutionCode": "GH", "species_standardized": "Packera paupercula",
            "recordedBy": "M.L. Fernald", "recordNumber": "4102", "exsiccatae_key": "FERNALD_4102",
            "stateProvince": "Virginia", "county": "Wythe", "decimalLatitude": 36.94, "decimalLongitude": -81.08,
            "is_verified_anthesis": True, "is_calibrated_mm": True, "PC1": -2.1,
        },
    ]).to_csv(fup_dir / "_inputs" / "master_for_recruitment.csv", index=False)

    pd.DataFrame([
        {
            "concept_id": "nov_flatrock_01", "source_stage": "Phase_C2_Novel", "target_taxon_label": "nov_flatrock_01",
            "formal_or_provisional_name": "Packera sp. nov. [ined.: nov_flatrock_01]", "parent_species": "Packera paupercula",
            "taxonomic_verdict": "Recommended_New_Species", "n_seed_anchors": 4, "n_high_confidence_recruits": 0,
            "n_manual_review_recruits": 0, "n_county_only_recruits": 0, "pre_eoo_km2": 12.0, "post_eoo_km2": 12.0,
            "pre_aoo_km2": 8.0, "post_aoo_km2": 8.0, "iucn_preliminary_category": "CR",
            "natureserve_g_rank_est": "G1", "requires_locality_redaction": True,
        },
        {
            "concept_id": "packera_paupercula__var_glade", "source_stage": "Stage_6B_Historical",
            "target_taxon_label": "Packera paupercula var. glade", "formal_or_provisional_name": "Packera paupercula var. glade",
            "parent_species": "Packera paupercula", "taxonomic_verdict": "Resurrect_as_Valid_Variety",
            "n_seed_anchors": 2, "n_high_confidence_recruits": 0, "n_manual_review_recruits": 0,
            "n_county_only_recruits": 0, "pre_eoo_km2": 500.0, "post_eoo_km2": 500.0, "pre_aoo_km2": 16.0, "post_aoo_km2": 16.0,
            "iucn_preliminary_category": "LC", "natureserve_g_rank_est": "G4", "requires_locality_redaction": False,
        },
    ]).to_csv(fup_dir / "Delimited_Taxa_Range_and_IUCN_Summary.csv", index=False)
    pd.DataFrame(columns=["concept_id", "catalogNumber", "annotation_tier"]).to_csv(fup_dir / "Delimited_Taxa_Annotation_Queue.csv", index=False)

    return {"study_dir": study_dir, "db_path": db_p, "followup_dir": fup_dir}


class TestGuiTypeDesignations(unittest.TestCase):
    """End-to-end verification of ICN type specimen designations, error codes, slips, DwC, and protologues."""

    def test_unpublished_novel_scoring_save_firewall_slips_and_protologue(self) -> None:
        with tempfile.TemporaryDirectory(prefix="pm_type_desig_") as td:
            root = Path(td)
            fx = _seed_type_designation_workspace(root)
            app = create_plantmatics_app(workspace_root=root, db_path=fx["db_path"])
            app.state.active_study = {"study_id": "packera_type_test", "study_dir": str(fx["study_dir"]), "herbarium_header": "NCU HERBARIUM | ANNOTATION SLIP"}
            client = TestClient(app)

            # 1. List concepts + verify untypified status and mode-filtered ICN categories
            r_list = client.get("/api/v2/curation/type-designations")
            self.assertEqual(r_list.status_code, 200)
            listed = r_list.json()
            by_cid = {c["concept_id"]: c for c in listed["concepts"]}
            self.assertIn("nov_flatrock_01", by_cid)
            self.assertTrue(by_cid["nov_flatrock_01"]["needs_type"])
            self.assertEqual(by_cid["nov_flatrock_01"]["allowed_type_statuses"], ["Holotype", "Isotype", "Paratype"])
            self.assertIn("Lectotype", by_cid["packera_paupercula__var_glade"]["allowed_type_statuses"])

            # 2. Score candidates + auto-isotype detection + full-study scan toggle blocking citizen science
            r_cands = client.get("/api/v2/curation/type-candidates", params={"concept_id": "nov_flatrock_01"})
            self.assertEqual(r_cands.status_code, 200)
            cands = r_cands.json()["candidates"]
            self.assertEqual(cands[0]["catalogNumber"], "NCU00445611")
            self.assertEqual(cands[0]["suitability_score"], 100)
            self.assertEqual([d["catalogNumber"] for d in cands[0]["duplicate_isotypes"]], ["DUKE00991122"])
            multi_c = next(c for c in cands if c["catalogNumber"] == "MULTI_RAMET_01")
            self.assertTrue(multi_c["is_multi_ramet"])
            self.assertEqual(multi_c["ramet_ids"], [1, 2])

            r_all = client.get("/api/v2/curation/type-candidates", params={"concept_id": "nov_flatrock_01", "include_all_study_vouchers": True})
            all_cats = {c["catalogNumber"] for c in r_all.json()["candidates"]}
            self.assertIn("LOCAL_SCAN_99", all_cats)
            self.assertNotIn("INAT_OBS_777", all_cats)

            # 3. Verify deterministic error codes PM-PUB-010, PM-PUB-011, PM-PUB-012, PM-PUB-013
            r_e10 = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "nov_flatrock_01", "type_status": "Holotype", "catalogNumber": "NO_INST_01",
                "institutionCode": "", "curator_name": "J. Brandon Fuller", "refresh_maps_async": False,
            })
            self.assertEqual(r_e10.status_code, 422)
            self.assertEqual(r_e10.json()["error_code"], "PM-PUB-010")

            r_e11 = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "nov_flatrock_01", "type_status": "Holotype", "catalogNumber": "MULTI_RAMET_01",
                "plant_individual_id": 0, "ramet_confirmed": False, "curator_name": "J. Brandon Fuller", "refresh_maps_async": False,
            })
            self.assertEqual(r_e11.status_code, 422)
            self.assertEqual(r_e11.json()["error_code"], "PM-PUB-011")

            r_e12 = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "nov_flatrock_01", "type_status": "Lectotype", "catalogNumber": "NCU00445611",
                "curator_name": "J. Brandon Fuller", "refresh_maps_async": False,
            })
            self.assertEqual(r_e12.status_code, 422)
            self.assertEqual(r_e12.json()["error_code"], "PM-PUB-012")

            r_e13 = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "nov_flatrock_01", "type_status": "Holotype", "catalogNumber": "INAT_OBS_777",
                "curator_name": "J. Brandon Fuller", "refresh_maps_async": False,
            })
            self.assertEqual(r_e13.status_code, 422)
            self.assertEqual(r_e13.json()["error_code"], "PM-PUB-013")

            # 4. Save Holotype + Isotype + Paratype with working epithet ([ined.] default)
            r_save = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "nov_flatrock_01", "type_status": "Holotype", "catalogNumber": "NCU00445611",
                "institutionCode": "NCU", "working_taxon_name": "Packera graniticola", "proposed_authorship": "Fuller",
                "effectively_published": False,
                "isotypes": [{"catalogNumber": "DUKE00991122", "institutionCode": "DUKE"}],
                "paratypes": [{"catalogNumber": "NCU00445855", "institutionCode": "NCU"}],
                "curator_name": "J. Brandon Fuller", "curator_orcid": "0000-0002-1234-5678",
                "rationale": "Fertile G1 sequenced flatrock holotype", "refresh_maps_async": False,
            })
            self.assertEqual(r_save.status_code, 200, r_save.text)
            saved = r_save.json()
            self.assertEqual(len(saved["designations"]), 3)
            self.assertEqual(saved["designations"][0]["type_status_badge"], "Holotype [ined.]")
            self.assertEqual(saved["designations"][0]["display_taxon_label"], "Packera graniticola Fuller [ined.]")
            self.assertTrue(saved["sync_refresh"]["refreshed_slips"])

            # Non-circularity firewall: Tier A vouchers.determiner_tier must stay Putative_Novel_Query
            con_chk = sqlite3.connect(str(fx["db_path"]))
            try:
                tier_val, ts_val = con_chk.execute(
                    "SELECT determiner_tier, type_status FROM vouchers WHERE catalogNumber = 'NCU00445611';"
                ).fetchone()
                self.assertEqual(tier_val, "Putative_Novel_Query")
                self.assertFalse(bool(ts_val))
            finally:
                con_chk.close()

            # Stage 9 DwC + slips + study hydration reflect designation immediately
            dwc_df = pd.read_csv(fx["followup_dir"] / "Symbiota_Delimited_Taxa_Annotations_DwC.csv")
            holo_row = dwc_df[dwc_df["catalogNumber"] == "NCU00445611"].iloc[0]
            self.assertEqual(holo_row["typeStatus"], "Holotype [ined.]")
            self.assertEqual(holo_row["sciname"], "Packera graniticola Fuller [ined.]")
            self.assertTrue(bool(list(fx["followup_dir"].glob("Archival_Annotation_Slips_Preview*.png"))))

            hyd = load_study_vouchers(fx["study_dir"], "packera_type_test")
            h_by_cat = {v["catalogNumber"]: v for v in hyd["vouchers"]}
            self.assertTrue(h_by_cat["NCU00445611"]["is_type_specimen"])
            self.assertEqual(h_by_cat["NCU00445611"]["designated_type_status"], "Holotype [ined.]")
            self.assertEqual(h_by_cat["DUKE00991122"]["designated_type_status"], "Isotype [ined.]")

            # Specify 7 write-back exports TypeStatus across Holotype, Isotype, and Paratype
            spec7_csv = root / "specify7_types.csv"
            export_herbarium_dwc_writeback(fx["db_path"], spec7_csv, target_portal="specify7")
            s7_df = pd.read_csv(spec7_csv)
            s7_map = dict(zip(s7_df["CatalogNumber"], s7_df["TypeStatus"]))
            self.assertEqual(s7_map["NCU00445611"], "Holotype [ined.]")
            self.assertEqual(s7_map["DUKE00991122"], "Isotype [ined.]")
            self.assertEqual(s7_map["NCU00445855"], "Paratype [ined.]")

            # 5. Protologue TYPE block redacts CR/EN GPS & micro-site by default, reveals on explicit author toggle
            pub_out = root / "pub_redacted"
            r_pub_red = client.post("/api/v2/publication/keys-and-protologue", json={
                "focal_taxon": "Packera graniticola Fuller [ined.]", "concept_id": "nov_flatrock_01",
                "output_dir": str(pub_out), "vouchers": hyd["vouchers"], "include_verbatim_type_locality": False,
            })
            self.assertEqual(r_pub_red.status_code, 200, r_pub_red.text)
            red_cit = r_pub_red.json()["type_citation"]
            self.assertTrue(r_pub_red.json()["type_locality_redacted"])
            self.assertIn("Rowan Co.", red_cit)
            self.assertIn("NCU [NCU00445611!]", red_cit)
            self.assertIn("DUKE [DUKE00991122!]", red_cit)
            self.assertNotIn("Secret Granitic Flatrock Ledge", red_cit)
            self.assertNotIn("35.61234", red_cit)
            self.assertIn('sec-type="type-material"', (pub_out / "protologue_taxpub.xml").read_text(encoding="utf-8"))
            self.assertIn(r"\subsection*{Type}", (pub_out / "protologue.tex").read_text(encoding="utf-8"))
            with zipfile.ZipFile(pub_out / "protologue.docx") as zf:
                self.assertIn("NCU00445611!", zf.read("word/document.xml").decode("utf-8"))

            pub_verb = root / "pub_verbatim"
            r_pub_v = client.post("/api/v2/publication/keys-and-protologue", json={
                "focal_taxon": "Packera graniticola Fuller [ined.]", "concept_id": "nov_flatrock_01",
                "output_dir": str(pub_verb), "vouchers": hyd["vouchers"], "include_verbatim_type_locality": True,
            })
            self.assertEqual(r_pub_v.status_code, 200)
            self.assertFalse(r_pub_v.json()["type_locality_redacted"])
            self.assertIn("Secret Granitic Flatrock Ledge", r_pub_v.json()["type_citation"])
            self.assertIn("35.61234", r_pub_v.json()["type_citation"])

            # 6. Replacing primary Holotype demotes prior Holotype to Paratype, and Effectively Published drops [ined.]
            r_rep = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "nov_flatrock_01", "type_status": "Holotype", "catalogNumber": "MULTI_RAMET_01",
                "plant_individual_id": 1, "ramet_confirmed": True, "institutionCode": "NCU",
                "working_taxon_name": "Packera graniticola", "proposed_authorship": "Fuller",
                "effectively_published": True, "curator_name": "J. Brandon Fuller", "refresh_maps_async": False,
            })
            self.assertEqual(r_rep.status_code, 200, r_rep.text)
            rep_rows = r_rep.json()["designations"]
            prim_new = next(d for d in rep_rows if d["is_primary_type"])
            self.assertEqual(prim_new["catalogNumber"], "MULTI_RAMET_01")
            self.assertEqual(prim_new["plant_individual_id"], 1)
            self.assertEqual(prim_new["type_status_badge"], "Holotype")
            self.assertEqual(prim_new["display_taxon_label"], "Packera graniticola Fuller")
            demoted = next(d for d in rep_rows if d["catalogNumber"] == "NCU00445611")
            self.assertEqual(demoted["type_status"], "Paratype")

            # 7. Revoke designation works cleanly
            r_del = client.delete(f"/api/v2/curation/type-designations/{prim_new['designation_id']}", params={"curator_name": "J. Brandon Fuller"})
            self.assertEqual(r_del.status_code, 200)

    def test_published_stage6b_lectotype_epitype_and_wrapped_type_slip_borders(self) -> None:
        with tempfile.TemporaryDirectory(prefix="pm_type_pub_") as td:
            root = Path(td)
            fx = _seed_type_designation_workspace(root)
            app = create_plantmatics_app(workspace_root=root, db_path=fx["db_path"])
            app.state.active_study = {"study_id": "packera_type_test", "study_dir": str(fx["study_dir"])}
            client = TestClient(app)

            # Epitype without interprets_type_catalog -> PM-PUB-012
            r_ep_bad = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "packera_paupercula__var_glade", "type_status": "Epitype",
                "catalogNumber": "HIST_VAR_01", "curator_name": "J. Brandon Fuller", "refresh_maps_async": False,
            })
            self.assertEqual(r_ep_bad.status_code, 422)
            self.assertEqual(r_ep_bad.json()["error_code"], "PM-PUB-012")

            # Lectotype + Isolectotype syncs into vouchers.determiner_tier = Tier_0_Type & VHC
            r_lec = client.post("/api/v2/curation/type-designations", json={
                "concept_id": "packera_paupercula__var_glade", "type_status": "Lectotype",
                "catalogNumber": "HIST_VAR_01", "institutionCode": "GH",
                "isotypes": [{"catalogNumber": "HIST_VAR_ISO_02", "institutionCode": "US"}],
                "curator_name": "J. Brandon Fuller", "refresh_maps_async": False,
            })
            self.assertEqual(r_lec.status_code, 200, r_lec.text)
            con_chk = sqlite3.connect(str(fx["db_path"]))
            try:
                tier_h, ts_h = con_chk.execute(
                    "SELECT determiner_tier, type_status FROM vouchers WHERE catalogNumber = 'HIST_VAR_01';"
                ).fetchone()
                self.assertEqual(tier_h, "Tier_0_Type")
                self.assertEqual(ts_h, "Lectotype")
            finally:
                con_chk.close()

            # Stage 9 collector picks up saved type_catalog_numbers from DB
            s6_rep = root / "Packera_paupercula" / "06_lineage_diagnosability" / "outputs" / "reports"
            s6_rep.mkdir(parents=True)
            pd.DataFrame([{
                "concept_id": "packera_paupercula__var_glade", "parent_species": "Packera paupercula",
                "canonical_concept": "Packera paupercula var. glade", "recommended_packera_var_name": "Packera paupercula var. glade",
                "taxonomic_verdict": "Resurrect_as_Valid_Variety", "merged_into_priority_concept": "", "nomenclatural_action_needed": "None",
            }]).to_csv(s6_rep / "historical_infraspecific_audit.csv", index=False)
            collected = collect_delimited_taxa_concepts(parent_dir=root, db_path=fx["db_path"])
            c_glade = next(c for c in collected if c["concept_id"] == "packera_paupercula__var_glade")
            self.assertIn("HIST_VAR_01", c_glade["type_catalog_numbers"])

            # 300-DPI wrapped annotation slip with TYPE DESIGNATION banner respects borders cleanly
            out_png = root / "type_slips.png"
            render_archival_annotation_slips(
                [{
                    "species_standardized": "Packera paupercula (Michx.) A.Love & D.Love var. glade Fuller [ined.]",
                    "type_status_badge": "Holotype [ined.]", "catalogNumber": "NCU00445611", "institutionCode": "NCU",
                    "original_taxon": "Packera paupercula", "identifiedBy": "J. Brandon Fuller",
                    "curator_orcid": "0000-0002-1234-5678", "rationale": "Designated Holotype [ined.] with full morphometric and genomic support.",
                }],
                out_png_path=out_png, out_pdf_path=None, dpi=300,
            )
            arr = np.asarray(Image.open(out_png).convert("RGB"))
            dpi = 300
            mx, my, gx, gy = int(0.45 * dpi), int(0.45 * dpi), int(0.20 * dpi), int(0.18 * dpi)
            sw, sh = (2550 - 2 * mx - gx) // 2, (3300 - 2 * my - 4 * gy) // 5
            x0, y0, x1, y1 = mx, my, mx + sw, my + sh
            self.assertFalse(bool(np.any(arr[y0 + 5 : y1 - 5, x1 - 22 : x1 - 4] < 180)), "Type slip right overflow")
            self.assertFalse(bool(np.any(arr[y0 + 5 : y1 - 5, x0 + 5 : x0 + 22] < 180)), "Type slip left overflow")
            self.assertFalse(bool(np.any(arr[y1 - 10 : y1 - 4, x0 + 5 : x1 - 5] < 180)), "Type slip bottom overflow")


if __name__ == "__main__":
    unittest.main()
