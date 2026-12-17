#!/usr/bin/env python3
"""Phase A integration tests: live Study SQLite hydration, media containment, and global DAG wiring."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from fastapi.testclient import TestClient
from PIL import Image

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.project_scope_utils import parse_higher_taxon_input, parse_species_list_input
from plantmatics.pipeline.dag.engine_dag import CrossPlatformDAGEngine
from plantmatics.pipeline.dag.step01_07_adaptive_bridge import (
    emit_step07_manifest_and_adaptive_plate,
    resolve_auto_geographic_scope,
    run_global_step01_bridge,
    should_use_global_multi_portal_step01,
)


class TestLiveStudyLoopAndDAGWiring(unittest.TestCase):
    """Verify real Study hydration, path-traversal safety, harvester persistence, and Step 01/07 wiring."""

    def test_study_activation_hydration_and_media_containment(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            studies_dir = ws / "studies"
            local_scan = ws / "EUC_001.jpg"
            Image.new("RGB", (64, 64), color=(34, 118, 68)).save(local_scan)

            with mock.patch.dict(os.environ, {"PLANTMATICS_STUDIES_DIR": str(studies_dir)}):
                app = create_plantmatics_app(workspace_root=ws, db_path=ws / "default.sqlite")
                client = TestClient(app)

                created = client.post("/api/v2/projects/create", json={
                    "name": "Tasmanian Gum Revision",
                    "target_genus": "Eucalyptus",
                    "bauplan_id": "woody_simple_branch",
                    "intake_mode": "local",
                    "local_scan_paths": [str(local_scan)],
                })
                self.assertEqual(created.status_code, 200)
                meta = created.json()
                sid = meta["study_id"]
                self.assertEqual(meta["voucher_count"], 1)

                act = client.post(f"/api/v2/projects/{sid}/activate")
                self.assertEqual(act.status_code, 200)
                act_data = act.json()
                self.assertEqual(act_data["voucher_count"], 1)
                v0 = act_data["vouchers"][0]
                self.assertTrue(v0["sheet_image_uri"].startswith(f"/api/v2/projects/{sid}/media/scans/"))

                # Valid study media succeeds
                media_ok = client.get(v0["sheet_image_uri"])
                self.assertEqual(media_ok.status_code, 200)
                self.assertGreater(len(media_ok.content), 50)

                # Path traversal & non-image files inside study are strictly blocked
                media_bad = client.get(f"/api/v2/projects/{sid}/media/../default.sqlite")
                self.assertIn(media_bad.status_code, (400, 403, 404))
                media_json = client.get(f"/api/v2/projects/{sid}/media/study.json")
                self.assertEqual(media_json.status_code, 403)

                # Stage real multi-portal DwC feed in the active study and sync/persist via Harvester Studio
                st_dir = Path(meta["study_dir"])
                raw_feed = {
                    "records": [
                        {"catalogNumber": "MEL245102", "institutionCode": "MEL", "scientificName": "Eucalyptus globulus", "species_standardized": "Eucalyptus globulus", "decimalLatitude": -42.88, "decimalLongitude": 147.33, "countryCode": "AU", "portal": "avh_ala", "persistent_specimen_pid": "https://avh.chah.org.au/MEL245102"},
                        {"catalogNumber": "MEL245102", "institutionCode": "MEL", "scientificName": "Eucalyptus globulus", "species_standardized": "Eucalyptus globulus", "decimalLatitude": -42.88, "decimalLongitude": 147.33, "countryCode": "AU", "portal": "gbif", "persistent_specimen_pid": "https://avh.chah.org.au/MEL245102"},
                        {"catalogNumber": "MEL245103", "institutionCode": "MEL", "scientificName": "Eucalyptus globulus", "species_standardized": "Eucalyptus globulus", "decimalLatitude": -37.81, "decimalLongitude": 144.96, "countryCode": "AU", "portal": "avh_ala"},
                        {"catalogNumber": "NSW90112", "institutionCode": "NSW", "scientificName": "Eucalyptus regnans", "species_standardized": "Eucalyptus regnans", "decimalLatitude": -37.54, "decimalLongitude": 145.71, "countryCode": "AU", "portal": "gbif"},
                        {"catalogNumber": "CANB88210", "institutionCode": "CANB", "scientificName": "Eucalyptus regnans", "species_standardized": "Eucalyptus regnans", "decimalLatitude": -35.28, "decimalLongitude": 149.13, "countryCode": "AU", "portal": "gbif"},
                    ]
                }
                (st_dir / "data").mkdir(parents=True, exist_ok=True)
                (st_dir / "data" / "portal_harvest_raw.json").write_text(json.dumps(raw_feed), encoding="utf-8")

                harv = client.post("/api/v2/harvester/run", json={
                    "target_genus": "Eucalyptus",
                    "taxa": ["Eucalyptus globulus", "Eucalyptus regnans"],
                    "geographic_scope": "oceania",
                    "countries": ["AU"],
                    "demo": True,
                    "persist_to_study": True,
                })
                self.assertEqual(harv.status_code, 200)
                self.assertGreaterEqual(int(harv.json().get("persisted_to_study_count", 0)), 4)

                hydrated = client.get(f"/api/v2/projects/{sid}/vouchers").json()
                self.assertGreaterEqual(hydrated["voucher_count"], 5)
                cats = {v["catalogNumber"] for v in hydrated["vouchers"]}
                self.assertIn("MEL245102", cats)

                # Deactivating restores sandbox default DB cleanly
                deact = client.post("/api/v2/projects/deactivate")
                self.assertEqual(deact.status_code, 200)
                self.assertIsNone(app.state.active_study)

    def test_global_default_dag_step01_bridge_and_step07_adaptive_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            study_db = ws / "studies" / "euc" / "plantmatics.sqlite"
            study_db.parent.mkdir(parents=True, exist_ok=True)
            conn = get_db_connection(db_path=study_db, init_schema=True)
            try:
                upsert_vouchers_records(conn, [
                    {
                        "catalogNumber": "MEL9001", "institutionCode": "MEL",
                        "scientificName": "Eucalyptus globulus", "species_standardized": "Eucalyptus globulus",
                        "decimalLatitude": -42.88, "decimalLongitude": 147.33, "georef_qc_status": "valid",
                    },
                    {
                        "catalogNumber": "MEL9002", "institutionCode": "MEL",
                        "scientificName": "Eucalyptus regnans", "species_standardized": "Eucalyptus regnans",
                        "decimalLatitude": -37.54, "decimalLongitude": 145.71, "georef_qc_status": "valid",
                    },
                ])
            finally:
                conn.close()

            engine = CrossPlatformDAGEngine(
                ws,
                run_id="euc_global_test",
                db_path=study_db,
                modalities=["harvest", "morphometrics", "synthesis"],
                focal_taxon="Eucalyptus globulus",
                bauplan_id="woody_simple_branch",
                evolutionary_mode="homoploid_syngameon",
                defer_figures=True,
                no_warm_r=True,
            )
            self.assertEqual(engine.geographic_scope, "auto")
            self.assertEqual(resolve_auto_geographic_scope(engine), "global")
            self.assertFalse(engine.reuse_canonical)
            self.assertTrue(should_use_global_multi_portal_step01(engine))

            # Verify explicit eastern_na Packera still routes to classic 01_voucher_harvester.py
            classic_engine = CrossPlatformDAGEngine(
                ws,
                run_id="packera_classic_test",
                db_path=ws / "data" / "plantmatics.sqlite",
                focal_taxon="Packera dubia",
                geographic_scope="eastern_na",
                no_warm_r=True,
            )
            self.assertEqual(resolve_auto_geographic_scope(classic_engine), "eastern_na")
            self.assertFalse(should_use_global_multi_portal_step01(classic_engine))

            # Mock multi-portal harvest bridge & verify CSV + SQLite + DOI persistence
            fake_res = {
                "target_genus": "Eucalyptus",
                "queried_taxa": ["Eucalyptus globulus"],
                "selected_portals": ["gbif", "avh_ala"],
                "recommended_optional_keys": [],
                "portal_summaries": [],
                "dedup_stats": {"raw": 2, "unique": 2},
                "gbif_download_doi": "10.15468/dl.euc999",
                "jstor_bridge_summary": None,
                "n_backbone_profiles": 1,
                "elapsed_s": 0.05,
                "records": [
                    {
                        "catalogNumber": "CANB10042", "institutionCode": "CANB",
                        "scientificName": "Eucalyptus globulus", "species_standardized": "Eucalyptus globulus",
                        "decimalLatitude": -35.28, "decimalLongitude": 149.13,
                        "data_source": "AVH / ALA", "gbif_download_doi": "10.15468/dl.euc999",
                    }
                ],
            }
            with mock.patch("plantmatics.pipeline.dag.step01_07_adaptive_bridge.run_global_voucher_harvest", return_value=fake_res):
                h_sum = run_global_step01_bridge(engine, os.environ)
            self.assertEqual(h_sum["gbif_download_doi"], "10.15468/dl.euc999")
            self.assertTrue((engine.run_dir / "data/tables/curated_vouchers.csv").is_file())
            self.assertTrue((engine.run_dir / "outputs/reports/harvester_session_summary.json").is_file())

            # Emit Step 07 adaptive evidence manifest and check Oceania EPSG:3577 + DOI propagation
            emitted = emit_step07_manifest_and_adaptive_plate(engine, os.environ, "")
            man_p = Path(emitted["manifest_path"])
            self.assertTrue(man_p.is_file())
            man = json.loads(man_p.read_text(encoding="utf-8"))
            self.assertEqual(man["target_genus"], "Eucalyptus")
            self.assertEqual(man["bauplan_id"], "woody_simple_branch")
            self.assertEqual(man["gbif_download_doi"], "10.15468/dl.euc999")
            self.assertEqual(man["map_projection"]["crs_epsg"], 3577)
            self.assertTrue(emitted["adaptive_plate_triggered"])

    def test_project_scope_species_parsing_patch_byo_flagging_and_job_inheritance(self) -> None:
        # 1. Higher taxon & comma-separated species parser (bare epithets, abbreviated genera, hybrids, varieties, family)
        higher = parse_higher_taxon_input("Packera, Senecio", rank_mode="genus")
        self.assertEqual(higher["target_genus"], "Packera")
        self.assertEqual(higher["target_genera"], ["Packera", "Senecio"])
        parsed_sp = parse_species_list_input(
            "dubia, P. paupercula var. appalachiana, S. vulgaris, Packera x memmingeri (Britton), dubia",
            primary_genus=higher["target_genus"],
            allowed_genera=higher["target_genera"],
        )
        self.assertEqual(
            parsed_sp,
            ["Packera dubia", "Packera paupercula var. appalachiana", "Senecio vulgaris", "Packera × memmingeri"],
        )
        fam = parse_higher_taxon_input("Asteraceae", rank_mode="family")
        self.assertEqual(fam["taxon_rank_mode"], "family")
        self.assertEqual(fam["target_family"], "Asteraceae")

        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            studies_dir = ws / "studies"
            captured_jobs: list[dict] = []

            def _fake_exec(params: dict, emit_fn) -> dict:
                captured_jobs.append(dict(params))
                emit_fn({"type": "progress", "pct": 100, "message": "ok"})
                return {"ok": True}

            with mock.patch.dict(os.environ, {"PLANTMATICS_STUDIES_DIR": str(studies_dir)}):
                app = create_plantmatics_app(workspace_root=ws, db_path=ws / "default.sqlite", job_executor=_fake_exec)
                client = TestClient(app)

                # Create study with comma-separated species + biogeographic scope + country & state filters
                res = client.post("/api/v2/projects/create", json={
                    "name": "Appalachian Packera Scope Study",
                    "target_genus": "Packera",
                    "target_species": "dubia",
                    "auto_recruit_neighbors": True,
                    "geographic_scope": "southeastern_us",
                    "countries": ["United States"],
                    "states_provinces": ["NC", "VA"],
                    "tdwg_regions": ["NCA", "VRG"],
                    "intake_mode": "hybrid",
                })
                self.assertEqual(res.status_code, 200)
                meta = res.json()
                sid = meta["study_id"]
                self.assertEqual(meta["target_species"], ["Packera dubia"])
                self.assertEqual(meta["focal_taxon"], "Packera dubia")
                self.assertTrue(meta["auto_recruit_neighbors"])
                self.assertEqual(meta["geographic_scope"], "southeastern_us")
                self.assertEqual(meta["countries"], ["US"])
                self.assertEqual(meta["states_provinces"], ["North Carolina", "Virginia"])
                h_plan = Path(meta["study_dir"]) / "harvester_plan.json"
                self.assertTrue(h_plan.is_file())
                h_plan_obj = json.loads(h_plan.read_text(encoding="utf-8"))
                self.assertEqual(h_plan_obj["taxa"], ["Packera dubia"])
                self.assertEqual(h_plan_obj["geographic_scope"], "southeastern_us")

                # Activate and test BYO spreadsheet import: default protects & flags out-of-scope; opt-in filters
                self.assertEqual(client.post(f"/api/v2/projects/{sid}/activate").status_code, 200)
                csv_txt = (
                    "catalogNumber,species,countryCode,stateProvince,decimalLatitude,decimalLongitude\n"
                    "NCU001,Packera dubia,US,North Carolina,35.5,-80.2\n"
                    "CAS999,Packera breweri,US,California,37.8,-122.4\n"
                )
                imp_flag = client.post(f"/api/v2/projects/{sid}/import-table", json={
                    "filename": "mix.csv", "content_text": csv_txt, "column_mapping": {}, "filter_to_study_scope": False,
                })
                self.assertEqual(imp_flag.status_code, 200)
                self.assertEqual(imp_flag.json()["import_summary"]["n_imported"], 2)
                self.assertEqual(imp_flag.json()["import_summary"]["n_out_of_scope_flagged"], 1)

                imp_filt = client.post(f"/api/v2/projects/{sid}/import-table", json={
                    "filename": "mix.csv", "content_text": csv_txt, "column_mapping": {}, "filter_to_study_scope": True,
                })
                self.assertEqual(imp_filt.status_code, 200)
                self.assertEqual(imp_filt.json()["import_summary"]["n_imported"], 1)
                self.assertEqual(imp_filt.json()["import_summary"]["n_filtered_out_of_scope"], 1)

                # PATCH scope updates study.json, harvester_plan.json, and active_study atomically
                patched = client.patch(f"/api/v2/projects/{sid}/scope", json={
                    "target_genus": "Packera",
                    "target_species": "dubia, aurea",
                    "geographic_scope": "eastern_na",
                    "countries": ["US", "CA"],
                })
                self.assertEqual(patched.status_code, 200)
                p_meta = patched.json()
                self.assertEqual(p_meta["target_species"], ["Packera dubia", "Packera aurea"])
                self.assertFalse(p_meta["auto_recruit_neighbors"])
                self.assertEqual(p_meta["geographic_scope"], "eastern_na")
                self.assertEqual(app.state.active_study["target_species"], ["Packera dubia", "Packera aurea"])

                # Submitting a job inherits active_study taxa & geographic scope automatically
                j_res = client.post("/api/v2/jobs", json={"modalities": ["morphometrics", "synthesis"], "dry_run": True})
                self.assertEqual(j_res.status_code, 200)
                jid = j_res.json()["job_id"]
                job_info = client.get(f"/api/v2/jobs/{jid}").json()
                self.assertEqual(job_info["params"]["taxa"], ["Packera dubia", "Packera aurea"])
                self.assertEqual(job_info["params"]["geographic_scope"], "eastern_na")
                self.assertEqual(job_info["params"]["countries"], ["US", "CA"])


if __name__ == "__main__":
    unittest.main()
