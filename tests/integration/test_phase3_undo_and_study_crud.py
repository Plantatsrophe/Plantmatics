"""Integration tests for Phase 3B: atomic curatorial undo, organ mask hydration, and hermetic Study CRUD + RO-Crate import."""

from __future__ import annotations

import os
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient

from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.core.runtime.rocrate_packager import build_plantmatics_rocrate
from plantmatics.gui_backend.app import create_plantmatics_app


class TestPhase3UndoAndStudyCrud(unittest.TestCase):
    """Verify collision-safe Study CRUD, session isolation, atomic curatorial undo, and RO-Crate import."""

    def test_study_slug_collision_crud_and_session_isolation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp_path = Path(td)
            with patch.dict(os.environ, {"PLANTMATICS_STUDIES_DIR": str(tmp_path / "studies")}, clear=False):
                app = create_plantmatics_app(workspace_root=tmp_path, db_path=tmp_path / "default.sqlite")
                client = TestClient(app)

                r1 = client.post("/api/v2/projects/create", json={"name": "Quercus Revision", "target_genus": "Quercus"})
                self.assertEqual(r1.status_code, 200)
                s1 = r1.json()
                self.assertEqual(s1["study_id"], "quercus_revision")

                # Creating another study with identical name must auto-suffix instead of overwriting
                r2 = client.post("/api/v2/projects/create", json={"name": "Quercus Revision", "target_genus": "Quercus"})
                self.assertEqual(r2.status_code, 200)
                s2 = r2.json()
                self.assertEqual(s2["study_id"], "quercus_revision_2")
                self.assertTrue(Path(s1["study_dir"]).is_dir())
                self.assertTrue(Path(s2["study_dir"]).is_dir())

                # Rename study 2
                ren = client.patch(f"/api/v2/projects/{s2['study_id']}", json={"name": "Quercus Piedmont"})
                self.assertEqual(ren.status_code, 200)
                self.assertEqual(ren.json()["name"], "Quercus Piedmont")

                # Duplicate study 1
                dup = client.post(f"/api/v2/projects/{s1['study_id']}/duplicate", json={})
                self.assertEqual(dup.status_code, 200)
                s3 = dup.json()
                self.assertNotEqual(s3["study_id"], s1["study_id"])
                self.assertTrue(Path(s3["db_path"]).is_file())

                # Session isolation on study activation
                app.state.morph_session = {"stale": True}
                app.state.ecology_session = {"stale": True}
                app.state.genomics_session = {"stale": True}
                act = client.post(f"/api/v2/projects/{s1['study_id']}/activate")
                self.assertEqual(act.status_code, 200)
                self.assertIsNone(getattr(app.state, "morph_session", None))
                self.assertIsNone(getattr(app.state, "ecology_session", None))
                self.assertIsNone(getattr(app.state, "genomics_session", None))

                # Delete study 3
                dl = client.delete(f"/api/v2/projects/{s3['study_id']}")
                self.assertEqual(dl.status_code, 200)
                self.assertTrue(dl.json()["deleted"])
                self.assertFalse(Path(s3["study_dir"]).exists())

    def test_atomic_curatorial_undo_and_organ_hydration(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp_path = Path(td)
            with patch.dict(os.environ, {"PLANTMATICS_STUDIES_DIR": str(tmp_path / "studies")}, clear=False):
                app = create_plantmatics_app(workspace_root=tmp_path, db_path=tmp_path / "default.sqlite")
                client = TestClient(app)

                created = client.post("/api/v2/projects/create", json={"name": "Packera Undo Test", "target_genus": "Packera"}).json()
                db_p = Path(created["db_path"])
                conn = get_db_connection(db_path=db_p, init_schema=True)
                try:
                    upsert_vouchers_records(conn, [{
                        "catalogNumber": "NCU000999",
                        "institutionCode": "NCU",
                        "scientificName": "Packera dubia",
                        "species_raw": "Packera dubia",
                        "species_standardized": "Packera dubia",
                    }])
                    conn.execute(
                        "INSERT OR IGNORE INTO plant_individuals (catalogNumber, plant_individual_id) VALUES ('NCU000999', 0);"
                    )
                    conn.execute(
                        "INSERT INTO extracted_leaves (catalogNumber, plant_individual_id, leaf_id, leaf_zone, contour_xy_json, pixels_per_mm, efa_qc_pass) "
                        "VALUES ('NCU000999', 0, 1, 'basal', '[]', 10.0, 1);"
                    )
                    conn.commit()
                finally:
                    conn.close()

                client.post(f"/api/v2/projects/{created['study_id']}/activate")

                a1 = client.post("/api/v2/curation/action", json={
                    "catalogNumber": "NCU000999",
                    "action_type": "DETERMINATION_REASSIGN",
                    "curator_name": "J. Botanist",
                    "previous_value": {"species_standardized": "Packera dubia"},
                    "new_value": {"species_standardized": "Packera aurea"},
                    "rationale": "Test reassign",
                }).json()
                u1 = client.post(f"/api/v2/curation/undo/{a1['action_id']}").json()
                self.assertTrue(u1["undone"])
                self.assertEqual(u1["reverted_action_type"], "DETERMINATION_REASSIGN")

                a2 = client.post("/api/v2/curation/action", json={
                    "catalogNumber": "NCU000999",
                    "action_type": "CALIBRATE_SCALE_2CLICK",
                    "curator_name": "J. Botanist",
                    "previous_value": {"pixels_per_mm": 10.0},
                    "new_value": {"pixels_per_mm": 22.5},
                    "rationale": "Test caliper",
                }).json()
                u2 = client.post(f"/api/v2/curation/undo/{a2['action_id']}").json()
                self.assertTrue(u2["undone"])
                self.assertGreaterEqual(u2["mutated_rows"], 1)

                a3 = client.post("/api/v2/curation/action", json={
                    "catalogNumber": "NCU000999",
                    "action_type": "MASK_QC_EXCLUDE",
                    "target_entity_id": "1",
                    "curator_name": "J. Botanist",
                    "previous_value": {"efa_qc_pass": 1},
                    "new_value": {"organ_id": "1", "efa_qc_pass": 0},
                    "rationale": "Obscured blade",
                }).json()
                u3 = client.post(f"/api/v2/curation/undo/{a3['action_id']}").json()
                self.assertTrue(u3["undone"])
                self.assertGreaterEqual(u3["mutated_rows"], 1)

                conn_chk = sqlite3.connect(str(db_p))
                try:
                    sp = conn_chk.execute("SELECT species_standardized FROM vouchers WHERE catalogNumber='NCU000999'").fetchone()[0]
                    ppm, qc = conn_chk.execute("SELECT pixels_per_mm, efa_qc_pass FROM extracted_leaves WHERE catalogNumber='NCU000999' AND leaf_id=1").fetchone()
                    self.assertEqual(sp, "Packera dubia")
                    self.assertAlmostEqual(float(ppm), 10.0, places=3)
                    self.assertEqual(int(qc), 1)
                finally:
                    conn_chk.close()

    def test_import_rocrate_bundle_into_live_study(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp_path = Path(td)
            with patch.dict(os.environ, {"PLANTMATICS_STUDIES_DIR": str(tmp_path / "studies")}, clear=False):
                app = create_plantmatics_app(workspace_root=tmp_path, db_path=tmp_path / "default.sqlite")
                client = TestClient(app)
                bundle_p = tmp_path / "peer_review.plantmatics"
                build_plantmatics_rocrate(
                    bundle_p,
                    study_title="Asplenium Peer Review",
                    run_id="run_test_01",
                    target_genus="Asplenium",
                    bauplan_id="lycophyte_monilophyte_frond",
                    evolutionary_mode="allopolyploid_subgenome_reticulation",
                    author_name="J. Botanist",
                    vouchers=[{
                        "catalogNumber": "US001234",
                        "institutionCode": "US",
                        "species_standardized": "Asplenium platyneuron",
                        "decimalLatitude": 35.9,
                        "decimalLongitude": -79.05,
                    }],
                    methods_markdown="# Methods\nVerified.",
                    public_reviewer_mode=True,
                )

                imp = client.post("/api/v2/projects/import-rocrate", json={"bundle_path": str(bundle_p)})
                self.assertEqual(imp.status_code, 200)
                body = imp.json()
                self.assertTrue(body["rocrate_verification"]["valid"])
                self.assertEqual(body["study"]["target_genus"], "Asplenium")
                self.assertEqual(body["voucher_count"], 1)
                self.assertEqual(body["vouchers"][0]["catalogNumber"], "US001234")


if __name__ == "__main__":
    unittest.main()
