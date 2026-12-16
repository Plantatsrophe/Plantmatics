"""Integration tests for Phase 3B: atomic curatorial undo, organ mask hydration, and hermetic Study CRUD + RO-Crate import."""

from __future__ import annotations

from pathlib import Path
import sqlite3

from fastapi.testclient import TestClient
import pytest

from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.core.runtime.rocrate_packager import build_plantmatics_rocrate
from plantmatics.gui_backend.app import create_plantmatics_app


def _make_client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> TestClient:
    monkeypatch.setenv("PLANTMATICS_STUDIES_DIR", str(tmp_path / "studies"))
    app = create_plantmatics_app(workspace_root=tmp_path, db_path=tmp_path / "default.sqlite")
    return TestClient(app)


def test_study_slug_collision_crud_and_session_isolation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    client = _make_client(tmp_path, monkeypatch)

    r1 = client.post("/api/v2/projects/create", json={"name": "Quercus Revision", "target_genus": "Quercus"})
    assert r1.status_code == 200
    s1 = r1.json()
    assert s1["study_id"] == "quercus_revision"

    # Creating another study with identical name must auto-suffix instead of overwriting!
    r2 = client.post("/api/v2/projects/create", json={"name": "Quercus Revision", "target_genus": "Quercus"})
    assert r2.status_code == 200
    s2 = r2.json()
    assert s2["study_id"] == "quercus_revision_2"
    assert Path(s1["study_dir"]).is_dir() and Path(s2["study_dir"]).is_dir()

    # Rename study 2
    ren = client.patch(f"/api/v2/projects/{s2['study_id']}", json={"name": "Quercus Piedmont"})
    assert ren.status_code == 200
    assert ren.json()["name"] == "Quercus Piedmont"

    # Duplicate study 1
    dup = client.post(f"/api/v2/projects/{s1['study_id']}/duplicate", json={})
    assert dup.status_code == 200
    s3 = dup.json()
    assert s3["study_id"] != s1["study_id"]
    assert Path(s3["db_path"]).is_file()

    # Session isolation on study activation / deactivation
    client.app.state.morph_session = {"stale": True}
    client.app.state.ecology_session = {"stale": True}
    client.app.state.genomics_session = {"stale": True}
    act = client.post(f"/api/v2/projects/{s1['study_id']}/activate")
    assert act.status_code == 200
    assert getattr(client.app.state, "morph_session", None) is None
    assert getattr(client.app.state, "ecology_session", None) is None
    assert getattr(client.app.state, "genomics_session", None) is None

    # Delete study 3
    dl = client.delete(f"/api/v2/projects/{s3['study_id']}")
    assert dl.status_code == 200 and dl.json()["deleted"] is True
    assert not Path(s3["study_dir"]).exists()


def test_atomic_curatorial_undo_and_organ_hydration(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    client = _make_client(tmp_path, monkeypatch)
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

    # 1. Reassign taxon then undo atomically
    a1 = client.post("/api/v2/curation/action", json={
        "catalogNumber": "NCU000999",
        "action_type": "DETERMINATION_REASSIGN",
        "curator_name": "J. Botanist",
        "previous_value": {"species_standardized": "Packera dubia"},
        "new_value": {"species_standardized": "Packera aurea"},
        "rationale": "Test reassign",
    }).json()
    u1 = client.post(f"/api/v2/curation/undo/{a1['action_id']}").json()
    assert u1["undone"] is True and u1["reverted_action_type"] == "DETERMINATION_REASSIGN"

    # 2. Scale calibration then undo atomically
    a2 = client.post("/api/v2/curation/action", json={
        "catalogNumber": "NCU000999",
        "action_type": "CALIBRATE_SCALE_2CLICK",
        "curator_name": "J. Botanist",
        "previous_value": {"pixels_per_mm": 10.0},
        "new_value": {"pixels_per_mm": 22.5},
        "rationale": "Test caliper",
    }).json()
    u2 = client.post(f"/api/v2/curation/undo/{a2['action_id']}").json()
    assert u2["undone"] is True and u2["mutated_rows"] >= 1

    # 3. Mask QC exclude then undo atomically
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
    assert u3["undone"] is True and u3["mutated_rows"] >= 1

    conn_chk = sqlite3.connect(str(db_p))
    try:
        sp = conn_chk.execute("SELECT species_standardized FROM vouchers WHERE catalogNumber='NCU000999'").fetchone()[0]
        ppm, qc = conn_chk.execute("SELECT pixels_per_mm, efa_qc_pass FROM extracted_leaves WHERE catalogNumber='NCU000999' AND leaf_id=1").fetchone()
        assert sp == "Packera dubia"
        assert pytest.approx(float(ppm), abs=1e-3) == 10.0
        assert int(qc) == 1
    finally:
        conn_chk.close()


def test_import_rocrate_bundle_into_live_study(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    client = _make_client(tmp_path, monkeypatch)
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
    assert imp.status_code == 200
    body = imp.json()
    assert body["rocrate_verification"]["valid"] is True
    assert body["study"]["target_genus"] == "Asplenium"
    assert body["voucher_count"] == 1
    assert body["vouchers"][0]["catalogNumber"] == "US001234"
