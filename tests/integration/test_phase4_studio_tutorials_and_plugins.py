"""Phase 4 verification suite: offline tutorials, 4-Gate sidecar firewall, .pmplugin Hub, and GUI hygiene."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest
import zipfile

from fastapi.testclient import TestClient

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.sidecar_plugin_service import (
    build_pmplugin_bundle,
    evaluate_sidecar_four_gate_audit,
    generate_sidecar_benchmark_samples,
    inspect_pmplugin_bundle,
)
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class TestPhase4StudioTutorialsAndPlugins(unittest.TestCase):
    """Verify Phase 4 offline tutorials, 4-Gate sidecar rejection, .pmplugin signing, and GUI ceilings."""

    def test_three_offline_sandbox_tutorials_and_sqlite_seeding(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            db_p = Path(tmp) / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            client = TestClient(create_plantmatics_app(workspace_root=Path(tmp), db_path=db_p))

            tuts = client.get("/api/v2/tutorials").json()["tutorials"]
            ids = {t["tutorial_id"] for t in tuts}
            self.assertEqual(ids, {"packera_flatrock", "quercus_syngameon", "asplenium_polyploid"})

            for tid in ("packera_flatrock", "quercus_syngameon", "asplenium_polyploid"):
                detail = client.get(f"/api/v2/tutorials/{tid}").json()
                self.assertGreaterEqual(len(detail["vouchers"]), 15)
                self.assertEqual(len(detail["coach_marks"]), 6)
                img_uri = detail["vouchers"][0]["sheet_image_uri"]
                self.assertTrue(img_uri.startswith("/tutorial_assets/") and img_uri.endswith(".webp"))
                self.assertTrue((PROJECT_ROOT / "gui" / "public" / img_uri.lstrip("/")).is_file())
                seed_res = client.post(f"/api/v2/tutorials/{tid}/seed-db")
                self.assertEqual(seed_res.status_code, 200)
                self.assertEqual(seed_res.json()["seeded_vouchers"], len(detail["vouchers"]))

            dl_list = client.get("/api/v2/downloads").json()["assets"]
            self.assertGreaterEqual(len(dl_list), 8)
            dl_start = client.post("/api/v2/downloads/start", json={"asset_id": "global_tdwg_climate_index"}).json()
            self.assertIn(dl_start["status"], ("downloading", "verifying", "installed"))
            dl_pause = client.post("/api/v2/downloads/global_tdwg_climate_index/pause").json()
            self.assertIn(dl_pause["status"], ("paused", "verifying", "installed"))

            inst_status = client.get("/api/v2/install/status").json()
            self.assertEqual(inst_status["default_profile"], "full")
            self.assertEqual(inst_status["total_count"], 8)
            self.assertTrue(bool(inst_status["hardware_label"]))

            batch = client.post("/api/v2/install/start-batch", json={"profile": "full"}).json()
            self.assertEqual(batch["selected_profile"], "full")
            self.assertGreaterEqual(batch["active_downloads"] + batch["installed_count"], 8)

            done = client.post("/api/v2/install/complete").json()
            self.assertTrue(done["setup_completed"])

            conn = get_db_connection(db_p)
            try:
                total_v = conn.execute("SELECT COUNT(*) FROM vouchers;").fetchone()[0]
                self.assertGreaterEqual(total_v, 45)
            finally:
                conn.close()

    def test_sidecar_four_gate_rejects_noisy_synthetic_and_signs_valid_pmplugin(self) -> None:
        noisy = evaluate_sidecar_four_gate_audit(
            generate_sidecar_benchmark_samples(noisy=True),
            trait_name="Noisy Synthetic Trait",
            bauplan_id="woody_simple_branch",
            organ_target="acorn_cupule_scale",
        )
        self.assertFalse(noisy["passed_all_gates"])
        self.assertEqual(noisy["verdict"], "REJECTED_FAILED_AUDIT")
        self.assertTrue(any(not g["passed"] for g in noisy["gates"]))

        clean = evaluate_sidecar_four_gate_audit(
            generate_sidecar_benchmark_samples(noisy=False),
            trait_name="Calibrated Cupule Trait",
            bauplan_id="woody_simple_branch",
            organ_target="acorn_cupule_scale",
        )
        self.assertTrue(clean["passed_all_gates"])
        self.assertEqual(clean["verdict"], "APPROVED_FOR_PMPLUGIN")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            db_p = tmp_p / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p))

            # API must block packaging a failed audit with HTTP 422
            bad_pkg = client.post(
                "/api/v2/plugins/build",
                json={
                    "output_plugin_path": str(tmp_p / "bad.pmplugin"),
                    "plugin_id": "bad_noisy_pack",
                    "display_name": "Bad Noisy Pack",
                    "bauplan_id": "woody_simple_branch",
                    "organ_target": "acorn_cupule_scale",
                    "author_name": "Tester",
                    "audit_scorecard": noisy,
                },
            )
            self.assertEqual(bad_pkg.status_code, 422)

            # Direct helper also raises ValueError
            with self.assertRaises(ValueError):
                build_pmplugin_bundle(
                    tmp_p / "bad2.pmplugin",
                    plugin_id="bad2",
                    display_name="Bad 2",
                    bauplan_id="woody_simple_branch",
                    organ_target="acorn_cupule_scale",
                    author_name="Tester",
                    author_orcid=None,
                    audit_scorecard=noisy,
                )

            good_path = tmp_p / "quercus_cupule.pmplugin"
            ok_pkg = client.post(
                "/api/v2/plugins/build",
                json={
                    "output_plugin_path": str(good_path),
                    "plugin_id": "quercus_cupule_v2",
                    "display_name": "Quercus Cupule Verified",
                    "bauplan_id": "woody_simple_branch",
                    "organ_target": "acorn_cupule_scale",
                    "author_name": "Brandon Fuller",
                    "author_orcid": "0000-0002-1234-5678",
                    "audit_scorecard": clean,
                },
            )
            self.assertEqual(ok_pkg.status_code, 200, ok_pkg.text)
            insp = client.post("/api/v2/plugins/inspect", json={"bundle_path": str(good_path)}).json()
            self.assertTrue(insp["valid"])

            # Tamper detection on .pmplugin archive
            tampered = tmp_p / "tampered.pmplugin"
            with zipfile.ZipFile(good_path, "r") as src, zipfile.ZipFile(tampered, "w") as dst:
                for info in src.infolist():
                    data = src.read(info.filename)
                    if info.filename == "bauplan_profile.json":
                        data = data + b"\n "
                    dst.writestr(info, data)
            self.assertFalse(inspect_pmplugin_bundle(tampered)["valid"])

            hub = client.get("/api/v2/plugins/hub").json()["plugins"]
            self.assertGreaterEqual(len(hub), 4)
            self.assertTrue(all(p["four_gate_verified"] for p in hub))

    def test_authority_wizard_bootstrap_and_gui_source_line_ceilings(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            db_p = Path(tmp) / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            client = TestClient(create_plantmatics_app(workspace_root=Path(tmp), db_path=db_p))

            resp = client.post(
                "/api/v2/authority/bootstrap",
                json={
                    "target_genus": "Packera",
                    "active_investigator": "Brandon Fuller",
                    "active_investigator_orcid": "0000-0002-1234-5678",
                    "ipni_authors": ["Trock", "Barkley"],
                    "determiner_counts": {"Brandon Fuller": 20, "D. Trock": 25},
                    "offline": True,
                },
            )
            self.assertEqual(resp.status_code, 200, resp.text)
            entries = resp.json()["entries"]
            by_sn = {e["surname"]: e for e in entries}
            self.assertEqual(by_sn["fuller"]["tier"], "Tier_1b_Author_Hypothesis")
            self.assertEqual(by_sn["fuller"]["prior_weight"], 0.75)

        gui_root = PROJECT_ROOT / "gui"
        src_files = [
            *(gui_root / "src").rglob("*.ts"),
            *(gui_root / "src").rglob("*.tsx"),
            *(gui_root / "src").rglob("*.css"),
            *(gui_root / "src-tauri" / "src").rglob("*.rs"),
            *(gui_root / "e2e").rglob("*.ts"),
        ]
        self.assertGreaterEqual(len(src_files), 15)
        oversized = [
            f"{p.relative_to(PROJECT_ROOT)} ({len(p.read_text(encoding='utf-8').splitlines())} lines)"
            for p in src_files
            if len(p.read_text(encoding="utf-8").splitlines()) >= 500
        ]
        self.assertEqual(oversized, [], f"GUI source files must stay < 500 lines: {oversized}")


if __name__ == "__main__":
    unittest.main()
