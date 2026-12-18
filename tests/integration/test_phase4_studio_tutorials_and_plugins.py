"""Phase 4 verification suite: offline tutorials, 4-Gate sidecar firewall, .pmplugin Hub, and GUI hygiene."""

from __future__ import annotations

from pathlib import Path
import os
import tempfile
import unittest
import zipfile

from fastapi.testclient import TestClient

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.sidecar_plugin_service import (
    build_pmplugin_bundle,
    evaluate_sidecar_four_gate_audit,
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
                self.assertEqual(len(detail["chapters"]), 11)
                self.assertGreaterEqual(len(detail["coach_marks"]), 50)
                self.assertTrue(all(s.get("controls_explained") and s.get("why_it_matters") and s.get("cohort_note") for s in detail["coach_marks"]))
                # Zero pre-baked results: no fabricated pills, masks, or hardcoded pixels_per_mm before live run
                self.assertTrue(all(v["pills"] == [] for v in detail["vouchers"]))
                self.assertTrue(all(v["organ_regions"] == [] for v in detail["vouchers"]))
                self.assertTrue(all(v["pixels_per_mm"] is None for v in detail["vouchers"]))
                img_uri = detail["vouchers"][0]["sheet_image_uri"]
                self.assertTrue(img_uri.startswith("/tutorial_assets/") and img_uri.endswith(".webp"))
                self.assertTrue((PROJECT_ROOT / "gui" / "public" / img_uri.lstrip("/")).is_file())
                seed_res = client.post(f"/api/v2/tutorials/{tid}/seed-db")
                self.assertEqual(seed_res.status_code, 200)
                self.assertEqual(seed_res.json()["seeded_vouchers"], len(detail["vouchers"]))
            tours = client.get("/api/v2/tutorials/screen-tours").json()["screen_tours"]
            self.assertGreaterEqual(len(tours), 10)
            self.assertTrue(all(len(v) >= 3 for v in tours.values()))

            prev_preview = os.environ.get("PLANTMATICS_PREVIEW_DOWNLOADS")
            os.environ["PLANTMATICS_PREVIEW_DOWNLOADS"] = "1"
            try:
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
            finally:
                if prev_preview is None:
                    os.environ.pop("PLANTMATICS_PREVIEW_DOWNLOADS", None)
                else:
                    os.environ["PLANTMATICS_PREVIEW_DOWNLOADS"] = prev_preview

            conn = get_db_connection(db_p)
            try:
                total_v = conn.execute("SELECT COUNT(*) FROM vouchers;").fetchone()[0]
                self.assertGreaterEqual(total_v, 45)
            finally:
                conn.close()

    def test_sidecar_four_gate_rejects_noisy_synthetic_and_signs_valid_pmplugin(self) -> None:
        clean_samples = [{"ground_truth": 2.0 + i * 0.5, "pred_pass1": 2.02 + i * 0.5, "pred_pass2": 1.99 + i * 0.5, "pred_scaled": 2.03 + i * 0.5, "iou": 0.91} for i in range(12)]
        noisy_samples = [{"ground_truth": 2.0 + i * 0.5, "pred_pass1": 8.0 - (i % 4) * 1.9, "pred_pass2": 1.5 + (i % 5) * 1.4, "pred_scaled": 4.2 + (i % 3) * 2.1, "iou": 0.42} for i in range(12)]
        noisy = evaluate_sidecar_four_gate_audit(noisy_samples, trait_name="Permuted Null Trait", bauplan_id="woody_simple_branch", organ_target="acorn_cupule_scale")
        self.assertFalse(noisy["passed_all_gates"])
        self.assertEqual(noisy["verdict"], "REJECTED_FAILED_AUDIT")
        self.assertTrue(any(not g["passed"] for g in noisy["gates"]))

        clean = evaluate_sidecar_four_gate_audit(clean_samples, trait_name="Calibrated Cupule Trait", bauplan_id="woody_simple_branch", organ_target="acorn_cupule_scale")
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

            # Real SQLite voucher corpus + local backbone authorship ingestion in /api/v2/authority/bootstrap
            from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records

            conn = get_db_connection(db_p)
            try:
                herbs = ["NCU", "NY", "GH", "US", "DUKE"]
                sps = [f"Packera sp{i}" for i in range(6)]
                seeded = [
                    {
                        "catalogNumber": f"TRK_{i:03d}",
                        "institutionCode": herbs[i % len(herbs)],
                        "scientificName": sps[i % len(sps)],
                        "species_raw": sps[i % len(sps)],
                        "species_standardized": sps[i % len(sps)],
                        "identifiedBy": "D. K. Trock",
                        "recordedBy": "Collector X",
                        "is_primary_duplicate": 1,
                        "duplicate_count": 1,
                    }
                    for i in range(55)
                ] + [
                    {
                        "catalogNumber": f"UTT_CONF_{i:02d}",
                        "institutionCode": herbs[i % len(herbs)],
                        "scientificName": sps[i % len(sps)],
                        "species_raw": sps[i % len(sps)],
                        "species_standardized": sps[i % len(sps)],
                        "identifiedBy": "L. J. Uttal",
                        "recordedBy": "Collector Y",
                        "exsiccatae_key": f"utt_conf_grp_{i // 2}",
                        "exsiccatae_taxonomic_conflict": 1,
                        "is_primary_duplicate": 1,
                        "duplicate_count": 2,
                    }
                    for i in range(6)
                ]
                seeded.append({
                    "catalogNumber": "FLR_001",
                    "institutionCode": "NCU",
                    "scientificName": "Packera dubia",
                    "species_raw": "Packera dubia",
                    "species_standardized": "Packera dubia",
                    "identifiedBy": "Fuller, J. Brandon",
                    "recordedBy": "Fuller",
                    "is_primary_duplicate": 1,
                    "duplicate_count": 1,
                })
                upsert_vouchers_records(conn, seeded)
                conn.execute(
                    "INSERT OR REPLACE INTO taxon_backbone_profiles(species_standardized, target_genus, accepted_authorship) "
                    "VALUES ('Packera dubia', 'Packera', '(Spreng.) Trock & Mabb.'), "
                    "('Packera aurea', 'Packera', '(L.) Á.Löve & D.Löve'), "
                    "('Packera anonyma', 'Packera', '(Alph.Wood) W.A.Weber & Á.Löve'), "
                    "('Packera obovata', 'Packera', '(Muhl. ex Willd.) W.A.Weber & Á.Löve')"
                )
                conn.commit()
            finally:
                conn.close()

            resp_db = client.post(
                "/api/v2/authority/bootstrap",
                json={
                    "target_genus": "Packera",
                    "active_investigator": "Brandon Fuller",
                    "active_investigator_orcid": "0000-0002-1234-5678",
                    "offline": True,
                    "use_db_corpus": True,
                },
            )
            self.assertEqual(resp_db.status_code, 200, resp_db.text)
            payload_db = resp_db.json()
            self.assertEqual(payload_db["source_info"]["db_vouchers_loaded"], 62)
            db_by_sn = {e["surname"]: e for e in payload_db["entries"]}
            self.assertEqual(db_by_sn["trock"]["tier"], "Tier_1_Gold")
            self.assertEqual(db_by_sn["trock"]["corpus_herbaria_count"], 5)
            self.assertNotIn("uttal", db_by_sn)
            self.assertEqual(db_by_sn["weber"]["tier"], "Tier_1_Gold")
            self.assertEqual(db_by_sn["love"]["tier"], "Tier_1_Gold")
            self.assertEqual(db_by_sn["fuller"]["tier"], "Tier_1b_Author_Hypothesis")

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

    def test_error_code_catalog_middleware_cli_and_redacted_bug_report_bundle(self) -> None:
        from plantmatics.core.errors import format_cli_error_banner, render_error_codes_markdown
        from plantmatics.gui_backend.job_runner import JobManager

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            db_p = tmp_p / "plantmatics.sqlite"
            open_cloned_test_db(db_p)

            # 401 Bearer middleware stamps PM-AUTH-401 while preserving detail
            auth_client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p, api_token="top-secret"))
            r401 = auth_client.get("/api/v2/projects")
            self.assertEqual(r401.status_code, 401)
            self.assertEqual(r401.json()["error_code"], "PM-AUTH-401")
            self.assertIn("Unauthorized", r401.json()["detail"])

            client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p))
            cat = client.get("/api/v2/errors/catalog")
            self.assertEqual(cat.status_code, 200, cat.text)
            cat_json = cat.json()
            self.assertEqual(len(cat_json["domains"]), 12)
            codes = [c["code"] for c in cat_json["codes"]]
            self.assertEqual(len(codes), len(set(codes)))
            self.assertIn("PM-SCOPE-001", codes)
            self.assertIn("PM-GUARD-201", codes)

            # 422 Anti-leakage guardrail -> PM-GUARD-201
            r_guard = client.post(
                "/api/v2/composer/plan",
                json={"target_genus": "Packera", "custom_overrides": {"disable_oof_cv": True}},
            )
            self.assertEqual(r_guard.status_code, 422)
            self.assertEqual(r_guard.json()["error_code"], "PM-GUARD-201")
            self.assertTrue(r_guard.json()["remediation"])

            # 422 PDF policy block -> PM-GUARD-202
            r_pdf = client.post(
                "/api/v2/figures/render-adaptive",
                json={"manifest": {}, "figure_plan": {}, "format": "pdf"},
            )
            self.assertEqual(r_pdf.status_code, 422)
            self.assertEqual(r_pdf.json()["error_code"], "PM-GUARD-202")

            # 404 missing job -> PM-SYS-404
            r404 = client.get("/api/v2/jobs/missing_job_id")
            self.assertEqual(r404.status_code, 404)
            self.assertEqual(r404.json()["error_code"], "PM-SYS-404")

            # 422 malformed schema -> PM-SYS-002
            r_val = client.post("/api/v2/authority/bootstrap", json={})
            self.assertEqual(r_val.status_code, 422)
            self.assertEqual(r_val.json()["error_code"], "PM-SYS-002")

            # CLI error banner formatting & JobManager failure classification
            cli_msg = format_cli_error_banner(RuntimeError("sqlite3 database is locked"), subcommand="synthesis")
            self.assertIn("[PM-SYS-502]", cli_msg)
            self.assertIn("Fix:", cli_msg)

            jm = JobManager(tmp_p, db_path=db_p, executor_fn=lambda _p, _e: (_ for _ in ()).throw(RuntimeError("Rscript failed")))
            rec = jm.submit_job({"modalities": ["genomics"], "focal_taxon": "Packera"})
            import time
            for _ in range(50):
                cur = jm.get_job(rec["job_id"])
                if cur and cur["status"] == "failed":
                    break
                time.sleep(0.02)
            done_job = jm.get_job(rec["job_id"])
            assert done_job is not None
            self.assertEqual(done_job["error_code"], "PM-GENO-501")

            # Redacted bug report preview + diagnostic .zip + GitHub URL allowlist
            dirty_payload = {
                "title": "Crash at /home/alice/Plantmatics/data",
                "summary": "Failed with Bearer my_secret_token_999 and api_key=ghp_1234567890abcdef1234 at 35.1234, -80.5678",
                "steps_to_reproduce": "1. Open /home/alice/secret_vault",
                "selected_error": {
                    "code": "PM-SCOPE-001",
                    "reason": "Invalid Taxonomic Scope",
                    "detail": "Token leaked password=supersecretpass",
                    "remediation": "Use letters only.",
                    "technicalDetails": "POST /api/v2/composer/plan (HTTP 422)",
                    "timestampIso": "2026-12-13T16:00:00Z",
                },
                "study_scope": {"Active Genus": "Packera", "vaultPassphrase": "my-iucn-passphrase", "decimalLatitude": 35.1234},
            }
            prev = client.post("/api/v2/diagnostics/bug-report/preview", json=dirty_payload)
            self.assertEqual(prev.status_code, 200, prev.text)
            prev_md = prev.json()["markdown"]
            for secret in ("my_secret_token_999", "ghp_1234567890abcdef1234", "supersecretpass", "my-iucn-passphrase", "35.1234", "/home/alice"):
                self.assertNotIn(secret, prev_md)
            self.assertIn("[REDACTED_SECRET]", prev_md)
            self.assertIn("[REDACTED_COORDINATES]", prev_md)
            self.assertIn("~", prev_md)
            self.assertTrue(prev.json()["github_issue_url"].startswith("https://github.com/Plantatsrophe/Plantmatics/issues/new?"))

            z_resp = client.post("/api/v2/diagnostics/bug-report/export-zip", json=dirty_payload)
            self.assertEqual(z_resp.status_code, 200, z_resp.text)
            zp = Path(z_resp.json()["zip_path"])
            self.assertTrue(zp.is_file())
            with zipfile.ZipFile(zp, "r") as zf:
                names = set(zf.namelist())
                self.assertEqual(names, {"bug_report.md", "environment_redacted.json", "session_errors_redacted.json", "redaction_manifest.json"})
                all_txt = "\n".join(zf.read(n).decode("utf-8") for n in names)
                for secret in ("my_secret_token_999", "ghp_1234567890abcdef1234", "supersecretpass", "my-iucn-passphrase", "35.1234", "/home/alice"):
                    self.assertNotIn(secret, all_txt)

            # Reject non-GitHub issue URLs with 403 + PM-AUTH-403
            r_bad_url = client.post("/api/v2/diagnostics/bug-report/open-github", json={"github_issue_url": "https://evil.example.com/phish"})
            self.assertEqual(r_bad_url.status_code, 403)
            self.assertEqual(r_bad_url.json()["error_code"], "PM-AUTH-403")

        # docs/ERROR_CODES.md stays bit-exact with single-source Python catalog
        doc_p = PROJECT_ROOT / "docs" / "ERROR_CODES.md"
        self.assertTrue(doc_p.is_file())
        self.assertEqual(doc_p.read_text(encoding="utf-8"), render_error_codes_markdown())


if __name__ == "__main__":
    unittest.main()
