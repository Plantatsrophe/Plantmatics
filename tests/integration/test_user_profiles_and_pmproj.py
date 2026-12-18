"""Integration tests for offline researcher profiles, per-user isolation, and `.pmproj` project images."""

from __future__ import annotations

import json
import os
from pathlib import Path
import tempfile
import unittest
import zipfile

from fastapi.testclient import TestClient

from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.user_workspace_context import USER_TOKEN_HEADER
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _hdr(token: str) -> dict[str, str]:
    return {USER_TOKEN_HEADER: token}


class TestUserProfilesAndPmproj(unittest.TestCase):
    """Verify multi-researcher isolation, legacy migration, project state, and `.pmproj` round-trip."""

    def test_multi_user_isolation_legacy_migration_and_account_lifecycle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp)
            db_p = ws / "data" / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            app = create_plantmatics_app(workspace_root=ws, db_path=db_p)
            client = TestClient(app)

            # Create a pre-upgrade legacy study before any researcher profile exists
            st0 = client.get("/api/v2/auth/status").json()
            self.assertFalse(st0["has_users"])
            legacy = client.post(
                "/api/v2/projects/create",
                json={"name": "Legacy Packera Study", "target_genus": "Packera"},
            )
            self.assertEqual(legacy.status_code, 200, legacy.text)
            st1 = client.get("/api/v2/auth/status").json()
            self.assertEqual(st1["legacy_studies_count"], 1)

            # Register Researcher A (Alice) with legacy migration + stay_signed_in
            reg_a = client.post(
                "/api/v2/auth/register",
                json={
                    "username": "alice",
                    "password": "alice-password-1",
                    "display_name": "Dr. Alice Botanist",
                    "curator_orcid": "0000-0001-2345-6789",
                    "herbarium_header": "NCU Herbarium",
                    "stay_signed_in": True,
                    "migrate_existing_studies": True,
                },
            )
            self.assertEqual(reg_a.status_code, 200, reg_a.text)
            body_a = reg_a.json()
            tok_a = body_a["token"]
            self.assertEqual(body_a["migrated_studies"], 1)

            # Unauthenticated access is now fail-closed (401 PM-AUTH-402)
            unauth = client.get("/api/v2/projects")
            self.assertEqual(unauth.status_code, 401)
            self.assertEqual(unauth.json()["error_code"], "PM-AUTH-402")

            # Alice sees her migrated study and stores a private API key in her isolated vault
            projs_a = client.get("/api/v2/projects", headers=_hdr(tok_a)).json()["projects"]
            self.assertEqual(len(projs_a), 1)
            self.assertEqual(projs_a[0]["name"], "Legacy Packera Study")
            alice_sid = projs_a[0]["study_id"]

            cred_a = client.put(
                "/api/v2/harvester/credentials/specieslink",
                headers=_hdr(tok_a),
                json={"api_key": "ALICE-SECRET-KEY-9999"},
            )
            self.assertEqual(cred_a.status_code, 200, cred_a.text)
            self.assertTrue(cred_a.json()["status"]["configured"])

            # Alice launches a dry-run job
            job_a = client.post(
                "/api/v2/jobs",
                headers=_hdr(tok_a),
                json={"modalities": ["vision"], "focal_taxon": "Packera", "dry_run": True},
            )
            self.assertEqual(job_a.status_code, 200)
            job_a_id = job_a.json()["job_id"]

            # Register Researcher B (Bob) on the same shared workstation
            reg_b = client.post(
                "/api/v2/auth/register",
                json={
                    "username": "bob",
                    "password": "bob-password-2",
                    "display_name": "Dr. Bob Fern",
                    "stay_signed_in": False,
                },
            )
            self.assertEqual(reg_b.status_code, 200, reg_b.text)
            tok_b = reg_b.json()["token"]

            # Strict cross-user isolation: Bob CANNOT see Alice's studies, API keys, or jobs
            projs_b = client.get("/api/v2/projects", headers=_hdr(tok_b)).json()["projects"]
            self.assertEqual(projs_b, [])
            self.assertEqual(client.post(f"/api/v2/projects/{alice_sid}/activate", headers=_hdr(tok_b)).status_code, 404)
            bob_cred_chk = client.post(
                "/api/v2/harvester/credentials/specieslink/test",
                headers=_hdr(tok_b),
                json={"offline_format_check": True},
            ).json()
            self.assertFalse(bob_cred_chk["ok"])
            self.assertFalse(bob_cred_chk["status"]["configured"])
            alice_cred_chk = client.post(
                "/api/v2/harvester/credentials/specieslink/test",
                headers=_hdr(tok_a),
                json={"offline_format_check": True},
            ).json()
            self.assertTrue(alice_cred_chk["ok"])
            self.assertTrue(alice_cred_chk["status"]["configured"])
            self.assertEqual(client.get(f"/api/v2/jobs/{job_a_id}", headers=_hdr(tok_b)).status_code, 404)
            self.assertEqual(client.get("/api/v2/jobs", headers=_hdr(tok_b)).json()["jobs"], [])

            # Wrong password rejected; password change & logout revoke tokens cleanly
            bad_login = client.post("/api/v2/auth/login", json={"username": "bob", "password": "wrong"})
            self.assertEqual(bad_login.status_code, 401)
            cp = client.post(
                "/api/v2/auth/change-password",
                headers=_hdr(tok_b),
                json={"current_password": "bob-password-2", "new_password": "bob-new-password-3"},
            )
            self.assertEqual(cp.status_code, 200)
            self.assertEqual(
                client.post("/api/v2/auth/login", json={"username": "bob", "password": "bob-new-password-3"}).status_code,
                200,
            )
            client.post("/api/v2/auth/logout", headers=_hdr(tok_b))
            self.assertEqual(client.get("/api/v2/projects", headers=_hdr(tok_b)).status_code, 401)

            # Bob deletes his own account cleanly; Alice remains intact
            tok_b2 = client.post(
                "/api/v2/auth/login", json={"username": "bob", "password": "bob-new-password-3"}
            ).json()["token"]
            del_b = client.post(
                "/api/v2/auth/delete-account",
                headers=_hdr(tok_b2),
                json={"current_password": "bob-new-password-3"},
            )
            self.assertEqual(del_b.status_code, 200)
            self.assertEqual(len(client.get("/api/v2/auth/status").json()["profiles"]), 1)
            self.assertEqual(len(client.get("/api/v2/projects", headers=_hdr(tok_a)).json()["projects"]), 1)

    def test_project_state_save_restore_and_pmproj_roundtrip_with_tamper_rejection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp)
            db_p = ws / "data" / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            app = create_plantmatics_app(workspace_root=ws, db_path=db_p)
            client = TestClient(app)

            tok_a = client.post(
                "/api/v2/auth/register",
                json={"username": "curator_a", "password": "pass-a-1234", "display_name": "Curator A"},
            ).json()["token"]
            tok_b = client.post(
                "/api/v2/auth/register",
                json={"username": "curator_b", "password": "pass-b-1234", "display_name": "Curator B"},
            ).json()["token"]

            # Create study + stage an external trait CSV file
            ext_csv = ws / "external_bench_traits.csv"
            ext_csv.write_text("catalogNumber,species_standardized,blade_length_cm\nNCU001,Packera anonyma,6.4\n", encoding="utf-8")
            created = client.post(
                "/api/v2/projects/create",
                headers=_hdr(tok_a),
                json={"name": "Appalachian Packera Revision", "target_genus": "Packera"},
            ).json()
            sid = created["study_id"]

            # Save rich ready-to-run project state (workflow toggles, lab plans, colors, authority roster)
            saved_payload = {
                "modalities": ["vision", "morphometrics", "ecology", "synthesis"],
                "custom_alpha": "0.01",
                "bench_csv": str(ext_csv),
                "active_workspace": "triage_maps",
                "selected_catalog": "NCU001",
                "taxon_color_overrides": {"Packera anonyma": "#E11D48"},
                "authority_roster": {"entries": [{"surname": "Weakley", "tier": "Tier_1_Gold"}]},
                "morph_session": {
                    "profile": {"files": [{"path": str(ext_csv), "filename": "external_bench_traits.csv"}]},
                    "plan": {"selected_analyses": ["efa_closed_outline", "oof_cda"], "n_selected": 2, "n_total": 22},
                },
                "ecology_session": {
                    "plan": {"selected_analyses": ["spatial_rf_sdm"], "n_selected": 1, "n_total": 20},
                },
                "publication_prefs": {"key_style": "phytokeys", "dwc_portal": "specify7", "slip_batch": "types"},
            }
            put_res = client.put(f"/api/v2/projects/{sid}/state", headers=_hdr(tok_a), json={"state": saved_payload})
            self.assertEqual(put_res.status_code, 200, put_res.text)

            # Re-activating restores full project state & compiled plans with study-staged inputs
            act_res = client.post(f"/api/v2/projects/{sid}/activate", headers=_hdr(tok_a)).json()
            ps = act_res["project_state"]
            self.assertEqual(ps["modalities"], ["vision", "morphometrics", "ecology", "synthesis"])
            self.assertEqual(ps["custom_alpha"], "0.01")
            self.assertEqual(ps["taxon_color_overrides"]["Packera anonyma"], "#E11D48")
            self.assertTrue(Path(ps["bench_csv"]).is_file())
            self.assertIn("inputs", ps["bench_csv"])

            # Export portable .pmproj archive
            pmproj_out = ws / "portable_packera.pmproj"
            exp = client.post(
                f"/api/v2/projects/{sid}/export-pmproj",
                headers=_hdr(tok_a),
                json={"output_path": str(pmproj_out)},
            )
            self.assertEqual(exp.status_code, 200, exp.text)
            self.assertTrue(pmproj_out.is_file())

            # Remove original external CSV to prove the .pmproj is 100% self-contained!
            ext_csv.unlink()

            # Researcher B imports the .pmproj into their own isolated workspace
            imp = client.post(
                "/api/v2/projects/import-pmproj",
                headers=_hdr(tok_b),
                json={"pmproj_path": str(pmproj_out), "activate": True},
            )
            self.assertEqual(imp.status_code, 200, imp.text)
            imp_body = imp.json()
            self.assertEqual(imp_body["project_state"]["modalities"], ["vision", "morphometrics", "ecology", "synthesis"])
            self.assertEqual(imp_body["project_state"]["custom_alpha"], "0.01")
            self.assertEqual(imp_body["project_state"]["publication_prefs"]["key_style"], "phytokeys")
            self.assertTrue(Path(imp_body["project_state"]["bench_csv"]).is_file())

            # Tampered .pmproj must fail SHA-256 verification closed
            tampered = ws / "tampered.pmproj"
            with zipfile.ZipFile(pmproj_out, "r") as zin, zipfile.ZipFile(tampered, "w") as zout:
                for info in zin.infolist():
                    raw = zin.read(info.filename)
                    if info.filename == "study.json":
                        raw = raw + b" "
                    zout.writestr(info, raw)
            bad_imp = client.post(
                "/api/v2/projects/import-pmproj",
                headers=_hdr(tok_b),
                json={"pmproj_path": str(tampered), "activate": False},
            )
            self.assertEqual(bad_imp.status_code, 422)
            self.assertIn("SHA-256", bad_imp.text)


if __name__ == "__main__":
    unittest.main()
