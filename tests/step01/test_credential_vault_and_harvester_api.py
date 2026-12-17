"""Hermetic tests for AES-256-GCM CredentialVault, zero secret leakage, and FastAPI harvester routes."""

from __future__ import annotations

from pathlib import Path
import os
import tempfile
import unittest
from unittest import mock

from fastapi.testclient import TestClient

from plantmatics.core.security.credential_vault import (
    CredentialVault,
    CustomPortalEntry,
    sanitize_secrets_in_text,
)
from plantmatics.gui_backend.app import create_plantmatics_app
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


class TestCredentialVaultAndHarvesterApi(unittest.TestCase):
    """Verify encrypted local API key vault, custom portal persistence, and /api/v2/harvester/* routes."""

    def test_encrypted_vault_zero_plaintext_and_custom_portals(self) -> None:
        clean_env = {k: v for k, v in os.environ.items() if k not in {"BHL_API_KEY", "SPECIESLINK_API_KEY", "TROPICOS_API_KEY"}}
        with mock.patch.dict(os.environ, clean_env, clear=True), tempfile.TemporaryDirectory() as tmp:
            v = CredentialVault(vault_dir=Path(tmp), use_os_keyring=False)
            secret_val = "super-secret-bhl-key-8842"
            st = v.set_credential("bhl", api_key=secret_val)
            self.assertTrue(st.configured)
            self.assertEqual(st.masked_preview, "••••8842")
            self.assertNotIn(secret_val, st.masked_preview)

            # Verify ciphertext on disk never contains plaintext secret
            raw_disk = v.vault_file.read_text(encoding="utf-8")
            self.assertNotIn(secret_val, raw_disk)
            self.assertEqual(v.get_api_key("bhl"), secret_val)

            # Verify secret redaction helper strips secrets cleanly
            redacted = sanitize_secrets_in_text(f"Calling endpoint?apikey={secret_val}&ok=1", vault=v)
            self.assertNotIn(secret_val, redacted)
            self.assertIn("[REDACTED_SECRET]", redacted)

            # Custom herbarium endpoint persistence
            saved = v.upsert_custom_portal(
                CustomPortalEntry(
                    portal_id="ncu_local",
                    name="UNC Custom Symbiota",
                    portal_type="symbiota",
                    base_url="https://sernecportal.org/portal/",
                    region_hint="north_america",
                ),
                token="custom-bearer-secret-99",
            )
            self.assertEqual(saved.base_url, "https://sernecportal.org/portal")
            self.assertEqual(len(v.list_custom_portals()), 1)
            self.assertEqual(v.get_api_key("custom_ncu_local"), "custom-bearer-secret-99")
            self.assertTrue(v.delete_custom_portal("ncu_local"))
            self.assertEqual(len(v.list_custom_portals()), 0)

            st_del = v.delete_credential("bhl")
            self.assertFalse(st_del.configured)
            self.assertIsNone(v.get_api_key("bhl"))

    def test_fastapi_harvester_portals_credentials_custom_and_demo_harvest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            db_p = tmp_p / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            app = create_plantmatics_app(workspace_root=tmp_p, db_path=db_p)
            app.state.credential_vault = CredentialVault(vault_dir=tmp_p / ".vault", use_os_keyring=False)
            client = TestClient(app)

            cat = client.get("/api/v2/harvester/portals")
            self.assertEqual(cat.status_code, 200)
            cdata = cat.json()
            ids = {p["portal_id"] for p in cdata["portals"]}
            self.assertTrue({"gbif", "idigbio", "avh_ala", "symbiota", "naturalis", "dissco", "jacq", "specieslink", "tropicos", "bhl", "gbif_downloads"}.issubset(ids))

            # Smart routing for Brazil recommends free speciesLink & Tropicos without forcing keys
            rt = client.post("/api/v2/harvester/route", json={"geographic_scope": "south_america", "countries": ["BR"], "target_genus": "Begonia"})
            self.assertEqual(rt.status_code, 200)
            self.assertIn("gbif", rt.json()["selected_portals"])
            self.assertIn("specieslink", {r["portal_id"] for r in rt.json()["recommended_optional_keys"]})

            # Save + verify speciesLink key and ensure plaintext is NEVER echoed back
            raw_key = "specieslink-live-secret-5544"
            sv = client.put("/api/v2/harvester/credentials/specieslink", json={"api_key": raw_key})
            self.assertEqual(sv.status_code, 200)
            self.assertNotIn(raw_key, sv.text)
            self.assertEqual(sv.json()["status"]["masked_preview"], "••••5544")

            tv = client.post("/api/v2/harvester/credentials/specieslink/test", json={"offline_format_check": True})
            self.assertEqual(tv.status_code, 200)
            self.assertTrue(tv.json()["ok"])

            # Save custom reusable portal
            cp = client.post(
                "/api/v2/harvester/custom-portals",
                json={"name": "Andean Flora Portal", "portal_type": "symbiota", "base_url": "https://andes.example.org/portal", "region_hint": "south_america"},
            )
            self.assertEqual(cp.status_code, 200)
            self.assertEqual(len(cp.json()["custom_portals"]), 1)

            # Without an active study, /estimate?demo=True refuses synthetic spoofing with HTTP 422
            est_empty = client.post("/api/v2/harvester/estimate", json={"target_genus": "Packera", "geographic_scope": "north_america", "demo": True})
            self.assertEqual(est_empty.status_code, 422)

            # Stage real multi-portal Packera DwC feed (with a cross-portal mirror record) into an active study
            import json
            st_dir = tmp_p / "studies" / "packera_harv_test"
            (st_dir / "data").mkdir(parents=True, exist_ok=True)
            real_feed_src = Path(__file__).resolve().parents[2] / "data" / "tutorial_raw_inputs" / "packera_flatrock" / "portal_harvest_raw.json"
            feed_obj = json.loads(real_feed_src.read_text(encoding="utf-8"))
            recs = list(feed_obj.get("records") or [])
            if recs:
                dup = dict(recs[0])
                dup["portal"] = "symbiota"
                recs.append(dup)
            feed_obj["records"] = recs
            (st_dir / "data" / "portal_harvest_raw.json").write_text(json.dumps(feed_obj), encoding="utf-8")
            app.state.active_study = {"study_id": "packera_harv_test", "study_dir": str(st_dir), "db_path": str(db_p), "target_genus": "Packera"}

            est = client.post("/api/v2/harvester/estimate", json={"target_genus": "Packera", "geographic_scope": "north_america", "demo": True})
            self.assertEqual(est.status_code, 200)
            self.assertGreaterEqual(est.json()["estimated_total_records"], 15)

            run = client.post(
                "/api/v2/harvester/sync-active-study",
                json={"target_genus": "Packera", "geographic_scope": "north_america"},
            )
            self.assertEqual(run.status_code, 200, run.text)
            rdata = run.json()
            self.assertGreaterEqual(rdata["n_unique_vouchers"], 15)
            self.assertGreaterEqual(rdata["dedup_stats"]["merged_by_catalog"] + rdata["dedup_stats"]["merged_by_pid"], 1)

            # Drop-in JSTOR bridge parser
            dr = client.post(
                "/api/v2/harvester/import-dropin",
                json={"jstor_refs": ["10.5555/al.ap.specimen.k000841299"], "offline_demo": True},
            )
            self.assertEqual(dr.status_code, 200)
            self.assertEqual(dr.json()["jstor_parsed"][0]["parsed"], ["K", "K000841299"])
