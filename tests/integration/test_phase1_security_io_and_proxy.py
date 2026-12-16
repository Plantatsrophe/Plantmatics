"""Integration tests for Phase 1B/1C: OS Credential Vault passphrase, remote media proxy, streamed upload, and updater key gate."""

from __future__ import annotations

from io import BytesIO
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient
from PIL import Image

from plantmatics.core.security.credential_vault import CredentialVault
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.study_hydration import _format_study_image_uri
from plantmatics.packaging_tools.bundle_packager_helpers import build_tauri_flavor_override


def _png_bytes() -> bytes:
    img = Image.new("RGB", (24, 24), color=(42, 128, 88))
    buf = BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()


class TestPhase1SecurityIoAndProxy(unittest.TestCase):
    """Verify OS vault IUCN passphrases, CSP remote media proxy, streamed uploads, and signed updater key gate."""

    def test_iucn_vault_passphrase_roundtrip_and_placeholder_rejection(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "vault.sqlite")
            app.state.credential_vault = CredentialVault(vault_dir=ws / ".vault", use_os_keyring=False)
            client = TestClient(app)

            r0 = client.get("/api/v2/curator/vault-passphrase")
            self.assertEqual(r0.status_code, 200)
            self.assertFalse(r0.json()["configured"])

            # Legacy hardcoded placeholder passphrase must be rejected
            r_bad = client.put("/api/v2/curator/vault-passphrase", json={"passphrase": "HerbariumVault#2027"})
            self.assertEqual(r_bad.status_code, 422)

            r_ok = client.put("/api/v2/curator/vault-passphrase", json={"passphrase": "MyUniqueHerbariumSecret!99"})
            self.assertEqual(r_ok.status_code, 200)
            self.assertTrue(r_ok.json()["configured"])
            self.assertNotIn("MyUniqueHerbariumSecret!99", r_ok.text)

            r_del = client.delete("/api/v2/curator/vault-passphrase")
            self.assertEqual(r_del.status_code, 200)
            self.assertFalse(r_del.json()["configured"])

    def test_remote_media_proxy_ssrf_block_disk_cache_and_uri_rewrite(self) -> None:
        png = _png_bytes()
        rewritten = _format_study_image_uri("https://herbarium.example.org/NCU001.jpg", Path("/tmp"), "s1")
        self.assertTrue(rewritten.startswith("/api/v2/media/remote-proxy?url="))

        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "media.sqlite")
            client = TestClient(app)

            # Reject http:// and localhost SSRF targets
            self.assertEqual(client.get("/api/v2/media/remote-proxy?url=http://example.org/a.jpg").status_code, 422)
            self.assertEqual(client.get("/api/v2/media/remote-proxy?url=https://127.0.0.1/secret.jpg").status_code, 403)

            with patch("plantmatics.gui_backend.routes_security_io._fetch_remote_image_bytes", return_value=(png, "image/png")) as m_fetch:
                r1 = client.get("/api/v2/media/remote-proxy?url=https://images.gbif.org/v1/voucher_01.png")
                self.assertEqual(r1.status_code, 200)
                self.assertEqual(r1.headers.get("X-Plantmatics-Media-Cache"), "MISS")
                self.assertEqual(r1.content, png)
                self.assertEqual(m_fetch.call_count, 1)

                r2 = client.get("/api/v2/media/remote-proxy?url=https://images.gbif.org/v1/voucher_01.png")
                self.assertEqual(r2.status_code, 200)
                self.assertEqual(r2.headers.get("X-Plantmatics-Media-Cache"), "HIT")
                self.assertEqual(m_fetch.call_count, 1)

    def test_streamed_multipart_upload_and_updater_pubkey_gate(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "io.sqlite")
            client = TestClient(app)

            r_up = client.post(
                "/api/v2/io/upload-stream?bucket=scans&filename=sheet_01.png",
                content=_png_bytes(),
                headers={"Content-Type": "application/octet-stream"},
            )
            self.assertEqual(r_up.status_code, 200, r_up.text)
            paths = r_up.json()["paths"]
            self.assertEqual(len(paths), 1)
            self.assertTrue(Path(paths[0]).is_file())

        with patch.dict(os.environ, {"TAURI_UPDATER_PUBKEY": ""}, clear=False):
            with self.assertRaises(ValueError):
                build_tauri_flavor_override("core", "2.0.0", create_updater_artifacts=True)
        with patch.dict(os.environ, {"TAURI_UPDATER_PUBKEY": "dW50cnVzdGVkIGNvbW1lbnQ6IHJlYWwga2V5Cg=="}, clear=False):
            cfg = build_tauri_flavor_override("core", "2.0.0", create_updater_artifacts=True)
            self.assertTrue(cfg["plugins"]["updater"]["active"])


if __name__ == "__main__":
    unittest.main()
