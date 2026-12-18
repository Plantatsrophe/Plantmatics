"""Phase 5 verification suite: SemVer comparator, version-bump publisher, and in-app Auto-Updater API."""

from __future__ import annotations

import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import shutil
import tempfile
import threading
import time
from typing import Dict
import unittest

from fastapi.testclient import TestClient

from plantmatics.core.config.version import MIN_SHELL_VERSION, PLANTMATICS_VERSION, compare_semver, is_newer_version
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.update_manager import AppUpdateManager
from plantmatics.packaging_tools.release_publisher import (
    build_unified_updater_feed,
    bump_all_version_manifests,
    prepare_release_tag,
)
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _start_update_feed_server(routes: Dict[str, bytes]) -> tuple[ThreadingHTTPServer, str]:
    class _Handler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:  # noqa: N802
            key = self.path.lstrip("/")
            if key not in routes:
                self.send_response(404)
                self.end_headers()
                return
            blob = routes[key]
            self.send_response(200)
            self.send_header("Content-Length", str(len(blob)))
            self.end_headers()
            self.wfile.write(blob)

        def log_message(self, format: str, *args: object) -> None:  # noqa: A002
            return

    server = ThreadingHTTPServer(("127.0.0.1", 0), _Handler)
    port = server.server_address[1]
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, f"http://127.0.0.1:{port}"


class TestPhase5UpdaterAndReleasePush(unittest.TestCase):
    """Verify SemVer release push workflow, unified latest.json feeds, and live in-app Auto-Updater."""

    def test_semver_precedence_and_atomic_manifest_bump(self) -> None:
        self.assertEqual(compare_semver("1.0.0", "1.0.0"), 0)
        self.assertTrue(is_newer_version("1.0.0", "1.0.0-alpha.5"))
        self.assertTrue(is_newer_version("1.0.0-beta.1", "1.0.0-alpha.5"))
        self.assertTrue(is_newer_version("1.0.0-alpha.6", "1.0.0-alpha.5"))
        self.assertTrue(is_newer_version("1.1.0", "1.0.0"))
        self.assertFalse(is_newer_version("1.0.0-alpha.4", "1.0.0-alpha.5"))
        self.assertFalse(is_newer_version("1.0.0-alpha.5", "1.0.0-alpha.5"))

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rel_files = [
                "plantmatics/core/config/version.py",
                "gui/package.json",
                "gui/src-tauri/tauri.conf.json",
                "gui/src-tauri/Cargo.toml",
                "pixi.toml",
                "packaging/manifests/plantmatics_assets_v2.json",
                "packaging/rattler/recipe.yaml",
                "packaging/homebrew/plantmatics.rb",
                "packaging/winget/UNC.Plantmatics.yaml",
                "packaging/containers/plantmatics.def",
            ]
            for rel in rel_files:
                dst = root / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(PROJECT_ROOT / rel, dst)

            changed = bump_all_version_manifests("9.9.0", project_root=root)
            self.assertEqual(set(changed), set(rel_files))
            ver_txt = (root / "plantmatics/core/config/version.py").read_text(encoding="utf-8")
            self.assertIn('PLANTMATICS_VERSION = "9.9.0"', ver_txt)
            self.assertIn(f'MIN_SHELL_VERSION = "{MIN_SHELL_VERSION}"', ver_txt)
            self.assertEqual(json.loads((root / "gui/package.json").read_text(encoding="utf-8"))["version"], "9.9.0")
            self.assertIn('version: "9.9.0"', (root / "packaging/rattler/recipe.yaml").read_text(encoding="utf-8"))
            self.assertIn("PackageVersion: 9.9.0", (root / "packaging/winget/UNC.Plantmatics.yaml").read_text(encoding="utf-8"))
            bump_all_version_manifests("9.9.5", project_root=root, bump_shell=True)
            self.assertIn('MIN_SHELL_VERSION = "9.9.5"', (root / "plantmatics/core/config/version.py").read_text(encoding="utf-8"))
            dry = prepare_release_tag(new_version="9.9.0", notes="Test release", channel="stable", push=True, dry_run=True)
            self.assertTrue(dry["dry_run"] and dry["tag_name"] == "v9.9.0")

    def test_unified_updater_feed_merge_across_os_aliases(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            m1 = tmp_p / "latest-macos-arm64-core.json"
            m2 = tmp_p / "latest-windows-x86_64-core.json"
            m3 = tmp_p / "latest-linux-x86_64-core.json"
            m1.write_text(json.dumps({"platforms": {"macos-arm64": {"url": "https://ex/mac.dmg", "sha256": "a" * 64, "signature": "sig1"}}}), encoding="utf-8")
            m2.write_text(json.dumps({"platforms": {"windows-x86_64": {"url": "https://ex/win.msi", "sha256": "b" * 64, "signature": "sig2"}}}), encoding="utf-8")
            m3.write_text(json.dumps({"platforms": {"linux-x86_64": {"url": "https://ex/lin.AppImage", "sha256": "c" * 64, "signature": "sig3"}}}), encoding="utf-8")

            out = tmp_p / "latest.json"
            feed = build_unified_updater_feed(
                [m1, m2, m3],
                version="1.1.0",
                notes="Added new updates panel.",
                channel="stable",
                output_path=out,
            )
            self.assertTrue(out.is_file())
            self.assertEqual(feed["version"], "1.1.0")
            self.assertEqual(feed["min_shell_version"], MIN_SHELL_VERSION)
            self.assertIn("darwin-aarch64", feed["platforms"])
            self.assertIn("macos-arm64", feed["platforms"])
            self.assertIn("windows-x86_64", feed["platforms"])
            self.assertIn("linux-x86_64", feed["platforms"])

    def test_in_app_updater_preferences_check_download_verify_apply_and_tamper_reject(self) -> None:
        payload = b"PLANTMATICS_9_9_0_SIGNED_UPDATE_BUNDLE_" * 4096
        good_sha = hashlib.sha256(payload).hexdigest()
        routes: Dict[str, bytes] = {"plantmatics-9.9.0-update.tar.gz": payload}
        server, base_url = _start_update_feed_server(routes)
        plat_entry = {
            "url": f"{base_url}/plantmatics-9.9.0-update.tar.gz",
            "sha256": good_sha,
            "size_mb": round(len(payload) / (1024 * 1024), 2),
        }
        routes["latest.json"] = json.dumps({
            "version": "9.9.0",
            "channel": "stable",
            "notes": "Plantmatics 9.9.0 improves vision calibration and adds multi-clade keys.",
            "pub_date": "2026-12-15T12:00:00Z",
            "platforms": {
                k: dict(plat_entry)
                for k in ("linux-x86_64", "linux-aarch64", "darwin-aarch64", "darwin-x86_64", "windows-x86_64")
            },
        }).encode("utf-8")
        routes["tampered.json"] = json.dumps({
            "version": "9.9.1",
            "channel": "beta",
            "notes": "Tampered SHA test",
            "platforms": {
                k: {"url": f"{base_url}/plantmatics-9.9.0-update.tar.gz", "sha256": "0" * 64}
                for k in ("linux-x86_64", "linux-aarch64", "darwin-aarch64", "darwin-x86_64", "windows-x86_64")
            },
        }).encode("utf-8")

        try:
            with tempfile.TemporaryDirectory() as tmp:
                tmp_p = Path(tmp)
                db_p = tmp_p / "plantmatics.sqlite"
                open_cloned_test_db(db_p)
                client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p))

                st0 = client.get("/api/v2/updates/status").json()
                self.assertEqual(st0["current_version"], PLANTMATICS_VERSION)
                self.assertEqual(st0["min_shell_version"], MIN_SHELL_VERSION)
                self.assertEqual(st0["channel"], "stable")
                self.assertTrue(st0["auto_check"])
                self.assertIn("native_release_url", st0)
                self.assertFalse(st0["shell_outdated"])

                # Shell version skew detection + shutdown-for-restart guard (409 without pending handoff)
                os.environ["PLANTMATICS_SHELL_VERSION"] = "1.0.0"
                os.environ["PLANTMATICS_PACKAGE_FORMAT"] = "deb_rpm"
                try:
                    st_skew = client.get("/api/v2/updates/status").json()
                    self.assertEqual(st_skew["shell_version"], "1.0.0")
                    self.assertIn(st_skew["package_format"], {"deb", "rpm", "deb_rpm"})
                    self.assertTrue(st_skew["shell_outdated"])
                finally:
                    os.environ.pop("PLANTMATICS_SHELL_VERSION", None)
                    os.environ.pop("PLANTMATICS_PACKAGE_FORMAT", None)
                self.assertEqual(client.post("/api/v2/updates/shutdown-for-restart").status_code, 409)

                # Update & persist preferences across restarts
                pref_res = client.post(
                    "/api/v2/updates/preferences",
                    json={"channel": "beta", "auto_check": False, "auto_download": False, "feed_url": f"{base_url}/latest.json"},
                )
                self.assertEqual(pref_res.status_code, 200, pref_res.text)
                reloaded = AppUpdateManager(tmp_p).get_status()
                self.assertEqual(reloaded["channel"], "beta")
                self.assertFalse(reloaded["auto_check"])
                self.assertEqual(reloaded["feed_url"], f"{base_url}/latest.json")

                # Check -> detects v9.9.0
                chk = client.post("/api/v2/updates/check").json()
                self.assertTrue(chk["update_available"])
                self.assertEqual(chk["latest_version"], "9.9.0")
                self.assertEqual(chk["state"], "update_available")

                # Download -> verifies SHA-256 -> reaches ready_to_restart
                dl = client.post("/api/v2/updates/download")
                self.assertEqual(dl.status_code, 200, dl.text)
                final_st = dl.json()
                for _ in range(40):
                    final_st = client.get("/api/v2/updates/status").json()
                    if final_st["state"] in {"ready_to_restart", "error"}:
                        break
                    time.sleep(0.05)
                self.assertEqual(final_st["state"], "ready_to_restart", final_st)
                self.assertTrue(final_st["sha256_verified"])
                self.assertTrue(Path(final_st["staged_installer_path"]).is_file())

                # Apply -> writes atomic restart handoff manifest
                applied = client.post("/api/v2/updates/apply").json()
                self.assertTrue(applied["applied_ready"])
                self.assertTrue(applied["restart_required"])
                self.assertTrue(Path(applied["handoff_manifest"]).is_file())

                # Tampered checksum update fails closed into error state
                chk_bad = client.post("/api/v2/updates/check", json={"feed_url": f"{base_url}/tampered.json"}).json()
                self.assertEqual(chk_bad["latest_version"], "9.9.1")
                client.post("/api/v2/updates/download")
                bad_st = {}
                for _ in range(40):
                    bad_st = client.get("/api/v2/updates/status").json()
                    if bad_st["state"] in {"ready_to_restart", "error"}:
                        break
                    time.sleep(0.05)
                self.assertEqual(bad_st["state"], "error")
                self.assertIn("SHA-256 mismatch", bad_st["error_message"])

                # Air-gapped check returns airgapped status with zero outbound traffic
                os.environ["PLANTMATICS_AIRGAPPED"] = "1"
                try:
                    ag = client.post("/api/v2/updates/check").json()
                    self.assertEqual(ag["state"], "airgapped")
                finally:
                    os.environ.pop("PLANTMATICS_AIRGAPPED", None)
        finally:
            server.shutdown()
            server.server_close()

    def test_study_projects_reveal_and_job_cancel_api(self) -> None:
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            tmp_p = Path(tmp)
            db_p = tmp_p / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            os.environ["PLANTMATICS_HEADLESS"] = "1"
            try:
                with TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p)) as client:
                    self.assertEqual(client.get("/api/v2/projects").json()["projects"], [])

                    created = client.post(
                        "/api/v2/projects/create",
                        json={
                            "name": "Appalachian Quercus Study",
                            "target_genus": "Quercus",
                            "bauplan_id": "auto",
                            "evolutionary_mode": "auto",
                            "intake_mode": "hybrid",
                            "local_scan_paths": ["NCU_001.jpg", "NCU_002.jpg"],
                        },
                    )
                    self.assertEqual(created.status_code, 200, created.text)
                    meta = created.json()
                    self.assertEqual(meta["target_genus"], "Quercus")
                    self.assertEqual(meta["bauplan_id"], "woody_simple_branch")
                    self.assertEqual(meta["voucher_count"], 2)
                    self.assertTrue(Path(meta["db_path"]).is_file())
                    self.assertTrue(Path(meta["exports_dir"]).is_dir())

                    listed = client.get("/api/v2/projects").json()["projects"]
                    self.assertEqual(len(listed), 1)
                    self.assertEqual(listed[0]["study_id"], meta["study_id"])

                    rev = client.post("/api/v2/projects/reveal", json={"path": meta["exports_dir"]})
                    self.assertEqual(rev.status_code, 200)
                    self.assertEqual(Path(rev.json()["path"]), Path(meta["exports_dir"]).resolve())

                    job = client.post("/api/v2/jobs", json={"modalities": ["harvest", "vision"], "focal_taxon": "Quercus", "dry_run": True}).json()
                    cancelled = client.post(f"/api/v2/jobs/{job['job_id']}/cancel")
                    self.assertEqual(cancelled.status_code, 200)
                    self.assertIn(cancelled.json()["status"], {"cancelled", "completed"})
            finally:
                os.environ.pop("PLANTMATICS_HEADLESS", None)


if __name__ == "__main__":
    unittest.main()
