"""Integration tests for verified 1-click Linux native desktop shell (.deb/.rpm) updater via pkexec."""

from __future__ import annotations

import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import subprocess
import tempfile
import threading
import time
from typing import Dict, List, Sequence
import unittest

from fastapi.testclient import TestClient

from plantmatics.core.config.version import MIN_SHELL_VERSION
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.native_shell_updater import NativeShellUpdater, parse_sha256sums_for_asset
from plantmatics.packaging_tools.resumable_downloader import AirGappedNetworkError, ChecksumMismatchError
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _start_release_server(routes: Dict[str, bytes]) -> tuple[ThreadingHTTPServer, str]:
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


class TestNativeShellUpdater(unittest.TestCase):
    """Verify SHA-256 verification, fail-closed tamper rejection, PolicyKit cancel, and pkexec handoff."""

    def test_parse_sha256sums_strict_matching(self) -> None:
        good_hash = "a" * 64
        txt = f"{good_hash}  Plantmatics.Studio_1.2.3_amd64.deb\n{'b' * 64}  Plantmatics.Studio_1.2.3_arm64.deb\n"
        self.assertEqual(parse_sha256sums_for_asset(txt, "Plantmatics.Studio_1.2.3_amd64.deb"), good_hash)
        with self.assertRaises(ChecksumMismatchError):
            parse_sha256sums_for_asset(txt, "Plantmatics.Studio_1.2.3_missing.deb")
        with self.assertRaises(ChecksumMismatchError):
            parse_sha256sums_for_asset("not_hex  Plantmatics.Studio_1.2.3_amd64.deb\n", "Plantmatics.Studio_1.2.3_amd64.deb")

    def test_verified_deb_install_tamper_reject_and_pkexec_cancel(self) -> None:
        deb_bytes = b"!<arch>\nPLANTMATICS_1_2_3_DEB_PAYLOAD" * 2048
        good_sha = hashlib.sha256(deb_bytes).hexdigest()
        asset_name = "Plantmatics.Studio_1.2.3_amd64.deb"
        routes = {
            asset_name: deb_bytes,
            "SHA256SUMS.txt": f"{good_sha}  {asset_name}\n".encode("utf-8"),
        }
        server, base_url = _start_release_server(routes)
        pkg_override = {
            "format": "deb",
            "asset_name": asset_name,
            "installed_shell_version": "1.1.1",
            "cmd_prefix": ["/usr/bin/pkexec", "/usr/bin/apt-get", "install", "-y", "--reinstall"],
        }

        try:
            with tempfile.TemporaryDirectory() as tmp:
                updater = NativeShellUpdater(Path(tmp))
                invoked_cmds: List[List[str]] = []

                def _ok_runner(cmd: Sequence[str]) -> subprocess.CompletedProcess[str]:
                    invoked_cmds.append(list(cmd))
                    staged_tmp = Path(cmd[-1])
                    self.assertTrue(staged_tmp.is_file())
                    self.assertEqual(staged_tmp.stat().st_mode & 0o777, 0o644)
                    return subprocess.CompletedProcess(cmd, 0, stdout="Setting up plantmatics-studio (1.2.3)...\n", stderr="")

                updater.start_install(
                    target_version="1.2.3",
                    release_base_url=base_url,
                    auto_relaunch=False,
                    pkg_info_override=pkg_override,
                    installer_runner=_ok_runner,
                )
                st = {}
                for _ in range(60):
                    st = updater.get_status("1.2.3", "1.2.3")["native_shell_update"]
                    if st["state"] in {"installed", "error", "cancelled"}:
                        break
                    time.sleep(0.05)
                self.assertEqual(st["state"], "installed", st)
                self.assertTrue(st["sha256_verified"])
                self.assertEqual(len(invoked_cmds), 1)
                self.assertEqual(invoked_cmds[0][:5], pkg_override["cmd_prefix"])
                # Verify /tmp staged copy is always cleaned up after install
                self.assertFalse(Path(invoked_cmds[0][-1]).exists())

                # PolicyKit cancel (exit code 126) maps cleanly to cancelled state
                def _cancel_runner(cmd: Sequence[str]) -> subprocess.CompletedProcess[str]:
                    return subprocess.CompletedProcess(cmd, 126, stdout="", stderr="Error executing command as another user: Request dismissed")

                updater2 = NativeShellUpdater(Path(tmp) / "cancel_ws")
                updater2.start_install(
                    target_version="1.2.3",
                    release_base_url=base_url,
                    auto_relaunch=False,
                    pkg_info_override=pkg_override,
                    installer_runner=_cancel_runner,
                )
                st_c = {}
                for _ in range(60):
                    st_c = updater2.get_status("1.2.3", "1.2.3")["native_shell_update"]
                    if st_c["state"] in {"installed", "error", "cancelled"}:
                        break
                    time.sleep(0.05)
                self.assertEqual(st_c["state"], "cancelled", st_c)

                # Tampered checksum fails closed and NEVER invokes pkexec
                routes["SHA256SUMS.txt"] = f"{'0' * 64}  {asset_name}\n".encode("utf-8")
                pkexec_called = False

                def _never_runner(cmd: Sequence[str]) -> subprocess.CompletedProcess[str]:
                    nonlocal pkexec_called
                    pkexec_called = True
                    return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

                updater3 = NativeShellUpdater(Path(tmp) / "tamper_ws")
                updater3.start_install(
                    target_version="1.2.3",
                    release_base_url=base_url,
                    auto_relaunch=False,
                    pkg_info_override=pkg_override,
                    installer_runner=_never_runner,
                )
                st_t = {}
                for _ in range(60):
                    st_t = updater3.get_status("1.2.3", "1.2.3")["native_shell_update"]
                    if st_t["state"] in {"installed", "error", "cancelled"}:
                        break
                    time.sleep(0.05)
                self.assertEqual(st_t["state"], "error", st_t)
                self.assertFalse(pkexec_called, "pkexec must NEVER run when SHA-256 verification fails")

                # Airgapped mode + untrusted URL rejection via FastAPI endpoint
                db_p = Path(tmp) / "api.sqlite"
                open_cloned_test_db(db_p)
                client = TestClient(create_plantmatics_app(workspace_root=Path(tmp) / "api_ws", db_path=db_p))
                bad_url = client.post("/api/v2/updates/install-native-shell", json={"target_version": "1.2.3", "release_base_url": "https://evil.example.com/"})
                self.assertEqual(bad_url.status_code, 422)
                os.environ["PLANTMATICS_AIRGAPPED"] = "1"
                try:
                    with self.assertRaises(AirGappedNetworkError):
                        updater3.start_install(target_version="1.2.3", release_base_url=base_url, pkg_info_override=pkg_override)
                    ag_res = client.post("/api/v2/updates/install-native-shell", json={"target_version": "1.2.3"})
                    self.assertEqual(ag_res.status_code, 503)
                finally:
                    os.environ.pop("PLANTMATICS_AIRGAPPED", None)
        finally:
            server.shutdown()
            server.server_close()

    def test_smart_min_shell_version_skips_nag_on_app_only_and_flags_shell_bump(self) -> None:
        plat_entry = {"url": "http://127.0.0.1:9/app.tar.gz", "sha256": "a" * 64, "size_mb": 26.0}
        platforms = {k: dict(plat_entry) for k in ("linux-x86_64", "linux-aarch64", "darwin-aarch64", "darwin-x86_64", "windows-x86_64")}
        routes = {
            "app_only.json": json.dumps({
                "version": "9.9.0", "channel": "stable", "min_shell_version": MIN_SHELL_VERSION,
                "notes": "App-only update.", "platforms": platforms,
            }).encode("utf-8"),
            "shell_bump.json": json.dumps({
                "version": "9.9.5", "channel": "stable", "min_shell_version": "9.9.5",
                "notes": "Shell runtime bump.", "platforms": platforms,
            }).encode("utf-8"),
        }
        server, base_url = _start_release_server(routes)
        try:
            with tempfile.TemporaryDirectory() as tmp:
                tmp_p = Path(tmp)
                db_p = tmp_p / "smart_shell.sqlite"
                open_cloned_test_db(db_p)
                client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p))
                os.environ["PLANTMATICS_SHELL_VERSION"] = MIN_SHELL_VERSION
                try:
                    st_app = client.post("/api/v2/updates/check", json={"feed_url": f"{base_url}/app_only.json"}).json()
                    self.assertTrue(st_app["update_available"])
                    self.assertEqual(st_app["min_shell_version"], MIN_SHELL_VERSION)
                    self.assertFalse(st_app["shell_outdated"])
                    self.assertFalse(st_app["shell_update_required"])

                    st_shell = client.post("/api/v2/updates/check", json={"feed_url": f"{base_url}/shell_bump.json"}).json()
                    self.assertTrue(st_shell["update_available"])
                    self.assertEqual(st_shell["min_shell_version"], "9.9.5")
                    self.assertTrue(st_shell["shell_outdated"])
                    self.assertTrue(st_shell["shell_update_required"])
                finally:
                    os.environ.pop("PLANTMATICS_SHELL_VERSION", None)
        finally:
            server.shutdown()
            server.server_close()


if __name__ == "__main__":
    unittest.main()
