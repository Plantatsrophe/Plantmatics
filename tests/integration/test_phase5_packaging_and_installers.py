"""Phase 5 verification suite: dual-flavor installers, HTTP Range resume, air-gapped cold boot, and CI specs."""

from __future__ import annotations

import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import plistlib
import shutil
import subprocess
import tarfile
import tempfile
import threading
import tomllib
from typing import Dict
import unittest

import yaml

from plantmatics.packaging_tools.bundle_packager import package_installer_bundle
from plantmatics.packaging_tools.cold_boot_smoke import run_cold_boot_smoke
from plantmatics.packaging_tools.resumable_downloader import (
    AirGappedNetworkError,
    ChecksumMismatchError,
    compute_file_sha256,
    download_asset_resumable,
    download_assets_parallel,
    load_asset_manifest,
    resolve_offline_asset_file,
)

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _start_range_http_server(payloads: Dict[str, bytes]) -> tuple[ThreadingHTTPServer, str, threading.Thread]:
    class _RangeHandler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:  # noqa: N802
            key = self.path.lstrip("/")
            if key not in payloads:
                self.send_response(404)
                self.end_headers()
                return
            blob = payloads[key]
            total = len(blob)
            rng = self.headers.get("Range")
            if rng and rng.startswith("bytes="):
                start_s = rng.split("=", 1)[1].split("-", 1)[0].strip()
                start = int(start_s) if start_s.isdigit() else 0
                if start >= total:
                    self.send_response(416)
                    self.send_header("Content-Range", f"bytes */{total}")
                    self.end_headers()
                    return
                part = blob[start:]
                self.send_response(206)
                self.send_header("Content-Range", f"bytes {start}-{total - 1}/{total}")
                self.send_header("Content-Length", str(len(part)))
                self.end_headers()
                self.wfile.write(part)
                return
            self.send_response(200)
            self.send_header("Content-Length", str(total))
            self.end_headers()
            self.wfile.write(blob)

        def log_message(self, format: str, *args: object) -> None:  # noqa: A002
            return

    server = ThreadingHTTPServer(("127.0.0.1", 0), _RangeHandler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    return server, f"http://127.0.0.1:{port}", thread


class TestPhase5PackagingAndInstallers(unittest.TestCase):
    """Verify Phase 5 relocatable runtime specs, resumable SHA-256 downloads, dual flavors, and cold boot."""

    def test_canonical_asset_manifest_and_regional_packs(self) -> None:
        manifest = load_asset_manifest()
        self.assertEqual(manifest["default_install_profile"], "full")
        self.assertEqual(manifest["license"], "AGPL-3.0-only")
        self.assertEqual(set(manifest["flavors"].keys()), {"core", "offline"})
        self.assertFalse(manifest["flavors"]["core"]["includes_embedded_models"])
        self.assertTrue(manifest["flavors"]["offline"]["includes_embedded_models"])

        assets = manifest["assets"]
        self.assertEqual(len(assets), 8)
        self.assertEqual(sum(1 for a in assets if a["core_required"]), 3)
        for a in assets:
            self.assertEqual(len(a["sha256"]), 64)
            self.assertTrue(all(c in "0123456789abcdef" for c in a["sha256"].lower()))
            self.assertGreaterEqual(len(a["download_urls"]), 2)
            self.assertTrue(all(u.startswith("https://") for u in a["download_urls"]))
            expected_lic = "DINOv3-License" if a["asset_id"] == "lm3_ruler_scale_solver" else "AGPL-3.0-only"
            self.assertEqual(a["license"], expected_lic)

        regions = {p["region_code"] for p in manifest["regional_data_packs"]}
        self.assertTrue({"CONUS", "NEOTROPICS", "AUSTRALASIA"}.issubset(regions))

    def test_resumable_http_range_pause_resume_tamper_airgap_and_parallel_parity(self) -> None:
        blob_a = b"PLANTMATICS_ONNX_PAYLOAD_ALPHA_" * 2048
        blob_b = b"PLANTMATICS_ONNX_PAYLOAD_BETA__" * 1536
        blob_c = b"PLANTMATICS_BACKBONE_GAMMA_____" * 1024
        sha_a = hashlib.sha256(blob_a).hexdigest()
        sha_b = hashlib.sha256(blob_b).hexdigest()
        sha_c = hashlib.sha256(blob_c).hexdigest()

        server, base_url, _ = _start_range_http_server({"a.onnx": blob_a, "b.onnx": blob_b, "c.json": blob_c})
        prev_no_proxy = os.environ.get("NO_PROXY")
        os.environ["NO_PROXY"] = "127.0.0.1,localhost"
        try:
            with tempfile.TemporaryDirectory() as tmp:
                tmp_p = Path(tmp)
                dest_a = tmp_p / "models" / "a.onnx"

                # Pause mid-transfer after first 8 KB chunk, then resume via HTTP 206 Partial Content
                pause_ev = threading.Event()
                def _pause_after_first(done_b: int, _total_b: int, _mbps: float) -> None:
                    if done_b >= 8192:
                        pause_ev.set()

                paused = download_asset_resumable(
                    asset_id="test_a",
                    urls=[f"{base_url}/a.onnx"],
                    dest_path=dest_a,
                    expected_sha256=sha_a,
                    chunk_bytes=8192,
                    pause_event=pause_ev,
                    progress_cb=_pause_after_first,
                )
                self.assertEqual(paused["status"], "paused")
                self.assertGreaterEqual(paused["bytes_downloaded"], 8192)
                self.assertLess(paused["bytes_downloaded"], len(blob_a))
                self.assertTrue(Path(paused["part_path"]).is_file())

                resumed = download_asset_resumable(
                    asset_id="test_a",
                    urls=[f"{base_url}/a.onnx"],
                    dest_path=dest_a,
                    expected_sha256=sha_a,
                    chunk_bytes=8192,
                )
                self.assertEqual(resumed["status"], "installed")
                self.assertEqual(resumed["resumed_from_bytes"], paused["bytes_downloaded"])
                self.assertTrue(resumed["sha256_verified"])
                self.assertEqual(dest_a.read_bytes(), blob_a)

                # Tampered checksum fails closed and deletes corrupt .part file
                bad_dest = tmp_p / "models" / "bad.onnx"
                with self.assertRaises(ChecksumMismatchError):
                    download_asset_resumable(
                        asset_id="bad_asset",
                        urls=[f"{base_url}/b.onnx"],
                        dest_path=bad_dest,
                        expected_sha256="0" * 64,
                    )
                self.assertFalse(bad_dest.exists())
                self.assertFalse((bad_dest.parent / f"{bad_dest.name}.part").exists())

                # Air-gapped enforcement blocks outbound HTTP
                os.environ["PLANTMATICS_AIRGAPPED"] = "1"
                try:
                    with self.assertRaises(AirGappedNetworkError):
                        download_asset_resumable(
                            asset_id="blocked_asset",
                            urls=[f"{base_url}/c.json"],
                            dest_path=tmp_p / "blocked.json",
                        )
                finally:
                    os.environ.pop("PLANTMATICS_AIRGAPPED", None)

                # 1-vs-4 worker parallel parity returns identical ordered results and SHA-256 digests
                specs = [
                    {"asset_id": "a", "local_probe": "m/a.onnx", "sha256": sha_a, "download_urls": []},
                    {"asset_id": "b", "local_probe": "m/b.onnx", "sha256": sha_b, "download_urls": []},
                    {"asset_id": "c", "local_probe": "m/c.json", "sha256": sha_c, "download_urls": []},
                ]
                res_1 = download_assets_parallel(specs, dest_root=tmp_p / "w1", mirror_base_url=base_url, max_workers=1)
                res_4 = download_assets_parallel(specs, dest_root=tmp_p / "w4", mirror_base_url=base_url, max_workers=4)
                self.assertEqual(
                    [(r["asset_id"], r["sha256"], r["total_bytes"]) for r in res_1],
                    [(r["asset_id"], r["sha256"], r["total_bytes"]) for r in res_4],
                )
        finally:
            server.shutdown()
            server.server_close()
            if prev_no_proxy is None:
                os.environ.pop("NO_PROXY", None)
            else:
                os.environ["NO_PROXY"] = prev_no_proxy

    def test_dual_flavor_packager_deb_build_and_airgapped_cold_boot_smoke(self) -> None:
        manifest = load_asset_manifest()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            assets_src = tmp_p / "verified_assets_src"
            for idx, spec in enumerate(manifest["assets"]):
                target = assets_src / spec["local_probe"]
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(f"PLANTMATICS_VERIFIED_ASSET_{idx}_{spec['asset_id']}".encode("utf-8") * 64)

            # Flavor A (Core): excludes embedded ONNX models, embeds runtime + app tarballs in Tauri config, builds .tar.gz + real .deb
            dummy_rt = tmp_p / "runtime-env.tar.gz"
            dummy_rt.write_bytes(b"PLANTMATICS_DUMMY_CONDA_PACK_ARCHIVE")
            core_rec = package_installer_bundle(
                flavor="core",
                target_platform="linux-x86_64",
                output_dir=tmp_p / "dist_core",
                version="1.0.0",
                assets_source_dir=None,
                runtime_tar_path=dummy_rt,
                create_updater_artifacts=False,
                build_deb=True,
                max_workers=2,
            )
            self.assertEqual(core_rec["offline_asset_count"], 0)
            self.assertEqual(core_rec["license_verified"], "AGPL-3.0-only")
            self.assertTrue((Path(core_rec["stage_dir"]) / "NOTICE").is_file())
            self.assertTrue((Path(core_rec["stage_dir"]) / "LICENSE_DINOV3.md").is_file())
            self.assertTrue(Path(core_rec["archive_path"]).is_file())
            self.assertTrue(Path(core_rec["sums_file"]).is_file())
            self.assertTrue(Path(core_rec["updater_manifest"]).is_file())
            tauri_override = json.loads(
                (Path(core_rec["stage_dir"]) / "tauri.flavor.core.conf.json").read_text(encoding="utf-8")
            )
            self.assertFalse(tauri_override["bundle"]["createUpdaterArtifacts"])
            res_vals = set(tauri_override["bundle"]["resources"].values())
            self.assertTrue({"tutorial_assets", "app_bundle.tar.gz", "runtime_bundle.tar.gz"}.issubset(res_vals))
            app_tar_candidates = list((tmp_p / "dist_core" / ".tauri_stage").glob("*_app_bundle.tar.gz"))
            self.assertEqual(len(app_tar_candidates), 1)
            with tarfile.open(app_tar_candidates[0], "r:gz") as tf:
                names = set(tf.getnames())
                self.assertIn("main.py", names)
                self.assertIn("gui/public/tutorial_assets/tutorials_real_manifest.json", names)
            if shutil.which("dpkg-deb"):
                debs = [Path(p) for p in core_rec["deliverables"] if str(p).endswith(".deb")]
                self.assertEqual(len(debs), 1)
                deb_info = subprocess.run(["dpkg-deb", "--info", str(debs[0])], check=True, capture_output=True, text=True)
                self.assertIn("Package: plantmatics-studio", deb_info.stdout)

            # Flavor B (Air-Gapped Offline): embeds all 8 verified assets + offline_bundle_manifest.json
            off_rec = package_installer_bundle(
                flavor="offline",
                target_platform="linux-x86_64",
                output_dir=tmp_p / "dist_offline",
                version="1.0.0",
                assets_source_dir=assets_src,
                build_deb=True,
                max_workers=4,
            )
            self.assertEqual(off_rec["offline_asset_count"], 8)
            off_assets_dir = Path(off_rec["stage_dir"]) / "resources" / "offline_assets"
            self.assertTrue((off_assets_dir / "offline_bundle_manifest.json").is_file())
            self.assertTrue((off_assets_dir / "LICENSE_DINOV3.md").is_file())
            self.assertTrue((off_assets_dir / "NOTICE").is_file())

            # Verify SHA256SUMS matches actual archive hash
            sums_txt = Path(off_rec["sums_file"]).read_text(encoding="utf-8")
            arc_name = Path(off_rec["archive_path"]).name
            self.assertIn(f"{compute_file_sha256(Path(off_rec['archive_path']))}  {arc_name}", sums_txt)

            # Clean-VM Air-Gapped Cold-Boot Smoke: Flavor B Offline passes with 8/8 installed & 0 network
            smoke_off = run_cold_boot_smoke(
                flavor="offline",
                airgapped=True,
                offline_bundle_dir=off_assets_dir,
                app_root=PROJECT_ROOT,
            )
            self.assertTrue(smoke_off["passed"])
            self.assertTrue(smoke_off["checks"]["install_status"]["all_installed"])
            self.assertEqual(smoke_off["checks"]["install_status"]["installed_count"], 8)
            self.assertTrue(smoke_off["checks"]["install_status"]["airgapped_mode"])
            self.assertEqual(smoke_off["checks"]["offline_tutorials_verified"], 3)

            # Clean-VM Air-Gapped Cold-Boot Smoke: Flavor A Core fails closed (HTTP 503) if egress is attempted
            smoke_core = run_cold_boot_smoke(
                flavor="core",
                airgapped=True,
                offline_bundle_dir=None,
                app_root=Path(core_rec["stage_dir"]) / "app",
            )
            self.assertTrue(smoke_core["passed"])
            self.assertTrue(smoke_core["checks"].get("airgap_egress_blocked", False))

            # Tampering with an embedded offline asset triggers ChecksumMismatchError
            first_spec = manifest["assets"][0]
            tampered_file = off_assets_dir / first_spec["local_probe"]
            tampered_file.write_bytes(b"CORRUPTED_BYTES")
            with self.assertRaises(ChecksumMismatchError):
                resolve_offline_asset_file(first_spec, offline_dir=off_assets_dir, verify_bundle_sha=True)

    def test_packaging_specs_containers_and_github_release_workflows_valid(self) -> None:
        pixi = tomllib.loads((PROJECT_ROOT / "pixi.toml").read_text(encoding="utf-8"))
        self.assertEqual(
            set(pixi["workspace"]["platforms"]),
            {"linux-64", "linux-aarch64", "osx-arm64", "osx-64", "win-64"},
        )
        all_pixi_deps = {
            **pixi["dependencies"],
            **pixi.get("target", {}).get("unix", {}).get("dependencies", {}),
        }
        for dep in ("python", "r-base", "gdal", "proj", "geos", "fastapi", "r-sf", "r-terra", "r-mclust", "r-ragg"):
            self.assertIn(dep, all_pixi_deps)
        self.assertTrue({"cuda", "directml", "cpu"}.issubset(set(pixi["feature"].keys())))

        recipe = yaml.safe_load((PROJECT_ROOT / "packaging" / "rattler" / "recipe.yaml").read_text(encoding="utf-8"))
        self.assertEqual(recipe["schema_version"], 1)
        self.assertEqual(recipe["about"]["license"], "AGPL-3.0-only")

        tauri_conf = json.loads((PROJECT_ROOT / "gui" / "src-tauri" / "tauri.conf.json").read_text(encoding="utf-8"))
        self.assertTrue(tauri_conf["bundle"]["createUpdaterArtifacts"])
        self.assertTrue(tauri_conf["bundle"]["macOS"]["hardenedRuntime"])
        self.assertIn("msi", tauri_conf["bundle"]["targets"])
        self.assertIn("dmg", tauri_conf["bundle"]["targets"])
        self.assertIn("appimage", tauri_conf["bundle"]["targets"])

        cargo = tomllib.loads((PROJECT_ROOT / "gui" / "src-tauri" / "Cargo.toml").read_text(encoding="utf-8"))
        self.assertEqual(cargo["package"]["license"], "AGPL-3.0-only")
        lib_rs = (PROJECT_ROOT / "gui" / "src-tauri" / "src" / "lib.rs").read_text(encoding="utf-8")
        self.assertIn("PLANTMATICS_OFFLINE_BUNDLE_DIR", lib_rs)
        self.assertIn("resolve_embedded_paths", lib_rs)

        with (PROJECT_ROOT / "packaging" / "macos" / "entitlements.plist").open("rb") as fh:
            plist = plistlib.load(fh)
        self.assertTrue(plist["com.apple.security.cs.allow-jit"])
        self.assertTrue(plist["com.apple.security.network.server"])

        cask = (PROJECT_ROOT / "packaging" / "homebrew" / "plantmatics.rb").read_text(encoding="utf-8")
        self.assertIn('arch arm: "aarch64", intel: "x86_64"', cask)

        winget = yaml.safe_load((PROJECT_ROOT / "packaging" / "winget" / "UNC.Plantmatics.yaml").read_text(encoding="utf-8"))
        self.assertEqual(winget["License"], "AGPL-3.0-only")
        self.assertEqual(winget["PackageIdentifier"], "UNC.Plantmatics")

        flatpak = yaml.safe_load(
            (PROJECT_ROOT / "packaging" / "linux" / "edu.unc.herbarium.plantmatics.yml").read_text(encoding="utf-8")
        )
        self.assertEqual(flatpak["id"], "edu.unc.herbarium.plantmatics")

        dockerfile = (PROJECT_ROOT / "packaging" / "containers" / "Dockerfile").read_text(encoding="utf-8")
        self.assertIn("HEALTHCHECK", dockerfile)
        self.assertIn("USER plantmatics", dockerfile)

        apptainer = (PROJECT_ROOT / "packaging" / "containers" / "plantmatics.def").read_text(encoding="utf-8")
        self.assertIn("%runscript", apptainer)
        self.assertIn("pixi install --environment cuda", apptainer)

        ci_wf = yaml.safe_load((PROJECT_ROOT / ".github" / "workflows" / "ci_cross_os.yml").read_text(encoding="utf-8"))
        self.assertIn("backend-and-packaging-ci", ci_wf["jobs"])
        self.assertIn("gui-build-and-playwright-e2e", ci_wf["jobs"])

        rel_wf = yaml.safe_load(
            (PROJECT_ROOT / ".github" / "workflows" / "release_installers.yml").read_text(encoding="utf-8")
        )
        rel_jobs = rel_wf["jobs"]
        flavor_opts = rel_wf[True]["workflow_dispatch"]["inputs"]["flavors"]["options"]
        self.assertTrue({"core", "offline", "both"}.issubset(set(flavor_opts)))
        self.assertIn("plan-matrix", rel_jobs)
        self.assertIn("build-installers", rel_jobs)
        self.assertIn("cold-boot-clean-vm-smoke", rel_jobs)
        self.assertIn("build-hpc-containers", rel_jobs)
        self.assertIn("cold-boot-clean-vm-smoke", rel_jobs["publish-release"]["needs"])


if __name__ == "__main__":
    unittest.main()
