"""Platform detection, atomic I/O, Tauri flavor config, and Debian build helpers for Plantmatics."""

from __future__ import annotations

import os
from pathlib import Path
import platform
import shutil
import subprocess
from typing import Any, Dict, Optional

SUPPORTED_PLATFORMS = ("linux-x86_64", "linux-aarch64", "macos-arm64", "macos-x86_64", "windows-x86_64")
SUPPORTED_FLAVORS = ("core", "offline")
BUNDLED_BIO_TOOLCHAIN = ("mafft", "iqtree2", "astral-pro3", "Dsuite", "bpp", "minimap2", "samtools", "bcftools")


def detect_host_platform() -> str:
    sys_name = platform.system().lower()
    mach = platform.machine().lower()
    arch = "arm64" if mach in {"arm64", "aarch64"} else "x86_64"
    if sys_name == "darwin":
        return f"macos-{arch}"
    if sys_name == "windows":
        return "windows-x86_64"
    return f"linux-{'aarch64' if arch == 'arm64' else 'x86_64'}"


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(text, encoding="utf-8", newline="\n")
    os.replace(tmp, path)


def atomic_copy_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.parent / f"{dst.name}.{os.getpid()}.tmp"
    shutil.copy2(src, tmp)
    os.replace(tmp, dst)


def tauri_relative_resource_path(target_path: Path, project_root: Path) -> str:
    tauri_dir = (project_root / "gui" / "src-tauri").resolve()
    resolved = target_path.resolve()
    try:
        return os.path.relpath(resolved, tauri_dir).replace("\\", "/")
    except ValueError:
        return resolved.as_posix()


def build_tauri_flavor_override(
    flavor: str,
    version: str,
    *,
    offline_resources_rel: Optional[str] = None,
    app_bundle_rel: Optional[str] = None,
    runtime_bundle_rel: Optional[str] = None,
    create_updater_artifacts: Optional[bool] = None,
) -> Dict[str, Any]:
    """Generate a flavor-specific Tauri v2 configuration override JSON."""
    is_offline = flavor == "offline"
    if create_updater_artifacts is None:
        create_updater_artifacts = bool(str(os.environ.get("TAURI_SIGNING_PRIVATE_KEY", "")).strip())
    updater_pubkey = str(os.environ.get("TAURI_UPDATER_PUBKEY", "")).strip()
    if create_updater_artifacts and not is_offline:
        if not updater_pubkey or "PLACEHOLDER" in updater_pubkey:
            raise ValueError(
                "TAURI_UPDATER_PUBKEY must be set to a valid Ed25519 public key when create_updater_artifacts=True."
            )
    elif not updater_pubkey:
        updater_pubkey = "PLANTMATICS_TAURI_UPDATER_PUBKEY_PLACEHOLDER"
    resources: Dict[str, str] = {"../public/tutorial_assets": "tutorial_assets"}
    if app_bundle_rel:
        resources[app_bundle_rel] = "app_bundle.tar.gz"
    if runtime_bundle_rel:
        resources[runtime_bundle_rel] = "runtime_bundle.tar.gz"
    if is_offline and offline_resources_rel:
        resources[offline_resources_rel] = "offline_assets"
    mac_signing_id_env = str(os.environ.get("APPLE_SIGNING_IDENTITY", "")).strip()
    has_apple_signing = bool(mac_signing_id_env)
    mac_cfg: Dict[str, Any] = {
        "hardenedRuntime": has_apple_signing,
        "minimumSystemVersion": "14.0",
        "signingIdentity": mac_signing_id_env or "-",
        "entitlements": "../../packaging/macos/entitlements.plist" if has_apple_signing else None,
    }
    return {
        "$schema": "https://schema.tauri.app/config/2",
        "productName": "Plantmatics Studio Offline" if is_offline else "Plantmatics Studio",
        "version": version,
        "bundle": {
            "active": True,
            "createUpdaterArtifacts": bool(create_updater_artifacts),
            "resources": resources,
            "windows": {
                "timestampUrl": "http://timestamp.digicert.com",
                "digestAlgorithm": "sha256",
            },
            "macOS": mac_cfg,
        },
        "plugins": {
            "updater": {
                "active": bool(create_updater_artifacts and not is_offline),
                "endpoints": [
                    "https://github.com/Plantatsrophe/Plantmatics/releases/latest/download/tauri-latest.json"
                ],
                "pubkey": updater_pubkey,
            }
        },
    }


def build_deb_package(
    stage_root: Path,
    output_dir: Path,
    *,
    version: str,
    target_platform: str,
    flavor: str,
) -> Optional[Path]:
    dpkg_deb = shutil.which("dpkg-deb")
    if not dpkg_deb or not target_platform.startswith("linux-"):
        return None
    arch = "arm64" if target_platform.endswith("aarch64") else "amd64"
    deb_ver = version.replace("-", "~")
    pkg_name = "plantmatics-studio-offline" if flavor == "offline" else "plantmatics-studio"
    deb_root = output_dir / f".deb_stage_{pkg_name}_{os.getpid()}"
    if deb_root.exists():
        shutil.rmtree(deb_root)
    try:
        install_prefix = deb_root / "opt" / "plantmatics"
        shutil.copytree(stage_root, install_prefix)
        bin_dir = deb_root / "usr" / "bin"
        bin_dir.mkdir(parents=True, exist_ok=True)
        launcher = bin_dir / "plantmatics-studio"
        launcher.write_text(
            "#!/usr/bin/env bash\n"
            "set -euo pipefail\n"
            f"export PLANTMATICS_APP_FLAVOR='{flavor}'\n"
            + (
                "export PLANTMATICS_OFFLINE_BUNDLE_DIR='/opt/plantmatics/resources/offline_assets'\n"
                if flavor == "offline"
                else ""
            )
            + "exec python3 -u /opt/plantmatics/app/main.py serve-gui \"$@\"\n",
            encoding="utf-8",
        )
        launcher.chmod(0o755)
        control_dir = deb_root / "DEBIAN"
        control_dir.mkdir(parents=True, exist_ok=True)
        (control_dir / "control").write_text(
            f"Package: {pkg_name}\n"
            f"Version: {deb_ver}\n"
            "Section: science\n"
            "Priority: optional\n"
            f"Architecture: {arch}\n"
            "Maintainer: Brandon Fuller <herbarium@unc.edu>\n"
            f"Description: Plantmatics Vascular Plant Systematics Studio ({flavor} flavor)\n",
            encoding="utf-8",
        )
        deb_out = output_dir / f"{pkg_name}_{version}_{arch}.deb"
        deb_tmp = output_dir / f"{deb_out.name}.{os.getpid()}.tmp"
        subprocess.run([dpkg_deb, "--build", "--root-owner-group", str(deb_root), str(deb_tmp)], check=True)
        os.replace(deb_tmp, deb_out)
        return deb_out
    finally:
        if deb_root.exists():
            shutil.rmtree(deb_root, ignore_errors=True)
