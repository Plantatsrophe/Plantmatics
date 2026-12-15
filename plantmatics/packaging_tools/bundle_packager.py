#!/usr/bin/env python3
"""Dual-flavor (Fast Core vs Complete Air-Gapped Offline) cross-OS packager for Plantmatics."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
from typing import Any, Dict, List, Optional, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.config.version import PLANTMATICS_VERSION
from plantmatics.packaging_tools.resumable_downloader import (
    DEFAULT_MANIFEST_PATH,
    compute_file_sha256,
    load_asset_manifest,
)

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


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(text, encoding="utf-8", newline="\n")
    os.replace(tmp, path)


def _atomic_copy_file(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.parent / f"{dst.name}.{os.getpid()}.tmp"
    shutil.copy2(src, tmp)
    os.replace(tmp, dst)


def _copy_app_tree(project_root: Path, stage_app_dir: Path) -> List[str]:
    copied: List[str] = []
    for rel in ("main.py", "pyproject.toml", "LICENSE", "CITATION.cff", "requirements.txt", "pixi.toml"):
        src = project_root / rel
        if src.is_file():
            _atomic_copy_file(src, stage_app_dir / rel)
            copied.append(rel)
    for rel_dir in ("config", "packaging/manifests", "plantmatics", "tools"):
        src_dir = project_root / rel_dir
        if src_dir.is_dir():
            dst_dir = stage_app_dir / rel_dir
            if dst_dir.exists():
                shutil.rmtree(dst_dir)
            shutil.copytree(
                src_dir,
                dst_dir,
                ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.tmp"),
            )
            copied.append(rel_dir)
    tut_src = project_root / "gui" / "public" / "tutorial_assets"
    if tut_src.is_dir():
        tut_dst = stage_app_dir.parent / "resources" / "tutorial_assets"
        if tut_dst.exists():
            shutil.rmtree(tut_dst)
        shutil.copytree(tut_src, tut_dst)
        copied.append("resources/tutorial_assets")
        tut_manifest = tut_src / "tutorials_real_manifest.json"
        if tut_manifest.is_file():
            _atomic_copy_file(
                tut_manifest,
                stage_app_dir / "gui" / "public" / "tutorial_assets" / "tutorials_real_manifest.json",
            )
    return copied


def _stage_offline_assets(
    manifest: Dict[str, Any],
    *,
    assets_source_dir: Optional[Path],
    project_root: Path,
    offline_dest_dir: Path,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    specs = list(manifest["assets"])
    missing: List[str] = []
    resolved: List[Tuple[Dict[str, Any], Path]] = []
    for spec in specs:
        rel = str(spec["local_probe"])
        candidates: List[Path] = []
        if assets_source_dir is not None:
            candidates.extend([assets_source_dir / rel, assets_source_dir / Path(rel).name])
        candidates.append(project_root / rel)
        found = next((p for p in candidates if p.is_file()), None)
        if found is None:
            missing.append(f"{spec['asset_id']} ({rel})")
        else:
            resolved.append((spec, found))
    if missing:
        raise FileNotFoundError(
            "Flavor B 'offline' bundle requires all manifest model & data files; missing: "
            + ", ".join(missing)
        )

    offline_dest_dir.mkdir(parents=True, exist_ok=True)
    workers = max(1, min(resolve_max_workers(max_workers), len(resolved)))

    def _stage_one(pair: Tuple[Dict[str, Any], Path]) -> Dict[str, Any]:
        spec, src_file = pair
        rel = str(spec["local_probe"])
        dst_file = offline_dest_dir / rel
        _atomic_copy_file(src_file, dst_file)
        sha = compute_file_sha256(dst_file)
        return {
            "asset_id": spec["asset_id"],
            "title": spec["title"],
            "category": spec["category"],
            "local_probe": rel,
            "size_bytes": dst_file.stat().st_size,
            "sha256": sha,
            "license": spec.get("license", "MIT"),
        }

    if workers == 1:
        staged = [_stage_one(p) for p in resolved]
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            staged = list(pool.map(_stage_one, resolved))

    bundle_manifest = {
        "schema_version": manifest.get("schema_version", "1.0.0"),
        "flavor": "offline",
        "built_at_utc": datetime.now(timezone.utc).isoformat(),
        "asset_count": len(staged),
        "total_bytes": sum(int(s["size_bytes"]) for s in staged),
        "assets": staged,
    }
    _atomic_write_text(
        offline_dest_dir / "offline_bundle_manifest.json",
        json.dumps(bundle_manifest, indent=2) + "\n",
    )
    return bundle_manifest


def _tauri_relative_resource_path(target_path: Path, project_root: Path) -> str:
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
    updater_pubkey = str(
        os.environ.get("TAURI_UPDATER_PUBKEY", "")
    ).strip() or "PLANTMATICS_TAURI_UPDATER_PUBKEY_PLACEHOLDER"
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
    }
    if has_apple_signing:
        mac_cfg["entitlements"] = "../../packaging/macos/entitlements.plist"
    else:
        mac_cfg["entitlements"] = None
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
                    "https://github.com/Plantatsrophe/Plantmatics/releases/latest/download/latest.json"
                ],
                "pubkey": updater_pubkey,
            }
        },
    }


def _build_deb_package(stage_root: Path, output_dir: Path, *, version: str, target_platform: str, flavor: str) -> Optional[Path]:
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


def package_installer_bundle(
    *,
    flavor: str,
    target_platform: str,
    output_dir: Path,
    version: str = PLANTMATICS_VERSION,
    manifest_path: Optional[Path] = None,
    assets_source_dir: Optional[Path] = None,
    runtime_archive_path: Optional[Path] = None,
    project_root: Optional[Path] = None,
    build_deb: bool = False,
    create_updater_artifacts: Optional[bool] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Assemble a Core or Air-Gapped Offline bundle, Tauri flavor config, SBOM, archive, and SHA256SUMS."""
    if flavor not in SUPPORTED_FLAVORS:
        raise ValueError(f"Unsupported flavor '{flavor}'; choose from {SUPPORTED_FLAVORS}.")
    if target_platform not in SUPPORTED_PLATFORMS:
        raise ValueError(f"Unsupported platform '{target_platform}'; choose from {SUPPORTED_PLATFORMS}.")

    root = Path(project_root) if project_root is not None else PROJECT_ROOT
    manifest = load_asset_manifest(manifest_path or DEFAULT_MANIFEST_PATH)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    bundle_slug = f"plantmatics-{version}-{target_platform}-{flavor}"
    stage_dir = out_dir / bundle_slug
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    stage_app = stage_dir / "app"
    stage_app.mkdir(parents=True, exist_ok=True)

    copied_items = _copy_app_tree(root, stage_app)
    offline_manifest: Optional[Dict[str, Any]] = None
    if flavor == "offline":
        offline_manifest = _stage_offline_assets(
            manifest,
            assets_source_dir=assets_source_dir,
            project_root=root,
            offline_dest_dir=stage_dir / "resources" / "offline_assets",
            max_workers=max_workers,
        )

    tauri_stage_dir = out_dir / ".tauri_stage"
    tauri_stage_dir.mkdir(parents=True, exist_ok=True)
    app_bundle_path = tauri_stage_dir / f"{bundle_slug}_app_bundle.tar.gz"
    app_bundle_tmp = tauri_stage_dir / f"{app_bundle_path.name}.{os.getpid()}.tmp"
    with tarfile.open(app_bundle_tmp, "w:gz") as tf:
        for child in sorted(stage_app.iterdir()):
            tf.add(child, arcname=child.name)
    os.replace(app_bundle_tmp, app_bundle_path)

    runtime_rel: Optional[str] = None
    if runtime_archive_path is not None:
        rt_p = Path(runtime_archive_path)
        if not rt_p.is_file():
            raise FileNotFoundError(f"Requested runtime archive does not exist: {rt_p}")
        runtime_rel = _tauri_relative_resource_path(rt_p, root)

    offline_rel: Optional[str] = None
    if flavor == "offline":
        off_dir = stage_dir / "resources" / "offline_assets"
        offline_rel = _tauri_relative_resource_path(off_dir, root)

    flavor_conf = build_tauri_flavor_override(
        flavor,
        version,
        offline_resources_rel=offline_rel,
        app_bundle_rel=_tauri_relative_resource_path(app_bundle_path, root),
        runtime_bundle_rel=runtime_rel,
        create_updater_artifacts=create_updater_artifacts,
    )
    _atomic_write_text(stage_dir / f"tauri.flavor.{flavor}.conf.json", json.dumps(flavor_conf, indent=2) + "\n")

    license_text = (root / "LICENSE").read_text(encoding="utf-8") if (root / "LICENSE").is_file() else ""
    if "MIT License" not in license_text:
        raise ValueError("Repository LICENSE must remain MIT.")
    sbom = {
        "product": "Plantmatics",
        "version": version,
        "flavor": flavor,
        "platform": target_platform,
        "primary_license": "MIT",
        "asset_licenses": sorted({str(a.get("license", "MIT")) for a in manifest["assets"]}),
        "bundled_bio_toolchain": list(BUNDLED_BIO_TOOLCHAIN),
        "staged_items": copied_items,
    }
    _atomic_write_text(stage_dir / "THIRD_PARTY_LICENSES.json", json.dumps(sbom, indent=2) + "\n")

    archive_path = out_dir / f"{bundle_slug}.tar.gz"
    archive_tmp = out_dir / f"{archive_path.name}.{os.getpid()}.tmp"
    with tarfile.open(archive_tmp, "w:gz") as tf:
        tf.add(stage_dir, arcname=bundle_slug)
    os.replace(archive_tmp, archive_path)

    deliverables: List[Path] = [archive_path]
    if build_deb:
        deb_path = _build_deb_package(
            stage_dir, out_dir, version=version, target_platform=target_platform, flavor=flavor
        )
        if deb_path is not None:
            deliverables.append(deb_path)

    checksums: Dict[str, str] = {p.name: compute_file_sha256(p) for p in deliverables}
    sums_lines = [f"{sha}  {name}" for name, sha in sorted(checksums.items())]
    sums_path = out_dir / f"SHA256SUMS-{target_platform}-{flavor}.txt"
    _atomic_write_text(sums_path, "\n".join(sums_lines) + "\n")

    updater_json = {
        "version": version,
        "notes": f"Plantmatics {version} ({flavor} flavor) signed release",
        "pub_date": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "platforms": {
            target_platform: {
                "signature": "",
                "url": f"https://github.com/Plantatsrophe/Plantmatics/releases/download/v{version}/{archive_path.name}",
                "sha256": checksums[archive_path.name],
                "size_mb": round(archive_path.stat().st_size / (1024.0 * 1024.0), 2),
            }
        },
    }
    updater_path = out_dir / f"latest-{target_platform}-{flavor}.json"
    _atomic_write_text(updater_path, json.dumps(updater_json, indent=2) + "\n")

    receipt = {
        "bundle_slug": bundle_slug,
        "version": version,
        "flavor": flavor,
        "platform": target_platform,
        "stage_dir": str(stage_dir),
        "archive_path": str(archive_path),
        "deliverables": [str(p) for p in deliverables],
        "checksums": checksums,
        "sums_file": str(sums_path),
        "updater_manifest": str(updater_path),
        "offline_asset_count": int(offline_manifest["asset_count"]) if offline_manifest else 0,
        "bundled_bio_toolchain": list(BUNDLED_BIO_TOOLCHAIN),
        "license_verified": "MIT",
    }
    _atomic_write_text(out_dir / f"packaging_receipt-{target_platform}-{flavor}.json", json.dumps(receipt, indent=2) + "\n")
    return receipt


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Plantmatics Dual-Flavor Cross-OS Installer Packager")
    parser.add_argument("--flavor", choices=list(SUPPORTED_FLAVORS), required=True)
    parser.add_argument("--platform", dest="target_platform", choices=list(SUPPORTED_PLATFORMS), default=detect_host_platform())
    parser.add_argument("--version", default=PLANTMATICS_VERSION)
    parser.add_argument("--output-dir", type=Path, default=PROJECT_ROOT / "dist" / "installers")
    parser.add_argument("--assets-source-dir", type=Path, default=None)
    parser.add_argument("--runtime-archive", type=Path, default=None)
    parser.add_argument("--sign-updater", action="store_true", default=False)
    parser.add_argument("--build-deb", action="store_true")
    parser.add_argument("-j", "--threads", type=int, default=None)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_arg_parser().parse_args(argv)
    receipt = package_installer_bundle(
        flavor=args.flavor,
        target_platform=args.target_platform,
        output_dir=args.output_dir,
        version=args.version,
        assets_source_dir=args.assets_source_dir,
        runtime_archive_path=args.runtime_archive,
        create_updater_artifacts=True if args.sign_updater else None,
        build_deb=args.build_deb,
        max_workers=args.threads,
    )
    print(json.dumps(receipt, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
