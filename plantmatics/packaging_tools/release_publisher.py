#!/usr/bin/env python3
"""Maintainer version-bump, unified updater feed merger, and tag-push publisher for Plantmatics."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Dict, List, Optional, Sequence

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.version import MIN_SHELL_VERSION, PLANTMATICS_VERSION, parse_semver

TAURI_PLATFORM_ALIASES: Dict[str, List[str]] = {
    "windows-x86_64": ["windows-x86_64"],
    "macos-arm64": ["darwin-aarch64", "macos-arm64"],
    "macos-x86_64": ["darwin-x86_64", "macos-x86_64"],
    "linux-x86_64": ["linux-x86_64"],
    "linux-aarch64": ["linux-aarch64"],
}


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(text, encoding="utf-8", newline="\n")
    os.replace(tmp, path)


def _to_conda_version(semver: str) -> str:
    return (
        semver.replace("-alpha.", "a")
        .replace("-beta.", "b")
        .replace("-rc.", "rc")
        .replace("-", "")
    )


def bump_all_version_manifests(
    new_version: str,
    *,
    project_root: Path = PROJECT_ROOT,
    bump_shell: bool = False,
) -> List[str]:
    """Atomically synchronize a new SemVer release string across every Plantmatics package manifest."""
    parse_semver(new_version)
    root = Path(project_root)
    updated: List[str] = []

    def _sub_file(rel: str, pattern: str, repl: str) -> None:
        target = root / rel
        if not target.is_file():
            return
        old = target.read_text(encoding="utf-8")
        new_txt, n = re.subn(pattern, repl, old, count=1, flags=re.MULTILINE)
        if n > 0 and new_txt != old:
            _atomic_write_text(target, new_txt)
            updated.append(rel)

    _sub_file(
        "plantmatics/core/config/version.py",
        r'^PLANTMATICS_VERSION\s*=\s*"[^"]+"',
        f'PLANTMATICS_VERSION = "{new_version}"',
    )
    if bump_shell:
        _sub_file(
            "plantmatics/core/config/version.py",
            r'^MIN_SHELL_VERSION\s*=\s*"[^"]+"',
            f'MIN_SHELL_VERSION = "{new_version}"',
        )
    _sub_file(
        "gui/package.json",
        r'^(\s*"version":\s*)"[^"]+"',
        rf'\g<1>"{new_version}"',
    )
    _sub_file(
        "gui/src-tauri/tauri.conf.json",
        r'^(\s*"version":\s*)"[^"]+"',
        rf'\g<1>"{new_version}"',
    )
    _sub_file(
        "gui/src-tauri/Cargo.toml",
        r'^version\s*=\s*"[^"]+"',
        f'version = "{new_version}"',
    )
    _sub_file(
        "pixi.toml",
        r'^version\s*=\s*"[^"]+"',
        f'version = "{new_version}"',
    )
    _sub_file(
        "packaging/manifests/plantmatics_assets_v2.json",
        r'^(\s*"release_tag":\s*)"v[^"]+"',
        rf'\g<1>"v{new_version}"',
    )
    _sub_file(
        "packaging/rattler/recipe.yaml",
        r'^(\s*version:\s*)"[^"]+"',
        rf'\g<1>"{_to_conda_version(new_version)}"',
    )
    _sub_file(
        "packaging/homebrew/plantmatics.rb",
        r'^(\s*version\s+)"[^"]+"',
        rf'\g<1>"{new_version}"',
    )
    _sub_file(
        "packaging/winget/UNC.Plantmatics.yaml",
        r'^PackageVersion:\s*\S+',
        f"PackageVersion: {new_version}",
    )
    _sub_file(
        "packaging/containers/plantmatics.def",
        r'^(\s*Version\s+)\S+',
        rf"\g<1>{new_version}",
    )
    return updated


def _find_signed_native_artifact(sig_dir: Path, plat_key: str, version: str) -> Optional[Dict[str, str]]:
    """Locate a Tauri Ed25519 .sig artifact matching `plat_key` for 1-click native binary updates."""
    pats: Dict[str, Sequence[str]] = {
        "windows-x86_64": ("*.exe.sig", "*.msi.sig"),
        "macos-arm64": ("*aarch64*.app.tar.gz.sig", "*arm64*.app.tar.gz.sig"),
        "macos-x86_64": ("*x64*.app.tar.gz.sig", "*x86_64*.app.tar.gz.sig"),
        "linux-x86_64": ("*amd64*.AppImage.sig", "*x86_64*.AppImage.sig"),
        "linux-aarch64": ("*aarch64*.AppImage.sig", "*arm64*.AppImage.sig"),
    }
    for pat in pats.get(plat_key, ()):
        for sig_p in sorted(sig_dir.glob(pat)):
            sig_txt = sig_p.read_text(encoding="utf-8").strip()
            if sig_txt:
                art_name = sig_p.name[:-4]
                return {"url": f"https://github.com/Plantatsrophe/Plantmatics/releases/download/v{version}/{art_name}", "signature": sig_txt}
    return None


def build_unified_updater_feed(
    platform_manifests: Sequence[Path],
    *,
    version: str,
    notes: str,
    channel: str = "stable",
    min_shell_version: Optional[str] = None,
    output_path: Optional[Path] = None,
    sig_dir: Optional[Path] = None,
    tauri_output_path: Optional[Path] = None,
) -> Dict[str, Any]:
    """Merge per-platform manifests into `latest.json` (tarball + SHA-256) and optional `tauri-latest.json` (Ed25519)."""
    parse_semver(version)
    eff_min_shell = str(min_shell_version or MIN_SHELL_VERSION).strip()
    parse_semver(eff_min_shell)
    eff_channel = str(channel or "stable").strip().lower()
    if eff_channel not in {"stable", "beta"}:
        raise ValueError("Update channel must be 'stable' or 'beta'.")

    merged_platforms: Dict[str, Dict[str, Any]] = {}
    tauri_platforms: Dict[str, Dict[str, Any]] = {}
    for mf_path in sorted(Path(p) for p in platform_manifests):
        data = json.loads(mf_path.read_text(encoding="utf-8"))
        for plat_key, entry in (data.get("platforms") or {}).items():
            signed = _find_signed_native_artifact(Path(sig_dir), plat_key, version) if (sig_dir and Path(sig_dir).is_dir()) else None
            clean_entry = {
                "url": str(entry.get("url") or ""),
                "signature": str(entry.get("signature") or ""),
                "sha256": str(entry.get("sha256") or ""),
                "size_mb": float(entry.get("size_mb") or 0.0),
                **({"native_url": signed["url"], "native_signature": signed["signature"]} if signed else {}),
            }
            for alias in TAURI_PLATFORM_ALIASES.get(plat_key, [plat_key]):
                merged_platforms[alias] = dict(clean_entry)
                if signed:
                    tauri_platforms[alias] = dict(signed)

    pub_date = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    eff_notes = notes.strip() or f"Plantmatics {version} release."
    feed: Dict[str, Any] = {
        "version": version, "channel": eff_channel, "notes": eff_notes,
        "pub_date": pub_date, "min_schema_version": 20270101,
        "min_shell_version": eff_min_shell, "platforms": merged_platforms,
    }
    if output_path is not None:
        _atomic_write_text(Path(output_path), json.dumps(feed, indent=2) + "\n")
    if tauri_output_path is not None and tauri_platforms:
        tauri_feed = {"version": version, "notes": eff_notes, "pub_date": pub_date, "platforms": tauri_platforms}
        _atomic_write_text(Path(tauri_output_path), json.dumps(tauri_feed, indent=2) + "\n")
    return feed


def prepare_release_tag(
    *, new_version: str, notes: str, channel: str = "stable", push: bool = False,
    dry_run: bool = False, project_root: Path = PROJECT_ROOT,
) -> Dict[str, Any]:
    """Bump version manifests, create an annotated vX.Y.Z release tag, and optionally push to trigger CI."""
    parse_semver(new_version)
    tag_name = f"v{new_version}"
    if dry_run:
        return {"dry_run": True, "current_version": PLANTMATICS_VERSION, "target_version": new_version, "tag_name": tag_name, "channel": channel, "notes": notes, "would_push": push}
    changed = bump_all_version_manifests(new_version, project_root=project_root)
    if changed:
        subprocess.run(["git", "add", *changed], cwd=str(project_root), check=True)
        subprocess.run(["git", "commit", "-m", f"chore(release): bump Plantmatics to {tag_name}"], cwd=str(project_root), check=True)
    subprocess.run(["git", "tag", "-a", tag_name, "-m", f"Plantmatics {tag_name} ({channel})\n\n{notes.strip()}"], cwd=str(project_root), check=True)
    if push:
        subprocess.run(["git", "push", "origin", "HEAD", tag_name], cwd=str(project_root), check=True)
    return {"dry_run": False, "target_version": new_version, "tag_name": tag_name, "channel": channel, "updated_files": changed, "pushed": push}


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Plantmatics Version Push & Updater Feed Publisher")
    sub = parser.add_subparsers(dest="command", required=True)

    p_bump = sub.add_parser("bump", help="Synchronize a new SemVer string across all manifests")
    p_bump.add_argument("--version", required=True)
    p_bump.add_argument("--bump-shell", action="store_true", help="Also bump MIN_SHELL_VERSION when desktop shell/runtime changed")

    p_merge = sub.add_parser("merge-feed", help="Merge per-platform latest-*.json files into unified latest.json")
    p_merge.add_argument("--version", required=True)
    p_merge.add_argument("--channel", choices=["stable", "beta"], default="stable")
    p_merge.add_argument("--min-shell-version", default=None)
    p_merge.add_argument("--notes", default="")
    p_merge.add_argument("--input-dir", type=Path, required=True)
    p_merge.add_argument("--sig-dir", type=Path, default=None)
    p_merge.add_argument("--output", type=Path, required=True)
    p_merge.add_argument("--tauri-output", type=Path, default=None)

    p_pub = sub.add_parser("publish", help="Bump versions, tag vX.Y.Z, and push to trigger signed release CI")
    p_pub.add_argument("--version", required=True)
    p_pub.add_argument("--channel", choices=["stable", "beta"], default="stable")
    p_pub.add_argument("--notes", default="Routine Plantmatics release")
    p_pub.add_argument("--push", action="store_true")
    p_pub.add_argument("--dry-run", action="store_true")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_arg_parser().parse_args(argv)
    if args.command == "bump":
        changed = bump_all_version_manifests(args.version, bump_shell=bool(args.bump_shell))
        print(json.dumps({"version": args.version, "updated_files": changed}, indent=2))
        return 0
    if args.command == "merge-feed":
        files = sorted(Path(args.input_dir).rglob("latest-*.json"))
        feed = build_unified_updater_feed(
            files, version=args.version, notes=args.notes, channel=args.channel,
            min_shell_version=args.min_shell_version,
            output_path=args.output, sig_dir=args.sig_dir, tauri_output_path=args.tauri_output,
        )
        print(json.dumps(feed, indent=2))
        return 0
    if args.command == "publish":
        res = prepare_release_tag(
            new_version=args.version,
            notes=args.notes,
            channel=args.channel,
            push=args.push,
            dry_run=args.dry_run,
        )
        print(json.dumps(res, indent=2))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
