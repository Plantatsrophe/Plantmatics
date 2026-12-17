"""Persistent model toggle preferences, catalog hydration, and on-demand fetch helpers."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Dict, Optional, Set

from plantmatics.packaging_tools.resumable_downloader import (
    download_asset_resumable,
    is_airgapped_mode,
    load_asset_manifest,
    resolve_offline_asset_file,
)

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def default_asset_dest_root() -> Path:
    for env_key in ("PLANTMATICS_ASSET_DEST_DIR", "PLANTMATICS_WORKSPACE_ROOT"):
        raw = str(os.environ.get(env_key, "")).strip()
        if raw:
            return Path(raw)
    return PROJECT_ROOT


def _model_prefs_path() -> Path:
    return default_asset_dest_root() / ".plantmatics_model_prefs.json"


def load_disabled_asset_ids() -> Set[str]:
    """Read user-disabled model asset IDs from persistent local preferences."""
    p = _model_prefs_path()
    if not p.is_file():
        return set()
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        raw = data.get("disabled_asset_ids", []) if isinstance(data, dict) else []
        return {str(x).strip() for x in raw if str(x).strip()}
    except Exception:
        return set()


def save_disabled_asset_ids(disabled: Set[str]) -> None:
    p = _model_prefs_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.parent / f"{p.name}.{os.getpid()}.tmp"
    tmp.write_text(
        json.dumps({"disabled_asset_ids": sorted(disabled)}, indent=2) + "\n",
        encoding="utf-8",
    )
    os.replace(tmp, p)


def is_asset_enabled(asset_id: str) -> bool:
    """Return True unless the user explicitly toggled this model off."""
    return str(asset_id).strip() not in load_disabled_asset_ids()


def build_asset_catalog(
    *,
    offline_dir: Optional[Path] = None,
    project_root: Optional[Path] = None,
) -> Dict[str, Dict[str, Any]]:
    manifest = load_asset_manifest()
    disabled_ids = load_disabled_asset_ids()
    cat: Dict[str, Dict[str, Any]] = {}
    for spec in manifest["assets"]:
        hit = resolve_offline_asset_file(
            spec,
            offline_dir=offline_dir,
            project_root=project_root or PROJECT_ROOT,
        )
        already = hit is not None
        cat[spec["asset_id"]] = {
            "asset_id": spec["asset_id"],
            "title": spec["title"],
            "category": spec["category"],
            "description": spec["description"],
            "total_mb": float(spec["total_mb"]),
            "downloaded_mb": float(spec["total_mb"]) if already else 0.0,
            "pct": 100.0 if already else 0.0,
            "speed_mbps": 0.0,
            "status": "installed" if already else "available",
            "sha256_verified": already,
            "core_required": bool(spec["core_required"]),
            "license": str(spec.get("license") or "AGPL-3.0-only"),
            "enabled": spec["asset_id"] not in disabled_ids,
            "local_probe": str(spec.get("local_probe") or ""),
            "sha256": str(spec.get("sha256") or ""),
            "download_urls": list(spec.get("download_urls") or []),
            "resolved_path": str(hit) if hit is not None else "",
        }
    return cat


def public_asset_dict(item: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "asset_id": item["asset_id"],
        "title": item["title"],
        "category": item["category"],
        "description": item["description"],
        "total_mb": item["total_mb"],
        "downloaded_mb": item["downloaded_mb"],
        "pct": item["pct"],
        "speed_mbps": item["speed_mbps"],
        "status": item["status"],
        "sha256_verified": item["sha256_verified"],
        "core_required": item["core_required"],
        "license": str(item.get("license") or "AGPL-3.0-only"),
        "enabled": bool(item.get("enabled", True)),
        "error_message": str(item.get("error_message") or ""),
    }


def is_preview_download_mode() -> bool:
    if str(os.environ.get("PLANTMATICS_ASSET_MIRROR_URL", "")).strip():
        return False
    for env_key in ("PLANTMATICS_PREVIEW_DOWNLOADS", "PLANTMATICS_FAST_AUDIT", "PLANTMATICS_DEMO_MODE"):
        if str(os.environ.get(env_key, "")).strip().lower() in {"1", "true", "yes"}:
            return True
    return False


def auto_download_models_enabled() -> bool:
    if is_airgapped_mode() or is_preview_download_mode():
        return False
    override = str(os.environ.get("PLANTMATICS_AUTO_DOWNLOAD_MODELS", "")).strip().lower()
    return override not in {"0", "false", "no"}


def ensure_asset_ready_on_demand_impl(
    filename_or_stem: str,
    catalog: Dict[str, Dict[str, Any]],
    install_lock: Any,
) -> Optional[Path]:
    """If an enabled manifest vision model is missing on disk, fetch and SHA-256 verify it on demand."""
    if is_airgapped_mode() or is_preview_download_mode():
        return None
    target_stem = Path(str(filename_or_stem)).stem
    manifest = load_asset_manifest()
    matched = None
    for spec in manifest["assets"]:
        probe_p = Path(str(spec.get("local_probe") or ""))
        if spec.get("asset_id") == filename_or_stem or probe_p.name == filename_or_stem or probe_p.stem == target_stem:
            matched = spec
            break
    if matched is None or not is_asset_enabled(str(matched["asset_id"])):
        return None
    existing = resolve_offline_asset_file(matched, project_root=default_asset_dest_root())
    if existing is not None and existing.is_file():
        return existing
    urls = list(matched.get("download_urls") or [])
    if not urls:
        return None
    dest = default_asset_dest_root() / str(matched["local_probe"])
    res = download_asset_resumable(
        asset_id=str(matched["asset_id"]),
        urls=urls,
        dest_path=dest,
        expected_sha256=str(matched.get("sha256") or "").strip() or None,
    )
    if res.get("status") == "installed" and dest.is_file():
        with install_lock:
            cur = catalog.get(str(matched["asset_id"]))
            if cur:
                cur["status"] = "installed"
                cur["downloaded_mb"] = cur["total_mb"]
                cur["pct"] = 100.0
                cur["sha256_verified"] = True
                cur["resolved_path"] = str(dest)
                cur["error_message"] = ""
        return dest.resolve()
    return None
