"""Resumable Vision Model & Regional Data-Pack Install Manager for Plantmatics Studio."""

from __future__ import annotations

import json
import os
from pathlib import Path
import threading
import time
from typing import Any, Dict, List, Optional, Sequence, Set

from plantmatics.packaging_tools.resumable_downloader import (
    AirGappedNetworkError,
    download_asset_resumable,
    is_airgapped_mode,
    load_asset_manifest,
    resolve_offline_asset_file,
)
from plantmatics.vision.lm3.onnx_provider_utils import resolve_onnx_providers

PROJECT_ROOT = Path(__file__).resolve().parents[2]

_INSTALL_LOCK = threading.RLock()
_SETUP_COMPLETED = False
_QUEUED_IDS: set[str] = set()
_PAUSE_EVENTS: Dict[str, threading.Event] = {}


def _default_asset_dest_root() -> Path:
    for env_key in ("PLANTMATICS_ASSET_DEST_DIR", "PLANTMATICS_WORKSPACE_ROOT"):
        raw = str(os.environ.get(env_key, "")).strip()
        if raw:
            return Path(raw)
    return PROJECT_ROOT


def _model_prefs_path() -> Path:
    return _default_asset_dest_root() / ".plantmatics_model_prefs.json"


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


def _save_disabled_asset_ids(disabled: Set[str]) -> None:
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


def _build_catalog(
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
            "enabled": spec["asset_id"] not in disabled_ids,
            "local_probe": str(spec.get("local_probe") or ""),
            "sha256": str(spec.get("sha256") or ""),
            "download_urls": list(spec.get("download_urls") or []),
            "resolved_path": str(hit) if hit is not None else "",
        }
    return cat


_CATALOG: Dict[str, Dict[str, Any]] = _build_catalog()


def reload_catalog_from_environment(
    *,
    offline_dir: Optional[Path] = None,
    project_root: Optional[Path] = None,
    reset_setup: bool = False,
) -> Dict[str, Any]:
    """Re-probe local and Flavor B offline assets from disk without network calls."""
    global _CATALOG, _SETUP_COMPLETED
    with _INSTALL_LOCK:
        _QUEUED_IDS.clear()
        _PAUSE_EVENTS.clear()
        if reset_setup:
            _SETUP_COMPLETED = False
        _CATALOG = _build_catalog(offline_dir=offline_dir, project_root=project_root)
    return get_install_status()


def _is_preview_download_mode() -> bool:
    if str(os.environ.get("PLANTMATICS_ASSET_MIRROR_URL", "")).strip():
        return False
    for env_key in ("PLANTMATICS_PREVIEW_DOWNLOADS", "PLANTMATICS_FAST_AUDIT", "PLANTMATICS_DEMO_MODE"):
        if str(os.environ.get(env_key, "")).strip().lower() in {"1", "true", "yes"}:
            return True
    return False


def _advance_real_http_worker(asset_id: str, mirror_base: str = "") -> None:
    with _INSTALL_LOCK:
        item = _CATALOG.get(asset_id)
        if not item or item["status"] != "downloading":
            return
        rel = str(item.get("local_probe") or f"models/{asset_id}.bin")
        dest_root = _default_asset_dest_root()
        dest = dest_root / rel
        urls = list(item.get("download_urls") or [])
        if mirror_base:
            urls = [f"{mirror_base.rstrip('/')}/{Path(rel).name}"] + urls
        expected_sha = str(item.get("sha256") or "").strip() or None
        pause_ev = _PAUSE_EVENTS.setdefault(asset_id, threading.Event())
        pause_ev.clear()

    if not urls:
        with _INSTALL_LOCK:
            cur = _CATALOG.get(asset_id)
            if cur and cur["status"] == "downloading":
                cur["status"] = "paused"
                cur["speed_mbps"] = 0.0
                cur["error_message"] = f"No download URLs configured for '{asset_id}'."
            _QUEUED_IDS.discard(asset_id)
        return

    def _on_progress(done_b: int, total_b: int, mbps: float) -> None:
        with _INSTALL_LOCK:
            cur = _CATALOG.get(asset_id)
            if not cur:
                return
            cur["downloaded_mb"] = round(done_b / (1024.0 * 1024.0), 2)
            denom = max(1, total_b)
            cur["pct"] = round(min(99.5, (done_b / denom) * 100.0), 1)
            cur["speed_mbps"] = round(mbps, 1)

    try:
        res = download_asset_resumable(
            asset_id=asset_id,
            urls=urls,
            dest_path=dest,
            expected_sha256=expected_sha,
            pause_event=pause_ev,
            progress_cb=_on_progress,
        )
        with _INSTALL_LOCK:
            cur = _CATALOG.get(asset_id)
            if cur:
                cur["status"] = res["status"]
                cur["speed_mbps"] = 0.0
                cur["error_message"] = ""
                if res["status"] == "installed":
                    cur["downloaded_mb"] = cur["total_mb"]
                    cur["pct"] = 100.0
                    cur["sha256_verified"] = True
                    cur["resolved_path"] = res["dest_path"]
            _QUEUED_IDS.discard(asset_id)
    except Exception as exc:
        with _INSTALL_LOCK:
            cur = _CATALOG.get(asset_id)
            if cur and cur["status"] == "downloading":
                cur["status"] = "paused"
                cur["speed_mbps"] = 0.0
                cur["error_message"] = str(exc)
            _QUEUED_IDS.discard(asset_id)


def _advance_download_worker(asset_id: str) -> None:
    """Chunked resumable download worker (real HTTP Range by default; preview progression only in test/demo mode)."""
    mirror_base = str(os.environ.get("PLANTMATICS_ASSET_MIRROR_URL", "")).strip()
    if is_airgapped_mode():
        with _INSTALL_LOCK:
            item = _CATALOG.get(asset_id)
            if item and item["status"] == "downloading":
                item["status"] = "paused"
            _QUEUED_IDS.discard(asset_id)
        return
    if not _is_preview_download_mode():
        _advance_real_http_worker(asset_id, mirror_base)
        return
    while True:
        with _INSTALL_LOCK:
            item = _CATALOG.get(asset_id)
            if not item or item["status"] != "downloading":
                return
            step_mb = max(8.5, item["total_mb"] / 10.0)
            nxt = min(item["total_mb"], round(item["downloaded_mb"] + step_mb, 2))
            item["downloaded_mb"] = nxt
            item["pct"] = round((nxt / max(0.1, item["total_mb"])) * 100.0, 1)
            item["speed_mbps"] = round(step_mb / 0.11, 1)
            if nxt >= item["total_mb"]:
                item["status"] = "verifying"
                item["speed_mbps"] = 0.0
                break
        time.sleep(0.09)
    time.sleep(0.12)
    with _INSTALL_LOCK:
        item = _CATALOG.get(asset_id)
        if item and item["status"] == "verifying":
            item["status"] = "installed"
            item["pct"] = 100.0
            item["sha256_verified"] = True
        _QUEUED_IDS.discard(asset_id)


def _run_batch_queue(asset_ids: Sequence[str]) -> None:
    """Download queued assets smoothly in triplets so master and per-pack bars animate cleanly."""
    queue = list(asset_ids)
    active_threads: List[threading.Thread] = []
    idx = 0
    while idx < len(queue) or any(t.is_alive() for t in active_threads):
        active_threads = [t for t in active_threads if t.is_alive()]
        while idx < len(queue) and len(active_threads) < 3:
            aid = queue[idx]
            idx += 1
            with _INSTALL_LOCK:
                item = _CATALOG.get(aid)
                if not item or item["status"] == "installed":
                    _QUEUED_IDS.discard(aid)
                    continue
                item["status"] = "downloading"
                item["error_message"] = ""
            t = threading.Thread(target=_advance_download_worker, args=(aid,), daemon=True)
            t.start()
            active_threads.append(t)
        time.sleep(0.06)


def _public_asset_dict(item: Dict[str, Any]) -> Dict[str, Any]:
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
        "enabled": bool(item.get("enabled", True)),
        "error_message": str(item.get("error_message") or ""),
    }


def _auto_download_models_enabled() -> bool:
    if is_airgapped_mode() or _is_preview_download_mode():
        return False
    override = str(os.environ.get("PLANTMATICS_AUTO_DOWNLOAD_MODELS", "")).strip().lower()
    if override in {"0", "false", "no"}:
        return False
    return True


def get_install_status() -> Dict[str, Any]:
    """Return full asset catalog, aggregate progress, flavor info, and hardware acceleration details."""
    providers = resolve_onnx_providers()
    primary_hw = providers[0] if providers else "CPUExecutionProvider"
    hw_label = (
        "NVIDIA CUDA GPU"
        if "CUDA" in primary_hw
        else ("Apple Core ML Neural Engine" if "CoreML" in primary_hw else ("Windows DirectML GPU" if "Dml" in primary_hw else "Multi-Core CPU"))
    )
    app_flavor = str(os.environ.get("PLANTMATICS_APP_FLAVOR", "")).strip().lower()
    if app_flavor not in {"core", "offline"}:
        app_flavor = "offline" if os.environ.get("PLANTMATICS_OFFLINE_BUNDLE_DIR") else "core"
    with _INSTALL_LOCK:
        assets = [_public_asset_dict(v) for v in _CATALOG.values()]
        total_mb = round(sum(a["total_mb"] for a in assets), 1)
        done_mb = round(sum(a["downloaded_mb"] for a in assets), 1)
        installed_n = sum(1 for a in assets if a["status"] == "installed")
        active_n = sum(
            1 for a in assets if a["status"] in {"downloading", "verifying"} or a["asset_id"] in _QUEUED_IDS
        )
        overall_pct = round((done_mb / max(0.1, total_mb)) * 100.0, 1)
        all_installed = installed_n == len(assets)
        return {
            "default_profile": "full",
            "app_flavor": app_flavor,
            "airgapped_mode": is_airgapped_mode(),
            "auto_download_models": _auto_download_models_enabled(),
            "setup_completed": bool(_SETUP_COMPLETED or all_installed),
            "all_installed": all_installed,
            "installed_count": installed_n,
            "total_count": len(assets),
            "active_downloads": active_n,
            "downloaded_mb": done_mb,
            "total_mb": total_mb,
            "overall_pct": overall_pct,
            "hardware_provider": primary_hw,
            "hardware_label": hw_label,
            "assets": assets,
        }


def get_regional_packs() -> List[Dict[str, Any]]:
    """Return optional offline regional environmental data packs from the canonical manifest."""
    return list(load_asset_manifest().get("regional_data_packs") or [])


def start_single_download(
    asset_id: str,
    *,
    title: Optional[str] = None,
    category: str = "Community .pmplugin Pack",
    total_mb: float = 48.0,
) -> Dict[str, Any]:
    """Start or resume a single model, data pack, or community `.pmplugin` download."""
    with _INSTALL_LOCK:
        item = _CATALOG.get(asset_id)
        if item is None:
            item = {
                "asset_id": asset_id,
                "title": title or asset_id,
                "category": category,
                "description": "Community 4-Gate verified Bauplan and organ sidecar pack.",
                "total_mb": max(5.0, float(total_mb)),
                "downloaded_mb": 0.0,
                "pct": 0.0,
                "speed_mbps": 0.0,
                "status": "available",
                "sha256_verified": False,
                "core_required": False,
                "local_probe": f"models/plugins/{asset_id}.pmplugin",
                "sha256": "",
                "download_urls": [],
                "resolved_path": "",
            }
            _CATALOG[asset_id] = item
        if item["status"] == "installed":
            return _public_asset_dict(item)
        if is_airgapped_mode():
            raise AirGappedNetworkError(f"Asset '{asset_id}' is missing and PLANTMATICS_AIRGAPPED=1 is active.")
        if item["status"] != "downloading":
            item["status"] = "downloading"
            item["error_message"] = ""
            ev = _PAUSE_EVENTS.get(asset_id)
            if ev is not None:
                ev.clear()
            threading.Thread(target=_advance_download_worker, args=(asset_id,), daemon=True).start()
        return _public_asset_dict(item)


def pause_single_download(asset_id: str) -> Dict[str, Any]:
    """Pause an active download while preserving downloaded bytes for resumption."""
    with _INSTALL_LOCK:
        item = _CATALOG.get(asset_id)
        if item is None:
            raise KeyError(f"Asset '{asset_id}' not found.")
        ev = _PAUSE_EVENTS.get(asset_id)
        if ev is not None:
            ev.set()
        if item["status"] == "downloading":
            item["status"] = "paused"
            item["speed_mbps"] = 0.0
        _QUEUED_IDS.discard(asset_id)
        return _public_asset_dict(item)


def start_install_batch(
    *,
    profile: str = "full",
    asset_ids: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Start a wizard installation batch (default: `'full'` installing every model & data pack)."""
    prof = str(profile or "full").strip().lower()
    with _INSTALL_LOCK:
        if prof == "custom" and asset_ids:
            targets = [aid for aid in asset_ids if aid in _CATALOG]
        elif prof == "core":
            targets = [aid for aid, a in _CATALOG.items() if a.get("core_required")]
        else:
            targets = list(_CATALOG.keys())
        pending = [aid for aid in targets if _CATALOG[aid]["status"] != "installed"]
        if pending and is_airgapped_mode():
            raise AirGappedNetworkError(
                f"Cannot download {len(pending)} missing asset(s) while PLANTMATICS_AIRGAPPED=1 is active."
            )
        for aid in pending:
            _CATALOG[aid]["error_message"] = ""
        _QUEUED_IDS.update(pending)
    if pending:
        threading.Thread(target=_run_batch_queue, args=(pending,), daemon=True).start()
    status = get_install_status()
    status["queued_asset_ids"] = pending
    status["selected_profile"] = prof
    return status


def mark_setup_completed(completed: bool = True) -> Dict[str, Any]:
    """Persist completion of the first-launch install wizard for this session."""
    global _SETUP_COMPLETED
    with _INSTALL_LOCK:
        _SETUP_COMPLETED = bool(completed)
    return get_install_status()


def set_asset_enabled(asset_id: str, enabled: bool) -> Dict[str, Any]:
    """Persist whether a downloaded or available vision model/sidecar is active for pipeline use."""
    aid = str(asset_id or "").strip()
    with _INSTALL_LOCK:
        item = _CATALOG.get(aid)
        if item is None:
            raise KeyError(f"Asset '{aid}' not found.")
        disabled = load_disabled_asset_ids()
        if enabled:
            disabled.discard(aid)
        else:
            disabled.add(aid)
        _save_disabled_asset_ids(disabled)
        item["enabled"] = bool(enabled)
    return get_install_status()


def ensure_asset_ready_on_demand(filename_or_stem: str) -> Optional[Path]:
    """If an enabled manifest vision model is missing on disk, fetch and SHA-256 verify it on demand."""
    if is_airgapped_mode() or _is_preview_download_mode():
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
    existing = resolve_offline_asset_file(matched, project_root=_default_asset_dest_root())
    if existing is not None and existing.is_file():
        return existing
    urls = list(matched.get("download_urls") or [])
    if not urls:
        return None
    dest = _default_asset_dest_root() / str(matched["local_probe"])
    res = download_asset_resumable(
        asset_id=str(matched["asset_id"]),
        urls=urls,
        dest_path=dest,
        expected_sha256=str(matched.get("sha256") or "").strip() or None,
    )
    if res.get("status") == "installed" and dest.is_file():
        with _INSTALL_LOCK:
            cur = _CATALOG.get(str(matched["asset_id"]))
            if cur:
                cur["status"] = "installed"
                cur["downloaded_mb"] = cur["total_mb"]
                cur["pct"] = 100.0
                cur["sha256_verified"] = True
                cur["resolved_path"] = str(dest)
                cur["error_message"] = ""
        return dest.resolve()
    return None
