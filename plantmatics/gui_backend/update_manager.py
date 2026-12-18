"""In-app SemVer update checker, resumable SHA-256 updater downloader, and restart handoff manager."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import threading
from typing import Any, Dict, Optional
import urllib.error
import urllib.request

from plantmatics.core.config.version import MIN_SHELL_VERSION, PLANTMATICS_VERSION, is_newer_version, parse_semver
from plantmatics.gui_backend.native_shell_updater import NativeShellUpdater
from plantmatics.packaging_tools.bundle_packager import detect_host_platform
from plantmatics.packaging_tools.resumable_downloader import (
    AirGappedNetworkError,
    ChecksumMismatchError,
    build_verified_ssl_context,
    compute_file_sha256,
    download_asset_resumable,
    is_airgapped_mode,
)

DEFAULT_STABLE_FEED_URL = "https://github.com/Plantatsrophe/Plantmatics/releases/latest/download/latest.json"
DEFAULT_BETA_FEED_URL = "https://raw.githubusercontent.com/Plantatsrophe/Plantmatics/updater-feeds/latest-beta.json"
DEFAULT_RELEASES_API_URL = "https://api.github.com/repos/Plantatsrophe/Plantmatics/releases?per_page=10"

_PLATFORM_LOOKUP_ORDER = {
    "macos-arm64": ("darwin-aarch64", "macos-arm64"),
    "macos-x86_64": ("darwin-x86_64", "macos-x86_64"),
    "windows-x86_64": ("windows-x86_64",),
    "linux-x86_64": ("linux-x86_64",),
    "linux-aarch64": ("linux-aarch64",),
}


def _atomic_write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _fetch_json_url(url: str, timeout_s: float = 8.0) -> Dict[str, Any]:
    req = urllib.request.Request(url, headers={"User-Agent": f"Plantmatics-Updater/{PLANTMATICS_VERSION}"})
    is_loopback = url.startswith("http://127.0.0.1") or url.startswith("http://localhost")
    https_handler = urllib.request.HTTPSHandler(context=build_verified_ssl_context())
    opener = (
        urllib.request.build_opener(urllib.request.ProxyHandler({}), https_handler)
        if is_loopback
        else urllib.request.build_opener(https_handler)
    )
    with opener.open(req, timeout=timeout_s) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _fetch_latest_prerelease_feed(*, prefer_beta: bool = False) -> Optional[Dict[str, Any]]:
    """Fallback to GitHub Releases API so in-app updates still work while all releases are Pre-releases."""
    rels = _fetch_json_url(DEFAULT_RELEASES_API_URL)
    if not isinstance(rels, list):
        return None
    wanted = ("latest-beta.json", "latest.json") if prefer_beta else ("latest.json",)
    for rel in rels:
        if not isinstance(rel, dict) or rel.get("draft"):
            continue
        assets = {str(a.get("name") or ""): str(a.get("browser_download_url") or "") for a in (rel.get("assets") or []) if isinstance(a, dict)}
        for fname in wanted:
            if assets.get(fname):
                return _fetch_json_url(assets[fname])
    return None


class AppUpdateManager:
    """Manages persistent update preferences, remote feed checks, SHA-256 staging, and restart handoff."""

    def __init__(self, workspace_root: Path, *, current_version: str = PLANTMATICS_VERSION) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.current_version = str(current_version)
        self.prefs_path = self.workspace_root / ".plantmatics_updater_prefs.json"
        self.updates_dir = self.workspace_root / "updates"
        self.native_shell = NativeShellUpdater(self.workspace_root)
        self._lock = threading.RLock()
        self._prefs: Dict[str, Any] = self._load_prefs()
        self._state: Dict[str, Any] = {
            "state": "idle", "latest_version": self.current_version, "min_shell_version": MIN_SHELL_VERSION,
            "update_available": False, "release_notes": "", "pub_date": "", "download_url": "",
            "expected_sha256": "", "download_pct": 0.0, "downloaded_mb": 0.0, "total_mb": 0.0,
            "speed_mbps": 0.0, "sha256_verified": False, "staged_installer_path": "",
            "pending_restart": False, "error_message": "",
        }

    def _load_prefs(self) -> Dict[str, Any]:
        defaults = {
            "channel": "stable", "auto_check": True, "auto_download": False,
            "feed_url": "", "skipped_version": "", "last_checked_utc": "",
        }
        if self.prefs_path.is_file():
            try:
                loaded = json.loads(self.prefs_path.read_text(encoding="utf-8"))
                if isinstance(loaded, dict):
                    defaults.update({k: loaded[k] for k in defaults if k in loaded})
            except Exception:
                pass
        return defaults

    def _save_prefs(self) -> None:
        _atomic_write_json(self.prefs_path, self._prefs)

    def _resolve_effective_feed_url(self, override: Optional[str] = None) -> str:
        if override and override.strip():
            return override.strip()
        env_feed = str(os.environ.get("PLANTMATICS_UPDATE_FEED_URL", "")).strip()
        if env_feed:
            return env_feed
        saved = str(self._prefs.get("feed_url") or "").strip()
        if saved:
            return saved
        return DEFAULT_BETA_FEED_URL if self._prefs.get("channel") == "beta" else DEFAULT_STABLE_FEED_URL

    def has_pending_update_handoff(self) -> bool:
        return (self.updates_dir / "pending_update_apply.json").is_file()

    def get_status(self) -> Dict[str, Any]:
        host_plat = detect_host_platform()
        app_flavor = str(os.environ.get("PLANTMATICS_APP_FLAVOR", "")).strip().lower()
        if app_flavor not in {"core", "offline"}:
            app_flavor = "offline" if os.environ.get("PLANTMATICS_OFFLINE_BUNDLE_DIR") else "core"
        with self._lock:
            target_ver = str(self._state.get("latest_version") or self.current_version).strip() or self.current_version
            release_tag_ver = target_ver if is_newer_version(target_ver, self.current_version) else self.current_version
            req_shell = str(self._state.get("min_shell_version") or MIN_SHELL_VERSION).strip() or MIN_SHELL_VERSION
            shell_info = self.native_shell.get_status(self.current_version, release_tag_ver, min_shell_version=req_shell)
            return {
                "current_version": self.current_version,
                "shell_version": shell_info["shell_version"],
                "min_shell_version": shell_info["min_shell_version"],
                "package_format": shell_info["package_format"],
                "shell_outdated": shell_info["shell_outdated"],
                "shell_update_required": shell_info["shell_outdated"],
                "native_shell_supported": shell_info["supported"],
                "native_shell_update": shell_info["native_shell_update"],
                "native_release_url": f"https://github.com/Plantatsrophe/Plantmatics/releases/tag/v{release_tag_ver}",
                "platform": host_plat, "app_flavor": app_flavor, "airgapped_mode": is_airgapped_mode(),
                "channel": self._prefs["channel"], "auto_check": bool(self._prefs["auto_check"]),
                "auto_download": bool(self._prefs["auto_download"]), "feed_url": str(self._prefs["feed_url"] or ""),
                "effective_feed_url": self._resolve_effective_feed_url(),
                "skipped_version": str(self._prefs["skipped_version"] or ""),
                "last_checked_utc": str(self._prefs["last_checked_utc"] or ""),
                **self._state,
            }

    def start_native_shell_install(self, *, target_version: Optional[str] = None, release_base_url: Optional[str] = None) -> Dict[str, Any]:
        with self._lock:
            latest = str(self._state.get("latest_version") or self.current_version).strip() or self.current_version
        ver = target_version or (latest if is_newer_version(latest, self.current_version) else self.current_version)
        port = int(os.environ.get("PLANTMATICS_GUI_PORT", "8765") or "8765")
        self.native_shell.start_install(target_version=ver, release_base_url=release_base_url, port=port)
        return self.get_status()

    def update_preferences(
        self, *, channel: Optional[str] = None, auto_check: Optional[bool] = None,
        auto_download: Optional[bool] = None, feed_url: Optional[str] = None, skipped_version: Optional[str] = None,
    ) -> Dict[str, Any]:
        with self._lock:
            if channel is not None:
                c = str(channel).strip().lower()
                if c not in {"stable", "beta"}:
                    raise ValueError("Update channel must be 'stable' or 'beta'.")
                self._prefs["channel"] = c
            if auto_check is not None:
                self._prefs["auto_check"] = bool(auto_check)
            if auto_download is not None:
                self._prefs["auto_download"] = bool(auto_download)
            if feed_url is not None:
                cleaned = str(feed_url).strip()
                if cleaned and not (cleaned.startswith("https://") or cleaned.startswith("http://127.0.0.1") or cleaned.startswith("http://localhost")):
                    raise ValueError("Custom update feed URL must start with https:// or http://127.0.0.1.")
                self._prefs["feed_url"] = cleaned
            if skipped_version is not None:
                self._prefs["skipped_version"] = str(skipped_version).strip()
            self._save_prefs()
        return self.get_status()

    def check_for_updates(self, *, feed_override_url: Optional[str] = None) -> Dict[str, Any]:
        now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        if is_airgapped_mode():
            with self._lock:
                self._prefs["last_checked_utc"] = now_utc
                self._save_prefs()
                self._state.update({
                    "state": "airgapped",
                    "update_available": False,
                    "error_message": "Air-gapped offline mode is active; online update checks are disabled.",
                })
            return self.get_status()

        eff_url = self._resolve_effective_feed_url(feed_override_url)
        is_default_github = eff_url in {DEFAULT_STABLE_FEED_URL, DEFAULT_BETA_FEED_URL}
        feed: Optional[Dict[str, Any]] = None
        try:
            feed = _fetch_json_url(eff_url)
        except urllib.error.HTTPError as err:
            if err.code == 404 and eff_url == DEFAULT_BETA_FEED_URL:
                try:
                    feed = _fetch_latest_prerelease_feed(prefer_beta=True)
                except Exception:
                    feed = None
            if feed is None:
                with self._lock:
                    self._prefs["last_checked_utc"] = now_utc
                    self._save_prefs()
                    if err.code == 404 and is_default_github:
                        self._state.update({"state": "up_to_date", "latest_version": self.current_version, "update_available": False, "release_notes": "You are running the latest available Plantmatics release.", "error_message": ""})
                    else:
                        self._state.update({"state": "error", "update_available": False, "error_message": f"Update server returned HTTP {err.code}."})
                return self.get_status()
        except Exception as exc:
            with self._lock:
                self._prefs["last_checked_utc"] = now_utc
                self._save_prefs()
                self._state.update({
                    "state": "error",
                    "update_available": False,
                    "error_message": f"Could not reach update feed: {exc}",
                })
            return self.get_status()

        candidate_ver = str(feed.get("version") or self.current_version).strip()
        raw_min_shell = str(feed.get("min_shell_version") or "").strip()
        req_shell = MIN_SHELL_VERSION
        if raw_min_shell:
            try:
                parse_semver(raw_min_shell)
                if is_newer_version(raw_min_shell, req_shell):
                    req_shell = raw_min_shell
            except ValueError:
                pass
        host_plat = detect_host_platform()
        platforms = feed.get("platforms") or {}
        plat_entry: Dict[str, Any] = {}
        for alias in _PLATFORM_LOOKUP_ORDER.get(host_plat, (host_plat,)):
            if alias in platforms and isinstance(platforms[alias], dict):
                plat_entry = platforms[alias]
                break
        if not plat_entry and platforms:
            plat_entry = next(iter(platforms.values()))

        newer = is_newer_version(candidate_ver, self.current_version)
        trigger_auto_dl = False
        with self._lock:
            self._prefs["last_checked_utc"] = now_utc
            self._save_prefs()
            if newer and candidate_ver != str(self._prefs.get("skipped_version") or ""):
                dl_url = str(plat_entry.get("fallback_tarball_url") or plat_entry.get("url") or "")
                self._state.update({
                    "state": "update_available", "latest_version": candidate_ver,
                    "min_shell_version": req_shell, "update_available": True,
                    "release_notes": str(feed.get("notes") or f"Plantmatics {candidate_ver} update."),
                    "pub_date": str(feed.get("pub_date") or ""), "download_url": dl_url,
                    "expected_sha256": str(plat_entry.get("sha256") or ""),
                    "total_mb": float(plat_entry.get("size_mb") or 0.0), "download_pct": 0.0,
                    "downloaded_mb": 0.0, "sha256_verified": False, "staged_installer_path": "",
                    "pending_restart": False, "error_message": "",
                })
                shell_req = bool(self.native_shell.get_status(self.current_version, candidate_ver, min_shell_version=req_shell)["shell_outdated"])
                trigger_auto_dl = bool(self._prefs.get("auto_download") and dl_url and not shell_req)
            else:
                self._state.update({
                    "state": "up_to_date", "latest_version": candidate_ver,
                    "min_shell_version": req_shell, "update_available": False,
                    "release_notes": str(feed.get("notes") or "Plantmatics is up to date."),
                    "pub_date": str(feed.get("pub_date") or ""), "error_message": "",
                })

        if trigger_auto_dl:
            return self.start_download()
        return self.get_status()

    def _download_worker(self, url: str, dest: Path, expected_sha: str, version: str) -> None:
        def _on_progress(done_b: int, total_b: int, mbps: float) -> None:
            with self._lock:
                self._state["downloaded_mb"] = round(done_b / (1024.0 * 1024.0), 2)
                if total_b > 0:
                    self._state["total_mb"] = round(total_b / (1024.0 * 1024.0), 2)
                    self._state["download_pct"] = round(min(99.5, (done_b / total_b) * 100.0), 1)
                self._state["speed_mbps"] = round(mbps, 1)

        try:
            res = download_asset_resumable(
                asset_id=f"plantmatics_update_{version}",
                urls=[url],
                dest_path=dest,
                expected_sha256=expected_sha or None,
                progress_cb=_on_progress,
            )
            with self._lock:
                self._state.update({
                    "state": "ready_to_restart",
                    "download_pct": 100.0,
                    "downloaded_mb": round(res["total_bytes"] / (1024.0 * 1024.0), 2),
                    "total_mb": round(res["total_bytes"] / (1024.0 * 1024.0), 2),
                    "speed_mbps": 0.0,
                    "sha256_verified": bool(res["sha256_verified"]),
                    "expected_sha256": str(res["sha256"]),
                    "staged_installer_path": str(res["dest_path"]),
                    "error_message": "",
                })
        except (ChecksumMismatchError, AirGappedNetworkError, Exception) as exc:
            with self._lock:
                self._state.update({
                    "state": "error",
                    "speed_mbps": 0.0,
                    "sha256_verified": False,
                    "error_message": str(exc),
                })

    def start_download(self) -> Dict[str, Any]:
        if is_airgapped_mode():
            raise AirGappedNetworkError("Update download blocked while PLANTMATICS_AIRGAPPED=1 is active.")
        with self._lock:
            if not self._state.get("update_available") or not self._state.get("download_url"):
                raise ValueError("No downloadable update is currently staged; check for updates first.")
            if self._state.get("state") in {"downloading", "ready_to_restart"}:
                return self.get_status()
            url = str(self._state["download_url"])
            ver = str(self._state["latest_version"])
            sha = str(self._state.get("expected_sha256") or "")
            filename = Path(url.split("?", 1)[0]).name or f"plantmatics-{ver}-update.tar.gz"
            dest = self.updates_dir / f"v{ver}" / filename
            self._state.update({
                "state": "downloading",
                "download_pct": 0.0,
                "downloaded_mb": 0.0,
                "speed_mbps": 0.0,
                "error_message": "",
            })
        threading.Thread(target=self._download_worker, args=(url, dest, sha, ver), daemon=True).start()
        return self.get_status()

    def apply_staged_update(self) -> Dict[str, Any]:
        with self._lock:
            staged_str = str(self._state.get("staged_installer_path") or "")
            expected_sha = str(self._state.get("expected_sha256") or "").lower()
            target_ver = str(self._state.get("latest_version") or "")
        if not staged_str or not Path(staged_str).is_file():
            raise ValueError("No verified staged installer exists on disk; download the update first.")
        staged_path = Path(staged_str)
        actual_sha = compute_file_sha256(staged_path)
        if expected_sha and actual_sha != expected_sha:
            raise ChecksumMismatchError(
                f"Staged update failed final SHA-256 check: expected {expected_sha}, got {actual_sha}."
            )
        handoff_path = self.updates_dir / "pending_update_apply.json"
        _atomic_write_json(
            handoff_path,
            {
                "from_version": self.current_version,
                "to_version": target_ver,
                "staged_installer_path": str(staged_path),
                "sha256": actual_sha,
                "requested_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            },
        )
        with self._lock:
            self._state["pending_restart"] = True
        status = self.get_status()
        status["applied_ready"] = True
        status["restart_required"] = True
        status["handoff_manifest"] = str(handoff_path)
        return status
