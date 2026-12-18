"""Verified 1-click Linux native desktop shell (.deb/.rpm) updater via PolicyKit (pkexec)."""

from __future__ import annotations

import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import threading
from typing import Any, Callable, Dict, Optional, Sequence
import urllib.request

from plantmatics.core.config.version import MIN_SHELL_VERSION, PLANTMATICS_VERSION, is_newer_version, parse_semver
from plantmatics.packaging_tools.resumable_downloader import (
    AirGappedNetworkError,
    ChecksumMismatchError,
    build_verified_ssl_context,
    compute_file_sha256,
    download_asset_resumable,
    is_airgapped_mode,
)

GITHUB_RELEASE_DL_PREFIX = "https://github.com/Plantatsrophe/Plantmatics/releases/download/"
_HEX64_RE = re.compile(r"^[0-9a-fA-F]{64}$")
_SAFE_VER_RE = re.compile(r"^[0-9A-Za-z][0-9A-Za-z.\-+]{0,40}$")


def _running_under_desktop_shell() -> bool:
    """Return True when the backend was launched by the Plantmatics desktop binary (or probe forced)."""
    if os.environ.get("PLANTMATICS_FORCE_SHELL_PROBE") == "1":
        return True
    try:
        comm = Path(f"/proc/{os.getppid()}/comm").read_text(encoding="utf-8", errors="ignore").strip().lower()
        return "plantmatics" in comm
    except Exception:
        return False


def _probe_installed_linux_shell() -> tuple[str, str]:
    """Return (package_format, installed_version) from dpkg/rpm when running under the Linux desktop shell."""
    if sys.platform != "linux" or os.environ.get("APPIMAGE"):
        return ("appimage" if os.environ.get("APPIMAGE") else "", "")
    probe_ver = _running_under_desktop_shell()
    if shutil.which("dpkg-query"):
        if not probe_ver:
            return ("deb", "")
        try:
            res = subprocess.run(
                ["dpkg-query", "-W", "-f=${Status}|${Version}\n", "plantmatics-studio"],
                capture_output=True, text=True, timeout=3, check=False,
            )
            if res.returncode == 0 and "install ok installed" in res.stdout:
                ver = res.stdout.strip().split("|", 1)[-1].strip()
                return ("deb", ver.split("-", 1)[0])
        except Exception:
            pass
    if shutil.which("rpm"):
        if not probe_ver:
            return ("rpm", "")
        try:
            res = subprocess.run(
                ["rpm", "-q", "--qf", "%{VERSION}", "plantmatics-studio"],
                capture_output=True, text=True, timeout=3, check=False,
            )
            if res.returncode == 0 and res.stdout.strip():
                return ("rpm", res.stdout.strip())
        except Exception:
            pass
    return ("", "")


def detect_linux_native_pkg_info(version: str) -> Optional[Dict[str, Any]]:
    """Detect supported Linux .deb/.rpm package metadata and pkexec install command."""
    if sys.platform != "linux" or os.environ.get("APPIMAGE"):
        return None
    pkexec = shutil.which("pkexec")
    if not pkexec:
        return None
    mach = platform.machine().lower()
    pkg_fmt, installed_ver = _probe_installed_linux_shell()
    if not pkg_fmt:
        if shutil.which("apt-get") and Path("/etc/debian_version").is_file():
            pkg_fmt = "deb"
        elif shutil.which("dnf") or shutil.which("rpm"):
            pkg_fmt = "rpm"
        else:
            return None

    if pkg_fmt == "deb":
        if mach in {"x86_64", "amd64"}:
            asset = f"Plantmatics.Studio_{version}_amd64.deb"
        elif mach in {"aarch64", "arm64"}:
            asset = f"Plantmatics.Studio_{version}_arm64.deb"
        else:
            return None
        apt_get = shutil.which("apt-get")
        dpkg = shutil.which("dpkg")
        if apt_get:
            cmd_prefix = [pkexec, apt_get, "install", "-y", "--reinstall"]
        elif dpkg:
            cmd_prefix = [pkexec, dpkg, "-i"]
        else:
            return None
        return {"format": "deb", "asset_name": asset, "installed_shell_version": installed_ver, "cmd_prefix": cmd_prefix}

    if pkg_fmt == "rpm" and mach in {"x86_64", "amd64"}:
        asset = f"Plantmatics.Studio-{version}-1.x86_64.rpm"
        dnf = shutil.which("dnf")
        rpm = shutil.which("rpm")
        if dnf:
            cmd_prefix = [pkexec, dnf, "install", "-y"]
        elif rpm:
            cmd_prefix = [pkexec, rpm, "-Uvh", "--replacepkgs"]
        else:
            return None
        return {"format": "rpm", "asset_name": asset, "installed_shell_version": installed_ver, "cmd_prefix": cmd_prefix}
    return None


def parse_sha256sums_for_asset(sums_text: str, asset_name: str) -> str:
    """Extract and validate the exact 64-hex SHA-256 digest for `asset_name` from SHA256SUMS.txt."""
    want = Path(asset_name).name
    for raw_line in sums_text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        digest = parts[0].strip().lower()
        fname = Path(parts[-1].lstrip("*")).name
        if fname == want:
            if not _HEX64_RE.match(digest):
                raise ChecksumMismatchError(f"Malformed SHA-256 entry for {want} in SHA256SUMS.txt.")
            return digest
    raise ChecksumMismatchError(f"Release SHA256SUMS.txt does not contain a verified checksum for {want}.")


def _fetch_text_url(url: str, timeout_s: float = 12.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": f"Plantmatics-ShellUpdater/{PLANTMATICS_VERSION}"})
    is_loopback = url.startswith("http://127.0.0.1") or url.startswith("http://localhost")
    https_handler = urllib.request.HTTPSHandler(context=build_verified_ssl_context())
    opener = (
        urllib.request.build_opener(urllib.request.ProxyHandler({}), https_handler)
        if is_loopback
        else urllib.request.build_opener(https_handler)
    )
    with opener.open(req, timeout=timeout_s) as resp:
        return resp.read().decode("utf-8", errors="replace")


def _spawn_detached_relaunch(port: int) -> None:
    """Terminate the current shell+sidecar after HTTP flush, wait for port free, and launch new binary."""
    exe_path = shutil.which("plantmatics-studio") or "/usr/bin/plantmatics-studio"
    if not Path(exe_path).is_file():
        return
    py_pid = os.getpid()
    parent_pid = os.getppid()
    helper = (
        "import os, signal, socket, subprocess, time; "
        f"py_pid, ppid, port, exe = {py_pid}, {parent_pid}, {int(port)}, {exe_path!r}; "
        "time.sleep(0.45); "
        "comm = '';\n"
        "try:\n"
        "    comm = open(f'/proc/{ppid}/comm').read().strip().lower()\n"
        "except Exception:\n"
        "    pass\n"
        "for pid, ok in ((py_pid, True), (ppid, 'plantmatics' in comm)):\n"
        "    if ok and pid > 1:\n"
        "        try: os.kill(pid, signal.SIGTERM)\n"
        "        except Exception: pass\n"
        "deadline = time.time() + 3.5\n"
        "while time.time() < deadline:\n"
        "    try:\n"
        "        with socket.create_connection(('127.0.0.1', port), timeout=0.12): time.sleep(0.1)\n"
        "    except OSError:\n"
        "        break\n"
        "subprocess.Popen([exe], start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)\n"
    )
    subprocess.Popen(
        [sys.executable, "-c", helper],
        start_new_session=True,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


class NativeShellUpdater:
    """Downloads, SHA-256 verifies, and installs Linux .deb/.rpm desktop shell packages via pkexec."""

    def __init__(self, workspace_root: Path) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.updates_dir = self.workspace_root / "updates"
        self._lock = threading.RLock()
        self._state: Dict[str, Any] = {
            "state": "idle", "target_version": "", "asset_name": "",
            "pct": 0.0, "downloaded_mb": 0.0, "total_mb": 0.0,
            "sha256_verified": False, "message": "", "error_message": "",
        }

    def get_status(
        self,
        current_version: str,
        latest_version: str,
        *,
        min_shell_version: Optional[str] = None,
    ) -> Dict[str, Any]:
        target_ver = latest_version if is_newer_version(latest_version, current_version) else current_version
        required_shell = MIN_SHELL_VERSION
        cand_min = str(min_shell_version or "").strip()
        if cand_min:
            try:
                parse_semver(cand_min)
                if is_newer_version(cand_min, required_shell):
                    required_shell = cand_min
            except ValueError:
                pass
        env_shell = str(os.environ.get("PLANTMATICS_SHELL_VERSION", "")).strip()
        env_fmt = str(os.environ.get("PLANTMATICS_PACKAGE_FORMAT", "")).strip()
        pkg_info = detect_linux_native_pkg_info(target_ver)
        installed_shell = env_shell or (pkg_info["installed_shell_version"] if pkg_info else "")
        pkg_fmt = (pkg_info["format"] if pkg_info else "") or env_fmt
        shell_outdated = bool(installed_shell and is_newer_version(required_shell, installed_shell))
        with self._lock:
            st = dict(self._state)
            if not st["target_version"]:
                st["target_version"] = target_ver
            if not st["asset_name"] and pkg_info:
                st["asset_name"] = pkg_info["asset_name"]
        return {
            "supported": bool(pkg_info is not None),
            "shell_version": installed_shell,
            "min_shell_version": required_shell,
            "package_format": pkg_fmt,
            "shell_outdated": shell_outdated,
            "native_shell_update": st,
        }

    def _run_worker(
        self,
        *,
        target_version: str,
        asset_name: str,
        cmd_prefix: Sequence[str],
        base_url: str,
        auto_relaunch: bool,
        port: int,
        installer_runner: Optional[Callable[[Sequence[str]], subprocess.CompletedProcess[str]]],
    ) -> None:
        tmp_pkg: Optional[Path] = None
        try:
            sums_url = f"{base_url.rstrip('/')}/SHA256SUMS.txt"
            pkg_url = f"{base_url.rstrip('/')}/{asset_name}"
            with self._lock:
                self._state.update({"state": "verifying", "message": f"Fetching release checksums for v{target_version}..."})
            expected_sha = parse_sha256sums_for_asset(_fetch_text_url(sums_url), asset_name)

            dest = self.updates_dir / f"v{target_version}" / asset_name
            with self._lock:
                self._state.update({"state": "downloading", "pct": 0.0, "downloaded_mb": 0.0, "total_mb": 0.0, "message": f"Downloading {asset_name}..."})

            def _on_prog(done_b: int, total_b: int, _mbps: float) -> None:
                with self._lock:
                    self._state["downloaded_mb"] = round(done_b / (1024.0 * 1024.0), 1)
                    if total_b > 0:
                        self._state["total_mb"] = round(total_b / (1024.0 * 1024.0), 1)
                        self._state["pct"] = round(min(94.0, (done_b / total_b) * 94.0), 1)

            dl_res = download_asset_resumable(
                asset_id=f"plantmatics_shell_{target_version}",
                urls=[pkg_url], dest_path=dest, expected_sha256=expected_sha, progress_cb=_on_prog,
            )
            with self._lock:
                self._state.update({
                    "state": "verifying", "pct": 95.0,
                    "downloaded_mb": round(dl_res["total_bytes"] / (1024.0 * 1024.0), 1),
                    "total_mb": round(dl_res["total_bytes"] / (1024.0 * 1024.0), 1),
                    "message": "Verifying SHA-256 digest before system install...",
                })
            ext = Path(asset_name).suffix or ".deb"
            fd, tmp_name = tempfile.mkstemp(prefix=f"plantmatics_shell_{target_version}_", suffix=ext, dir="/tmp")
            os.close(fd)
            tmp_pkg = Path(tmp_name)
            shutil.copy2(dest, tmp_pkg)
            os.chmod(tmp_pkg, 0o644)
            if compute_file_sha256(tmp_pkg) != expected_sha:
                raise ChecksumMismatchError("Staged desktop package failed final SHA-256 verification.")

            with self._lock:
                self._state.update({
                    "state": "installing", "pct": 97.0, "sha256_verified": True,
                    "message": "Waiting for Ubuntu/Linux administrator password prompt to install desktop shell...",
                })
            cmd = [*cmd_prefix, str(tmp_pkg)]
            run_fn = installer_runner or (lambda c: subprocess.run(c, capture_output=True, text=True, timeout=600, check=False))
            proc = run_fn(cmd)
            if proc.returncode in {126, 127}:
                with self._lock:
                    self._state.update({
                        "state": "cancelled", "pct": 0.0,
                        "message": "Administrator authentication cancelled.",
                        "error_message": "Authentication was cancelled — desktop shell was not upgraded.",
                    })
                return
            if proc.returncode != 0:
                detail = (proc.stderr or proc.stdout or "").strip().splitlines()
                tail = detail[-1] if detail else f"Package installer exited with code {proc.returncode}."
                raise RuntimeError(tail)

            with self._lock:
                self._state.update({
                    "state": "relaunching" if auto_relaunch else "installed",
                    "pct": 100.0, "sha256_verified": True, "error_message": "",
                    "message": (
                        f"Desktop shell v{target_version} installed! Relaunching Plantmatics Studio..."
                        if auto_relaunch
                        else f"Desktop shell v{target_version} installed."
                    ),
                })
            if auto_relaunch:
                _spawn_detached_relaunch(port)
        except Exception as exc:
            with self._lock:
                self._state.update({
                    "state": "error", "error_message": str(exc),
                    "message": f"Desktop shell upgrade failed: {exc}",
                })
        finally:
            if tmp_pkg is not None:
                try:
                    tmp_pkg.unlink(missing_ok=True)
                except Exception:
                    pass

    def start_install(
        self,
        *,
        target_version: str,
        release_base_url: Optional[str] = None,
        auto_relaunch: bool = True,
        port: int = 8765,
        pkg_info_override: Optional[Dict[str, Any]] = None,
        installer_runner: Optional[Callable[[Sequence[str]], subprocess.CompletedProcess[str]]] = None,
    ) -> Dict[str, Any]:
        if is_airgapped_mode():
            raise AirGappedNetworkError("Desktop shell upgrade blocked while PLANTMATICS_AIRGAPPED=1 is active.")
        ver = str(target_version).strip().lstrip("vV")
        if not _SAFE_VER_RE.match(ver):
            raise ValueError(f"Invalid target release version: {target_version!r}")
        pkg_info = pkg_info_override if pkg_info_override is not None else detect_linux_native_pkg_info(ver)
        if not pkg_info:
            raise ValueError("One-click native desktop shell install is only available on Linux .deb/.rpm systems with pkexec.")
        base_url = (release_base_url or f"{GITHUB_RELEASE_DL_PREFIX}v{ver}").strip()
        allowed = (
            base_url.startswith(GITHUB_RELEASE_DL_PREFIX)
            or base_url.startswith("http://127.0.0.1:")
            or base_url.startswith("http://localhost:")
        )
        if not allowed:
            raise ValueError("Desktop shell package URL must point to official Plantmatics GitHub Releases.")

        with self._lock:
            if self._state.get("state") in {"downloading", "verifying", "installing", "relaunching"}:
                return dict(self._state)
            self._state.update({
                "state": "downloading", "target_version": ver, "asset_name": pkg_info["asset_name"],
                "pct": 0.0, "downloaded_mb": 0.0, "total_mb": 0.0, "sha256_verified": False,
                "message": f"Starting verified download of {pkg_info['asset_name']}...", "error_message": "",
            })
        threading.Thread(
            target=self._run_worker,
            kwargs={
                "target_version": ver, "asset_name": pkg_info["asset_name"],
                "cmd_prefix": pkg_info["cmd_prefix"], "base_url": base_url,
                "auto_relaunch": auto_relaunch, "port": port, "installer_runner": installer_runner,
            },
            daemon=True,
        ).start()
        with self._lock:
            return dict(self._state)
