"""Optional GPU Acceleration runtime manager for Plantmatics Studio (CUDA / DirectML / CoreML).

Keeps default desktop installers compact and CPU-safe (`onnxruntime`), while letting users
with compatible NVIDIA CUDA (Linux/Windows) or DirectML (Windows AMD/Intel) hardware
opt-in to GPU acceleration inside their unpacked embedded runtime with automatic CPU rollback.
Apple Silicon (macOS arm64) activates CoreML automatically without extra downloads.
"""

from __future__ import annotations

from dataclasses import replace
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import threading
import time
from typing import Any, Dict, List, Optional

from plantmatics.core.config.compute_profiles import load_compute_settings, save_compute_settings
from plantmatics.core.runtime.tls_utils import ensure_relocated_ca_bundle, resolve_ca_bundle_path
from plantmatics.packaging_tools.resumable_downloader import is_airgapped_mode

_LOCK = threading.RLock()
_STATE: Dict[str, Any] = {
    "state": "idle",  # idle | installing | verifying | active | cpu_fallback | error
    "progress_pct": 0,
    "message": "",
    "last_error": "",
    "target_package": "",
    "restart_required": False,
}


def _probe_onnx_providers_local() -> List[str]:
    try:
        import onnxruntime as ort  # type: ignore[import-untyped]
        return list(ort.get_available_providers())
    except Exception:
        return ["CPUExecutionProvider"]


def _probe_nvidia_gpu() -> Optional[Dict[str, Any]]:
    smi = shutil.which("nvidia-smi")
    if smi:
        try:
            proc = subprocess.run(
                [smi, "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"],
                capture_output=True,
                text=True,
                timeout=4,
                check=False,
            )
            if proc.returncode == 0 and proc.stdout.strip():
                line = proc.stdout.strip().splitlines()[0]
                parts = [p.strip() for p in line.split(",")]
                name = parts[0] if parts else "NVIDIA GPU"
                vram_gb = round(float(parts[1]) / 1024.0, 1) if len(parts) > 1 and parts[1].replace(".", "", 1).isdigit() else 0.0
                return {"vendor": "NVIDIA", "name": name, "vram_gb": vram_gb, "backend": "cuda"}
        except Exception:
            pass
    if Path("/dev/nvidia0").exists():
        return {"vendor": "NVIDIA", "name": "NVIDIA CUDA GPU", "vram_gb": 0.0, "backend": "cuda"}
    return None


def _probe_windows_gpu() -> Optional[Dict[str, Any]]:
    if platform.system().lower() != "windows":
        return None
    try:
        proc = subprocess.run(
            ["powershell", "-NoProfile", "-Command", "(Get-CimInstance Win32_VideoController | Select-Object -First 1 -ExpandProperty Name)"],
            capture_output=True,
            text=True,
            timeout=4,
            check=False,
        )
        name = proc.stdout.strip() if proc.returncode == 0 else ""
        if name:
            return {"vendor": "Windows GPU", "name": name, "vram_gb": 0.0, "backend": "directml"}
    except Exception:
        pass
    return {"vendor": "Windows GPU", "name": "DirectML-capable GPU", "vram_gb": 0.0, "backend": "directml"}


def detect_gpu_acceleration_profile(
    *,
    os_name: Optional[str] = None,
    arch: Optional[str] = None,
    providers: Optional[List[str]] = None,
    nvidia_info: Optional[Dict[str, Any]] = None,
    probe_nvidia: bool = True,
) -> Dict[str, Any]:
    """Detect OS/hardware GPU acceleration capability and recommended ONNX Runtime package."""
    sys_os = (os_name or platform.system()).lower()
    mach = (arch or platform.machine()).lower()
    avail = list(providers) if providers is not None else _probe_onnx_providers_local()

    has_cuda = "CUDAExecutionProvider" in avail
    has_dml = "DmlExecutionProvider" in avail
    has_coreml = "CoreMLExecutionProvider" in avail
    gpu_active = has_cuda or has_dml or has_coreml

    if sys_os == "darwin" and mach in {"arm64", "aarch64"}:
        return {
            "os": "macos",
            "arch": mach,
            "detected_gpu": "Apple Silicon Neural Engine / Metal (CoreML)",
            "recommended_backend": "coreml",
            "recommended_package": "onnxruntime (CoreML built-in)",
            "built_in_automatic": True,
            "can_enable": True,
            "gpu_provider_active": has_coreml,
            "active_providers": avail,
            "note": "Apple Silicon uses CoreML automatically via the bundled ONNX Runtime — no extra download required.",
        }

    nv = nvidia_info if nvidia_info is not None else (_probe_nvidia_gpu() if probe_nvidia else None)
    if nv is not None and sys_os in {"linux", "windows"}:
        label = f"{nv['name']} ({nv['vram_gb']} GB)" if nv.get("vram_gb") else str(nv["name"])
        return {
            "os": sys_os,
            "arch": mach,
            "detected_gpu": label,
            "recommended_backend": "cuda",
            "recommended_package": "onnxruntime-gpu",
            "built_in_automatic": False,
            "can_enable": True,
            "gpu_provider_active": has_cuda,
            "active_providers": avail,
            "note": "Optional NVIDIA CUDA runtime (~180 MB download) installs into your local embedded Python runtime with automatic CPU fallback.",
        }

    if sys_os == "windows":
        wgpu = _probe_windows_gpu()
        return {
            "os": "windows",
            "arch": mach,
            "detected_gpu": wgpu["name"] if wgpu else "DirectML GPU",
            "recommended_backend": "directml",
            "recommended_package": "onnxruntime-directml",
            "built_in_automatic": False,
            "can_enable": True,
            "gpu_provider_active": has_dml,
            "active_providers": avail,
            "note": "Optional DirectML runtime accelerates AMD, Intel, and NVIDIA GPUs on Windows with safe CPU fallback.",
        }

    return {
        "os": sys_os,
        "arch": mach,
        "detected_gpu": "None detected (Multi-Core CPU active)",
        "recommended_backend": "cpu",
        "recommended_package": "onnxruntime",
        "built_in_automatic": False,
        "can_enable": False,
        "gpu_provider_active": gpu_active,
        "active_providers": avail,
        "note": "No compatible NVIDIA CUDA or DirectML GPU detected. Multi-core CPU ONNX Runtime is active.",
    }


def get_gpu_runtime_status() -> Dict[str, Any]:
    """Return live GPU acceleration status, detected hardware, and installer progress."""
    prof = detect_gpu_acceleration_profile()
    settings = load_compute_settings()
    with _LOCK:
        st = dict(_STATE)
    gpu_enabled = bool(prof["gpu_provider_active"] and settings.onnx_provider != "cpu")
    if st["state"] == "idle" and gpu_enabled:
        st["state"] = "active"
        st["progress_pct"] = 100
    return {
        **prof,
        "airgapped": is_airgapped_mode(),
        "gpu_enabled": gpu_enabled,
        "configured_provider": settings.onnx_provider,
        "job_state": st["state"],
        "progress_pct": st["progress_pct"],
        "message": st["message"] or prof["note"],
        "last_error": st["last_error"],
        "target_package": st["target_package"] or prof["recommended_package"],
        "restart_required": bool(st["restart_required"]),
    }


def _pip_env() -> Dict[str, str]:
    ensure_relocated_ca_bundle()
    env = dict(os.environ)
    ca = resolve_ca_bundle_path()
    if ca:
        env["SSL_CERT_FILE"] = ca
        env["REQUESTS_CA_BUNDLE"] = ca
        env["PIP_CERT"] = ca
    return env


def _verify_provider_subprocess(expected_provider: str) -> bool:
    code = "import json, onnxruntime as ort; print(json.dumps(ort.get_available_providers()))"
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=20, check=False)
    if proc.returncode != 0:
        return False
    try:
        provs = json.loads(proc.stdout.strip().splitlines()[-1])
        return expected_provider in provs
    except Exception:
        return False


def _install_gpu_package_worker(pkg_name: str, expected_provider: str) -> None:
    env = _pip_env()
    try:
        with _LOCK:
            _STATE.update(state="installing", progress_pct=25, message=f"Installing {pkg_name} into embedded runtime...", last_error="", target_package=pkg_name)
        proc = subprocess.run(
            [sys.executable, "-m", "pip", "install", "--no-input", "--upgrade", pkg_name],
            capture_output=True,
            text=True,
            env=env,
            timeout=300,
            check=False,
        )
        if proc.returncode != 0:
            err_tail = (proc.stderr or proc.stdout or "pip install failed").strip().splitlines()[-1]
            with _LOCK:
                _STATE.update(state="cpu_fallback", progress_pct=0, message="Install failed; kept CPU-safe onnxruntime.", last_error=err_tail)
            return

        with _LOCK:
            _STATE.update(state="verifying", progress_pct=75, message=f"Verifying {expected_provider}...")
        if _verify_provider_subprocess(expected_provider):
            save_compute_settings(
                replace(load_compute_settings(), onnx_provider="cuda" if "CUDA" in expected_provider else "dml")
            )
            with _LOCK:
                _STATE.update(
                    state="active",
                    progress_pct=100,
                    message=f"{expected_provider} verified and activated. Restart Plantmatics Studio if an older ONNX session is loaded.",
                    last_error="",
                    restart_required=True,
                )
            return

        # Automatic clean rollback to CPU-safe onnxruntime
        subprocess.run(
            [sys.executable, "-m", "pip", "uninstall", "-y", pkg_name],
            capture_output=True, text=True, env=env, timeout=120, check=False,
        )
        subprocess.run(
            [sys.executable, "-m", "pip", "install", "--no-input", "onnxruntime"],
            capture_output=True, text=True, env=env, timeout=180, check=False,
        )
        with _LOCK:
            _STATE.update(
                state="cpu_fallback",
                progress_pct=0,
                message=f"{expected_provider} could not initialize with current GPU drivers; safely rolled back to CPU onnxruntime.",
                last_error=f"{expected_provider} unavailable after install.",
                restart_required=False,
            )
    except Exception as exc:
        with _LOCK:
            _STATE.update(state="cpu_fallback", progress_pct=0, message="GPU install error; safely retained CPU onnxruntime.", last_error=str(exc))


def enable_gpu_acceleration(*, backend: str = "auto", dry_run: bool = False) -> Dict[str, Any]:
    """Enable GPU acceleration (or start async package install with CPU rollback)."""
    prof = detect_gpu_acceleration_profile()
    eff_backend = prof["recommended_backend"] if backend == "auto" else backend.strip().lower()
    if eff_backend == "coreml" or prof.get("built_in_automatic"):
        save_compute_settings(replace(load_compute_settings(), onnx_provider="coreml"))
        with _LOCK:
            _STATE.update(state="active", progress_pct=100, message="Apple Silicon CoreML acceleration is built in and active.", last_error="", restart_required=False)
        return get_gpu_runtime_status()

    if eff_backend not in {"cuda", "directml"}:
        with _LOCK:
            _STATE.update(state="cpu_fallback", progress_pct=0, message="No compatible CUDA or DirectML GPU detected; staying on CPU-safe onnxruntime.", last_error="")
        return get_gpu_runtime_status()

    expected_prov = "CUDAExecutionProvider" if eff_backend == "cuda" else "DmlExecutionProvider"
    pkg_name = "onnxruntime-gpu" if eff_backend == "cuda" else "onnxruntime-directml"
    if expected_prov in prof["active_providers"]:
        save_compute_settings(
            replace(load_compute_settings(), onnx_provider="cuda" if eff_backend == "cuda" else "dml")
        )
        with _LOCK:
            _STATE.update(state="active", progress_pct=100, message=f"{expected_prov} is already installed and active.", last_error="", restart_required=False)
        return get_gpu_runtime_status()

    if is_airgapped_mode():
        raise RuntimeError(f"Cannot install {pkg_name} while PLANTMATICS_AIRGAPPED=1 is active.")

    is_preview = dry_run or str(os.environ.get("PLANTMATICS_PREVIEW_DOWNLOADS", "")).strip().lower() in {"1", "true", "yes"}
    if is_preview:
        with _LOCK:
            _STATE.update(
                state="active",
                progress_pct=100,
                target_package=pkg_name,
                message=f"Preview verified: ready to install {pkg_name} ({expected_prov}) with automatic CPU fallback.",
                last_error="",
                restart_required=False,
            )
        return get_gpu_runtime_status()

    with _LOCK:
        if _STATE["state"] in {"installing", "verifying"}:
            return get_gpu_runtime_status()
        _STATE.update(state="installing", progress_pct=10, message=f"Queued installation of {pkg_name}...", last_error="", target_package=pkg_name)
    threading.Thread(target=_install_gpu_package_worker, args=(pkg_name, expected_prov), daemon=True).start()
    time.sleep(0.02)
    return get_gpu_runtime_status()


def disable_gpu_acceleration() -> Dict[str, Any]:
    """Revert ONNX Runtime compute preference cleanly back to CPU-safe mode."""
    save_compute_settings(replace(load_compute_settings(), onnx_provider="cpu"))
    with _LOCK:
        _STATE.update(state="idle", progress_pct=0, message="Reverted to CPU-safe ONNX Runtime (CPUExecutionProvider).", last_error="", restart_required=False)
    return get_gpu_runtime_status()
