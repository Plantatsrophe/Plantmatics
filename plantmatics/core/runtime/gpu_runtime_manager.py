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
from plantmatics.core.runtime.gpu_probes import (
    probe_combined_onnx_providers,
    probe_linux_amd_gpu,
    probe_nvidia_gpu_hardware,
    probe_onnx_providers_for_executable,
    probe_windows_video_controller,
)
from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot
from plantmatics.core.runtime.tls_utils import ensure_relocated_ca_bundle, resolve_ca_bundle_path
from plantmatics.packaging_tools.resumable_downloader import is_airgapped_mode
from plantmatics.pipeline.dag.engine_dag_plan import resolve_cross_os_python_executables
from plantmatics.vision.lm3.onnx_provider_utils import resolve_onnx_providers

_PROJECT_ROOT = Path(__file__).resolve().parents[3]
_BACKEND_SPEC: Dict[str, tuple[str, str]] = {
    "cuda": ("onnxruntime-gpu", "CUDAExecutionProvider"),
    "directml": ("onnxruntime-directml", "DmlExecutionProvider"),
    "rocm": ("onnxruntime-rocm", "ROCMExecutionProvider"),
}
_BACKEND_ALIASES: Dict[str, str] = {"dml": "directml", "mps": "coreml", "gpu": "cuda"}

_LOCK = threading.RLock()
_STATE: Dict[str, Any] = {
    "state": "idle",  # idle | installing | verifying | active | cpu_fallback | error
    "progress_pct": 0,
    "message": "",
    "last_error": "",
    "target_package": "",
    "restart_required": False,
}


def _resolve_target_python_executables() -> List[str]:
    """Return unique Python executables (current backend + dedicated LM3 vision venv if distinct)."""
    py_main, py_lm3 = resolve_cross_os_python_executables(_PROJECT_ROOT)
    seen: set[Path] = set()
    targets: List[str] = []
    for exe in (sys.executable, py_lm3, py_main):
        if not exe:
            continue
        p = Path(exe)
        if not p.is_file():
            continue
        res = p.resolve()
        if res not in seen:
            seen.add(res)
            targets.append(str(p))
    return targets or [sys.executable]


def _probe_onnx_providers_local() -> List[str]:
    return probe_combined_onnx_providers()


def _probe_nvidia_gpu() -> Optional[Dict[str, Any]]:
    return probe_nvidia_gpu_hardware()


def _probe_windows_gpu() -> Optional[Dict[str, Any]]:
    if platform.system().lower() != "windows":
        return None
    hit = probe_windows_video_controller()
    if hit is not None:
        return {"vendor": hit[1], "name": hit[0], "vram_gb": hit[2], "backend": "directml"}
    return {"vendor": "Windows GPU", "name": "DirectML-capable GPU", "vram_gb": 0.0, "backend": "directml"}


def _probe_rocm_gpu() -> Optional[Dict[str, Any]]:
    hit = probe_linux_amd_gpu()
    if hit is None:
        return None
    return {"vendor": "AMD", "name": hit[0], "vram_gb": hit[1], "backend": "rocm"}


def _format_provider_short(provider: str) -> str:
    return {
        "CUDAExecutionProvider": "CUDA",
        "DmlExecutionProvider": "DirectML",
        "CoreMLExecutionProvider": "CoreML",
        "ROCMExecutionProvider": "ROCm",
        "CPUExecutionProvider": "CPU",
    }.get(provider, provider.replace("ExecutionProvider", ""))


def detect_gpu_acceleration_profile(
    *,
    os_name: Optional[str] = None,
    arch: Optional[str] = None,
    providers: Optional[List[str]] = None,
    nvidia_info: Optional[Dict[str, Any]] = None,
    rocm_info: Optional[Dict[str, Any]] = None,
    probe_nvidia: bool = True,
    probe_rocm: Optional[bool] = None,
) -> Dict[str, Any]:
    """Detect OS/hardware GPU acceleration capability and recommended ONNX Runtime package."""
    sys_os = (os_name or platform.system()).lower()
    mach = (arch or platform.machine()).lower()
    avail = list(providers) if providers is not None else _probe_onnx_providers_local()
    do_rocm_probe = probe_nvidia if probe_rocm is None else probe_rocm

    has_cuda = "CUDAExecutionProvider" in avail
    has_dml = "DmlExecutionProvider" in avail
    has_coreml = "CoreMLExecutionProvider" in avail
    has_rocm = "ROCMExecutionProvider" in avail
    gpu_active = has_cuda or has_dml or has_coreml or has_rocm
    effective_prov = resolve_onnx_providers(available_providers=avail)[0]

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
            "optimal_provider_active": has_coreml,
            "needs_provisioning": False,
            "effective_provider": effective_prov,
            "active_providers": avail,
            "note": "Apple Silicon uses CoreML automatically via Auto mode — no extra download required.",
        }

    nv = nvidia_info if nvidia_info is not None else (_probe_nvidia_gpu() if probe_nvidia else None)
    if nv is not None and sys_os in {"linux", "windows"}:
        label = f"{nv['name']} ({nv['vram_gb']} GB)" if nv.get("vram_gb") else str(nv["name"])
        win_dml_ready = sys_os == "windows" and has_dml and not has_cuda
        note = (
            "Windows DirectML GPU acceleration is active now; optional CUDA runtime (~180 MB) unlocks higher NVIDIA throughput."
            if win_dml_ready
            else "NVIDIA CUDA runtime (~180 MB download) activates automatically under Auto mode with safe CPU fallback."
        )
        return {
            "os": sys_os,
            "arch": mach,
            "detected_gpu": label,
            "recommended_backend": "cuda",
            "recommended_package": "onnxruntime-gpu",
            "built_in_automatic": False,
            "can_enable": True,
            "gpu_provider_active": has_cuda or (sys_os == "windows" and has_dml),
            "optimal_provider_active": has_cuda,
            "needs_provisioning": not has_cuda,
            "effective_provider": effective_prov,
            "active_providers": avail,
            "note": note,
        }

    rocm = rocm_info if rocm_info is not None else (_probe_rocm_gpu() if (do_rocm_probe and sys_os == "linux") else None)
    if rocm is not None and sys_os == "linux":
        label = f"{rocm['name']} ({rocm['vram_gb']} GB)" if rocm.get("vram_gb") else str(rocm["name"])
        return {
            "os": "linux",
            "arch": mach,
            "detected_gpu": label,
            "recommended_backend": "rocm",
            "recommended_package": "onnxruntime-rocm",
            "built_in_automatic": False,
            "can_enable": True,
            "gpu_provider_active": has_rocm,
            "optimal_provider_active": has_rocm,
            "needs_provisioning": not has_rocm,
            "effective_provider": effective_prov,
            "active_providers": avail,
            "note": "AMD ROCm GPU detected; onnxruntime-rocm activates automatically under Auto mode with CPU fallback.",
        }

    if sys_os == "windows":
        wgpu = _probe_windows_gpu()
        return {
            "os": "windows",
            "arch": mach,
            "detected_gpu": wgpu["name"] if wgpu else "DirectML GPU",
            "recommended_backend": "directml",
            "recommended_package": "onnxruntime-directml",
            "built_in_automatic": has_dml,
            "can_enable": True,
            "gpu_provider_active": has_dml,
            "optimal_provider_active": has_dml,
            "needs_provisioning": not has_dml,
            "effective_provider": effective_prov,
            "active_providers": avail,
            "note": (
                "Windows DirectML GPU acceleration is bundled and active automatically under Auto mode."
                if has_dml
                else "DirectML runtime (~35 MB) accelerates AMD, Intel, and NVIDIA GPUs on Windows with safe CPU fallback."
            ),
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
        "optimal_provider_active": False,
        "needs_provisioning": False,
        "effective_provider": effective_prov,
        "active_providers": avail,
        "note": "No compatible GPU detected. Auto mode falls back to Multi-Core CPU ONNX Runtime.",
    }


def format_hardware_label_from_gpu(gpu_rt: Dict[str, Any]) -> str:
    """Build a concise human-readable hardware label from `get_gpu_runtime_status()`."""
    primary_hw = str(gpu_rt.get("effective_provider") or "CPUExecutionProvider")
    det = str(gpu_rt.get("detected_gpu") or "")
    if "CUDA" in primary_hw:
        return f"{det or 'NVIDIA CUDA GPU'} (CUDA)"
    if "CoreML" in primary_hw:
        return "Apple Core ML Neural Engine"
    if "Dml" in primary_hw:
        return f"{det or 'Windows DirectML GPU'} (DirectML)"
    if "ROCM" in primary_hw:
        return f"{det or 'AMD ROCm GPU'} (ROCm)"
    if gpu_rt.get("needs_provisioning"):
        return f"{det} ({str(gpu_rt.get('recommended_backend', '')).upper()} Ready)"
    return "Multi-Core CPU"


def get_gpu_runtime_status() -> Dict[str, Any]:
    """Return live GPU acceleration status, detected hardware, and installer progress."""
    prof = detect_gpu_acceleration_profile()
    settings = load_compute_settings()
    with _LOCK:
        st = dict(_STATE)
    pref = settings.onnx_provider
    forced_cpu = pref == "cpu"
    eff_providers = resolve_onnx_providers(
        available_providers=prof["active_providers"],
        force_cpu=forced_cpu,
        preferred_provider=None if pref == "auto" else pref,
    )
    eff_provider = eff_providers[0] if eff_providers else "CPUExecutionProvider"
    gpu_enabled = bool(eff_provider != "CPUExecutionProvider" and not forced_cpu)
    if st["state"] == "idle" and gpu_enabled:
        st["state"] = "active"
        st["progress_pct"] = 100
    short_prov = _format_provider_short(eff_provider)
    if forced_cpu:
        badge = "CPU Only (Manual)"
    elif gpu_enabled:
        prefix = "Auto • GPU" if pref == "auto" else "GPU"
        badge = f"{prefix} ({short_prov})"
    elif prof.get("needs_provisioning"):
        badge = f"Auto • CPU ({prof['recommended_backend'].upper()} Ready)"
    else:
        badge = "Auto • CPU Fallback"
    return {
        **prof,
        "airgapped": is_airgapped_mode(),
        "gpu_enabled": gpu_enabled,
        "configured_provider": pref,
        "effective_provider": eff_provider,
        "accelerator_badge": badge,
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


def _verify_provider_subprocess(expected_provider: str, python_exe: Optional[str] = None) -> bool:
    provs = probe_onnx_providers_for_executable(python_exe or sys.executable, timeout_s=20.0)
    return expected_provider in provs


def _persist_provider_after_enable(requested_backend: str, eff_backend: str) -> None:
    """Keep `'auto'` as the persistent default unless the user explicitly pinned a backend."""
    cur = load_compute_settings()
    target_pref = "auto" if requested_backend == "auto" else _BACKEND_ALIASES.get(eff_backend, eff_backend)
    if cur.onnx_provider != target_pref:
        save_compute_settings(replace(cur, onnx_provider=target_pref))
    detect_hardware_snapshot(force_refresh=True)


def _install_gpu_package_worker(pkg_name: str, expected_provider: str, requested_backend: str, eff_backend: str) -> None:
    env = _pip_env()
    targets = _resolve_target_python_executables()
    fallback_pkg = "onnxruntime-directml" if platform.system().lower() == "windows" and pkg_name == "onnxruntime-gpu" else "onnxruntime"
    try:
        verified_any = False
        last_err = ""
        for idx, py_exe in enumerate(targets):
            step_pct = 20 + int((idx / max(1, len(targets))) * 50)
            with _LOCK:
                _STATE.update(
                    state="installing",
                    progress_pct=step_pct,
                    message=f"Installing {pkg_name} into Python runtime ({idx + 1}/{len(targets)})...",
                    last_error="",
                    target_package=pkg_name,
                )
            proc = subprocess.run(
                [py_exe, "-m", "pip", "install", "--no-input", "--upgrade", pkg_name],
                capture_output=True, text=True, env=env, timeout=300, check=False,
            )
            if proc.returncode != 0:
                last_err = (proc.stderr or proc.stdout or "pip install failed").strip().splitlines()[-1]
                continue
            with _LOCK:
                _STATE.update(state="verifying", progress_pct=75, message=f"Verifying {expected_provider}...")
            if _verify_provider_subprocess(expected_provider, py_exe):
                verified_any = True
            else:
                subprocess.run([py_exe, "-m", "pip", "uninstall", "-y", pkg_name], capture_output=True, text=True, env=env, timeout=120, check=False)
                subprocess.run([py_exe, "-m", "pip", "install", "--no-input", fallback_pkg], capture_output=True, text=True, env=env, timeout=180, check=False)
                last_err = f"{expected_provider} unavailable after install."

        if verified_any:
            _persist_provider_after_enable(requested_backend, eff_backend)
            with _LOCK:
                _STATE.update(
                    state="active",
                    progress_pct=100,
                    message=f"{expected_provider} verified and active under Auto GPU mode.",
                    last_error="",
                    restart_required=True,
                )
            return

        detect_hardware_snapshot(force_refresh=True)
        with _LOCK:
            _STATE.update(
                state="cpu_fallback",
                progress_pct=0,
                message=f"{expected_provider} could not initialize with current GPU drivers; safely kept {fallback_pkg}.",
                last_error=last_err or f"{expected_provider} unavailable after install.",
                restart_required=False,
            )
    except Exception as exc:
        with _LOCK:
            _STATE.update(state="cpu_fallback", progress_pct=0, message="GPU install error; safely retained fallback runtime.", last_error=str(exc))


def enable_gpu_acceleration(*, backend: str = "auto", dry_run: bool = False) -> Dict[str, Any]:
    """Enable GPU acceleration (preserving `'auto'` by default) with automatic fallback."""
    prof = detect_gpu_acceleration_profile()
    req_backend = _BACKEND_ALIASES.get(backend.strip().lower(), backend.strip().lower()) or "auto"
    eff_backend = prof["recommended_backend"] if req_backend == "auto" else req_backend
    if eff_backend == "coreml" or (prof.get("built_in_automatic") and eff_backend == prof["recommended_backend"]):
        _persist_provider_after_enable(req_backend, eff_backend)
        with _LOCK:
            _STATE.update(state="active", progress_pct=100, message=f"Built-in {eff_backend.upper()} GPU acceleration is active under Auto mode.", last_error="", restart_required=False)
        return get_gpu_runtime_status()

    if eff_backend not in _BACKEND_SPEC:
        with _LOCK:
            _STATE.update(state="cpu_fallback", progress_pct=0, message="No compatible CUDA, DirectML, or ROCm GPU detected; Auto mode uses Multi-Core CPU.", last_error="")
        return get_gpu_runtime_status()

    pkg_name, expected_prov = _BACKEND_SPEC[eff_backend]
    if expected_prov in prof["active_providers"]:
        _persist_provider_after_enable(req_backend, eff_backend)
        with _LOCK:
            _STATE.update(state="active", progress_pct=100, message=f"{expected_prov} is installed and active under Auto mode.", last_error="", restart_required=False)
        return get_gpu_runtime_status()

    if is_airgapped_mode():
        raise RuntimeError(f"Cannot install {pkg_name} while PLANTMATICS_AIRGAPPED=1 is active.")

    is_preview = dry_run or str(os.environ.get("PLANTMATICS_PREVIEW_DOWNLOADS", "")).strip().lower() in {"1", "true", "yes"}
    if is_preview:
        _persist_provider_after_enable(req_backend, eff_backend)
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
    threading.Thread(
        target=_install_gpu_package_worker,
        args=(pkg_name, expected_prov, req_backend, eff_backend),
        daemon=True,
    ).start()
    time.sleep(0.02)
    return get_gpu_runtime_status()


def maybe_auto_provision_gpu(*, include_gpu_runtime: Optional[bool], preview_mode: bool) -> None:
    """Trigger Auto GPU provisioning during initial model setup when a physical GPU lacks its runtime."""
    if is_airgapped_mode():
        return
    gpu_rt = get_gpu_runtime_status()
    if not gpu_rt.get("needs_provisioning") or gpu_rt.get("configured_provider", "auto") != "auto":
        return
    if include_gpu_runtime is True or (include_gpu_runtime is None and not preview_mode):
        try:
            enable_gpu_acceleration(backend="auto", dry_run=preview_mode)
        except Exception:
            pass


def disable_gpu_acceleration() -> Dict[str, Any]:
    """Revert ONNX Runtime compute preference explicitly to CPU-only compatibility mode."""
    save_compute_settings(replace(load_compute_settings(), onnx_provider="cpu"))
    detect_hardware_snapshot(force_refresh=True)
    with _LOCK:
        _STATE.update(state="idle", progress_pct=0, message="Switched to manual CPU-only mode (CPUExecutionProvider). Select Auto to re-enable GPU.", last_error="", restart_required=False)
    return get_gpu_runtime_status()
