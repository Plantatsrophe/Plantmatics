"""Dedicated cross-OS physical GPU & multi-venv ONNX provider probes (`Plantmatics`).

Probes NVIDIA CUDA, AMD ROCm, Apple Silicon Metal/CoreML, and Windows DirectX/DirectML
hardware independently of which `onnxruntime` wheel is currently installed, and unions
ONNX execution providers across both the backend interpreter and any dedicated LM3 venv.
"""

from __future__ import annotations

import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

_PROJECT_ROOT = Path(__file__).resolve().parents[3]
_VIRTUAL_GPU_MARKERS = (
    "microsoft basic display",
    "microsoft remote display",
    "vmware",
    "virtualbox",
    "citrix",
    "parsec",
    "llvmpipe",
    "softpipe",
    "qxl",
)


def run_gpu_probe_cmd(cmd: Sequence[str], timeout_s: float = 2.5) -> str:
    """Run a quick read-only system probe command and return stdout on success."""
    try:
        proc = subprocess.run(
            list(cmd),
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        return proc.stdout.strip() if proc.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError):
        return ""


def probe_onnx_providers_for_executable(python_exe: Optional[str] = None, timeout_s: float = 4.0) -> List[str]:
    """Probe ONNX Runtime execution providers in the current or a target Python interpreter."""
    if not python_exe or Path(python_exe).resolve() == Path(sys.executable).resolve():
        try:
            import onnxruntime as ort
            got = list(ort.get_available_providers())
            return got if got else ["CPUExecutionProvider"]
        except Exception:
            return ["CPUExecutionProvider"]
    code = "import json, onnxruntime as ort; print(json.dumps(ort.get_available_providers()))"
    out = run_gpu_probe_cmd([python_exe, "-c", code], timeout_s=timeout_s)
    if out:
        try:
            parsed = json.loads(out.splitlines()[-1])
            if isinstance(parsed, list) and parsed:
                return [str(p) for p in parsed if str(p).strip()]
        except Exception:
            pass
    return []


def resolve_vision_python_candidates(project_root: Optional[Path] = None) -> List[str]:
    """Locate any dedicated LM3 vision venv Python distinct from the current interpreter."""
    root = project_root or _PROJECT_ROOT
    cands = [
        root / "LeafMachine3" / ".venv" / "bin" / "python",
        root / "LeafMachine3" / ".venv" / "Scripts" / "python.exe",
        root / ".venv_LM3" / "bin" / "python",
        root / ".venv_LM3" / "Scripts" / "python.exe",
    ]
    out: List[str] = []
    cur_res = Path(sys.executable).resolve()
    for p in cands:
        if p.is_file() and p.resolve() != cur_res:
            out.append(str(p))
            break
    return out


def probe_combined_onnx_providers(project_root: Optional[Path] = None) -> List[str]:
    """Union ONNX Runtime providers across the backend interpreter and any dedicated LM3 venv."""
    merged: List[str] = []
    for prov in probe_onnx_providers_for_executable(None):
        if prov not in merged:
            merged.append(prov)
    for exe in resolve_vision_python_candidates(project_root):
        for prov in probe_onnx_providers_for_executable(exe):
            if prov not in merged:
                merged.append(prov)
    if "CPUExecutionProvider" not in merged:
        merged.append("CPUExecutionProvider")
    return merged


def probe_nvidia_gpu_hardware() -> Optional[Dict[str, Any]]:
    """Detect physical NVIDIA GPU via `nvidia-smi` or `/dev/nvidia0` on Linux."""
    smi = shutil.which("nvidia-smi")
    if smi:
        nv_out = run_gpu_probe_cmd([smi, "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"], timeout_s=3.5)
        if nv_out:
            parts = [p.strip() for p in nv_out.splitlines()[0].split(",")]
            if parts:
                name = parts[0] or "NVIDIA GPU"
                vram_g = 0.0
                if len(parts) >= 2:
                    try:
                        vram_g = round(float(parts[1]) / 1024.0, 2)
                    except ValueError:
                        vram_g = 0.0
                return {"vendor": "NVIDIA", "name": name, "vram_gb": vram_g, "backend": "cuda"}
    if platform.system() == "Linux" and Path("/dev/nvidia0").exists():
        return {"vendor": "NVIDIA", "name": "NVIDIA CUDA GPU", "vram_gb": 8.0, "backend": "cuda"}
    return None


def probe_linux_amd_gpu() -> Optional[Tuple[str, float]]:
    """Detect physical AMD ROCm-capable GPU on Linux independently of installed ONNX wheels."""
    if platform.system() != "Linux":
        return None
    if shutil.which("rocm-smi"):
        mem_out = run_gpu_probe_cmd(["rocm-smi", "--showmeminfo", "vram"], timeout_s=2.5)
        name_out = run_gpu_probe_cmd(["rocm-smi", "--showproductname"], timeout_s=2.5)
        m_v = re.search(r"VRAM Total Memory \(B\):\s*(\d+)", mem_out)
        vram_g = round(int(m_v.group(1)) / float(1024 ** 3), 2) if m_v else 8.0
        m_name = re.search(r"(?:Card Series|Card Model|Market Name)\s*:\s*(.+)", name_out)
        g_name = m_name.group(1).strip() if m_name else "AMD ROCm GPU"
        if mem_out or name_out:
            return g_name, max(1.0, vram_g)
    if Path("/dev/kfd").exists():
        drm_root = Path("/sys/class/drm")
        if drm_root.is_dir():
            for vendor_p in sorted(drm_root.glob("card*/device/vendor")):
                try:
                    if vendor_p.read_text(encoding="utf-8").strip().lower() == "0x1002":
                        vram_p = vendor_p.parent / "mem_info_vram_total"
                        vram_g = 8.0
                        if vram_p.is_file():
                            raw_b = vram_p.read_text(encoding="utf-8").strip()
                            if raw_b.isdigit() and int(raw_b) > 0:
                                vram_g = round(int(raw_b) / float(1024 ** 3), 2)
                        return "AMD Radeon ROCm GPU", max(1.0, vram_g)
                except OSError:
                    continue
    return None


def probe_windows_video_controller() -> Optional[Tuple[str, str, float, bool]]:
    """Probe physical Windows DX12/DirectML GPUs independently of installed ONNX wheels."""
    if platform.system() != "Windows":
        return None
    ps_out = run_gpu_probe_cmd(
        [
            "powershell", "-NoProfile", "-Command",
            "Get-CimInstance Win32_VideoController | Select-Object Name,AdapterRAM | ConvertTo-Json -Compress",
        ],
        timeout_s=3.0,
    )
    if not ps_out:
        return None
    try:
        parsed = json.loads(ps_out)
        rows = parsed if isinstance(parsed, list) else ([parsed] if isinstance(parsed, dict) else [])
    except ValueError:
        rows = []
    ranked: List[Tuple[int, str, str, float, bool]] = []
    for row in rows:
        name = str(row.get("Name") or "").strip()
        if not name or any(m in name.lower() for m in _VIRTUAL_GPU_MARKERS):
            continue
        raw_ram = row.get("AdapterRAM")
        try:
            vram_g = round(float(raw_ram) / float(1024 ** 3), 2) if raw_ram and float(raw_ram) > 0 else 4.0
        except (TypeError, ValueError):
            vram_g = 4.0
        low = name.lower()
        if "nvidia" in low:
            ranked.append((0, name, "NVIDIA", max(2.0, vram_g), False))
        elif "amd" in low or "radeon" in low:
            ranked.append((1, name, "AMD", max(2.0, vram_g), False))
        elif "intel" in low:
            is_arc = "arc" in low
            ranked.append((2 if is_arc else 3, name, "Intel", max(1.0, vram_g), not is_arc))
        else:
            ranked.append((4, name, "GPU", max(1.0, vram_g), False))
    if not ranked:
        return None
    ranked.sort(key=lambda item: (item[0], -item[3]))
    _, g_name, vendor, vram_g, is_unified = ranked[0]
    return g_name, vendor, vram_g, is_unified
