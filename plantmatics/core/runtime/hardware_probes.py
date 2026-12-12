"""Low-level cross-OS hardware probes for CPU, RAM, GPU, and power (`Plantmatics 2.0`).

Uses standard-library probes (Linux `/proc` + cgroups, Windows `ctypes` Win32 APIs,
macOS `sysctl` / `vm_stat` / `pmset`, plus optional `nvidia-smi` / `rocm-smi`) so hardware
detection runs cleanly without mandatory third-party dependencies.
"""

from __future__ import annotations

import ctypes
import os
from pathlib import Path
import platform
import re
import subprocess
from typing import Dict, List, Optional, Sequence, Tuple

from plantmatics.vision.lm3.onnx_provider_utils import resolve_onnx_providers


def run_probe_cmd(cmd: Sequence[str], timeout_s: float = 2.0) -> str:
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


def detect_cgroup_ram_limit_gib() -> Optional[float]:
    """Detect container or SLURM memory ceiling in GiB when running under Linux cgroups."""
    if platform.system() != "Linux":
        return None
    for slurm_key in ("SLURM_MEM_PER_NODE", "SLURM_MEM_PER_CPU"):
        raw = os.environ.get(slurm_key, "").strip()
        if raw.isdigit() and int(raw) > 0:
            mb = float(int(raw))
            if slurm_key == "SLURM_MEM_PER_CPU":
                cpus = max(1, int(os.environ.get("SLURM_CPUS_PER_TASK", "1") or 1))
                mb *= cpus
            return round(mb / 1024.0, 2)
    for cg_path in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        p = Path(cg_path)
        if not p.is_file():
            continue
        try:
            txt = p.read_text(encoding="utf-8").strip()
            if txt and txt != "max" and txt.isdigit():
                lim_b = int(txt)
                if 128 * 1024 * 1024 <= lim_b < (1 << 50):
                    return round(lim_b / float(1024 ** 3), 2)
        except OSError:
            continue
    return None


def get_memory_snapshot_gib() -> Tuple[float, float, Optional[float]]:
    """Return `(total_ram_gib, available_ram_gib, cgroup_limit_gib)` across Linux, Windows, and macOS."""
    sys_name = platform.system()
    cg_limit = detect_cgroup_ram_limit_gib()
    total_gib, avail_gib = 16.0, 8.0

    if sys_name == "Linux":
        mem_vals: Dict[str, float] = {}
        try:
            with open("/proc/meminfo", "r", encoding="utf-8") as fh:
                for line in fh:
                    parts = line.split()
                    if len(parts) >= 2 and parts[0].endswith(":"):
                        mem_vals[parts[0][:-1]] = float(parts[1]) / (1024.0 * 1024.0)
            if "MemTotal" in mem_vals:
                total_gib = mem_vals["MemTotal"]
            if "MemAvailable" in mem_vals:
                avail_gib = mem_vals["MemAvailable"]
            elif "MemFree" in mem_vals:
                avail_gib = mem_vals["MemFree"] + mem_vals.get("Cached", 0.0)
        except OSError:
            pass
    elif sys_name == "Windows":
        try:
            class _MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            stat = _MEMORYSTATUSEX()
            stat.dwLength = ctypes.sizeof(_MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):  # type: ignore[attr-defined]
                total_gib = stat.ullTotalPhys / float(1024 ** 3)
                avail_gib = stat.ullAvailPhys / float(1024 ** 3)
        except Exception:
            pass
    elif sys_name == "Darwin":
        tot_s = run_probe_cmd(["sysctl", "-n", "hw.memsize"])
        if tot_s.isdigit():
            total_gib = int(tot_s) / float(1024 ** 3)
        vm_out = run_probe_cmd(["vm_stat"])
        if vm_out:
            page_m = re.search(r"page size of (\d+) bytes", vm_out)
            page_sz = int(page_m.group(1)) if page_m else 16384
            free_pages = 0
            for label in ("Pages free", "Pages inactive", "Pages speculative", "Pages purgeable"):
                m = re.search(rf"{label}:\s+(\d+)", vm_out)
                if m:
                    free_pages += int(m.group(1))
            if free_pages > 0:
                avail_gib = (free_pages * page_sz) / float(1024 ** 3)

    if cg_limit is not None and cg_limit > 0:
        total_gib = min(total_gib, cg_limit)
        avail_gib = min(avail_gib, total_gib)
    total_gib = round(max(1.0, total_gib), 2)
    avail_gib = round(max(0.25, min(avail_gib, total_gib)), 2)
    return total_gib, avail_gib, cg_limit


def get_available_ram_gib() -> float:
    """Cross-OS available RAM helper replacing Linux-only `/proc/meminfo` readers."""
    return get_memory_snapshot_gib()[1]


def detect_cpu_topology() -> Tuple[str, int, int, int, bool]:
    """Return `(cpu_model, physical_cores, logical_cores, effective_quota, is_constrained)`."""
    logical = max(1, int(os.cpu_count() or 1))
    physical = max(1, logical // 2) if logical >= 2 else 1
    sys_name = platform.system()
    model = platform.processor() or platform.machine() or "Generic CPU"

    if sys_name == "Linux":
        try:
            txt = Path("/proc/cpuinfo").read_text(encoding="utf-8", errors="replace")
            m_name = re.search(r"model name\s*:\s*(.+)", txt)
            if m_name:
                model = m_name.group(1).strip()
            core_pairs = set()
            phys_id, core_id = None, None
            for line in txt.splitlines():
                if line.startswith("physical id"):
                    phys_id = line.split(":", 1)[1].strip()
                elif line.startswith("core id"):
                    core_id = line.split(":", 1)[1].strip()
                elif not line.strip() and phys_id is not None and core_id is not None:
                    core_pairs.add((phys_id, core_id))
                    phys_id, core_id = None, None
            if core_pairs:
                physical = len(core_pairs)
        except OSError:
            pass
    elif sys_name == "Darwin":
        b_str = run_probe_cmd(["sysctl", "-n", "machdep.cpu.brand_string"])
        if b_str:
            model = b_str
        p_str = run_probe_cmd(["sysctl", "-n", "hw.physicalcpu"])
        if p_str.isdigit() and int(p_str) >= 1:
            physical = int(p_str)
    elif sys_name == "Windows":
        p_out = run_probe_cmd(["wmic", "cpu", "get", "NumberOfCores", "/value"])
        m_c = re.search(r"NumberOfCores=(\d+)", p_out)
        if m_c and int(m_c.group(1)) >= 1:
            physical = int(m_c.group(1))

    quota, constrained = logical, False
    for env_k in ("SLURM_CPUS_PER_TASK", "SLURM_NTASKS", "PBS_NP", "NSLOTS"):
        raw = os.environ.get(env_k, "").strip()
        if raw.isdigit() and 1 <= int(raw) < quota:
            quota, constrained = int(raw), True

    if hasattr(os, "sched_getaffinity"):
        try:
            aff_n = len(os.sched_getaffinity(0))  # type: ignore[attr-defined]
            if 1 <= aff_n < quota:
                quota, constrained = aff_n, True
        except OSError:
            pass

    if sys_name == "Linux":
        p_v2 = Path("/sys/fs/cgroup/cpu.max")
        if p_v2.is_file():
            try:
                parts = p_v2.read_text(encoding="utf-8").strip().split()
                if len(parts) == 2 and parts[0] != "max" and parts[0].isdigit() and parts[1].isdigit():
                    q_cpus = max(1, int(round(int(parts[0]) / max(1, int(parts[1])))))
                    if q_cpus < quota:
                        quota, constrained = q_cpus, True
            except OSError:
                pass

    return model, max(1, min(physical, logical)), logical, max(1, min(quota, logical)), constrained


def detect_gpu_hardware(total_ram_gib: float) -> Tuple[Tuple[str, ...], str, str, str, float, bool]:
    """Return `(avail_providers, primary_provider, gpu_name, vendor, vram_gib, is_unified)`."""
    sys_name = platform.system()
    arch = platform.machine().lower()
    avail: List[str] = ["CPUExecutionProvider"]
    try:
        import onnxruntime as ort
        got = list(ort.get_available_providers())
        if got:
            avail = got
    except Exception:
        pass
    resolved = resolve_onnx_providers(available_providers=avail)
    primary = resolved[0] if resolved else "CPUExecutionProvider"

    nv_out = run_probe_cmd(["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"])
    if nv_out:
        parts = [p.strip() for p in nv_out.splitlines()[0].split(",")]
        if len(parts) >= 2:
            try:
                return tuple(avail), primary, parts[0], "NVIDIA", round(float(parts[1]) / 1024.0, 2), False
            except ValueError:
                pass

    if sys_name == "Darwin" and arch in {"arm64", "aarch64"}:
        brand = run_probe_cmd(["sysctl", "-n", "machdep.cpu.brand_string"]) or "Apple Silicon"
        return tuple(avail), primary, f"{brand} Neural/GPU", "Apple", round(total_ram_gib * 0.65, 2), True

    if "ROCMExecutionProvider" in avail:
        rocm_out = run_probe_cmd(["rocm-smi", "--showmeminfo", "vram"])
        m_v = re.search(r"VRAM Total Memory \(B\):\s*(\d+)", rocm_out)
        vram_g = round(int(m_v.group(1)) / float(1024 ** 3), 2) if m_v else 8.0
        return tuple(avail), primary, "AMD ROCm GPU", "AMD", vram_g, False

    if sys_name == "Windows" and "DmlExecutionProvider" in avail:
        ps_out = run_probe_cmd(
            [
                "powershell", "-NoProfile", "-Command",
                "Get-CimInstance Win32_VideoController | Select-Object -First 1 Name,AdapterRAM | Format-List",
            ],
            timeout_s=2.5,
        )
        m_n = re.search(r"Name\s*:\s*(.+)", ps_out)
        m_r = re.search(r"AdapterRAM\s*:\s*(\d+)", ps_out)
        g_name = m_n.group(1).strip() if m_n else "Windows DirectML GPU"
        vram_g = round(int(m_r.group(1)) / float(1024 ** 3), 2) if m_r else 4.0
        low = g_name.lower()
        vendor = "NVIDIA" if "nvidia" in low else ("AMD" if "amd" in low or "radeon" in low else "Intel")
        return tuple(avail), primary, g_name, vendor, max(1.0, vram_g), (vendor == "Intel")

    return tuple(avail), primary, "CPU Only (No Dedicated GPU)", "CPU", 0.0, False


def detect_power_state() -> Tuple[Optional[bool], str]:
    """Return `(on_battery, label)` across Windows, macOS, and Linux laptops/desktops."""
    sys_name = platform.system()
    if sys_name == "Linux":
        ps_root = Path("/sys/class/power_supply")
        if ps_root.is_dir():
            has_bat, ac_online = False, None
            for entry in ps_root.iterdir():
                t_file = entry / "type"
                if not t_file.is_file():
                    continue
                try:
                    ptype = t_file.read_text(encoding="utf-8").strip().lower()
                    if ptype == "battery":
                        has_bat = True
                    elif ptype == "mains":
                        ac_online = ((entry / "online").read_text(encoding="utf-8").strip() == "1")
                except OSError:
                    continue
            if has_bat and ac_online is not None:
                return (not ac_online), ("Plugged In" if ac_online else "On Battery")
        return False, "AC / Desktop"
    if sys_name == "Darwin":
        out = run_probe_cmd(["pmset", "-g", "batt"])
        if "Battery Power" in out:
            return True, "On Battery"
        if "AC Power" in out:
            return False, "Plugged In"
        return False, "AC / Desktop"
    if sys_name == "Windows":
        try:
            class _SYSTEM_POWER_STATUS(ctypes.Structure):
                _fields_ = [
                    ("ACLineStatus", ctypes.c_byte),
                    ("BatteryFlag", ctypes.c_byte),
                    ("BatteryLifePercent", ctypes.c_byte),
                    ("SystemStatusFlag", ctypes.c_byte),
                    ("BatteryLifeTime", ctypes.c_ulong),
                    ("BatteryFullLifeTime", ctypes.c_ulong),
                ]

            st = _SYSTEM_POWER_STATUS()
            if ctypes.windll.kernel32.GetSystemPowerStatus(ctypes.byref(st)):  # type: ignore[attr-defined]
                if st.BatteryFlag == 128:
                    return False, "AC / Desktop"
                if st.ACLineStatus == 0:
                    return True, "On Battery"
                if st.ACLineStatus == 1:
                    return False, "Plugged In"
        except Exception:
            pass
    return None, "AC / Desktop"
