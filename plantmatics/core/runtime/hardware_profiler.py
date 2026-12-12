"""Cross-platform hardware profiling, tier classification, and live telemetry (`Plantmatics 2.0`).

Combines low-level OS probes from `hardware_probes.py` into a cached `HardwareSnapshot`,
classifies local or HPC machines into four adaptive hardware tiers, reports lightweight
live resource telemetry for the Activity drawer, and sets background process priority.
"""

from __future__ import annotations

import ctypes
from dataclasses import asdict, dataclass
import os
from pathlib import Path
import platform
import shutil
import threading
import time
from typing import Any, Dict, Optional, Tuple

from plantmatics.core.runtime.hardware_probes import (
    detect_cgroup_ram_limit_gib,
    detect_cpu_topology,
    detect_gpu_hardware,
    detect_power_state,
    get_available_ram_gib,
    get_memory_snapshot_gib,
)

__all__ = [
    "HardwareSnapshot",
    "apply_process_priority",
    "classify_hardware_tier",
    "detect_cgroup_ram_limit_gib",
    "detect_cpu_topology",
    "detect_gpu_hardware",
    "detect_hardware_snapshot",
    "detect_power_state",
    "get_available_ram_gib",
    "get_live_resource_telemetry",
    "get_memory_snapshot_gib",
]


@dataclass(frozen=True)
class HardwareSnapshot:
    """Immutable cross-platform snapshot of local or HPC compute capabilities."""

    os_name: str
    arch: str
    cpu_model: str
    physical_cores: int
    logical_cores: int
    effective_cpu_quota: int
    is_cgroup_constrained: bool
    total_ram_gib: float
    available_ram_gib: float
    cgroup_ram_limit_gib: Optional[float]
    available_onnx_providers: Tuple[str, ...]
    primary_provider: str
    gpu_name: str
    gpu_vendor: str
    gpu_vram_gib: float
    is_unified_memory: bool
    storage_path: str
    storage_free_gib: float
    storage_total_gib: float
    low_storage_warning: bool
    on_battery: Optional[bool]
    power_source_label: str
    hardware_tier: str
    hardware_tier_label: str
    hardware_summary_label: str

    def to_dict(self) -> Dict[str, Any]:
        out = asdict(self)
        out["available_onnx_providers"] = list(self.available_onnx_providers)
        return out


_CACHE_LOCK = threading.Lock()
_CACHED_STATIC: Optional[Dict[str, Any]] = None


def classify_hardware_tier(
    *,
    total_ram_gib: float,
    physical_cores: int,
    effective_cpu_quota: int,
    gpu_vram_gib: float,
) -> Tuple[str, str]:
    """Classify any machine into one of four adaptive hardware tiers."""
    eff_cores = min(physical_cores, effective_cpu_quota)
    if total_ram_gib >= 90.0 or effective_cpu_quota >= 28 or gpu_vram_gib >= 20.0:
        return "high_throughput_hpc", "High-Throughput Workstation / HPC"
    if total_ram_gib >= 28.0 and (eff_cores >= 8 or gpu_vram_gib >= 8.0):
        return "workstation", "Research Workstation"
    if total_ram_gib <= 12.0 or eff_cores <= 4:
        return "compact_laptop", "Compact Laptop / Low-RAM"
    return "standard_laptop", "Standard Laptop"


def detect_hardware_snapshot(
    storage_path: Optional[Path] = None,
    *,
    force_refresh: bool = False,
) -> HardwareSnapshot:
    """Detect complete local hardware capabilities with fast caching for static probes."""
    global _CACHED_STATIC
    total_ram, avail_ram, cg_ram = get_memory_snapshot_gib()
    with _CACHE_LOCK:
        if force_refresh or _CACHED_STATIC is None:
            cpu_model, phys, logi, quota, constrained = detect_cpu_topology()
            avail_prov, prim_prov, gpu_name, gpu_vendor, vram_gib, unified = detect_gpu_hardware(total_ram)
            _CACHED_STATIC = {
                "os_name": platform.system(),
                "arch": platform.machine(),
                "cpu_model": cpu_model,
                "physical_cores": phys,
                "logical_cores": logi,
                "effective_cpu_quota": quota,
                "is_cgroup_constrained": constrained,
                "available_onnx_providers": avail_prov,
                "primary_provider": prim_prov,
                "gpu_name": gpu_name,
                "gpu_vendor": gpu_vendor,
                "gpu_vram_gib": vram_gib,
                "is_unified_memory": unified,
            }
        st = dict(_CACHED_STATIC)

    target_dir = Path(storage_path).resolve() if storage_path else Path.cwd().resolve()
    probe_dir = target_dir if target_dir.exists() else target_dir.parent
    if not probe_dir.exists():
        probe_dir = Path.cwd().resolve()
    try:
        du = shutil.disk_usage(probe_dir)
        disk_free = round(du.free / float(1024 ** 3), 1)
        disk_tot = round(du.total / float(1024 ** 3), 1)
    except OSError:
        disk_free, disk_tot = 100.0, 256.0

    on_bat, pwr_label = detect_power_state()
    tier, tier_label = classify_hardware_tier(
        total_ram_gib=total_ram,
        physical_cores=int(st["physical_cores"]),
        effective_cpu_quota=int(st["effective_cpu_quota"]),
        gpu_vram_gib=float(st["gpu_vram_gib"]),
    )
    gpu_tag = (
        f"{st['gpu_name']} ({st['gpu_vram_gib']:.0f} GB)"
        if float(st["gpu_vram_gib"]) > 0
        else "CPU Mode"
    )
    summary = f"{st['effective_cpu_quota']}-Thread CPU · {total_ram:.0f} GB RAM · {gpu_tag}"
    return HardwareSnapshot(
        os_name=str(st["os_name"]),
        arch=str(st["arch"]),
        cpu_model=str(st["cpu_model"]),
        physical_cores=int(st["physical_cores"]),
        logical_cores=int(st["logical_cores"]),
        effective_cpu_quota=int(st["effective_cpu_quota"]),
        is_cgroup_constrained=bool(st["is_cgroup_constrained"]),
        total_ram_gib=total_ram,
        available_ram_gib=avail_ram,
        cgroup_ram_limit_gib=cg_ram,
        available_onnx_providers=tuple(st["available_onnx_providers"]),
        primary_provider=str(st["primary_provider"]),
        gpu_name=str(st["gpu_name"]),
        gpu_vendor=str(st["gpu_vendor"]),
        gpu_vram_gib=float(st["gpu_vram_gib"]),
        is_unified_memory=bool(st["is_unified_memory"]),
        storage_path=str(target_dir),
        storage_free_gib=disk_free,
        storage_total_gib=disk_tot,
        low_storage_warning=(disk_free < 15.0),
        on_battery=on_bat,
        power_source_label=pwr_label,
        hardware_tier=tier,
        hardware_tier_label=tier_label,
        hardware_summary_label=summary,
    )


def get_live_resource_telemetry(
    storage_path: Optional[Path] = None,
    *,
    active_workers: int = 0,
) -> Dict[str, Any]:
    """Return lightweight live CPU load, RAM usage, and power telemetry for the Activity drawer."""
    total_ram, avail_ram, _ = get_memory_snapshot_gib()
    used_ram = round(max(0.0, total_ram - avail_ram), 2)
    ram_pct = round(min(100.0, (used_ram / max(0.1, total_ram)) * 100.0), 1)
    cpu_pct = 0.0
    if hasattr(os, "getloadavg"):
        try:
            load_1m = os.getloadavg()[0]
            cpu_pct = round(min(100.0, (load_1m / max(1, os.cpu_count() or 1)) * 100.0), 1)
        except OSError:
            cpu_pct = 0.0
    on_bat, pwr_label = detect_power_state()
    disk_free = 0.0
    try:
        du = shutil.disk_usage(storage_path or Path.cwd())
        disk_free = round(du.free / float(1024 ** 3), 1)
    except OSError:
        pass
    return {
        "cpu_load_pct": cpu_pct,
        "ram_used_gib": used_ram,
        "ram_total_gib": total_ram,
        "ram_available_gib": avail_ram,
        "ram_used_pct": ram_pct,
        "active_workers": max(0, int(active_workers)),
        "storage_free_gib": disk_free,
        "on_battery": on_bat,
        "power_source_label": pwr_label,
        "timestamp_s": round(time.time(), 2),
    }


def apply_process_priority(low_priority: bool) -> bool:
    """Lower OS scheduling priority for background responsiveness without requiring root."""
    if not low_priority:
        return False
    sys_name = platform.system()
    if sys_name in {"Linux", "Darwin"} and hasattr(os, "nice"):
        try:
            os.nice(10)
            return True
        except OSError:
            return False
    if sys_name == "Windows":
        try:
            BELOW_NORMAL_PRIORITY_CLASS = 0x00004000
            handle = ctypes.windll.kernel32.GetCurrentProcess()  # type: ignore[attr-defined]
            return bool(ctypes.windll.kernel32.SetPriorityClass(handle, BELOW_NORMAL_PRIORITY_CLASS))  # type: ignore[attr-defined]
        except Exception:
            return False
    return False
