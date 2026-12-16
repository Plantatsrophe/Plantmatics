"""Adaptive hardware presets, compute settings persistence, estimator, and quick benchmark (`Plantmatics`).

Translates a detected `HardwareSnapshot` plus user `ComputeUserSettings` (`eco`, `balanced`,
`max_performance`, or `custom`) into safe, deterministic runtime worker pools, Windows `PSOCK`
RAM-bounded R caps, Warm-R pool sizing, VRAM-matched vision batch sizes, and `PLANTMATICS_*`
environment mappings while preserving bit-exact `1`-vs-`N` scientific reproducibility.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import json
import math
import os
from pathlib import Path
import sqlite3
import tempfile
import time
from typing import Any, Dict, List, Mapping, Optional, Sequence

import numpy as np

from plantmatics.core.runtime.hardware_profiler import HardwareSnapshot, detect_hardware_snapshot
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.vision.lm3.onnx_provider_utils import resolve_onnx_providers

VALID_PRESETS = ("eco", "balanced", "max_performance", "custom")
VALID_PROVIDERS = ("auto", "cuda", "coreml", "directml", "rocm", "cpu")
VALID_STAT_MODES = ("publication_exact", "exploratory_fast")


@dataclass(frozen=True)
class ComputeUserSettings:
    """User-adjustable hardware and parallelization preferences stored outside git."""

    preset: str = "balanced"
    cpu_workers: Optional[int] = None
    onnx_provider: str = "auto"
    gpu_batch_size: Optional[int] = None
    auto_oom_backoff: bool = True
    max_ram_gb: Optional[float] = None
    warm_r_workers: Optional[int] = None
    outer_stage_jobs: Optional[int] = None
    species_jobs: Optional[int] = None
    background_priority: bool = True
    throttle_on_battery: bool = True
    data_root_dir: str = ""
    fp16_fast_gpu: bool = False
    stat_mode: str = "publication_exact"
    thumb_cache_max_mb: int = 500
    lazy_csv_exports: bool = True

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, raw: Mapping[str, Any]) -> "ComputeUserSettings":
        preset = str(raw.get("preset", "balanced") or "balanced").strip().lower()
        if preset not in VALID_PRESETS:
            preset = "balanced"
        prov = str(raw.get("onnx_provider", "auto") or "auto").strip().lower()
        if prov == "dml":
            prov = "directml"
        elif prov == "mps":
            prov = "coreml"
        if prov not in VALID_PROVIDERS:
            prov = "auto"

        def _opt_int(key: str, lo: int = 1, hi: int = 256) -> Optional[int]:
            val = raw.get(key)
            if val is None or val == "":
                return None
            try:
                iv = int(val)
                return max(lo, min(hi, iv))
            except (TypeError, ValueError):
                return None

        def _opt_float(key: str, lo: float = 2.0, hi: float = 1024.0) -> Optional[float]:
            val = raw.get(key)
            if val is None or val == "":
                return None
            try:
                fv = float(val)
                return round(max(lo, min(hi, fv)), 1)
            except (TypeError, ValueError):
                return None

        return cls(
            preset=preset,
            cpu_workers=_opt_int("cpu_workers", 1, 256),
            onnx_provider=prov,
            gpu_batch_size=_opt_int("gpu_batch_size", 1, 128),
            auto_oom_backoff=bool(raw.get("auto_oom_backoff", True)),
            max_ram_gb=_opt_float("max_ram_gb", 2.0, 1024.0),
            warm_r_workers=_opt_int("warm_r_workers", 0, 16),
            outer_stage_jobs=_opt_int("outer_stage_jobs", 1, 3),
            species_jobs=_opt_int("species_jobs", 1, 16),
            background_priority=bool(raw.get("background_priority", True)),
            throttle_on_battery=bool(raw.get("throttle_on_battery", True)),
            data_root_dir=str(raw.get("data_root_dir") or "").strip(),
            fp16_fast_gpu=bool(raw.get("fp16_fast_gpu", False)),
            stat_mode=(
                str(raw.get("stat_mode") or "publication_exact").strip().lower()
                if str(raw.get("stat_mode") or "publication_exact").strip().lower() in VALID_STAT_MODES
                else "publication_exact"
            ),
            thumb_cache_max_mb=max(50, min(4096, int(_opt_int("thumb_cache_max_mb", 50, 4096) or 500))),
            lazy_csv_exports=bool(raw.get("lazy_csv_exports", True)),
        )


@dataclass(frozen=True)
class ResolvedComputePlan:
    """Hardware-clamped runtime execution plan injected into Python, R, and ONNX stages."""

    requested_preset: str
    effective_preset: str
    battery_throttled: bool
    cpu_workers: int
    recommended_cpu_workers: int
    r_parallel_workers: int
    r_parallel_backend: str
    windows_psock_capped: bool
    onnx_provider: str
    gpu_batch_size: int
    auto_oom_backoff: bool
    lm3_internal_workers: int
    max_ram_gb: float
    parceler_min_free_ram_gib: float
    parceler_max_inflight: int
    parceler_sql_flush_size: int
    warm_r_enabled: bool
    warm_r_max_workers: int
    warm_r_max_rss_gb: float
    outer_stage_jobs: int
    species_jobs: int
    low_ram_streaming_mode: bool
    background_priority: bool
    data_root_dir: str
    fp16_fast_gpu: bool = False
    stat_mode: str = "publication_exact"
    thumb_cache_max_mb: int = 500
    lazy_csv_exports: bool = True
    configured_onnx_provider: str = "auto"

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    def to_runtime_env(self) -> Dict[str, str]:
        """Serialize safe bounded runtime controls to `PLANTMATICS_*` environment variables."""
        use_fp16 = bool(self.fp16_fast_gpu and self.onnx_provider != "CPUExecutionProvider")
        env_provider = (
            "CPUExecutionProvider"
            if self.configured_onnx_provider == "cpu"
            else ("auto" if self.configured_onnx_provider == "auto" else self.onnx_provider)
        )
        env: Dict[str, str] = {
            "PLANTMATICS_COMPUTE_PRESET": self.effective_preset,
            "PLANTMATICS_MAX_WORKERS": str(self.cpu_workers),
            "PLANTMATICS_R_MAX_WORKERS": str(self.r_parallel_workers),
            "PLANTMATICS_R_PARALLEL_BACKEND": self.r_parallel_backend,
            "PLANTMATICS_ONNX_PROVIDER": env_provider,
            "PLANTMATICS_ONNX_FP16": "1" if use_fp16 else "0",
            "PLANTMATICS_GPU_BATCH_SIZE": str(self.gpu_batch_size),
            "PLANTMATICS_AUTO_OOM_BACKOFF": "1" if self.auto_oom_backoff else "0",
            "PLANTMATICS_LM3_WORKERS": str(self.lm3_internal_workers),
            "PLANTMATICS_MAX_MEMORY_GB": f"{self.max_ram_gb:.1f}",
            "PLANTMATICS_MIN_FREE_RAM_GIB": f"{self.parceler_min_free_ram_gib:.2f}",
            "PLANTMATICS_PARCELER_MAX_INFLIGHT": str(self.parceler_max_inflight),
            "PLANTMATICS_PARCELER_FLUSH_SIZE": str(self.parceler_sql_flush_size),
            "PLANTMATICS_WARM_R_MAX_WORKERS": str(self.warm_r_max_workers),
            "PLANTMATICS_WARM_R_MAX_RSS_GB": f"{self.warm_r_max_rss_gb:.1f}",
            "PLANTMATICS_OUTER_STAGE_JOBS": str(self.outer_stage_jobs),
            "PLANTMATICS_SPECIES_JOBS": str(self.species_jobs),
            "PLANTMATICS_LOW_RAM_STREAMING": "1" if self.low_ram_streaming_mode else "0",
            "PLANTMATICS_BACKGROUND_PRIORITY": "1" if self.background_priority else "0",
            "PLANTMATICS_STAT_MODE": self.stat_mode,
            "PLANTMATICS_THUMB_CACHE_MAX_MB": str(self.thumb_cache_max_mb),
            "PLANTMATICS_LAZY_CSV_EXPORTS": "1" if self.lazy_csv_exports else "0",
        }
        if self.data_root_dir:
            env["PLANTMATICS_DATA_ROOT"] = self.data_root_dir
            env["PLANTMATICS_CACHE_DIR"] = str(Path(self.data_root_dir) / ".pipeline_cache")
        return env


def _vram_batch_size(vram_gib: float, provider: str, total_ram_gib: float, preset: str) -> int:
    if provider == "CPUExecutionProvider" or vram_gib <= 0.0:
        base = 4 if total_ram_gib <= 16.0 else (8 if total_ram_gib <= 32.0 else 16)
    elif vram_gib <= 4.5:
        base = 4
    elif vram_gib <= 8.5:
        base = 12 if preset != "max_performance" else 16
    elif vram_gib <= 16.5:
        base = 24 if preset != "max_performance" else 32
    else:
        base = 48 if preset != "max_performance" else 64
    if preset == "eco":
        return max(1, base // 2)
    return max(1, base)


def _balanced_cpu_workers(hw: HardwareSnapshot) -> int:
    quota = hw.effective_cpu_quota
    phys = min(hw.physical_cores, quota)
    if hw.hardware_tier == "compact_laptop":
        return max(1, min(phys, quota - 1) if quota > 2 else max(1, quota // 2))
    if hw.hardware_tier == "standard_laptop":
        return max(2, min(phys, max(2, quota - 2)))
    if hw.hardware_tier == "workstation":
        return max(4, min(quota - 2, int(round(quota * 0.75))))
    return max(8, min(64, int(round(quota * 0.80))))


def resolve_compute_plan(
    hw: HardwareSnapshot,
    settings: Optional[ComputeUserSettings] = None,
) -> ResolvedComputePlan:
    """Derive a safe, hardware-clamped execution plan from hardware snapshot and user preferences."""
    cfg = settings or ComputeUserSettings()
    battery_throttled = bool(cfg.throttle_on_battery and hw.on_battery is True and cfg.preset != "eco")
    eff_preset = "eco" if battery_throttled else cfg.preset

    rec_cpu = _balanced_cpu_workers(hw)
    quota = max(1, hw.effective_cpu_quota)
    phys = max(1, min(hw.physical_cores, quota))

    if eff_preset == "eco":
        auto_cpu = max(1, min(phys, max(1, int(math.floor(phys * 0.50)))))
        auto_ram = round(max(3.0, min(hw.total_ram_gib * 0.55, 24.0)), 1)
        auto_outer = 1
        auto_species = 1
        auto_warm_r = 0 if hw.total_ram_gib <= 12.0 else 1
        auto_warm_rss = 1.8 if hw.total_ram_gib <= 18.0 else 2.5
    elif eff_preset == "max_performance":
        auto_cpu = max(1, min(64, quota if quota <= 4 else max(2, int(round(quota * 0.95)))))
        auto_ram = round(max(4.0, hw.total_ram_gib * 0.85), 1)
        auto_outer = 1 if hw.total_ram_gib < 28.0 else (2 if hw.total_ram_gib < 60.0 else 3)
        auto_species = 1 if hw.total_ram_gib < 28.0 else (2 if hw.total_ram_gib < 60.0 else min(8, max(2, auto_cpu // 6)))
        auto_warm_r = 0 if hw.total_ram_gib <= 8.5 else (2 if hw.total_ram_gib < 28.0 else (4 if hw.total_ram_gib < 64.0 else 6))
        auto_warm_rss = 2.0 if hw.total_ram_gib < 20.0 else (3.5 if hw.total_ram_gib < 48.0 else 4.5)
    else:  # balanced or custom baseline
        auto_cpu = rec_cpu
        auto_ram = round(max(4.0, hw.total_ram_gib * 0.70), 1)
        auto_outer = 1 if hw.total_ram_gib < 28.0 else (2 if hw.total_ram_gib < 60.0 else 3)
        auto_species = 1 if hw.total_ram_gib < 28.0 else (2 if hw.total_ram_gib < 60.0 else 4)
        auto_warm_r = 0 if hw.total_ram_gib <= 9.0 else (1 if hw.total_ram_gib < 24.0 else (2 if hw.total_ram_gib < 60.0 else 4))
        auto_warm_rss = 1.8 if hw.total_ram_gib < 20.0 else (3.0 if hw.total_ram_gib < 48.0 else 4.5)

    cpu_workers = max(1, min(quota, cfg.cpu_workers if (cfg.cpu_workers is not None and not battery_throttled) else auto_cpu))
    max_ram_gb = round(max(3.0, min(hw.total_ram_gib * 0.90, cfg.max_ram_gb if (cfg.max_ram_gb is not None and not battery_throttled) else auto_ram)), 1)

    pref_prov = None if cfg.onnx_provider == "auto" else cfg.onnx_provider
    providers = resolve_onnx_providers(
        available_providers=hw.available_onnx_providers,
        force_cpu=(cfg.onnx_provider == "cpu"),
        preferred_provider=pref_prov,
    )
    eff_provider = providers[0] if providers else "CPUExecutionProvider"

    auto_bs = _vram_batch_size(hw.gpu_vram_gib, eff_provider, hw.total_ram_gib, eff_preset)
    gpu_bs = max(1, min(128, cfg.gpu_batch_size if (cfg.gpu_batch_size is not None and not battery_throttled) else auto_bs))

    warm_r_w = cfg.warm_r_workers if (cfg.warm_r_workers is not None and not battery_throttled) else auto_warm_r
    warm_r_w = max(0, min(8, warm_r_w))
    outer_j = cfg.outer_stage_jobs if (cfg.outer_stage_jobs is not None and not battery_throttled) else auto_outer
    outer_j = max(1, min(3, outer_j))
    species_j = cfg.species_jobs if (cfg.species_jobs is not None and not battery_throttled) else auto_species
    species_j = max(1, min(8, species_j))

    low_ram_mode = bool(hw.total_ram_gib <= 10.0 or max_ram_gb <= 8.0)
    if low_ram_mode:
        warm_r_w = 0
        outer_j = 1
        species_j = 1

    # Windows R `PSOCK` workers copy the full R heap instead of copy-on-write `fork()`.
    windows_psock_capped = False
    r_workers = cpu_workers
    r_backend = "auto"
    if low_ram_mode and eff_preset == "eco":
        r_workers = 1
        r_backend = "serial"
    elif hw.os_name == "Windows":
        psock_ram_cap = max(1, int(math.floor(max_ram_gb / 1.5)))
        if r_workers > psock_ram_cap:
            r_workers = psock_ram_cap
            windows_psock_capped = True

    min_free_gib = round(max(1.25, min(16.0, hw.total_ram_gib * 0.15)), 2)
    if low_ram_mode:
        max_inflight = 16
        flush_sz = 50
    elif hw.total_ram_gib <= 20.0:
        max_inflight = max(16, cpu_workers * 2)
        flush_sz = 150
    elif hw.total_ram_gib <= 48.0:
        max_inflight = max(32, cpu_workers * 4)
        flush_sz = 250
    else:
        max_inflight = max(cpu_workers * 8, 256)
        flush_sz = 500

    return ResolvedComputePlan(
        requested_preset=cfg.preset,
        effective_preset=eff_preset,
        battery_throttled=battery_throttled,
        cpu_workers=cpu_workers,
        recommended_cpu_workers=rec_cpu,
        r_parallel_workers=r_workers,
        r_parallel_backend=r_backend,
        windows_psock_capped=windows_psock_capped,
        onnx_provider=eff_provider,
        gpu_batch_size=gpu_bs,
        auto_oom_backoff=bool(cfg.auto_oom_backoff),
        lm3_internal_workers=max(1, min(cpu_workers, 32)),
        max_ram_gb=max_ram_gb,
        parceler_min_free_ram_gib=min_free_gib,
        parceler_max_inflight=max_inflight,
        parceler_sql_flush_size=flush_sz,
        warm_r_enabled=(warm_r_w > 0),
        warm_r_max_workers=warm_r_w,
        warm_r_max_rss_gb=round(min(auto_warm_rss, max(1.0, max_ram_gb * 0.45)), 1),
        outer_stage_jobs=outer_j,
        species_jobs=species_j,
        low_ram_streaming_mode=low_ram_mode,
        background_priority=bool(cfg.background_priority or eff_preset == "eco"),
        data_root_dir=cfg.data_root_dir,
        fp16_fast_gpu=bool(cfg.fp16_fast_gpu and eff_provider != "CPUExecutionProvider"),
        stat_mode=cfg.stat_mode,
        thumb_cache_max_mb=cfg.thumb_cache_max_mb,
        lazy_csv_exports=bool(cfg.lazy_csv_exports),
        configured_onnx_provider=cfg.onnx_provider,
    )


def default_compute_settings_path(workspace_root: Optional[Path] = None) -> Path:
    """Resolve user-level persistent JSON path for Studio compute preferences."""
    override = os.environ.get("PLANTMATICS_COMPUTE_SETTINGS_PATH", "").strip()
    if override:
        return Path(override).expanduser().resolve()
    xdg = os.environ.get("XDG_CONFIG_HOME", "").strip()
    if xdg:
        return Path(xdg).expanduser() / "plantmatics" / "compute_settings.json"
    if os.name == "nt" and os.environ.get("APPDATA"):
        return Path(os.environ["APPDATA"]) / "Plantmatics" / "compute_settings.json"
    return Path.home() / ".config" / "plantmatics" / "compute_settings.json"


def load_compute_settings(settings_path: Optional[Path] = None) -> ComputeUserSettings:
    """Load persisted compute preferences cleanly, defaulting to Balanced when absent."""
    p = settings_path or default_compute_settings_path()
    if not p.is_file():
        return ComputeUserSettings()
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(raw, Mapping):
            return ComputeUserSettings.from_dict(raw)
    except (OSError, ValueError):
        pass
    return ComputeUserSettings()


def save_compute_settings(
    settings: ComputeUserSettings,
    settings_path: Optional[Path] = None,
) -> Path:
    """Persist compute preferences atomically to disk."""
    p = settings_path or default_compute_settings_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    atomic_write_text(p, json.dumps(settings.to_dict(), indent=2) + "\n")
    return p


def estimate_study_resources(
    hw: HardwareSnapshot,
    plan: ResolvedComputePlan,
    *,
    n_vouchers: int = 120,
    modalities: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Estimate pre-flight runtime, peak RAM, disk usage, and low-spec advisories for the Composer."""
    n = max(1, int(n_vouchers))
    mods = set(modalities or ("morphometrics", "ecology", "genomics", "synthesis"))
    has_gpu = plan.onnx_provider != "CPUExecutionProvider"

    # Approximate seconds per sheet based on active hardware accelerator and CPU parallelism
    vision_s_per_sheet = (0.45 if hw.gpu_vram_gib >= 12.0 else 0.85) if has_gpu else (4.2 / max(1.0, math.sqrt(plan.cpu_workers)))
    morph_s = (0.045 * n) / max(1.0, math.sqrt(plan.r_parallel_workers)) if "morphometrics" in mods else 0.0
    eco_s = (0.06 * n + 8.0) / max(1.0, math.sqrt(plan.r_parallel_workers)) if "ecology" in mods else 0.0
    geno_s = (0.03 * n + 5.0) if "genomics" in mods else 0.0
    total_min = round(max(0.5, (n * vision_s_per_sheet + morph_s + eco_s + geno_s) / 60.0), 1)

    base_ram = 1.6 if plan.low_ram_streaming_mode else 2.8
    worker_ram = 0.25 * plan.cpu_workers + (0.65 * plan.warm_r_max_workers)
    est_ram_gb = round(min(plan.max_ram_gb, base_ram + worker_ram + (0.0012 * n)), 1)
    est_disk_gb = round(max(0.1, (n * 1.45) / 1024.0), 2)

    severity = "ok"
    advisory = ""
    suggested_action = "none"
    if est_disk_gb > hw.storage_free_gib * 0.85:
        severity = "warning"
        advisory = f"Estimated study cache ({est_disk_gb:.1f} GB) is close to free drive space ({hw.storage_free_gib:.1f} GB). Point Data Storage to an external SSD in Compute Settings."
        suggested_action = "change_storage"
    elif (n >= 1500 and not has_gpu) or (n >= 1000 and hw.total_ram_gib <= 16.0):
        severity = "advisory"
        advisory = (
            f"Large study ({n:,} sheets) on {hw.hardware_tier_label}: consider Eco / Low-RAM mode "
            "or attaching a remote HPC node in Settings -> Compute."
        )
        suggested_action = "switch_to_eco" if plan.effective_preset != "eco" else "remote_hpc"
    elif plan.battery_throttled:
        severity = "advisory"
        advisory = "Running on laptop battery: auto-throttled to Eco profile to protect battery and thermals."
        suggested_action = "none"

    return {
        "n_vouchers": n,
        "estimated_minutes": total_min,
        "estimated_ram_gb": est_ram_gb,
        "estimated_disk_gb": est_disk_gb,
        "effective_preset": plan.effective_preset,
        "cpu_workers": plan.cpu_workers,
        "onnx_provider": plan.onnx_provider,
        "severity": severity,
        "advisory": advisory,
        "suggested_action": suggested_action,
    }


def run_quick_hardware_benchmark(storage_path: Optional[Path] = None) -> Dict[str, Any]:
    """Run a deterministic <= 3-second local micro-benchmark (EFA FFT + SQLite WAL throughput)."""
    hw = detect_hardware_snapshot(storage_path=storage_path)
    t0 = time.perf_counter()
    rng = np.random.default_rng(42)
    contours = rng.normal(size=(240, 120, 2)).astype(np.float32)
    _ = np.fft.rfft(contours, axis=1)
    efa_ms = round((time.perf_counter() - t0) * 1000.0, 1)

    t1 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="pm_bench_") as td:
        db_f = Path(td) / "bench.sqlite"
        conn = sqlite3.connect(str(db_f))
        conn.execute("PRAGMA journal_mode=WAL;")
        conn.execute("CREATE TABLE t (id INTEGER PRIMARY KEY, v REAL);")
        with conn:
            conn.executemany("INSERT INTO t (id, v) VALUES (?, ?);", [(i, float(i) * 0.5) for i in range(1500)])
        _ = conn.execute("SELECT COUNT(*) FROM t;").fetchone()
        conn.close()
    sqlite_ms = round((time.perf_counter() - t1) * 1000.0, 1)

    has_gpu = hw.primary_provider != "CPUExecutionProvider"
    cpu_factor = max(1.0, min(16.0, float(hw.effective_cpu_quota) / 2.0))
    speed_idx = (1000.0 / max(15.0, efa_ms + sqlite_ms)) * cpu_factor * (3.2 if has_gpu else 1.0)
    sheets_per_min = round(max(4.0, min(240.0, speed_idx * 1.8)), 1)
    score_label = (
        "HPC / Flagship Workstation" if sheets_per_min >= 90
        else ("Fast Workstation" if sheets_per_min >= 40
        else ("Balanced Laptop" if sheets_per_min >= 16 else "Compact / CPU-Only"))
    )
    return {
        "efa_fft_ms": efa_ms,
        "sqlite_wal_ms": sqlite_ms,
        "estimated_sheets_per_min": sheets_per_min,
        "score_label": score_label,
        "hardware_tier": hw.hardware_tier,
        "primary_provider": hw.primary_provider,
    }
