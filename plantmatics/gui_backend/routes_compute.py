"""FastAPI routes for hardware autodetection, adaptive compute profiles, benchmark, and job pause/resume."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel

from plantmatics.core.config.compute_profiles import (
    ComputeUserSettings,
    estimate_study_resources,
    load_compute_settings,
    resolve_compute_plan,
    run_quick_hardware_benchmark,
    save_compute_settings,
)
from plantmatics.core.runtime.gpu_runtime_manager import disable_gpu_acceleration, enable_gpu_acceleration, get_gpu_runtime_status
from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot, get_live_resource_telemetry
from plantmatics.core.runtime.hpc_script_exporter import export_hpc_cluster_bundle

router = APIRouter(tags=["compute"])


class ComputeSettingsUpdate(BaseModel):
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


class ComputeEstimateRequest(BaseModel):
    n_vouchers: int = 120
    modalities: Optional[List[str]] = None
    preset_override: Optional[str] = None


class HpcExportRequest(BaseModel):
    scheduler: str = "both"
    study_name: Optional[str] = None
    target_genus: Optional[str] = None
    bauplan_id: Optional[str] = None
    evolutionary_mode: Optional[str] = None
    modalities: Optional[List[str]] = None
    cpus: int = 16
    mem_gb: int = 64
    gpus: int = 1
    walltime: str = "12:00:00"
    partition: str = "general"
    queue: str = "batch"
    account: str = ""
    email: str = ""
    job_name: str = ""
    output_dir: Optional[str] = None


def _resolve_storage_dir(request: Request, settings: ComputeUserSettings) -> Path:
    if settings.data_root_dir:
        return Path(settings.data_root_dir).expanduser()
    ws: Path = request.app.state.workspace_root
    data_dir = ws / "data"
    return data_dir if data_dir.exists() else ws


@router.get("/api/v2/compute/hardware")
def api_get_hardware(request: Request, refresh: bool = False) -> Dict[str, Any]:
    """Return live hardware capabilities, saved user compute preferences, and resolved runtime plan."""
    settings = load_compute_settings()
    hw = detect_hardware_snapshot(storage_path=_resolve_storage_dir(request, settings), force_refresh=refresh)
    plan = resolve_compute_plan(hw, settings)
    return {
        "hardware": hw.to_dict(),
        "settings": settings.to_dict(),
        "resolved_plan": plan.to_dict(),
    }


@router.get("/api/v2/compute/settings")
def api_get_compute_settings(request: Request) -> Dict[str, Any]:
    """Return persisted compute preferences and active resolved runtime bounds."""
    settings = load_compute_settings()
    hw = detect_hardware_snapshot(storage_path=_resolve_storage_dir(request, settings))
    plan = resolve_compute_plan(hw, settings)
    return {"settings": settings.to_dict(), "resolved_plan": plan.to_dict()}


@router.put("/api/v2/compute/settings")
def api_update_compute_settings(request: Request, body: ComputeSettingsUpdate) -> Dict[str, Any]:
    """Persist user hardware and parallelization preferences and return clamped runtime plan."""
    settings = ComputeUserSettings.from_dict(body.model_dump())
    if settings.data_root_dir:
        target = Path(settings.data_root_dir).expanduser()
        if target.exists() and not target.is_dir():
            raise HTTPException(status_code=422, detail="Data & Cache Storage path must be a directory.")
    save_compute_settings(settings)
    hw = detect_hardware_snapshot(storage_path=_resolve_storage_dir(request, settings), force_refresh=False)
    plan = resolve_compute_plan(hw, settings)
    return {
        "hardware": hw.to_dict(),
        "settings": settings.to_dict(),
        "resolved_plan": plan.to_dict(),
    }


@router.post("/api/v2/compute/estimate")
def api_estimate_compute(request: Request, body: ComputeEstimateRequest) -> Dict[str, Any]:
    """Estimate pre-flight runtime, peak RAM, disk cache footprint, and hardware advisories."""
    settings = load_compute_settings()
    if body.preset_override:
        eff_dict = settings.to_dict()
        eff_dict["preset"] = body.preset_override
        settings = ComputeUserSettings.from_dict(eff_dict)
    hw = detect_hardware_snapshot(storage_path=_resolve_storage_dir(request, settings))
    plan = resolve_compute_plan(hw, settings)
    return estimate_study_resources(
        hw,
        plan,
        n_vouchers=body.n_vouchers,
        modalities=body.modalities,
    )


@router.post("/api/v2/compute/benchmark")
def api_run_compute_benchmark(request: Request) -> Dict[str, Any]:
    """Run a lightweight <= 3-second local micro-benchmark for EFA and SQLite WAL throughput."""
    settings = load_compute_settings()
    return run_quick_hardware_benchmark(storage_path=_resolve_storage_dir(request, settings))


@router.get("/api/v2/compute/telemetry")
def api_compute_telemetry(request: Request) -> Dict[str, Any]:
    """Return lightweight live CPU/RAM/power telemetry plus Warm-R pool state."""
    settings = load_compute_settings()
    active_w = request.app.state.jobs.active_worker_count()
    out = get_live_resource_telemetry(
        storage_path=_resolve_storage_dir(request, settings),
        active_workers=active_w,
    )
    mgr = getattr(request.app.state, "warm_r_manager", None)
    out["warm_r_pool"] = mgr.status() if mgr is not None else {"active": False, "workers": 0}
    return out


@router.post("/api/v2/compute/prewarm")
def api_prewarm_compute(request: Request, stage_key: str = "step03") -> Dict[str, Any]:
    """Speculatively pre-warm 1 Warm-R slot when Composer opens (strictly >= 16 GB RAM)."""
    mgr = getattr(request.app.state, "warm_r_manager", None)
    if mgr is None:
        return {"status": "skipped", "reason": "no_pool"}
    return mgr.speculative_prewarm(stage_key=stage_key)


@router.get("/api/v2/compute/waterfall")
def api_compute_waterfall(request: Request) -> Dict[str, Any]:
    """Return latest run stage-by-stage timing waterfall and memoization savings."""
    ws = Path(request.app.state.workspace_root).resolve()
    runs_dir = ws / "runs"
    candidates: List[Path] = []
    if runs_dir.is_dir():
        for meta_p in runs_dir.glob("*/outputs/reports/run_metadata.json"):
            if meta_p.is_file():
                candidates.append(meta_p)
    candidates.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    if not candidates:
        return {"run_id": "", "stages": [], "total_sec": 0.0, "saved_sec": 0.0}
    try:
        meta = json.loads(candidates[0].read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"run_id": "", "stages": [], "total_sec": 0.0, "saved_sec": 0.0}
    timings = meta.get("step_timings") or {}
    stages: List[Dict[str, Any]] = []
    total_sec = 0.0
    saved_sec = 0.0
    for key in ("preflight", "step02", "step03", "step04", "step05", "step06", "step07"):
        sec_k = f"{key}_sec"
        if sec_k in timings:
            dur = round(float(timings[sec_k] or 0.0), 3)
            sav = round(float(timings.get(f"{key}_saved_sec") or 0.0), 3)
            stages.append({"stage": key, "elapsed_sec": dur, "saved_sec": sav, "cache_hit": sav > 0.0})
            total_sec += dur
            saved_sec += sav
    return {
        "run_id": str(meta.get("run_id") or candidates[0].parents[2].name),
        "stages": stages,
        "total_sec": round(total_sec, 3),
        "saved_sec": round(saved_sec, 3),
    }


@router.post("/api/v2/compute/export-hpc")
def api_export_hpc_scripts(request: Request, body: HpcExportRequest) -> Dict[str, Any]:
    """Export ready-to-submit SLURM (.sbatch) and PBS/Torque (.pbs) cluster batch scripts + manifest."""
    active_study = getattr(request.app.state, "active_study", None) or {}
    ws = Path(request.app.state.workspace_root).resolve()
    default_out = (
        Path(str(active_study["exports_dir"])) / "hpc_batch"
        if active_study.get("exports_dir")
        else ws / "exports" / "hpc_batch"
    )
    out_dir = Path(body.output_dir).expanduser() if body.output_dir else default_out

    active_plans: Dict[str, Any] = {}
    for attr, key in (
        ("active_morph_session", "morphometrics_plan"),
        ("active_ecology_session", "ecology_plan"),
        ("active_genomics_session", "genomics_plan"),
        ("active_harvester_session", "harvester_session"),
    ):
        sess = getattr(request.app.state, attr, None)
        if isinstance(sess, dict):
            val = sess.get("plan_path") or sess.get("session_path") or sess.get("output_dir")
            if val:
                active_plans[key] = str(val)

    try:
        return export_hpc_cluster_bundle(
            out_dir,
            scheduler=body.scheduler,
            study_name=body.study_name or str(active_study.get("name") or "Plantmatics Study"),
            target_genus=body.target_genus or str(active_study.get("target_genus") or "Packera"),
            bauplan_id=body.bauplan_id or str(active_study.get("bauplan_id") or "auto"),
            evolutionary_mode=body.evolutionary_mode or str(active_study.get("evolutionary_mode") or "auto"),
            modalities=body.modalities,
            cpus=body.cpus,
            mem_gb=body.mem_gb,
            gpus=body.gpus,
            walltime=body.walltime,
            partition=body.partition,
            queue=body.queue,
            account=body.account,
            email=body.email,
            job_name=body.job_name,
            study_dir=str(active_study.get("study_dir") or ""),
            db_path=str(active_study.get("db_path") or getattr(request.app.state, "db_path", "")),
            active_plans=active_plans,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/api/v2/jobs/{job_id}/pause")
def api_pause_job(request: Request, job_id: str) -> Dict[str, Any]:
    """Cooperatively pause an active pipeline job at the next safe checkpoint boundary."""
    rec = request.app.state.jobs.pause_job(job_id)
    if rec is None:
        raise HTTPException(status_code=404, detail=f"Job '{job_id}' not found.")
    return rec


@router.post("/api/v2/jobs/{job_id}/resume")
def api_resume_job(request: Request, job_id: str) -> Dict[str, Any]:
    """Resume a cooperatively paused pipeline job cleanly."""
    rec = request.app.state.jobs.resume_job(job_id)
    if rec is None:
        raise HTTPException(status_code=404, detail=f"Job '{job_id}' not found.")
    return rec


@router.get("/api/v2/compute/gpu-runtime")
def api_get_gpu_runtime() -> Dict[str, Any]:
    return get_gpu_runtime_status()


@router.post("/api/v2/compute/gpu-runtime/enable")
def api_enable_gpu_runtime(backend: str = "auto", dry_run: bool = False) -> Dict[str, Any]:
    try:
        return enable_gpu_acceleration(backend=backend, dry_run=dry_run)
    except RuntimeError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc


@router.post("/api/v2/compute/gpu-runtime/disable")
def api_disable_gpu_runtime() -> Dict[str, Any]:
    return disable_gpu_acceleration()
