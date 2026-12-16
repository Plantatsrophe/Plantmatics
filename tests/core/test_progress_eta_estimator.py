"""Unit tests for work-weighted 0%-100% progress tracking and EWMA ETA calibration."""

from __future__ import annotations

from pathlib import Path
import threading

import pytest

from plantmatics.core.config.compute_profiles import ComputeUserSettings, resolve_compute_plan
from plantmatics.core.runtime.hardware_profiler import HardwareSnapshot
from plantmatics.pipeline.dag.progress_estimator import (
    PROGRESS_MARKER,
    PipelineProgressTracker,
    format_eta_label,
    load_stage_timing_history,
    parse_progress_line,
    record_stage_timing_history,
)


def _mock_hw(*, gpu: bool, cores: int = 8) -> HardwareSnapshot:
    return HardwareSnapshot(
        os_name="Linux",
        arch="x86_64",
        cpu_model="Test CPU",
        physical_cores=cores,
        logical_cores=cores * 2,
        effective_cpu_quota=cores,
        is_cgroup_constrained=False,
        total_ram_gib=32.0,
        available_ram_gib=24.0,
        cgroup_ram_limit_gib=None,
        available_onnx_providers=["CUDAExecutionProvider", "CPUExecutionProvider"] if gpu else ["CPUExecutionProvider"],
        primary_provider="CUDAExecutionProvider" if gpu else "CPUExecutionProvider",
        gpu_name="RTX 4090" if gpu else "CPU Only",
        gpu_vendor="nvidia" if gpu else "cpu",
        gpu_vram_gib=24.0 if gpu else 0.0,
        is_unified_memory=False,
        storage_path="/tmp",
        storage_free_gib=200.0,
        storage_total_gib=500.0,
        low_storage_warning=False,
        on_battery=False,
        power_source_label="AC Power",
        hardware_tier="workstation" if gpu else "midrange_laptop",
        hardware_tier_label="Workstation" if gpu else "Laptop",
        hardware_summary_label="Test HW",
    )


def test_starts_at_zero_and_weights_vision_higher_on_large_cpu_cohort() -> None:
    cpu_hw = _mock_hw(gpu=False, cores=4)
    cpu_plan = resolve_compute_plan(cpu_hw, ComputeUserSettings())
    gpu_hw = _mock_hw(gpu=True, cores=16)
    gpu_plan = resolve_compute_plan(gpu_hw, ComputeUserSettings())

    now = [100.0]
    t_cpu = PipelineProgressTracker(
        active_steps=(1, 2, 3, 4, 5, 6, 7), n_vouchers=500, hw=cpu_hw, compute_plan=cpu_plan, history={}, clock_fn=lambda: now[0]
    )
    t_gpu = PipelineProgressTracker(
        active_steps=(1, 2, 3, 4, 5, 6, 7), n_vouchers=20, hw=gpu_hw, compute_plan=gpu_plan, history={}, clock_fn=lambda: now[0]
    )

    assert pytest.approx(sum(t_cpu.weights.values()), abs=1e-6) == 1.0
    assert t_cpu.weights[2] > 0.70
    assert t_cpu.weights[2] > t_gpu.weights[2]

    ev0 = t_cpu.start_step(1, "Starting intake...")
    assert ev0["pct"] == 0.0
    assert ev0["eta_calibrated"] is False
    assert ev0["eta_label"] == "Calibrating ETA..."


def test_monotonic_progress_ewma_eta_and_parallel_wave_safety() -> None:
    hw = _mock_hw(gpu=True, cores=8)
    plan = resolve_compute_plan(hw, ComputeUserSettings())
    now = [0.0]
    events = []
    tracker = PipelineProgressTracker(
        active_steps=(2, 3, 4, 5, 6, 7),
        n_vouchers=100,
        hw=hw,
        compute_plan=plan,
        emit_fn=events.append,
        history={},
        clock_fn=lambda: now[0],
    )

    tracker.start_step(0)
    now[0] += 1.5
    ev_pf = tracker.finish_step(0)
    assert 0.0 < ev_pf["pct"] < 15.0

    tracker.start_step(2, total_items=100)
    now[0] += 10.0
    ev_mid = tracker.update_items(2, 50, 100, unit="sheets", substage="parceling")
    assert ev_mid["eta_calibrated"] is True
    assert ev_mid["eta_sec"] is not None and ev_mid["eta_sec"] > 0
    assert ev_mid["items_done"] == 50 and ev_mid["items_total"] == 100
    assert "remaining" in ev_mid["eta_label"]

    now[0] += 10.0
    ev_s2_done = tracker.finish_step(2)
    assert ev_s2_done["pct"] > ev_mid["pct"]

    # Concurrent parallel branches (3->4, 5, 6)
    def _run(steps: tuple[int, ...]) -> None:
        for s in steps:
            tracker.start_step(s)
            tracker.update_items(s, 5, 10)
            tracker.finish_step(s, cached=(s == 6))

    threads = [threading.Thread(target=_run, args=(br,)) for br in ((3, 4), (5,), (6,))]
    for th in threads:
        th.start()
    for th in threads:
        th.join()

    tracker.start_step(7)
    ev_end = tracker.finish_step(7)
    assert ev_end["pct"] == 100.0
    assert ev_end["eta_label"] == "Completed"
    pcts = [float(e["pct"]) for e in events]
    assert pcts == sorted(pcts)


def test_parse_progress_markers_and_timing_history_roundtrip(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    p1 = parse_progress_line(f'{PROGRESS_MARKER} {{"step":2,"done":42,"total":200,"unit":"sheets","substage":"gpu"}}')
    assert p1 == {"step": 2, "done": 42, "total": 200, "unit": "sheets", "substage": "gpu"}

    p2 = parse_progress_line("Parceling Progress: [Processed: 48 | Skipped: 2 | Total: 200 | FreeRAM: 14.2 GiB]")
    assert p2 is not None and p2["step"] == 2 and p2["done"] == 50 and p2["total"] == 200

    assert format_eta_label(185, True) == "~3m 05s remaining"
    assert format_eta_label(3, True) == "< 5s remaining"
    assert format_eta_label(40, False) == "Calibrating ETA..."

    monkeypatch.setenv("PLANTMATICS_COMPUTE_SETTINGS_PATH", str(tmp_path / "compute_settings.json"))
    record_stage_timing_history({"step02_sec": 60.0, "step03_sec": 12.0, "step04_sec": 0.1, "step04_saved_sec": 9.0}, n_vouchers=100, gpu_accelerated=True)
    hist = load_stage_timing_history()
    assert pytest.approx(hist["gpu_step02_spv"], abs=1e-4) == 0.6
    assert "gpu_step04_spv" not in hist
