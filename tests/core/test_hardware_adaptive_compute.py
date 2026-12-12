"""Unit & FastAPI contract tests for cross-OS hardware autodetection, adaptive compute presets, and OOM backoff."""

from __future__ import annotations

import os
from pathlib import Path
import tempfile
import threading
import time
import unittest

from fastapi.testclient import TestClient

from plantmatics.core.config.compute_profiles import (
    ComputeUserSettings,
    estimate_study_resources,
    load_compute_settings,
    resolve_compute_plan,
    run_quick_hardware_benchmark,
    save_compute_settings,
)
from plantmatics.core.runtime.hardware_profiler import (
    HardwareSnapshot,
    classify_hardware_tier,
    detect_hardware_snapshot,
    get_memory_snapshot_gib,
)
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.vision.lm3.onnx_provider_utils import is_onnx_oom_error, run_onnx_with_oom_backoff


def _mock_hw(
    *,
    os_name: str = "Linux",
    arch: str = "x86_64",
    physical_cores: int = 8,
    logical_cores: int = 16,
    effective_cpu_quota: int = 16,
    total_ram_gib: float = 32.0,
    available_ram_gib: float = 22.0,
    providers: tuple[str, ...] = ("CUDAExecutionProvider", "CPUExecutionProvider"),
    primary_provider: str = "CUDAExecutionProvider",
    gpu_name: str = "NVIDIA RTX 4070",
    gpu_vendor: str = "NVIDIA",
    gpu_vram_gib: float = 12.0,
    is_unified_memory: bool = False,
    storage_free_gib: float = 180.0,
    on_battery: bool | None = False,
) -> HardwareSnapshot:
    tier, tier_label = classify_hardware_tier(
        total_ram_gib=total_ram_gib,
        physical_cores=physical_cores,
        effective_cpu_quota=effective_cpu_quota,
        gpu_vram_gib=gpu_vram_gib,
    )
    return HardwareSnapshot(
        os_name=os_name,
        arch=arch,
        cpu_model="Test CPU",
        physical_cores=physical_cores,
        logical_cores=logical_cores,
        effective_cpu_quota=effective_cpu_quota,
        is_cgroup_constrained=(effective_cpu_quota < logical_cores),
        total_ram_gib=total_ram_gib,
        available_ram_gib=available_ram_gib,
        cgroup_ram_limit_gib=None,
        available_onnx_providers=providers,
        primary_provider=primary_provider,
        gpu_name=gpu_name,
        gpu_vendor=gpu_vendor,
        gpu_vram_gib=gpu_vram_gib,
        is_unified_memory=is_unified_memory,
        storage_path="/tmp",
        storage_free_gib=storage_free_gib,
        storage_total_gib=512.0,
        low_storage_warning=(storage_free_gib < 15.0),
        on_battery=on_battery,
        power_source_label="On Battery" if on_battery else "Plugged In",
        hardware_tier=tier,
        hardware_tier_label=tier_label,
        hardware_summary_label="Test Summary",
    )


class TestHardwareAdaptiveCompute(unittest.TestCase):
    """Verify hardware profiling, preset scaling, Windows PSOCK RAM guards, OOM backoff, and compute APIs."""

    def test_live_hardware_snapshot_and_memory_probe(self) -> None:
        tot, avail, _ = get_memory_snapshot_gib()
        self.assertGreaterEqual(tot, 1.0)
        self.assertGreater(avail, 0.0)
        self.assertLessEqual(avail, tot)
        hw = detect_hardware_snapshot(force_refresh=True)
        self.assertGreaterEqual(hw.effective_cpu_quota, 1)
        self.assertIn(hw.hardware_tier, {"compact_laptop", "standard_laptop", "workstation", "high_throughput_hpc"})

    def test_four_hardware_tiers_and_low_ram_streaming_mode(self) -> None:
        # 1. 8 GB CPU-only student laptop -> compact_laptop + low-RAM streaming mode
        hw_8g = _mock_hw(
            physical_cores=4, logical_cores=8, effective_cpu_quota=8,
            total_ram_gib=8.0, available_ram_gib=4.5,
            providers=("CPUExecutionProvider",), primary_provider="CPUExecutionProvider",
            gpu_name="CPU Only", gpu_vendor="CPU", gpu_vram_gib=0.0,
        )
        self.assertEqual(hw_8g.hardware_tier, "compact_laptop")
        plan_8g = resolve_compute_plan(hw_8g, ComputeUserSettings(preset="balanced"))
        self.assertTrue(plan_8g.low_ram_streaming_mode)
        self.assertFalse(plan_8g.warm_r_enabled)
        self.assertEqual(plan_8g.warm_r_max_workers, 0)
        self.assertEqual(plan_8g.parceler_max_inflight, 16)
        self.assertEqual(plan_8g.parceler_sql_flush_size, 50)
        self.assertEqual(plan_8g.outer_stage_jobs, 1)
        self.assertEqual(plan_8g.gpu_batch_size, 4)
        self.assertLess(plan_8g.parceler_min_free_ram_gib, 2.0)

        # 2. 16 GB Apple Silicon unified MacBook -> standard_laptop + CoreML
        hw_mac = _mock_hw(
            os_name="Darwin", arch="arm64", physical_cores=8, logical_cores=8, effective_cpu_quota=8,
            total_ram_gib=16.0, available_ram_gib=10.5,
            providers=("CoreMLExecutionProvider", "CPUExecutionProvider"),
            primary_provider="CoreMLExecutionProvider", gpu_name="Apple M2", gpu_vendor="Apple",
            gpu_vram_gib=10.4, is_unified_memory=True,
        )
        self.assertEqual(hw_mac.hardware_tier, "standard_laptop")
        plan_mac = resolve_compute_plan(hw_mac, ComputeUserSettings(preset="balanced"))
        self.assertEqual(plan_mac.onnx_provider, "CoreMLExecutionProvider")
        self.assertEqual(plan_mac.warm_r_max_workers, 1)
        self.assertLessEqual(plan_mac.cpu_workers, 6)

        # 3. 16 GB Windows 16-thread laptop -> Windows PSOCK RAM duplication cap triggers cleanly!
        hw_win = _mock_hw(
            os_name="Windows", physical_cores=8, logical_cores=16, effective_cpu_quota=16,
            total_ram_gib=16.0, available_ram_gib=11.0,
            providers=("DmlExecutionProvider", "CPUExecutionProvider"),
            primary_provider="DmlExecutionProvider", gpu_name="RTX 3050 Laptop", gpu_vendor="NVIDIA",
            gpu_vram_gib=4.0,
        )
        plan_win = resolve_compute_plan(hw_win, ComputeUserSettings(preset="max_performance"))
        self.assertTrue(plan_win.windows_psock_capped)
        self.assertLess(plan_win.r_parallel_workers, plan_win.cpu_workers)
        self.assertEqual(plan_win.gpu_batch_size, 4)  # 4 GB VRAM capped safely

        # 4. 256 GB 64-core Linux RTX 4080 workstation -> high_throughput_hpc
        hw_hpc = _mock_hw(
            os_name="Linux", physical_cores=32, logical_cores=64, effective_cpu_quota=64,
            total_ram_gib=256.0, available_ram_gib=220.0, gpu_vram_gib=24.0,
        )
        self.assertEqual(hw_hpc.hardware_tier, "high_throughput_hpc")
        plan_hpc = resolve_compute_plan(hw_hpc, ComputeUserSettings(preset="max_performance"))
        self.assertEqual(plan_hpc.outer_stage_jobs, 3)
        self.assertGreaterEqual(plan_hpc.species_jobs, 4)
        self.assertEqual(plan_hpc.gpu_batch_size, 64)
        self.assertEqual(plan_hpc.parceler_sql_flush_size, 500)

    def test_battery_auto_throttle_and_cgroup_quota_clamping(self) -> None:
        hw_bat = _mock_hw(
            physical_cores=8, logical_cores=16, effective_cpu_quota=6,
            total_ram_gib=16.0, on_battery=True,
        )
        self.assertTrue(hw_bat.is_cgroup_constrained)
        plan_throttled = resolve_compute_plan(hw_bat, ComputeUserSettings(preset="max_performance", throttle_on_battery=True))
        self.assertTrue(plan_throttled.battery_throttled)
        self.assertEqual(plan_throttled.effective_preset, "eco")
        self.assertLessEqual(plan_throttled.cpu_workers, 4)

        # User explicitly requesting 999 workers is clamped strictly to cgroup quota (6)
        plan_clamped = resolve_compute_plan(
            hw_bat, ComputeUserSettings(preset="custom", cpu_workers=999, throttle_on_battery=False)
        )
        self.assertEqual(plan_clamped.cpu_workers, 6)

        # Custom preset with null cpu_workers inherits auto workers cleanly while honoring batch & Warm-R overrides
        plan_custom_partial = resolve_compute_plan(
            hw_bat,
            ComputeUserSettings(preset="custom", cpu_workers=None, gpu_batch_size=4, warm_r_workers=0, throttle_on_battery=False),
        )
        self.assertGreaterEqual(plan_custom_partial.cpu_workers, 1)
        self.assertEqual(plan_custom_partial.gpu_batch_size, 4)
        self.assertFalse(plan_custom_partial.warm_r_enabled)
        self.assertFalse(plan_clamped.battery_throttled)

    def test_onnx_oom_batch_backoff_and_cpu_fallback(self) -> None:
        items = list(range(10))
        calls: list[tuple[int, bool]] = []
        notices: list[str] = []

        def _flaky_infer(chunk: list[int], force_cpu: bool) -> list[int]:
            calls.append((len(chunk), force_cpu))
            if not force_cpu:
                if len(chunk) > 1:
                    raise RuntimeError("CUDA_ERROR_OUT_OF_MEMORY: BFCArena alloc failed")
                if chunk[0] == 3:
                    raise RuntimeError("DXGI_ERROR_DEVICE out of memory at batch 1")
            return [x * 10 for x in chunk]

        out = run_onnx_with_oom_backoff(
            items,
            _flaky_infer,
            initial_batch_size=8,
            allow_backoff=True,
            on_fallback=notices.append,
        )
        self.assertEqual(out, [x * 10 for x in items])
        self.assertTrue(any("Reduced vision batch size" in m for m in notices))
        self.assertTrue(any("CPUExecutionProvider" in m for m in notices))
        self.assertTrue(is_onnx_oom_error(RuntimeError("CUDA out of memory")))
        self.assertFalse(is_onnx_oom_error(ValueError("bad input shape")))

    def test_preflight_estimator_benchmark_and_settings_persistence(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            cfg_p = Path(td) / "compute_settings.json"
            s_in = ComputeUserSettings(preset="custom", cpu_workers=4, onnx_provider="cpu", gpu_batch_size=4)
            save_compute_settings(s_in, settings_path=cfg_p)
            s_out = load_compute_settings(settings_path=cfg_p)
            self.assertEqual(s_out, s_in)

        hw_lap = _mock_hw(
            physical_cores=4, logical_cores=8, effective_cpu_quota=8,
            total_ram_gib=16.0, providers=("CPUExecutionProvider",),
            primary_provider="CPUExecutionProvider", gpu_vram_gib=0.0,
        )
        plan_lap = resolve_compute_plan(hw_lap, ComputeUserSettings(preset="balanced"))
        est = estimate_study_resources(hw_lap, plan_lap, n_vouchers=2000)
        self.assertEqual(est["severity"], "advisory")
        self.assertEqual(est["suggested_action"], "switch_to_eco")

        bench = run_quick_hardware_benchmark()
        self.assertGreater(bench["estimated_sheets_per_min"], 0.0)
        self.assertGreaterEqual(bench["efa_fft_ms"], 0.0)

    def test_fastapi_compute_endpoints_and_job_pause_resume(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            old_cfg = os.environ.get("PLANTMATICS_COMPUTE_SETTINGS_PATH")
            os.environ["PLANTMATICS_COMPUTE_SETTINGS_PATH"] = str(Path(td) / "compute_settings.json")
            gate = threading.Event()

            def _slow_exec(params: dict, emit_fn) -> dict:
                gate.wait(timeout=2.0)
                return {"ok": True}

            try:
                app = create_plantmatics_app(
                    workspace_root=Path(td),
                    db_path=Path(td) / "test.sqlite",
                    job_executor=_slow_exec,
                )
                client = TestClient(app)

                r_hw = client.get("/api/v2/compute/hardware")
                self.assertEqual(r_hw.status_code, 200)
                d_hw = r_hw.json()
                self.assertIn("hardware", d_hw)
                self.assertIn("resolved_plan", d_hw)

                r_put = client.put(
                    "/api/v2/compute/settings",
                    json={"preset": "custom", "cpu_workers": 2, "onnx_provider": "cpu", "gpu_batch_size": 4, "warm_r_workers": 0},
                )
                self.assertEqual(r_put.status_code, 200)
                self.assertEqual(r_put.json()["resolved_plan"]["cpu_workers"], 2)
                self.assertEqual(r_put.json()["resolved_plan"]["onnx_provider"], "CPUExecutionProvider")
                self.assertFalse(r_put.json()["resolved_plan"]["warm_r_enabled"])

                r_est = client.post("/api/v2/compute/estimate", json={"n_vouchers": 150})
                self.assertEqual(r_est.status_code, 200)
                self.assertEqual(r_est.json()["cpu_workers"], 2)

                r_bench = client.post("/api/v2/compute/benchmark")
                self.assertEqual(r_bench.status_code, 200)
                self.assertGreater(r_bench.json()["estimated_sheets_per_min"], 0)

                r_tel = client.get("/api/v2/compute/telemetry")
                self.assertEqual(r_tel.status_code, 200)
                self.assertGreater(r_tel.json()["ram_total_gib"], 0)

                # Test cooperative pause -> resume job endpoints
                r_job = client.post("/api/v2/jobs", json={"modalities": ["morphometrics"], "dry_run": True})
                self.assertEqual(r_job.status_code, 200)
                jid = r_job.json()["job_id"]
                time.sleep(0.05)
                r_pause = client.post(f"/api/v2/jobs/{jid}/pause")
                self.assertEqual(r_pause.status_code, 200)
                self.assertEqual(r_pause.json()["status"], "paused")
                r_res = client.post(f"/api/v2/jobs/{jid}/resume")
                self.assertEqual(r_res.status_code, 200)
                self.assertEqual(r_res.json()["status"], "running")
                gate.set()
            finally:
                gate.set()
                if old_cfg is None:
                    os.environ.pop("PLANTMATICS_COMPUTE_SETTINGS_PATH", None)
                else:
                    os.environ["PLANTMATICS_COMPUTE_SETTINGS_PATH"] = old_cfg


if __name__ == "__main__":
    unittest.main()
