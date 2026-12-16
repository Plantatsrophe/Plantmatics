"""Unit tests for Phase 1A Auto GPU-First vision acceleration, probes, and Windows DirectML packaging."""

from __future__ import annotations

import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from plantmatics.core.config.compute_profiles import (
    ComputeUserSettings,
    load_compute_settings,
    resolve_compute_plan,
)
from plantmatics.core.runtime.gpu_runtime_manager import (
    detect_gpu_acceleration_profile,
    disable_gpu_acceleration,
    enable_gpu_acceleration,
    get_gpu_runtime_status,
)
from plantmatics.core.runtime.hardware_profiler import HardwareSnapshot, classify_hardware_tier
from plantmatics.gui_backend.install_manager import get_install_status

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _hw_stub(providers: tuple[str, ...], primary: str, vram_gib: float = 0.0) -> HardwareSnapshot:
    tier, label = classify_hardware_tier(total_ram_gib=32.0, physical_cores=8, effective_cpu_quota=16, gpu_vram_gib=vram_gib)
    return HardwareSnapshot(
        os_name="Linux", arch="x86_64", cpu_model="Test CPU", physical_cores=8, logical_cores=16,
        effective_cpu_quota=16, is_cgroup_constrained=False, total_ram_gib=32.0, available_ram_gib=20.0,
        cgroup_ram_limit_gib=None, available_onnx_providers=providers, primary_provider=primary,
        gpu_name="Test GPU" if vram_gib else "CPU Only", gpu_vendor="NVIDIA" if vram_gib else "CPU",
        gpu_vram_gib=vram_gib, is_unified_memory=False, storage_path="/tmp", storage_free_gib=120.0,
        storage_total_gib=512.0, low_storage_warning=False, on_battery=False, power_source_label="Plugged In",
        hardware_tier=tier, hardware_tier_label=label, hardware_summary_label="Test Summary",
    )


class TestAutoGpuProvisioning(unittest.TestCase):
    """Verify Auto GPU-first default, DML alias migration, ROCm/DirectML probes, and pixi packaging."""

    def test_dml_alias_migration_and_auto_env_forwarding(self) -> None:
        self.assertEqual(ComputeUserSettings.from_dict({"onnx_provider": "dml"}).onnx_provider, "directml")
        self.assertEqual(ComputeUserSettings.from_dict({"onnx_provider": "mps"}).onnx_provider, "coreml")

        hw_cpu = _hw_stub(("CPUExecutionProvider",), "CPUExecutionProvider", 0.0)
        plan_auto = resolve_compute_plan(hw_cpu, ComputeUserSettings(onnx_provider="auto"))
        self.assertEqual(plan_auto.to_runtime_env()["PLANTMATICS_ONNX_PROVIDER"], "auto")

        plan_cpu = resolve_compute_plan(hw_cpu, ComputeUserSettings(onnx_provider="cpu"))
        self.assertEqual(plan_cpu.to_runtime_env()["PLANTMATICS_ONNX_PROVIDER"], "CPUExecutionProvider")

    def test_rocm_and_windows_bundled_directml_detection(self) -> None:
        p_rocm = detect_gpu_acceleration_profile(
            os_name="Linux",
            arch="x86_64",
            providers=["CPUExecutionProvider"],
            probe_nvidia=False,
            rocm_info={"vendor": "AMD", "name": "Radeon RX 7900 XTX", "vram_gb": 24.0, "backend": "rocm"},
        )
        self.assertEqual(p_rocm["recommended_backend"], "rocm")
        self.assertEqual(p_rocm["recommended_package"], "onnxruntime-rocm")
        self.assertTrue(p_rocm["can_enable"] and p_rocm["needs_provisioning"])

        p_win_nv = detect_gpu_acceleration_profile(
            os_name="Windows",
            arch="AMD64",
            providers=["DmlExecutionProvider", "CPUExecutionProvider"],
            nvidia_info={"vendor": "NVIDIA", "name": "RTX 4070", "vram_gb": 12.0, "backend": "cuda"},
        )
        self.assertTrue(p_win_nv["gpu_provider_active"])
        self.assertFalse(p_win_nv["optimal_provider_active"])
        self.assertTrue(p_win_nv["needs_provisioning"])
        self.assertEqual(p_win_nv["recommended_backend"], "cuda")

        p_win_dml = detect_gpu_acceleration_profile(
            os_name="Windows",
            arch="AMD64",
            providers=["DmlExecutionProvider", "CPUExecutionProvider"],
            probe_nvidia=False,
        )
        self.assertTrue(p_win_dml["gpu_provider_active"] and p_win_dml["built_in_automatic"])
        self.assertFalse(p_win_dml["needs_provisioning"])

    def test_enable_auto_preserves_auto_and_install_status_exposes_gpu_runtime(self) -> None:
        mock_prof = detect_gpu_acceleration_profile(
            os_name="Linux",
            arch="x86_64",
            providers=["CPUExecutionProvider"],
            nvidia_info={"vendor": "NVIDIA", "name": "RTX 4080", "vram_gb": 16.0, "backend": "cuda"},
        )
        with tempfile.TemporaryDirectory() as td:
            old_cfg = os.environ.get("PLANTMATICS_COMPUTE_SETTINGS_PATH")
            os.environ["PLANTMATICS_COMPUTE_SETTINGS_PATH"] = str(Path(td) / "compute_settings.json")
            try:
                disable_gpu_acceleration()
                self.assertEqual(load_compute_settings().onnx_provider, "cpu")
                with patch("plantmatics.core.runtime.gpu_runtime_manager.detect_gpu_acceleration_profile", return_value=mock_prof):
                    st = enable_gpu_acceleration(backend="auto", dry_run=True)
                    self.assertEqual(st["configured_provider"], "auto")
                    self.assertEqual(load_compute_settings().onnx_provider, "auto")
                    self.assertIn("accelerator_badge", get_gpu_runtime_status())
                    ist = get_install_status()
                    self.assertIn("gpu_runtime", ist)
                    self.assertIn("RTX 4080", ist["hardware_label"])
            finally:
                if old_cfg is None:
                    os.environ.pop("PLANTMATICS_COMPUTE_SETTINGS_PATH", None)
                else:
                    os.environ["PLANTMATICS_COMPUTE_SETTINGS_PATH"] = old_cfg

    def test_pixi_default_bundles_directml_on_windows(self) -> None:
        pixi_txt = (PROJECT_ROOT / "pixi.toml").read_text(encoding="utf-8")
        self.assertIn("[feature.default-onnx.target.win-64.pypi-dependencies]", pixi_txt)
        self.assertIn("onnxruntime-directml", pixi_txt)


if __name__ == "__main__":
    unittest.main()
