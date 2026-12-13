"""Regression tests for Plantmatics 2.0 Waves 1-5 performance and handoff optimizations."""

from __future__ import annotations

import io
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import unittest

import numpy as np
import pandas as pd
from fastapi.testclient import TestClient
from PIL import Image

from plantmatics.core.config.compute_profiles import ComputeUserSettings, resolve_compute_plan
from plantmatics.core.db.store.db_columnar_cache import has_duckdb_installed, query_analytical_rows
from plantmatics.core.db.store.db_conn_pragmas import _resolve_sqlite_cache_and_mmap_pragmas
from plantmatics.core.runtime.hardware_profiler import HardwareSnapshot, classify_hardware_tier
from plantmatics.core.runtime.warm_r_app_pool import (
    AppWarmRManager,
    format_pipe_rpc_request,
    read_pipe_rpc_response,
)
from plantmatics.genomics.ingest.step06_vcf_dosage_utils import (
    load_genomic_vcf_cache_bundle,
    save_genomic_vcf_cache_bundle,
)
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.media_thumb_cache import (
    clear_thumb_cache,
    compute_file_etag,
    enforce_thumb_cache_lru_cap,
    get_or_build_thumbnail,
    get_thumb_cache_stats,
)
from plantmatics.pipeline.dag.stage_memoization import (
    compute_stage_fingerprint,
    record_stage_fingerprint,
    try_reuse_stage_outputs,
)
from plantmatics.vision.lm3.onnx_provider_utils import resolve_onnx_fp16_enabled
from plantmatics.vision.lm3.step02_microbatch_pipeline import partition_microbatches
from plantmatics.vision.sidecars.step02_roots_habit_sidecar import _run_dihedral_tta_ort
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _snap(total_ram_gib: float = 32.0) -> HardwareSnapshot:
    tier, lbl = classify_hardware_tier(total_ram_gib=total_ram_gib, physical_cores=8, effective_cpu_quota=16, gpu_vram_gib=8.0)
    return HardwareSnapshot(
        os_name="Linux", arch="x86_64", cpu_model="Test", physical_cores=8, logical_cores=16,
        effective_cpu_quota=16, is_cgroup_constrained=False, total_ram_gib=total_ram_gib,
        available_ram_gib=total_ram_gib * 0.7, cgroup_ram_limit_gib=None,
        available_onnx_providers=("CUDAExecutionProvider", "CPUExecutionProvider"),
        primary_provider="CUDAExecutionProvider", gpu_name="GPU", gpu_vendor="NVIDIA",
        gpu_vram_gib=8.0, is_unified_memory=False, storage_path="/tmp", storage_free_gib=100.0,
        storage_total_gib=500.0, low_storage_warning=False, on_battery=False,
        power_source_label="Plugged In", hardware_tier=tier, hardware_tier_label=lbl,
        hardware_summary_label="Test",
    )


class TestPerformanceOptimizations(unittest.TestCase):
    """Verify Warm-R pipe RPC, stage memoization, batched TTA, SQLite/DuckDB pragmas, and WebP thumbs."""

    def test_pipe_rpc_framing_and_app_warm_r_ram_gate(self) -> None:
        raw = format_pipe_rpc_request(
            mode="cli",
            entry_fn="",
            cwd="/tmp",
            script_path="step03.R",
            done_token="__PLANTMATICS_JOB_DONE__",
            cli_args=["--demo"],
            managed_keys=["A"],
            env_map={"A": "1"},
        )
        self.assertTrue(raw.startswith("__PIPE_RPC__\n"))
        self.assertIn("step03.R", raw)
        self.assertIn("A=1", raw)

        fake_stdout = io.StringIO(
            "<<<PLANTMATICS_RPC_OUT_j1>>>\n"
            "log line 1\n"
            "<<<PLANTMATICS_RPC_ERR_j1>>>\n"
            "warn line\n"
            "<<<PLANTMATICS_RPC_META_j1>>>:0:182\n"
            "__PLANTMATICS_JOB_DONE__\n"
        )
        rc, out_txt, err_txt, ok = read_pipe_rpc_response(fake_stdout, jid="j1", done_token="__PLANTMATICS_JOB_DONE__")
        self.assertTrue(ok)
        self.assertEqual(rc, 0)
        self.assertIn("log line 1", out_txt)
        self.assertIn("warn line", err_txt)

        # Pre-warm must skip safely on < 16 GB RAM machines
        with tempfile.TemporaryDirectory() as td:
            mgr = AppWarmRManager(Path(td), min_prewarm_ram_gib=16.0)
            out = mgr.speculative_prewarm(stage_key="step03", hw_override=_snap(8.0))
            self.assertEqual(out["status"], "skipped")
            self.assertEqual(out["reason"], "below_16gb_ram_threshold")
            mgr.close()

    def test_stage_memoization_hit_and_parameter_invalidation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            db_p = open_cloned_test_db(Path(td) / "study.sqlite")
            db_p.close()
            db_path = Path(td) / "study.sqlite"
            run_a = Path(td) / "run_a"
            run_b = Path(td) / "run_b"
            (run_a / "data" / "tables").mkdir(parents=True, exist_ok=True)
            (run_a / "data" / "tables" / "leaf_efa_harmonics.csv").write_text("id,h1\nV1,0.5\n", encoding="utf-8")
            (run_a / "data" / "tables" / "leaf_efa_harmonics_individual.csv").write_text("id,h1\nV1,0.5\n", encoding="utf-8")

            fp1 = compute_stage_fingerprint(3, cohort_hash="abc123", upstream_fps={}, params={"stat_mode": "publication_exact"})
            fp2 = compute_stage_fingerprint(3, cohort_hash="abc123", upstream_fps={}, params={"stat_mode": "exploratory_fast"})
            self.assertNotEqual(fp1, fp2)

            record_stage_fingerprint(db_path, stage_num=3, fingerprint=fp1, run_id="run_a", run_dir=run_a, elapsed_sec=12.4)
            hit = try_reuse_stage_outputs(db_path, stage_num=3, fingerprint=fp1, target_run_dir=run_b)
            self.assertIsNotNone(hit)
            assert hit is not None
            self.assertEqual(hit["reused_from_run_id"], "run_a")
            self.assertEqual(hit["files_reused"], 2)
            self.assertTrue((run_b / "data" / "tables" / "leaf_efa_harmonics.csv").is_file())
            self.assertIsNone(try_reuse_stage_outputs(db_path, stage_num=3, fingerprint=fp2, target_run_dir=run_b))

    def test_step02_microbatches_fp16_flag_and_single_call_dihedral_tta(self) -> None:
        batches = partition_microbatches(list(range(150)), batch_size=64)
        self.assertEqual([len(b) for b in batches], [64, 64, 22])

        old_fp16 = os.environ.get("PLANTMATICS_ONNX_FP16")
        try:
            os.environ.pop("PLANTMATICS_ONNX_FP16", None)
            self.assertFalse(resolve_onnx_fp16_enabled(["CUDAExecutionProvider", "CPUExecutionProvider"]))
            os.environ["PLANTMATICS_ONNX_FP16"] = "1"
            self.assertTrue(resolve_onnx_fp16_enabled(["CUDAExecutionProvider", "CPUExecutionProvider"]))
            self.assertFalse(resolve_onnx_fp16_enabled(["CPUExecutionProvider"]))
        finally:
            if old_fp16 is None:
                os.environ.pop("PLANTMATICS_ONNX_FP16", None)
            else:
                os.environ["PLANTMATICS_ONNX_FP16"] = old_fp16

        # Verify 4x dihedral TTA packs all 4 views into ONE single batched sess.run() invocation
        class _DummySess:
            def __init__(self) -> None:
                self.batch_shapes: list[tuple[int, ...]] = []

            def run(self, _out, feed):
                arr = feed["wide"]
                self.batch_shapes.append(tuple(arr.shape))
                return [np.ones((arr.shape[0], 5), dtype=np.float32)]

        sess = _DummySess()
        xa = np.zeros((2, 3, 16, 16), dtype=np.float32)
        xb = np.zeros((2, 3, 16, 16), dtype=np.float32)
        out = _run_dihedral_tta_ort(sess, xa, xb)
        self.assertEqual(sess.batch_shapes, [(8, 3, 16, 16)])
        self.assertEqual(out.shape, (2, 5))

    def test_vcf_npz_bundle_sqlite_pragmas_and_columnar_read(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            cache_p = Path(td) / "vcf_cache.pkl"
            dos_df = pd.DataFrame(
                {"genetic_sample_id": ["S1", "S2"], "L1": [0.0, 1.0], "L2": [1.0, np.nan], "L3": [2.0, 0.0]}
            )
            save_genomic_vcf_cache_bundle(
                cache_p,
                records=[{"genetic_sample_id": "S1"}],
                dos_df=dos_df,
                hd_df=None,
                weights_df=None,
                n_loci_raw=3,
                n_loci_retained=3,
            )
            self.assertTrue(cache_p.with_suffix(".npz").is_file())
            loaded = load_genomic_vcf_cache_bundle(cache_p)
            self.assertIsNotNone(loaded)
            assert loaded is not None
            self.assertEqual(loaded["dos_df"]["genetic_sample_id"].tolist(), ["S1", "S2"])
            self.assertEqual(loaded["dos_df"].shape, (2, 4))
            self.assertEqual(loaded["n_loci_retained"], 3)

            old_mem = os.environ.get("PLANTMATICS_MAX_MEMORY_GB")
            try:
                os.environ["PLANTMATICS_MAX_MEMORY_GB"] = "8"
                c_low, m_low = _resolve_sqlite_cache_and_mmap_pragmas()
                os.environ["PLANTMATICS_MAX_MEMORY_GB"] = "128"
                c_hi, m_hi = _resolve_sqlite_cache_and_mmap_pragmas()
            finally:
                if old_mem is None:
                    os.environ.pop("PLANTMATICS_MAX_MEMORY_GB", None)
                else:
                    os.environ["PLANTMATICS_MAX_MEMORY_GB"] = old_mem
            self.assertLess(abs(c_low), abs(c_hi))
            self.assertLess(m_low, m_hi)

            db_p = Path(td) / "mini.sqlite"
            conn = sqlite3.connect(str(db_p))
            conn.execute("CREATE TABLE t (id TEXT, val REAL);")
            conn.execute("INSERT INTO t VALUES ('A', 1.5), ('B', 2.5);")
            conn.commit()
            conn.close()
            rows = query_analytical_rows(db_p, "SELECT id, val FROM t ORDER BY id;")
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["id"], "A")
            self.assertIsInstance(has_duckdb_installed(), bool)

    def test_webp_thumb_cache_lru_etag_and_compute_perf_endpoints(self) -> None:
        plan = resolve_compute_plan(
            _snap(32.0),
            ComputeUserSettings(stat_mode="exploratory_fast", fp16_fast_gpu=True, thumb_cache_max_mb=250, lazy_csv_exports=True),
        )
        self.assertEqual(plan.stat_mode, "exploratory_fast")
        self.assertTrue(plan.fp16_fast_gpu)
        self.assertEqual(plan.thumb_cache_max_mb, 250)
        self.assertEqual(plan.to_runtime_env()["PLANTMATICS_STAT_MODE"], "exploratory_fast")
        self.assertEqual(plan.to_runtime_env()["PLANTMATICS_ONNX_FP16"], "1")

        with tempfile.TemporaryDirectory() as td:
            study_dir = Path(td) / "study_alpha"
            img_dir = study_dir / "data" / "images"
            img_dir.mkdir(parents=True, exist_ok=True)
            src_jpg = img_dir / "V1.jpg"
            Image.fromarray(np.full((640, 480, 3), 120, dtype=np.uint8)).save(src_jpg, format="JPEG", quality=92)

            thumb_p, mime = get_or_build_thumbnail(study_dir, src_jpg, width=200, fmt="webp", max_cache_mb=50)
            self.assertEqual(mime, "image/webp")
            self.assertTrue(thumb_p.is_file())
            self.assertTrue(compute_file_etag(thumb_p).startswith('"'))
            stats = get_thumb_cache_stats(study_dir, max_mb=50)
            self.assertEqual(stats["files"], 1)
            enforce_thumb_cache_lru_cap(thumb_p.parent, max_mb=50)
            cleared = clear_thumb_cache(study_dir)
            self.assertEqual(cleared["removed_files"], 1)

            old_cfg = os.environ.get("PLANTMATICS_COMPUTE_SETTINGS_PATH")
            old_no_wr = os.environ.get("PLANTMATICS_NO_WARM_R")
            os.environ["PLANTMATICS_COMPUTE_SETTINGS_PATH"] = str(Path(td) / "compute.json")
            os.environ["PLANTMATICS_NO_WARM_R"] = "1"
            try:
                app = create_plantmatics_app(workspace_root=Path(td), db_path=Path(td) / "test.sqlite")
                with TestClient(app) as client:
                    r_wf = client.get("/api/v2/compute/waterfall")
                    self.assertEqual(r_wf.status_code, 200)
                    self.assertIn("stages", r_wf.json())
                    r_tc = client.get("/api/v2/compute/thumb-cache")
                    self.assertEqual(r_tc.status_code, 200)
                    self.assertIn("size_mb", r_tc.json())
                    r_clr = client.delete("/api/v2/compute/thumb-cache")
                    self.assertEqual(r_clr.status_code, 200)
                    self.assertIn("removed_files", r_clr.json())
                    r_pw = client.post("/api/v2/compute/prewarm", json={"stage_key": "step03"})
                    self.assertEqual(r_pw.status_code, 200)
                    self.assertIn(r_pw.json().get("status"), {"warming", "skipped", "already_warm_or_warming"})
            finally:
                if old_cfg is None:
                    os.environ.pop("PLANTMATICS_COMPUTE_SETTINGS_PATH", None)
                else:
                    os.environ["PLANTMATICS_COMPUTE_SETTINGS_PATH"] = old_cfg
                if old_no_wr is None:
                    os.environ.pop("PLANTMATICS_NO_WARM_R", None)
                else:
                    os.environ["PLANTMATICS_NO_WARM_R"] = old_no_wr


if __name__ == "__main__":
    unittest.main()
