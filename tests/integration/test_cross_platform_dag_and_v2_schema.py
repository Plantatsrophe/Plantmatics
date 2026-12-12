#!/usr/bin/env python3
"""
Phase 1 Plantmatics 2.0 cross-platform runtime, dynamic-denominator DAG, ONNX provider,
Warm-R authenticated loopback TCP, PSOCK R 1-vs-N parity, and Schema 20270101 tests.
"""

from __future__ import annotations

import contextlib
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import main as main_cli
from plantmatics.core.db.store.db import (
    PLANTMATICS_SCHEMA_USER_VERSION,
    PLANTMATICS_V1_SCHEMA_USER_VERSION,
    _infer_species_standardized_fallback,
    append_curatorial_action,
    fetch_curatorial_actions,
    load_taxon_synonyms,
    purge_runs_only,
    upsert_micro_organ_images,
)
from plantmatics.core.runtime.r_stage_daemon import WarmRStageDaemon, send_daemon_rpc
from plantmatics.core.runtime.r_stage_os_transport import (
    parse_warm_r_endpoint,
    pid_is_alive,
    read_process_rss_bytes,
)
from plantmatics.pipeline.dag.engine_dag_plan import (
    build_dynamic_dag_plan,
    link_or_copy_path_safe,
    partition_branch_workers,
    resolve_cross_os_python_executables,
)
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
from plantmatics.vision.lm3.onnx_provider_utils import (
    build_onnx_session_options,
    resolve_onnx_providers,
)


class TestCrossPlatformDAGAndV2Schema(unittest.TestCase):
    """Verify Plantmatics 2.0 Phase 1 cross-OS decoupling and Schema 20270101 contracts."""

    def test_warm_r_authenticated_tcp_transport_and_os_probes(self) -> None:
        self.assertTrue(pid_is_alive(os.getpid()))
        self.assertFalse(pid_is_alive(-1))
        self.assertGreater(read_process_rss_bytes(os.getpid()), 0)

        with WarmRStageDaemon(workspace_root=PROJECT_ROOT, max_slots=1, transport="tcp") as daemon:
            ep = daemon.socket_path
            kind, (host, port), tok = parse_warm_r_endpoint(ep)
            self.assertEqual(kind, "tcp")
            self.assertEqual(host, "127.0.0.1")
            self.assertGreater(port, 0)
            self.assertTrue(bool(tok and len(tok) >= 16))

            ok_resp = send_daemon_rpc(ep, {"action": "ping"}, timeout=5.0)
            self.assertEqual(ok_resp.get("rc"), 0)
            self.assertEqual(ok_resp.get("status"), "ok")

            bad_ep = f"tcp://{host}:{port}?token=forged_invalid_token"
            bad_resp = send_daemon_rpc(bad_ep, {"action": "ping"}, timeout=5.0)
            self.assertEqual(bad_resp.get("rc"), 1)
            self.assertIn("Unauthorized", str(bad_resp.get("stderr", "")))

    @unittest.skipUnless(rscript_available(), "Fast audit active or Rscript unavailable")
    def test_r_psock_parallel_backend_1_vs_n_determinism(self) -> None:
        r_script = f"""
        source({json.dumps(str(PROJECT_ROOT / "plantmatics/core/r_bridge/db_r_env_parallel.R"))})
        helper_scale_fn <- function(v) {{
          (v * 2.5) + 1.25
        }}
        worker_body <- function(idx) {{
          set.seed(1000L + as.integer(idx))
          draws <- stats::rnorm(8L)
          round(sum(helper_scale_fn(draws)) + as.numeric(idx), 8)
        }}
        Sys.setenv(PLANTMATICS_R_PARALLEL_BACKEND = "serial", PLANTMATICS_MAX_WORKERS = "1")
        w1 <- resolve_plantmatics_workers(max_workers = 4L)
        r1 <- unlist(plantmatics_par_lapply(1:10, worker_body, mc.cores = 1L))

        Sys.setenv(PLANTMATICS_R_PARALLEL_BACKEND = "psock", PLANTMATICS_MAX_WORKERS = "2")
        w2 <- resolve_plantmatics_workers(max_workers = 4L, n_tasks = 10L)
        r2 <- unlist(plantmatics_par_lapply(1:10, worker_body, mc.cores = 2L))
        close_plantmatics_psock_pool()
        Sys.unsetenv("PLANTMATICS_R_PARALLEL_BACKEND")

        stopifnot(identical(w1, 1L), identical(w2, 2L))
        stopifnot(length(r1) == 10L, length(r2) == 10L)
        stopifnot(max(abs(r1 - r2)) < 1e-12)
        cat("PSOCK_1_VS_N_OK\\n")
        """
        proc = run_warm_r_cmd(["Rscript", "-e", r_script], stage_key="step03", skip_figures=True)
        self.assertEqual(proc.returncode, 0, msg=f"PSOCK parity R error:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("PSOCK_1_VS_N_OK", proc.stdout)

    def test_cross_os_onnx_provider_priority_and_session_options(self) -> None:
        self.assertEqual(
            resolve_onnx_providers(["CPUExecutionProvider", "DmlExecutionProvider"]),
            ["DmlExecutionProvider", "CPUExecutionProvider"],
        )
        self.assertEqual(
            resolve_onnx_providers(["CPUExecutionProvider", "CoreMLExecutionProvider"]),
            ["CoreMLExecutionProvider", "CPUExecutionProvider"],
        )
        self.assertEqual(
            resolve_onnx_providers(["CPUExecutionProvider", "DmlExecutionProvider", "CUDAExecutionProvider"]),
            ["CUDAExecutionProvider", "CPUExecutionProvider"],
        )
        self.assertEqual(
            resolve_onnx_providers(["CUDAExecutionProvider", "CPUExecutionProvider"], force_cpu=True),
            ["CPUExecutionProvider"],
        )
        self.assertEqual(
            resolve_onnx_providers(
                ["CUDAExecutionProvider", "DmlExecutionProvider", "CPUExecutionProvider"],
                preferred_provider="directml",
            ),
            ["DmlExecutionProvider", "CPUExecutionProvider"],
        )

        class _DummyOpts:
            intra_op_num_threads = 0
            inter_op_num_threads = 0

        class _DummyOrt:
            SessionOptions = _DummyOpts

        with mock.patch.dict(os.environ, {"PLANTMATICS_IN_FORK_WORKER": "1"}):
            opts_fork = build_onnx_session_options(_DummyOrt, default_intra_threads=6)
            self.assertEqual((opts_fork.intra_op_num_threads, opts_fork.inter_op_num_threads), (1, 1))
        with mock.patch.dict(os.environ, {"PLANTMATICS_IN_FORK_WORKER": "0"}):
            opts_main = build_onnx_session_options(_DummyOrt, default_intra_threads=6)
            self.assertEqual((opts_main.intra_op_num_threads, opts_main.inter_op_num_threads), (6, 1))

    def test_schema_20270101_micro_images_curatorial_ledger_and_canonical_taxon(self) -> None:
        self.assertEqual(PLANTMATICS_V1_SCHEMA_USER_VERSION, 20261127)
        self.assertEqual(PLANTMATICS_SCHEMA_USER_VERSION, 20270101)

        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            db_p = ws / "data" / "plantmatics.sqlite"
            conn = open_cloned_test_db(db_p)
            try:
                with conn:
                    conn.execute(
                        "INSERT INTO taxon_synonyms (raw_name_lower, canonical_packera) VALUES (?, ?);",
                        ("quercus prinus", "Quercus montana"),
                    )
                vw_row = conn.execute(
                    "SELECT canonical_taxon, canonical_packera FROM v_taxon_synonyms WHERE raw_name_lower = ?;",
                    ("quercus prinus",),
                ).fetchone()
                self.assertEqual(tuple(vw_row), ("Quercus montana", "Quercus montana"))
                syn_map = load_taxon_synonyms(conn)
                self.assertEqual(syn_map["quercus prinus"], "Quercus montana")
                self.assertEqual(
                    _infer_species_standardized_fallback("Quercus alba L.", None, syn_map, target_genus="Quercus"),
                    "Quercus alba",
                )

                n_up = upsert_micro_organ_images(conn, [{
                    "catalogNumber": "NCU_CAREX_01",
                    "plant_individual_id": 1,
                    "micro_image_id": "perigynium_dorsal_01",
                    "organ_class": "perigynium",
                    "bauplan_id": "graminoid_culm",
                    "image_path": "data/micro_organs/NCU_CAREX_01_p1.webp",
                    "magnification_x": 25.0,
                    "pixels_per_mm": 180.0,
                    "scale_source": "digital_caliper_2pt",
                    "qc_status": "PASS",
                    "extracted_traits_json": {"beak_length_mm": 1.42, "achene_width_mm": 1.85},
                }])
                self.assertEqual(n_up, 1)

                act_id = append_curatorial_action(
                    conn,
                    catalog_number="NCU_CAREX_01",
                    plant_individual_id=1,
                    action_type="DETERMINATION_OVERRIDE",
                    previous_value={"taxon": "Carex stricta"},
                    new_value={"taxon": "Carex emoryi"},
                    curator_name="J. Brandon Fuller",
                    curator_orcid="0000-0002-0000-0000",
                    rationale="Perigynium nerves and lower sheath ligule match C. emoryi.",
                    run_id="run_test_v2",
                    client_mode="desktop_gui",
                )
                self.assertGreaterEqual(act_id, 1)
            finally:
                conn.close()

            purge_runs_only(workspace_root=ws, db_path=db_p, refresh_env_buffers=False, vacuum=False)
            conn2 = open_cloned_test_db(ws / "unused.sqlite")
            conn2.close()
            import sqlite3
            c_chk = sqlite3.connect(db_p)
            try:
                m_cnt = int(c_chk.execute("SELECT COUNT(*) FROM micro_organ_images;").fetchone()[0])
                actions = fetch_curatorial_actions(c_chk, catalog_number="NCU_CAREX_01")
                self.assertEqual(m_cnt, 1)
                self.assertEqual(len(actions), 1)
                self.assertEqual(actions[0]["action_type"], "DETERMINATION_OVERRIDE")
                self.assertEqual(actions[0]["client_mode"], "desktop_gui")
            finally:
                c_chk.close()

    def test_dynamic_denominator_dag_planner_guardrails_and_cli_dry_run(self) -> None:
        p_single = build_dynamic_dag_plan(
            modalities=["morphometrics", "synthesis"],
            start_step=3,
            reuse_canonical_step02=True,
        )
        self.assertEqual(p_single.active_steps, (3, 4, 7))
        self.assertFalse(p_single.formal_species_split_eligible)
        self.assertEqual(p_single.guardrail_policy, "single_modality_triage_and_keys_only_no_species_split")

        p_multi = build_dynamic_dag_plan(
            modalities=["morphometrics", "ecology", "genomics", "synthesis"],
            start_step=3,
            reuse_canonical_step02=True,
            custom_overrides={"conformal_alpha_species": 0.15},
        )
        self.assertEqual(p_multi.active_steps, (3, 4, 5, 6, 7))
        self.assertTrue(p_multi.formal_species_split_eligible)
        self.assertTrue(p_multi.exploratory_custom_threshold)
        self.assertEqual(p_multi.guardrail_policy, "exploratory_custom_threshold_stamped")

        alloc = partition_branch_workers(16, p_multi.parallel_branches)
        self.assertEqual(alloc[(3, 4)], 8)
        self.assertEqual(alloc[(5,)], 8)
        self.assertEqual(alloc[(6,)], 4)

        with self.assertRaises(ValueError):
            build_dynamic_dag_plan(custom_overrides={"disable_oof_cv": True})

        with tempfile.TemporaryDirectory() as td:
            t_root = Path(td)
            src_f = t_root / "src" / "sample.txt"
            src_f.parent.mkdir(parents=True)
            src_f.write_text("voucher_payload", encoding="utf-8")
            dst_f = t_root / "dst" / "sample.txt"
            mode = link_or_copy_path_safe(src_f, dst_f)
            self.assertIn(mode, {"symlink", "hardlink", "copy"})
            self.assertEqual(dst_f.read_text(encoding="utf-8"), "voucher_payload")
            py_m, py_l = resolve_cross_os_python_executables(PROJECT_ROOT)
            self.assertTrue(Path(py_m).exists())
            self.assertTrue(Path(py_l).exists())

        buf = io.StringIO()
        with mock.patch.object(
            sys, "argv",
            ["main.py", "--run-id", "v2_dag_dry", "--threads", "12", "run-dag", "--modalities", "ecology", "synthesis", "--start-step", "5", "--dry-run"],
        ), contextlib.redirect_stdout(buf):
            main_cli.main()
        parsed = json.loads(buf.getvalue())
        self.assertEqual(parsed["run_id"], "v2_dag_dry")
        self.assertEqual(parsed["active_steps"], [5, 7])
        self.assertFalse(parsed["formal_species_split_eligible"])
        self.assertEqual(parsed["threads"], 12)


if __name__ == "__main__":
    unittest.main()
