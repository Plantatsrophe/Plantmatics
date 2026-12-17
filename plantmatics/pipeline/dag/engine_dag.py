#!/usr/bin/env python3
"""Cross-platform pure-Python dynamic-denominator DAG orchestrator (`Plantmatics`).

Executes any requested combination of Steps 01 to 07 natively across Linux, macOS,
and Windows without POSIX Bash dependencies, manages an ephemeral cross-OS Warm-R
worker pool (`AF_UNIX` on POSIX or authenticated loopback TCP on Windows), enforces
Modular Analysis Composer dynamic-denominator guardrails, and writes `step_timings`
telemetry into `run_metadata.json` and SQLite `pipeline_runs`.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.compute_profiles import (
    load_compute_settings,
    resolve_compute_plan,
)
from plantmatics.core.config.config import (
    generate_default_run_id,
    resolve_canonical_run_id,
    write_run_metadata,
)
from plantmatics.core.runtime.hardware_profiler import apply_process_priority, detect_hardware_snapshot
from plantmatics.core.db.store.db import (
    ensure_pipeline_run,
    get_db_connection,
    purge_pipeline_caches,
    purge_runs_only,
    purge_segments_and_runs,
)
from plantmatics.core.runtime.r_stage_daemon import MANAGED_ENV_KEYS, WarmRStageDaemon, send_daemon_rpc
from plantmatics.core.runtime.r_stage_os_transport import is_warm_r_endpoint_active, resolve_rscript_binary
from plantmatics.pipeline.dag.engine_dag_plan import (
    CANONICAL_MODALITIES,
    DynamicDAGPlan,
    build_dynamic_dag_plan,
    partition_branch_workers,
    resolve_cross_os_python_executables,
)
from plantmatics.pipeline.dag.engine_dag_stages import (
    dir_has_files,
    execute_dag_step,
    prepare_run_workspace_and_preflight,
)
from plantmatics.pipeline.dag.progress_estimator import (
    create_dag_progress_tracker,
    record_stage_timing_history,
    run_subprocess_with_progress,
)
from plantmatics.pipeline.dag.step01_07_adaptive_bridge import resolve_auto_geographic_scope


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _git_head_sha(workspace_root: Path) -> str:
    git_bin = shutil.which("git")
    if not git_bin:
        return "unknown"
    proc = subprocess.run([git_bin, "rev-parse", "HEAD"], cwd=str(workspace_root), capture_output=True, text=True, check=False)
    return proc.stdout.strip() if proc.returncode == 0 and proc.stdout.strip() else "unknown"


class CrossPlatformDAGEngine:
    """OS-agnostic dynamic-denominator pipeline runner backing CLI and FastAPI GUI jobs."""

    def __init__(
        self,
        workspace_root: Path = PROJECT_ROOT,
        *,
        run_id: Optional[str] = None, db_path: Optional[Path] = None, study_dir: Optional[Path] = None,
        modalities: Optional[Sequence[str]] = None,
        start_step: int = 1,
        skip_harvest: bool = False,
        threads: Optional[int] = None,
        gpu_batch_size: Optional[int] = None,
        focal_taxon: str = "",
        taxa: Optional[Sequence[str]] = None,
        exclude_taxa: Optional[Sequence[str]] = None,
        intraspecific_mode: bool = False,
        determiner_tier: str = "",
        gold_only: bool = False,
        gold_anchors: int = 75,
        exclude_misidentified: bool = False,
        triage_source: str = "ALL",
        reassigned_from: str = "",
        spatial_thin_km: float = 0.0,
        geographic_scope: str = "auto",
        include_western: bool = False,
        countries: Optional[Sequence[str]] = None,
        states_provinces: Optional[Sequence[str]] = None, tdwg_regions: Optional[Sequence[str]] = None, bbox: Optional[Sequence[float]] = None,
        demo: bool = False,
        no_warm_r: bool = False,
        defer_figures: bool = False,
        force: bool = False,
        resegment: bool = False,
        limit: Optional[int] = None,
        skip_env_download: bool = False,
        skip_cytology_download: bool = False,
        skip_backbone_download: bool = False,
        skip_nwi_network: bool = False,
        discover_complexes: bool = False,
        lineage_diagnosability_source: str = "",
        bauplan_id: str = "auto",
        evolutionary_mode: str = "auto",
        bench_traits_csv: str = "",
        custom_overrides: Optional[Mapping[str, Any]] = None,
        genomics_plan_path: str = "", genomics_inputs: Optional[Sequence[str]] = None,
        ecology_plan_path: str = "", ecology_inputs: Optional[Sequence[str]] = None,
        morph_plan_path: str = "", morph_inputs: Optional[Sequence[str]] = None,
        harvester_plan_path: str = "", harvester_config: Optional[Mapping[str, Any]] = None,
        cli_args: Optional[Sequence[str]] = None,
        progress_callback: Optional[Any] = None,
        pause_wait_fn: Optional[Any] = None,
        warm_r_sock: str = "",
    ) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.study_dir = Path(study_dir).resolve() if study_dir else self.workspace_root
        self.data_root = self.study_dir / "data"
        raw_rid = str(run_id or os.environ.get("RUN_ID") or generate_default_run_id()).strip()
        self.run_id = resolve_canonical_run_id(explicit_run_id=raw_rid, workspace_root=self.study_dir)
        self.run_dir = self.study_dir / "runs" / self.run_id
        self.demo = bool(demo or os.environ.get("PLANTMATICS_DEMO_MODE") == "1")
        if db_path is not None:
            self.db_path = Path(db_path).resolve()
        elif self.demo:
            self.db_path = self.run_dir / "data" / "demo_ephemeral.sqlite"
        else:
            self.db_path = self.workspace_root / "data" / "plantmatics.sqlite"
        self.start_step = int(start_step)
        self.skip_harvest = bool(skip_harvest or self.start_step >= 2)
        self._hw_snapshot = detect_hardware_snapshot(storage_path=self.workspace_root)
        self.compute_plan = resolve_compute_plan(self._hw_snapshot, load_compute_settings())
        self._progress_tracker: Optional[Any] = None
        self._step_tls = threading.local()
        self.eff_threads = int(threads) if (threads is not None and int(threads) >= 1) else self.compute_plan.cpu_workers
        self.gpu_batch_size = gpu_batch_size if gpu_batch_size is not None else self.compute_plan.gpu_batch_size
        self.pause_wait_fn = pause_wait_fn
        self.focal_taxon = str(focal_taxon or "").strip()
        self.taxa = tuple(str(t).strip() for t in (taxa or ()) if str(t).strip())
        self.exclude_taxa = tuple(str(t).strip() for t in (exclude_taxa or ()) if str(t).strip())
        self.intraspecific_mode = bool(intraspecific_mode)
        self.gold_only = bool(gold_only or determiner_tier.lower() in ("gold", "tier_1_gold"))
        self.determiner_tier = "Tier_1_Gold" if self.gold_only else str(determiner_tier or "").strip()
        self.gold_anchors = int(gold_anchors)
        self.exclude_misidentified = bool(exclude_misidentified)
        self.triage_source = str(triage_source or "ALL").strip()
        self.reassigned_from = str(reassigned_from or "").strip()
        self.spatial_thin_km = float(spatial_thin_km or 0.0)
        self.geographic_scope = str(geographic_scope or "auto").strip()
        self.include_western = bool(include_western)
        self.countries = tuple(str(c).strip().upper() for c in (countries or ()) if str(c).strip())
        self.states_provinces = tuple(str(s).strip() for s in (states_provinces or ()) if str(s).strip())
        self.tdwg_regions = tuple(str(t).strip().upper() for t in (tdwg_regions or ()) if str(t).strip())
        self.bbox = tuple(float(x) for x in bbox) if (bbox and len(bbox) == 4) else None
        self.no_warm_r = bool(no_warm_r or os.environ.get("PLANTMATICS_NO_WARM_R") == "1" or not self.compute_plan.warm_r_enabled)
        self.defer_figures = bool(defer_figures or os.environ.get("PLANTMATICS_DEFER_FIGURES") == "1")
        self.force = bool(force)
        self.resegment = bool(resegment)
        self.limit = limit
        self.skip_env_download, self.skip_cytology_download = bool(skip_env_download), bool(skip_cytology_download)
        self.skip_backbone_download, self.skip_nwi_network = bool(skip_backbone_download), bool(skip_nwi_network)
        self.discover_complexes, self.lineage_diagnosability_source = bool(discover_complexes), str(lineage_diagnosability_source or "").strip()
        self.bauplan_id, self.evolutionary_mode = str(bauplan_id or "auto").strip(), str(evolutionary_mode or "auto").strip()
        self.bench_traits_csv = str(bench_traits_csv or "").strip()
        self.genomics_plan_path, self.genomics_inputs = str(genomics_plan_path or "").strip(), list(genomics_inputs or [])
        self.ecology_plan_path, self.ecology_inputs = str(ecology_plan_path or "").strip(), list(ecology_inputs or [])
        self.morph_plan_path, self.morph_inputs = str(morph_plan_path or "").strip(), list(morph_inputs or [])
        self.harvester_plan_path = str(harvester_plan_path or "").strip()
        self.harvester_config = dict(harvester_config) if isinstance(harvester_config, Mapping) else None
        self.progress_callback = progress_callback
        self.cli_args = list(cli_args or [])
        self._explicit_warm_r_sock = str(warm_r_sock or "").strip()
        self.effective_geographic_scope = resolve_auto_geographic_scope(self)
        self.py_main, self.py_lm3 = resolve_cross_os_python_executables(self.workspace_root)
        self.reuse_canonical = self._detect_canonical_step02_reuse()
        self.plan: DynamicDAGPlan = build_dynamic_dag_plan(
            modalities=modalities, start_step=self.start_step, skip_harvest=self.skip_harvest,
            reuse_canonical_step02=self.reuse_canonical, custom_overrides=custom_overrides,
        )

    def _detect_canonical_step02_reuse(self) -> bool:
        if self.resegment or self.limit is not None:
            return False
        canonical_db = (self.workspace_root / "data" / "plantmatics.sqlite").resolve()
        if self.db_path.resolve() != canonical_db:
            return False
        root_data = self.workspace_root / "data"
        has_v = (root_data / "tables/curated_vouchers.csv").is_file() or (self.run_dir / "data/tables/curated_vouchers.csv").is_file()
        has_s2 = (root_data / "tables/extracted_leaf_manifest.csv").is_file() or dir_has_files(root_data / "contours")
        if not (has_v and has_s2):
            return False
        return bool(self.start_step >= 3 or (not self.force and (self.skip_harvest or self.effective_geographic_scope == "eastern_na")))

    def _build_base_env(self, warm_r_sock: str = "", worker_threads: Optional[int] = None) -> Dict[str, str]:
        env = os.environ.copy()
        for k, v in self.compute_plan.to_runtime_env().items():
            env.setdefault(k, v)
        w_eff = str(max(1, int(worker_threads if worker_threads is not None else self.eff_threads)))
        py_path = env.get("PYTHONPATH", "")
        ws_str = str(self.workspace_root)
        env["PYTHONPATH"] = f"{ws_str}{os.pathsep}{py_path}" if py_path else ws_str
        env["RUN_ID"], env["PLANTMATICS_RUN_DIR"], env["PLANTMATICS_DB_PATH"] = self.run_id, str(self.run_dir), str(self.db_path)
        env["PLANTMATICS_STUDY_DIR"] = str(self.study_dir)
        if self.focal_taxon:
            env["PLANTMATICS_TARGET_GENUS"] = self.focal_taxon.split()[0]
        env["PLANTMATICS_MAX_WORKERS"] = w_eff
        env["PLANTMATICS_ACTIVE_MODALITIES"] = ",".join(self.plan.active_modalities)
        env["PLANTMATICS_SPLIT_ELIGIBLE"] = "1" if self.plan.formal_species_split_eligible else "0"
        env["PLANTMATICS_BAUPLAN_ID"] = self.bauplan_id
        env["PLANTMATICS_EVOLUTIONARY_MODE"] = self.evolutionary_mode
        if self.bench_traits_csv:
            env["PLANTMATICS_BENCH_TRAITS_CSV"] = self.bench_traits_csv
        if self.genomics_plan_path:
            env["PLANTMATICS_GENOMICS_PLAN"] = self.genomics_plan_path
        if self.genomics_inputs:
            env["PLANTMATICS_GENOMICS_INPUTS"] = json.dumps(self.genomics_inputs)
        if self.ecology_plan_path:
            env["PLANTMATICS_ECOLOGY_PLAN"] = self.ecology_plan_path
        if self.ecology_inputs:
            env["PLANTMATICS_ECOLOGY_INPUTS"] = json.dumps(self.ecology_inputs)
        if self.morph_plan_path:
            env["PLANTMATICS_MORPH_PLAN"] = self.morph_plan_path
        if self.morph_inputs:
            env["PLANTMATICS_MORPH_INPUTS"] = json.dumps(self.morph_inputs)
        if self.harvester_plan_path:
            env["PLANTMATICS_HARVESTER_PLAN"] = self.harvester_plan_path
        for ek, ev in (("PLANTMATICS_COUNTRIES", ",".join(self.countries)), ("PLANTMATICS_STATES", ",".join(self.states_provinces)), ("PLANTMATICS_TDWG", ",".join(self.tdwg_regions)), ("PLANTMATICS_BBOX", ",".join(str(x) for x in self.bbox) if self.bbox else "")):
            if ev:
                env[ek] = ev
        for thr_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
            env.setdefault(thr_k, "1")
        if self.demo:
            env["PLANTMATICS_DEMO_MODE"] = "1"
        if self.defer_figures:
            env["PLANTMATICS_DEFER_FIGURES"] = "1"
            env["PLANTMATICS_SKIP_FIGURES"] = "1"
        if self.gpu_batch_size is not None:
            env["PLANTMATICS_GPU_BATCH_SIZE"] = str(int(self.gpu_batch_size))
        if warm_r_sock:
            env["PLANTMATICS_WARM_R_SOCK"] = warm_r_sock
        return env

    def run_py(self, script_rel: str, args: Sequence[str], env: Mapping[str, str], use_lm3: bool = False, allow_fail: bool = False) -> int:
        exe = self.py_lm3 if use_lm3 else self.py_main
        cmd = [exe, str(self.workspace_root / script_rel), *[str(a) for a in args]]
        rc = run_subprocess_with_progress(cmd, cwd=str(self.workspace_root), env=env, tracker=self._progress_tracker, step_num=getattr(self._step_tls, "step", None))
        if rc != 0 and not allow_fail:
            raise RuntimeError(f"Python stage {script_rel} exited with status {rc}.")
        return rc

    def run_r(self, script_rel: str, args: Sequence[str], env: Mapping[str, str], warm_r_sock: str) -> None:
        if warm_r_sock and is_warm_r_endpoint_active(warm_r_sock) and not self.no_warm_r and not self.demo:
            env_sub = {k: env[k] for k in MANAGED_ENV_KEYS if k in env}
            resp = send_daemon_rpc(warm_r_sock, {
                "action": "exec",
                "script_path": str(self.workspace_root / script_rel),
                "cli_args": [str(a) for a in args],
                "cwd": str(self.workspace_root),
                "env": env_sub,
            })
            if resp.get("stdout"):
                sys.stdout.write(resp["stdout"])
            if resp.get("stderr"):
                sys.stderr.write(resp["stderr"])
            rc = int(resp.get("rc", 1))
            if rc != 0:
                raise RuntimeError(f"Warm-R stage {script_rel} exited with status {rc}.")
            return
        r_bin = resolve_rscript_binary() or "Rscript"
        rc = run_subprocess_with_progress([r_bin, str(self.workspace_root / script_rel), *[str(a) for a in args]], cwd=str(self.workspace_root), env=env, tracker=self._progress_tracker, step_num=getattr(self._step_tls, "step", None))
        if rc != 0:
            raise RuntimeError(f"Rscript stage {script_rel} exited with status {rc}.")

    def execute(self, dry_run: bool = False) -> Dict[str, Any]:
        """Run the resolved dynamic-denominator DAG plan and return structured run summary metadata."""
        if dry_run:
            return {
                "run_id": self.run_id,
                "run_dir": str(self.run_dir),
                "active_modalities": list(self.plan.active_modalities),
                "active_steps": list(self.plan.active_steps),
                "parallel_branches": [list(b) for b in self.plan.parallel_branches],
                "formal_species_split_eligible": self.plan.formal_species_split_eligible,
                "guardrail_policy": self.plan.guardrail_policy,
                "bauplan_id": self.bauplan_id,
                "evolutionary_mode": self.evolutionary_mode,
                "geographic_scope": self.effective_geographic_scope,
                "threads": self.eff_threads,
            }

        start_ts = _utc_now()
        git_sha = _git_head_sha(self.workspace_root)
        timings: Dict[str, float] = {}
        ext_sock = self._explicit_warm_r_sock or os.environ.get("PLANTMATICS_WARM_R_SOCK", "").strip()
        need_r = any(s in self.plan.active_steps for s in (3, 4, 5, 6, 7))
        own_daemon: Optional[WarmRStageDaemon] = None
        active_sock = ext_sock if is_warm_r_endpoint_active(ext_sock) else ""
        if need_r and not active_sock and not self.no_warm_r and not self.demo:
            wr_slots = max(1, min(self.compute_plan.warm_r_max_workers, len(self.plan.parallel_branches) + 1))
            own_daemon = WarmRStageDaemon(workspace_root=self.workspace_root, max_slots=wr_slots, max_rss_gb=self.compute_plan.warm_r_max_rss_gb)
            active_sock = own_daemon.start()
        if self.compute_plan.background_priority:
            apply_process_priority(True)

        try:
            tracker = create_dag_progress_tracker(self)
            self._progress_tracker = tracker
            base_env = self._build_base_env(warm_r_sock=active_sock)
            pf_step = 1 if 1 in self.plan.active_steps else 0
            self._step_tls.step = pf_step
            tracker.start_step(pf_step, "Running Step 01 intake & cohort preflight..." if pf_step == 1 else "Running cohort preflight...")
            t_pf = time.monotonic()
            prepare_run_workspace_and_preflight(self, base_env)
            timings["preflight_sec"] = round(time.monotonic() - t_pf, 3)
            tracker.finish_step(pf_step)
            write_run_metadata(run_dir=self.run_dir, run_id=self.run_id, start_time=start_ts, cli_args=self.cli_args)

            def _exec_tracked(st_i: int, env_map: Mapping[str, str], t_map: Dict[str, float]) -> None:
                if callable(self.pause_wait_fn):
                    self.pause_wait_fn()
                self._step_tls.step = st_i
                tracker.start_step(st_i)
                execute_dag_step(self, st_i, env_map, active_sock, t_map)
                tracker.finish_step(st_i, cached=float(t_map.get(f"step0{st_i}_saved_sec", 0.0)) > 0.0)

            if 2 in self.plan.active_steps:
                _exec_tracked(2, base_env, timings)

            branches = self.plan.parallel_branches
            use_parallel_wave = (
                len(branches) >= 2
                and self.eff_threads >= 6
                and not self.demo
                and self.compute_plan.outer_stage_jobs >= 2
                and int(os.environ.get("PLANTMATICS_OUTER_STAGE_JOBS", "1")) <= 3
                and os.environ.get("PLANTMATICS_DISABLE_MODALITY_DAG", "0") != "1"
            )
            if use_parallel_wave:
                alloc = partition_branch_workers(self.eff_threads, branches)

                def _run_branch(branch_steps: Tuple[int, ...]) -> Dict[str, float]:
                    br_timings: Dict[str, float] = {}
                    br_env = self._build_base_env(warm_r_sock=active_sock, worker_threads=alloc[branch_steps])
                    for st_i in branch_steps:
                        _exec_tracked(st_i, br_env, br_timings)
                    return br_timings

                with ThreadPoolExecutor(max_workers=len(branches)) as pool:
                    branch_results = list(pool.map(_run_branch, branches))
                for br_map in branch_results:
                    timings.update(br_map)
            else:
                for br in branches:
                    for st_i in br:
                        _exec_tracked(st_i, base_env, timings)

            if 7 in self.plan.active_steps:
                _exec_tracked(7, base_env, timings)
            record_stage_timing_history(timings, tracker.n_vouchers, tracker.gpu_accelerated)

            end_ts = _utc_now()
            write_run_metadata(
                run_dir=self.run_dir, run_id=self.run_id, start_time=start_ts, end_time=end_ts,
                cli_args=self.cli_args, status="completed", exit_code=0, step_timings=timings,
            )
            meta_p = self.run_dir / "outputs/reports/run_metadata.json"
            if meta_p.is_file():
                meta_obj = json.loads(meta_p.read_text(encoding="utf-8"))
                meta_obj["analysis_composer"] = {
                    "active_modalities": list(self.plan.active_modalities),
                    "independent_evidence_count": self.plan.independent_evidence_count,
                    "formal_species_split_eligible": self.plan.formal_species_split_eligible,
                    "guardrail_policy": self.plan.guardrail_policy,
                    "exploratory_custom_threshold": self.plan.exploratory_custom_threshold,
                }
                meta_p.write_text(json.dumps(meta_obj, indent=2) + "\n", encoding="utf-8")
            if not self.demo:
                conn = get_db_connection(db_path=self.db_path, init_schema=True, workspace_root=self.workspace_root)
                try:
                    ensure_pipeline_run(conn, run_id=self.run_id, run_dir=self.run_dir, start_timestamp=start_ts, end_timestamp=end_ts, git_commit_sha=git_sha, cli_arguments=self.cli_args)
                finally:
                    conn.close()
            return {"run_id": self.run_id, "run_dir": str(self.run_dir), "step_timings": timings, "guardrail_policy": self.plan.guardrail_policy}
        finally:
            if own_daemon is not None:
                own_daemon.stop()


def build_dag_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Cross-platform pure-Python dynamic-denominator Plantmatics DAG runner.")
    p.add_argument("--run-id", default=None)
    p.add_argument("--db", type=Path, default=None)
    p.add_argument("--modalities", nargs="+", default=None, help=f"Subset of modalities to execute ({', '.join(CANONICAL_MODALITIES)}).")
    p.add_argument("--start-step", type=int, default=1)
    p.add_argument("--skip-harvest", action="store_true")
    p.add_argument("-j", "--threads", "--workers", dest="threads", type=int, default=None)
    p.add_argument("--gpu-batch-size", "--batch-size", dest="gpu_batch_size", type=int, default=None)
    p.add_argument("--focal-taxon", default="")
    p.add_argument("--taxon", "--taxa", dest="taxa", nargs="+", default=None)
    p.add_argument("--exclude-taxon", dest="exclude_taxa", action="append", default=None)
    p.add_argument("--intraspecific-mode", action="store_true")
    p.add_argument("--gold-only", action="store_true")
    p.add_argument("--determiner-tier", default="")
    p.add_argument("--gold-anchors", type=int, default=75)
    p.add_argument("--exclude-misidentified", action="store_true")
    p.add_argument("--triage-source", default="ALL")
    p.add_argument("--reassigned-from", default="")
    p.add_argument("--spatial-thin-km", type=float, default=0.0)
    p.add_argument("--geographic-scope", default="auto")
    p.add_argument("--bauplan", dest="bauplan_id", default="auto")
    p.add_argument("--evolutionary-mode", default="auto")
    p.add_argument("--bench-traits", dest="bench_traits_csv", default="")
    p.add_argument("--include-western", action="store_true")
    p.add_argument("--countries", nargs="+", default=None)
    p.add_argument("--demo", action="store_true")
    p.add_argument("--no-warm-r", action="store_true")
    p.add_argument("--defer-figures", action="store_true")
    p.add_argument("--force", action="store_true")
    p.add_argument("--resegment", action="store_true")
    p.add_argument("--limit", type=int, default=None)
    p.add_argument("--skip-env-download", action="store_true")
    p.add_argument("--skip-cytology-download", action="store_true")
    p.add_argument("--skip-backbone-download", action="store_true")
    p.add_argument("--skip-nwi-network", action="store_true")
    p.add_argument("--discover-complexes", action="store_true")
    p.add_argument("--lineage-diagnosability-source", default="")
    p.add_argument("--purge-caches", action="store_true")
    p.add_argument("--purge-runs-only", action="store_true")
    p.add_argument("--purge-segments", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    raw_argv = list(argv) if argv is not None else sys.argv[1:]
    args = build_dag_arg_parser().parse_args(raw_argv)
    ws_root = Path(os.environ.get("PLANTMATICS_WORKSPACE_ROOT", "").strip() or str(PROJECT_ROOT)).resolve()
    if args.purge_caches and not args.purge_segments and not args.purge_runs_only:
        purge_pipeline_caches(workspace_root=ws_root, include_tier_a=True)
        if len(raw_argv) == 1:
            return 0
    if args.purge_runs_only and not args.purge_segments:
        purge_runs_only(workspace_root=ws_root, db_path=args.db, refresh_env_buffers=True, vacuum=True)
        if set(raw_argv) <= {"--purge-runs-only"}:
            return 0
    if args.purge_segments:
        purge_segments_and_runs(workspace_root=ws_root, db_path=args.db, purge_runs=True, vacuum=True)
        if set(raw_argv) <= {"--purge-segments"}:
            return 0
    engine = CrossPlatformDAGEngine(
        PROJECT_ROOT,
        run_id=args.run_id, db_path=args.db, modalities=args.modalities, start_step=args.start_step,
        skip_harvest=args.skip_harvest, threads=args.threads, gpu_batch_size=args.gpu_batch_size,
        focal_taxon=args.focal_taxon, taxa=args.taxa, exclude_taxa=args.exclude_taxa,
        intraspecific_mode=args.intraspecific_mode, determiner_tier=args.determiner_tier,
        gold_only=args.gold_only, gold_anchors=args.gold_anchors, exclude_misidentified=args.exclude_misidentified,
        triage_source=args.triage_source, reassigned_from=args.reassigned_from,
        spatial_thin_km=args.spatial_thin_km, geographic_scope=args.geographic_scope,
        include_western=args.include_western, countries=args.countries, demo=args.demo,
        no_warm_r=args.no_warm_r, defer_figures=args.defer_figures, force=args.force,
        resegment=args.resegment, limit=args.limit, skip_env_download=args.skip_env_download,
        skip_cytology_download=args.skip_cytology_download, skip_backbone_download=args.skip_backbone_download,
        skip_nwi_network=args.skip_nwi_network, discover_complexes=args.discover_complexes,
        lineage_diagnosability_source=args.lineage_diagnosability_source,
        bauplan_id=args.bauplan_id, evolutionary_mode=args.evolutionary_mode, bench_traits_csv=args.bench_traits_csv,
        cli_args=raw_argv,
    )
    res = engine.execute(dry_run=args.dry_run)
    if args.dry_run:
        sys.stdout.write(json.dumps(res, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
