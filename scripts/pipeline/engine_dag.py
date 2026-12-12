#!/usr/bin/env python3
"""Cross-platform pure-Python dynamic-denominator DAG orchestrator (`Plantmatics 2.0`).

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
import re
import shutil
import subprocess
import sys
import time
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import (
    generate_default_run_id,
    resolve_canonical_run_id,
    resolve_max_workers,
    resolve_target_genus,
    write_run_metadata,
)
from scripts.core.db import (
    ensure_pipeline_run,
    get_db_connection,
    purge_pipeline_caches,
    purge_runs_only,
    purge_segments_and_runs,
)
from scripts.core.r_stage_daemon import MANAGED_ENV_KEYS, WarmRStageDaemon, send_daemon_rpc
from scripts.core.r_stage_os_transport import is_warm_r_endpoint_active, resolve_rscript_binary
from scripts.pipeline.engine_dag_plan import (
    CANONICAL_MODALITIES,
    DynamicDAGPlan,
    build_dynamic_dag_plan,
    link_or_copy_path_safe,
    partition_branch_workers,
    resolve_cross_os_python_executables,
)


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _git_head_sha(workspace_root: Path) -> str:
    git_bin = shutil.which("git")
    if not git_bin:
        return "unknown"
    proc = subprocess.run([git_bin, "rev-parse", "HEAD"], cwd=str(workspace_root), capture_output=True, text=True, check=False)
    return proc.stdout.strip() if proc.returncode == 0 and proc.stdout.strip() else "unknown"


def _dir_has_files(path: Path) -> bool:
    if not path.is_dir():
        return False
    for root, _dirs, files in os.walk(path):
        if files:
            return True
        if Path(root).relative_to(path).parts and len(Path(root).relative_to(path).parts) >= 2:
            continue
    return False


class CrossPlatformDAGEngine:
    """OS-agnostic dynamic-denominator pipeline runner backing CLI and FastAPI GUI jobs."""

    def __init__(
        self,
        workspace_root: Path = PROJECT_ROOT,
        *,
        run_id: Optional[str] = None,
        db_path: Optional[Path] = None,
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
        geographic_scope: str = "eastern_na",
        include_western: bool = False,
        countries: Optional[Sequence[str]] = None,
        demo: bool = False,
        no_warm_r: bool = False,
        defer_figures: bool = False,
        force: bool = False,
        resegment: bool = False,
        limit: Optional[int] = None,
        skip_env_download: bool = False,
        skip_cytology_download: bool = False,
        skip_backbone_download: bool = False,
        custom_overrides: Optional[Mapping[str, Any]] = None,
        cli_args: Optional[Sequence[str]] = None,
    ) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        raw_rid = str(run_id or os.environ.get("RUN_ID") or generate_default_run_id()).strip()
        self.run_id = resolve_canonical_run_id(explicit_run_id=raw_rid, workspace_root=self.workspace_root)
        self.run_dir = self.workspace_root / "runs" / self.run_id
        self.demo = bool(demo or os.environ.get("PLANTMATICS_DEMO_MODE") == "1")
        if db_path is not None:
            self.db_path = Path(db_path).resolve()
        elif self.demo:
            self.db_path = self.run_dir / "data" / "demo_ephemeral.sqlite"
        else:
            self.db_path = self.workspace_root / "data" / "plantmatics.sqlite"
        self.start_step = int(start_step)
        self.skip_harvest = bool(skip_harvest or self.start_step >= 2)
        self.eff_threads = int(threads) if (threads is not None and int(threads) >= 1) else resolve_max_workers()
        self.gpu_batch_size = gpu_batch_size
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
        self.geographic_scope = str(geographic_scope or "eastern_na").strip()
        self.include_western = bool(include_western)
        self.countries = tuple(str(c).strip().upper() for c in (countries or ()) if str(c).strip())
        self.no_warm_r = bool(no_warm_r or os.environ.get("PLANTMATICS_NO_WARM_R") == "1")
        self.defer_figures = bool(defer_figures or os.environ.get("PLANTMATICS_DEFER_FIGURES") == "1")
        self.force = bool(force)
        self.resegment = bool(resegment)
        self.limit = limit
        self.skip_env_download = bool(skip_env_download)
        self.skip_cytology_download = bool(skip_cytology_download)
        self.skip_backbone_download = bool(skip_backbone_download)
        self.cli_args = list(cli_args or [])
        self.py_main, self.py_lm3 = resolve_cross_os_python_executables(self.workspace_root)
        self.reuse_canonical = self._detect_canonical_step02_reuse()
        self.plan: DynamicDAGPlan = build_dynamic_dag_plan(
            modalities=modalities,
            start_step=self.start_step,
            skip_harvest=self.skip_harvest,
            reuse_canonical_step02=self.reuse_canonical,
            custom_overrides=custom_overrides,
        )

    def _detect_canonical_step02_reuse(self) -> bool:
        if self.resegment or self.limit is not None:
            return False
        root_data = self.workspace_root / "data"
        has_vouchers = (root_data / "tables" / "curated_vouchers.csv").is_file() or (self.run_dir / "data" / "tables" / "curated_vouchers.csv").is_file()
        has_step02 = (root_data / "tables" / "extracted_leaf_manifest.csv").is_file() or _dir_has_files(root_data / "contours")
        if not (has_vouchers and has_step02):
            return False
        return bool(self.start_step >= 3 or (not self.force and (self.skip_harvest or self.geographic_scope == "eastern_na")))

    def _build_base_env(self, warm_r_sock: str = "", worker_threads: Optional[int] = None) -> Dict[str, str]:
        env = os.environ.copy()
        w_eff = str(max(1, int(worker_threads if worker_threads is not None else self.eff_threads)))
        py_path = env.get("PYTHONPATH", "")
        ws_str = str(self.workspace_root)
        env["PYTHONPATH"] = f"{ws_str}{os.pathsep}{py_path}" if py_path else ws_str
        env["RUN_ID"] = self.run_id
        env["PLANTMATICS_RUN_DIR"] = str(self.run_dir)
        env["PACKERA_RUN_DIR"] = str(self.run_dir)
        env["PLANTMATICS_DB_PATH"] = str(self.db_path)
        env["PACKERA_DB_PATH"] = str(self.db_path)
        env["PLANTMATICS_MAX_WORKERS"] = w_eff
        env["PACKERA_MAX_WORKERS"] = w_eff
        env["PLANTMATICS_ACTIVE_MODALITIES"] = ",".join(self.plan.active_modalities)
        env["PLANTMATICS_SPLIT_ELIGIBLE"] = "1" if self.plan.formal_species_split_eligible else "0"
        for thr_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
            env.setdefault(thr_k, "1")
        if self.demo:
            env["PLANTMATICS_DEMO_MODE"] = "1"
            env["PACKERA_DEMO_MODE"] = "1"
        if self.defer_figures:
            env["PLANTMATICS_DEFER_FIGURES"] = "1"
            env["PLANTMATICS_SKIP_FIGURES"] = "1"
            env["PACKERA_SKIP_FIGURES"] = "1"
        if self.gpu_batch_size is not None:
            env["PLANTMATICS_GPU_BATCH_SIZE"] = str(int(self.gpu_batch_size))
            env["PACKERA_GPU_BATCH_SIZE"] = str(int(self.gpu_batch_size))
        if warm_r_sock:
            env["PLANTMATICS_WARM_R_SOCK"] = warm_r_sock
        return env

    def _run_py(self, script_rel: str, args: Sequence[str], env: Mapping[str, str], use_lm3: bool = False, allow_fail: bool = False) -> int:
        exe = self.py_lm3 if use_lm3 else self.py_main
        cmd = [exe, str(self.workspace_root / script_rel), *[str(a) for a in args]]
        proc = subprocess.run(cmd, cwd=str(self.workspace_root), env=dict(env), check=False)
        if proc.returncode != 0 and not allow_fail:
            raise RuntimeError(f"Python stage {script_rel} exited with status {proc.returncode}.")
        return int(proc.returncode)

    def _run_r(self, script_rel: str, args: Sequence[str], env: Mapping[str, str], warm_r_sock: str) -> None:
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
        proc = subprocess.run([r_bin, str(self.workspace_root / script_rel), *[str(a) for a in args]], cwd=str(self.workspace_root), env=dict(env), check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"Rscript stage {script_rel} exited with status {proc.returncode}.")

    def _prepare_run_workspace_and_preflight(self, env: Mapping[str, str]) -> None:
        for sub in ("data/tables", "outputs/figures", "outputs/reports", "logs"):
            (self.run_dir / sub).mkdir(parents=True, exist_ok=True)
        if os.environ.get("PLANTMATICS_NO_LATEST_SYMLINK") != "1":
            latest_p = self.workspace_root / "runs" / "latest"
            try:
                if latest_p.is_symlink() or latest_p.is_file():
                    latest_p.unlink(missing_ok=True)
                os.symlink(self.run_id, str(latest_p))
            except OSError:
                (self.workspace_root / "runs" / "latest.txt").write_text(self.run_id + "\n", encoding="utf-8")

        root_data = self.workspace_root / "data"
        if self.reuse_canonical:
            for tbl in ("curated_vouchers.csv", "extracted_leaf_manifest.csv", "failed_qc_vouchers.csv", "voucher_reproductive_metrics.csv", "voucher_phenological_states.csv"):
                src_t = root_data / "tables" / tbl
                dst_t = self.run_dir / "data" / "tables" / tbl
                if src_t.is_file() and not dst_t.is_file():
                    if self.start_step >= 3 and tbl == "extracted_leaf_manifest.csv":
                        link_or_copy_path_safe(src_t, dst_t)
                    else:
                        shutil.copy2(str(src_t), str(dst_t))
            for asset in ("masks", "contours"):
                src_a = root_data / asset
                dst_a = self.run_dir / "data" / asset
                if _dir_has_files(src_a) and not _dir_has_files(dst_a):
                    link_or_copy_path_safe(src_a, dst_a)
        else:
            for sub_a in ("data/masks", "data/contours", "data/cropped_patches/capitula"):
                (self.run_dir / sub_a).mkdir(parents=True, exist_ok=True)

        if 1 in self.plan.active_steps:
            h_args: List[str] = ["--out-dir", "data/raw_vouchers", "--output-csv", str(self.run_dir / "data/tables/curated_vouchers.csv"), "--output-plot", str(self.run_dir / "outputs/figures/fig01_cohort_biogeography_and_authority.png"), "--download-images", "--expand-synonyms", "--concurrency", str(min(32, self.eff_threads))]
            if self.taxa:
                h_args.extend(["--taxon", *self.taxa])
            elif self.focal_taxon and self.intraspecific_mode:
                h_args.extend(["--taxon", self.focal_taxon])
            if self.geographic_scope:
                h_args.extend(["--geographic-scope", self.geographic_scope])
            if self.include_western:
                h_args.append("--include-western")
            if self.countries:
                h_args.extend(["--countries", *self.countries])
            if self.force or self.resegment:
                h_args.append("--force")
            self._run_py("scripts/data_prep/01_voucher_harvester.py", h_args, env)

        run_v_csv = self.run_dir / "data/tables/curated_vouchers.csv"
        if not run_v_csv.is_file() and (root_data / "tables/curated_vouchers.csv").is_file():
            shutil.copy2(str(root_data / "tables/curated_vouchers.csv"), str(run_v_csv))

        pf_args = [
            str(self.run_dir), str(root_data), self.focal_taxon, ",".join(self.exclude_taxa),
            "true" if self.intraspecific_mode else "false", str(self.gold_anchors), self.determiner_tier,
            "true" if self.exclude_misidentified else "false", self.triage_source, "false",
            "0.03", str(self.spatial_thin_km), "", "", "false",
            "true" if self.reuse_canonical else "false", ",".join(self.taxa), str(root_data),
            str(self.start_step), "", "50.0", "true", str(self.workspace_root),
            self.geographic_scope, "true" if self.include_western else "false", self.reassigned_from,
        ]
        self._run_py("scripts/pipeline/preflight_cohort.py", pf_args, env)

        if not self.demo:
            if not self.skip_env_download and 5 in self.plan.active_steps:
                self._run_py("scripts/data_prep/download_environmental_layers.py", ["--env-dir", str(root_data / "environmental"), "--vouchers", str(run_v_csv), "--workers", str(self.eff_threads)], env, allow_fail=True)
                self._run_py("scripts/data_prep/download_geochem_wetland_layers.py", ["--env-dir", str(root_data / "environmental"), "--vouchers", str(run_v_csv), "--workers", str(self.eff_threads)], env, allow_fail=True)
            if not self.skip_cytology_download and (6 in self.plan.active_steps or 7 in self.plan.active_steps):
                self._run_py("scripts/data_prep/download_public_cytology.py", ["--cytology-dir", str(root_data / "cytology"), "--sync-db-only", "--workers", str(self.eff_threads)], env, allow_fail=True)
            if not self.skip_backbone_download:
                self._run_py("scripts/data_prep/download_taxonomic_backbone.py", ["--sync-db-only", "--workers", str(self.eff_threads)], env, allow_fail=True)

    def _focal_and_demo_flags(self) -> List[str]:
        flags: List[str] = []
        if self.focal_taxon:
            flags.extend(["--focal-taxon", self.focal_taxon])
        if self.intraspecific_mode:
            flags.append("--intraspecific-mode")
        if self.demo:
            flags.append("--demo")
        return flags

    def _execute_step(self, step_num: int, env: Mapping[str, str], warm_r_sock: str, timings: Dict[str, float]) -> None:
        t0 = time.monotonic()
        common_flags = self._focal_and_demo_flags()
        if step_num == 2:
            s2_args = ["--vouchers", str(self.run_dir / "data/tables/curated_vouchers.csv"), "--output-dir", str(self.run_dir / "data"), "--threads", str(env["PLANTMATICS_MAX_WORKERS"])]
            if self.force or self.resegment:
                s2_args.append("--force")
            if self.limit is not None:
                s2_args.extend(["--limit", str(int(self.limit))])
            if self.gpu_batch_size is not None:
                s2_args.extend(["--gpu-batch-size", str(int(self.gpu_batch_size))])
            self._run_py("scripts/pipeline/02_segment_and_extract.py", s2_args, env, use_lm3=True)
            timings["step02_sec"] = round(time.monotonic() - t0, 3)
        elif step_num == 3:
            self._run_r("scripts/morphometrics/03_fourier_extractor.R", [
                "--input", str(self.run_dir / "data/contours"), "--contours-dir", str(self.run_dir / "data/contours"),
                "--manifest", str(self.run_dir / "data/tables/extracted_leaf_manifest.csv"),
                "--vouchers", str(self.run_dir / "data/tables/curated_vouchers.csv"),
                "--output", str(self.run_dir / "data/tables/leaf_efa_harmonics.csv"),
                "--output-individual", str(self.run_dir / "data/tables/leaf_efa_harmonics_individual.csv"),
                "--figures-dir", str(self.run_dir / "outputs/figures"),
            ], env, warm_r_sock)
            timings["step03_sec"] = round(time.monotonic() - t0, 3)
        elif step_num == 4:
            s4_flags = [f for f in common_flags if f != "--demo"]
            self._run_r("scripts/morphometrics/04_gmm_morphotools.R", [
                "--vouchers", str(self.run_dir / "data/tables/curated_vouchers.csv"),
                "--harmonics", str(self.run_dir / "data/tables/leaf_efa_harmonics.csv"),
                "--reproductive", str(self.run_dir / "data/tables/voucher_reproductive_metrics.csv"),
                "--allometry-report", str(self.run_dir / "outputs/reports/allometry_significance_audit.csv"),
                "--allometry-pairwise", str(self.run_dir / "outputs/reports/allometry_pairwise_trajectories.csv"),
                "--allometry-plot", str(self.run_dir / "outputs/figures/fig04a_foliar_allometry_audit.png"),
                "--output-batch-audit", str(self.run_dir / "outputs/reports/institutional_batch_effect_audit.csv"),
                "--output-flags", str(self.run_dir / "data/tables/morphometric_flags.csv"),
                "--output-plot", str(self.run_dir / "outputs/figures/fig04b_gmm_cda_morphometrics.png"),
                "--ecoregion-plot", str(self.run_dir / "outputs/figures/fig04c_ecoregion_and_batch_audit.png"),
                "--output-report", str(self.run_dir / "outputs/reports/gmm_bayes_factors_summary.csv"),
                *s4_flags,
            ], env, warm_r_sock)
            timings["step04_sec"] = round(time.monotonic() - t0, 3)
        elif step_num == 5:
            self._run_r("scripts/analysis/05_multimodal_spatial_rf.R", [
                "--vouchers", str(self.run_dir / "data/tables/curated_vouchers.csv"),
                "--pheno-states", str(self.run_dir / "data/tables/voucher_phenological_states.csv"),
                "--env-dir", "data/environmental",
                "--ssurgo-table", str(self.run_dir / "data/tables/ssurgo_edaphic_validation.csv"),
                "--contingency-table", str(self.run_dir / "outputs/reports/micro_edaphic_outcrop_contingency.csv"),
                "--pheno-anomalies", str(self.run_dir / "data/tables/phenological_anomalies.csv"),
                "--pheno-summary", str(self.run_dir / "outputs/reports/phenological_anomaly_summary.csv"),
                "--pheno-plot", str(self.run_dir / "outputs/figures/fig05b_hopkins_circular_phenology.png"),
                "--output-flags", str(self.run_dir / "data/tables/multimodal_conflict_flags.csv"),
                "--output-summary", str(self.run_dir / "outputs/reports/multimodal_spatial_rf_summary.csv"),
                "--output-plot", str(self.run_dir / "outputs/figures/fig05a_ecological_niche_and_rf_importance.png"),
                "--sdm-plot", str(self.run_dir / "outputs/figures/fig05c_sdm_suitability_and_distribution_map.png"),
                *common_flags,
            ], env, warm_r_sock)
            timings["step05_sec"] = round(time.monotonic() - t0, 3)
        elif step_num == 6:
            geno_dir = Path(env.get("PLANTMATICS_GENOMICS_DIR") or (self.workspace_root / "data/genomics"))
            st_json = self.run_dir / "outputs/reports/.step06_ingest_status.json"
            self._run_py("scripts/data_prep/06_ingest_genetic_data.py", [
                "--genomics-dir", str(geno_dir), "--out-dir", str(self.run_dir / "outputs/reports"),
                "--vouchers", str(self.run_dir / "data/tables/curated_vouchers.csv"),
                "--genomic-tier", "auto", "--auto-skip-if-empty", "--emit-status-json", str(st_json),
                "--db-path", str(self.db_path), *common_flags,
            ], env)
            has_geno = bool(st_json.is_file() and json.loads(st_json.read_text(encoding="utf-8")).get("has_geno"))
            st_json.unlink(missing_ok=True)
            if has_geno:
                self._run_r("scripts/analysis/06_genomic_phylogenomics.R", [
                    "--genomics-dir", str(geno_dir), "--parsed-dir", str(self.run_dir / "outputs/reports"),
                    "--out-dir", str(self.run_dir / "outputs/genomics"), "--tables-dir", str(self.run_dir / "data/tables"),
                    "--vouchers", str(self.run_dir / "data/tables/curated_vouchers.csv"), "--genomic-tier", "auto",
                    "--figure-a", str(self.run_dir / "outputs/figures/fig06a_genomic_pcoa_tree_concordance.png"),
                    "--figure-b", str(self.run_dir / "outputs/figures/fig06b_reticulation_gdi_landscape.png"),
                    "--figure-c", str(self.run_dir / "outputs/figures/fig06c_cytonuclear_paralog_cytotype_audit.png"),
                    "--run-id", self.run_id, "--db", str(self.db_path), *common_flags,
                ], env, warm_r_sock)
            timings["step06_sec"] = round(time.monotonic() - t0, 3)
        elif step_num == 7:
            genus_slug = re.sub(r"[^A-Za-z0-9]+", "_", self.focal_taxon or resolve_target_genus()).strip("_") or "Taxon"
            rep_md = self.run_dir / "outputs/reports" / f"{genus_slug}_Taxonomic_Revision_Summary.md"
            s7_args = [
                "--vouchers", str(self.run_dir / "data/tables/curated_vouchers.csv"),
                "--harmonics", str(self.run_dir / "data/tables/leaf_efa_harmonics.csv"),
                "--morphometrics", str(self.run_dir / "data/tables/morphometric_flags.csv"),
                "--multimodal-flags", str(self.run_dir / "data/tables/multimodal_conflict_flags.csv"),
                "--gmm-summary", str(self.run_dir / "outputs/reports/gmm_bayes_factors_summary.csv"),
                "--niche-summary", str(self.run_dir / "outputs/reports/multimodal_spatial_rf_summary.csv"),
                "--output-queue", str(self.run_dir / "data/tables/triage_queue.csv"),
                "--output-plot", str(self.run_dir / "outputs/figures/fig07a_integrative_taxonomic_synthesis.png"),
                "--output-report", str(rep_md),
                "--output-html", str(self.run_dir / "outputs/reports/Triage_Dashboard_Interactive.html"),
                "--output-complexes", str(self.run_dir / "outputs/reports/empirical_taxon_complexes.csv"),
                "--output-affinity", str(self.run_dir / "outputs/reports/pairwise_taxon_affinity_matrix.csv"),
                "--output-neighbors", str(self.run_dir / "outputs/reports/focal_auto_neighbors.txt"),
                "--output-complex-plot", str(self.run_dir / "outputs/figures/fig07b_taxon_complex_delimitation_network.png"),
                *common_flags,
            ]
            if (self.run_dir / "outputs/genomics/genomic_assignments.csv").is_file():
                s7_args.extend(["--genomic-dir", str(self.run_dir / "outputs/genomics")])
            self._run_r("scripts/analysis/07_triage_dashboard_synthesis.R", s7_args, env, warm_r_sock)
            timings["step07_sec"] = round(time.monotonic() - t0, 3)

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
                "threads": self.eff_threads,
            }

        start_ts = _utc_now()
        git_sha = _git_head_sha(self.workspace_root)
        timings: Dict[str, float] = {}
        ext_sock = os.environ.get("PLANTMATICS_WARM_R_SOCK", "").strip()
        need_r = any(s in self.plan.active_steps for s in (3, 4, 5, 6, 7))
        own_daemon: Optional[WarmRStageDaemon] = None
        active_sock = ext_sock if is_warm_r_endpoint_active(ext_sock) else ""
        if need_r and not active_sock and not self.no_warm_r and not self.demo:
            own_daemon = WarmRStageDaemon(workspace_root=self.workspace_root, max_slots=min(4, max(2, len(self.plan.parallel_branches) + 1)))
            active_sock = own_daemon.start()

        try:
            base_env = self._build_base_env(warm_r_sock=active_sock)
            t_pf = time.monotonic()
            self._prepare_run_workspace_and_preflight(base_env)
            timings["preflight_sec"] = round(time.monotonic() - t_pf, 3)
            write_run_metadata(run_dir=self.run_dir, run_id=self.run_id, start_time=start_ts, cli_args=self.cli_args)

            if 2 in self.plan.active_steps:
                self._execute_step(2, base_env, active_sock, timings)

            branches = self.plan.parallel_branches
            use_parallel_wave = (
                len(branches) >= 2
                and self.eff_threads >= 6
                and not self.demo
                and int(os.environ.get("PLANTMATICS_OUTER_STAGE_JOBS", "1")) <= 2
                and os.environ.get("PLANTMATICS_DISABLE_MODALITY_DAG", "0") != "1"
            )
            if use_parallel_wave:
                alloc = partition_branch_workers(self.eff_threads, branches)

                def _run_branch(branch_steps: Tuple[int, ...]) -> Dict[str, float]:
                    br_timings: Dict[str, float] = {}
                    br_env = self._build_base_env(warm_r_sock=active_sock, worker_threads=alloc[branch_steps])
                    for st_i in branch_steps:
                        self._execute_step(st_i, br_env, active_sock, br_timings)
                    return br_timings

                with ThreadPoolExecutor(max_workers=len(branches)) as pool:
                    branch_results = list(pool.map(_run_branch, branches))
                for br_map in branch_results:
                    timings.update(br_map)
            else:
                for br in branches:
                    for st_i in br:
                        self._execute_step(st_i, base_env, active_sock, timings)

            if 7 in self.plan.active_steps:
                self._execute_step(7, base_env, active_sock, timings)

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
    p.add_argument("--geographic-scope", default="eastern_na")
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
    p.add_argument("--purge-caches", action="store_true")
    p.add_argument("--purge-runs-only", action="store_true")
    p.add_argument("--purge-segments", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    raw_argv = list(argv) if argv is not None else sys.argv[1:]
    args = build_dag_arg_parser().parse_args(raw_argv)
    if args.purge_caches and not args.purge_segments and not args.purge_runs_only:
        purge_pipeline_caches(workspace_root=PROJECT_ROOT, include_tier_a=True)
        if len(raw_argv) == 1:
            return 0
    if args.purge_runs_only and not args.purge_segments:
        purge_runs_only(workspace_root=PROJECT_ROOT, db_path=args.db, refresh_env_buffers=True, vacuum=True)
        if set(raw_argv) <= {"--purge-runs-only"}:
            return 0
    if args.purge_segments:
        purge_segments_and_runs(workspace_root=PROJECT_ROOT, db_path=args.db, purge_runs=True, vacuum=True)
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
        cli_args=raw_argv,
    )
    res = engine.execute(dry_run=args.dry_run)
    if args.dry_run:
        sys.stdout.write(json.dumps(res, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
