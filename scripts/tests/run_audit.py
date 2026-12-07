#!/usr/bin/env python3
"""
scripts/tests/run_audit.py
==========================
Parallel stage-aware QA audit runner for the Plantmatics morphometrics pipeline.
Dispatches pure-Python suites across a bounded worker pool and R-backed suites
across stage-partitioned WarmRSession workers with canonical 1-vs-N ordering.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import os
from pathlib import Path
import sys
import time
import unittest
from typing import Dict, List, Optional

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.tests._audit_parallel_utils import (
    AggregatedAuditResult,
    build_worker_buckets,
    resolve_changed_test_modules,
    run_worker_bucket,
)
from scripts.tests._r_session import close_all_warm_r_sessions

_SCRUB_KEYS = (
    "PLANTMATICS_DB_PATH", "PACKERA_DB_PATH",
    "PLANTMATICS_RUN_DIR", "PACKERA_RUN_DIR", "RUN_ID",
)


def _build_worker_env(
    *, fast: bool, skip_figures: bool, live_data: bool, deep_statistical: bool,
) -> Dict[str, str]:
    env: Dict[str, str] = {k: "__UNSET__" for k in _SCRUB_KEYS}
    env["PLANTMATICS_FAST_AUDIT"] = "1" if fast else "__UNSET__"
    env["PACKERA_FAST_AUDIT"] = "1" if fast else "__UNSET__"
    env["PLANTMATICS_LIVE_DATA_AUDIT"] = "1" if live_data else "__UNSET__"
    env["PLANTMATICS_DEEP_STATISTICAL_AUDIT"] = "1" if deep_statistical else "__UNSET__"
    if skip_figures or fast:
        env["PLANTMATICS_SKIP_FIGURES"] = "1"
        env["PACKERA_SKIP_FIGURES"] = "1"
        env["PLANTMATICS_FORCE_SKIP_FIGURES"] = "1"
    else:
        env["PLANTMATICS_SKIP_FIGURES"] = "__UNSET__"
        env["PACKERA_SKIP_FIGURES"] = "__UNSET__"
        env["PLANTMATICS_FORCE_SKIP_FIGURES"] = "__UNSET__"
    if deep_statistical:
        for k in (
            "PLANTMATICS_GMM_BOOT_B", "PLANTMATICS_COALESCENT_BOOT_CAP", "PLANTMATICS_M_NULL_B", "PLANTMATICS_SKIP_IQTREE2",
            "PLANTMATICS_SKIP_BPP", "PLANTMATICS_SKIP_DSUITE", "PLANTMATICS_SKIP_ASTRAL",
            "PLANTMATICS_SKIP_FSUS_SUBPROCESS", "PLANTMATICS_SKIP_STEP04_PY_BRIDGE",
        ):
            env[k] = "__UNSET__"
    else:
        env.update({
            "PLANTMATICS_GMM_BOOT_B": "39", "PLANTMATICS_COALESCENT_BOOT_CAP": "25", "PLANTMATICS_M_NULL_B": "11",
            "PLANTMATICS_SKIP_IQTREE2": "1", "PLANTMATICS_SKIP_BPP": "1",
            "PLANTMATICS_SKIP_DSUITE": "1", "PLANTMATICS_SKIP_ASTRAL": "1",
            "PLANTMATICS_SKIP_FSUS_SUBPROCESS": "1", "PLANTMATICS_SKIP_STEP04_PY_BRIDGE": "1",
        })
    return env


def run_audit(
    verbose: bool = True, log_file: str = "/tmp/lm3_audit_results.txt", fast: bool = False,
    pattern: str = "test_*.py", threads: Optional[int] = None, skip_figures: bool = False,
    live_data: bool = False, deep_statistical: bool = False, changed: bool = False,
    profile_slowest: int = 10, slow_warn_sec: float = 5.0,
) -> unittest.TestResult:
    """Discover and execute active unit tests in parallel across bounded workers."""
    t_start = time.perf_counter()
    test_dir = PROJECT_ROOT / "scripts" / "tests"
    mod_files = sorted(test_dir.glob(pattern), key=lambda p: p.name)
    if changed:
        mod_files = resolve_changed_test_modules(PROJECT_ROOT, mod_files)

    max_workers = max(1, int(threads)) if threads is not None else resolve_max_workers(32)
    buckets = build_worker_buckets(mod_files, fast=fast, max_workers=max_workers)
    worker_env = _build_worker_env(
        fast=fast, skip_figures=skip_figures, live_data=live_data, deep_statistical=deep_statistical,
    )
    eff_workers = min(max_workers, max(1, len(buckets)))
    flags_tag = " ".join(
        t for t, on in (
            ("FAST", fast), ("SKIP-FIGS", skip_figures), ("LIVE-DB", live_data),
            ("DEEP-STAT", deep_statistical), ("CHANGED", changed),
        ) if on
    )
    mode_suffix = f" [{flags_tag}]" if flags_tag else ""
    header = (
        f"==================================================================\n"
        f"PLANTMATICS QA AUDIT RUNNER{mode_suffix}\n"
        f"Modules: {len(mod_files)} | Buckets: {len(buckets)} | Workers: {eff_workers}\n"
        f"=================================================================="
    )
    print(header, flush=True)

    all_records: List[Dict[str, object]] = []
    prev_env = {k: os.environ.get(k) for k in worker_env}
    try:
        if eff_workers <= 1 or len(buckets) <= 1:
            for b in buckets:
                all_records.extend(run_worker_bucket((b, worker_env)))
        else:
            ctx = mp.get_context("spawn")
            with ProcessPoolExecutor(max_workers=eff_workers, mp_context=ctx) as pool:
                for batch_recs in pool.map(run_worker_bucket, [(b, worker_env) for b in buckets]):
                    all_records.extend(batch_recs)
    finally:
        close_all_warm_r_sessions()
        for k, prev_v in prev_env.items():
            os.environ.pop(k, None) if prev_v is None else os.environ.__setitem__(k, prev_v)

    result = AggregatedAuditResult()
    result.merge_records(all_records)
    wall_s = time.perf_counter() - t_start

    if verbose:
        for mod, sec, n_t in result.module_timings:
            print(f"  [{sec:6.2f}s] {mod} ({n_t} tests)", flush=True)

    total_run = result.testsRun
    n_fail, n_err, n_skip = len(result.failures), len(result.errors), len(result.skipped)
    passed = total_run - n_fail - n_err
    pass_rate = (passed / total_run * 100.0) if total_run > 0 else 0.0
    summary = (
        f"\n==================================================================\n"
        f"AUDIT SUMMARY ({wall_s:.2f}s wall-clock):\n"
        f"  Total tests executed: {total_run}\n"
        f"  Passed:               {passed}\n"
        f"  Failures:             {n_fail}\n"
        f"  Errors:               {n_err}\n"
        f"  Skipped:              {n_skip}\n"
        f"  Pass Rate:            {pass_rate:.1f}%\n"
        f"=================================================================="
    )
    print(summary, flush=True)

    if profile_slowest > 0 and result.module_timings:
        slow_mods = sorted(result.module_timings, key=lambda x: (-x[1], x[0]))[:min(profile_slowest, 10)]
        print(f"\nSlowest {len(slow_mods)} modules (incl. setUpClass):", flush=True)
        for mod, sec, n_t in slow_mods:
            print(f"  {sec:6.2f}s [{n_t:2d} tests] {mod}", flush=True)
    if profile_slowest > 0 and result.test_timings:
        slow_tests = sorted(result.test_timings, key=lambda x: (-x[1], x[0]))[:profile_slowest]
        print(f"\nSlowest {len(slow_tests)} tests:", flush=True)
        for tid, sec, status in slow_tests:
            warn_tag = " [SLOW TEST WARNING]" if sec >= slow_warn_sec else ""
            print(f"  {sec:6.2f}s [{status:5s}] {tid}{warn_tag}", flush=True)

    if n_fail or n_err:
        for lbl, items in (("FAILURES", result.failures), ("ERRORS", result.errors)):
            if items:
                print(f"\n{lbl}:", file=sys.stderr)
                for tid, tb in items:
                    print(f"--- {tid} ---\n{tb}", file=sys.stderr)

    try:
        with open(log_file, "w", encoding="utf-8") as fh:
            fh.write(header + "\n\n" + summary + "\n")
            for lbl, items in (("FAILURES", result.failures), ("ERRORS", result.errors)):
                if items:
                    fh.write(f"\n{lbl}:\n")
                    for tid, tb in items:
                        fh.write(f"- {tid}:\n{tb}\n")
    except Exception as exc:
        print(f"Warning: Could not write to log file {log_file}: {exc}", file=sys.stderr)

    assert result.wasSuccessful(), (
        f"Central QA Audit Failed: {n_fail} failures and {n_err} errors detected (Pass Rate: {pass_rate:.1f}%)."
    )
    return result


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Parallel stage-aware QA test runner for Plantmatics.")
    p.add_argument("--fast", "--python-only", dest="fast", action="store_true", default=False, help="Run pure-Python suites only (< 4s).")
    p.add_argument("-j", "--threads", "--workers", dest="threads", type=int, default=None, help="Maximum parallel test worker processes.")
    p.add_argument("--skip-figures", dest="skip_figures", action="store_true", default=False, help="Skip 300-DPI PNG rendering across all stages.")
    p.add_argument("--live-data", dest="live_data", action="store_true", default=False, help="Enable live data/plantmatics.sqlite & CSV audits.")
    p.add_argument("--deep-statistical", dest="deep_statistical", action="store_true", default=False, help="Enable full B=199/250 calibration & live binaries.")
    p.add_argument("--changed", dest="changed", action="store_true", default=False, help="Run hygiene + stage suites matching git diff.")
    p.add_argument("--profile-slowest", dest="profile_slowest", type=int, default=10, help="Show top N slowest tests (0 disables).")
    p.add_argument("--slow-warn-sec", dest="slow_warn_sec", type=float, default=5.0, help="Soft runtime warning threshold in seconds.")
    p.add_argument("-q", "--quiet", action="store_true", default=False, help="Suppress per-module timing lines.")
    p.add_argument("--pattern", default="test_*.py", help="Test filename discovery glob pattern (default: test_*.py).")
    p.add_argument("--log-file", default="/tmp/lm3_audit_results.txt", help="Path to write QA audit summary log.")
    return p


def main(argv: Optional[List[str]] = None) -> None:
    args = build_parser().parse_args(argv)
    try:
        res = run_audit(
            verbose=not args.quiet, log_file=args.log_file, fast=args.fast, pattern=args.pattern,
            threads=args.threads, skip_figures=args.skip_figures, live_data=args.live_data,
            deep_statistical=args.deep_statistical, changed=args.changed,
            profile_slowest=args.profile_slowest, slow_warn_sec=args.slow_warn_sec,
        )
        sys.exit(0 if res.wasSuccessful() else 1)
    except AssertionError as err:
        print(f"\n[FATAL AUDIT FAILURE] {err}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
