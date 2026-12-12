#!/usr/bin/env python3
"""Parallel stage-aware scheduling, git-diff filtering, and worker execution for `run_audit.py`."""

from __future__ import annotations

import collections
import fnmatch
import math
import os
import re
import subprocess
import sys
import time
import traceback
import unittest
from pathlib import Path
from typing import Any, Dict, List, Mapping, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

_NATIVE_PIN_ENV = {
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1", "RCPP_PARALLEL_NUM_THREADS": "1", "OPENCV_NUM_THREADS": "1",
}

_R_USAGE_RE = re.compile(r"\b(?:run_warm_r_cmd|get_warm_r_session|WarmRSession)\(")
_STAGE_KEY_RE = re.compile(r"""stage_key\s*=\s*['"](step0[3-7])['"]""")
_STAGE_ORDER = ("step03", "step04", "step05", "step06", "step07")


def _infer_stage_from_name(stem: str) -> str:
    low = stem.lower()
    if any(t in low for t in ("step03", "fourier", "ect")): return "step03"
    if any(t in low for t in ("step04", "gmm", "allometry", "manova")): return "step04"
    if any(t in low for t in ("step05", "spatial_rf", "edaphic", "niche")): return "step05"
    if any(t in low for t in ("step06", "genomic", "phylo", "cytology", "coalescent")): return "step06"
    return "step07"


def _dotted_test_name(fp: Path) -> str:
    rel = fp.resolve().relative_to(PROJECT_ROOT.resolve())
    return ".".join(rel.with_suffix("").parts)


def classify_test_modules(mod_files: Sequence[Path]) -> Tuple[List[str], Dict[str, List[str]]]:
    """Partition discovered test_*.py modules into pure-Python vs stage-keyed Warm-R lists."""
    py_mods: List[str] = []
    r_buckets: Dict[str, List[str]] = {k: [] for k in _STAGE_ORDER}
    for fp in sorted(mod_files, key=lambda p: p.name):
        dotted = _dotted_test_name(fp)
        stem = fp.stem
        txt = fp.read_text(encoding="utf-8", errors="ignore")
        if not _R_USAGE_RE.search(txt):
            py_mods.append(dotted)
            continue
        counts = collections.Counter(_STAGE_KEY_RE.findall(txt))
        stage = counts.most_common(1)[0][0] if counts else _infer_stage_from_name(stem)
        r_buckets.setdefault(stage, []).append(dotted)
    return py_mods, {k: v for k, v in r_buckets.items() if v}


_HEAVY_R_SOLO_MODULES = frozenset({
    "test_multimodal_spatial_rf", "test_sql_consolidation_and_migration", "test_parallel_thread_scaling",
    "test_pub_figure_audit_suite", "test_step04_allometry_and_ecoregion_cda", "test_step04_bronze_and_manova_audit",
    "test_step05_layer_hygiene", "test_step05_edaphic_niche", "test_historical_infraspecific_resurrection",
    "test_step07_queue_and_ancova", "test_step07_hybrid_and_biogeo_gates", "test_step07_cryptic_and_cohesion",
})


def build_worker_buckets(
    mod_files: Sequence[Path],
    *,
    fast: bool,
    max_workers: int,
) -> List[List[str]]:
    """Build deterministic LPT-balanced work buckets for Wave A (Python) + Wave B (Warm-R stages)."""
    all_mods = [_dotted_test_name(p) for p in sorted(mod_files, key=lambda p: p.name)]
    if not all_mods:
        return []
    if max_workers <= 1:
        return [all_mods]

    if fast:
        n_shards = min(len(all_mods), max(1, min(max_workers, 24)))
        heavy_py = {
            "test_step06_organellar_coalescent", "test_step04_plasticity_osr_and_traits",
            "test_eastern_na_monograph_cli", "test_step02_lm3_runner_parceling",
            "test_step01_genus_wide_harvest", "test_cli_parser_and_env_doctor",
            "test_step02_figures", "test_step02_shoot_zonation_rescorer",
        }
        ordered = sorted(all_mods, key=lambda m: (0 if m.rsplit(".", 1)[-1] in heavy_py else 1, m))
        shards: List[List[str]] = [[] for _ in range(n_shards)]
        for idx, mod in enumerate(ordered):
            shards[idx % n_shards].append(mod)
        return [s for s in shards if s]

    py_mods, r_buckets = classify_test_modules(mod_files)
    buckets: List[List[str]] = []

    # Schedule heavy R modules solo at the front of the queue (LPT) so zero heavy suites wait behind Wave 1.
    solo_heavy: List[str] = []
    light_r: Dict[str, List[str]] = {}
    for stage, mods in sorted(r_buckets.items()):
        rem: List[str] = []
        for m in mods:
            if m.rsplit(".", 1)[-1] in _HEAVY_R_SOLO_MODULES:
                solo_heavy.append(m)
            else:
                rem.append(m)
        if rem:
            light_r[stage] = rem
    for m in sorted(solo_heavy):
        buckets.append([m])

    r_total = sum(len(v) for v in light_r.values())
    rem_workers = max(len(light_r), max_workers - len(buckets) - (6 if py_mods else 0))
    r_budget = min(max(1, rem_workers), max(len(light_r), min(16, r_total)))
    for _stage, mods in sorted(light_r.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        share = max(1, int(round(r_budget * len(mods) / max(1, r_total))))
        n_sub = min(len(mods), max(1, share))
        sub_shards: List[List[str]] = [[] for _ in range(n_sub)]
        for idx, m in enumerate(mods):
            sub_shards[idx % n_sub].append(m)
        buckets.extend(s for s in sub_shards if s)

    if py_mods:
        py_shards_n = min(len(py_mods), max(1, min(max_workers, 8)))
        py_shards: List[List[str]] = [[] for _ in range(py_shards_n)]
        for idx, m in enumerate(py_mods):
            py_shards[idx % py_shards_n].append(m)
        buckets.extend(s for s in py_shards if s)
    return buckets


def resolve_changed_test_modules(project_root: Path, all_mod_files: Sequence[Path]) -> List[Path]:
    """Select hygiene + stage-matched test modules from git diff/status."""
    changed: set[str] = set()
    for git_cmd in (
        ["git", "diff", "--name-only", "HEAD"],
        ["git", "diff", "--cached", "--name-only"],
        ["git", "ls-files", "--others", "--exclude-standard"],
    ):
        try:
            proc = subprocess.run(git_cmd, cwd=str(project_root), capture_output=True, text=True, timeout=10)
            if proc.returncode == 0:
                changed.update(ln.strip() for ln in proc.stdout.splitlines() if ln.strip())
        except Exception:
            pass

    by_name = {p.name: p for p in all_mod_files}
    if not changed:
        return [by_name["test_code_hygiene.py"]] if "test_code_hygiene.py" in by_name else list(all_mod_files)

    full_triggers = ("tests/run_audit.py", "tests/_fixtures/_r_session", "tests/_fixtures/_hygiene_specs.py", "tests/_fixtures/_audit_parallel_utils.py")
    if any(any(c.startswith(t) for t in full_triggers) for c in changed):
        return list(all_mod_files)

    selected: set[str] = set()
    if "test_code_hygiene.py" in by_name:
        selected.add("test_code_hygiene.py")

    def _add_globs(*globs: str) -> None:
        for nm in by_name:
            if any(fnmatch.fnmatch(nm, g) for g in globs):
                selected.add(nm)

    for rel in changed:
        low = rel.lower()
        if rel.startswith("tests/") and Path(rel).name.startswith("test_") and rel.endswith(".py") and Path(rel).name in by_name:
            selected.add(Path(rel).name)
        elif rel.startswith("plantmatics/core/"):
            if "db" in low: _add_globs("test_sql*.py", "test_sqlite*.py")
            if "config" in low: _add_globs("test_config*.py", "test_cli*.py")
            _add_globs("test_step01*.py")
        elif rel.startswith("plantmatics/harvest/"):
            _add_globs("test_step01*.py", "test_sqlite*.py")
        elif rel.startswith("plantmatics/vision/"):
            _add_globs("test_step02*.py")
        elif rel.startswith("plantmatics/morphometrics/"):
            _add_globs("test_step03*.py") if any(k in low for k in ("03_", "step03", "fourier", "efa_ect")) else _add_globs("test_step04*.py", "test_misid*.py")
        elif rel.startswith("plantmatics/ecology/"):
            _add_globs("test_step05*.py", "test_multimodal_spatial_rf.py", "test_download_environmental*.py", "test_external*.py")
        elif rel.startswith("plantmatics/genomics/"):
            _add_globs("test_step06*.py", "test_public_cytology*.py")
        elif rel.startswith("plantmatics/synthesis/"):
            _add_globs("test_step07*.py", "test_historical*.py", "test_novel*.py", "test_misid*.py")
        elif rel.startswith("plantmatics/publication/"):
            _add_globs("test_fsus*.py", "test_phase3*.py")
        elif rel.startswith("plantmatics/figures/"):
            _add_globs("test_pub_figure*.py", "test_step02*figure*.py", "test_step07*.py")
        elif rel.startswith("plantmatics/pipeline/") or rel == "main.py":
            _add_globs("test_cli*.py", "test_eastern_na*.py", "test_step02*.py", "test_misid*.py", "test_parallel*.py", "test_cross_platform*.py")
        elif rel.startswith("plantmatics/gui_backend/") or rel.startswith("plantmatics/packaging_tools/"):
            _add_globs("test_phase*.py")

    return [by_name[nm] for nm in sorted(selected)]


class _TimedWorkerResult(unittest.TestResult):
    """Per-worker TestResult capturing per-test timings and formatted tracebacks."""

    def __init__(self) -> None:
        super().__init__()
        self._starts: Dict[str, float] = {}
        self.timings: List[Tuple[str, float, str]] = []
        self.failure_records: List[Tuple[str, str]] = []
        self.error_records: List[Tuple[str, str]] = []
        self.skip_records: List[Tuple[str, str]] = []

    def startTest(self, test: unittest.TestCase) -> None:
        super().startTest(test); self._starts[test.id()] = time.perf_counter()

    def _finish(self, test: unittest.TestCase, status: str) -> None:
        tid = test.id(); self.timings.append((tid, time.perf_counter() - self._starts.pop(tid, time.perf_counter()), status))

    def addSuccess(self, test: unittest.TestCase) -> None:
        super().addSuccess(test); self._finish(test, "ok")

    def addFailure(self, test: unittest.TestCase, err: Any) -> None:
        super().addFailure(test, err); self._finish(test, "FAIL")
        self.failure_records.append((test.id(), "".join(traceback.format_exception(*err))))

    def addError(self, test: unittest.TestCase, err: Any) -> None:
        super().addError(test, err); self._finish(test, "ERROR")
        self.error_records.append((test.id(), "".join(traceback.format_exception(*err))))

    def addSkip(self, test: unittest.TestCase, reason: str) -> None:
        super().addSkip(test, reason); self._finish(test, "skip")
        self.skip_records.append((test.id(), reason))


def run_worker_bucket(task: Tuple[List[str], Dict[str, str]]) -> List[Dict[str, Any]]:
    """Execute a bucket of test module names in one worker process with WarmRSession reuse."""
    mod_names, worker_env = task
    if str(PROJECT_ROOT) not in sys.path:
        sys.path.insert(0, str(PROJECT_ROOT))
    if sys.argv:
        sys.argv[0] = "run_audit.py"
    else:
        sys.argv = ["run_audit.py"]

    for k, v in _NATIVE_PIN_ENV.items():
        os.environ[k] = v
    for k, v in worker_env.items():
        if v == "__UNSET__":
            os.environ.pop(k, None)
        else:
            os.environ[k] = v

    if "cv2" in sys.modules:
        try:
            sys.modules["cv2"].setNumThreads(1)
        except Exception:
            pass

    from tests._fixtures._r_session import close_all_warm_r_sessions

    loader = unittest.TestLoader()
    records: List[Dict[str, Any]] = []
    try:
        for mod_name in mod_names:
            t0 = time.perf_counter()
            res = _TimedWorkerResult()
            full_name = mod_name if mod_name.startswith("tests.") else f"tests.{mod_name}"
            try:
                suite = loader.loadTestsFromName(full_name)
                suite.run(res)
            except Exception:
                res.error_records.append((full_name, traceback.format_exc()))
            records.append({
                "module": mod_name.rsplit(".", 1)[-1],
                "elapsed": time.perf_counter() - t0,
                "tests_run": res.testsRun,
                "failures": res.failure_records,
                "errors": res.error_records,
                "skipped": res.skip_records,
                "timings": res.timings,
            })
    finally:
        close_all_warm_r_sessions()
    return records


class AggregatedAuditResult(unittest.TestResult):
    """Canonical unittest.TestResult-compatible aggregate across parallel worker buckets."""

    def __init__(self) -> None:
        super().__init__()
        self.module_timings: List[Tuple[str, float, int]] = []
        self.test_timings: List[Tuple[str, float, str]] = []

    def merge_records(self, records: Sequence[Mapping[str, Any]]) -> None:
        for rec in sorted(records, key=lambda r: str(r["module"])):
            self.testsRun += int(rec["tests_run"])
            self.module_timings.append((str(rec["module"]), float(rec["elapsed"]), int(rec["tests_run"])))
            self.test_timings.extend(rec["timings"])
            for tid, tb in rec["failures"]:
                self.failures.append((tid, tb))  # type: ignore[arg-type]
            for tid, tb in rec["errors"]:
                self.errors.append((tid, tb))  # type: ignore[arg-type]
            for tid, reason in rec["skipped"]:
                self.skipped.append((tid, reason))  # type: ignore[arg-type]


__all__ = [
    "PROJECT_ROOT", "classify_test_modules", "build_worker_buckets",
    "resolve_changed_test_modules", "run_worker_bucket", "AggregatedAuditResult",
]
