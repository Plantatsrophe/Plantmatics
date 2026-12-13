"""Content-addressed DAG stage memoization and concurrent in-process preflight enrichment.

Eliminates redundant compute across Steps 03 to 07 by hashing cohort inputs,
upstream stage digests, active parameters, and app version into `stage_fingerprints`
inside `plantmatics.sqlite`, and runs independent preflight enrichment helpers
(environmental layers, geochem/wetlands, cytology sync, taxonomic backbone)
concurrently inside a bounded `ThreadPoolExecutor` with `< 5 ms` cache-hit skips.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import time
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.config.version import PLANTMATICS_VERSION
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.pipeline.dag.engine_dag_plan import link_or_copy_path_safe

STAGE_FINGERPRINTS_DDL = """
CREATE TABLE IF NOT EXISTS stage_fingerprints (
    stage_id TEXT NOT NULL,
    fingerprint TEXT NOT NULL,
    run_id TEXT NOT NULL,
    run_dir TEXT NOT NULL,
    outputs_json TEXT NOT NULL,
    elapsed_sec REAL,
    created_at_utc TEXT NOT NULL,
    PRIMARY KEY (stage_id, fingerprint)
);
CREATE INDEX IF NOT EXISTS idx_stage_fp_run ON stage_fingerprints(run_id, stage_id);
"""

STAGE_OUTPUT_REL_PATHS: Dict[int, Tuple[str, ...]] = {
    3: (
        "data/tables/leaf_efa_harmonics.csv",
        "data/tables/leaf_efa_harmonics_individual.csv",
    ),
    4: (
        "data/tables/morphometric_flags.csv",
        "outputs/reports/gmm_bayes_factors_summary.csv",
        "outputs/reports/allometry_significance_audit.csv",
    ),
    5: (
        "data/tables/multimodal_conflict_flags.csv",
        "outputs/reports/multimodal_spatial_rf_summary.csv",
    ),
    6: (
        "outputs/genomics/genomic_assignments.csv",
    ),
    7: (
        "data/tables/triage_queue.csv",
    ),
}


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def ensure_stage_fingerprints_table(conn: sqlite3.Connection) -> None:
    """Create `stage_fingerprints` idempotently on any study SQLite database."""
    conn.executescript(STAGE_FINGERPRINTS_DDL)


def compute_cohort_fingerprint(vouchers_csv: Path, db_path: Path) -> str:
    """Compute a fast deterministic SHA-256 digest of the active study voucher cohort."""
    h = hashlib.sha256()
    if vouchers_csv.is_file():
        data = vouchers_csv.read_bytes()
        h.update(b"csv:")
        h.update(hashlib.sha256(data).digest())
    elif db_path.is_file():
        conn = get_db_connection(db_path=db_path, read_only=True)
        try:
            cur = conn.execute(
                "SELECT catalogNumber, COALESCE(species_standardized, ''), "
                "COALESCE(decimalLatitude, ''), COALESCE(decimalLongitude, ''), "
                "COALESCE(determiner_tier, '') FROM vouchers ORDER BY catalogNumber;"
            )
            for row in cur:
                h.update(("|".join(str(x) for x in row) + "\n").encode("utf-8"))
        except sqlite3.Error:
            h.update(str(db_path.stat().st_mtime_ns).encode("utf-8"))
        finally:
            conn.close()
    else:
        h.update(b"empty")
    return h.hexdigest()[:32]


def compute_stage_fingerprint(
    stage_num: int,
    *,
    cohort_hash: str,
    upstream_fps: Mapping[int, str],
    params: Mapping[str, Any],
) -> str:
    """Build deterministic content-addressed digest for pipeline stage `stage_num`."""
    payload = {
        "stage": int(stage_num),
        "version": PLANTMATICS_VERSION,
        "cohort": cohort_hash,
        "upstream": {str(k): str(v) for k, v in sorted(upstream_fps.items())},
        "params": {str(k): str(v) for k, v in sorted(params.items()) if v not in (None, "")},
    }
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()[:40]


def try_reuse_stage_outputs(
    db_path: Path,
    *,
    stage_num: int,
    fingerprint: str,
    target_run_dir: Path,
) -> Optional[Dict[str, Any]]:
    """Link cached stage artifacts into `target_run_dir` when a valid fingerprint hit exists."""
    if not db_path.is_file() or os.environ.get("PLANTMATICS_DISABLE_STAGE_MEMO") == "1":
        return None
    stage_id = f"step0{stage_num}"
    conn = get_db_connection(db_path=db_path, read_only=True)
    try:
        has_tbl = conn.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='stage_fingerprints';"
        ).fetchone()
        if not has_tbl:
            return None
        row = conn.execute(
            "SELECT run_id, run_dir, outputs_json, elapsed_sec FROM stage_fingerprints "
            "WHERE stage_id = ? AND fingerprint = ?;",
            (stage_id, fingerprint),
        ).fetchone()
    except sqlite3.Error:
        return None
    finally:
        conn.close()

    if not row:
        return None
    src_run_id, src_run_dir_s, outputs_json, orig_sec = row
    src_run_dir = Path(str(src_run_dir_s))
    if not src_run_dir.is_dir():
        return None
    try:
        rel_paths = json.loads(str(outputs_json or "[]"))
    except ValueError:
        return None
    if not rel_paths:
        return None
    for rel in rel_paths:
        if not (src_run_dir / rel).is_file():
            return None
    for rel in rel_paths:
        src_f = src_run_dir / rel
        dst_f = target_run_dir / rel
        if src_f.resolve() != dst_f.resolve():
            dst_f.parent.mkdir(parents=True, exist_ok=True)
            link_or_copy_path_safe(src_f, dst_f)
    return {
        "reused_from_run_id": str(src_run_id),
        "saved_sec": round(float(orig_sec or 0.0), 3),
        "files_reused": len(rel_paths),
    }


def record_stage_fingerprint(
    db_path: Path,
    *,
    stage_num: int,
    fingerprint: str,
    run_id: str,
    run_dir: Path,
    elapsed_sec: float,
) -> None:
    """Persist a completed stage's fingerprint and verified output list into SQLite."""
    if not db_path.is_file() or os.environ.get("PLANTMATICS_DISABLE_STAGE_MEMO") == "1":
        return
    expected = STAGE_OUTPUT_REL_PATHS.get(stage_num, ())
    present = [rel for rel in expected if (run_dir / rel).is_file()]
    if not present:
        return
    conn = get_db_connection(db_path=db_path)
    try:
        ensure_stage_fingerprints_table(conn)
        with conn:
            conn.execute(
                "INSERT OR REPLACE INTO stage_fingerprints "
                "(stage_id, fingerprint, run_id, run_dir, outputs_json, elapsed_sec, created_at_utc) "
                "VALUES (?, ?, ?, ?, ?, ?, ?);",
                (
                    f"step0{stage_num}",
                    fingerprint,
                    run_id,
                    str(run_dir.resolve()),
                    json.dumps(present),
                    round(float(elapsed_sec), 3),
                    _utc_now(),
                ),
            )
    except sqlite3.Error:
        pass
    finally:
        conn.close()


def _preflight_stamp_path(root_data: Path) -> Path:
    return root_data / ".pipeline_cache" / "preflight_enrichment_stamp.json"


def run_concurrent_preflight_enrichment(
    engine: Any,
    env: Mapping[str, str],
    *,
    run_v_csv: Path,
    root_data: Path,
    tasks_override: Optional[Sequence[Tuple[str, Callable[[], int]]]] = None,
) -> Dict[str, Any]:
    """Run independent preflight downloads concurrently, skipping in < 5 ms on fresh cache hit."""
    if engine.demo:
        return {"skipped": True, "reason": "demo_mode"}

    cohort_sig = compute_cohort_fingerprint(run_v_csv, engine.db_path)
    need_env = bool(not engine.skip_env_download and 5 in engine.plan.active_steps)
    need_cyto = bool(not engine.skip_cytology_download and (6 in engine.plan.active_steps or 7 in engine.plan.active_steps))
    need_bb = bool(not engine.skip_backbone_download)
    stamp_key = hashlib.sha256(
        f"{cohort_sig}|{int(need_env)}|{int(need_cyto)}|{int(need_bb)}|{int(engine.skip_nwi_network)}".encode("utf-8")
    ).hexdigest()[:24]

    stamp_p = _preflight_stamp_path(root_data)
    if not engine.force and stamp_p.is_file():
        try:
            st = json.loads(stamp_p.read_text(encoding="utf-8"))
            age_sec = time.time() - float(st.get("ts", 0.0))
            if st.get("key") == stamp_key and age_sec < 6 * 3600:
                return {"cache_hit": True, "tasks_run": 0, "age_sec": round(age_sec, 1)}
        except (OSError, ValueError):
            pass

    tasks: List[Tuple[str, Callable[[], int]]] = list(tasks_override) if tasks_override is not None else []
    if tasks_override is None:
        per_task_w = str(max(1, min(8, engine.eff_threads // 2)))
        if need_env:
            from plantmatics.ecology.layers.download_environmental_layers import classify_cohort_env_region

            env_reg = classify_cohort_env_region(vouchers_csv=run_v_csv, db_path=engine.db_path)
            env_args = ["--env-dir", str(root_data / "environmental"), "--vouchers", str(run_v_csv), "--workers", per_task_w]
            tasks.append(("env_layers", lambda a=env_args: engine.run_py("plantmatics/ecology/layers/download_environmental_layers.py", a, env, allow_fail=True)))
            if env_reg.get("is_conus", True):
                gc_args = [*env_args, *(["--skip-nwi-network"] if engine.skip_nwi_network else [])]
                tasks.append(("geochem_wetland", lambda a=gc_args: engine.run_py("plantmatics/ecology/layers/download_geochem_wetland_layers.py", a, env, allow_fail=True)))
        if need_cyto:
            cyto_args = ["--cytology-dir", str(root_data / "cytology"), "--sync-db-only", "--workers", per_task_w]
            tasks.append(("cytology_sync", lambda a=cyto_args: engine.run_py("plantmatics/genomics/download/download_public_cytology.py", a, env, allow_fail=True)))
        if need_bb:
            tasks.append(("backbone_sync", lambda: engine.run_py("plantmatics/harvest/authority/download_taxonomic_backbone.py", ["--sync-db-only", "--workers", per_task_w], env, allow_fail=True)))

    if not tasks:
        return {"cache_hit": False, "tasks_run": 0}

    results: Dict[str, int] = {}
    if len(tasks) == 1:
        name, fn = tasks[0]
        results[name] = fn()
    else:
        with ThreadPoolExecutor(max_workers=min(4, len(tasks))) as pool:
            futs = [(name, pool.submit(fn)) for name, fn in tasks]
            for name, fut in futs:
                results[name] = int(fut.result())

    if all(rc == 0 for rc in results.values()):
        try:
            stamp_p.parent.mkdir(parents=True, exist_ok=True)
            tmp_p = stamp_p.parent / f"{stamp_p.name}.{os.getpid()}.tmp"
            tmp_p.write_text(json.dumps({"key": stamp_key, "ts": time.time(), "results": results}), encoding="utf-8")
            os.replace(tmp_p, stamp_p)
        except OSError:
            pass
    return {"cache_hit": False, "tasks_run": len(tasks), "results": results}
