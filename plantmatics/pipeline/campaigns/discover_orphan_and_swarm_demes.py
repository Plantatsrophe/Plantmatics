#!/usr/bin/env python3
"""
plantmatics/pipeline/campaigns/discover_orphan_and_swarm_demes.py
===================================================
Phase C1 De Novo Orphaned-Anomaly and Contact-Zone Swarm Discovery CLI and
monograph runner (`07_orphan_and_swarm_discovery`).

Harvests non-taphonomic quarantined anomalies across Phase A2 (`02_purified_genus`)
and Wave B1 (`*/02_complex_triage`) in parallel via indexed SQLite CTE pushdown,
invokes `step07_orphan_swarm_discovery.R` (over Warm-R socket when active), and
emits CSV tables, a Markdown synthesis report, JSON manifest, and 300-DPI PNG plate.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_canonical_run_id, resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_text, open_sqlite_readonly

QUARANTINE_SUBTYPES: frozenset[str] = frozenset({
    "Misidentification_Exclude_Ambiguous",
    "Unsequenced_Intergrade_Quarantine",
    "Inbound_Reassignment_Rejected",
})

NOTHOTAXA_NAMES: frozenset[str] = frozenset({
    "packera memmingeri",
    "packera ×memmingeri",
    "packera x memmingeri",
})

NATIVE_PIN_ENV: Dict[str, str] = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "RCPP_PARALLEL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}


def _load_run_table_worker(task: Tuple[Path, Optional[Path], Path]) -> pd.DataFrame:
    """Load one run's triage/master table via indexed SQLite CTE pushdown or CSV fallback."""
    run_dir, db_path, ws = task
    run_id = resolve_canonical_run_id(run_dir=run_dir, workspace_root=ws)
    df = pd.DataFrame()
    if db_path is not None and db_path.is_file():
        conn: Optional[sqlite3.Connection] = None
        try:
            conn = open_sqlite_readonly(db_path)
            from plantmatics.core.db.store.db import fetch_run_scoped_master_view_rows
            rows = fetch_run_scoped_master_view_rows(conn, run_id)
            if rows:
                df = pd.DataFrame(rows)
        except Exception:
            df = pd.DataFrame()
        finally:
            if conn is not None:
                conn.close()
    if df.empty:
        for fn in ("triage_queue_complex_full.csv", "triage_queue.csv"):
            p = run_dir / "data" / "tables" / fn
            if p.is_file() and p.stat().st_size > 4:
                df = pd.read_csv(p, low_memory=False)
                break
    if not df.empty:
        df["_source_run_id"] = run_id
    return df


def _filter_quarantined_anomalies(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty or "catalogNumber" not in df.columns:
        return pd.DataFrame()
    sub = df["taxonomic_treatment_subtype"].fillna("").astype(str).str.strip() if "taxonomic_treatment_subtype" in df.columns else pd.Series("", index=df.index)
    cps = df["conformal_prediction_set"].fillna("").astype(str).str.strip().str.upper() if "conformal_prediction_set" in df.columns else pd.Series("", index=df.index)
    osr = pd.to_numeric(df["open_set_novelty_p"], errors="coerce") if "open_set_novelty_p" in df.columns else pd.Series(float("nan"), index=df.index)
    sp = df["species_standardized"].fillna("").astype(str).str.strip().str.lower() if "species_standardized" in df.columns else pd.Series("", index=df.index)
    taph = sub.isin({"Taphonomic_Artifact", "Mixed_Herbarium_Mount_Quarantine", "Confirmed_Type_Control", "Type_Synonymy_Candidate"})
    hit = (sub.isin(QUARANTINE_SUBTYPES) | (cps == "NONE") | (osr < 0.05) | sp.isin(NOTHOTAXA_NAMES)) & (~taph)
    return df.loc[hit].copy()


def _write_orphan_markdown_report(demes_df: pd.DataFrame, out_md: Path, n_quar_input: int) -> Path:
    n_end = int((demes_df["deme_classification"] == "De_Novo_Candidate_Endemic").sum()) if (not demes_df.empty and "deme_classification" in demes_df.columns) else 0
    n_stab = int((demes_df["deme_classification"] == "Stabilized_Hybridogeneous_Swarm").sum()) if (not demes_df.empty and "deme_classification" in demes_df.columns) else 0
    lines: List[str] = [
        "# Phase C1: De Novo Orphaned-Anomaly and Contact-Zone Swarm Discovery",
        "",
        f"I screened **{n_quar_input}** non-taphonomic quarantined anomalies across Phase A2 and Wave B1 using `25 km` Haversine chord adjacency unioned with shared EPA Level IV azonal substrate strata (requiring `n >= 3` sheets across `>= 2` independent gatherings). "
        f"This pass resolved **{len(demes_df)}** cohesive demes (**{n_end}** de novo candidate endemics auto-forwarded into Phase C2 and **{n_stab}** stabilized hybridogeneous swarms).",
        "",
    ]
    if demes_df.empty:
        lines.append("Zero orphaned-anomaly clusters met the minimum `n >= 3` sheet and `>= 2` gathering thresholds in this campaign.")
    else:
        lines.extend([
            "| Deme ID | Classification | Sheets | Gatherings | Dispersion Ratio | Nearest Congener | Parent Pair | Geography | Phase C2 |",
            "| :--- | :--- | ---: | ---: | ---: | :--- | :--- | :--- | :---: |",
        ])
        for rec in demes_df.to_dict(orient="records"):
            lines.append(
                f"| `{rec.get('deme_id', '')}` | **{rec.get('deme_classification', '')}** | {rec.get('n_sheets', 0)} | "
                f"{rec.get('n_gatherings', 0)} | {rec.get('dispersion_ratio', 'NA')} | {rec.get('nearest_morph_congener', 'NA')} | "
                f"{rec.get('putative_parent_pair', '') or 'None'} | {rec.get('states_counties', '')} | "
                f"{'YES' if str(rec.get('promote_to_phase_c2', '')).lower() in ('true', '1') else 'NO'} |"
            )
    atomic_write_text(out_md, "\n".join(lines) + "\n")
    return out_md


def _build_r_exec_cmd(ws: Path, script_path: Path, script_args: Sequence[str], warm_sock: str) -> List[str]:
    sock = warm_sock or os.environ.get("PLANTMATICS_WARM_R_SOCK", "")
    py_bin = str(ws / ".venv" / "bin" / "python") if (ws / ".venv" / "bin" / "python").is_file() else sys.executable
    if sock and os.path.exists(sock) and os.environ.get("PLANTMATICS_NO_WARM_R") != "1":
        return [py_bin, str(ws / "plantmatics" / "core" / "runtime" / "r_stage_daemon.py"), "exec", "--socket", sock, "--script", str(script_path), "--cwd", str(ws), "--", *script_args]
    return ["Rscript", str(script_path), *script_args]


def run_orphan_and_swarm_discovery(
    *,
    parent_dir: Optional[Path] = None,
    source_run: Optional[str] = None,
    out_dir: Optional[Path] = None,
    db_path: Optional[Path] = None,
    workspace_root: Path = PROJECT_ROOT,
    threads: Optional[int] = None,
    warm_sock: str = "",
) -> Dict[str, Any]:
    """Execute parallel Phase C1 orphaned-anomaly and contact-zone swarm discovery."""
    ws = Path(workspace_root).resolve()
    eff_threads = resolve_max_workers(threads) if threads is not None else resolve_max_workers()
    eff_db = Path(db_path).resolve() if db_path is not None else (ws / "data" / "plantmatics.sqlite")
    p_dir = Path(parent_dir).resolve() if parent_dir is not None else None

    src_dirs: List[Path] = []
    ref_dir: Optional[Path] = None
    if source_run and str(source_run).strip():
        cand = Path(str(source_run).strip())
        ref_dir = cand.resolve() if cand.is_dir() else (ws / "runs" / str(source_run).strip()).resolve()
        if ref_dir.is_dir():
            src_dirs.append(ref_dir)
    if p_dir is not None and p_dir.is_dir():
        g2_d = p_dir / "00_genus_wide" / "02_purified_genus"
        if g2_d.is_dir() and g2_d not in src_dirs:
            src_dirs.insert(0, g2_d)
            if ref_dir is None:
                ref_dir = g2_d
        for b1_d in sorted(p_dir.glob("*/02_complex_triage")):
            if b1_d.is_dir() and b1_d not in src_dirs:
                src_dirs.append(b1_d)

    if out_dir is None:
        out_dir = (p_dir / "07_orphan_and_swarm_discovery") if p_dir is not None else (ws / "runs" / "07_orphan_and_swarm_discovery")
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    in_dir = out_dir / "_inputs"
    in_dir.mkdir(parents=True, exist_ok=True)

    tasks = [(sd, eff_db if eff_db.is_file() else None, ws) for sd in src_dirs]
    w_io = min(eff_threads, len(tasks)) if len(tasks) > 1 else 1
    if w_io > 1:
        with ThreadPoolExecutor(max_workers=w_io) as pool:
            loaded_dfs = list(pool.map(_load_run_table_worker, tasks))
    else:
        loaded_dfs = [_load_run_table_worker(t) for t in tasks]

    ref_df = loaded_dfs[0] if loaded_dfs else pd.DataFrame()
    if p_dir is not None and not ref_df.empty:
        from plantmatics.pipeline.campaigns.step07_monograph_reassignment_utils import apply_wave_b1_ledger_evictions
        ref_df = apply_wave_b1_ledger_evictions(ref_df, p_dir)
    quar_chunks = [_filter_quarantined_anomalies(df_i) for df_i in loaded_dfs if not df_i.empty]
    quar_df = pd.concat(quar_chunks, ignore_index=True) if quar_chunks else pd.DataFrame()
    if not quar_df.empty and "catalogNumber" in quar_df.columns:
        quar_df["_cat_u"] = quar_df["catalogNumber"].astype(str).str.strip().str.upper()
        quar_df = quar_df.drop_duplicates(subset=["_cat_u"], keep="first").drop(columns=["_cat_u"])

    q_csv = in_dir / "quarantined_anomalies.csv"
    r_csv = in_dir / "ref_library.csv"
    quar_df.to_csv(q_csv, index=False)
    ref_df.to_csv(r_csv, index=False)

    env = {**os.environ, **NATIVE_PIN_ENV, "PLANTMATICS_MAX_WORKERS": str(eff_threads)}
    cmd = _build_r_exec_cmd(
        ws,
        ws / "plantmatics" / "synthesis" / "discovery" / "step07_orphan_swarm_discovery.R",
        ["--quarantine-csv", str(q_csv), "--ref-csv", str(r_csv), "--out-dir", str(out_dir)],
        warm_sock=warm_sock,
    )
    proc = subprocess.run(cmd, cwd=str(ws), env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Phase C1 orphan-swarm discovery failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")

    demes_csv = out_dir / "orphan_and_swarm_demes.csv"
    vouchers_csv = out_dir / "orphan_and_swarm_vouchers.csv"
    demes_df = pd.read_csv(demes_csv) if (demes_csv.is_file() and demes_csv.stat().st_size > 4) else pd.DataFrame()
    report_md = _write_orphan_markdown_report(demes_df, out_dir / "Orphan_and_Swarm_Discovery_Report.md", n_quar_input=len(quar_df))
    plate_png = out_dir / "Figure_Orphan_and_Swarm_Discovery.png"

    manifest = {
        "out_dir": str(out_dir),
        "n_quarantined_input": int(len(quar_df)),
        "n_demes_discovered": int(len(demes_df)),
        "n_promoted_phase_c2": int((demes_df["deme_classification"] == "De_Novo_Candidate_Endemic").sum()) if (not demes_df.empty and "deme_classification" in demes_df.columns) else 0,
        "demes_csv": str(demes_csv),
        "vouchers_csv": str(vouchers_csv),
        "report_md": str(report_md),
        "plate_png": str(plate_png) if plate_png.is_file() else None,
    }
    atomic_write_text(out_dir / "orphan_swarm_manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(description="Phase C1 De Novo Orphaned-Anomaly and Contact-Zone Swarm Discovery.")
    p.add_argument("--parent-dir", type=Path, default=None, help="Parent monograph directory under runs/.")
    p.add_argument("--source-run", type=str, default=None, help="Purified genus-wide reference run directory.")
    p.add_argument("--out-dir", type=Path, default=None, help="Output directory (default: <parent_dir>/07_orphan_and_swarm_discovery).")
    p.add_argument("--db", type=Path, default=None, help="Read-only SQLite WAL database path.")
    p.add_argument("-j", "--threads", type=int, default=None, help="Worker thread count (default: auto).")
    p.add_argument("--warm-sock", type=str, default="", help="Optional Warm-R daemon Unix socket.")
    args = p.parse_args(list(argv) if argv is not None else None)
    res = run_orphan_and_swarm_discovery(
        parent_dir=args.parent_dir, source_run=args.source_run, out_dir=args.out_dir,
        db_path=args.db, threads=args.threads, warm_sock=args.warm_sock,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
