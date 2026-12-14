#!/usr/bin/env python3
"""Phase C3 & standalone follow-up voucher recruitment, annotation flagging, and 300-DPI range mapping."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.core.db import get_db_connection
from scripts.core.db_conn_pragmas import _ensure_dynamic_table_migrated, upsert_rows_generic
from scripts.core.db_step02_loader import ensure_pipeline_run
from scripts.core.io_utils import atomic_write_csv_rows, atomic_write_text
from scripts.pipeline.step07_followup_corpus_utils import (
    NON_TAPH_QUARANTINE_SUBTYPES,
    PHASE_C2_TRIGGER_RANKS,
    STAGE6A_TRIGGER_RANKS,
    STAGE6B_TRIGGER_VERDICTS,
    collect_delimited_taxa_concepts,
    fetch_vhc_maps_and_rivals,
    hydrate_master_from_sqlite,
    load_recruitment_search_corpus,
)
from scripts.pipeline.step07_followup_gis_and_export import (
    build_iucn_and_geojson_outputs,
    export_keys_slips_and_report,
    format_icn_slip_determination_label,
)

DEFAULT_PREGUI_DETERMINER = "J. Brandon Fuller"
DEFAULT_HERBARIUM_HEADER = "UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP"


def _nz(val: Any) -> str:
    s = str(val if val is not None else "").strip()
    return "" if s.upper() in {"NA", "NAN", "NONE", "NULL"} else s


def _read_df(path: Optional[Path]) -> pd.DataFrame:
    if path is None or not Path(path).is_file() or Path(path).stat().st_size <= 4:
        return pd.DataFrame()
    return pd.read_csv(path, low_memory=False)


def _sync_triage_queue_and_tier_b(
    *,
    source_run_dir: Path,
    queue_rows: Sequence[Mapping[str, Any]],
    db_path: Optional[Path],
    run_id: str,
    sync_tier_b_db: bool,
) -> Dict[str, int]:
    """Idempotently update run-scoped triage_queue.csv and Tier B curation_triage (Tier A vouchers stay immutable)."""
    hi_rows = [r for r in queue_rows if _nz(r.get("annotation_tier")) == "High_Confidence_Annotation_Reassign"]
    hi_by_key = {
        (_nz(r.get("catalogNumber")), int(float(r.get("plant_individual_id") or 0))): r
        for r in hi_rows if _nz(r.get("catalogNumber"))
    }
    n_csv = 0
    tq_p = Path(source_run_dir) / "data" / "tables" / "triage_queue.csv"
    if tq_p.is_file() and tq_p.stat().st_size > 4:
        tq = pd.read_csv(tq_p, low_memory=False)
        had_prev = "followup_annotation_tier" in tq.columns
        if not tq.empty and "catalogNumber" in tq.columns and (hi_by_key or had_prev):
            pids = tq["plant_individual_id"].fillna(0).astype(int) if "plant_individual_id" in tq.columns else pd.Series(0, index=tq.index)
            recs = tq.to_dict(orient="records")
            dirty = False
            for idx_r, rec in enumerate(recs):
                prev_ft = _nz(rec.get("followup_annotation_tier"))
                if not _nz(rec.get("base_recommended_determination")):
                    # Heal legacy stale Stage 9 overwrites by restoring species_standardized when no base backup existed
                    base_val = _nz(rec.get("species_standardized")) if prev_ft else _nz(rec.get("recommended_determination"))
                    rec["base_recommended_determination"] = base_val
                    dirty = True
                base_det = _nz(rec.get("base_recommended_determination"))
                if prev_ft or _nz(rec.get("recommended_determination")) != base_det:
                    rec["recommended_determination"] = base_det
                    rec["followup_annotation_tier"] = ""
                    rec["followup_annotation_concept_id"] = ""
                    rec["followup_posterior_prob"] = ""
                    dirty = True
                k = (_nz(rec.get("catalogNumber")), int(pids.iloc[idx_r]))
                hit = hi_by_key.get(k) or hi_by_key.get((k[0], 0))
                if hit is not None:
                    rec["recommended_determination"] = _nz(hit.get("formal_or_provisional_name"))
                    rec["followup_annotation_tier"] = "High_Confidence_Annotation_Reassign"
                    rec["followup_annotation_concept_id"] = _nz(hit.get("concept_id"))
                    rec["followup_posterior_prob"] = hit.get("oof_posterior_prob")
                    n_csv += 1
                    dirty = True
            if dirty:
                atomic_write_csv_rows(tq_p, list(recs[0].keys()), recs)

    n_db = 0
    if not hi_rows:
        return {"triage_csv_updated": n_csv, "curation_triage_upserted": 0}
    if sync_tier_b_db and db_path is not None and Path(db_path).is_file():
        conn = get_db_connection(db_path)
        try:
            ensure_pipeline_run(conn, run_id=run_id, run_dir=source_run_dir)
            _ensure_dynamic_table_migrated(conn, "curation_triage")
            db_rows = [
                {
                    "run_id": run_id,
                    "catalogNumber": _nz(r.get("catalogNumber")),
                    "plant_individual_id": int(float(r.get("plant_individual_id") or 0)),
                    "recommended_determination": _nz(r.get("formal_or_provisional_name")),
                    "taxonomic_status_call": "FollowUp_Delimited_Taxon_Recruit",
                    "synthesis_triage_priority": "HIGH",
                    "synthesis_triage_action": "Annotate_Delimited_Taxon",
                    "synthesis_rationale": f"{_nz(r.get('source_stage'))}:{_nz(r.get('concept_id'))} (P={r.get('oof_posterior_prob')}, BF={r.get('bf_target_vs_given')})",
                }
                for r in hi_rows if _nz(r.get("catalogNumber"))
            ]
            if db_rows:
                n_db = upsert_rows_generic(conn, "curation_triage", db_rows, ("run_id", "catalogNumber", "plant_individual_id"))
        finally:
            conn.close()
    return {"triage_csv_updated": n_csv, "curation_triage_upserted": n_db}


def run_followup_recruitment_and_mapping(
    *,
    source_run_dir: Path,
    out_dir: Path,
    parent_dir: Optional[Path] = None,
    novel_dir: Optional[Path] = None,
    stage6_dirs: Optional[Sequence[Path]] = None,
    db_path: Optional[Path] = None,
    workspace_root: Path = PROJECT_ROOT,
    threads: Optional[int] = None,
    warm_sock: str = "",
    skip_figures: bool = False,
    sync_tier_b_db: bool = True,
    determiner_name: Optional[str] = None,
    determiner_orcid: Optional[str] = None,
    herbarium_header: Optional[str] = None,
    explicit_concepts: Optional[Sequence[Mapping[str, Any]]] = None,
    explicit_master_df: Optional[pd.DataFrame] = None,
    explicit_quarantine_df: Optional[pd.DataFrame] = None,
    explicit_complex_peers_df: Optional[pd.DataFrame] = None,
    explicit_rival_vhc_df: Optional[pd.DataFrame] = None,
    r_exec_fn: Optional[Callable[[Path, Sequence[str]], None]] = None,
) -> Dict[str, Any]:
    """Execute conservative follow-up recruitment, IUCN/GeoJSON exports, keys, slips, and 300-DPI range maps."""
    ws = Path(workspace_root).resolve()
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = out_dir / "_inputs"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    eff_threads = resolve_max_workers(threads)
    eff_det = _nz(determiner_name) or _nz(os.environ.get("PLANTMATICS_DETERMINER_NAME")) or DEFAULT_PREGUI_DETERMINER
    eff_orcid = _nz(determiner_orcid) or _nz(os.environ.get("PLANTMATICS_DETERMINER_ORCID"))
    eff_hdr = _nz(herbarium_header) or _nz(os.environ.get("PLANTMATICS_HERBARIUM_HEADER")) or DEFAULT_HERBARIUM_HEADER

    concepts = [dict(c) for c in explicit_concepts] if explicit_concepts is not None else collect_delimited_taxa_concepts(
        parent_dir=parent_dir, novel_dir=novel_dir, stage6_dirs=stage6_dirs, db_path=db_path,
    )
    if not concepts:
        man = {"n_concepts": 0, "n_high_confidence": 0, "n_manual_review": 0, "out_dir": str(out_dir)}
        atomic_write_text(out_dir / "followup_recruitment_manifest.json", json.dumps(man, indent=2) + "\n")
        return man

    if explicit_master_df is not None:
        master_df = explicit_master_df.copy()
        comp_df = explicit_complex_peers_df.copy() if explicit_complex_peers_df is not None else pd.DataFrame()
        quar_df = explicit_quarantine_df.copy() if explicit_quarantine_df is not None else pd.DataFrame()
    else:
        master_df, comp_df, quar_df = load_recruitment_search_corpus(
            source_run_dir=Path(source_run_dir), parent_dir=parent_dir, novel_dir=novel_dir, db_path=db_path, concepts=concepts,
        )
    if explicit_rival_vhc_df is not None:
        rival_vhc_df = explicit_rival_vhc_df.copy()
    else:
        _, _, _, rival_vhc_df = fetch_vhc_maps_and_rivals(db_path, confirmed_concept_ids=[_nz(c.get("concept_id")) for c in concepts])

    m_csv, c_csv = tmp_dir / "master_for_recruitment.csv", tmp_dir / "delimited_concepts_registry.csv"
    cp_csv, q_in_csv, rv_csv = tmp_dir / "complex_peers.csv", tmp_dir / "non_taph_quarantine.csv", tmp_dir / "rival_vhc_concepts.csv"
    master_df.to_csv(m_csv, index=False)
    pd.DataFrame(concepts).to_csv(c_csv, index=False)
    comp_df.to_csv(cp_csv, index=False)
    quar_df.to_csv(q_in_csv, index=False)
    rival_vhc_df.to_csv(rv_csv, index=False)

    q_out_csv = out_dir / "Delimited_Taxa_Annotation_Queue.csv"
    s_out_csv = out_dir / "Delimited_Taxa_Recruitment_Counts.csv"
    r_driver = tmp_dir / "run_followup_recruit.R"
    r_driver.write_text("\n".join([
        'if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)',
        'source("scripts/analysis/step07_followup_voucher_recruitment.R")',
        '.rc <- function(p) if (nzchar(p) && file.exists(p) && file.info(p)$size > 4L) utils::read.csv(p, stringsAsFactors = FALSE) else NULL',
        f'm_df <- utils::read.csv({json.dumps(str(m_csv))}, stringsAsFactors = FALSE)',
        f'c_df <- utils::read.csv({json.dumps(str(c_csv))}, stringsAsFactors = FALSE)',
        f'cp_df <- .rc({json.dumps(str(cp_csv))}); qr_df <- .rc({json.dumps(str(q_in_csv))}); rv_df <- .rc({json.dumps(str(rv_csv))})',
        'res <- run_followup_voucher_recruitment_r(m_df, c_df, complex_peers_df = cp_df, quarantine_df = qr_df, rival_vhc_df = rv_df, seed = 42L)',
        f'utils::write.csv(res$annotation_queue, {json.dumps(str(q_out_csv))}, row.names = FALSE)',
        f'utils::write.csv(res$concept_summary, {json.dumps(str(s_out_csv))}, row.names = FALSE)',
    ]) + "\n", encoding="utf-8")

    env = {
        **os.environ, "PLANTMATICS_MAX_WORKERS": str(eff_threads), "PACKERA_MAX_WORKERS": str(eff_threads),
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1", "RCPP_PARALLEL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
    }
    py_bin = str(ws / ".venv" / "bin" / "python") if (ws / ".venv" / "bin" / "python").is_file() else sys.executable
    eff_sock = warm_sock or env.get("PLANTMATICS_WARM_R_SOCK", "")

    def _run_r(script_p: Path, extra_args: Sequence[str] = ()) -> None:
        if r_exec_fn is not None:
            r_exec_fn(script_p, extra_args)
            return
        if eff_sock and os.path.exists(eff_sock) and env.get("PLANTMATICS_NO_WARM_R") != "1":
            cmd = [py_bin, str(ws / "scripts" / "core" / "r_stage_daemon.py"), "exec", "--socket", eff_sock, "--script", str(script_p), "--cwd", str(ws)]
            if extra_args:
                cmd.extend(["--", *extra_args])
        else:
            cmd = ["Rscript", str(script_p), *extra_args]
        proc = subprocess.run(cmd, cwd=str(ws), env=env, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"R stage failed ({script_p.name}, rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")

    _run_r(r_driver)
    q_df = _read_df(q_out_csv)
    q_rows = q_df.to_dict(orient="records") if not q_df.empty else []
    s_df = _read_df(s_out_csv)
    if not s_df.empty and {"concept_id", "habitat_archetype"}.issubset(s_df.columns):
        arch_map = dict(zip(s_df["concept_id"].astype(str).str.strip(), s_df["habitat_archetype"].astype(str).str.strip()))
        for c_obj in concepts:
            c_obj["habitat_archetype"] = arch_map.get(_nz(c_obj.get("concept_id")), "Zonal_Matrix_Continuum")
        pd.DataFrame(concepts).to_csv(c_csv, index=False)

    iucn_rows, iucn_csv, geojson_path = build_iucn_and_geojson_outputs(concepts, master_df, q_rows, out_dir, threads=eff_threads)
    defer_figs = skip_figures or env.get("PLANTMATICS_DEFER_FIGURES") == "1" or env.get("PLANTMATICS_SKIP_FIGURES") == "1"
    if not defer_figs:
        _run_r(ws / "scripts" / "figures" / "step07_delimited_range_maps.R", ["--stage-dir", str(out_dir)])

    exp_paths = export_keys_slips_and_report(
        concepts, master_df, q_rows, iucn_rows, out_dir,
        skip_figures=defer_figs, determiner_name=eff_det, determiner_orcid=eff_orcid, herbarium_header=eff_hdr,
    )
    sync_counts = _sync_triage_queue_and_tier_b(
        source_run_dir=Path(source_run_dir), queue_rows=q_rows, db_path=db_path,
        run_id=Path(out_dir).name, sync_tier_b_db=sync_tier_b_db,
    )
    n_hi = sum(1 for r in q_rows if _nz(r.get("annotation_tier")) == "High_Confidence_Annotation_Reassign")
    figs_dir = out_dir / "outputs" / "figures"
    png_files = sorted(str(p) for p in figs_dir.glob("*.png")) if figs_dir.is_dir() else []
    manifest = {
        "out_dir": str(out_dir), "n_concepts": len(concepts),
        "n_high_confidence": n_hi, "n_manual_review": len(q_rows) - n_hi,
        "determiner_name": eff_det, "herbarium_header": eff_hdr,
        "annotation_queue_csv": str(q_out_csv), "iucn_summary_csv": str(iucn_csv),
        "range_geojson": str(geojson_path), "range_map_pngs": png_files,
        **exp_paths, **sync_counts,
    }
    atomic_write_text(out_dir / "followup_recruitment_manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(description="Conservative follow-up parent voucher recruitment and 300-DPI range mapping.")
    p.add_argument("--source-run", type=Path, required=True, help="Purified source run directory.")
    p.add_argument("--out-dir", type=Path, required=True, help="Output directory for follow-up queue, GIS, and range maps.")
    p.add_argument("--parent-dir", type=Path, default=None, help="Parent monograph or focal run directory.")
    p.add_argument("--novel-dir", type=Path, default=None, help="Phase C2 novel taxa directory.")
    p.add_argument("--db", type=Path, default=None, help="SQLite database path.")
    p.add_argument("--determiner-name", type=str, default=None, help="Determiner name for slips and Symbiota DwC.")
    p.add_argument("--determiner-orcid", type=str, default=None, help="Optional ORCID for Symbiota DwC.")
    p.add_argument("--herbarium-header", type=str, default=None, help="Herbarium header for printed annotation slips.")
    p.add_argument("-j", "--threads", type=int, default=None, help="Worker thread budget.")
    p.add_argument("--skip-figures", action="store_true", help="Skip 300-DPI PNG range maps and slip sheets.")
    p.add_argument("--no-db-sync", action="store_true", help="Skip Tier B curation_triage upsert.")
    args = p.parse_args(list(argv) if argv is not None else None)
    res = run_followup_recruitment_and_mapping(
        source_run_dir=args.source_run, out_dir=args.out_dir, parent_dir=args.parent_dir,
        novel_dir=args.novel_dir, db_path=args.db, threads=args.threads,
        skip_figures=bool(args.skip_figures), sync_tier_b_db=not bool(args.no_db_sync),
        determiner_name=args.determiner_name, determiner_orcid=args.determiner_orcid, herbarium_header=args.herbarium_header,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
