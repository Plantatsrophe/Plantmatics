#!/usr/bin/env python3
"""Phase C3 & standalone follow-up voucher recruitment, annotation flagging, and 300-DPI range mapping."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.db.store.db_conn_pragmas import _ensure_dynamic_table_migrated, upsert_rows_generic
from plantmatics.core.db.store.db_step02_loader import ensure_pipeline_run
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows, atomic_write_text
from plantmatics.pipeline.campaigns.step07_followup_gis_and_export import (
    build_iucn_and_geojson_outputs,
    export_keys_slips_and_report,
    format_icn_slip_determination_label,
)

STAGE6B_TRIGGER_VERDICTS = frozenset({
    "Resurrect_as_Distinct_Species",
    "Elevate_to_Distinct_Species",
    "Resurrect_as_Valid_Variety",
    "Recognize_Valid_Variety",
    "Retain_Recognized_Variety",
})
PHASE_C2_TRIGGER_RANKS = frozenset({
    "Recommended_New_Species",
    "Recommended_Infraspecific_Variety",
    "Candidate_New_Species_Pending_DNA",
    "Candidate_New_Species_Pending_Nuclear_Data",
    "Candidate_Allopolyploid_Species",
    "Candidate_Apomictic_Microspecies",
})
STAGE6A_TRIGGER_RANKS = frozenset({
    "Distinct_Species_Candidate",
    "Formal_Subspecies_or_Variety",
})
NON_TAPH_QUARANTINE_SUBTYPES = frozenset({
    "Misidentification_Exclude_Ambiguous",
    "Unsequenced_Intergrade_Quarantine",
    "Inbound_Reassignment_Rejected",
})


def _nz(val: Any) -> str:
    s = str(val if val is not None else "").strip()
    return "" if s.upper() in {"NA", "NAN", "NONE", "NULL"} else s


def _read_df(path: Optional[Path]) -> pd.DataFrame:
    if path is None or not Path(path).is_file() or Path(path).stat().st_size <= 4:
        return pd.DataFrame()
    return pd.read_csv(path, low_memory=False)


def _fetch_vhc_maps(db_path: Optional[Path]) -> Tuple[Dict[str, Set[str]], Dict[str, Set[str]], Dict[str, Set[str]]]:
    """Read anchor, type, and post-publication autonym barcode sets from SQLite voucher_historical_concepts."""
    anc_map: Dict[str, Set[str]] = {}
    typ_map: Dict[str, Set[str]] = {}
    aut_map: Dict[str, Set[str]] = {}
    if db_path is None or not Path(db_path).is_file():
        return anc_map, typ_map, aut_map
    con = sqlite3.connect(f"file:{Path(db_path).resolve()}?mode=ro", uri=True)
    try:
        tbls = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        if "voucher_historical_concepts" not in tbls:
            return anc_map, typ_map, aut_map
        vhc_cols = {r[1] for r in con.execute("PRAGMA table_info(voucher_historical_concepts);").fetchall()}
        typ_col = "is_nomenclatural_type" if "is_nomenclatural_type" in vhc_cols else ("is_concept_type" if "is_concept_type" in vhc_cols else "0")
        sup_expr = "COALESCE(is_superseded_by_specialist, 0) = 0" if "is_superseded_by_specialist" in vhc_cols else "1 = 1"
        rows = con.execute(
            f"SELECT concept_id, parent_species, catalogNumber, assignment_role, authority_tier, {typ_col} "
            f"FROM voucher_historical_concepts WHERE {sup_expr};"
        ).fetchall()
        for cid, par, cat, role, tier, is_typ in rows:
            cid_s, par_s, cat_s, role_s, tier_s = _nz(cid), _nz(par), _nz(cat), _nz(role), _nz(tier)
            if not cat_s or role_s == "Forma_Polymorphism":
                continue
            if role_s in {"Autonym_Control", "Homotypic_Parent_Type"} and par_s:
                aut_map.setdefault(par_s, set()).add(cat_s)
            elif cid_s and (not role_s or role_s == "Candidate_Concept"):
                anc_map.setdefault(cid_s, set()).add(cat_s)
                if int(is_typ or 0) == 1 or tier_s == "Tier_0_Type":
                    typ_map.setdefault(cid_s, set()).add(cat_s)
    finally:
        con.close()
    return anc_map, typ_map, aut_map


def collect_delimited_taxa_concepts(
    *,
    parent_dir: Optional[Path] = None,
    novel_dir: Optional[Path] = None,
    stage6_dirs: Optional[Sequence[Path]] = None,
    db_path: Optional[Path] = None,
) -> List[Dict[str, Any]]:
    """Collect qualifying Stage 6B historical concepts, untypified Stage 6A lineages, and Phase C2 novel taxa."""
    anc_vhc, typ_vhc, aut_vhc = _fetch_vhc_maps(db_path)
    concepts: Dict[str, Dict[str, Any]] = {}
    s6_list: List[Path] = [Path(p) for p in (stage6_dirs or ()) if Path(p).is_dir()]
    if parent_dir is not None and Path(parent_dir).is_dir():
        for d6 in sorted(Path(parent_dir).glob("*/06_lineage_diagnosability")):
            if d6.is_dir() and d6 not in s6_list:
                s6_list.append(d6)
        direct_6 = Path(parent_dir) / "06_lineage_diagnosability"
        if direct_6.is_dir() and direct_6 not in s6_list:
            s6_list.append(direct_6)

    # 1. Stage 6B historical concepts + untypified Stage 6A segregates
    for d6 in s6_list:
        rep_d = d6 / "outputs" / "reports"
        tq_df = _read_df(d6 / "data" / "tables" / "triage_queue.csv")
        aud_df = _read_df(rep_d / "historical_infraspecific_audit.csv")
        det_df = _read_df(rep_d / "curatorial_infraspecific_determinations.csv")
        if det_df.empty:
            det_df = _read_df(rep_d / "curatorial_determination_ledger.csv")
        par_guess = d6.parent.name.replace("_", " ")

        for rec in aud_df.to_dict(orient="records"):
            verd = _nz(rec.get("taxonomic_verdict") or rec.get("audit_verdict"))
            if verd not in STAGE6B_TRIGGER_VERDICTS or _nz(rec.get("merged_into_priority_concept")):
                continue
            cid = _nz(rec.get("concept_id"))
            par_sp = _nz(rec.get("parent_species")) or par_guess
            rec_nm = _nz(rec.get("recommended_packera_var_name") or rec.get("canonical_concept"))
            if verd in {"Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species"} and _nz(rec.get("canonical_concept")):
                rec_nm = _nz(rec.get("canonical_concept"))
            if not cid or not rec_nm:
                continue
            ancs = set(anc_vhc.get(cid, set()))
            if not det_df.empty and "catalogNumber" in det_df.columns:
                tx_c = next((c for c in ("recommended_infraspecific_taxon", "recommended_taxon") if c in det_df.columns), None)
                if tx_c:
                    hit = det_df[det_df[tx_c].fillna("").astype(str).str.strip().str.lower() == rec_nm.lower()]
                    ancs.update(_nz(x) for x in hit["catalogNumber"].tolist() if _nz(x))
            c_rec = {
                "concept_id": cid, "source_stage": "Stage_6B_Historical",
                "target_taxon_label": rec_nm, "formal_or_provisional_name": rec_nm,
                "parent_species": par_sp, "taxonomic_verdict": verd,
                "is_published_name": True, "nomenclatural_action_needed": _nz(rec.get("nomenclatural_action_needed")),
                "anchor_catalog_numbers": ";".join(sorted(ancs)),
                "type_catalog_numbers": ";".join(sorted(typ_vhc.get(cid, set()))),
                "post_pub_autonym_catalog_numbers": ";".join(sorted(aut_vhc.get(par_sp, set()))),
                "entity_cytotype": "", "protologue_ecoregions": _nz(rec.get("protologue_ecoregions")),
                "complex_peer_species": "",
            }
            c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
            concepts[cid] = c_rec

        diag_df = _read_df(rep_d / "candidate_lineage_diagnosability.csv")
        if not diag_df.empty and not tq_df.empty and "candidate_lineage" in tq_df.columns:
            for rec in diag_df.to_dict(orient="records"):
                rk = _nz(rec.get("recommended_rank"))
                bas = _nz(rec.get("available_basionym"))
                lin = _nz(rec.get("candidate_lineage"))
                if rk not in STAGE6A_TRIGGER_RANKS or not lin:
                    continue
                if "untypified" not in bas.lower() and "none_matched" not in bas.lower():
                    continue
                par_sp = _nz(rec.get("focal_taxon") or rec.get("parent_species")) or par_guess
                sub_t = tq_df[tq_df["candidate_lineage"].fillna("").astype(str).str.strip() == lin]
                ancs = sorted({_nz(x) for x in sub_t["catalogNumber"].tolist() if _nz(x)})
                if len(ancs) < 2:
                    continue
                cid = f"stage6a__{par_sp.lower().replace(' ', '_')}__{lin.lower().replace(' ', '_')}"
                c_rec = {
                    "concept_id": cid, "source_stage": "Stage_6A_Untypified",
                    "target_taxon_label": lin, "formal_or_provisional_name": "",
                    "parent_species": par_sp, "taxonomic_verdict": rk,
                    "is_published_name": False, "nomenclatural_action_needed": "Untypified_Lineage_Needs_Description",
                    "anchor_catalog_numbers": ";".join(ancs), "type_catalog_numbers": "",
                    "post_pub_autonym_catalog_numbers": ";".join(sorted(aut_vhc.get(par_sp, set()))),
                    "entity_cytotype": "", "protologue_ecoregions": "", "complex_peer_species": "",
                }
                c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
                concepts[cid] = c_rec

    # 2. Phase C2 Novel Taxa (confirmed + pending-DNA/cytotype candidates; merge Matches_Confirmed_Variety)
    cand_nov_dirs: List[Path] = []
    if novel_dir is not None and Path(novel_dir).is_dir():
        cand_nov_dirs.append(Path(novel_dir))
    elif parent_dir is not None:
        for nm in ("08_novel_taxa_evaluation", "01_novel_taxa_evaluation"):
            nd = Path(parent_dir) / nm
            if nd.is_dir():
                cand_nov_dirs.append(nd)
                break

    for nd in cand_nov_dirs:
        sum_df = _read_df(nd / "Novel_Taxa_Consensus_Summary.csv")
        det_v = _read_df(nd / "Novel_Taxa_Voucher_Details.csv")
        for rec in sum_df.to_dict(orient="records"):
            eid = _nz(rec.get("novel_entity_id"))
            rk = _nz(rec.get("recommended_rank"))
            if not eid:
                continue
            v_cats: Set[str] = set()
            if not det_v.empty and {"novel_entity_id", "catalogNumber"}.issubset(det_v.columns):
                sub_v = det_v[det_v["novel_entity_id"].fillna("").astype(str).str.strip() == eid]
                v_cats.update(_nz(x) for x in sub_v["catalogNumber"].tolist() if _nz(x))
            if rk == "Matches_Confirmed_Variety":
                m_var = _nz(rec.get("matched_confirmed_variety")).lower()
                for c_obj in concepts.values():
                    if c_obj["source_stage"] == "Stage_6B_Historical" and c_obj["target_taxon_label"].lower() == m_var:
                        merged_anc = sorted(set(c_obj["anchor_catalog_numbers"].split(";")) | v_cats - {""})
                        c_obj["anchor_catalog_numbers"] = ";".join(merged_anc)
                continue
            if rk not in PHASE_C2_TRIGGER_RANKS or len(v_cats) < 2:
                continue
            par_sp = _nz(rec.get("target_parent_or_sister") or rec.get("morph_nearest_taxon"))
            c_rec = {
                "concept_id": eid, "source_stage": "Phase_C2_Novel",
                "target_taxon_label": eid, "formal_or_provisional_name": "",
                "parent_species": par_sp, "taxonomic_verdict": rk,
                "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required",
                "anchor_catalog_numbers": ";".join(sorted(v_cats)), "type_catalog_numbers": "",
                "post_pub_autonym_catalog_numbers": ";".join(sorted(aut_vhc.get(par_sp, set()))),
                "entity_cytotype": _nz(rec.get("entity_cytotype")),
                "protologue_ecoregions": "",
                "complex_peer_species": _nz(rec.get("sympatric_congeners")),
            }
            c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
            concepts[eid] = c_rec

    return [concepts[k] for k in sorted(concepts)]


def load_recruitment_search_corpus(
    *,
    source_run_dir: Path,
    parent_dir: Optional[Path] = None,
    novel_dir: Optional[Path] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load purified master cohort, Leiden complex peers, and Phase A/B1 non-taphonomic quarantines."""
    master_df = pd.DataFrame()
    if novel_dir is not None and (Path(novel_dir) / "_inputs" / "master_with_novel.csv").is_file():
        master_df = _read_df(Path(novel_dir) / "_inputs" / "master_with_novel.csv")
    if master_df.empty:
        tdir = Path(source_run_dir) / "data" / "tables"
        tq = _read_df(tdir / "triage_queue.csv")
        mf = _read_df(tdir / "morphometric_flags.csv")
        mc = _read_df(tdir / "multimodal_conflict_flags.csv")
        master_df = tq if not tq.empty else mf
        for aux in (mf, mc):
            if aux.empty or master_df.empty or "catalogNumber" not in aux.columns:
                continue
            add_cols = [c for c in aux.columns if c not in master_df.columns]
            if add_cols:
                aux_ded = aux[["catalogNumber", *add_cols]].drop_duplicates(subset=["catalogNumber"])
                master_df = master_df.merge(aux_ded, on="catalogNumber", how="left")

    comp_df = pd.DataFrame()
    for cp in (
        Path(source_run_dir) / "outputs" / "reports" / "empirical_taxon_complexes.csv",
        (Path(parent_dir) / "00_genus_wide" / "02_purified_genus" / "outputs" / "reports" / "empirical_taxon_complexes.csv") if parent_dir else None,
    ):
        if cp is not None and cp.is_file() and cp.stat().st_size > 4:
            comp_df = _read_df(cp)
            break

    quar_frames: List[pd.DataFrame] = []
    if parent_dir is not None and Path(parent_dir).is_dir():
        cand_tqs = list(Path(parent_dir).glob("00_genus_wide/*/data/tables/triage_queue.csv"))
        cand_tqs.extend(Path(parent_dir).glob("*/02_complex_triage/data/tables/triage_queue.csv"))
        for tqp in sorted(set(cand_tqs)):
            qdf = _read_df(tqp)
            if qdf.empty or "taxonomic_treatment_subtype" not in qdf.columns:
                continue
            sub_mask = qdf["taxonomic_treatment_subtype"].fillna("").astype(str).str.strip().isin(NON_TAPH_QUARANTINE_SUBTYPES)
            if sub_mask.any():
                quar_frames.append(qdf.loc[sub_mask].copy())
    quar_df = pd.concat(quar_frames, ignore_index=True) if quar_frames else pd.DataFrame()
    return master_df, comp_df, quar_df


def _sync_triage_queue_and_tier_b(
    *,
    source_run_dir: Path,
    queue_rows: Sequence[Mapping[str, Any]],
    db_path: Optional[Path],
    run_id: str,
    sync_tier_b_db: bool,
) -> Dict[str, int]:
    """Update run-scoped triage_queue.csv and Tier B curation_triage (Tier A vouchers stay immutable)."""
    hi_rows = [r for r in queue_rows if _nz(r.get("annotation_tier")) == "High_Confidence_Annotation_Reassign"]
    if not hi_rows:
        return {"triage_csv_updated": 0, "curation_triage_upserted": 0}
    hi_by_key = {
        (_nz(r.get("catalogNumber")), int(float(r.get("plant_individual_id") or 0))): r
        for r in hi_rows if _nz(r.get("catalogNumber"))
    }
    n_csv = 0
    tq_p = Path(source_run_dir) / "data" / "tables" / "triage_queue.csv"
    if tq_p.is_file() and tq_p.stat().st_size > 4:
        tq = pd.read_csv(tq_p, low_memory=False)
        if not tq.empty and "catalogNumber" in tq.columns:
            pids = tq["plant_individual_id"].fillna(0).astype(int) if "plant_individual_id" in tq.columns else pd.Series(0, index=tq.index)
            recs = tq.to_dict(orient="records")
            for idx_r, rec in enumerate(recs):
                k = (_nz(rec.get("catalogNumber")), int(pids.iloc[idx_r]))
                hit = hi_by_key.get(k) or hi_by_key.get((k[0], 0))
                if hit is not None:
                    rec["recommended_determination"] = _nz(hit.get("formal_or_provisional_name"))
                    rec["followup_annotation_tier"] = "High_Confidence_Annotation_Reassign"
                    rec["followup_annotation_concept_id"] = _nz(hit.get("concept_id"))
                    rec["followup_posterior_prob"] = hit.get("oof_posterior_prob")
                    n_csv += 1
            if n_csv > 0:
                atomic_write_csv_rows(tq_p, list(recs[0].keys()), recs)

    n_db = 0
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
    explicit_concepts: Optional[Sequence[Mapping[str, Any]]] = None,
    explicit_master_df: Optional[pd.DataFrame] = None,
    explicit_quarantine_df: Optional[pd.DataFrame] = None,
    explicit_complex_peers_df: Optional[pd.DataFrame] = None,
    r_exec_fn: Optional[Callable[[Path, Sequence[str]], None]] = None,
) -> Dict[str, Any]:
    """Execute follow-up recruitment, IUCN/GeoJSON exports, key purification, slips, and 300-DPI range maps."""
    ws = Path(workspace_root).resolve()
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = out_dir / "_inputs"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    eff_threads = resolve_max_workers(threads)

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
            source_run_dir=Path(source_run_dir), parent_dir=parent_dir, novel_dir=novel_dir,
        )

    m_csv, c_csv = tmp_dir / "master_for_recruitment.csv", tmp_dir / "delimited_concepts_registry.csv"
    cp_csv, q_in_csv = tmp_dir / "complex_peers.csv", tmp_dir / "non_taph_quarantine.csv"
    master_df.to_csv(m_csv, index=False)
    pd.DataFrame(concepts).to_csv(c_csv, index=False)
    comp_df.to_csv(cp_csv, index=False)
    quar_df.to_csv(q_in_csv, index=False)

    q_out_csv = out_dir / "Delimited_Taxa_Annotation_Queue.csv"
    s_out_csv = out_dir / "Delimited_Taxa_Recruitment_Counts.csv"
    r_driver = tmp_dir / "run_followup_recruit.R"
    r_driver.write_text("\n".join([
        'if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)',
        'source("plantmatics/synthesis/discovery/step07_followup_voucher_recruitment.R")',
        '.rc <- function(p) if (nzchar(p) && file.exists(p) && file.info(p)$size > 4L) utils::read.csv(p, stringsAsFactors = FALSE) else NULL',
        f'm_df <- utils::read.csv({json.dumps(str(m_csv))}, stringsAsFactors = FALSE)',
        f'c_df <- utils::read.csv({json.dumps(str(c_csv))}, stringsAsFactors = FALSE)',
        f'cp_df <- .rc({json.dumps(str(cp_csv))}); qr_df <- .rc({json.dumps(str(q_in_csv))})',
        'res <- run_followup_voucher_recruitment_r(m_df, c_df, complex_peers_df = cp_df, quarantine_df = qr_df, seed = 42L)',
        f'utils::write.csv(res$annotation_queue, {json.dumps(str(q_out_csv))}, row.names = FALSE)',
        f'utils::write.csv(res$concept_summary, {json.dumps(str(s_out_csv))}, row.names = FALSE)',
    ]) + "\n", encoding="utf-8")

    env = {
        **os.environ, "PLANTMATICS_MAX_WORKERS": str(eff_threads),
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
            cmd = [py_bin, str(ws / "plantmatics" / "core" / "runtime" / "r_stage_daemon.py"), "exec", "--socket", eff_sock, "--script", str(script_p), "--cwd", str(ws)]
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

    iucn_rows, iucn_csv, geojson_path = build_iucn_and_geojson_outputs(concepts, master_df, q_rows, out_dir, threads=eff_threads)
    defer_figs = skip_figures or env.get("PLANTMATICS_DEFER_FIGURES") == "1" or env.get("PLANTMATICS_SKIP_FIGURES") == "1"
    if not defer_figs:
        _run_r(ws / "plantmatics" / "figures" / "synth_plates" / "step07_delimited_range_maps.R", ["--stage-dir", str(out_dir)])

    exp_paths = export_keys_slips_and_report(concepts, master_df, q_rows, iucn_rows, out_dir, skip_figures=defer_figs)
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
        "annotation_queue_csv": str(q_out_csv), "iucn_summary_csv": str(iucn_csv),
        "range_geojson": str(geojson_path), "range_map_pngs": png_files,
        **exp_paths, **sync_counts,
    }
    atomic_write_text(out_dir / "followup_recruitment_manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(description="Follow-up parent voucher recruitment and 300-DPI range mapping for delimited taxa.")
    p.add_argument("--source-run", type=Path, required=True, help="Purified source run directory.")
    p.add_argument("--out-dir", type=Path, required=True, help="Output directory for follow-up queue, GIS, and range maps.")
    p.add_argument("--parent-dir", type=Path, default=None, help="Parent monograph or focal run directory.")
    p.add_argument("--novel-dir", type=Path, default=None, help="Phase C2 novel taxa directory.")
    p.add_argument("--db", type=Path, default=None, help="SQLite database path.")
    p.add_argument("-j", "--threads", type=int, default=None, help="Worker thread budget.")
    p.add_argument("--skip-figures", action="store_true", help="Skip 300-DPI PNG range maps and slip sheets.")
    p.add_argument("--no-db-sync", action="store_true", help="Skip Tier B curation_triage upsert.")
    args = p.parse_args(list(argv) if argv is not None else None)
    res = run_followup_recruitment_and_mapping(
        source_run_dir=args.source_run, out_dir=args.out_dir, parent_dir=args.parent_dir,
        novel_dir=args.novel_dir, db_path=args.db, threads=args.threads,
        skip_figures=bool(args.skip_figures), sync_tier_b_db=not bool(args.no_db_sync),
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
