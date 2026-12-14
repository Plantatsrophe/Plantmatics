#!/usr/bin/env python3
"""
plantmatics/pipeline/campaigns/step07_preflight_eviction_utils.py
===================================================
Unified Step 07 quarantine eviction resolver and passive inbound voucher
injector for run_pipeline.sh preflight subsetting.
"""

from __future__ import annotations

import csv
import math
import sqlite3
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_canonical_run_id
from plantmatics.harvest.intake.harvester import standardize_packera_taxon
from plantmatics.core.runtime.io_utils import open_sqlite_readonly, safe_finite_float

ALLOWED_TREATMENT_SUBTYPES: Set[str] = {
    "Confirmed_Species",
    "Confirmed_Type_Control",
    "Type_Synonymy_Candidate",
    "Hybrid_Introgressant",
    "Subspecies_Ecotype",
    "Ecophenotypic_Plasticity",
    "Putative_Cryptic_Species",
    "Candidate_Novel_Species_CCS",
    "Unconfirmed_Candidate_Species_UCS",
    "Conspecific_Morphological_Match",
}

EVICTED_QUARANTINE_SUBTYPES: Set[str] = {
    "Misidentification_Reassign",
    "Misidentification_Severe",
    "Misidentification_Exclude_Ambiguous",
    "Audit_Only_Gold_Conflict",
    "Unsequenced_Intergrade_Quarantine",
    "Mixed_Herbarium_Mount_Quarantine",
    "Inbound_Reassignment_Rejected",
}

WHOLE_SHEET_QUARANTINE_SUBTYPES: Set[str] = {
    "Mixed_Herbarium_Mount_Quarantine",
}

REJECTED_LEDGER_STATUSES: Set[str] = {
    "Rejected_Cycle_or_OSR",
    "Rejected_Low_BF_or_Morph_Confirm",
    "Audit_Only_Gold_Conflict",
    "Audit_Only_Author_Conflict",
    "Rejected",
    "Blocked",
    "Quarantined",
}

LEDGER_COLUMNS: Tuple[str, ...] = (
    "catalogNumber",
    "institutionCode",
    "recordedBy",
    "recordNumber",
    "original_portal_taxon",
    "recommended_determination",
    "determiner_tier_raw",
    "bf_prior_free_vs_given",
    "p_prior_free_target",
    "concordant_organ_blocks",
    "reassignment_source_run_id",
    "reassignment_wave",
    "local_osr_verified",
    "ledger_status",
)

NA_TOKENS: Set[str] = {"", "NA", "NAN", "NONE", "NULL"}

from plantmatics.core.runtime.io_utils import clean_scalar_text as _clean_str


def _norm_pid(val: Any) -> int:
    s = _clean_str(val)
    if not s:
        return 0
    try:
        return int(float(s))
    except (TypeError, ValueError):
        return 0


def _is_truthy(val: Any) -> bool:
    return _clean_str(val).upper() in {"1", "TRUE", "T", "YES"}


def _is_falsy(val: Any) -> bool:
    return _clean_str(val).upper() in {"0", "FALSE", "F", "NO"}


def _is_evicted_subtype(sub: str) -> bool:
    s = _clean_str(sub)
    return bool(s) and (s in EVICTED_QUARANTINE_SUBTYPES or s not in ALLOWED_TREATMENT_SUBTYPES)


def _fetch_voucher_meta_map(db_path: Optional[Path], cats: Iterable[str]) -> Dict[str, Dict[str, Any]]:
    """Read-only lookup of Tier-A vouchers metadata without mutating the database."""
    cat_list = sorted({c for c in cats if c})
    if not cat_list or db_path is None or not Path(db_path).is_file():
        return {}
    out: Dict[str, Dict[str, Any]] = {}
    try:
        conn = open_sqlite_readonly(Path(db_path), row_factory=sqlite3.Row)
        try:
            for i in range(0, len(cat_list), 400):
                chunk = cat_list[i:i + 400]
                ph = ",".join("?" for _ in chunk)
                for r in conn.execute(f"SELECT * FROM vouchers WHERE catalogNumber IN ({ph});", tuple(chunk)).fetchall():
                    d = dict(r)
                    if c_k := _clean_str(d.get("catalogNumber")):
                        out[c_k.upper()] = d
        finally:
            conn.close()
    except sqlite3.Error:
        return {}
    return out


def resolve_triage_evictions(
    *,
    triage_source_raw: str,
    run_dir: Path,
    root_data: Path,
    target_db_path: str,
    non_demo_pf: bool,
    self_run_id: str = "",
) -> Tuple[Set[str], Set[Tuple[str, int]], Set[str], int, List[Path]]:
    """Resolve full-sheet and ramet-level evictions across SQLite and CSV triage runs without a 0.85 gate."""
    tokens = [t.strip() for t in (triage_source_raw or "ALL").split(",") if t.strip()] or ["ALL"]
    triaged_pids_by_cat: Dict[str, Set[int]] = {}
    misid_pids_by_cat: Dict[str, Set[int]] = {}
    whole_sheet_cats: Set[str] = set()
    rejected_inbound_cats: Set[str] = set()
    flagged_ramets: Set[Tuple[str, int]] = set()
    db_run_count = 0

    def _record_row(cat_raw: Any, pid_raw: Any, sub_raw: Any) -> None:
        cs = _clean_str(cat_raw)
        if not cs:
            return
        pi, ss = _norm_pid(pid_raw), _clean_str(sub_raw)
        triaged_pids_by_cat.setdefault(cs, set()).add(pi)
        if ss in {"Inbound_Reassignment_Rejected", "Mixed_Herbarium_Mount_Quarantine"}:
            rejected_inbound_cats.add(cs.upper())
        if ss in WHOLE_SHEET_QUARANTINE_SUBTYPES:
            whole_sheet_cats.add(cs)
        if _is_evicted_subtype(ss):
            misid_pids_by_cat.setdefault(cs, set()).add(pi)
            flagged_ramets.add((cs, pi))

    if non_demo_pf and target_db_path and Path(target_db_path).is_file():
        try:
            conn = open_sqlite_readonly(Path(target_db_path))
            try:
                tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
                if "curation_triage" in tbls:
                    cols = {r[1] for r in conn.execute("PRAGMA table_info(curation_triage)").fetchall()}
                    if {"run_id", "catalogNumber", "taxonomic_treatment_subtype"}.issubset(cols):
                        all_rids = [_clean_str(r[0]) for r in conn.execute("SELECT DISTINCT run_id FROM curation_triage").fetchall() if _clean_str(r[0])]
                        is_all = any(t.upper() in ("ALL", "*") for t in tokens)
                        tok_cands: Set[str] = set()
                        single_cands: Set[str] = set()
                        if not is_all:
                            for tok in tokens:
                                tp = Path(tok)
                                base_tok = str(tp.parents[2]) if (tp.name == "triage_queue.csv" and len(tp.parts) >= 4) else tok
                                tn = resolve_canonical_run_id(explicit_run_id=base_tok, workspace_root=root_data.parent) or base_tok.strip().rstrip("/")
                                if tn:
                                    tok_cands.add(tn)
                                    if "/" not in tn and "\\" not in tn:
                                        single_cands.add(tn)
                        matched_rids = [
                            rid for rid in all_rids
                            if not (self_run_id and (rid == self_run_id or rid.startswith(self_run_id + "/")))
                            and (is_all or any(rid == tc or rid.startswith(tc + "/") for tc in tok_cands) or any(rid == sc or rid.endswith("/" + sc) for sc in single_cands))
                        ]
                        db_run_count = len(matched_rids)
                        if matched_rids:
                            pid_expr = "COALESCE(plant_individual_id, 0)" if "plant_individual_id" in cols else "0"
                            ph = ",".join("?" for _ in matched_rids)
                            for c_r, p_r, s_r in conn.execute(
                                f"SELECT catalogNumber, {pid_expr}, taxonomic_treatment_subtype FROM curation_triage WHERE run_id IN ({ph})",
                                tuple(matched_rids),
                            ).fetchall():
                                _record_row(c_r, p_r, s_r)
            finally:
                conn.close()
        except sqlite3.Error:
            db_run_count = 0

    runs_candidates = [root_data.parent / "runs", Path.cwd() / "runs", run_dir.parent]
    runs_base = next(
        (rc for rc in runs_candidates if rc.is_dir() and any(rc.glob("**/data/tables/triage_queue.csv"))),
        next((rc for rc in runs_candidates if rc.is_dir()), run_dir.parent),
    )
    triage_files: List[Path] = []
    seen_resolved: Set[Path] = set()
    self_triage = (run_dir / "data" / "tables" / "triage_queue.csv").resolve()

    for tok in tokens:
        if tok.upper() in ("ALL", "*"):
            for p in sorted(runs_base.glob("**/data/tables/triage_queue.csv")):
                rp = p.resolve()
                if rp != self_triage and rp not in seen_resolved and p.is_file() and p.stat().st_size > 0:
                    seen_resolved.add(rp)
                    triage_files.append(p)
        else:
            tok_norm = resolve_canonical_run_id(explicit_run_id=tok, workspace_root=root_data.parent)
            cand_paths = [
                Path(tok),
                Path(tok) / "data" / "tables" / "triage_queue.csv",
                runs_base / tok / "data" / "tables" / "triage_queue.csv",
                root_data.parent / "runs" / tok / "data" / "tables" / "triage_queue.csv",
                Path.cwd() / "runs" / tok / "data" / "tables" / "triage_queue.csv",
            ]
            if tok_norm and tok_norm != tok:
                cand_paths.extend([
                    runs_base / tok_norm / "data" / "tables" / "triage_queue.csv",
                    root_data.parent / "runs" / tok_norm / "data" / "tables" / "triage_queue.csv",
                    Path.cwd() / "runs" / tok_norm / "data" / "tables" / "triage_queue.csv",
                ])
            matched = next((cp for cp in cand_paths if cp.is_file() and cp.stat().st_size > 0), None)
            if matched is None and db_run_count == 0:
                raise FileNotFoundError(
                    f"--triage-source {tok!r} could not be resolved to a SQLite curation_triage run or triage_queue.csv file."
                )
            if matched is not None and (rp := matched.resolve()) not in seen_resolved:
                seen_resolved.add(rp)
                triage_files.append(matched)

    if db_run_count == 0 and not triage_files:
        raise FileNotFoundError(
            f"--exclude-misidentified requested (triage_source={triage_source_raw!r}), "
            "but no SQLite curation_triage rows or runs/*/data/tables/triage_queue.csv files were found."
        )

    for tf in triage_files:
        tdf = pd.read_csv(tf, low_memory=False)
        if "taxonomic_treatment_subtype" not in tdf.columns or "catalogNumber" not in tdf.columns:
            raise ValueError(f"Triage report {tf} is missing required columns (catalogNumber, taxonomic_treatment_subtype).")
        pids = tdf["plant_individual_id"].tolist() if "plant_individual_id" in tdf.columns else [0] * len(tdf)
        for c_val, p_val, s_val in zip(tdf["catalogNumber"], pids, tdf["taxonomic_treatment_subtype"]):
            _record_row(c_val, p_val, s_val)

    misidentified_cats: Set[str] = set(whole_sheet_cats)
    for c_val, flagged_pids in misid_pids_by_cat.items():
        if flagged_pids and not (triaged_pids_by_cat.get(c_val, set()) - flagged_pids):
            misidentified_cats.add(c_val)
    for c_val in whole_sheet_cats:
        for pi in triaged_pids_by_cat.get(c_val, {0}):
            flagged_ramets.add((c_val, pi))

    return misidentified_cats, flagged_ramets, rejected_inbound_cats, db_run_count, triage_files


def _resolve_reassigned_sources(reassigned_from: str, workspace_root: Optional[Path]) -> List[Path]:
    out: List[Path] = []
    seen: Set[Path] = set()
    ws = workspace_root or Path.cwd()
    for tok in [t.strip() for t in (reassigned_from or "").split(",") if t.strip()]:
        p_tok = Path(tok)
        cands = [
            p_tok,
            p_tok / "monograph_reassignment_ledger.csv",
            p_tok / "00_genus_wide" / "monograph_reassignment_ledger.csv",
            p_tok / "data" / "tables" / "triage_queue.csv",
            ws / "runs" / tok / "00_genus_wide" / "monograph_reassignment_ledger.csv",
            ws / "runs" / tok / "monograph_reassignment_ledger.csv",
            ws / "runs" / tok / "data" / "tables" / "triage_queue.csv",
        ]
        hit = next((c for c in cands if c.is_file() and c.stat().st_size > 0), None)
        if hit is not None and (rp := hit.resolve()) not in seen:
            seen.add(rp)
            out.append(hit)
    return out


def inject_passive_reassigned_vouchers(
    df: pd.DataFrame,
    *,
    focal_taxon: str,
    reassigned_from: str,
    db_path: Optional[Path] = None,
    workspace_root: Optional[Path] = None,
    root_data: Optional[Path] = None,
    rejected_cats_up: Optional[Set[str]] = None,
) -> Tuple[pd.DataFrame, int, Set[str]]:
    """Inject verified inbound reassigned vouchers as Reassigned_Passive (authority_weight=0) without mutating Tier-A."""
    for col, dflt in (
        ("original_portal_taxon", ""),
        ("reassignment_source_run_id", ""),
        ("reassignment_confidence", float("nan")),
        ("is_reassigned_inbound", 0),
    ):
        if col not in df.columns:
            df[col] = dflt
    focal_std = standardize_packera_taxon(focal_taxon) if focal_taxon else ""
    if not focal_std or not _clean_str(reassigned_from):
        return df, 0, set()

    src_files = _resolve_reassigned_sources(reassigned_from, workspace_root)
    if not src_files:
        return df, 0, set()

    existing_up = set(df["catalogNumber"].astype(str).str.strip().str.upper()) if "catalogNumber" in df.columns else set()
    rej_up = {c.upper() for c in (rejected_cats_up or set())}
    chosen: Dict[str, Dict[str, Any]] = {}
    for sf in src_files:
        with open(sf, "r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                cat = _clean_str(row.get("catalogNumber"))
                if not cat:
                    continue
                cu = cat.upper()
                if cu in existing_up or cu in rej_up or _clean_str(row.get("ledger_status")) in REJECTED_LEDGER_STATUSES:
                    continue
                sub = _clean_str(row.get("taxonomic_treatment_subtype"))
                if sub and sub != "Misidentification_Reassign":
                    continue
                if standardize_packera_taxon(_clean_str(row.get("recommended_determination"))) == focal_std:
                    chosen[cu] = row

    if not chosen:
        return df, 0, set()

    meta_map = _fetch_voucher_meta_map(db_path, [r["catalogNumber"] for r in chosen.values()])
    if root_data is not None and len(meta_map) < len(chosen):
        root_csv = root_data / "tables" / "curated_vouchers.csv"
        if root_csv.is_file() and root_csv.stat().st_size > 0:
            rdf = pd.read_csv(root_csv, low_memory=False)
            if "catalogNumber" in rdf.columns:
                for _, rr in rdf.iterrows():
                    cu_r = _clean_str(rr.get("catalogNumber")).upper()
                    if cu_r in chosen and cu_r not in meta_map:
                        meta_map[cu_r] = rr.to_dict()

    add_rows: List[Dict[str, Any]] = []
    for cu in sorted(chosen.keys()):
        lrow, base = chosen[cu], dict(meta_map.get(cu, {}))
        cat = _clean_str(lrow.get("catalogNumber"))
        orig_sp = _clean_str(lrow.get("original_portal_taxon")) or _clean_str(base.get("species_standardized")) or _clean_str(base.get("scientificName"))
        conf_v = safe_finite_float(lrow.get("p_prior_free_target"))
        if conf_v is None:
            conf_v = safe_finite_float(lrow.get("bf_prior_free_vs_given"))
        base.update({
            "catalogNumber": cat,
            "species_standardized": focal_std,
            "scientificName": base.get("scientificName") or focal_std,
            "determiner_tier": "Reassigned_Passive",
            "authority_weight": 0.0,
            "is_type_specimen": False,
            "original_portal_taxon": orig_sp,
            "reassignment_source_run_id": _clean_str(lrow.get("reassignment_source_run_id")),
            "reassignment_confidence": conf_v if conf_v is not None else float("nan"),
            "is_reassigned_inbound": 1,
        })
        for fld in ("institutionCode", "recordedBy", "recordNumber"):
            if not _clean_str(base.get(fld)) and _clean_str(lrow.get(fld)):
                base[fld] = _clean_str(lrow.get(fld))
        add_rows.append(base)

    return pd.concat([df, pd.DataFrame(add_rows)], ignore_index=True), len(add_rows), set(chosen.keys())
