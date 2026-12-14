#!/usr/bin/env python3
"""
plantmatics/pipeline/campaigns/step07_monograph_reassignment_utils.py
=====================================================
Symbiota/SERNEC-ready monograph reassignment ledger compiler, two-wave
barrier-synchronized Phase B monograph orchestrator, and per-species eviction
plus inbound statistics (re-exporting preflight eviction and injection helpers).
"""

from __future__ import annotations

import csv
import sqlite3
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.harvest.intake.harvester import standardize_packera_taxon
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows, open_sqlite_readonly, safe_finite_float
from plantmatics.pipeline.campaigns.step07_monograph_wave_scheduler import (
    execute_flattened_wave_b2,
    is_real_subprocess_run,
    resolve_auto_species_jobs,
    sort_species_lpt,
)
from plantmatics.pipeline.campaigns.step07_preflight_eviction_utils import (
    ALLOWED_TREATMENT_SUBTYPES,
    EVICTED_QUARANTINE_SUBTYPES,
    LEDGER_COLUMNS,
    REJECTED_LEDGER_STATUSES,
    WHOLE_SHEET_QUARANTINE_SUBTYPES,
    _clean_str,
    _fetch_voucher_meta_map,
    _is_falsy,
    _is_truthy,
    inject_passive_reassigned_vouchers,
    resolve_triage_evictions,
)

__all__ = [
    "ALLOWED_TREATMENT_SUBTYPES",
    "EVICTED_QUARANTINE_SUBTYPES",
    "WHOLE_SHEET_QUARANTINE_SUBTYPES",
    "REJECTED_LEDGER_STATUSES",
    "LEDGER_COLUMNS",
    "resolve_triage_evictions",
    "inject_passive_reassigned_vouchers",
    "build_monograph_reassignment_ledger",
    "apply_wave_b1_ledger_evictions",
    "execute_two_wave_phase_b",
    "compute_monograph_eviction_and_inbound_stats",
]


def _load_triage_rows_for_ledger(ws: Path, db_path: Optional[Path], run_id: str) -> Tuple[str, List[Dict[str, Any]]]:
    """Load triage rows for one run ID (thread-safe with per-worker read-only SQLite)."""
    run_dir = ws / "runs" / run_id
    for fname in ("triage_queue_complex_full.csv", "triage_queue.csv"):
        p = run_dir / "data" / "tables" / fname
        if p.is_file() and p.stat().st_size > 0:
            with open(p, "r", encoding="utf-8", newline="") as fh:
                return run_id, list(csv.DictReader(fh))
    if db_path is not None and Path(db_path).is_file():
        try:
            conn = open_sqlite_readonly(Path(db_path), row_factory=sqlite3.Row)
            try:
                from plantmatics.core.db.store.db import fetch_run_scoped_master_view_rows
                try:
                    if rows := fetch_run_scoped_master_view_rows(conn, run_id):
                        return run_id, rows
                except sqlite3.Error:
                    pass
                try:
                    if rows := conn.execute("SELECT * FROM curation_triage WHERE run_id = ?;", (run_id,)).fetchall():
                        return run_id, [dict(r) for r in rows]
                except sqlite3.Error:
                    pass
            finally:
                conn.close()
        except sqlite3.Error:
            pass
    return run_id, []


def build_monograph_reassignment_ledger(
    *,
    ws: Path,
    source_runs: Sequence[str],
    ledger_csv: Path,
    db_path: Optional[Path] = None,
    wave_label: str = "Phase_A",
    prior_ledger_csv: Optional[Path] = None,
    max_workers: Optional[int] = None,
) -> Tuple[Path, List[Dict[str, Any]]]:
    """Compile concordant whole-sheet Misidentification_Reassign ledger with ping-pong and OSR-rejection blocking."""
    clean_runs = list(dict.fromkeys(_clean_str(r) for r in source_runs if _clean_str(r)))
    workers = resolve_max_workers(max_workers) if max_workers is not None else resolve_max_workers()
    if len(clean_runs) > 1 and workers > 1:
        with ThreadPoolExecutor(max_workers=min(workers, len(clean_runs))) as pool:
            loaded = list(pool.map(lambda rid: _load_triage_rows_for_ledger(ws, db_path, rid), clean_runs))
    else:
        loaded = [_load_triage_rows_for_ledger(ws, db_path, rid) for rid in clean_runs]

    entries: Dict[str, Dict[str, Any]] = {}
    if prior_ledger_csv is not None and prior_ledger_csv.is_file() and prior_ledger_csv.stat().st_size > 0:
        with open(prior_ledger_csv, "r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                if cat := _clean_str(row.get("catalogNumber")):
                    entries[cat.upper()] = {col: _clean_str(row.get(col)) for col in LEDGER_COLUMNS}

    blocked_cats: Set[str] = set()
    g1_contra_cats: Set[str] = set()
    verified_pairs: Set[Tuple[str, str]] = set()
    proposed_targets_by_cat: Dict[str, Set[str]] = {}
    for cu, ent in entries.items():
        if ent.get("ledger_status") in REJECTED_LEDGER_STATUSES:
            blocked_cats.add(cu)
        elif rec_e := _clean_str(ent.get("recommended_determination")):
            proposed_targets_by_cat.setdefault(cu, set()).add(rec_e)

    quar_set = {"Mixed_Herbarium_Mount_Quarantine", "Misidentification_Exclude_Ambiguous", "Unsequenced_Intergrade_Quarantine", "Inbound_Reassignment_Rejected"}
    for rid, rows in loaded:
        if not rows:
            continue
        by_cat: Dict[str, List[Dict[str, Any]]] = {}
        for r in rows:
            if cat := _clean_str(r.get("catalogNumber")):
                by_cat.setdefault(cat.upper(), []).append(r)
        for cu in sorted(by_cat.keys()):
            sheet_rows = by_cat[cu]
            subs = [_clean_str(r.get("taxonomic_treatment_subtype")) for r in sheet_rows]
            if any(_is_truthy(r.get("is_type_specimen")) or s in {"Confirmed_Type_Control", "Type_Synonymy_Candidate"} for r, s in zip(sheet_rows, subs)):
                blocked_cats.add(cu)
                continue
            if any(s in quar_set or _is_falsy(r.get("multiramet_sheet_consistent")) for r, s in zip(sheet_rows, subs)):
                blocked_cats.add(cu)
                continue
            if any(_is_truthy(r.get("is_reassigned_inbound")) or _clean_str(r.get("determiner_tier")) == "Reassigned_Passive" for r in sheet_rows):
                active_sp = standardize_packera_taxon(_clean_str(sheet_rows[0].get("species_standardized"))) or _clean_str(sheet_rows[0].get("species_standardized"))
                if all(s in ALLOWED_TREATMENT_SUBTYPES for s in subs if s) and active_sp:
                    verified_pairs.add((cu, active_sp))
                else:
                    blocked_cats.add(cu)
                continue
            if not (subs and all(s == "Misidentification_Reassign" for s in subs)):
                continue
            recs = {standardize_packera_taxon(_clean_str(r.get("recommended_determination"))) or _clean_str(r.get("recommended_determination")) for r in sheet_rows} - {""}
            if len(recs) != 1:
                blocked_cats.add(cu)
                continue
            target_sp, r0 = next(iter(recs)), sheet_rows[0]
            orig_sp = standardize_packera_taxon(_clean_str(r0.get("original_portal_taxon") or r0.get("species_standardized") or r0.get("scientificName"))) or _clean_str(r0.get("species_standardized"))
            if not orig_sp or target_sp == orig_sp:
                continue
            proposed_targets_by_cat.setdefault(cu, set()).add(target_sp)
            if len(proposed_targets_by_cat[cu]) > 1 or (cu in entries and _clean_str(entries[cu].get("original_portal_taxon")) == target_sp):
                blocked_cats.add(cu)
                continue
            bf_raw = _clean_str(r0.get("bf_prior_free_vs_given"))
            bf_v = 999.0 if bf_raw.lower() in {"inf", "+inf", "infinity"} else safe_finite_float(bf_raw)
            p_v = safe_finite_float(r0.get("p_prior_free_target")) or safe_finite_float(r0.get("cda_posterior_prob"))
            det_raw = _clean_str(r0.get("determiner_tier"))
            geno_tier_r = _clean_str(r0.get("geno_linkage_tier") or r0.get("linkage_tier"))
            geno_pred_r = standardize_packera_taxon(_clean_str(r0.get("geno_predicted_taxon"))) or _clean_str(r0.get("geno_predicted_taxon"))
            geno_prob_r = safe_finite_float(r0.get("geno_posterior_prob"))
            g1_contra_gold = (geno_tier_r in {"G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate"} and geno_pred_r == target_sp and geno_prob_r is not None and geno_prob_r >= 0.90)
            if g1_contra_gold:
                g1_contra_cats.add(cu)
            cda_r = standardize_packera_taxon(_clean_str(r0.get("cda_predicted_taxon"))) or _clean_str(r0.get("cda_predicted_taxon"))
            hgb_r = standardize_packera_taxon(_clean_str(r0.get("hgb_predicted_taxon"))) or _clean_str(r0.get("hgb_predicted_taxon"))
            both_morph_confirm_orig = (cda_r == orig_sp and (not hgb_r or hgb_r == orig_sp))
            n_blk_r = safe_finite_float(r0.get("n_concordant_organ_blocks"))
            gold_decisive_bf = (bf_v is not None and bf_v >= 100.0 and (n_blk_r is None or n_blk_r >= 2.0) and not both_morph_confirm_orig)
            if det_raw == "Tier_1_Gold" and not (g1_contra_gold or gold_decisive_bf):
                status_i, ver_i = "Audit_Only_Gold_Conflict", "FALSE"
            elif det_raw == "Tier_1b_Author_Hypothesis" and not g1_contra_gold:
                status_i, ver_i = "Audit_Only_Author_Conflict", "FALSE"
            elif not g1_contra_gold and ((bf_v is not None and bf_v < 10.0) or both_morph_confirm_orig):
                status_i, ver_i = "Rejected_Low_BF_or_Morph_Confirm", "FALSE"
            else:
                status_i, ver_i = "Active_Reassigned", "Pending"
            if cu in entries and entries[cu].get("ledger_status") == "Verified_Inbound":
                continue
            entries[cu] = {
                "catalogNumber": _clean_str(r0.get("catalogNumber")),
                "institutionCode": _clean_str(r0.get("institutionCode")),
                "recordedBy": _clean_str(r0.get("recordedBy")),
                "recordNumber": _clean_str(r0.get("recordNumber")),
                "original_portal_taxon": orig_sp,
                "recommended_determination": target_sp,
                "determiner_tier_raw": det_raw,
                "bf_prior_free_vs_given": f"{bf_v:.3f}" if bf_v is not None else "",
                "p_prior_free_target": f"{p_v:.4f}" if p_v is not None else "",
                "concordant_organ_blocks": _clean_str(r0.get("n_concordant_organ_blocks")),
                "reassignment_source_run_id": rid,
                "reassignment_wave": wave_label,
                "local_osr_verified": ver_i,
                "ledger_status": status_i,
            }

    meta_map = _fetch_voucher_meta_map(db_path, [e["catalogNumber"] for e in entries.values()])
    final_rows: List[Dict[str, Any]] = []
    for cu, ent in entries.items():
        if cu in meta_map:
            m = meta_map[cu]
            for fld in ("institutionCode", "recordedBy", "recordNumber"):
                if not ent.get(fld):
                    ent[fld] = _clean_str(m.get(fld))
            if not ent.get("determiner_tier_raw"):
                ent["determiner_tier_raw"] = _clean_str(m.get("determiner_tier"))
        if ent.get("determiner_tier_raw") == "Tier_1_Gold" and ent.get("ledger_status") == "Active_Reassigned" and cu not in g1_contra_cats:
            ent_bf = safe_finite_float(ent.get("bf_prior_free_vs_given"))
            ent_blk = safe_finite_float(ent.get("concordant_organ_blocks"))
            if not (ent_bf is not None and ent_bf >= 100.0 and (ent_blk is None or ent_blk >= 2.0)):
                ent["local_osr_verified"], ent["ledger_status"] = "FALSE", "Audit_Only_Gold_Conflict"
        elif ent.get("determiner_tier_raw") == "Tier_1b_Author_Hypothesis" and ent.get("ledger_status") == "Active_Reassigned":
            ent["local_osr_verified"], ent["ledger_status"] = "FALSE", "Audit_Only_Author_Conflict"
        if cu in blocked_cats and ent.get("ledger_status") not in {"Audit_Only_Gold_Conflict", "Audit_Only_Author_Conflict", "Rejected_Low_BF_or_Morph_Confirm"}:
            ent["local_osr_verified"], ent["ledger_status"] = "FALSE", "Rejected_Cycle_or_OSR"
        elif (cu, ent.get("recommended_determination", "")) in verified_pairs and ent.get("ledger_status") not in REJECTED_LEDGER_STATUSES:
            ent["local_osr_verified"], ent["ledger_status"] = "TRUE", "Verified_Inbound"
        elif not ent.get("ledger_status"):
            ent["ledger_status"] = "Active_Reassigned"
        final_rows.append(ent)

    final_rows.sort(key=lambda r: (r["recommended_determination"], r["original_portal_taxon"], r["catalogNumber"]))
    atomic_write_csv_rows(ledger_csv, LEDGER_COLUMNS, final_rows)
    return ledger_csv, final_rows


def apply_wave_b1_ledger_evictions(df: Any, parent_dir: Optional[Path]) -> Any:
    """Propagate post-Wave-B1 ledger reassignments and complex-triage quarantines into a master dataframe."""
    if df is None or getattr(df, "empty", True) or "catalogNumber" not in df.columns or parent_dir is None:
        return df
    p_dir = Path(parent_dir)
    ledger_p = p_dir / "00_genus_wide" / "monograph_reassignment_ledger.csv"
    reass_map: Dict[str, Tuple[str, str]] = {}
    if ledger_p.is_file() and ledger_p.stat().st_size > 4:
        with open(ledger_p, "r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                st = _clean_str(row.get("ledger_status"))
                cu = _clean_str(row.get("catalogNumber")).upper()
                orig = standardize_packera_taxon(_clean_str(row.get("original_portal_taxon"))) or _clean_str(row.get("original_portal_taxon"))
                rec = standardize_packera_taxon(_clean_str(row.get("recommended_determination"))) or _clean_str(row.get("recommended_determination"))
                if cu and rec and st not in REJECTED_LEDGER_STATUSES and rec != orig:
                    reass_map[cu] = (orig, rec)
    quar_map: Dict[str, str] = {}
    for tqp in sorted(p_dir.glob("*/02_complex_triage/data/tables/triage_queue.csv")):
        if not tqp.is_file() or tqp.stat().st_size <= 4:
            continue
        with open(tqp, "r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                sub = _clean_str(row.get("taxonomic_treatment_subtype"))
                cu = _clean_str(row.get("catalogNumber")).upper()
                if cu and sub in {"Misidentification_Exclude_Ambiguous", "Audit_Only_Gold_Conflict", "Mixed_Herbarium_Mount_Quarantine"}:
                    quar_map[cu] = sub
    if not reass_map and not quar_map:
        return df
    out = df.copy()
    cat_u = out["catalogNumber"].fillna("").astype(str).str.strip().str.upper()
    sp_s = out["species_standardized"].fillna("").astype(str).str.strip() if "species_standardized" in out.columns else None
    cs_s = out["concept_synonymy_status"].fillna("").astype(str).str.strip() if "concept_synonymy_status" in out.columns else None
    is_nov = (cs_s == "Putative_Novel_Query") if cs_s is not None else False
    if sp_s is not None:
        is_nov = is_nov | (sp_s == "Packera sp. nov.")
    if "taxonomic_treatment_subtype" not in out.columns:
        out["taxonomic_treatment_subtype"] = "Confirmed_Species"
    if reass_map:
        hit_r = cat_u.isin(reass_map) & (~is_nov)
        if bool(hit_r.any()):
            recs_r = cat_u.map(lambda k: reass_map[k][1] if k in reass_map else "")
            origs_r = cat_u.map(lambda k: reass_map[k][0] if k in reass_map else "")
            stale_m = hit_r & ((sp_s == origs_r) if sp_s is not None else True)
            if bool(stale_m.any()):
                out.loc[stale_m, "species_standardized"] = recs_r[stale_m]
                out.loc[stale_m, "taxonomic_treatment_subtype"] = "Misidentification_Reassign"
                if "recommended_determination" in out.columns:
                    out.loc[stale_m, "recommended_determination"] = recs_r[stale_m]
    if quar_map:
        hit_q = cat_u.isin(quar_map) & (~is_nov) & (~cat_u.isin(reass_map))
        if bool(hit_q.any()):
            out.loc[hit_q, "taxonomic_treatment_subtype"] = cat_u[hit_q].map(quar_map)
    return out


def execute_two_wave_phase_b(
    *,
    ws: Path,
    run_script: Path,
    parent_run_id: str,
    g1_eff: str,
    g2: str,
    qualifying: List[Tuple[str, int]],
    args: Any,
    ro_db_file: Path,
    eff_threads: int,
    statuses: Dict[str, str],
    slugify_fn: Callable[[str], str],
    species_cmds_fn: Callable[..., List[Tuple[str, str, List[str]]]],
    run_batch_fn: Callable[..., int],
    discover_all_fn: Callable[[], List[Tuple[str, int]]],
    extra_env: Optional[Dict[str, str]] = None,
) -> Tuple[int, List[Tuple[str, int]], Path]:
    """Run LPT Wave B1 (02_complex_triage) -> Barrier Ledger + Rare-Species Rescue -> Flattened LPT Wave B2 (03..06)."""
    ledger_csv = ws / "runs" / parent_run_id / "00_genus_wide" / "monograph_reassignment_ledger.csv"
    if not args.summarize_only:
        build_monograph_reassignment_ledger(
            ws=ws, source_runs=[g1_eff, g2], ledger_csv=ledger_csv, db_path=ro_db_file,
            wave_label="Phase_A", max_workers=eff_threads,
        )
    sp_jobs = resolve_auto_species_jobs(getattr(args, "species_jobs", 0), eff_threads, max(1, len(qualifying)))
    real_proc = is_real_subprocess_run()

    def _dispatch_wave_b1(sp_items: Sequence[Tuple[str, int]], ledger_arg: Optional[str]) -> int:
        sp_list = [sp for sp, _ in sort_species_lpt(sp_items)]
        n_conc = min(sp_jobs, len(sp_list)) if (sp_jobs > 1 and len(sp_list) > 1) else 1
        t_sub = max(1, eff_threads // n_conc) if n_conc > 1 else args.threads

        def _one(sp_name: str) -> Tuple[int, Dict[str, str]]:
            sp_pref = f"{parent_run_id}/{slugify_fn(sp_name)}/"
            disc_eff = g2 or g1_eff
            all_c = species_cmds_fn(
                run_script, sp_name, sp_pref, disc_eff, args, t_sub,
                reassigned_from=ledger_arg, extra_triage_sources=(g1_eff, g2),
            )
            sel = [c for c in all_c if c[0] == "Stage_2_Complex_Triage"]
            env_x: Dict[str, str] = dict(extra_env or {})
            env_x["PLANTMATICS_STAGE2_UNIFORM_PRIOR"] = "1"
            if n_conc > 1:
                env_x.update({
                    "PLANTMATICS_NO_LATEST_SYMLINK": "1",
                    "PLANTMATICS_OUTER_STAGE_JOBS": str(n_conc),
                    "PLANTMATICS_MAX_WORKERS": str(t_sub),
                    "OMP_NUM_THREADS": "1",
                    "OPENBLAS_NUM_THREADS": "1",
                    "MKL_NUM_THREADS": "1",
                    "VECLIB_MAXIMUM_THREADS": "1",
                    "RCPP_PARALLEL_NUM_THREADS": "1",
                })
            st_m: Dict[str, str] = {}
            return run_batch_fn(ws, sp_name, sel, args, st_m, env_x or None), st_m

        if real_proc and n_conc > 1:
            with ThreadPoolExecutor(max_workers=n_conc) as ex:
                res_list = list(ex.map(_one, sp_list))
        else:
            res_list = [_one(sp) for sp in sp_list]
        for rc_w, st_m in res_list:
            statuses.update(st_m)
            if rc_w != 0:
                return rc_w
        return 0

    l_arg_b1 = str(ledger_csv) if (ledger_csv.is_file() and ledger_csv.stat().st_size > 0) else None
    rc_b1 = _dispatch_wave_b1(qualifying, l_arg_b1)
    if rc_b1 != 0:
        return rc_b1, qualifying, ledger_csv

    b1_runs = [f"{parent_run_id}/{slugify_fn(sp)}/02_complex_triage" for sp, _ in qualifying]
    _, ledger_rows = build_monograph_reassignment_ledger(
        ws=ws, source_runs=[g1_eff, g2, *b1_runs], ledger_csv=ledger_csv, db_path=ro_db_file,
        wave_label="Wave_B1_Barrier", prior_ledger_csv=ledger_csv if ledger_csv.is_file() else None,
        max_workers=eff_threads,
    )

    if not args.summarize_only:
        in_counts: Dict[str, int] = {}
        for lr in ledger_rows:
            if lr.get("ledger_status") not in REJECTED_LEDGER_STATUSES and (tgt := _clean_str(lr.get("recommended_determination"))):
                in_counts[tgt] = in_counts.get(tgt, 0) + 1
        cur_set = {sp for sp, _ in qualifying}
        rescued = [
            (sp_cand, nat_n + in_counts.get(sp_cand, 0))
            for sp_cand, nat_n in discover_all_fn()
            if sp_cand not in cur_set and (nat_n + in_counts.get(sp_cand, 0)) >= int(args.min_vouchers)
        ]
        if rescued:
            rc_res = _dispatch_wave_b1(rescued, str(ledger_csv))
            if rc_res != 0:
                return rc_res, qualifying, ledger_csv
            qualifying = sorted(list(qualifying) + rescued, key=lambda kv: kv[0])
            b1_runs = [f"{parent_run_id}/{slugify_fn(sp)}/02_complex_triage" for sp, _ in qualifying]
            build_monograph_reassignment_ledger(
                ws=ws, source_runs=[g1_eff, g2, *b1_runs], ledger_csv=ledger_csv, db_path=ro_db_file,
                wave_label="Wave_B1_Barrier_Rescued", prior_ledger_csv=ledger_csv, max_workers=eff_threads,
            )

    l_arg_b2 = str(ledger_csv) if (ledger_csv.is_file() and ledger_csv.stat().st_size > 0) else None
    rc_b2 = execute_flattened_wave_b2(
        ws=ws, run_script=run_script, parent_run_id=parent_run_id, g1_eff=g1_eff, g2=g2,
        qualifying=qualifying, args=args, eff_threads=eff_threads, sp_jobs=sp_jobs,
        statuses=statuses, slugify_fn=slugify_fn, species_cmds_fn=species_cmds_fn,
        run_batch_fn=run_batch_fn, ledger_arg=l_arg_b2, extra_env=extra_env,
    )
    if rc_b2 == 0 and not args.summarize_only and ledger_csv.is_file():
        b2_runs = [f"{parent_run_id}/{slugify_fn(sp)}/03_intraspecific_clean" for sp, _ in qualifying]
        build_monograph_reassignment_ledger(
            ws=ws, source_runs=b2_runs, ledger_csv=ledger_csv, db_path=ro_db_file,
            wave_label="Wave_B2_Verified", prior_ledger_csv=ledger_csv, max_workers=eff_threads,
        )
    return rc_b2, qualifying, ledger_csv


def compute_monograph_eviction_and_inbound_stats(
    ws: Path, parent_run_id: str, sp: str, g1_eff: str, g2: str, r2: str, r3: str, db_path: Optional[Path] = None
) -> Dict[str, int]:
    """Compute Phase A evicted, Stage 2 evicted, ambiguous quarantined, and verified inbound counts for Master CSV."""
    sp_std = standardize_packera_taxon(sp) or sp
    ambig_subs = {"Misidentification_Exclude_Ambiguous", "Unsequenced_Intergrade_Quarantine", "Mixed_Herbarium_Mount_Quarantine"}
    pa_cats: Set[str] = set()
    s2_cats: Set[str] = set()
    amb_cats: Set[str] = set()
    inb_cats: Set[str] = set()
    for rid, target_set in ((g1_eff, pa_cats), (g2, pa_cats), (r2, s2_cats)):
        if not rid:
            continue
        _, rows = _load_triage_rows_for_ledger(ws, db_path, rid)
        for r in rows:
            if (standardize_packera_taxon(_clean_str(r.get("species_standardized") or r.get("scientificName"))) or "") != sp_std:
                continue
            sub, cat = _clean_str(r.get("taxonomic_treatment_subtype")), _clean_str(r.get("catalogNumber")).upper()
            if not cat:
                continue
            if sub in EVICTED_QUARANTINE_SUBTYPES:
                target_set.add(cat)
            if sub in ambig_subs:
                amb_cats.add(cat)
    if r3:
        _, rows3 = _load_triage_rows_for_ledger(ws, db_path, r3)
        for r in rows3:
            if _is_truthy(r.get("is_reassigned_inbound")) or _clean_str(r.get("determiner_tier")) == "Reassigned_Passive":
                if cat := _clean_str(r.get("catalogNumber")).upper():
                    inb_cats.add(cat)
    return {
        "n_phase_a_evicted": len(pa_cats),
        "n_stage2_evicted": len(s2_cats),
        "n_ambiguous_quarantined": len(amb_cats),
        "n_inbound_reassigned": len(inb_cats),
    }
