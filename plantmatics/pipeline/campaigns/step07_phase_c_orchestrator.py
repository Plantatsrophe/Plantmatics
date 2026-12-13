#!/usr/bin/env python3
"""
plantmatics/pipeline/campaigns/step07_phase_c_orchestrator.py
===============================================
Non-blocking Phase A3 authority dispatch, parallel Low-N regional endemic and
nothotaxon dossiers (`1 <= n < min_vouchers`), and Phase C1/C2 orchestration
(`07_orphan_and_swarm_discovery` -> `08_novel_taxa_evaluation`).
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import threading
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple

import pandas as pd

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.harvest.intake.harvester import standardize_packera_taxon
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows, atomic_write_text
from plantmatics.harvest.curation.step01_novel_query_utils import NOVEL_CONCEPT_STATUS, NOVEL_SPECIES_LABEL
from plantmatics.pipeline.campaigns.step07_monograph_wave_scheduler import is_real_subprocess_run, sort_species_lpt

KNOWN_NOTHOTAXA_CANON: frozenset[str] = frozenset({
    "Packera memmingeri",
    "Packera ×memmingeri",
    "Packera x memmingeri",
})

NATIVE_PIN_ENV: Dict[str, str] = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "RCPP_PARALLEL_NUM_THREADS": "1",
}


def is_named_nothotaxon(taxon: str) -> bool:
    clean = str(taxon or "").strip()
    std = standardize_packera_taxon(clean) or clean
    return ("×" in clean) or (" x " in clean.lower()) or (std in KNOWN_NOTHOTAXA_CANON)


def launch_phase_a3_background(
    *,
    ws: Path,
    g3_cmd: Optional[Tuple[str, str, List[str]]],
    args: Any,
    statuses: Dict[str, str],
    run_batch_fn: Callable[..., int],
    phase_env: Optional[Mapping[str, str]],
    a3_threads: int,
) -> Optional[Tuple[threading.Thread, List[Tuple[int, Dict[str, str]]], List[BaseException]]]:
    """Launch Phase A3 (`03_gold_thin_audit`, 0 km pure Gold+Type authority) asynchronously."""
    if g3_cmd is None or bool(getattr(args, "summarize_only", False)):
        if g3_cmd is not None:
            statuses[g3_cmd[1]] = "summarize_only"
        return None
    lbl, rid, raw_cmd = g3_cmd
    cmd = list(raw_cmd)
    t_eff = max(1, int(a3_threads))
    if "--threads" in cmd:
        idx = cmd.index("--threads")
        if idx + 1 < len(cmd):
            cmd[idx + 1] = str(t_eff)
    else:
        cmd.extend(["--threads", str(t_eff)])
    env_a3 = dict(phase_env or {})
    env_a3.update({
        **NATIVE_PIN_ENV,
        "PLANTMATICS_NO_LATEST_SYMLINK": "1",
        "PLANTMATICS_SKIP_SDM_PROJECTION": "1",
        "PLANTMATICS_MAX_WORKERS": str(t_eff),
    })

    def _run_a3() -> Tuple[int, Dict[str, str]]:
        st_m: Dict[str, str] = {}
        rc_a3 = run_batch_fn(ws, "", [(lbl, rid, cmd)], args, st_m, env_a3)
        return rc_a3, st_m

    if is_real_subprocess_run():
        res_box: List[Tuple[int, Dict[str, str]]] = []
        err_box: List[BaseException] = []

        def _worker() -> None:
            try:
                res_box.append(_run_a3())
            except BaseException as exc:
                err_box.append(exc)

        th = threading.Thread(target=_worker, name="phase_a3_gold_audit", daemon=False)
        th.start()
        return th, res_box, err_box
    rc_sync, st_sync = _run_a3()
    statuses.update(st_sync)
    if rc_sync != 0:
        statuses[rid] = f"failed_{rc_sync}"
    return None


def join_phase_a3_background(
    handle: Optional[Tuple[threading.Thread, List[Tuple[int, Dict[str, str]]], List[BaseException]]],
    statuses: Dict[str, str],
) -> int:
    """Wait for background Phase A3 audit to finish and merge its status cleanly."""
    if handle is None:
        return 0
    th, res_box, err_box = handle
    th.join()
    if err_box:
        raise err_box[0]
    if not res_box:
        return 0
    rc_a3, st_m = res_box[0]
    statuses.update(st_m)
    return int(rc_a3)


def discover_low_n_regional_taxa(
    all_taxa: Sequence[Tuple[str, int]],
    qualifying: Sequence[Tuple[str, int]],
    min_vouchers: int,
) -> List[Tuple[str, int]]:
    """Return accepted regional endemics and named nothotaxa with `1 <= n < min_vouchers`."""
    qual_set: Set[str] = {str(sp) for sp, _ in qualifying}
    out = [
        (str(sp), int(cnt))
        for sp, cnt in all_taxa
        if str(sp) not in qual_set and 1 <= int(cnt) < int(min_vouchers)
    ]
    return sorted(out, key=lambda kv: (-kv[1], kv[0]))


def execute_low_n_endemic_dossiers(
    *,
    ws: Path,
    run_script: Path,
    parent_run_id: str,
    g1_eff: str,
    g2: str,
    low_n_taxa: Sequence[Tuple[str, int]],
    args: Any,
    eff_threads: int,
    statuses: Dict[str, str],
    slugify_fn: Callable[[str], str],
    species_cmds_fn: Callable[..., List[Tuple[str, str, List[str]]]],
    run_batch_fn: Callable[..., int],
    ledger_csv: Path,
    extra_env: Optional[Mapping[str, str]] = None,
) -> int:
    """Run parallel Stage 2 boundary checks for `1 <= n < min_vouchers` taxa (skipping K >= 2 sweeps)."""
    if not low_n_taxa:
        return 0
    ordered = sort_species_lpt(low_n_taxa)
    disc_eff = g2 or g1_eff
    l_arg = str(ledger_csv) if (ledger_csv.is_file() and ledger_csv.stat().st_size > 0) else None
    if bool(getattr(args, "summarize_only", False)):
        for sp_name, _ in ordered:
            sp_pref = f"{parent_run_id}/{slugify_fn(sp_name)}/"
            for lbl, rid, _ in species_cmds_fn(
                run_script, sp_name, sp_pref, disc_eff, args, None,
                reassigned_from=l_arg, extra_triage_sources=(g1_eff, g2),
            ):
                if lbl == "Stage_2_Complex_Triage":
                    statuses[rid] = "summarize_only"
        return 0

    max_w = resolve_max_workers(eff_threads)
    n_conc = min(max(1, max_w // 4), len(ordered)) if (is_real_subprocess_run() and len(ordered) > 1 and max_w >= 4) else 1
    t_sub = max(1, max_w // n_conc) if n_conc > 1 else getattr(args, "threads", None)

    def _one_low_n(sp_name: str) -> Tuple[int, Dict[str, str]]:
        sp_pref = f"{parent_run_id}/{slugify_fn(sp_name)}/"
        all_c = species_cmds_fn(
            run_script, sp_name, sp_pref, disc_eff, args, t_sub,
            reassigned_from=l_arg, extra_triage_sources=(g1_eff, g2),
        )
        sel = [c for c in all_c if c[0] == "Stage_2_Complex_Triage"]
        env_x = dict(extra_env or {})
        env_x["PLANTMATICS_STAGE2_UNIFORM_PRIOR"] = "1"
        if n_conc > 1:
            env_x.update({
                **NATIVE_PIN_ENV,
                "PLANTMATICS_NO_LATEST_SYMLINK": "1",
                "PLANTMATICS_OUTER_STAGE_JOBS": str(n_conc),
                "PLANTMATICS_MAX_WORKERS": str(t_sub),
            })
        st_m: Dict[str, str] = {}
        return run_batch_fn(ws, f"{sp_name}[LowN]", sel, args, st_m, env_x or None), st_m

    if n_conc > 1:
        with ThreadPoolExecutor(max_workers=n_conc) as pool:
            results = list(pool.map(_one_low_n, [sp for sp, _ in ordered]))
    else:
        results = [_one_low_n(sp) for sp, _ in ordered]
    for rc_i, st_m in results:
        statuses.update(st_m)
        if rc_i != 0:
            return rc_i
    return 0


def build_low_n_dossier_master_row(
    base_row: Dict[str, Any],
    species_name: str,
) -> Dict[str, Any]:
    """Stamp formal Low-N Endemic or Nothotaxon dossier verdict onto a Stage-2-only master row."""
    row = dict(base_row)
    row["primary_verdict"] = (
        "Low_N_Nothotaxon_Dossier" if is_named_nothotaxon(species_name) else "Low_N_Regional_Endemic_Dossier"
    )
    return row


def execute_phase_c_discovery_and_novel(
    *,
    ws: Path,
    parent_dir: Path,
    parent_run_id: str,
    g2: str,
    ro_db_file: Path,
    eff_threads: int,
    args: Any,
    statuses: Dict[str, str],
    warm_sock: str = "",
) -> Dict[str, str]:
    """Execute Phase C1 (`07_orphan_and_swarm_discovery`) and Phase C2 (`08_novel_taxa_evaluation`)."""
    phase_c_ids: Dict[str, str] = {}
    if bool(getattr(args, "summarize_only", False)):
        return phase_c_ids

    g2_dir = ws / "runs" / g2
    if not g2_dir.is_dir():
        return phase_c_ids

    orphan_dir = parent_dir / "07_orphan_and_swarm_discovery"
    orphan_demes_csv = orphan_dir / "orphan_and_swarm_demes.csv"
    orphan_vouchers_csv = orphan_dir / "orphan_and_swarm_vouchers.csv"
    orphan_rid = f"{parent_run_id}/07_orphan_and_swarm_discovery"
    phase_c_ids["stage_7_orphan_and_swarm_discovery"] = orphan_rid
    if bool(getattr(args, "force", False)) or not orphan_demes_csv.is_file():
        try:
            from plantmatics.pipeline.campaigns.discover_orphan_and_swarm_demes import run_orphan_and_swarm_discovery
            run_orphan_and_swarm_discovery(
                parent_dir=parent_dir,
                source_run=str(g2_dir),
                out_dir=orphan_dir,
                db_path=ro_db_file,
                workspace_root=ws,
                threads=eff_threads,
                warm_sock=warm_sock,
            )
            statuses[orphan_rid] = "completed"
        except Exception as exc_o:
            print(f"[Phase C1 Warning] {type(exc_o).__name__}: {exc_o}", file=sys.stderr)
            statuses[orphan_rid] = f"warn_{type(exc_o).__name__}"
    else:
        statuses[orphan_rid] = "skipped_checkpoint"

    has_user_q = (ws / "data" / "taxonomy" / "user_query_vouchers.csv").is_file()
    has_de_novo = orphan_vouchers_csv.is_file() and orphan_vouchers_csv.stat().st_size > 0
    if has_user_q or has_de_novo:
        nov_dir = parent_dir / "08_novel_taxa_evaluation"
        nov_rid = f"{parent_run_id}/08_novel_taxa_evaluation"
        phase_c_ids["stage_8_novel_taxa_evaluation"] = nov_rid
        if bool(getattr(args, "force", False)) or not (nov_dir / "Novel_Taxa_Consensus_Summary.csv").is_file():
            try:
                from plantmatics.pipeline.campaigns.evaluate_novel_taxa import run_novel_taxa_evaluation
                run_novel_taxa_evaluation(
                    source_run=str(g2_dir),
                    out_dir=nov_dir,
                    db_path=ro_db_file,
                    workspace_root=ws,
                    threads=eff_threads,
                    parent_dir=parent_dir,
                    orphan_demes_csv=(orphan_demes_csv if orphan_demes_csv.is_file() else None),
                    orphan_vouchers_csv=(orphan_vouchers_csv if orphan_vouchers_csv.is_file() else None),
                    warm_sock=warm_sock,
                )
                statuses[nov_rid] = "completed"
            except Exception as exc_nt:
                print(f"[Phase C2 Warning] {type(exc_nt).__name__}: {exc_nt}", file=sys.stderr)
                statuses[nov_rid] = f"warn_{type(exc_nt).__name__}"
        else:
            statuses[nov_rid] = "skipped_checkpoint"

    # Phase C3: Follow-up voucher recruitment, key purification, & 300-DPI range mapping
    fup_dir = parent_dir / "09_followup_annotation_and_ranges"
    fup_rid = f"{parent_run_id}/09_followup_annotation_and_ranges"
    phase_c_ids["stage_9_followup_annotation_and_ranges"] = fup_rid
    if bool(getattr(args, "force", False)) or not (fup_dir / "followup_recruitment_manifest.json").is_file():
        try:
            from plantmatics.pipeline.campaigns.recruit_and_map_delimited_taxa import run_followup_recruitment_and_mapping
            nov_eff = parent_dir / "08_novel_taxa_evaluation"
            run_followup_recruitment_and_mapping(
                source_run_dir=g2_dir, out_dir=fup_dir, parent_dir=parent_dir,
                novel_dir=(nov_eff if nov_eff.is_dir() else None), db_path=ro_db_file,
                workspace_root=ws, threads=eff_threads, warm_sock=warm_sock, sync_tier_b_db=False,
            )
            statuses[fup_rid] = "completed"
        except Exception as exc_fup:
            print(f"[Phase C3 Follow-Up Warning] {type(exc_fup).__name__}: {exc_fup}", file=sys.stderr)
            statuses[fup_rid] = f"warn_{type(exc_fup).__name__}"
    else:
        statuses[fup_rid] = "skipped_checkpoint"
    return phase_c_ids


def compile_genus_summary_report(
    ws: Path,
    genus_dir: Path,
    g1_eff: str,
    g2: str,
    g3: str,
    conn: Any,
    extract_stage_metrics_fn: Callable[..., Tuple[Dict[str, Any], Any]],
) -> Tuple[Path, Path]:
    """Compile the Phase A three-stage genus baseline CSV and Markdown summary."""
    runs_root = ws / "runs"
    rows = [
        extract_stage_metrics_fn(stage_name=st, run_id=rid, focal_std="", runs_root=runs_root, conn=conn)[0]
        for st, rid in (("Genus_Stage_1_Discovery", g1_eff), ("Genus_Stage_2_Purified", g2), ("Genus_Stage_3_Gold_Thin", g3))
    ]
    csv_out = genus_dir / "Eastern_NA_Packera_Genus_Three_Stage_Comparison.csv"
    atomic_write_csv_rows(csv_out, list(rows[0].keys()), rows)
    md_lines = [
        "# Eastern North American *Packera* Genus Baseline Summary (Stages 01 to 03)", "",
        "I ran three genus-wide stages across all qualifying regional sheets before launching per-species sweeps, so misidentified congeners drop out early.", "",
        "| Stage | Run ID | Total OTUs | Taxa Present | Optimal K | Misid. Purged | Hybrids | Min D_edaph |",
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |",
        *[
            f"| {r['stage']} | `{r['run_id']}` | {r['n_total_otus']} | {r['n_taxa_present']} | {r['gmm_optimal_k'] or 'N/A'} | "
            f"{r['n_misidentification_reassign']} | {r['n_hybrid_introgressant']} | {r['min_d_edaph'] or 'N/A'} |"
            for r in rows
        ],
    ]
    md_out = genus_dir / "Eastern_NA_Packera_Genus_Summary.md"
    atomic_write_text(md_out, "\n".join(md_lines) + "\n")
    return csv_out, md_out


def render_monograph_synthesis_report(
    parent_run_id: str,
    args: Any,
    g1_eff: str,
    g2: str,
    g3: str,
    master_rows: Sequence[Dict[str, Any]],
) -> str:
    """Render the Eastern North American monograph synthesis Markdown report."""
    lines = [
        "# Eastern North American *Packera* Monograph Synthesis Report", "",
        f"I executed a hierarchical genus-to-species delimitation workflow under parent run `{parent_run_id}` across geographic scope `{args.geographic_scope}`. "
        "Phase A purged interspecific misidentifications across the full genus baseline, whereas Phase B isolated each qualifying taxon inside its own dedicated subdirectory across Stages 02 to 06 alongside Low-N regional dossiers and Phase C discovery.", "",
        "## 1. Run Configuration and Genus Stage Identifiers", "",
        f"* **Parent Run ID:** `{parent_run_id}`", f"* **Minimum OTU Threshold:** {args.min_vouchers}",
        f"* **Regional Taxa Evaluated:** {len(master_rows)}", f"* **Genus Stage 1 Discovery:** `{g1_eff}`",
        f"* **Genus Stage 2 Purified:** `{g2}`", f"* **Genus Stage 3 Authority Audit:** `{g3}`", "",
        "## 2. Per-Species Delimitation Matrix", "",
        "| Species | Subdir | Leiden Complex | Raw OTUs | Misid. Purged | Hybrids | Clean OTUs | Opt K | Cohesive Cryptic | Median gdi | Backbone Clade | Thinned OTUs | Verdict |",
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | ---: | :--- |",
        *[
            f"| *{r['species_standardized']}* | `{r['species_subdir']}` | {r['leiden_complex_id'] or 'N/A'} | {r['n_raw_otus']} | "
            f"{r['n_misid_purged']} | {r['n_hybrids_stage2']} | {r['n_purified_intraspecific_otus']} | {r['intraspecific_optimal_k'] or 'N/A'} | "
            f"{r['n_cohesive_cryptic_otus']} | {r['median_coalescent_gdi'] or 'N/A'} | {r['public_backbone_clade'] or 'N/A'} | "
            f"{r['thinned_stage4_otus']} | {r['primary_verdict']} |"
            for r in master_rows
        ],
        "", "## 3. Lineage Adjudication Notes", "",
    ] + (
        [
            f"* *{r['species_standardized']}*: {r['primary_verdict']} (neighbors: {r['complex_neighbors'] or 'None'}; "
            f"confirmed type controls: {r['n_confirmed_type_control']}; Tier 0 abstentions: {r['n_tier0_abstained']}"
            + (f"; confirmed varieties: {r['stage6b_confirmed_taxa']}" if r.get("stage6b_confirmed_taxa") else "")
            + (
                f"; cytotypes: {r['reported_cytotypes'] or 'recorded'} ({r['n_cytovouchers_linked']} linked)"
                if (r.get("reported_cytotypes") or int(r.get("n_cytovouchers_linked") or 0) > 0) else ""
            )
            + (f"; genomic tier: {r['active_genomic_tier']}" if r.get("active_genomic_tier") else "") + ")."
            for r in master_rows
        ]
        if master_rows else ["* No *Packera* binomials met reporting eligibility in this run."]
    )
    return "\n".join(lines) + "\n"


def collect_stage6b_varieties_and_complexes(
    parent_dir: Optional[Path],
    source_dir: Path,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Aggregate confirmed Stage 6B varieties across parent_dir and load empirical_taxon_complexes.csv."""
    comp_df = pd.DataFrame()
    for cp in (
        source_dir / "outputs" / "reports" / "empirical_taxon_complexes.csv",
        (parent_dir / "00_genus_wide" / "02_purified_genus" / "outputs" / "reports" / "empirical_taxon_complexes.csv") if parent_dir else None,
    ):
        if cp is not None and cp.is_file() and cp.stat().st_size > 4:
            comp_df = pd.read_csv(cp, low_memory=False)
            break
    if parent_dir is None or not Path(parent_dir).is_dir():
        return pd.DataFrame(), comp_df
    var_rows: List[Dict[str, Any]] = []
    for aud_p in sorted(Path(parent_dir).glob("*/06_lineage_diagnosability/outputs/reports/historical_infraspecific_audit.csv")):
        if aud_p.stat().st_size <= 4:
            continue
        adf = pd.read_csv(aud_p, low_memory=False)
        if adf.empty:
            continue
        led_p = aud_p.parent / "curatorial_infraspecific_determinations.csv"
        if not led_p.is_file() or led_p.stat().st_size <= 4:
            led_p = aud_p.parent / "curatorial_determination_ledger.csv"
        ldf = pd.read_csv(led_p, low_memory=False) if (led_p.is_file() and led_p.stat().st_size > 4) else pd.DataFrame()
        par_guess = aud_p.parents[3].name.replace("_", " ")
        for rec in adf.to_dict(orient="records"):
            h_tx = str(rec.get("recommended_packera_var_name") or rec.get("canonical_concept") or rec.get("historical_taxon") or rec.get("infraspecific_taxon") or "").strip()
            verd = str(rec.get("taxonomic_verdict") or rec.get("audit_verdict") or rec.get("resurrection_verdict") or rec.get("status") or "").strip()
            p_sp = str(rec.get("parent_species") or rec.get("focal_taxon") or par_guess).strip()
            vl = verd.lower()
            mrg_v = str(rec.get("merged_into_priority_concept") or "").strip()
            has_mrg = bool(mrg_v) and mrg_v.lower() not in {"nan", "na", "none", "null"}
            if not h_tx or has_mrg or any(b in vl for b in ("synonym", "reject", "unsupported", "lump", "artifact", "insufficient", "data_deficient")):
                continue
            if not any(g in vl for g in ("confirm", "retain", "resurrect", "elevate", "recognize", "support", "valid", "accept", "distinct")):
                continue
            matched_cats: List[str] = []
            if not ldf.empty and "catalogNumber" in ldf.columns:
                tx_col = next((c for c in ("recommended_infraspecific_taxon", "recommended_taxon", "assigned_historical_taxon", "historical_taxon") if c in ldf.columns), None)
                if tx_col:
                    sub = ldf[ldf[tx_col].fillna("").astype(str).str.strip().str.lower() == h_tx.lower()]
                    matched_cats = [str(c).strip() for c in sub["catalogNumber"].dropna().tolist() if str(c).strip()]
            for cn in (matched_cats or [""]):
                var_rows.append({"parent_species": p_sp, "historical_taxon": h_tx, "audit_verdict": verd, "catalogNumber": cn})
    return (pd.DataFrame(var_rows) if var_rows else pd.DataFrame()), comp_df


def merge_promoted_orphan_demes(master_df: pd.DataFrame, orphan_vouchers_csv: Optional[Path]) -> pd.DataFrame:
    """Auto-merge Phase C1 De_Novo_Candidate_Endemic vouchers as Packera sp. nov. entities."""
    if orphan_vouchers_csv is None or not Path(orphan_vouchers_csv).is_file() or Path(orphan_vouchers_csv).stat().st_size <= 4:
        return master_df
    if master_df.empty or "catalogNumber" not in master_df.columns:
        return master_df
    odf = pd.read_csv(orphan_vouchers_csv, low_memory=False)
    if odf.empty or not {"catalogNumber", "deme_id"}.issubset(odf.columns):
        return master_df
    prom = odf["promote_to_phase_c2"].astype(str).str.strip().str.lower().isin({"1", "true", "t", "yes"}) if "promote_to_phase_c2" in odf.columns else pd.Series(True, index=odf.index)
    cat_to_deme = {
        str(r["catalogNumber"]).strip().upper(): str(r["deme_id"]).strip()
        for r in odf[prom].to_dict(orient="records")
        if str(r.get("catalogNumber") or "").strip() and str(r.get("deme_id") or "").strip()
    }
    if not cat_to_deme:
        return master_df
    out = master_df.copy()
    cat_u = out["catalogNumber"].astype(str).str.strip().str.upper()
    hit = cat_u.isin(cat_to_deme)
    if hit.any():
        if "novel_entity_id" not in out.columns:
            out["novel_entity_id"] = ""
        out.loc[hit, "species_standardized"] = NOVEL_SPECIES_LABEL
        out.loc[hit, "concept_synonymy_status"] = NOVEL_CONCEPT_STATUS
        out.loc[hit, "novel_entity_id"] = cat_u[hit].map(cat_to_deme)
        if "is_type_specimen" in out.columns:
            out.loc[hit, "is_type_specimen"] = 0 if pd.api.types.is_numeric_dtype(out["is_type_specimen"]) else False
        if "type_status" in out.columns:
            out["type_status"] = out["type_status"].astype("object")
            out.loc[hit, "type_status"] = None
    return out


__all__ = (
    "KNOWN_NOTHOTAXA_CANON",
    "is_named_nothotaxon",
    "launch_phase_a3_background",
    "join_phase_a3_background",
    "discover_low_n_regional_taxa",
    "execute_low_n_endemic_dossiers",
    "build_low_n_dossier_master_row",
    "execute_phase_c_discovery_and_novel",
    "compile_genus_summary_report",
    "render_monograph_synthesis_report",
    "collect_stage6b_varieties_and_complexes",
    "merge_promoted_orphan_demes",
)
