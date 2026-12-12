""" Focal-species and Eastern NA monograph synthesis helpers for Stage 6B infraspecific taxon and basionym audits."""

from __future__ import annotations

import csv
import os
from pathlib import Path
import subprocess
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.publication.keys.fsus_botanical_priors import format_icn_italic_binomial_or_trinomial_with_author
from plantmatics.publication.keys.fsus_key_formatter import (
    build_focal_sympatric_complex_fsus_key_md,
    build_monograph_genus_fsus_key_section,
    build_stage6_infraspecific_fsus_key_md,
)
from plantmatics.core.config.config import resolve_max_workers
from plantmatics.harvest.authority.step01_historical_protologue_specs import CURRENTLY_RECOGNIZED_INFRASPECIFIC_STATUS
from plantmatics.pipeline.campaigns.step07_focal_cohort_utils import NA_TOKENS, _read_csv_rows

MONOGRAPH_INFRASPECIFIC_AUDIT_COLS: Tuple[str, ...] = (
    "parent_species", "concept_id", "canonical_concept", "current_taxonomic_status",
    "recommended_packera_var_name", "nomenclatural_action_needed",
    "publication_year", "anchor_mode", "physical_only_status", "n_physical_sheets", "n_physical_otus", "n_topotype_otus",
    "n_cand_anchors", "n_ss_anchors", "n_sympatric_unlabeled", "n_type_vouchers", "cand_oof_recall", "ss_oof_recall",
    "min_group_oof_recall", "fertile_min_oof_recall", "mahalanobis_d", "conformal_singleton_sep_rate", "conformal_singleton_sep_rate_a20", "zj_tol_sep_50", "zj_multivar_tol_sep",
    "morph_deme_perm_p", "non_clinal_step_p", "partial_lineage_eta2", "n_non_overlapping_iqr_traits", "top_diagnostic_traits",
    "d_edaph", "d_clim", "edaphic_deme_perm_q", "pheno_deme_perm_q", "ecoregion_sorting_purity", "min_gap_km",
    "abs_delta_hopkins_doy", "has_cytotype_barrier", "median_coalescent_gdi", "gdi_classification",
    "sympatric_ridgeline_bimodal", "sympatric_bimodal_isolated", "candidate_species_pending_dna",
    "merged_into_priority_concept", "merged_heterotypic_synonyms", "matched_stage6a_ecotype", "taxonomic_verdict",
)

MONOGRAPH_ANNOTATION_LEDGER_COLS: Tuple[str, ...] = (
    "catalogNumber", "plant_individual_id", "institutionCode", "parent_species",
    "recommended_infraspecific_taxon", "taxonomic_verdict", "posterior_prob",
    "conformal_mahal_d2", "conformal_threshold_90", "stateProvince", "county",
)

_SPECIES_VERDICTS = frozenset({"Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species"})
_VARIETY_VERDICTS = frozenset({"Retain_Recognized_Variety", "Resurrect_as_Valid_Variety", "Recognize_Valid_Variety"})
_PENDING_RETAIN_VERDICTS = frozenset({"Retain_Recognized_Variety_Pending_Evidence"})
_SYNONYM_VERDICTS = frozenset({"Retain_in_Synonymy", "Reduce_to_Synonymy"})
_VERDICT_GLOSS: Dict[str, str] = {
    "Elevate_to_Distinct_Species": "promote recognized variety to species",
    "Resurrect_as_Distinct_Species": "restore historical name as species",
    "Retain_Recognized_Variety": "keep current varietal rank; confirmed",
    "Retain_Recognized_Variety_Pending_Evidence": "keep current varietal rank; pending further evidence",
    "Resurrect_as_Valid_Variety": "restore historical name as variety",
    "Recognize_Valid_Variety": "recognize as valid variety",
    "Reduce_to_Synonymy": "demote into synonymy; equivalence confirmed",
    "Retain_in_Synonymy": "keep in synonymy",
    "Data_Deficient_Maintain_Current_Status": "keep current status; needs more vouchers",
    "Data_Deficient_Needs_Types_or_Topotypes": "needs types or topotypes",
}


def _nz_im(val: Any) -> str:
    s = str(val or "").strip()
    return "" if s.upper() in NA_TOKENS else s


def _resolve_status_and_verdict(row: Mapping[str, Any]) -> Tuple[str, str, bool]:
    """Return `(current_taxonomic_status, normalized_verdict, is_currently_recognized)`."""
    cur_st = _nz_im(row.get("current_taxonomic_status"))
    if not cur_st:
        par = _nz_im(row.get("parent_species"))
        cid = _nz_im(row.get("concept_id"))
        ep = cid.split("__", 1)[1].strip().lower() if "__" in cid else ""
        if not ep:
            can_toks = _nz_im(row.get("canonical_concept")).split()
            ep = can_toks[-1].lower() if can_toks else ""
        cur_st = CURRENTLY_RECOGNIZED_INFRASPECIFIC_STATUS.get((par, ep), "Historical_Synonym")
    is_cur = cur_st.startswith("Currently_Recognized")
    v = _nz_im(row.get("taxonomic_verdict"))
    if is_cur:
        v = {
            "Resurrect_as_Distinct_Species": "Elevate_to_Distinct_Species",
            "Recognize_Valid_Variety": "Retain_Recognized_Variety",
            "Resurrect_as_Valid_Variety": "Retain_Recognized_Variety",
            "Retain_in_Synonymy": "Reduce_to_Synonymy",
            "Data_Deficient_Needs_Types_or_Topotypes": "Data_Deficient_Maintain_Current_Status",
        }.get(v, v)
    elif v == "Recognize_Valid_Variety":
        v = "Resurrect_as_Valid_Variety"
    return cur_st, v, is_cur


def _format_current_status_md(cur_st: str) -> str:
    if cur_st == "Currently_Recognized_Subspecies":
        return "Currently Recognized Subspecies"
    if cur_st.startswith("Currently_Recognized"):
        return "Currently Recognized Variety"
    return "Historical Synonym"


def _format_verdict_md(verdict: str, merged_into: str = "", pending_dna: bool = False, short_pending: bool = False) -> str:
    mrg_clean = _nz_im(merged_into)
    if mrg_clean and verdict in _SYNONYM_VERDICTS:
        mrg_fmt = format_icn_italic_binomial_or_trinomial_with_author(mrg_clean)
        action = f"merge into {mrg_fmt}" if verdict == "Reduce_to_Synonymy" else f"merged into {mrg_fmt}"
        txt = f"`{verdict}` ({action})"
    else:
        gloss = _VERDICT_GLOSS.get(verdict, "")
        txt = f"`{verdict}` ({gloss})" if gloss else f"`{verdict}`"
    if pending_dna:
        txt += " [Pending DNA]" if short_pending else " [Pending DNA for Species]"
    return txt


def _audit_sort_key(row: Mapping[str, Any]) -> Tuple[int, int, str]:
    _, _, is_cur = _resolve_status_and_verdict(row)
    yr_raw = _nz_im(row.get("publication_year"))
    try:
        yr = int(float(yr_raw)) if yr_raw else 9999
    except ValueError:
        yr = 9999
    return (0 if is_cur else 1, yr, _nz_im(row.get("canonical_concept")).lower())


def compute_stage6_aligned_verdict_text(
    *,
    focal_std: str,
    s3: Mapping[str, Any],
    s6_diag_rows: Sequence[Mapping[str, Any]],
    s6b_audit_rows: Sequence[Mapping[str, Any]],
    n_purged_otus: int,
    n_purged_sheets: int,
) -> str:
    """Build a Stage 6A + Stage 6B consistent `Bottom-Line Call` sentence in first-person empirical prose."""
    elev_sp: List[str] = []
    res_sp: List[str] = []
    ret_vars: List[str] = []
    ret_pend_vars: List[str] = []
    res_vars: List[str] = []
    red_vars: List[str] = []
    for r in sorted(s6b_audit_rows, key=_audit_sort_key):
        _, v, _ = _resolve_status_and_verdict(r)
        nm_raw = _nz_im(r.get("canonical_concept")) or _nz_im(r.get("recommended_packera_var_name"))
        nm_fmt = format_icn_italic_binomial_or_trinomial_with_author(nm_raw)
        if v == "Elevate_to_Distinct_Species":
            elev_sp.append(nm_fmt)
        elif v == "Resurrect_as_Distinct_Species":
            res_sp.append(nm_fmt)
        elif v == "Retain_Recognized_Variety":
            ret_vars.append(nm_fmt)
        elif v == "Retain_Recognized_Variety_Pending_Evidence":
            ret_pend_vars.append(nm_fmt)
        elif v in {"Resurrect_as_Valid_Variety", "Recognize_Valid_Variety"}:
            res_vars.append(nm_fmt)
        elif v == "Reduce_to_Synonymy":
            red_vars.append(nm_fmt)

    s6a_ranks = {_nz_im(r.get("recommended_rank")) for r in s6_diag_rows}
    has_s6a_sub = bool(
        s6a_ranks & {"Distinct_Species_Candidate", "Formal_Subspecies_or_Variety", "Allopatric_Disjunct_Lineage"}
    )
    pend_tail = ""
    if ret_pend_vars:
        pv_word = "variety" if len(ret_pend_vars) == 1 else "varieties"
        p_pron = "it" if len(ret_pend_vars) == 1 else "them"
        pend_tail = (
            f" {len(ret_pend_vars)} currently recognized {pv_word} ({'; '.join(ret_pend_vars)}) showed partial divergence "
            f"or lacked complete ecological and genomic data, so I retained {p_pron} at varietal rank pending targeted verification."
        )
    red_tail = ""
    if red_vars:
        v_word = "variety" if len(red_vars) == 1 else "varieties"
        pron = "it" if len(red_vars) == 1 else "them"
        red_tail = (
            f" {len(red_vars)} currently recognized {v_word} ({'; '.join(red_vars)}) met the affirmative morphological "
            f"and ecological equivalence bar, so I recommend reducing {pron} to synonymy under typical *{focal_std}*."
        )
    status_tail = f"{pend_tail}{red_tail}"

    if elev_sp or res_sp:
        sp_bits: List[str] = []
        if elev_sp:
            sp_bits.append(f"elevate {len(elev_sp)} currently recognized {'variety' if len(elev_sp) == 1 else 'varieties'} to species rank ({'; '.join(elev_sp)})")
        if res_sp:
            sp_bits.append(f"resurrect {len(res_sp)} distinct species from historical synonymy ({'; '.join(res_sp)})")
        return (
            f"I found empirical support to {' and '.join(sp_bits)} within *{focal_std}*, "
            f"backed by spatially blocked Mondrian conformal diagnosability and reproductive isolation.{status_tail}"
        )
    if int(s3.get("n_cohesive_cryptic_otus") or 0) > 0:
        return (
            f"I detected a candidate cryptic lineage inside *{focal_std}* ({s3['n_cohesive_cryptic_otus']} purified "
            f"plants in shape K = {s3.get('gmm_optimal_k') or 'N/A'}) that separates cleanly from the type baseline.{status_tail}"
        )
    if ret_vars or res_vars:
        v_bits: List[str] = []
        if ret_vars:
            v_bits.append(f"confirms {len(ret_vars)} currently recognized {'variety' if len(ret_vars) == 1 else 'varieties'} ({'; '.join(ret_vars)})")
        if res_vars:
            v_bits.append(f"supports resurrecting {len(res_vars)} historical {'variety' if len(res_vars) == 1 else 'varieties'} ({'; '.join(res_vars)})")
        return (
            f"*{focal_std}* holds together as one species and {' while it '.join(v_bits)} "
            f"under spatially blocked Mondrian conformal and non-clinal diagnosability with niche cohesion.{status_tail}"
        )
    if has_s6a_sub:
        return (
            f"*{focal_std}* holds together as one species while partitioning internally into diagnosable habitat "
            f"or geographic lineages in Stage 6 (shape K = {s3.get('gmm_optimal_k') or 1}).{status_tail}"
        )
    if not s6_diag_rows and int(s3.get("n_subspecies_ecotype") or 0) > 0:
        return (
            f"*{focal_std}* holds together as one species with candidate ecological substructure "
            f"({s3['n_subspecies_ecotype']} Stage 3 ecotype plants; shape K = {s3.get('gmm_optimal_k') or 1}).{status_tail}"
        )
    if ret_pend_vars:
        return (
            f"*{focal_std}* holds together as one species after I removed {n_purged_otus} misidentified plants "
            f"({n_purged_sheets} full sheets) prior to Stage 3 (shape K = {s3.get('gmm_optimal_k') or 1}; cryptic species = 0).{status_tail}"
        )
    return (
        f"*{focal_std}* resolves as one cohesive species without empirically diagnosable varieties after I removed "
        f"{n_purged_otus} misidentified plants ({n_purged_sheets} full sheets) prior to Stage 3 "
        f"(shape K = {s3.get('gmm_optimal_k') or 1}; cryptic species = 0).{red_tail}"
    )


def build_focal_stage6b_markdown_section(
    *,
    focal_std: str,
    s6_rep_dir: Optional[Path],
    section_num: int,
) -> Tuple[List[str], List[Dict[str, str]]]:
    """Render per-species Stage 6B infraspecific taxon and historical basionym audit table, key, and forma summary."""
    if s6_rep_dir is None or not s6_rep_dir.is_dir():
        return [], []
    audit_p = s6_rep_dir / "historical_infraspecific_audit.csv"
    audit_rows = _read_csv_rows(audit_p) if audit_p.is_file() else []
    forma_p = s6_rep_dir / "forma_polymorphism_audit.csv"
    forma_rows = _read_csv_rows(forma_p) if forma_p.is_file() else []
    key_md_p = s6_rep_dir / "varietal_dichotomous_key.md"
    key_md = key_md_p.read_text(encoding="utf-8").strip() if key_md_p.is_file() else ""
    s6_tq = s6_rep_dir.parents[1] / "data" / "tables" / "triage_queue.csv"
    kt_p = s6_rep_dir / "dichotomous_key_character_table.csv"
    stale_key = (
        not key_md
        or "Calibrated Indented Key" in key_md
        or "Plants with contrasting combination of foliar and floral traits" in key_md
        or "Untypified_Lineage" in key_md
        or "1  " in key_md
        or "2n = 2x" in key_md
    )
    if s6_tq.is_file() and stale_key:
        fresh_md = build_stage6_infraspecific_fsus_key_md(
            s6_tq,
            audit_p if audit_p.is_file() else None,
            s6_rep_dir / "curatorial_infraspecific_determinations.csv",
            s6_rep_dir / "candidate_lineage_diagnosability.csv",
            focal_std,
            key_table_csv=kt_p if kt_p.is_file() else None,
        ).strip()
        if fresh_md:
            key_md = fresh_md
            key_md_p.write_text(fresh_md + "\n", encoding="utf-8")

    if not audit_rows and not forma_rows and not key_md:
        return [], []

    lines: List[str] = [
        "",
        f"## {section_num}. Infraspecific Taxon and Historical Basionym Audit",
        "",
    ]
    if audit_rows:
        lines.extend([
            "I applied symmetric evidentiary standards to rank promotion and rank demotion against the typical (*sensu stricto*) baseline under equal-prior spatially blocked multi-organ cross-validation. "
            "For currently recognized varieties, `Retain_Recognized_Variety` affirmatively confirms varietal rank and `Elevate_to_Distinct_Species` promotes it to species rank, whereas `Reduce_to_Synonymy` requires affirmative multi-stream evidence of morphological and ecological equivalence across adequately sampled vouchers; recognized varieties with partial divergence or incomplete data receive `Retain_Recognized_Variety_Pending_Evidence` and keep varietal status pending targeted verification, while under-sampled ones receive `Data_Deficient_Maintain_Current_Status`. "
            "For historical synonyms, `Resurrect_as_Valid_Variety` or `Resurrect_as_Distinct_Species` restores the name under the same high-bar divergence gates, whereas `Retain_in_Synonymy` keeps it lumped and `Data_Deficient_Needs_Types_or_Topotypes` flags concepts needing types or topotypes.",
            "",
            "| Evaluated Taxon | Current Status | Recommended *Packera* Combination | ICN Action | Anchor Mode (Phys / Cand / SS) | Min OOF Recall | Soil D_edaph | Empirical Verdict |",
            "| :--- | :--- | :--- | :--- | :--- | ---: | ---: | :--- |",
        ])
        for r in sorted(audit_rows, key=_audit_sort_key):
            cur_st, verdict, _ = _resolve_status_and_verdict(r)
            can_fmt = format_icn_italic_binomial_or_trinomial_with_author(r.get("canonical_concept", ""))
            rec_fmt = format_icn_italic_binomial_or_trinomial_with_author(r.get("recommended_packera_var_name", ""))
            v_cell = _format_verdict_md(
                verdict,
                merged_into=str(r.get("merged_into_priority_concept") or ""),
                pending_dna=(_nz_im(r.get("candidate_species_pending_dna")).upper() == "TRUE"),
            )
            lines.append(
                f"| {can_fmt} | {_format_current_status_md(cur_st)} | {rec_fmt} | "
                f"`{r.get('nomenclatural_action_needed', 'N/A')}` | `{r.get('anchor_mode', '')}` "
                f"({r.get('n_physical_sheets') or r.get('n_physical_otus') or 0} / {r.get('n_cand_anchors', 0)} / {r.get('n_ss_anchors', 0)}) | "
                f"{r.get('min_group_oof_recall') or 'N/A'} | {r.get('d_edaph') or 'N/A'} | {v_cell} |"
            )
    if key_md:
        lines.extend(["", key_md])
    if forma_rows:
        lines.extend(["", "**Sporadic Botanical Formae Audited Separately:**", ""])
        for fr in forma_rows:
            f_fmt = format_icn_italic_binomial_or_trinomial_with_author(fr.get("forma_name", ""))
            b_fmt = format_icn_italic_binomial_or_trinomial_with_author(fr.get("basionym_name") or "recorded")
            lines.append(
                f"* {f_fmt} (basionym: {b_fmt}; "
                f"cohort sheets = {fr.get('n_vouchers_in_cohort', 0)}, types = {fr.get('n_type_vouchers', 0)}): "
                f"`{fr.get('polymorphism_disposition', '')}`."
            )
    return lines, audit_rows


def build_focal_sympatric_complex_section(
    *,
    focal_std: str,
    runs_root: Path,
    s2: Mapping[str, Any],
    s6_rep_dir: Optional[Path],
    priority_pulls: Sequence[Mapping[str, Any]],
) -> List[str]:
    """Build focused FSUS key separating `focal_std` (and validated varieties) from Stage 2 sympatric peers."""
    s2_rid = _nz_im(s2.get("run_id"))
    if not s2_rid:
        return []
    s2_tq = runs_root / s2_rid / "data" / "tables" / "triage_queue.csv"
    if not s2_tq.is_file():
        return []
    peers: List[str] = []
    for pr in priority_pulls:
        for col in ("recommended_determination", "species_standardized"):
            tx = _nz_im(pr.get(col))
            if tx.startswith("Packera ") and tx != focal_std and tx not in peers:
                peers.append(tx)
    for nb in str(s2.get("complex_neighbors") or "").split(";"):
        nb_c = nb.strip()
        if nb_c.startswith("Packera ") and nb_c != focal_std and nb_c not in peers:
            peers.append(nb_c)
    aud_p = (s6_rep_dir / "historical_infraspecific_audit.csv") if s6_rep_dir else None
    det_p = (s6_rep_dir / "curatorial_infraspecific_determinations.csv") if s6_rep_dir else None
    comp_md = build_focal_sympatric_complex_fsus_key_md(
        focal_std, s2_tq, aud_p if (aud_p and aud_p.is_file()) else None,
        det_p if (det_p and det_p.is_file()) else None, peers,
    ).strip()
    return ["", comp_md] if comp_md else []


def compile_monograph_infraspecific_synthesis(
    *,
    parent_dir: Path,
    species_slugs: Sequence[Tuple[str, str]],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], str]:
    """Aggregate Stage 6B historical concept audits and curatorial ledgers across all monograph species."""
    all_audit: List[Dict[str, Any]] = []
    all_det: List[Dict[str, Any]] = []
    for sp_name, slug in species_slugs:
        rep_dir = parent_dir / slug / "06_lineage_diagnosability" / "outputs" / "reports"
        a_csv = rep_dir / "historical_infraspecific_audit.csv"
        if a_csv.is_file():
            all_audit.extend(_read_csv_rows(a_csv))
        d_csv = rep_dir / "curatorial_infraspecific_determinations.csv"
        if d_csv.is_file():
            all_det.extend(_read_csv_rows(d_csv))

    if all_audit:
        for r in all_audit:
            cur_st, norm_v, _ = _resolve_status_and_verdict(r)
            r["current_taxonomic_status"] = cur_st
            r["taxonomic_verdict"] = norm_v
        out_a = parent_dir / "Eastern_NA_Historical_Infraspecific_Audit.csv"
        tmp_a = out_a.with_suffix(f".{os.getpid()}.csv.tmp")
        with tmp_a.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(MONOGRAPH_INFRASPECIFIC_AUDIT_COLS), extrasaction="ignore")
            w.writeheader()
            for r in all_audit: w.writerow({k: r.get(k, "") for k in MONOGRAPH_INFRASPECIFIC_AUDIT_COLS})
        tmp_a.replace(out_a)

    if all_det:
        out_d = parent_dir / "Eastern_NA_Infraspecific_Annotation_Ledger.csv"
        tmp_d = out_d.with_suffix(f".{os.getpid()}.csv.tmp")
        with tmp_d.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(MONOGRAPH_ANNOTATION_LEDGER_COLS), extrasaction="ignore")
            w.writeheader()
            for r in all_det: w.writerow({k: r.get(k, "") for k in MONOGRAPH_ANNOTATION_LEDGER_COLS})
        tmp_d.replace(out_d)

    if not all_audit:
        return [], [], ""

    cur_rows = [r for r in all_audit if _resolve_status_and_verdict(r)[2]]
    hist_rows = [r for r in all_audit if not _resolve_status_and_verdict(r)[2]]
    n_elev = sum(1 for r in cur_rows if _resolve_status_and_verdict(r)[1] == "Elevate_to_Distinct_Species")
    n_ret_var = sum(1 for r in cur_rows if _resolve_status_and_verdict(r)[1] == "Retain_Recognized_Variety")
    n_ret_pend = sum(1 for r in cur_rows if _resolve_status_and_verdict(r)[1] == "Retain_Recognized_Variety_Pending_Evidence")
    n_red_syn = sum(1 for r in cur_rows if _resolve_status_and_verdict(r)[1] == "Reduce_to_Synonymy")
    n_cur_dd = sum(1 for r in cur_rows if _resolve_status_and_verdict(r)[1] == "Data_Deficient_Maintain_Current_Status")
    n_res_sp = sum(1 for r in hist_rows if _resolve_status_and_verdict(r)[1] == "Resurrect_as_Distinct_Species")
    n_res_var = sum(1 for r in hist_rows if _resolve_status_and_verdict(r)[1] == "Resurrect_as_Valid_Variety")
    n_ret_syn = sum(1 for r in hist_rows if _resolve_status_and_verdict(r)[1] == "Retain_in_Synonymy")
    n_hist_dd = sum(1 for r in hist_rows if _resolve_status_and_verdict(r)[1] == "Data_Deficient_Needs_Types_or_Topotypes")

    md = [
        "",
        "## 4. Genus-Wide Infraspecific Taxon and Historical Basionym Audit",
        "",
        f"I evaluated {len(cur_rows)} currently recognized varieties and {len(hist_rows)} historical synonyms across the qualifying Eastern North American species under symmetric promotion and demotion standards. "
        f"Among currently recognized varieties, {n_elev} qualified for elevation to species rank and {n_ret_var} cleared affirmative varietal confirmation, whereas {n_ret_pend} kept current varietal rank pending genomic or ecological verification because they showed partial divergence without meeting the affirmative equivalence bar for synonymization; {n_red_syn} met the affirmative equivalence bar for reduction to synonymy and {n_cur_dd} lacked enough vouchers to test (maintain current status). "
        f"Among historical synonyms, {n_res_sp} qualified for species resurrection and {n_res_var} qualified for varietal resurrection, "
        f"whereas {n_ret_syn} remained in synonymy and {n_hist_dd} remained data-deficient until physical types or topotypes are sampled "
        f"(high-confidence curatorial PU determinations generated = {len(all_det)}).",
        "",
    ]
    eval_verdicts = _SPECIES_VERDICTS | _VARIETY_VERDICTS | _PENDING_RETAIN_VERDICTS | _SYNONYM_VERDICTS
    active_hits = sorted(
        [r for r in all_audit if _resolve_status_and_verdict(r)[2] or _resolve_status_and_verdict(r)[1] in eval_verdicts],
        key=lambda r: (_resolve_status_and_verdict(r)[2] is False, _nz_im(r.get("parent_species")).lower(), _audit_sort_key(r)),
    )
    if active_hits:
        md.extend([
            "| Parent Species | Current Status | Recommended *Packera* Taxon | ICN Status | Anchor Mode (Cand / SS) | Min OOF Recall | Soil D_edaph | Empirical Verdict |",
            "| :--- | :--- | :--- | :--- | :--- | ---: | ---: | :--- |",
        ])
        for r in active_hits:
            cur_st, verdict, _ = _resolve_status_and_verdict(r)
            rec_fmt = format_icn_italic_binomial_or_trinomial_with_author(r.get("recommended_packera_var_name", ""))
            v_cell = _format_verdict_md(
                verdict,
                merged_into=str(r.get("merged_into_priority_concept") or ""),
                pending_dna=(_nz_im(r.get("candidate_species_pending_dna")).upper() == "TRUE"),
                short_pending=True,
            )
            md.append(
                f"| *{r.get('parent_species', '')}* | {_format_current_status_md(cur_st)} | {rec_fmt} | "
                f"`{r.get('nomenclatural_action_needed', '')}` | `{r.get('anchor_mode', '')}` "
                f"({r.get('n_cand_anchors', 0)} / {r.get('n_ss_anchors', 0)}) | "
                f"{r.get('min_group_oof_recall') or 'N/A'} | {r.get('d_edaph') or 'N/A'} | {v_cell} |"
            )
    genus_key_md = build_monograph_genus_fsus_key_section(
        parent_dir, [{"species": sp, "subdir": sl} for sp, sl in species_slugs], all_audit
    )
    if genus_key_md:
        md.extend(["", genus_key_md.rstrip()])
    return all_audit, all_det, "\n".join(md) + "\n"


def rerun_stage06_for_monograph_species(
    *, ws: Path, parent_run_id: str, qualifying: Sequence[Tuple[str, int]],
    slugify_fn: Any, threads: Optional[int] = None, species_jobs: int = 4, warm_sock: str = "",
) -> None:
    """Re-execute Stage 6A + Stage 6B (`step07_lineage_diagnosability.R`) across existing monograph species dirs."""
    from concurrent.futures import ThreadPoolExecutor

    r_script = ws / "plantmatics" / "synthesis" / "discovery" / "step07_lineage_diagnosability.R"
    eff_threads = int(threads) if (threads is not None and int(threads) >= 1) else resolve_max_workers()
    wk = max(1, min(int(species_jobs or 4), max(1, len(qualifying)), eff_threads))
    t_per_sp = max(1, eff_threads // wk)
    sub_env = {**os.environ, "PLANTMATICS_MAX_WORKERS": str(t_per_sp), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
    eff_sock = str(warm_sock or os.environ.get("PLANTMATICS_WARM_R_SOCK", "")).strip()

    def _one(item: Tuple[str, int]) -> None:
        sp_name, _ = item
        slug = slugify_fn(sp_name)
        s3_dir = ws / "runs" / parent_run_id / slug / "03_intraspecific_clean"
        s6_dir = ws / "runs" / parent_run_id / slug / "06_lineage_diagnosability"
        if not (s3_dir / "data" / "tables" / "triage_queue.csv").is_file():
            return
        s6_dir.mkdir(parents=True, exist_ok=True)
        cli_a = ["--source-run", str(s3_dir), "--run-dir", str(s6_dir), "--run-id", f"{parent_run_id}/{slug}/06_lineage_diagnosability", "--focal-taxon", sp_name]
        if eff_sock and Path(eff_sock).exists():
            try:
                from plantmatics.core.runtime.r_stage_daemon import MANAGED_ENV_KEYS, send_daemon_rpc
                resp = send_daemon_rpc(eff_sock, {"action": "exec", "script_path": str(r_script), "cli_args": cli_a, "cwd": str(ws), "env": {k: sub_env[k] for k in MANAGED_ENV_KEYS if k in sub_env}})
                if int(resp.get("rc", 1)) == 0: return
                raise subprocess.CalledProcessError(int(resp.get("rc", 1)), ["Rscript", str(r_script), *cli_a], output=resp.get("stdout", ""), stderr=resp.get("stderr", ""))
            except OSError:
                pass
        subprocess.run(["Rscript", str(r_script), *cli_a], cwd=str(ws), env=sub_env, check=True)

    if wk > 1 and len(qualifying) > 1:
        with ThreadPoolExecutor(max_workers=wk) as pool: list(pool.map(_one, qualifying))
    else:
        for it in qualifying: _one(it)
