""" Focal-species and Eastern NA monograph synthesis helpers for Stage 6B historical infraspecific resurrection."""

from __future__ import annotations

import csv
import os
from pathlib import Path
import subprocess
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from scripts.analysis.fsus_key_formatter import (
    build_focal_sympatric_complex_fsus_key_md,
    build_monograph_genus_fsus_key_section,
    build_stage6_infraspecific_fsus_key_md,
)
from scripts.core.config import resolve_max_workers
from scripts.pipeline.step07_focal_cohort_utils import NA_TOKENS, _read_csv_rows

MONOGRAPH_INFRASPECIFIC_AUDIT_COLS: Tuple[str, ...] = (
    "parent_species", "concept_id", "canonical_concept", "recommended_packera_var_name", "nomenclatural_action_needed",
    "publication_year", "anchor_mode", "physical_only_status", "n_physical_sheets", "n_physical_otus", "n_topotype_otus",
    "n_cand_anchors", "n_ss_anchors", "n_sympatric_unlabeled", "n_type_vouchers", "cand_oof_recall", "ss_oof_recall",
    "min_group_oof_recall", "fertile_min_oof_recall", "mahalanobis_d", "conformal_singleton_sep_rate", "zj_multivar_tol_sep",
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


def _nz_im(val: Any) -> str:
    s = str(val or "").strip()
    return "" if s.upper() in NA_TOKENS else s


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
    res_sp = [
        _nz_im(r.get("recommended_packera_var_name")) or _nz_im(r.get("canonical_concept"))
        for r in s6b_audit_rows
        if _nz_im(r.get("taxonomic_verdict")) == "Resurrect_as_Distinct_Species"
    ]
    val_vars = [
        _nz_im(r.get("recommended_packera_var_name")) or _nz_im(r.get("canonical_concept"))
        for r in s6b_audit_rows
        if _nz_im(r.get("taxonomic_verdict")) == "Recognize_Valid_Variety"
    ]
    s6a_ranks = {_nz_im(r.get("recommended_rank")) for r in s6_diag_rows}
    has_s6a_sub = bool(
        s6a_ranks & {"Distinct_Species_Candidate", "Formal_Subspecies_or_Variety", "Allopatric_Disjunct_Lineage"}
    )

    if res_sp:
        joined = "; ".join(f"*{x}*" for x in res_sp)
        return (
            f"I found empirical support to resurrect {len(res_sp)} distinct species from *{focal_std}* "
            f"({joined}), supported by spatially blocked Mondrian conformal diagnosability and reproductive isolation."
        )
    if int(s3.get("n_cohesive_cryptic_otus") or 0) > 0:
        return (
            f"I detected a candidate cryptic lineage inside *{focal_std}* ({s3['n_cohesive_cryptic_otus']} purified "
            f"plants in shape K = {s3.get('gmm_optimal_k') or 'N/A'}) that separates cleanly from the type baseline."
        )
    if val_vars:
        joined_v = "; ".join(f"*{x}*" for x in val_vars)
        return (
            f"*{focal_std}* holds together as one species while supporting {len(val_vars)} validated historical "
            f"{'variety' if len(val_vars) == 1 else 'varieties'} ({joined_v}) under spatially blocked Mondrian conformal and non-clinal diagnosability with niche cohesion."
        )
    if has_s6a_sub:
        return (
            f"*{focal_std}* holds together as one species while partitioning internally into diagnosable habitat "
            f"or geographic lineages in Stage 6 (shape K = {s3.get('gmm_optimal_k') or 1})."
        )
    if not s6_diag_rows and int(s3.get("n_subspecies_ecotype") or 0) > 0:
        return (
            f"*{focal_std}* holds together as one species with candidate ecological substructure "
            f"({s3['n_subspecies_ecotype']} Stage 3 ecotype plants; shape K = {s3.get('gmm_optimal_k') or 1})."
        )
    return (
        f"*{focal_std}* resolves as one cohesive species without diagnosable varieties after I removed "
        f"{n_purged_otus} misidentified plants ({n_purged_sheets} full sheets) prior to Stage 3 "
        f"(shape K = {s3.get('gmm_optimal_k') or 1}; cryptic species = 0)."
    )


def build_focal_stage6b_markdown_section(
    *,
    focal_std: str,
    s6_rep_dir: Optional[Path],
    section_num: int,
) -> Tuple[List[str], List[Dict[str, str]]]:
    """Render per-species Stage 6B historical resurrection audit table, varietal key, and forma summary."""
    if s6_rep_dir is None or not s6_rep_dir.is_dir():
        return [], []
    audit_p = s6_rep_dir / "historical_infraspecific_audit.csv"
    audit_rows = _read_csv_rows(audit_p) if audit_p.is_file() else []
    forma_p = s6_rep_dir / "forma_polymorphism_audit.csv"
    forma_rows = _read_csv_rows(forma_p) if forma_p.is_file() else []
    key_md_p = s6_rep_dir / "varietal_dichotomous_key.md"
    key_md = key_md_p.read_text(encoding="utf-8").strip() if key_md_p.is_file() else ""
    s6_tq = s6_rep_dir.parents[1] / "data" / "tables" / "triage_queue.csv"
    if s6_tq.is_file() and ("Calibrated Indented Key" in key_md or not key_md):
        fresh_md = build_stage6_infraspecific_fsus_key_md(
            s6_tq,
            audit_p if audit_p.is_file() else None,
            s6_rep_dir / "curatorial_infraspecific_determinations.csv",
            s6_rep_dir / "candidate_lineage_diagnosability.csv",
            focal_std,
        ).strip()
        if fresh_md:
            key_md = fresh_md
            key_md_p.write_text(fresh_md + "\n", encoding="utf-8")

    if not audit_rows and not forma_rows and not key_md:
        return [], []

    lines: List[str] = [
        "",
        f"## {section_num}. Historical Infraspecific and Basionym Resurrection Audit",
        "",
    ]
    if audit_rows:
        lines.extend([
            "| Historical Concept | Recommended *Packera* Combination | ICN Action | Anchor Mode (Phys / Cand / SS) | Min OOF Recall | Soil D_edaph | Taxonomic Verdict |",
            "| :--- | :--- | :--- | :--- | ---: | ---: | :--- |",
        ])
        for r in audit_rows:
            pend = " [Pending DNA for Species]" if _nz_im(r.get("candidate_species_pending_dna")).upper() == "TRUE" else ""
            mrg = (
                f" (merged into {r['merged_into_priority_concept']})"
                if _nz_im(r.get("merged_into_priority_concept"))
                else ""
            )
            lines.append(
                f"| *{r.get('canonical_concept', '')}* | *{r.get('recommended_packera_var_name', '')}* | "
                f"`{r.get('nomenclatural_action_needed', 'N/A')}` | `{r.get('anchor_mode', '')}` "
                f"({r.get('n_physical_sheets') or r.get('n_physical_otus') or 0} / {r.get('n_cand_anchors', 0)} / {r.get('n_ss_anchors', 0)}) | "
                f"{r.get('min_group_oof_recall') or 'N/A'} | {r.get('d_edaph') or 'N/A'} | "
                f"`{r.get('taxonomic_verdict', '')}`{pend}{mrg} |"
            )
    if key_md:
        lines.extend(["", key_md])
    if forma_rows:
        lines.extend(["", "**Sporadic Botanical Formae Audited Separately:**", ""])
        for fr in forma_rows:
            lines.append(
                f"* *{fr.get('forma_name', '')}* (basionym: *{fr.get('basionym_name') or 'recorded'}*; "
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
        out_a = parent_dir / "Eastern_NA_Historical_Infraspecific_Audit.csv"
        tmp_a = out_a.with_suffix(".csv.tmp")
        with tmp_a.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(MONOGRAPH_INFRASPECIFIC_AUDIT_COLS), extrasaction="ignore")
            w.writeheader()
            for r in all_audit:
                w.writerow({k: r.get(k, "") for k in MONOGRAPH_INFRASPECIFIC_AUDIT_COLS})
        tmp_a.replace(out_a)

    if all_det:
        out_d = parent_dir / "Eastern_NA_Infraspecific_Annotation_Ledger.csv"
        tmp_d = out_d.with_suffix(".csv.tmp")
        with tmp_d.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(MONOGRAPH_ANNOTATION_LEDGER_COLS), extrasaction="ignore")
            w.writeheader()
            for r in all_det:
                w.writerow({k: r.get(k, "") for k in MONOGRAPH_ANNOTATION_LEDGER_COLS})
        tmp_d.replace(out_d)

    if not all_audit:
        return [], [], ""

    n_res = sum(1 for r in all_audit if _nz_im(r.get("taxonomic_verdict")) == "Resurrect_as_Distinct_Species")
    n_var = sum(1 for r in all_audit if _nz_im(r.get("taxonomic_verdict")) == "Recognize_Valid_Variety")
    n_syn = sum(1 for r in all_audit if _nz_im(r.get("taxonomic_verdict")) == "Retain_in_Synonymy")
    n_def = sum(1 for r in all_audit if _nz_im(r.get("taxonomic_verdict")) == "Data_Deficient_Needs_Types_or_Topotypes")

    md = [
        "",
        "## 4. Genus-Wide Historical Infraspecific and Basionym Resurrection Audit",
        "",
        f"I evaluated {len(all_audit)} historical varieties and heterotypic basionyms across the qualifying Eastern North American species: "
        f"{n_res} qualified for full species resurrection, {n_var} validated as distinct varieties under spatially blocked Mondrian conformal and non-clinal diagnosability, "
        f"{n_syn} were retained in synonymy, and {n_def} remained data-deficient pending physical type loans "
        f"(high-confidence curatorial PU determinations generated = {len(all_det)}).",
        "",
    ]
    active_hits = [
        r for r in all_audit
        if _nz_im(r.get("taxonomic_verdict")) in {"Resurrect_as_Distinct_Species", "Recognize_Valid_Variety", "Retain_in_Synonymy"}
    ]
    if active_hits:
        md.extend([
            "| Parent Species | Recommended *Packera* Taxon | ICN Status | Anchor Mode (Cand / SS) | Min OOF Recall | Soil D_edaph | Taxonomic Verdict |",
            "| :--- | :--- | :--- | :--- | ---: | ---: | :--- |",
        ])
        for r in active_hits:
            pend = " [Pending DNA]" if _nz_im(r.get("candidate_species_pending_dna")).upper() == "TRUE" else ""
            md.append(
                f"| *{r.get('parent_species', '')}* | *{r.get('recommended_packera_var_name', '')}* | "
                f"`{r.get('nomenclatural_action_needed', '')}` | `{r.get('anchor_mode', '')}` "
                f"({r.get('n_cand_anchors', 0)} / {r.get('n_ss_anchors', 0)}) | "
                f"{r.get('min_group_oof_recall') or 'N/A'} | {r.get('d_edaph') or 'N/A'} | "
                f"`{r.get('taxonomic_verdict', '')}`{pend} |"
            )
    genus_key_md = build_monograph_genus_fsus_key_section(
        parent_dir, [{"species": sp, "subdir": sl} for sp, sl in species_slugs], all_audit
    )
    if genus_key_md:
        md.extend(["", genus_key_md.rstrip()])
    return all_audit, all_det, "\n".join(md) + "\n"


def rerun_stage06_for_monograph_species(
    *,
    ws: Path,
    parent_run_id: str,
    qualifying: Sequence[Tuple[str, int]],
    slugify_fn: Any,
    threads: Optional[int] = None,
    species_jobs: int = 4,
) -> None:
    """Re-execute Stage 6A + Stage 6B (`step07_lineage_diagnosability.R`) across existing monograph species dirs."""
    from concurrent.futures import ThreadPoolExecutor

    r_script = ws / "scripts" / "analysis" / "step07_lineage_diagnosability.R"
    eff_threads = int(threads) if (threads is not None and int(threads) >= 1) else resolve_max_workers()
    wk = max(1, min(int(species_jobs or 4), max(1, len(qualifying)), eff_threads))
    t_per_sp = max(1, eff_threads // wk)
    sub_env = {
        **os.environ,
        "PLANTMATICS_MAX_WORKERS": str(t_per_sp),
        "PACKERA_MAX_WORKERS": str(t_per_sp),
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
    }

    def _one(item: Tuple[str, int]) -> None:
        sp_name, _ = item
        slug = slugify_fn(sp_name)
        s3_dir = ws / "runs" / parent_run_id / slug / "03_intraspecific_clean"
        s6_dir = ws / "runs" / parent_run_id / slug / "06_lineage_diagnosability"
        if not (s3_dir / "data" / "tables" / "triage_queue.csv").is_file():
            return
        s6_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            "Rscript", str(r_script),
            "--source-run", str(s3_dir),
            "--run-dir", str(s6_dir),
            "--run-id", f"{parent_run_id}/{slug}/06_lineage_diagnosability",
            "--focal-taxon", sp_name,
        ]
        subprocess.run(cmd, cwd=str(ws), env=sub_env, check=True)

    if wk > 1 and len(qualifying) > 1:
        with ThreadPoolExecutor(max_workers=wk) as pool:
            list(pool.map(_one, qualifying))
    else:
        for it in qualifying:
            _one(it)
