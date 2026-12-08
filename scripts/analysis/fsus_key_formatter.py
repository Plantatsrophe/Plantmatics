"""
FSUS dichotomous key and taxon-account markdown formatter plus CLI entrypoint
for monograph, Step 07 revision, focal species-complex, and novel-taxa reports.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from scripts.analysis.fsus_botanical_priors import (
    PROJECT_ROOT,
    format_icn_italic_binomial_or_trinomial,
    format_icn_italic_binomial_or_trinomial_with_author,
    load_taxonomy_registries,
)
from scripts.analysis.fsus_complex_novel_keys import (
    build_focal_sympatric_complex_fsus_key_md as _build_focal_complex_impl,
    build_novel_taxa_fsus_key_section as _build_novel_impl,
    discover_sibling_novel_eval_files,
    inject_qualifying_novel_entities_into_groups,
    read_csv_dicts,
)
from scripts.analysis.fsus_dichotomous_key_engine import (
    EXCLUDED_TRIAGE_ACTIONS,
    TaxonFieldProfile,
    build_taxon_field_profiles,
    render_fsus_indented_key_lines,
)
from scripts.core.config import resolve_max_workers


def _voucher_matches_concept(row: Mapping[str, Any], epithet: str, basionym: str) -> bool:
    ep_low = epithet.strip().lower()
    if not ep_low:
        return False
    skip_eps = {"obovatus", "obovata", "aureus", "aurea", "pauperculus", "paupercula", "var", "subsp", "ssp", "f", "forma"}
    bas_eps = [
        m.lower() for m in re.findall(r"\b[a-z][a-z-]{3,}\b", str(basionym or ""))
        if m.lower() not in skip_eps
    ]
    cand_tokens = list(dict.fromkeys([ep_low, *bas_eps]))
    for col in ("verbatim_taxon_concept", "typified_basionym", "species_raw", "scientificName", "resurrection_basionym"):
        val = str(row.get(col) or "").strip().lower()
        if not val:
            continue
        for tok in cand_tokens:
            if re.search(rf"(?:^|[^a-z]){re.escape(tok)}(?:[^a-z]|$)", val):
                return True
    return False


def render_fsus_taxon_accounts_lines(
    profiles: Sequence[TaxonFieldProfile],
    heading: str = "### FSUS Taxon Accounts and Synonymy",
) -> List[str]:
    """Render concise Weakley FSUS taxon accounts with homotypic (`=`) and heterotypic (`>`) synonymy."""
    if not profiles:
        return []
    lines: List[str] = [heading, ""]
    for prof in sorted(profiles, key=lambda p: p.taxon_key):
        syn_items: List[str] = []
        if prof.synonymy_bracket:
            inner = prof.synonymy_bracket.strip("[]").strip()
            if inner:
                syn_items.append(inner)
        for lsyn in prof.lumped_synonyms[:5]:
            syn_items.append(f"> {lsyn}")
        syn_str = f" [{'; '.join(syn_items)}]" if syn_items else ""
        cname = f" ({prof.common_name.upper()})" if prof.common_name else ""
        hab = prof.habitat_phrase or "Rocky woodlands, meadows, and open slopes"
        hab_cap = hab[0].upper() + hab[1:]
        extras = [x for x in (prof.soil_ph_range, f"wetland status: {prof.nwpl_summary}" if prof.nwpl_summary else "") if x]
        hab_full = f"{hab_cap} ({'; '.join(extras)})" if extras else hab_cap
        fl_part = f" {prof.flowering_months}." if prof.flowering_months else ""
        cyto_part = f" 2n = {prof.cytotypes}." if prof.cytotypes else ""
        prov_txt = ", ".join(prof.fsus_provinces)
        st_txt = ", ".join(prof.subnations_east)
        if prof.subnations_west:
            w_join = ", ".join(prof.subnations_west[:4]) + (" et al." if len(prof.subnations_west) > 4 else "")
            st_txt = f"{st_txt}; w. to {w_join}" if st_txt else w_join
        rng = f"{prov_txt}: {st_txt}" if (prov_txt and st_txt) else (st_txt or prov_txt or "e. North America")
        lines.append(
            f"* {prof.terminal_citation}{cname}{syn_str}. {hab_full}.{fl_part}{cyto_part} Range: {rng} (n = {prof.n_total})."
        )
    lines.append("")
    return lines


def collect_species_and_variety_groups(
    rows: Sequence[Mapping[str, Any]],
    audit_rows: Sequence[Mapping[str, Any]],
    det_rows: Sequence[Mapping[str, Any]],
    registries: Mapping[str, Any],
    *,
    allowed_species: Optional[Set[str]] = None,
    cytology_map: Optional[Mapping[str, str]] = None,
) -> Tuple[Dict[str, List[Mapping[str, Any]]], Dict[str, Dict[str, Any]]]:
    by_sp: Dict[str, List[Mapping[str, Any]]] = {}
    for r in rows:
        act = str(r.get("synthesis_triage_action") or r.get("triage_category") or "").strip()
        if act in EXCLUDED_TRIAGE_ACTIONS:
            continue
        sp = str(r.get("species_standardized") or "").strip()
        if not sp or not sp.startswith("Packera") or "sp. nov." in sp.lower() or sp in {"Packera", "Packera sp."}:
            continue
        nov_eid = str(r.get("novel_entity_id") or "").strip()
        if nov_eid and nov_eid.upper() not in {"NA", "NAN", "NONE", "NULL"}:
            continue
        if allowed_species is not None and sp not in allowed_species:
            continue
        by_sp.setdefault(sp, []).append(r)

    concepts_by_id = registries.get("concepts_by_id") or {}
    det_lookup: Dict[Tuple[str, str], str] = {}
    for dr in det_rows:
        cat = str(dr.get("catalogNumber") or "").strip()
        pid = str(dr.get("plant_individual_id") or "0").strip()
        rec_var = str(dr.get("recommended_infraspecific_taxon") or "").strip()
        if cat and rec_var:
            det_lookup[(cat, pid)] = rec_var

    audit_by_sp: Dict[str, List[Mapping[str, Any]]] = {}
    for ar in audit_rows:
        par = str(ar.get("parent_species") or "").strip()
        if par:
            audit_by_sp.setdefault(par, []).append(ar)

    grouped: Dict[str, List[Mapping[str, Any]]] = {}
    meta: Dict[str, Dict[str, Any]] = {}
    cyto = cytology_map or {}

    for sp, sp_rows in sorted(by_sp.items()):
        sp_audits = audit_by_sp.get(sp, [])
        valid_vars = [
            a for a in sp_audits
            if str(a.get("taxonomic_verdict") or "") in {
                "Retain_Recognized_Variety", "Retain_Recognized_Variety_Pending_Evidence",
                "Resurrect_as_Valid_Variety", "Recognize_Valid_Variety",
                "Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species",
            }
        ]
        lumped_syns: List[str] = []
        for a in sp_audits:
            if str(a.get("taxonomic_verdict") or "") in {"Retain_in_Synonymy", "Reduce_to_Synonymy"}:
                cid = str(a.get("concept_id") or "").strip()
                crow = concepts_by_id.get(cid, {})
                bas = str(crow.get("basionym_name") or a.get("canonical_concept") or "").strip()
                if bas:
                    lumped_syns.append(format_icn_italic_binomial_or_trinomial_with_author(bas))

        if not valid_vars:
            grouped[sp] = sp_rows
            meta[sp] = {
                "display_name": sp,
                "parent_species": sp,
                "lumped_synonyms": lumped_syns,
                "reported_cytotypes": cyto.get(sp, ""),
            }
            continue

        assigned_ids: Set[int] = set()
        for va in valid_vars:
            cid = str(va.get("concept_id") or "").strip()
            crow = dict(concepts_by_id.get(cid, {}))
            crow.update({k: v for k, v in va.items() if str(v or "").strip()})
            rec_name = str(va.get("recommended_packera_var_name") or va.get("canonical_concept") or "").strip()
            can_name = str(va.get("canonical_concept") or rec_name).strip()
            ep_tok = can_name.split()[-1] if can_name else ""
            bas_nm = str(crow.get("basionym_name") or "")
            v_rows: List[Mapping[str, Any]] = []
            for idx, r in enumerate(sp_rows):
                if idx in assigned_ids:
                    continue
                ck = (str(r.get("catalogNumber") or "").strip(), str(r.get("plant_individual_id") or "0").strip())
                if det_lookup.get(ck, "").startswith(can_name) or _voucher_matches_concept(r, ep_tok, bas_nm):
                    v_rows.append(r)
                    assigned_ids.add(idx)
            if v_rows:
                grouped[can_name] = v_rows
                meta[can_name] = {
                    "display_name": rec_name or can_name,
                    "parent_species": sp,
                    "concept_row": crow,
                    "is_infraspecific_or_novel": True,
                    "reported_cytotypes": cyto.get(sp, ""),
                }

        ss_rows = [r for idx, r in enumerate(sp_rows) if idx not in assigned_ids]
        if ss_rows and any(k.startswith(f"{sp} ") for k in grouped):
            aut_name = f"{sp} var. {sp.split()[1]}"
            grouped[aut_name] = ss_rows
            meta[aut_name] = {
                "display_name": aut_name,
                "parent_species": sp,
                "lumped_synonyms": lumped_syns,
                "is_infraspecific_or_novel": True,
                "reported_cytotypes": cyto.get(sp, ""),
            }
        elif sp_rows:
            grouped[sp] = sp_rows
            meta[sp] = {
                "display_name": sp,
                "parent_species": sp,
                "lumped_synonyms": lumped_syns,
                "reported_cytotypes": cyto.get(sp, ""),
            }
    return grouped, meta


def _load_cytology_map(parent_dir: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    cand = parent_dir / "01_novel_taxa_evaluation" / "_inputs" / "taxon_cytology_summary.csv"
    if cand.is_file():
        for r in read_csv_dicts(cand):
            sp = str(r.get("species_standardized") or "").strip()
            rc = str(r.get("reported_cytotypes") or "").strip()
            if sp and rc:
                out[sp] = rc
    return out


def build_monograph_genus_fsus_key_section(
    parent_dir: Path,
    species_results: Sequence[Mapping[str, Any]],
    audit_rows: Sequence[Mapping[str, Any]],
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    """Build Genus-Wide FSUS Dichotomous Key and Taxon Accounts for the Eastern NA Monograph."""
    pdir = Path(parent_dir).resolve()
    rows = read_csv_dicts(pdir / "00_genus_wide" / "02_purified_genus" / "data" / "tables" / "triage_queue.csv")
    if not rows:
        return ""
    det_rows: List[Dict[str, str]] = []
    cyto_map = _load_cytology_map(pdir)
    for sr in species_results:
        sp = str(sr.get("species") or "").strip()
        sub = str(sr.get("subdir") or "").strip()
        if sp and sr.get("reported_cytotypes") and sp not in cyto_map:
            cyto_map[sp] = str(sr.get("reported_cytotypes") or "")
        if sub:
            d_p = pdir / sub / "06_lineage_diagnosability" / "outputs" / "reports" / "curatorial_infraspecific_determinations.csv"
            det_rows.extend(read_csv_dicts(d_p))

    registries = load_taxonomy_registries(PROJECT_ROOT)
    grouped, meta = collect_species_and_variety_groups(rows, audit_rows, det_rows, registries, cytology_map=cyto_map)
    c_csv, v_csv = discover_sibling_novel_eval_files(pdir)
    if c_csv and v_csv:
        inject_qualifying_novel_entities_into_groups(grouped, meta, read_csv_dicts(c_csv), read_csv_dicts(v_csv))
    if len(grouped) < 2:
        return ""
    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    key_lines = render_fsus_indented_key_lines(profiles)
    if not key_lines:
        return ""
    acct_lines = render_fsus_taxon_accounts_lines(profiles)
    md_text = "\n".join([
        "## 5. Diagnostic Dichotomous Key to Eastern North American *Packera* (FSUS Format)",
        "",
        "I constructed the indented dichotomous key below in the style of Weakley's *Flora of the Southeastern United States* (FSUS), combining field-observable vegetative and floral states with calibrated `(10th-)25th-75th(-90th)` percentile measurements from authoritative Gold, Silver, and Type vouchers.",
        "",
        *key_lines,
        "",
        *acct_lines,
    ]).strip() + "\n"
    (pdir / "Eastern_NA_Packera_FSUS_Key.md").write_text(md_text, encoding="utf-8")
    return md_text


def build_stage6_infraspecific_fsus_key_md(
    triage_csv: Path,
    audit_csv: Optional[Path],
    det_csv: Optional[Path],
    diag_csv: Optional[Path],
    focal_taxon: str,
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    """Build Stage 6 FSUS key to validated infraspecific varieties or conformally diagnosable candidate lineages."""
    rows = read_csv_dicts(triage_csv)
    if not rows:
        return ""
    audit_rows = [
        r for r in read_csv_dicts(audit_csv)
        if not focal_taxon or str(r.get("parent_species") or "").strip() == focal_taxon
    ]
    det_rows = read_csv_dicts(det_csv)
    registries = load_taxonomy_registries(PROJECT_ROOT)
    allowed = {focal_taxon} if focal_taxon else None
    grouped, meta = collect_species_and_variety_groups(rows, audit_rows, det_rows, registries, allowed_species=allowed)
    c_csv, v_csv = discover_sibling_novel_eval_files(triage_csv)
    if c_csv and v_csv:
        inject_qualifying_novel_entities_into_groups(
            grouped, meta, read_csv_dicts(c_csv), read_csv_dicts(v_csv),
            allowed_species=allowed, single_species_only=bool(focal_taxon),
        )

    if len(grouped) < 2 and diag_csv is not None and Path(diag_csv).is_file():
        diag_rows = read_csv_dicts(diag_csv)
        formal = [
            d for d in diag_rows
            if str(d.get("recommended_rank") or "") in {"Formal_Subspecies_or_Variety", "Distinct_Species_Candidate"}
            or str(d.get("passes_conformal_diagnosability") or "").upper() == "TRUE"
        ]
        if len(formal) >= 2:
            grouped, meta = {}, {}
            by_lin: Dict[str, List[Mapping[str, Any]]] = {}
            for r in rows:
                cl = str(r.get("candidate_lineage") or "").strip()
                if cl and cl not in {"NA", "Unassigned"}:
                    by_lin.setdefault(cl, []).append(r)
            for d in diag_rows:
                cl = str(d.get("candidate_lineage") or "").strip()
                if cl in by_lin and len(by_lin[cl]) >= 5:
                    bas = str(d.get("available_basionym") or "").strip()
                    disp = f"{focal_taxon} [{cl}; {bas}]" if bas and bas != focal_taxon else f"{focal_taxon} [{cl}]"
                    grouped[cl] = by_lin[cl]
                    meta[cl] = {"display_name": disp, "parent_species": focal_taxon, "is_infraspecific_or_novel": True}

    if len(grouped) < 2:
        return ""
    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    key_lines = render_fsus_indented_key_lines(profiles)
    if not key_lines:
        return ""
    acct_lines = render_fsus_taxon_accounts_lines(profiles, heading="#### Infraspecific Taxon Accounts and Synonymy")
    ft_ital = format_icn_italic_binomial_or_trinomial(focal_taxon) if focal_taxon else "*Packera*"
    return "\n".join([
        f"### Dichotomous Key to Infraspecific Taxa in {ft_ital} (FSUS Format)",
        "",
        *key_lines,
        "",
        *acct_lines,
    ]).strip() + "\n"


def build_focal_sympatric_complex_fsus_key_md(
    focal_taxon: str,
    stage2_triage_csv: Path,
    stage6_audit_csv: Optional[Path],
    stage6_det_csv: Optional[Path],
    confusion_peers: Sequence[str],
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    return _build_focal_complex_impl(
        focal_taxon, stage2_triage_csv, stage6_audit_csv, stage6_det_csv,
        confusion_peers, collect_species_and_variety_groups,
        eastern_scope=eastern_scope, threads=threads,
    )


def build_novel_taxa_fsus_key_section(
    consensus_rows: Sequence[Mapping[str, Any]],
    voucher_rows: Sequence[Mapping[str, Any]],
    ref_triage_csv: Path,
    out_md: Optional[Path] = None,
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    return _build_novel_impl(
        consensus_rows, voucher_rows, ref_triage_csv, collect_species_and_variety_groups,
        out_md=out_md, eastern_scope=eastern_scope, threads=threads,
    )


def build_step07_run_fsus_key_section(
    triage_csv: Path,
    audit_csv: Optional[Path] = None,
    det_csv: Optional[Path] = None,
    out_md: Optional[Path] = None,
    focal_taxon: str = "",
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    """Build FSUS Dichotomous Key and Taxon Accounts for Step 07 multi-species revision summaries."""
    rows = read_csv_dicts(triage_csv)
    if not rows:
        return ""
    audit_rows = read_csv_dicts(audit_csv)
    det_rows = read_csv_dicts(det_csv)
    registries = load_taxonomy_registries(PROJECT_ROOT)
    grouped, meta = collect_species_and_variety_groups(rows, audit_rows, det_rows, registries)
    c_csv, v_csv = discover_sibling_novel_eval_files(triage_csv)
    if c_csv and v_csv:
        inject_qualifying_novel_entities_into_groups(grouped, meta, read_csv_dicts(c_csv), read_csv_dicts(v_csv))
    if len(grouped) < 2:
        if focal_taxon:
            md = build_stage6_infraspecific_fsus_key_md(
                triage_csv, audit_csv, det_csv, None, focal_taxon, eastern_scope=eastern_scope, threads=threads
            )
            if out_md and md:
                Path(out_md).write_text(md, encoding="utf-8")
            return md
        return ""
    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    key_lines = render_fsus_indented_key_lines(profiles)
    if not key_lines:
        return ""
    acct_lines = render_fsus_taxon_accounts_lines(profiles)
    md = "\n".join([
        "## Diagnostic Dichotomous Key to Evaluated *Packera* Taxa (FSUS Format)",
        "",
        *key_lines,
        "",
        *acct_lines,
    ]).strip() + "\n"
    if out_md:
        Path(out_md).parent.mkdir(parents=True, exist_ok=True)
        Path(out_md).write_text(md, encoding="utf-8")
    return md


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Generate Weakley FSUS dichotomous keys for Packera reports.")
    ap.add_argument("--mode", choices=("step07", "stage6b", "novel"), default="step07")
    ap.add_argument("--input-csv", type=Path, required=True)
    ap.add_argument("--audit-csv", type=Path, default=None)
    ap.add_argument("--det-csv", type=Path, default=None)
    ap.add_argument("--diag-csv", type=Path, default=None)
    ap.add_argument("--consensus-csv", type=Path, default=None)
    ap.add_argument("--voucher-csv", type=Path, default=None)
    ap.add_argument("--out-md", type=Path, required=True)
    ap.add_argument("--focal-taxon", type=str, default="")
    ap.add_argument("--eastern-only", action="store_true", default=True)
    ap.add_argument("-j", "--threads", type=int, default=None)
    args = ap.parse_args(argv)
    workers = args.threads if (args.threads is not None and args.threads >= 1) else resolve_max_workers()

    if args.mode == "stage6b":
        md = build_stage6_infraspecific_fsus_key_md(
            args.input_csv, args.audit_csv, args.det_csv, args.diag_csv,
            args.focal_taxon, eastern_scope=args.eastern_only, threads=workers,
        )
        args.out_md.parent.mkdir(parents=True, exist_ok=True)
        args.out_md.write_text(md, encoding="utf-8")
    elif args.mode == "novel":
        build_novel_taxa_fsus_key_section(
            read_csv_dicts(args.consensus_csv), read_csv_dicts(args.voucher_csv),
            args.input_csv, out_md=args.out_md, eastern_scope=args.eastern_only, threads=workers,
        )
    else:
        build_step07_run_fsus_key_section(
            args.input_csv, args.audit_csv, args.det_csv, args.out_md,
            args.focal_taxon, eastern_scope=args.eastern_only, threads=workers,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
