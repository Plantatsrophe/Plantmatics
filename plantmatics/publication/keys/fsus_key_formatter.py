"""
Two-tier Weakley FSUS dichotomous key and full taxon-account orchestrator plus
CLI entrypoint for FSUS plug-in, Eastern NA monograph, Stage 6, and Step 07 reports.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

from plantmatics.publication.keys.fsus_botanical_priors import (
    PROJECT_ROOT,
    format_icn_italic_binomial_or_trinomial,
    load_taxonomy_registries,
)
from plantmatics.publication.keys.fsus_complex_novel_keys import (
    build_focal_sympatric_complex_fsus_key_md as _build_focal_complex_impl,
    build_novel_taxa_fsus_key_section as _build_novel_impl,
    discover_sibling_novel_eval_files,
    read_csv_dicts,
)
from plantmatics.publication.keys.fsus_dichotomous_key_engine import (
    TaxonFieldProfile,
    build_fsus_key_graph,
    build_taxon_field_profiles,
    render_fsus_indented_key_lines,
)
from plantmatics.publication.keys.fsus_export_renderers import (
    atomic_write_text,
    render_fsus_taxon_accounts_lines,
    render_key_graph_markdown,
    render_two_tier_fsus_bundle,
    write_fsus_bundle_files,
)
from plantmatics.publication.keys.fsus_taxon_grouping import (
    build_stage6a_untypified_lineage_groups,
    collect_species_and_variety_groups,
    collect_two_tier_species_and_varieties,
)
from plantmatics.core.config.config import resolve_max_workers

_PACKERA_GENUS_HEADER = "Packera Á. Löve & D. Löve 1976 (Ragwort, Groundsel, Butterweed)"


def _profile_varieties_by_species(
    var_grouped_by_sp: Mapping[str, Mapping[str, Sequence[Mapping[str, Any]]]],
    var_meta_by_sp: Mapping[str, Mapping[str, Mapping[str, Any]]],
    registries: Mapping[str, Any],
    *,
    eastern_scope: bool,
    threads: Optional[int],
) -> Dict[str, List[TaxonFieldProfile]]:
    out: Dict[str, List[TaxonFieldProfile]] = {}
    for sp, v_grp in sorted(var_grouped_by_sp.items()):
        if len(v_grp) >= 2:
            out[sp] = build_taxon_field_profiles(
                v_grp, var_meta_by_sp.get(sp, {}), registries, eastern_scope=eastern_scope, threads=threads
            )
    return out


def build_monograph_genus_fsus_key_section(
    parent_dir: Path,
    species_results: Sequence[Mapping[str, Any]],
    audit_rows: Sequence[Mapping[str, Any]],
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    """Emit dual-scope two-tier FSUS bundles: FSUS Southeastern plug-in + Eastern NA Monograph (.md/.txt/.tsv)."""
    pdir = Path(parent_dir).resolve()
    rows = read_csv_dicts(pdir / "00_genus_wide" / "02_purified_genus" / "data" / "tables" / "triage_queue.csv")
    if not rows:
        return ""
    det_rows: List[Dict[str, str]] = []
    s6_key_tables: Dict[str, List[Dict[str, str]]] = {}
    for sr in species_results:
        sp = str(sr.get("species") or "").strip()
        sub = str(sr.get("subdir") or "").strip()
        if sub:
            rep_d = pdir / sub / "06_lineage_diagnosability" / "outputs" / "reports"
            det_rows.extend(read_csv_dicts(rep_d / "curatorial_infraspecific_determinations.csv"))
            if sp and (kt_p := rep_d / "dichotomous_key_character_table.csv").is_file():
                s6_key_tables[sp] = read_csv_dicts(kt_p)

    registries = load_taxonomy_registries(PROJECT_ROOT)
    sp_grp, sp_met, var_grp_by_sp, var_met_by_sp = collect_two_tier_species_and_varieties(
        rows, audit_rows, det_rows, registries
    )
    if len(sp_grp) < 2:
        return ""

    sp_profiles = build_taxon_field_profiles(sp_grp, sp_met, registries, eastern_scope=eastern_scope, threads=threads)
    var_profiles_by_sp = _profile_varieties_by_species(
        var_grp_by_sp, var_met_by_sp, registries, eastern_scope=eastern_scope, threads=threads
    )

    # Deliverable 1: FSUS Southeastern Plug-In Key & Treatment (strictly FSUS-state taxa)
    fsus_sp_profs = [p for p in sp_profiles if p.is_in_fsus]
    if len(fsus_sp_profs) >= 2:
        fsus_sp_set = {p.parent_species for p in fsus_sp_profs}
        fsus_vars = {sp: vp for sp, vp in var_profiles_by_sp.items() if sp in fsus_sp_set}
        fsus_md, fsus_txt, fsus_tsv = render_two_tier_fsus_bundle(
            genus_header=_PACKERA_GENUS_HEADER,
            key_heading_md="# Flora of the Southeastern United States (FSUS) Plug-In Treatment of *Packera*",
            key_heading_txt="Key to Packera (FSUS Southeastern Footprint)",
            intro_md=(
                "I compiled this two-tier treatment to match Weakley's *Flora of the Southeastern United States* (FSUS): "
                "the primary key identifies accepted southeastern species (using `(in part)` multi-entry leads for polymorphic taxa), "
                "each polytypic species account houses its own subordinate varietal key, and unpublished provisional candidates "
                "(`sp. 1` / `var. 1`) remain isolated in `01_novel_taxa_evaluation/Novel_Taxa_FSUS_Key.md`."
            ),
            species_profiles=fsus_sp_profs,
            varieties_by_species=fsus_vars,
            stage6_key_tables=s6_key_tables,
            fsus_only=True,
            allow_multi_entry=True,
        )
        if fsus_md:
            write_fsus_bundle_files(pdir / "FSUS_Southeastern_Packera_Key", fsus_md, fsus_txt, fsus_tsv)

    # Deliverable 2: Full Eastern North American Monograph Key & Treatment
    c_csv, _ = discover_sibling_novel_eval_files(pdir)
    prov_note = (
        " Provisional `sp. 1` and `var. 1` candidates are keyed separately in `01_novel_taxa_evaluation/Novel_Taxa_FSUS_Key.md`, "
        "and the FSUS-state plug-in bundle is exported to `FSUS_Southeastern_Packera_Key.{md,txt,tsv}`."
        if c_csv
        else " The FSUS-state plug-in bundle is exported alongside this file to `FSUS_Southeastern_Packera_Key.{md,txt,tsv}`."
    )
    ena_md, ena_txt, ena_tsv = render_two_tier_fsus_bundle(
        genus_header=_PACKERA_GENUS_HEADER,
        key_heading_md="## 5. Diagnostic Dichotomous Key to Eastern North American *Packera* (FSUS Format)",
        key_heading_txt="Key to Packera (Eastern North America)",
        intro_md=(
            "I structured this two-tier indented dichotomous key and species treatment in the exact format of Weakley's "
            "*Flora of the Southeastern United States* (FSUS), combining parallel field-observable characters with calibrated "
            "`(10th-)25th-75th(-90th)` measurements from authoritative Gold, Silver, and Type vouchers." + prov_note
        ),
        species_profiles=sp_profiles,
        varieties_by_species=var_profiles_by_sp,
        stage6_key_tables=s6_key_tables,
        fsus_only=False,
        allow_multi_entry=True,
    )
    if not ena_md:
        return ""
    write_fsus_bundle_files(pdir / "Eastern_NA_Packera_FSUS_Key", ena_md, ena_txt, ena_tsv)
    return ena_md


def build_stage6_infraspecific_fsus_key_md(
    triage_csv: Path,
    audit_csv: Optional[Path],
    det_csv: Optional[Path],
    diag_csv: Optional[Path],
    focal_taxon: str,
    *,
    key_table_csv: Optional[Path] = None,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    """Build Stage 6 FSUS key to validated varieties or Stage 6A diagnosable lineages using ranked traits."""
    rows = read_csv_dicts(triage_csv)
    if not rows:
        return ""
    audit_rows = [
        r for r in read_csv_dicts(audit_csv)
        if not focal_taxon or str(r.get("parent_species") or "").strip() == focal_taxon
    ]
    det_rows = read_csv_dicts(det_csv)
    registries = load_taxonomy_registries(PROJECT_ROOT)

    kt_path = key_table_csv
    if kt_path is None:
        for anchor in (diag_csv, audit_csv, det_csv):
            if anchor is not None and (cand := Path(anchor).parent / "dichotomous_key_character_table.csv").is_file():
                kt_path = cand
                break
    s6_key_rows = read_csv_dicts(kt_path)

    allowed = {focal_taxon} if focal_taxon else None
    _, _, var_grp_by_sp, var_met_by_sp = collect_two_tier_species_and_varieties(
        rows, audit_rows, det_rows, registries, allowed_species=allowed
    )
    grouped: Dict[str, List[Mapping[str, Any]]] = dict(var_grp_by_sp.get(focal_taxon, {})) if focal_taxon else {}
    meta: Dict[str, Dict[str, Any]] = dict(var_met_by_sp.get(focal_taxon, {})) if focal_taxon else {}

    is_provisional_s6a = False
    if len(grouped) < 2 and diag_csv is not None and Path(diag_csv).is_file():
        grouped, meta = build_stage6a_untypified_lineage_groups(rows, read_csv_dicts(diag_csv), focal_taxon)
        is_provisional_s6a = len(grouped) >= 2

    if len(grouped) < 2:
        return ""
    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    leads = build_fsus_key_graph(profiles, allow_multi_entry=False, stage6_key_rows=s6_key_rows)
    if not leads:
        return ""
    ft_ital = format_icn_italic_binomial_or_trinomial(focal_taxon) if focal_taxon else "*Packera*"
    heading = (
        f"### Provisional Key to Diagnosable Infraspecific Lineages in {ft_ital} (FSUS Format)"
        if is_provisional_s6a
        else f"### Key to the Varieties of {ft_ital} (FSUS Format)"
    )
    acct_lines = render_fsus_taxon_accounts_lines(
        profiles, heading="#### Infraspecific Taxon Accounts and Synonymy", fsus_only=False, include_morph=True
    )
    return "\n".join([heading, "", *render_key_graph_markdown(leads), "", *acct_lines]).strip() + "\n"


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
    """Build two-tier FSUS key and accounts for Step 07 multi-species revision summaries plus `.txt`/`.tsv`."""
    rows = read_csv_dicts(triage_csv)
    if not rows:
        return ""
    audit_rows = read_csv_dicts(audit_csv)
    det_rows = read_csv_dicts(det_csv)
    registries = load_taxonomy_registries(PROJECT_ROOT)
    sp_grp, sp_met, var_grp_by_sp, var_met_by_sp = collect_two_tier_species_and_varieties(
        rows, audit_rows, det_rows, registries
    )
    if len(sp_grp) < 2:
        if focal_taxon:
            md = build_stage6_infraspecific_fsus_key_md(
                triage_csv, audit_csv, det_csv, None, focal_taxon, eastern_scope=eastern_scope, threads=threads
            )
            if out_md and md:
                atomic_write_text(Path(out_md), md)
            return md
        return ""

    sp_profiles = build_taxon_field_profiles(sp_grp, sp_met, registries, eastern_scope=eastern_scope, threads=threads)
    var_profiles_by_sp = _profile_varieties_by_species(
        var_grp_by_sp, var_met_by_sp, registries, eastern_scope=eastern_scope, threads=threads
    )
    md, txt, tsv = render_two_tier_fsus_bundle(
        genus_header=_PACKERA_GENUS_HEADER,
        key_heading_md="## Diagnostic Dichotomous Key to Evaluated *Packera* Taxa (FSUS Format)",
        key_heading_txt="Key to Evaluated Packera Taxa",
        intro_md="",
        species_profiles=sp_profiles,
        varieties_by_species=var_profiles_by_sp,
        fsus_only=False,
        allow_multi_entry=True,
    )
    if out_md and md:
        write_fsus_bundle_files(Path(out_md), md, txt, tsv)
    return md


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Generate Weakley FSUS dichotomous keys for Packera reports.")
    ap.add_argument("--mode", choices=("step07", "stage6b", "novel"), default="step07")
    ap.add_argument("--input-csv", type=Path, required=True)
    ap.add_argument("--audit-csv", type=Path, default=None)
    ap.add_argument("--det-csv", type=Path, default=None)
    ap.add_argument("--diag-csv", type=Path, default=None)
    ap.add_argument("--key-table-csv", type=Path, default=None)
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
            args.focal_taxon, key_table_csv=args.key_table_csv, eastern_scope=args.eastern_only, threads=workers,
        )
        atomic_write_text(args.out_md, md)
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


__all__ = [
    "build_focal_sympatric_complex_fsus_key_md",
    "build_monograph_genus_fsus_key_section",
    "build_novel_taxa_fsus_key_section",
    "build_stage6_infraspecific_fsus_key_md",
    "build_step07_run_fsus_key_section",
    "collect_species_and_variety_groups",
    "collect_two_tier_species_and_varieties",
    "main",
    "read_csv_dicts",
    "render_fsus_indented_key_lines",
    "render_fsus_taxon_accounts_lines",
]

if __name__ == "__main__":
    raise SystemExit(main())
