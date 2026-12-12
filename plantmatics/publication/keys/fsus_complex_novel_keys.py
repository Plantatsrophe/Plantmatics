"""
Focused sympatric species-complex and provisional novel-taxa FSUS dichotomous key
builders with geometry-grounded novel foliar priors and clean Weakley sp. 1 / var. 1 syntax.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.publication.keys.fsus_botanical_priors import (
    PROJECT_ROOT,
    format_icn_italic_binomial_or_trinomial,
    load_taxonomy_registries,
)
from plantmatics.publication.keys.fsus_novel_verbatim_priors import (
    _novel_entity_habitat_and_foliar_priors,
    short_loc_label as _short_loc_label,
)
from plantmatics.publication.keys.fsus_dichotomous_key_engine import (
    build_fsus_key_graph,
    build_taxon_field_profiles,
)
from plantmatics.publication.keys.fsus_export_renderers import (
    build_floramanager_tsv_rows,
    render_fsus_taxon_accounts_lines,
    render_key_graph_markdown,
    render_key_graph_plaintext,
    write_fsus_bundle_files,
)

QUALIFYING_NOVEL_KEY_RANKS: Set[str] = {
    "Recommended_New_Species",
    "Candidate_New_Species_Pending_DNA",
    "Recommended_Infraspecific_Variety",
}


def read_csv_dicts(path: Optional[Path]) -> List[Dict[str, str]]:
    if path is None or not Path(path).is_file():
        return []
    with Path(path).open("r", encoding="utf-8", errors="replace", newline="") as fh:
        first = fh.read(4096)
        if not first.strip():
            return []
        fh.seek(0)
        return [dict(r) for r in csv.DictReader(fh) if any(str(v or "").strip() for v in r.values())]


def discover_sibling_novel_eval_files(anchor_path: Optional[Path]) -> Tuple[Optional[Path], Optional[Path]]:
    """Locate `01_novel_taxa_evaluation` summary and voucher CSVs inside the same monograph parent run."""
    if anchor_path is None:
        return None, None
    cur = Path(anchor_path).resolve()
    start_dir = cur if cur.is_dir() else cur.parent
    for cand_root in [start_dir, *list(start_dir.parents)[:5]]:
        nov_dir = cand_root / "01_novel_taxa_evaluation"
        c_csv = nov_dir / "Novel_Taxa_Consensus_Summary.csv"
        v_csv = nov_dir / "Novel_Taxa_Voucher_Details.csv"
        if c_csv.is_file() and v_csv.is_file():
            return c_csv, v_csv
    return None, None


def inject_qualifying_novel_entities_into_groups(
    grouped: Dict[str, List[Mapping[str, Any]]],
    meta: Dict[str, Dict[str, Any]],
    novel_consensus_rows: Sequence[Mapping[str, Any]],
    novel_voucher_rows: Sequence[Mapping[str, Any]],
    *,
    allowed_species: Optional[Set[str]] = None,
    single_species_only: bool = False,
    include_indeterminate: bool = False,
) -> None:
    """Inject provisional `sp. 1` and `var. 1` entities strictly into provisional novel-taxa keys."""
    if not novel_consensus_rows:
        return
    v_by_ent: Dict[str, List[Mapping[str, Any]]] = {}
    for vr in novel_voucher_rows:
        eid = str(vr.get("novel_entity_id") or vr.get("catalogNumber") or "").strip()
        if eid:
            v_by_ent.setdefault(eid, []).append(vr)

    sp_counter = 0
    var_counters: Dict[str, int] = {}
    parents_with_novel_vars: Set[str] = set()

    def _keep(cr: Mapping[str, Any]) -> bool:
        rk = str(cr.get("recommended_rank") or "").strip()
        sm = str(cr.get("stream_morphology") or "").strip()
        if sm in {"", "MISSING", "NA"} or rk == "Conspecific_Synonym":
            return False
        return True if include_indeterminate else (rk in QUALIFYING_NOVEL_KEY_RANKS)

    qualifying = sorted(
        (cr for cr in novel_consensus_rows if _keep(cr)),
        key=lambda r: (
            0 if str(r.get("recommended_rank") or "") in QUALIFYING_NOVEL_KEY_RANKS else 1,
            str(r.get("target_parent_or_sister") or ""),
            str(r.get("novel_entity_id") or ""),
        ),
    )
    for cr in qualifying:
        eid = str(cr.get("novel_entity_id") or "").strip()
        rk = str(cr.get("recommended_rank") or "").strip()
        sis = str(cr.get("target_parent_or_sister") or cr.get("morph_nearest_taxon") or "").strip()
        sym_set = {s.strip() for s in str(cr.get("sympatric_congeners") or "").split(";") if s.strip().startswith("Packera")}

        is_var_level = (rk == "Recommended_Infraspecific_Variety") or (
            include_indeterminate and rk not in QUALIFYING_NOVEL_KEY_RANKS and sis.startswith("Packera ")
        )
        if is_var_level and sis.startswith("Packera "):
            if allowed_species is not None and sis not in allowed_species:
                continue
            var_counters[sis] = var_counters.get(sis, 0) + 1
            n_idx = var_counters[sis]
            parents_with_novel_vars.add(sis)
            t_key = f"{sis} var. nov_{n_idx}_{eid}"
            eff_rk = "Recommended_Infraspecific_Variety"
        else:
            if allowed_species is not None:
                if single_species_only and sis not in allowed_species:
                    continue
                if not single_species_only and sis not in allowed_species and not (sym_set & allowed_species):
                    continue
            sp_counter += 1
            n_idx = sp_counter
            t_key = f"Packera sp_nov_{n_idx}_{eid}"
            eff_rk = "Recommended_New_Species"

        ent_vouchers = v_by_ent.get(eid) or [cr]
        uniq_cats = {
            str(v.get("catalogNumber") or "").strip().upper()
            for v in ent_vouchers
            if str(v.get("catalogNumber") or "").strip()
        }
        n_uniq_v = len(uniq_cats) or int(float(str(cr.get("n_vouchers") or len(ent_vouchers))))
        c_row = {
            "is_novel_entity": True,
            "recommended_rank": eff_rk,
            "raw_recommended_rank": rk,
            "novel_entity_id": eid,
            "novel_index": n_idx,
            "n_unique_vouchers": n_uniq_v,
            "short_loc": _short_loc_label(str(cr.get("states_counties") or "")),
            "catalog_numbers": str(cr.get("catalog_numbers") or eid),
        }
        grouped[t_key] = list(ent_vouchers)
        meta[t_key] = {
            "display_name": sis if sis.startswith("Packera ") else "Packera",
            "parent_species": sis if sis.startswith("Packera ") else "Packera",
            "concept_row": c_row,
            "is_infraspecific_or_novel": True,
            "custom_priors": _novel_entity_habitat_and_foliar_priors(cr, ent_vouchers, sis),
        }

    # Promote parent species to ICN Art. 26.1 autonym ONLY inside this provisional novel key
    for par_sp in sorted(parents_with_novel_vars):
        if par_sp in grouped:
            sp_rows = grouped.pop(par_sp)
            old_m = meta.pop(par_sp, {})
            aut_name = f"{par_sp} var. {par_sp.split()[1]}"
            grouped[aut_name] = sp_rows
            meta[aut_name] = {
                **old_m,
                "display_name": aut_name,
                "parent_species": par_sp,
                "is_infraspecific_or_novel": True,
                "preserve_species_range": True,
            }


def build_focal_sympatric_complex_fsus_key_md(
    focal_taxon: str,
    stage2_triage_csv: Path,
    stage6_audit_csv: Optional[Path],
    stage6_det_csv: Optional[Path],
    confusion_peers: Sequence[str],
    collect_groups_fn: Callable[..., Tuple[Dict[str, List[Mapping[str, Any]]], Dict[str, Dict[str, Any]]]],
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    """Build strictly species-level FSUS key separating `<Focal_Taxon>` from sympatric complex peers."""
    rows = read_csv_dicts(stage2_triage_csv)
    s2_path = Path(stage2_triage_csv).resolve()
    for sup_cand in (
        s2_path.parents[4] / "00_genus_wide" / "02_purified_genus" / "data" / "tables" / "triage_queue.csv",
        s2_path.parents[3] / "01_eastern_discovery" / "data" / "tables" / "triage_queue.csv",
    ):
        if sup_cand.is_file():
            existing_sp = {
                str(r.get("species_standardized") or "").strip()
                for r in rows
                if str(r.get("synthesis_triage_action") or r.get("triage_category") or "").strip()
                not in {"Misidentification_Reassign", "Contact_Zone_Hybrid", "Spatial_Outlier_Quarantine"}
            }
            for sr in read_csv_dicts(sup_cand):
                ssp = str(sr.get("species_standardized") or "").strip()
                if ssp and ssp != focal_taxon and ssp not in existing_sp:
                    rows.append(sr)
            break
    if not rows:
        return ""
    present_sp = sorted({
        str(r.get("species_standardized") or "").strip()
        for r in rows
        if str(r.get("species_standardized") or "").strip().startswith("Packera")
        and "sp. nov." not in str(r.get("species_standardized") or "").lower()
    })
    if len(present_sp) <= 10:
        selected = set(present_sp)
    else:
        selected = {focal_taxon}
        for p in confusion_peers:
            if p in present_sp and len(selected) < 9:
                selected.add(p)
        for p in present_sp:
            if len(selected) >= 6:
                break
            selected.add(p)

    registries = load_taxonomy_registries(PROJECT_ROOT)
    # Keep sympatric peer key strictly species-level (never mix non-focal varieties or provisional var. 1..3)
    grouped, meta = collect_groups_fn(rows, [], [], registries, allowed_species=selected)
    if len(grouped) < 2:
        return ""
    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    leads = build_fsus_key_graph(profiles, allow_multi_entry=True)
    if not leads:
        return ""
    ft_ital = format_icn_italic_binomial_or_trinomial(focal_taxon)
    return "\n".join([
        f"## Diagnostic Key to {ft_ital} and Sympatric Complex Relatives (FSUS Format)",
        "",
        f"I constructed this species-level field key to separate {ft_ital} from sympatric congeners and frequent herbarium confusion partners evaluated in Stage 2 (any validated or provisional infraspecific splits within {ft_ital} appear under the focal species infraspecific key above).",
        "",
        *render_key_graph_markdown(leads),
        "",
    ]).strip() + "\n"


def build_novel_taxa_fsus_key_section(
    consensus_rows: Sequence[Mapping[str, Any]],
    voucher_rows: Sequence[Mapping[str, Any]],
    ref_triage_csv: Path,
    collect_groups_fn: Callable[..., Tuple[Dict[str, List[Mapping[str, Any]]], Dict[str, Dict[str, Any]]]],
    out_md: Optional[Path] = None,
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> str:
    """Build provisional FSUS key (`sp. 1` / `var. 1`) for evaluable candidate novel entities plus `.txt`/`.tsv`."""
    ref_rows = read_csv_dicts(ref_triage_csv)
    if not ref_rows or not consensus_rows:
        return ""

    active_entities = [
        cr for cr in consensus_rows
        if str(cr.get("recommended_rank") or "") != "Conspecific_Synonym"
        and str(cr.get("stream_morphology") or "") != "MISSING"
    ]
    missing_morph_entities = [
        str(cr.get("novel_entity_id") or "").strip()
        for cr in consensus_rows
        if str(cr.get("recommended_rank") or "") != "Conspecific_Synonym"
        and str(cr.get("stream_morphology") or "") == "MISSING"
    ]
    if not active_entities:
        return ""

    comp_species: Set[str] = set()
    for cr in active_entities:
        sis = str(cr.get("target_parent_or_sister") or cr.get("morph_nearest_taxon") or "").strip()
        if sis.startswith("Packera"):
            comp_species.add(sis)
        for sym in str(cr.get("sympatric_congeners") or "").split(";"):
            if sym.strip().startswith("Packera"):
                comp_species.add(sym.strip())

    registries = load_taxonomy_registries(PROJECT_ROOT)
    grouped, meta = collect_groups_fn(ref_rows, [], [], registries, allowed_species=comp_species or None)
    inject_qualifying_novel_entities_into_groups(
        grouped, meta, active_entities, voucher_rows, allowed_species=None, include_indeterminate=True
    )
    if len(grouped) < 2:
        return ""

    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    leads = build_fsus_key_graph(profiles, allow_multi_entry=False, allow_small_n=True)
    if not leads:
        return ""

    nov_profs = [p for p in profiles if "var. nov_" in p.taxon_key or "sp_nov_" in p.taxon_key]
    acct_lines = render_fsus_taxon_accounts_lines(
        nov_profs, heading="### Provisional Candidate Entity Accounts", fsus_only=False, include_morph=True
    )
    note_lines: List[str] = []
    if missing_morph_entities:
        note_lines = [
            f"*Note on incomplete vouchers:* Candidate entities lacking measurable basal-rosette or floral morphology (`{', '.join(missing_morph_entities)}`) are omitted from the morphological key until complete flowering vouchers are collected.",
            "",
        ]

    md = "\n".join([
        "## Provisional FSUS Diagnostic Key to Candidate Novel Entities and Sympatric Relatives",
        "",
        "I generated this provisional FSUS-style key to contrast evaluable candidate novel entities (`P. sp. 1` and `P. <species> var. 1`) against their nearest sister species and sympatric congeners using observable vegetative, floral, substrate, and geographic characters. Provisional candidates remain isolated from the primary FSUS plug-in key until formal typification and publication.",
        "",
        *render_key_graph_markdown(leads),
        "",
        *acct_lines,
        *note_lines,
    ]).strip() + "\n"

    if out_md:
        txt = "\n".join([
            "Provisional Key to Candidate Novel Packera Entities and Sympatric Relatives",
            "",
            *render_key_graph_plaintext(leads),
            "",
        ]).strip() + "\n"
        tsv_rows = build_floramanager_tsv_rows(leads, key_scope="provisional_novel", parent_species="Packera")
        write_fsus_bundle_files(Path(out_md), md, txt, tsv_rows)
    return md
