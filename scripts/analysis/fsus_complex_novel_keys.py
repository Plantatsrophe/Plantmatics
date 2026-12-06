"""
Focused sympatric species-complex and putative novel-taxa FSUS dichotomous key
builders for Stage 2 focal complex reports and novel-entity evaluations.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from scripts.analysis.fsus_botanical_priors import (
    PROJECT_ROOT,
    format_icn_italic_binomial_or_trinomial,
    load_taxonomy_registries,
)
from scripts.analysis.fsus_dichotomous_key_engine import (
    build_taxon_field_profiles,
    render_fsus_indented_key_lines,
)


def read_csv_dicts(path: Optional[Path]) -> List[Dict[str, str]]:
    if path is None or not Path(path).is_file():
        return []
    with Path(path).open("r", encoding="utf-8", errors="replace", newline="") as fh:
        first = fh.read(4096)
        if not first.strip():
            return []
        fh.seek(0)
        return [dict(r) for r in csv.DictReader(fh) if any(str(v or "").strip() for v in r.values())]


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
    """Build focused FSUS dichotomous key separating `<Focal_Taxon>` (and its varieties) from sympatric complex peers."""
    rows = read_csv_dicts(stage2_triage_csv)
    # Supplement congener reference rows from Stage 1 discovery or parent monograph purified genus table when Stage 2 pruned congeners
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

    audit_rows = read_csv_dicts(stage6_audit_csv)
    det_rows = read_csv_dicts(stage6_det_csv)
    registries = load_taxonomy_registries(PROJECT_ROOT)
    grouped, meta = collect_groups_fn(rows, audit_rows, det_rows, registries, allowed_species=selected)
    if len(grouped) < 2:
        return ""
    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    key_lines = render_fsus_indented_key_lines(profiles)
    if not key_lines:
        return ""
    ft_ital = format_icn_italic_binomial_or_trinomial(focal_taxon)
    return "\n".join([
        f"## Diagnostic Key to {ft_ital} and Sympatric Complex Relatives (FSUS Format)",
        "",
        f"I constructed this field key to separate {ft_ital} (including any validated infraspecific varieties) from sympatric congeners and frequent herbarium confusion partners evaluated in Stage 2.",
        "",
        *key_lines,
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
    """Build FSUS Diagnostic Key Breaks keying putative novel candidate entities against sister and sympatric congeners."""
    ref_rows = read_csv_dicts(ref_triage_csv)
    if not ref_rows or not consensus_rows:
        return ""
    v_by_ent: Dict[str, List[Mapping[str, Any]]] = {}
    for vr in voucher_rows:
        eid = str(vr.get("novel_entity_id") or vr.get("catalogNumber") or "").strip()
        if eid:
            v_by_ent.setdefault(eid, []).append(vr)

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
    grouped: Dict[str, List[Mapping[str, Any]]] = {}
    meta: Dict[str, Dict[str, Any]] = {}
    for cr in active_entities:
        eid = str(cr.get("novel_entity_id") or "").strip()
        sis = str(cr.get("target_parent_or_sister") or cr.get("morph_nearest_taxon") or "").strip()
        if sis.startswith("Packera"):
            comp_species.add(sis)
        for sym in str(cr.get("sympatric_congeners") or "").split(";"):
            if sym.strip().startswith("Packera"):
                comp_species.add(sym.strip())
        rk = str(cr.get("recommended_rank") or "")
        if rk == "Recommended_New_Species":
            disp = f"***Packera*** sp. nov. [`{eid}`, aff. *{sis}*]" if sis else f"***Packera*** sp. nov. [`{eid}`]"
        elif rk == "Recommended_Infraspecific_Variety" and sis:
            disp = f"***{sis}*** var. nov. [`{eid}`] ined."
        else:
            disp = f"Putative_Novel [`{eid}`, cf. *{sis}*]" if sis else f"Putative_Novel [`{eid}`]"
        ent_vouchers = v_by_ent.get(eid) or [cr]
        sub_note = str(cr.get("substrate_contrast_note") or "")
        ent_sub_clauses = [seg.split(" vs ")[0] for seg in sub_note.split(";")]
        ent_sub_str = "; ".join(ent_sub_clauses)
        loc_tag = str(cr.get("states_counties") or "").strip()
        hab_custom = ""
        if "Calcareous_Glade" in ent_sub_str or "Carbonate_Calcareous" in ent_sub_str:
            hab_custom = f"calcareous limestone and dolostone glades and rocky barrens ({loc_tag})"
        elif "Siliciclastic_Consolidated" in ent_sub_str:
            hab_custom = f"consolidated sandstone and siliciclastic ledges ({loc_tag})"
        elif "Felsic_Granitic_Gneiss" in ent_sub_str:
            hab_custom = f"felsic granitic and gneissic outcrops ({loc_tag})"
        key_id = f"zz_novel_{eid}"
        grouped[key_id] = ent_vouchers
        meta[key_id] = {
            "display_name": disp,
            "parent_species": sis or "Packera",
            "is_infraspecific_or_novel": True,
            "custom_priors": {
                "habitat_phrase": hab_custom,
                "base_phrase": f"allied in outline to *{sis}* (edaphic divergence Z = {cr.get('edaphic_z_vs_sister', 'NA')})",
            } if hab_custom else {},
        }

    registries = load_taxonomy_registries(PROJECT_ROOT)
    sp_grouped, sp_meta = collect_groups_fn(ref_rows, [], [], registries, allowed_species=comp_species or None)
    grouped.update(sp_grouped)
    meta.update(sp_meta)
    if len(grouped) < 2:
        return ""
    profiles = build_taxon_field_profiles(grouped, meta, registries, eastern_scope=eastern_scope, threads=threads)
    key_lines = render_fsus_indented_key_lines(profiles)
    if not key_lines:
        return ""
    note_lines: List[str] = []
    if missing_morph_entities:
        note_lines = [
            "",
            f"*Note on incomplete vouchers:* Candidate entities lacking measurable basal-rosette or floral morphology (`{', '.join(missing_morph_entities)}`) are omitted from the morphological key until complete flowering vouchers are collected.",
        ]
    md = "\n".join([
        "## Provisional FSUS Diagnostic Key to Candidate Novel Entities and Sympatric Relatives",
        "",
        "I generated this provisional FSUS-style key to contrast evaluable candidate novel entities (`sp. nov.` and `var. nov. ined.`) against their nearest sister species and sympatric congeners using observable vegetative, floral, substrate, and geographic characters.",
        "",
        *key_lines,
        *note_lines,
        "",
    ]).strip() + "\n"
    if out_md:
        Path(out_md).write_text(md, encoding="utf-8")
    return md
