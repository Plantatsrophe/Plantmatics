"""
Two-tier species and infraspecific variety cohort grouping plus Stage 6A
untypified lineage grouping for Weakley FSUS dichotomous keys.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.publication.keys.fsus_botanical_priors import (
    format_icn_italic_binomial_or_trinomial_with_author,
)
from plantmatics.publication.keys.fsus_dichotomous_key_engine import EXCLUDED_TRIAGE_ACTIONS

_SPECIES_PROMOTE_VERDICTS: Set[str] = {"Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species"}
_VALID_VARIETY_VERDICTS: Set[str] = {
    "Retain_Recognized_Variety",
    "Retain_Recognized_Variety_Pending_Evidence",
    "Resurrect_as_Valid_Variety",
    "Recognize_Valid_Variety",
}
_SYNONYM_VERDICTS: Set[str] = {"Retain_in_Synonymy", "Reduce_to_Synonymy"}


def _voucher_matches_concept(row: Mapping[str, Any], epithet: str, basionym: str) -> bool:
    ep_low = epithet.strip().lower()
    if not ep_low:
        return False
    skip_eps = {"obovatus", "obovata", "aureus", "aurea", "pauperculus", "paupercula", "var", "subsp", "ssp", "f", "forma"}
    bas_eps = [m.lower() for m in re.findall(r"\b[a-z][a-z-]{3,}\b", str(basionym or "")) if m.lower() not in skip_eps]
    cand_tokens = list(dict.fromkeys([ep_low, *bas_eps]))
    for col in ("verbatim_taxon_concept", "typified_basionym", "species_raw", "scientificName", "resurrection_basionym"):
        val = str(row.get(col) or "").strip().lower()
        if not val:
            continue
        for tok in cand_tokens:
            if re.search(rf"(?:^|[^a-z]){re.escape(tok)}(?:[^a-z]|$)", val):
                return True
    return False


def collect_two_tier_species_and_varieties(
    rows: Sequence[Mapping[str, Any]],
    audit_rows: Sequence[Mapping[str, Any]],
    det_rows: Sequence[Mapping[str, Any]],
    registries: Mapping[str, Any],
    *,
    allowed_species: Optional[Set[str]] = None,
) -> Tuple[
    Dict[str, List[Mapping[str, Any]]],
    Dict[str, Dict[str, Any]],
    Dict[str, Dict[str, List[Mapping[str, Any]]]],
    Dict[str, Dict[str, Dict[str, Any]]],
]:
    """Collect two-tier FSUS groups: species stay intact at genus rank while varieties nest under parent species."""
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

    sp_grouped: Dict[str, List[Mapping[str, Any]]] = {}
    sp_meta: Dict[str, Dict[str, Any]] = {}
    var_grouped_by_sp: Dict[str, Dict[str, List[Mapping[str, Any]]]] = {}
    var_meta_by_sp: Dict[str, Dict[str, Dict[str, Any]]] = {}

    for sp, sp_rows in sorted(by_sp.items()):
        sp_audits = audit_by_sp.get(sp, [])
        lumped_syns: List[str] = []
        for a in sp_audits:
            if str(a.get("taxonomic_verdict") or "") in _SYNONYM_VERDICTS:
                cid = str(a.get("concept_id") or "").strip()
                crow = concepts_by_id.get(cid, {})
                bas = str(crow.get("basionym_name") or a.get("basionym_name") or a.get("canonical_concept") or "").strip()
                if bas:
                    lumped_syns.append(format_icn_italic_binomial_or_trinomial_with_author(bas))

        promoted_idx: Set[int] = set()
        for va in sp_audits:
            if str(va.get("taxonomic_verdict") or "") not in _SPECIES_PROMOTE_VERDICTS:
                continue
            cid = str(va.get("concept_id") or "").strip()
            crow = {**concepts_by_id.get(cid, {}), **{k: v for k, v in va.items() if str(v or "").strip()}}
            can_name = str(va.get("canonical_concept") or va.get("recommended_packera_var_name") or "").strip()
            ep_tok = str(crow.get("epithet_key") or (can_name.split()[-1] if can_name else "")).strip()
            bas_nm = str(crow.get("basionym_name") or "")
            p_rows: List[Mapping[str, Any]] = []
            for idx, r in enumerate(sp_rows):
                if idx in promoted_idx:
                    continue
                ck = (str(r.get("catalogNumber") or "").strip(), str(r.get("plant_individual_id") or "0").strip())
                if det_lookup.get(ck, "").startswith(can_name) or _voucher_matches_concept(r, ep_tok, bas_nm):
                    p_rows.append(r)
                    promoted_idx.add(idx)
            if p_rows and ep_tok:
                sp_key_new = f"Packera {ep_tok}"
                sp_grouped[sp_key_new] = p_rows
                sp_meta[sp_key_new] = {
                    "display_name": sp_key_new,
                    "parent_species": sp_key_new,
                    "concept_row": crow,
                    "taxonomic_verdict": str(va.get("taxonomic_verdict") or ""),
                }

        rem_sp_rows = [r for idx, r in enumerate(sp_rows) if idx not in promoted_idx]
        if rem_sp_rows:
            sp_grouped[sp] = rem_sp_rows
            sp_meta[sp] = {"display_name": sp, "parent_species": sp, "lumped_synonyms": lumped_syns}

        valid_vars = [a for a in sp_audits if str(a.get("taxonomic_verdict") or "") in _VALID_VARIETY_VERDICTS]
        if valid_vars and rem_sp_rows:
            v_grp: Dict[str, List[Mapping[str, Any]]] = {}
            v_met: Dict[str, Dict[str, Any]] = {}
            var_assigned: Set[int] = set()
            for va in valid_vars:
                cid = str(va.get("concept_id") or "").strip()
                crow = {**concepts_by_id.get(cid, {}), **{k: v for k, v in va.items() if str(v or "").strip()}}
                rec_name = str(va.get("recommended_packera_var_name") or va.get("canonical_concept") or "").strip()
                can_name = str(va.get("canonical_concept") or rec_name).strip()
                ep_tok = can_name.split()[-1] if can_name else ""
                bas_nm = str(crow.get("basionym_name") or "")
                v_rows: List[Mapping[str, Any]] = []
                for idx, r in enumerate(rem_sp_rows):
                    if idx in var_assigned:
                        continue
                    ck = (str(r.get("catalogNumber") or "").strip(), str(r.get("plant_individual_id") or "0").strip())
                    if det_lookup.get(ck, "").startswith(can_name) or _voucher_matches_concept(r, ep_tok, bas_nm):
                        v_rows.append(r)
                        var_assigned.add(idx)
                if v_rows:
                    v_grp[can_name] = v_rows
                    v_met[can_name] = {
                        "display_name": rec_name or can_name,
                        "parent_species": sp,
                        "concept_row": crow,
                        "is_infraspecific_or_novel": True,
                        "taxonomic_verdict": str(va.get("taxonomic_verdict") or ""),
                    }
            ss_rows = [r for idx, r in enumerate(rem_sp_rows) if idx not in var_assigned]
            if v_grp and ss_rows:
                aut_name = f"{sp} var. {sp.split()[1]}"
                v_grp[aut_name] = ss_rows
                v_met[aut_name] = {
                    "display_name": aut_name,
                    "parent_species": sp,
                    "lumped_synonyms": lumped_syns,
                    "is_infraspecific_or_novel": True,
                }
                var_grouped_by_sp[sp] = v_grp
                var_meta_by_sp[sp] = v_met

    return sp_grouped, sp_meta, var_grouped_by_sp, var_meta_by_sp


def collect_species_and_variety_groups(
    rows: Sequence[Mapping[str, Any]],
    audit_rows: Sequence[Mapping[str, Any]],
    det_rows: Sequence[Mapping[str, Any]],
    registries: Mapping[str, Any],
    *,
    allowed_species: Optional[Set[str]] = None,
    cytology_map: Optional[Mapping[str, str]] = None,
) -> Tuple[Dict[str, List[Mapping[str, Any]]], Dict[str, Dict[str, Any]]]:
    """Return species-level groups for multi-species cohorts, or varietal groups when scoped to one polytypic species."""
    _ = cytology_map
    sp_grp, sp_met, var_grp_by_sp, var_met_by_sp = collect_two_tier_species_and_varieties(
        rows, audit_rows, det_rows, registries, allowed_species=allowed_species
    )
    if allowed_species and len(allowed_species) == 1:
        sole = next(iter(allowed_species))
        if sole in var_grp_by_sp and len(var_grp_by_sp[sole]) >= 2:
            return var_grp_by_sp[sole], var_met_by_sp[sole]
    return sp_grp, sp_met


def build_stage6a_untypified_lineage_groups(
    rows: Sequence[Mapping[str, Any]],
    diag_rows: Sequence[Mapping[str, Any]],
    focal_taxon: str,
) -> Tuple[Dict[str, List[Mapping[str, Any]]], Dict[str, Dict[str, Any]]]:
    """Build clean Weakley provisional `var. <epithet>` vs `var. 1` groups for untypified Stage 6A lineages."""
    formal = [
        d for d in diag_rows
        if str(d.get("recommended_rank") or "") in {"Formal_Subspecies_or_Variety", "Distinct_Species_Candidate"}
        or str(d.get("passes_conformal_diagnosability") or "").upper() == "TRUE"
    ]
    if len(formal) < 2:
        return {}, {}
    by_lin: Dict[str, List[Mapping[str, Any]]] = {}
    for r in rows:
        cl = str(r.get("candidate_lineage") or "").strip()
        if cl and cl not in {"NA", "Unassigned"}:
            by_lin.setdefault(cl, []).append(r)

    grouped: Dict[str, List[Mapping[str, Any]]] = {}
    meta: Dict[str, Dict[str, Any]] = {}
    sp_ep = focal_taxon.split()[1] if len(focal_taxon.split()) >= 2 else "typica"
    prov_idx = 0
    for d in diag_rows:
        cl = str(d.get("candidate_lineage") or "").strip()
        if cl not in by_lin or len(by_lin[cl]) < 5:
            continue
        rk_s = str(d.get("recommended_rank") or "").strip()
        is_typ = ("sensu_stricto" in cl.lower()) or (rk_s == "Sensu_Stricto_Typical_Lineage")
        if is_typ:
            t_key = f"{focal_taxon} var. {sp_ep}"
            c_row = {"is_untypified_lineage": True, "is_typical_lineage": True}
        else:
            prov_idx += 1
            t_key = f"{focal_taxon} var. {prov_idx}"
            c_row = {"is_untypified_lineage": True, "is_typical_lineage": False, "provisional_var_index": prov_idx}
        grouped[t_key] = by_lin[cl]
        meta[t_key] = {
            "display_name": t_key,
            "parent_species": focal_taxon,
            "concept_row": c_row,
            "is_infraspecific_or_novel": True,
            "custom_priors": {"habitat_phrase": "", "common_name": "", "polymorphic_axes": {}},
        }
    return grouped, meta
