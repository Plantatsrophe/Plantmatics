"""
Hierarchical Weakley FSUS multi-entry couplet graph engine for North American
Packera dichotomous keys (species-level and subordinate varietal keys).
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace
from typing import Callable, FrozenSet, List, Mapping, Optional, Sequence, Tuple

from plantmatics.publication.keys.fsus_botanical_priors import format_fsus_abbreviated_key_terminal
from plantmatics.publication.keys.fsus_lead_synthesizer import (
    score_quant_bipartition,
    synthesize_parallel_couplet_leads,
)
from plantmatics.publication.keys.fsus_taxon_profiler import (
    EXCLUDED_TRIAGE_ACTIONS,
    QUANT_FIELD_TRAITS,
    QuantSummary,
    TaxonFieldProfile,
    build_taxon_field_profiles,
    fmt_fsus_interval,
    format_fsus_inline_bracket,
)


@dataclass(frozen=True)
class CoupletLead:
    """Single lead of a Weakley FSUS dichotomous couplet in pre-order traversal."""
    couplet_id: int
    lead_num: int  # 1 or 2 (both displayed as `couplet_id.` in FSUS style)
    parent_couplet_id: Optional[int]
    indent_depth: int
    lead_text: str
    bracket_cue: str
    next_couplet_id: Optional[int]
    target_taxon: str
    target_taxon_plain: str
    target_taxon_key: str
    in_part_note: str = ""


def _clone_secondary_morph(
    prof: TaxonFieldProfile, reason: str, in_part_note: str, to_pos: bool
) -> TaxonFieldProfile:
    """Clone a polymorphic species into the alternate branch of `reason` with `(in part)` annotation."""
    new_priors = dict(prof.priors)
    if reason == "persistent_tomentum":
        new_priors["vestiture_group"] = "persistent_tomentose" if to_pos else "glabrate"
    elif reason == "stolon_habit":
        new_priors["stolon_group"] = "stoloniferous" if to_pos else "non_stoloniferous"
    elif reason == "cordate_base":
        new_priors["base_group"] = "cordate" if to_pos else "cuneate"
    # Clear polymorphic_axes on secondary morph clones so a single species never double-clones
    new_priors["polymorphic_axes"] = {}
    note = str(in_part_note or "in part").strip()
    return replace(
        prof,
        priors=new_priors,
        in_part_note=note,
        key_terminal=format_fsus_abbreviated_key_terminal(
            prof.display_name, parent_species=prof.parent_species, in_part_note=note, plain_text=False
        ),
        key_terminal_plain=format_fsus_abbreviated_key_terminal(
            prof.display_name, parent_species=prof.parent_species, in_part_note=note, plain_text=True
        ),
    )


def _choose_bipartition(
    profs: Sequence[TaxonFieldProfile],
    used_reasons: FrozenSet[str],
    *,
    allow_multi_entry: bool = True,
) -> Tuple[List[TaxonFieldProfile], List[TaxonFieldProfile], str, List[Tuple[float, float, str]]]:
    rules: Tuple[Tuple[str, Callable[[TaxonFieldProfile], bool]], ...] = (
        ("annual_habit", lambda p: bool(p.priors.get("is_annual"))),
        ("dissected_blades", lambda p: p.priors.get("leaf_division") in {"bipinnatisect_filiform", "pinnatifid"}),
        ("bipinnatisect_vs_pinnatifid", lambda p: p.priors.get("leaf_division") == "bipinnatisect_filiform"),
        ("discoid_heads", lambda p: p.priors.get("ray_group") == "discoid"),
        ("cordate_base", lambda p: p.priors.get("base_group") == "cordate"),
        ("persistent_tomentum", lambda p: p.priors.get("vestiture_group") == "persistent_tomentose"),
        ("stolon_habit", lambda p: p.priors.get("stolon_group") == "stoloniferous"),
        ("axillary_floccose", lambda p: p.priors.get("vestiture_group") == "axil_floccose_glabrate"),
    )
    for reason, pred in rules:
        if reason in used_reasons:
            continue
        pos = [p for p in profs if pred(p)]
        neg = [p for p in profs if not pred(p)]
        if not pos or not neg:
            continue
        if reason == "stolon_habit" and any(p.priors.get("stolon_group") == "variable_stoloniferous" for p in neg) and len(profs) > 5:
            continue
        pos_eff = list(pos)
        neg_eff = list(neg)
        if allow_multi_entry and len(profs) >= 3 and reason in {"cordate_base", "persistent_tomentum", "stolon_habit"}:
            for p in pos:
                poly = p.priors.get("polymorphic_axes") or {}
                if reason in poly and len(neg_eff) + 1 < len(profs):
                    neg_eff.append(_clone_secondary_morph(p, reason, str(poly[reason]), to_pos=False))
            for p in neg:
                poly = p.priors.get("polymorphic_axes") or {}
                if reason in poly and len(pos_eff) + 1 < len(profs):
                    pos_eff.append(_clone_secondary_morph(p, reason, str(poly[reason]), to_pos=True))
        _, ranked = score_quant_bipartition(pos_eff, neg_eff)
        # Keep the positive/marked diagnostic state first when sizes are <= or equal for Weakley cadence
        a, b = (pos_eff, neg_eff) if (len(pos_eff), pos_eff[0].taxon_key) <= (len(neg_eff), neg_eff[0].taxon_key) else (neg_eff, pos_eff)
        return list(a), list(b), reason, ranked

    # Prefer well-ordered curated splits for close species clades before pure numeric heuristics
    curated_peel_order = (
        "Packera antennariifolia",
        "Packera serpenticola",
        "Packera dubia",
        "Packera cymbalaria",
        "Packera obovata",
        "Packera crawfordii",
        "Packera plattensis",
        "Packera pseudaurea",
        "Packera insulae-regalis",
    )
    if len(profs) >= 3 and len({p.parent_species for p in profs}) == len(profs):
        by_sp = {p.parent_species: p for p in profs}
        for sp_peel in curated_peel_order:
            if sp_peel in by_sp:
                left_c = [by_sp[sp_peel]]
                right_c = [p for p in profs if p.parent_species != sp_peel]
                _, ranked = score_quant_bipartition(left_c, right_c)
                return left_c, right_c, "empirical_morphology", ranked

    best_score = -1.0
    best_pair: Optional[Tuple[List[TaxonFieldProfile], List[TaxonFieldProfile], List[Tuple[float, float, str]]]] = None
    candidates: List[Tuple[List[TaxonFieldProfile], List[TaxonFieldProfile]]] = [
        ([profs[idx]], [p for j, p in enumerate(profs) if j != idx]) for idx in range(len(profs))
    ]
    if len(profs) >= 4:
        for col, *_ in QUANT_FIELD_TRAITS:
            with_c = sorted((p for p in profs if col in p.quants), key=lambda x: (x.quants[col].p50, x.taxon_key))
            if len(with_c) == len(profs):
                mid = len(with_c) // 2
                candidates.append((with_c[:mid], with_c[mid:]))

    for left, right in candidates:
        if not left or not right:
            continue
        sc, ranked = score_quant_bipartition(left, right)
        tot = sc + 0.15 * min(len(left), len(right))
        a, b = (left, right) if (len(left), left[0].taxon_key) <= (len(right), right[0].taxon_key) else (right, left)
        if tot > best_score:
            best_score = tot
            best_pair = (list(a), list(b), ranked)

    if best_pair is not None:
        return best_pair[0], best_pair[1], "empirical_morphology", best_pair[2]
    return [profs[0]], list(profs[1:]), "empirical_morphology", []


def _annotate_repeated_primary_terminals(leads: List[CoupletLead]) -> List[CoupletLead]:
    """Add `(in part)` to the primary exit of any taxon that exits at >= 2 terminals in the key."""
    term_counts = Counter(ld.target_taxon_key for ld in leads if ld.target_taxon_key)
    repeated = {k for k, cnt in term_counts.items() if cnt >= 2}
    if not repeated:
        return leads
    out: List[CoupletLead] = []
    for ld in leads:
        if ld.target_taxon_key in repeated and not ld.in_part_note:
            out.append(
                replace(
                    ld,
                    in_part_note="in part",
                    target_taxon=f"{ld.target_taxon} (in part)",
                    target_taxon_plain=f"{ld.target_taxon_plain} (in part)",
                )
            )
        else:
            out.append(ld)
    return out


def build_fsus_key_graph(
    profiles: Sequence[TaxonFieldProfile],
    *,
    allow_multi_entry: bool = True,
    stage6_key_rows: Optional[Sequence[Mapping[str, Any]]] = None,
    allow_small_n: bool = False,
) -> List[CoupletLead]:
    """Build deterministic pre-order Weakley FSUS dichotomous key graph (`List[CoupletLead]`)."""
    ordered = sorted(profiles, key=lambda p: p.taxon_key)
    if len(ordered) < 2:
        return []
    leads: List[CoupletLead] = []
    counter = [0]

    def _emit(
        sub: Sequence[TaxonFieldProfile],
        depth: int,
        parent_cid: Optional[int],
        used_reasons: FrozenSet[str],
    ) -> int:
        counter[0] += 1
        k = counter[0]
        left, right, reason, ranked = _choose_bipartition(sub, used_reasons, allow_multi_entry=allow_multi_entry)
        lead_l, br_l, lead_r, br_r = synthesize_parallel_couplet_leads(
            left, right, reason, ranked, stage6_key_rows=stage6_key_rows, allow_small_n=allow_small_n
        )
        next_used = used_reasons | ({reason} if reason != "empirical_morphology" else frozenset())

        for lead_num, branch, l_txt, b_txt in ((1, left, lead_l, br_l), (2, right, lead_r, br_r)):
            if len(branch) == 1:
                prof = branch[0]
                leads.append(
                    CoupletLead(
                        couplet_id=k,
                        lead_num=lead_num,
                        parent_couplet_id=parent_cid,
                        indent_depth=depth,
                        lead_text=l_txt,
                        bracket_cue=b_txt,
                        next_couplet_id=None,
                        target_taxon=prof.key_terminal or prof.terminal_citation,
                        target_taxon_plain=prof.key_terminal_plain or prof.display_name,
                        target_taxon_key=prof.taxon_key,
                        in_part_note=prof.in_part_note,
                    )
                )
            else:
                slot_idx = len(leads)
                leads.append(
                    CoupletLead(
                        couplet_id=k,
                        lead_num=lead_num,
                        parent_couplet_id=parent_cid,
                        indent_depth=depth,
                        lead_text=l_txt,
                        bracket_cue=b_txt,
                        next_couplet_id=None,
                        target_taxon="",
                        target_taxon_plain="",
                        target_taxon_key="",
                        in_part_note="",
                    )
                )
                child_cid = _emit(branch, depth + 1, k, next_used)
                leads[slot_idx] = replace(leads[slot_idx], next_couplet_id=child_cid)
        return k

    _emit(ordered, 0, None, frozenset())
    return _annotate_repeated_primary_terminals(leads)


def render_fsus_indented_key_lines(
    profiles: Sequence[TaxonFieldProfile],
    *,
    allow_multi_entry: bool = True,
    stage6_key_rows: Optional[Sequence[Mapping[str, Any]]] = None,
    allow_small_n: bool = False,
) -> List[str]:
    """Render non-collapsing Weakley FSUS Markdown lines (`&emsp;` indents, `1.` periods, abbreviated terminals)."""
    leads = build_fsus_key_graph(
        profiles,
        allow_multi_entry=allow_multi_entry,
        stage6_key_rows=stage6_key_rows,
        allow_small_n=allow_small_n,
    )
    lines: List[str] = []
    for ld in leads:
        ind = "&emsp;" * ld.indent_depth
        cue = f" [{ld.bracket_cue}]" if ld.bracket_cue else ""
        if ld.target_taxon:
            lines.append(f"{ind}{ld.couplet_id}. {ld.lead_text}{cue} ... {ld.target_taxon}  ")
        else:
            lines.append(f"{ind}{ld.couplet_id}. {ld.lead_text}{cue}.  ")
    return lines


__all__ = [
    "CoupletLead",
    "EXCLUDED_TRIAGE_ACTIONS",
    "QuantSummary",
    "TaxonFieldProfile",
    "build_fsus_key_graph",
    "build_taxon_field_profiles",
    "fmt_fsus_interval",
    "format_fsus_inline_bracket",
    "render_fsus_indented_key_lines",
]
