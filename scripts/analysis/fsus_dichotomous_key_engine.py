"""
Hierarchical Weakley FSUS couplet bipartition engine and parallel contrasting
lead synthesizer for North American Packera dichotomous keys.
"""

from __future__ import annotations

from typing import Callable, List, Optional, Sequence, Tuple

from scripts.analysis.fsus_taxon_profiler import (
    EXCLUDED_TRIAGE_ACTIONS,
    QUANT_FIELD_TRAITS,
    QuantSummary,
    TaxonFieldProfile,
    build_taxon_field_profiles,
    fmt_fsus_interval,
    format_fsus_inline_bracket,
)


def _group_quant_union(profs: Sequence[TaxonFieldProfile], col: str) -> Optional[QuantSummary]:
    sub = [p.quants[col] for p in profs if col in p.quants and p.quants[col].n > 0]
    if not sub:
        return None
    return QuantSummary(
        n=sum(s.n for s in sub),
        p10=min(s.p10 for s in sub),
        p25=min(s.p25 for s in sub),
        p50=sum(s.p50 for s in sub) / len(sub),
        p75=max(s.p75 for s in sub),
        p90=max(s.p90 for s in sub),
    )


def _build_empirical_trait_clauses(
    branch: Sequence[TaxonFieldProfile],
    priority_cols: Sequence[str],
    *,
    is_terminal: bool,
) -> List[str]:
    out: List[str] = []
    wanted = list(dict.fromkeys(list(priority_cols) + [
        "blade_length_mm", "blade_width_mm", "aspect_ratio", "plant_height_cm", "capitula_count", "involucre_height_mm",
    ]))
    bl = fmt_fsus_interval(_group_quant_union(branch, "blade_length_mm"), 0, "mm")
    bw = fmt_fsus_interval(_group_quant_union(branch, "blade_width_mm"), 0, "mm")
    ar = fmt_fsus_interval(_group_quant_union(branch, "aspect_ratio"), 1, "x")
    if ((bl or bw or ar) and any(c in wanted[:4] for c in ("blade_length_mm", "blade_width_mm", "aspect_ratio"))) or is_terminal:
        dims = [x for x in (f"{bl} long" if bl else "", f"{bw} wide" if bw else "", f"{ar} as long as wide" if ar else "") if x]
        if dims:
            out.append(f"basal blades {', '.join(dims)}")
    for col in wanted:
        if col in {"blade_length_mm", "blade_width_mm", "aspect_ratio"}:
            continue
        qs = _group_quant_union(branch, col)
        if qs is None:
            continue
        if col == "petiole_length_mm":
            s = fmt_fsus_interval(qs, 0, "mm")
            r_qs = _group_quant_union(branch, "petiole_to_blade_ratio")
            rs = fmt_fsus_interval(r_qs, 1, "x") if r_qs else ""
            out.append(f"basal petioles {s} long" + (f" ({rs} blade length)" if rs else ""))
        elif col == "petiole_to_blade_ratio" and "petiole_length_mm" not in wanted[:3]:
            out.append(f"basal petioles {fmt_fsus_interval(qs, 1, 'x')} blade length")
        elif col == "plant_height_cm":
            out.append(f"flowering stems {fmt_fsus_interval(qs, 0, 'cm')} tall")
        elif col == "capitula_count":
            out.append(f"heads {fmt_fsus_interval(qs, 0, '')} per corymb")
        elif col == "corymb_span_mm":
            out.append(f"corymbs {fmt_fsus_interval(qs, 1, 'cm')} across")
        elif col == "involucre_height_mm":
            out.append(f"involucres {fmt_fsus_interval(qs, 1, 'mm')} high")
        elif col == "lateral_lobe_count" and qs.p75 >= 1.0:
            out.append(f"basal lateral lobes {fmt_fsus_interval(qs, 0, '')}")
        elif col == "cauline_leaf_count" and qs.p75 >= 1.0:
            cl_len = fmt_fsus_interval(_group_quant_union(branch, "cauline_blade_length_mm"), 0, "mm")
            out.append(f"cauline leaves {fmt_fsus_interval(qs, 0, '')}" + (f", mid-cauline blades {cl_len} long" if cl_len else ""))
        elif col == "cauline_blade_length_mm":
            out.append(f"mid-cauline blades {fmt_fsus_interval(qs, 0, 'mm')} long")
        elif col == "basal_vs_cauline_length_ratio":
            out.append(f"basal blades {fmt_fsus_interval(qs, 1, 'x')} as long as mid-cauline blades")
    return out


def _describe_single_or_clade_lead(
    branch: Sequence[TaxonFieldProfile],
    other: Sequence[TaxonFieldProfile],
    split_reason: str,
    primary_traits: Sequence[str],
) -> str:
    """Synthesize field-botanical lead text combining qualitative states and calibrated measurements."""
    clauses: List[str] = []
    single = branch[0] if len(branch) == 1 else None

    if split_reason == "annual_habit":
        if any(bool(p.priors.get("is_annual")) for p in branch):
            clauses.append(
                single.priors.get("stolon_habit")
                if single and single.priors.get("stolon_habit")
                else "Plants winter annual or biennial from shallow fibrous roots, lacking a perennial caudex, rhizomes, or stolons; stems stout, hollow, striate"
            )
            clauses.append("basal and mid-cauline leaf blades deeply lyrate-pinnatifid nearly to the midrib")
        else:
            clauses.append(
                "Plants perennial from an erect or ascending caudex, rhizome, or creeping stolons; stems firm, solid or narrowly pithy"
            )
            clauses.append("basal leaf blades unlobed to 2-3-pinnatisect, cauline leaves progressively to strongly reduced upward")
    elif split_reason == "bipinnatisect_filiform":
        if any(p.priors.get("leaf_division") == "bipinnatisect_filiform" for p in branch):
            clauses.append(
                "Basal and lower cauline leaf blades 2-3-pinnatisect into numerous crowded linear to filiform ultimate segments 0.5-2.0 mm wide"
            )
        else:
            clauses.append(
                "Basal leaf blades unlobed (entire, crenate, or serrate) or 1-2-pinnatifid into broader segments >= 2.5 mm wide"
            )
    elif split_reason == "pinnatifid_hybrid":
        if any(p.priors.get("leaf_division") == "pinnatifid" for p in branch):
            clauses.append(
                "Basal leaf blades deeply 1-2-pinnatisect into oblong-lanceolate toothed segments 2-6 mm wide; high-elevation granitic domes and cliffs"
            )
        else:
            clauses.append(
                "Basal leaf blades unlobed (crenate, serrate, or dentate) or bearing only 1-3 pairs of shallow basal lateral lobes"
            )
    elif split_reason == "discoid_heads":
        if any(p.priors.get("ray_group") == "discoid" for p in branch):
            clauses.append(
                "Heads discoid (ray florets absent, or rarely short and <= 4 mm long); boreal and northern calcareous fens, marly meadows, and rock ledges"
            )
        else:
            clauses.append("Heads radiate with conspicuous yellow to orange-yellow ray florets 5-12 mm long")
    elif split_reason == "cordate_base":
        if any(p.priors.get("base_group") == "cordate" for p in branch):
            clauses.append("Basal leaf blades deeply cordate, subcordate, or abruptly truncate at base")
        else:
            clauses.append("Basal leaf blades cuneate-attenuate, oblanceolate, elliptic, or obovate-rounded at base (not cordate)")
    elif split_reason == "persistent_tomentum":
        if any(p.priors.get("vestiture_group") == "persistent_tomentose" for p in branch):
            clauses.append(
                "Abaxial basal leaf blades, petioles, lower stems, or involucral bases persistently white-tomentose, felted, or arachnoid-lanate through anthesis"
            )
        else:
            clauses.append(
                "Stems and leaf blades glabrous or glabrate at anthesis (sometimes retaining discrete white-floccose wool tufts restricted to the caudex crown and leaf axils)"
            )
    elif split_reason == "axillary_floccose":
        if any(p.priors.get("vestiture_group") == "axil_floccose_glabrate" for p in branch):
            clauses.append(
                "Caudex crown and lower leaf axils bearing persistent dense white-floccose wool tufts through anthesis; mid-cauline leaves well developed and deeply pinnatifid; corymbs many-headed and flat-topped"
            )
        else:
            clauses.append(
                "Caudex crown and leaf axils glabrous or only lightly cobwebby-glabrate at anthesis; cauline leaves fewer and remote; corymbs loosely few- to moderate-headed"
            )
    elif split_reason == "stolon_habit":
        if any(p.priors.get("stolon_group") == "stoloniferous" for p in branch):
            clauses.append(
                single.priors["stolon_habit"].capitalize()
                if single and single.priors.get("stolon_habit")
                else "Plants colonial from slender creeping leafy stolons or elongate superficial rhizomes"
            )
        else:
            clauses.append(
                single.priors["stolon_habit"].capitalize()
                if single and single.priors.get("stolon_habit")
                else "Plants solitary or cespitose from an erect or short-ascending caudex, lacking elongate creeping stolons"
            )

    if single:
        if (sh := str(single.priors.get("stolon_habit") or "")) and split_reason == "empirical_morphology":
            clauses.append(f"plants {sh}")
        if bp := str(single.priors.get("base_phrase") or ""):
            if not any(bp[:20].lower() in c.lower() or ("1-2-pinnatisect" in bp and "1-2-pinnatisect" in c) for c in clauses):
                clauses.append(f"basal leaf blades {bp}")
        if len(clauses) < 2 and (vp := str(single.priors.get("vestiture_phrase") or "")):
            clauses.append(vp)
        if len(clauses) < 2 and (fp := str(single.priors.get("floral_phrase") or "")):
            clauses.append(fp)
    elif split_reason == "empirical_morphology" and len(other) == 1:
        o_name = other[0].display_name
        if o_name == "Packera antennariifolia":
            clauses.append(
                "basal leaf blades arachnoid-lanate, cobwebby-villous, or loosely floccose (not densely bicolored silvery-felted beneath), margins crenate-serrate to lyrate-subpinnatifid throughout"
            )
        elif o_name == "Packera serpenticola":
            clauses.append(
                "plants of granitic flatrocks, sandy woodlands, prairies, or calcareous glades (not restricted to ultramafic olivine-dunite serpentine)"
            )

    trait_snippets = _build_empirical_trait_clauses(branch, primary_traits, is_terminal=(single is not None))
    for ts in trait_snippets:
        if len(clauses) >= 4:
            break
        if not any(ts[:18].lower() in c.lower() for c in clauses):
            clauses.append(ts)

    if not clauses:
        clauses.append("Plants differing in combination of foliar and floral characters")
    text = "; ".join(c.rstrip(".; ") for c in clauses if c.strip())
    return text[0].upper() + text[1:] if text else text


def _score_quant_bipartition(
    left: Sequence[TaxonFieldProfile], right: Sequence[TaxonFieldProfile]
) -> Tuple[float, List[str]]:
    trait_scores: List[Tuple[float, str]] = []
    for col, *_ in QUANT_FIELD_TRAITS:
        lq = _group_quant_union(left, col)
        rq = _group_quant_union(right, col)
        if lq is None or rq is None:
            continue
        spread = max(1e-6, (lq.p75 - lq.p25) + (rq.p75 - rq.p25))
        gap = max(0.0, max(lq.p25 - rq.p75, rq.p25 - lq.p75))
        med_sep = abs(lq.p50 - rq.p50) / spread
        iqr_bonus = 2.5 * (gap / spread)
        trait_scores.append((med_sep + iqr_bonus, col))
    trait_scores.sort(key=lambda x: (-x[0], x[1]))
    top_cols = [c for sc, c in trait_scores[:3] if sc > 0.05]
    return sum(sc for sc, _ in trait_scores[:3]), top_cols


def _choose_bipartition(
    profs: Sequence[TaxonFieldProfile],
) -> Tuple[List[TaxonFieldProfile], List[TaxonFieldProfile], str, List[str]]:
    rules: Tuple[Tuple[str, Callable[[TaxonFieldProfile], bool]], ...] = (
        ("annual_habit", lambda p: bool(p.priors.get("is_annual"))),
        ("bipinnatisect_filiform", lambda p: p.priors.get("leaf_division") == "bipinnatisect_filiform"),
        ("pinnatifid_hybrid", lambda p: p.priors.get("leaf_division") == "pinnatifid"),
        ("discoid_heads", lambda p: p.priors.get("ray_group") == "discoid"),
        ("cordate_base", lambda p: p.priors.get("base_group") == "cordate"),
        ("persistent_tomentum", lambda p: p.priors.get("vestiture_group") == "persistent_tomentose"),
        ("stolon_habit", lambda p: p.priors.get("stolon_group") == "stoloniferous"),
        ("axillary_floccose", lambda p: p.priors.get("vestiture_group") == "axil_floccose_glabrate"),
    )
    for reason, pred in rules:
        pos = [p for p in profs if pred(p)]
        neg = [p for p in profs if not pred(p)]
        if pos and neg:
            if reason == "stolon_habit" and any(p.priors.get("stolon_group") == "variable_stoloniferous" for p in neg) and len(profs) > 5:
                continue
            _, top_cols = _score_quant_bipartition(pos, neg)
            a, b = (pos, neg) if (len(pos), pos[0].taxon_key) <= (len(neg), neg[0].taxon_key) else (neg, pos)
            return list(a), list(b), reason, top_cols

    best_score = -1.0
    best_pair: Optional[Tuple[List[TaxonFieldProfile], List[TaxonFieldProfile], List[str]]] = None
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
        sc, cols = _score_quant_bipartition(left, right)
        tot = sc + 0.15 * min(len(left), len(right))
        a, b = (left, right) if (len(left), left[0].taxon_key) <= (len(right), right[0].taxon_key) else (right, left)
        if tot > best_score:
            best_score = tot
            best_pair = (list(a), list(b), cols)

    if best_pair is not None:
        return best_pair[0], best_pair[1], "empirical_morphology", best_pair[2]
    return [profs[0]], list(profs[1:]), "empirical_morphology", []


def render_fsus_indented_key_lines(profiles: Sequence[TaxonFieldProfile]) -> List[str]:
    """Render Weakley FSUS indented dichotomous key lines with matching unprimed couplet numbers."""
    ordered = sorted(profiles, key=lambda p: p.taxon_key)
    if len(ordered) < 2:
        return []
    lines: List[str] = []
    counter = [0]

    def _emit(sub: Sequence[TaxonFieldProfile], depth: int) -> None:
        counter[0] += 1
        k = counter[0]
        ind = "  " * depth
        left, right, reason, top_cols = _choose_bipartition(sub)
        lead_l = _describe_single_or_clade_lead(left, right, reason, top_cols)
        lead_r = _describe_single_or_clade_lead(right, left, reason, top_cols)

        if len(left) == 1:
            br_l = format_fsus_inline_bracket(left[0])
            lines.append(f"{ind}{k}  {lead_l} [{br_l}] ... {left[0].terminal_citation}  ")
        else:
            lines.append(f"{ind}{k}  {lead_l}.  ")
            _emit(left, depth + 1)

        if len(right) == 1:
            br_r = format_fsus_inline_bracket(right[0])
            lines.append(f"{ind}{k}  {lead_r} [{br_r}] ... {right[0].terminal_citation}  ")
        else:
            lines.append(f"{ind}{k}  {lead_r}.  ")
            _emit(right, depth + 1)

    _emit(ordered, 0)
    return lines


__all__ = [
    "EXCLUDED_TRIAGE_ACTIONS",
    "QuantSummary",
    "TaxonFieldProfile",
    "build_taxon_field_profiles",
    "fmt_fsus_interval",
    "format_fsus_inline_bracket",
    "render_fsus_indented_key_lines",
]
