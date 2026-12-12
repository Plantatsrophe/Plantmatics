"""
Strict parallel organ-slot couplet lead synthesizer and Stage 6 diagnostic
trait-to-prose translator for Weakley FSUS dichotomous keys.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.publication.keys.fsus_botanical_priors import STAGE6_TRAIT_PROSE_CONTRASTS
from plantmatics.publication.keys.fsus_taxon_profiler import (
    QUANT_FIELD_TRAITS,
    QuantSummary,
    TaxonFieldProfile,
    fmt_fsus_interval,
    format_fsus_inline_bracket,
)

# Organ family grouping so redundant Stage 6 CV proxies (e.g. 3 wool metrics) yield one crisp contrast
_STAGE6_ORGAN_FAMILY: Dict[str, str] = {
    "vest_wool_whiteness_idx": "vestiture",
    "vest_white_wool_frac": "vestiture",
    "abaxial_cie_l_sheet_delta": "vestiture",
    "basal_cordate_index": "blade_base",
    "base_angle_deg": "blade_base",
    "apex_angle_deg": "blade_apex",
    "sinus_indentation_ratio": "blade_margin",
    "stolon_bridge_score": "habit",
    "phyllary_tip_melanism_l": "involucre",
}

_QUANT_META: Dict[str, Tuple[str, int]] = {
    col: (unit, dec) for col, unit, _sc, dec, _cal, _bas in QUANT_FIELD_TRAITS
}


def group_quant_union(profs: Sequence[TaxonFieldProfile], col: str) -> Optional[QuantSummary]:
    """Pool quantile summaries across a branch of taxa for one quantitative field trait."""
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


def score_quant_bipartition(
    left: Sequence[TaxonFieldProfile], right: Sequence[TaxonFieldProfile]
) -> Tuple[float, List[Tuple[float, float, str]]]:
    """Score quantitative separation between two branches; returns `(total, [(score, gap, col), ...])`."""
    ranked: List[Tuple[float, float, str]] = []
    for col, *_ in QUANT_FIELD_TRAITS:
        lq = group_quant_union(left, col)
        rq = group_quant_union(right, col)
        if lq is None or rq is None:
            continue
        spread = max(1e-6, (lq.p75 - lq.p25) + (rq.p75 - rq.p25))
        gap = max(0.0, max(lq.p25 - rq.p75, rq.p25 - lq.p75))
        med_sep = abs(lq.p50 - rq.p50) / spread
        iqr_bonus = 2.5 * (gap / spread)
        ranked.append((med_sep + iqr_bonus, gap, col))
    ranked.sort(key=lambda x: (-x[0], x[2]))
    return sum(sc for sc, _, _ in ranked[:3]), ranked


def _format_single_quant_slot(
    qs: Optional[QuantSummary], col: str, *, min_n: int = 3
) -> str:
    if qs is None or qs.n < min_n:
        return ""
    unit, dec = _QUANT_META.get(col, ("", 0))
    iv = fmt_fsus_interval(qs, dec, unit)
    if not iv:
        return ""
    pfx = "ca. " if qs.n < 3 else ""
    if col == "blade_length_mm":
        return f"basal leaf blades {pfx}{iv} long"
    if col == "blade_width_mm":
        return f"basal leaf blades {pfx}{iv} wide"
    if col == "aspect_ratio":
        return f"basal leaf blades {pfx}{iv} as long as wide"
    if col == "petiole_length_mm":
        return f"basal petioles {pfx}{iv} long"
    if col == "petiole_to_blade_ratio":
        return f"basal petioles {pfx}{iv} blade length"
    if col == "plant_height_cm":
        return f"flowering stems {pfx}{iv} tall"
    if col == "capitula_count":
        return f"heads {pfx}{iv} per corymb"
    if col == "corymb_span_mm":
        return f"corymbs {pfx}{iv} across"
    if col == "involucre_height_mm":
        return f"involucres {pfx}{iv} high"
    if col == "lateral_lobe_count":
        return f"basal lateral lobes {pfx}{iv}"
    if col == "cauline_leaf_count":
        return f"cauline leaves {pfx}{iv}"
    if col == "cauline_blade_length_mm":
        return f"mid-cauline leaf blades {pfx}{iv} long"
    if col == "basal_vs_cauline_length_ratio":
        return f"basal blades {pfx}{iv} as long as mid-cauline blades"
    return ""


def _qualitative_backbone_pair(
    left: Sequence[TaxonFieldProfile],
    right: Sequence[TaxonFieldProfile],
    split_reason: str,
) -> Optional[Tuple[str, str]]:
    """Return strictly parallel primary qualitative contrast for backbone morphological splits."""
    if split_reason == "annual_habit":
        l_ann = any(bool(p.priors.get("is_annual")) for p in left)
        ann = (
            "Plants winter annual (rarely biennial) from shallow fibrous roots, lacking a perennial caudex, "
            "rhizomes, or stolons; stems stout, hollow, prominently striate; mid-cauline leaves ample, deeply lyrate-pinnatifid, only gradually reduced upward"
        )
        per = (
            "Plants perennial from an erect or ascending caudex, rhizome, or creeping stolons; "
            "stems firm, solid or narrowly pithy; mid-cauline leaves progressively to strongly reduced upward"
        )
        return (ann, per) if l_ann else (per, ann)

    if split_reason == "dissected_blades":
        l_dis = any(p.priors.get("leaf_division") in {"bipinnatisect_filiform", "pinnatifid"} for p in left)
        dis = "Basal and lower cauline leaf blades 1-3-pinnatisect nearly to the midrib into narrow linear, filiform, or oblong-lanceolate segments 0.5-6.0 mm wide"
        und = "Basal leaf blades simple and unlobed (margins crenate, serrate, or dentate), or shallowly lyrate-subpinnatifid only near the blade base with broad terminal blades >= 8 mm wide"
        return (dis, und) if l_dis else (und, dis)

    if split_reason == "bipinnatisect_vs_pinnatifid":
        l_fil = any(p.priors.get("leaf_division") == "bipinnatisect_filiform" for p in left)
        fil = "Ultimate leaf segments crowded, linear to filiform, 0.5-2.0 mm wide (resembling Achillea millefolium)"
        bro = "Ultimate leaf segments oblong-lanceolate, sharply toothed, 2.0-6.0 mm wide"
        return (fil, bro) if l_fil else (bro, fil)

    if split_reason == "discoid_heads":
        l_dsc = any(p.priors.get("ray_group") == "discoid" for p in left)
        dsc = "Heads discoid (ray florets absent, or rarely short and <= 4 mm long); involucres 6-10 mm high"
        rad = "Heads radiate with conspicuous yellow to orange-yellow ray florets 5-12 mm long; involucres 4-8 mm high"
        return (dsc, rad) if l_dsc else (rad, dsc)

    if split_reason == "cordate_base":
        l_cor = any(p.priors.get("base_group") == "cordate" for p in left)
        cor = "Basal leaf blades deeply cordate, subcordate, or abruptly truncate at base"
        cun = "Basal leaf blades cuneate-attenuate, oblanceolate, elliptic, or obovate-tapering at base (neither cordate nor abruptly truncate)"
        return (cor, cun) if l_cor else (cun, cor)

    if split_reason == "persistent_tomentum":
        l_tom = any(p.priors.get("vestiture_group") == "persistent_tomentose" for p in left)
        tom = "Lower stems, petioles, involucral bases, or abaxial basal leaf blades persistently white-tomentose, felted, or arachnoid-lanate through anthesis"
        glb = "Stems and basal leaf blades glabrous or glabrate at anthesis (sometimes retaining discrete white-floccose wool tufts restricted to the caudex crown and leaf axils)"
        return (tom, glb) if l_tom else (glb, tom)

    if split_reason == "stolon_habit":
        l_sto = any(p.priors.get("stolon_group") == "stoloniferous" for p in left)
        sto = "Plants colonial, producing slender creeping leafy stolons or elongate superficial rhizomes"
        nst = "Plants solitary or cespitose from an erect or short-ascending caudex, lacking elongate creeping stolons"
        return (sto, nst) if l_sto else (nst, sto)

    if split_reason == "axillary_floccose":
        l_ax = any(p.priors.get("vestiture_group") == "axil_floccose_glabrate" for p in left)
        ax = "Caudex crown and lower leaf axils bearing persistent dense white-floccose wool tufts through anthesis; mid-cauline leaves well developed and deeply pinnatifid; corymbs many-headed and flat-topped"
        no = "Caudex crown and leaf axils glabrous or only lightly cobwebby-glabrate at anthesis; cauline leaves fewer and remote; corymbs loosely few- to moderate-headed"
        return (ax, no) if l_ax else (no, ax)

    return None


def _curated_species_contrast_pair(
    left: Sequence[TaxonFieldProfile], right: Sequence[TaxonFieldProfile]
) -> Optional[Tuple[str, str]]:
    """Return botanical parallel contrast for closely allied Packera species pairs and clades."""
    l_names = {p.parent_species for p in left}
    r_names = {p.parent_species for p in right}
    if l_names == r_names:
        return None

    def _match(sp_a: str, sp_b_set: Set[str]) -> Optional[bool]:
        if l_names == {sp_a} and r_names <= sp_b_set:
            return True
        if r_names == {sp_a} and l_names <= sp_b_set:
            return False
        return None

    # Discoid boreal pair
    if (m := _match("Packera pauciflora", {"Packera indecora"})) is not None:
        a = "Heads 2-8, disc corollas orange-red to saffron; phyllaries conspicuously dark purple- or wine-suffused; basal leaf blades thick, succulent-fleshy, margins shallowly crenate-dentate"
        b = "Heads usually 6-20, disc corollas yellow; phyllaries green or only purple-flecked at tips; basal leaf blades thinner, margins sharply serrate to dentate"
        return (a, b) if m else (b, a)

    # Annual pair
    if (m := _match("Packera glabella", {"Packera tampicana"})) is not None:
        a = "Stems stout, hollow, lustrous; basal leaf blades lyrate-pinnatifid with rounded-crenate lobes"
        b = "Stems slender, solid or narrowly fistulose; basal leaf blades deeply pinnatifid with narrow sharply toothed lateral lobes"
        return (a, b) if m else (b, a)

    # Cordate stoloniferous pair: P. aurea vs P. pseudaurea
    if (m := _match("Packera aurea", {"Packera pseudaurea"})) is not None:
        a = "Basal leaf blades broadly ovate to orbicular-reniform, deeply and symmetrically cordate at base, rounded at apex, margins crenate-dentate"
        b = "Basal leaf blades ovate-oblong to elliptic-lanceolate, truncate to shallowly subcordate at base, margins sharply serrate-dentate"
        return (a, b) if m else (b, a)

    # Tomentose clade: P. antennariifolia vs others
    tom_all = {"Packera dubia", "Packera plattensis", "Packera serpenticola", "Packera paupercula"}
    if (m := _match("Packera antennariifolia", tom_all)) is not None:
        a = "Basal leaf blades strongly bicolored, densely felted silvery-white tomentose beneath and dark green glabrescent above, margins 3-7-toothed toward apex or subentire; cauline leaves few and linear-bractiform"
        b = "Basal leaf blades loosely white-lanate, floccose, or cobwebby on one or both surfaces (not densely bicolored silvery-felted beneath), margins crenate-serrate to lyrate-subpinnatifid throughout; cauline leaves larger, pinnatifid"
        return (a, b) if m else (b, a)

    # Tomentose clade: P. serpenticola vs others
    if (m := _match("Packera serpenticola", {"Packera dubia", "Packera plattensis", "Packera paupercula"})) is not None:
        a = "Basal leaf blades coriaceous, obovate to elliptic-oblanceolate, rounded-obtuse at apex; peduncles and phyllaries densely arachnoid-villous"
        b = "Basal leaf blades herbaceous to moderately thick, ovate-lanceolate, elliptic, or narrowly oblanceolate; phyllaries glabrous to sparsely floccose near base"
        return (a, b) if m else (b, a)

    # Tomentose clade: P. dubia vs P. plattensis / P. paupercula
    if (m := _match("Packera dubia", {"Packera plattensis", "Packera paupercula"})) is not None:
        a = "Basal leaf blades thick-textured, ovate-lanceolate to oblong-oblanceolate, obtuse to truncate-cuneate at base, unlobed, densely white-lanate on long woolly petioles; mid-cauline leaves strongly reduced and remote"
        b = "Basal leaf blades thinner, elliptic to narrowly oblanceolate, cuneate-attenuate at base, sharply serrate-dentate or lyrate-subpinnatifid near base; mid-cauline leaves more developed"
        return (a, b) if m else (b, a)

    # P. plattensis vs P. paupercula (both in tomentose and glabrate branches)
    if (m := _match("Packera plattensis", {"Packera paupercula", "Packera crawfordii", "Packera cymbalaria", "Packera insulae-regalis", "Packera obovata", "Packera pseudaurea"})) is not None:
        a = "Basal leaf blades sharply serrate-dentate and frequently lyrate-subpinnatifid near base; mid-cauline leaves well developed, deeply pinnatifid with sharply toothed lobes"
        b = "Basal leaf blades crenate-serrate to subentire, unlobed at base; mid-cauline leaves strongly reduced and remote"
        return (a, b) if m else (b, a)

    # Stoloniferous non-cordate clade: P. obovata vs others
    if (m := _match("Packera obovata", {"Packera paupercula", "Packera pseudaurea", "Packera crawfordii", "Packera cymbalaria", "Packera insulae-regalis", "Packera plattensis"})) is not None:
        a = "Basal leaf blades broadly obovate to suborbicular, rounded at apex, broadly tapering-decurrent along winged petioles"
        b = "Basal leaf blades narrowly oblanceolate, elliptic, or ovate-oblong, obtuse to subacute at apex, on distinct unwinged petioles"
        return (a, b) if m else (b, a)

    # Glabrate non-stoloniferous cuneate clade: P. cymbalaria vs others
    if (m := _match("Packera cymbalaria", {"Packera crawfordii", "Packera paupercula", "Packera insulae-regalis", "Packera obovata", "Packera plattensis", "Packera pseudaurea"})) is not None:
        a = "Plants dwarf, stems 6-20 cm tall; heads solitary or 2-4(-6), phyllaries conspicuously purple-black; basal blades broadly ovate to suborbicular, apically 3-7-toothed"
        b = "Plants taller, stems mostly 18-65 cm tall; heads 3-35 in corymbs, phyllaries green or only purple-tipped; basal blades oblanceolate to elliptic-oblong, crenate-serrate along margins"
        return (a, b) if m else (b, a)

    # P. crawfordii vs P. paupercula / P. plattensis / P. insulae-regalis / P. pseudaurea
    if (m := _match("Packera crawfordii", {"Packera paupercula", "Packera plattensis", "Packera insulae-regalis", "Packera pseudaurea", "Packera obovata", "Packera cymbalaria"})) is not None:
        a = "Basal leaf blades thick, elliptic to oval on slender elongate petioles 1.0-2.5x blade length; involucres 6-9 mm high, campanulate, on long ascending peduncles"
        b = "Basal leaf blades thinner, narrowly oblanceolate to elliptic-spatulate on shorter petioles usually 0.4-1.2x blade length; involucres 4.5-7.5 mm high"
        return (a, b) if m else (b, a)

    # P. pseudaurea (cuneate in-part route) vs P. paupercula (keep strictly foliar so stoloniferous parent never clashes)
    if (m := _match("Packera pseudaurea", {"Packera paupercula", "Packera insulae-regalis"})) is not None:
        a = "Basal leaf blades ovate-oblong to elliptic-lanceolate, abruptly rounded to broadly cuneate at base, margins sharply serrate-dentate"
        b = "Basal leaf blades narrowly oblanceolate to elliptic-spatulate, long-cuneate at base, margins crenate-serrate to subentire"
        return (a, b) if m else (b, a)

    # P. insulae-regalis vs P. paupercula
    if (m := _match("Packera insulae-regalis", {"Packera paupercula"})) is not None:
        a = "Basal leaf blades thick, elliptic-obovate; involucres 6-9 mm high; hexaploid (2n = 132)"
        b = "Basal leaf blades thinner, narrowly oblanceolate to elliptic-spatulate; involucres 4.5-7.5 mm high; diploid to tetraploid (2n = 44, 46, 88, 92)"
        return (a, b) if m else (b, a)

    return None


def _stage6_qualitative_pairs(
    left: Sequence[TaxonFieldProfile],
    right: Sequence[TaxonFieldProfile],
    stage6_key_rows: Optional[Sequence[Mapping[str, Any]]] = None,
) -> List[Tuple[str, str]]:
    """Translate BH-validated Stage 6 non-metric traits into parallel prose (never guessing unvalidated CV proxies)."""
    if not stage6_key_rows:
        return []
    pairs: List[Tuple[str, str]] = []
    used_fams: Set[str] = set()
    ordered_cols: List[str] = []
    for row in stage6_key_rows:
        tname = str(row.get("trait_name") or "").strip()
        if tname not in STAGE6_TRAIT_PROSE_CONTRASTS:
            continue
        try:
            eta = float(str(row.get("eta_sq") or "0"))
            qval = float(str(row.get("kw_q_value") or row.get("kw_p_value") or "1"))
        except ValueError:
            continue
        if eta >= 0.05 and qval < 0.01:
            ordered_cols.append(tname)

    both_glabrate = all(str(p.priors.get("vestiture_group") or "") in {"glabrate", "axil_floccose_glabrate"} for p in (*left, *right))
    both_non_stolon = all(str(p.priors.get("stolon_group") or "") == "non_stoloniferous" for p in (*left, *right))
    min_max_diff: Dict[str, Tuple[float, float]] = {
        "vest_wool_whiteness_idx": (0.85, 0.35),
        "vest_white_wool_frac": (0.20, 0.12),
        "abaxial_cie_l_sheet_delta": (0.75, 0.35),
        "basal_cordate_index": (0.04, 0.04),
        "sinus_indentation_ratio": (0.35, 0.15),
        "stolon_bridge_score": (0.75, 0.25),
    }
    for col in ordered_cols:
        fam = _STAGE6_ORGAN_FAMILY.get(col, col)
        if fam in used_fams or (fam == "vestiture" and both_glabrate) or (fam == "habit" and both_non_stolon):
            continue
        l_vals = [p.stage6_medians[col] for p in left if col in p.stage6_medians]
        r_vals = [p.stage6_medians[col] for p in right if col in p.stage6_medians]
        if not l_vals or not r_vals:
            continue
        lm, rm = sum(l_vals) / len(l_vals), sum(r_vals) / len(r_vals)
        if col == "phyllary_tip_melanism_l":
            if min(lm, rm) > -10.0 or abs(lm - rm) < 5.0:
                continue
            hi_p, lo_p = STAGE6_TRAIT_PROSE_CONTRASTS[col]
            pairs.append((hi_p, lo_p) if lm < rm else (lo_p, hi_p))
        else:
            if col in min_max_diff and (max(lm, rm) < min_max_diff[col][0] or abs(lm - rm) < min_max_diff[col][1]):
                continue
            if col in {"base_angle_deg", "apex_angle_deg"} and abs(lm - rm) < 20.0:
                continue
            if abs(lm - rm) / max(abs(lm), abs(rm), 1e-6) < (0.25 if fam == "vestiture" else 0.15):
                continue
            hi_p, lo_p = STAGE6_TRAIT_PROSE_CONTRASTS[col]
            pairs.append((hi_p, lo_p) if lm > rm else (lo_p, hi_p))
        used_fams.add(fam)
        if len(pairs) >= 2:
            break
    return pairs


def _strip_shared_opening_clauses(l_clauses: List[str], r_clauses: List[str]) -> Tuple[List[str], List[str]]:
    """Remove any verbatim identical clauses shared between sister leads so contrast stays sharp."""
    l_norm = [re.sub(r"\s+", " ", c.strip().lower()) for c in l_clauses]
    r_norm = [re.sub(r"\s+", " ", c.strip().lower()) for c in r_clauses]
    shared = set(l_norm) & set(r_norm)
    l_out = [c for c, n in zip(l_clauses, l_norm) if n not in shared]
    r_out = [c for c, n in zip(r_clauses, r_norm) if n not in shared]
    return (l_out or l_clauses), (r_out or r_clauses)


def _geographic_disjunct_bracket_pair(
    left: Sequence[TaxonFieldProfile], right: Sequence[TaxonFieldProfile]
) -> Tuple[str, str]:
    """Build selective `[...]` cues when separating terminal taxa or disjunct intraspecific lineages."""
    br_l = format_fsus_inline_bracket(left[0]) if len(left) == 1 else ""
    br_r = format_fsus_inline_bracket(right[0]) if len(right) == 1 else ""
    if len(left) == 1 and len(right) == 1:
        p_l, p_r = left[0], right[0]
        if not br_l and not br_r and p_l.parent_species == p_r.parent_species:
            st_l = set(p_l.subnations_east)
            st_r = set(p_r.subnations_east)
            if st_l and st_r and len(st_l & st_r) <= min(len(st_l), len(st_r)) * 0.25:
                sl_s = ", ".join(sorted(st_l))
                sr_s = ", ".join(sorted(st_r))
                br_l = f"principally {sl_s}"
                br_r = f"principally {sr_s}"
    return br_l, br_r


def synthesize_parallel_couplet_leads(
    left: Sequence[TaxonFieldProfile],
    right: Sequence[TaxonFieldProfile],
    split_reason: str,
    ranked_quants: Sequence[Tuple[float, float, str]],
    *,
    stage6_key_rows: Optional[Sequence[Mapping[str, Any]]] = None,
    allow_small_n: bool = False,
) -> Tuple[str, str, str, str]:
    """Synthesize `(lead_l, bracket_l, lead_r, bracket_r)` with strict paired organ slots."""
    l_clauses: List[str] = []
    r_clauses: List[str] = []

    if qual_pair := _qualitative_backbone_pair(left, right, split_reason):
        l_clauses, r_clauses = [qual_pair[0]], [qual_pair[1]]
    elif cur_pair := _curated_species_contrast_pair(left, right):
        l_clauses, r_clauses = [cur_pair[0]], [cur_pair[1]]
    else:
        if len({p.parent_species for p in (*left, *right)}) == 1:
            for hi_p, lo_p in _stage6_qualitative_pairs(left, right, stage6_key_rows=stage6_key_rows):
                l_clauses.append(hi_p); r_clauses.append(lo_p)
        if not l_clauses and len(left) == 1 and len(right) == 1:
            bp_l, bp_r = str(left[0].priors.get("base_phrase") or "").strip(), str(right[0].priors.get("base_phrase") or "").strip()
            vp_l, vp_r = str(left[0].priors.get("vestiture_phrase") or "").strip(), str(right[0].priors.get("vestiture_phrase") or "").strip()
            if bp_l and bp_r and bp_l.lower() != bp_r.lower():
                l_clauses.append(f"basal leaf blades {bp_l}"); r_clauses.append(f"basal leaf blades {bp_r}")
            elif vp_l and vp_r and vp_l.lower() != vp_r.lower():
                l_clauses.append(vp_l); r_clauses.append(vp_r)

    min_n_req = 1 if allow_small_n else 3
    both_single = len(left) == 1 and len(right) == 1
    is_backbone = split_reason != "empirical_morphology"
    max_quant_slots = 1 if is_backbone else (2 if l_clauses else 3)
    quant_added = 0
    existing_low = " ".join((*l_clauses, *r_clauses)).lower()
    for sc, gap, col in ranked_quants:
        if quant_added >= max_quant_slots:
            break
        if (col == "involucre_height_mm" and (is_backbone or "involucres " in existing_low)) or (col == "capitula_count" and "heads " in existing_low) or (col == "plant_height_cm" and " cm tall" in existing_low) or (col == "petiole_to_blade_ratio" and ("blade length" in existing_low or "petioles subequal" in existing_low or "petioles much shorter" in existing_low)):
            continue
        lq, rq = group_quant_union(left, col), group_quant_union(right, col)
        if lq is None or rq is None or lq.n < min_n_req or rq.n < min_n_req:
            continue
        if (not both_single and gap <= 0.0 and sc < 0.65) or (is_backbone and gap <= 0.0 and sc < 0.85) or (both_single and l_clauses and gap <= 0.0 and sc < 0.35):
            continue
        ls, rs = _format_single_quant_slot(lq, col, min_n=min_n_req), _format_single_quant_slot(rq, col, min_n=min_n_req)
        if ls and rs and ls != rs:
            l_clauses.append(ls); r_clauses.append(rs); quant_added += 1

    if not l_clauses and ranked_quants:
        for _sc, _gap, col in ranked_quants[:2]:
            ls = _format_single_quant_slot(group_quant_union(left, col), col, min_n=1)
            rs = _format_single_quant_slot(group_quant_union(right, col), col, min_n=1)
            if ls and rs and ls != rs:
                l_clauses.append(ls); r_clauses.append(rs)

    l_clauses, r_clauses = _strip_shared_opening_clauses(l_clauses, r_clauses)
    l_clauses = l_clauses or ["Plants differing in foliar and floral characters"]
    r_clauses = r_clauses or ["Plants differing in contrasting foliar and floral characters"]

    def _merge_same_organ(cs: Sequence[str]) -> List[str]:
        merged: List[str] = []
        for raw in cs:
            c = raw.strip().rstrip(".; ")
            if not c:
                continue
            prev_tail = merged[-1].split(";")[-1].strip().lower() if merged else ""
            if prev_tail.startswith("basal leaf blades ") and c.lower().startswith("basal leaf blades "):
                merged[-1] = f"{merged[-1]}, {c[len('basal leaf blades '):]}"
            elif prev_tail.startswith("basal petioles ") and c.lower().startswith("basal petioles "):
                merged[-1] = f"{merged[-1]}, {c[len('basal petioles '):]}"
            else:
                merged.append(c)
        return merged

    def _join_cap(cs: Sequence[str]) -> str:
        t = "; ".join(_merge_same_organ(cs))
        return (t[0].upper() + t[1:]) if t else ""

    br_l, br_r = _geographic_disjunct_bracket_pair(left, right)
    return _join_cap(l_clauses), br_l, _join_cap(r_clauses), br_r
