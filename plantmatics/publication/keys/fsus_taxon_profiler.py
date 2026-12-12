"""
Parallel empirical field-character profiler for Weakley FSUS dichotomous keys
and full taxon accounts across North American Packera cohorts.
"""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
import math
import os
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.publication.keys.fsus_botanical_priors import (
    FSUS_PROVINCE_ORDER,
    STAGE6_TRAIT_PROSE_CONTRASTS,
    format_fsus_abbreviated_key_terminal,
    format_fsus_distribution_string,
    format_fsus_taxon_terminal,
    get_curated_field_prior,
    is_taxon_in_fsus_footprint,
    map_ecoregions_to_fsus_provinces,
    normalize_postal_subnation,
    sort_subnations_floristically,
)
from plantmatics.core.config.config import resolve_max_workers

MONTH_ABBR: Tuple[str, ...] = ("", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
AUTHORITATIVE_TIERS: Set[str] = {"Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"}
PASSIVE_BASAL_SOURCES: Set[str] = {"Cauline_Only_Fallback", "Transitional_Passive"}
EXCLUDED_TRIAGE_ACTIONS: Set[str] = {"Misidentification_Reassign", "Contact_Zone_Hybrid", "Spatial_Outlier_Quarantine"}
_SMALL_INVOLUCRE_SPECIES: Set[str] = {"Packera anonyma", "Packera glabella", "Packera memmingeri", "Packera millefolium", "Packera tampicana"}

QUANT_FIELD_TRAITS: Tuple[Tuple[str, str, float, int, bool, bool], ...] = (
    ("plant_height_cm", "cm", 1.0, 0, True, False),
    ("blade_length_mm", "mm", 1.0, 0, True, True),
    ("blade_width_mm", "mm", 1.0, 0, True, True),
    ("aspect_ratio", "x", 1.0, 1, False, True),
    ("petiole_length_mm", "mm", 1.0, 0, True, True),
    ("petiole_to_blade_ratio", "x", 1.0, 1, False, True),
    ("lateral_lobe_count", "", 1.0, 0, False, True),
    ("cauline_leaf_count", "", 1.0, 0, False, False),
    ("cauline_blade_length_mm", "mm", 1.0, 0, True, False),
    ("basal_vs_cauline_length_ratio", "x", 1.0, 1, False, True),
    ("capitula_count", "", 1.0, 0, False, False),
    ("corymb_span_mm", "cm", 0.1, 1, True, False),
    ("involucre_height_mm", "mm", 1.0, 1, True, False),
)

HABITAT_CLASS_PHRASES: Dict[str, str] = {
    "Wetland_Seep": "wet-mesic seepage swamps, boggy fens, alluvial bottomlands, and streambanks",
    "Prairie_Savanna": "dry to mesic prairies, open oak-pine savannas, and grassy glade margins",
    "Coastal_Plain_Sand": "sandy pine-oak savannas, sandhills, and flatwoods",
    "Calcareous_Glade": "limestone and dolostone cedar glades, calcareous bluffs, and rocky woodlands",
    "Granitic_Flatrock": "exfoliating granitic flatrocks, gneissic domes, and acidic rock outcrops",
    "Shale_Siliceous_Barren": "Devonian shale barrens, cherty ledges, and dry siliceous rocky slopes",
    "Serpentine_Ultramafic": "open ultramafic olivine-serpentine barrens and rocky savannas",
    "Appalachian_Bald_Summit": "high-elevation grassy balds, seepage meadows, and rocky summits",
}


@dataclass(frozen=True)
class QuantSummary:
    n: int
    p10: float
    p25: float
    p50: float
    p75: float
    p90: float


@dataclass
class TaxonFieldProfile:
    taxon_key: str
    display_name: str
    parent_species: str
    terminal_citation: str
    synonymy_bracket: str
    key_terminal: str = ""
    key_terminal_plain: str = ""
    in_part_note: str = ""
    lumped_synonyms: List[str] = field(default_factory=list)
    n_total: int = 0
    n_ref: int = 0
    common_name: str = ""
    priors: Dict[str, Any] = field(default_factory=dict)
    quants: Dict[str, QuantSummary] = field(default_factory=dict)
    stage6_medians: Dict[str, float] = field(default_factory=dict)
    habitat_phrase: str = ""
    diagnostic_cue: str = ""
    soil_ph_range: str = ""
    nwpl_summary: str = ""
    fsus_provinces: List[str] = field(default_factory=list)
    subnations_east: List[str] = field(default_factory=list)
    subnations_west: List[str] = field(default_factory=list)
    is_in_fsus: bool = True
    flowering_months: str = ""
    anthesis_doy_med: Optional[float] = None
    cytotypes: str = ""
    taxonomic_verdict: str = ""
    morph_summary: str = ""
    is_infraspecific_or_novel: bool = False


def _to_float(val: Any) -> Optional[float]:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.upper() in {"NA", "NAN", "NONE", "NULL", "INF", "-INF"}:
        return None
    try:
        f = float(s)
        return f if math.isfinite(f) else None
    except ValueError:
        return None


def _is_truthy(val: Any, default_if_missing: bool = False) -> bool:
    if val is None or str(val).strip() == "":
        return default_if_missing
    return str(val).strip().lower() in {"1", "true", "t", "yes"}


def _quantile_sorted(vals: Sequence[float], q: float) -> float:
    n = len(vals)
    if n == 1:
        return vals[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return vals[lo] * (1.0 - frac) + vals[hi] * frac


def _summarize_floats(raw_vals: Iterable[float]) -> Optional[QuantSummary]:
    vals = sorted(v for v in raw_vals if math.isfinite(v))
    if not vals:
        return None
    return QuantSummary(
        n=len(vals), p10=_quantile_sorted(vals, 0.10), p25=_quantile_sorted(vals, 0.25),
        p50=_quantile_sorted(vals, 0.50), p75=_quantile_sorted(vals, 0.75), p90=_quantile_sorted(vals, 0.90),
    )


def fmt_fsus_interval(qs: Optional[QuantSummary], decimals: int = 0, unit: str = "") -> str:
    """Format empirical `(10th-)25th-75th(-90th)` botanical measurement interval."""
    if qs is None or qs.n == 0:
        return ""

    def _f(v: float) -> str:
        if decimals <= 0:
            return str(int(round(v)))
        txt = f"{v:.{decimals}f}"
        return txt[:-2] if txt.endswith(".0") and decimals == 1 and unit in {"", "/cm"} else txt

    u_str = f" {unit}" if unit and unit not in {"x", "%", "/cm"} else unit
    if qs.n <= 2:
        lo_s, hi_s = _f(qs.p10), _f(qs.p90)
        return f"{lo_s if lo_s == hi_s else f'{lo_s}-{hi_s}'}{u_str}"
    p10_s, p25_s, p75_s, p90_s = _f(qs.p10), _f(qs.p25), _f(qs.p75), _f(qs.p90)
    core = p25_s if p25_s == p75_s else f"{p25_s}-{p75_s}"
    if qs.n >= 8:
        pre = f"({p10_s}-)" if p10_s != p25_s and qs.p10 < qs.p25 else ""
        suf = f"(-{p90_s})" if p90_s != p75_s and qs.p90 > qs.p75 else ""
        return f"{pre}{core}{suf}{u_str}"
    return f"{core}{u_str}"


def _doy_to_month(doy: float) -> int:
    edges = (0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 366)
    d = max(1, min(365, int(round(doy))))
    for m in range(1, 13):
        if d <= edges[m]:
            return m
    return 12


def _format_flowering_months(rows: Sequence[Mapping[str, Any]]) -> Tuple[str, Optional[float]]:
    anthesis_doys: List[float] = []
    fallback_months: List[int] = []
    for r in rows:
        doy, m_val, cap_c = _to_float(r.get("doy")), _to_float(r.get("month")), _to_float(r.get("capitula_count"))
        p_state = str(r.get("voucher_phenological_state") or "").strip().lower()
        sterile = (cap_c is not None and cap_c == 0.0) or p_state in {"vegetative", "sterile"}
        is_anth = _is_truthy(r.get("is_active_anthesis")) or _is_truthy(r.get("is_verified_anthesis"))
        if is_anth and doy is not None and 30 <= doy <= 320:
            anthesis_doys.append(doy)
        elif not sterile and doy is not None and 35 <= doy <= 305:
            fallback_months.append(_doy_to_month(doy))
        elif not sterile and m_val is not None and 2 <= int(round(m_val)) <= 10:
            fallback_months.append(int(round(m_val)))
    if len(anthesis_doys) >= 3:
        s_doys = sorted(anthesis_doys)
        m10, m20, m80, m90 = (_doy_to_month(_quantile_sorted(s_doys, q)) for q in (0.10, 0.20, 0.80, 0.90))
        core = MONTH_ABBR[m20] if m20 == m80 else f"{MONTH_ABBR[m20]}-{MONTH_ABBR[m80]}"
        pre = f"({MONTH_ABBR[m10]}-)" if len(s_doys) >= 12 and m10 < m20 else ""
        suf = f"(-{MONTH_ABBR[m90]})" if len(s_doys) >= 12 and m90 > m80 else ""
        return f"{pre}{core}{suf}", _quantile_sorted(s_doys, 0.50)
    months = [_doy_to_month(d) for d in anthesis_doys] or fallback_months
    if not months:
        return "", None
    sm = sorted(months)
    lo_m, hi_m = sm[max(0, int(0.15 * (len(sm) - 1)))], sm[min(len(sm) - 1, int(0.85 * (len(sm) - 1)))]
    doy_m = _quantile_sorted(sorted(anthesis_doys), 0.50) if anthesis_doys else None
    return (MONTH_ABBR[lo_m] if lo_m == hi_m else f"{MONTH_ABBR[lo_m]}-{MONTH_ABBR[hi_m]}"), doy_m


def _resolve_sporophytic_2n(
    parent_sp: str, clean_rows: Sequence[Mapping[str, Any]], registries: Mapping[str, Any], priors: Mapping[str, Any], meta: Mapping[str, Any]
) -> str:
    """Resolve clean sporophytic `2n` chromosome counts (never emitting `2n = 2x` or uncounted novel counts)."""
    direct_2n: Set[int] = set()
    for r in clean_rows:
        for ck in ("voucher_sporophytic_2n", "sporophytic_2n"):
            if (fv := _to_float(r.get(ck))) is not None:
                iv = int(round(fv))
                if 40 <= iv <= 220 and iv % 2 == 0:
                    direct_2n.add(iv)
    if (meta.get("concept_row") or {}).get("is_novel_entity"):
        return ", ".join(str(v) for v in sorted(direct_2n)[:5]) if direct_2n else ""
    reg_2n = str((registries.get("cytology_2n") or {}).get(parent_sp) or "").strip()
    if reg_2n:
        if direct_2n:
            merged = sorted({int(x.strip()) for x in reg_2n.split(",") if x.strip().isdigit()} | direct_2n)
            return ", ".join(str(v) for v in merged[:5])
        return reg_2n
    if direct_2n:
        return ", ".join(str(v) for v in sorted(direct_2n)[:5])
    return str(meta.get("reported_sporophytic_2n") or priors.get("sporophytic_2n") or "").strip()


def _build_morph_summary_sentence(priors: Mapping[str, Any], quants: Mapping[str, QuantSummary], *, min_n: int = 3) -> str:
    """Build concise calibrated morphological description sentence for FSUS species accounts."""
    parts: List[str] = []
    ht_qs = quants.get("plant_height_cm")
    ht = (f"{'ca. ' if ht_qs.n < 3 else ''}{fmt_fsus_interval(ht_qs, 0, 'cm')}") if (ht_qs and ht_qs.n >= min_n) else ""
    if habit_raw := str(priors.get("stolon_habit") or "").strip():
        h_cap = habit_raw[0].upper() + habit_raw[1:]
        ht_clause = f", {ht} tall" if ("stems " in h_cap.lower()) else f", stems {ht} tall"
        parts.append(f"{h_cap}{ht_clause}" if ht else h_cap)
    elif ht:
        parts.append(f"Stems {ht} tall")

    bp = str(priors.get("base_phrase") or "").strip()
    dims = [
        f"{'ca. ' if qs.n < 3 else ''}{iv}{sfx}"
        for col, dec, unit, sfx in (("blade_length_mm", 0, "mm", " long"), ("blade_width_mm", 0, "mm", " wide"), ("aspect_ratio", 1, "x", " as long as wide"))
        if (qs := quants.get(col)) and qs.n >= min_n and (iv := fmt_fsus_interval(qs, dec, unit))
    ]
    if bp or dims:
        parts.append(f"basal blades {bp}{', ' if (bp and dims) else ''}{', '.join(dims)}")
    if (p_qs := quants.get("petiole_length_mm")) and p_qs.n >= min_n and (piv := fmt_fsus_interval(p_qs, 0, "mm")):
        parts.append(f"petioles {'ca. ' if p_qs.n < 3 else ''}{piv} long")
    if vp := str(priors.get("vestiture_phrase") or "").strip():
        parts.append(vp)
    fl_bits: List[str] = []
    fp = str(priors.get("floral_phrase") or "").strip()
    if (c_qs := quants.get("capitula_count")) and c_qs.n >= min_n and (civ := fmt_fsus_interval(c_qs, 0, "")) and not fp.lower().startswith("heads "):
        fl_bits.append(f"heads {'ca. ' if c_qs.n < 3 else ''}{civ} per corymb")
    if fp:
        fl_bits.append(fp)
    if fl_bits:
        parts.append("; ".join(fl_bits))
    sent = "; ".join(p.rstrip(".; ") for p in parts if p.strip())
    return (sent[0].upper() + sent[1:] + ".") if sent else ""


def _profile_single_taxon(task: Tuple[str, Mapping[str, Any], Sequence[Mapping[str, Any]], Mapping[str, Any], bool]) -> TaxonFieldProfile:
    t_key, meta, rows, registries, eastern_scope = task
    parent_sp = str(meta.get("parent_species") or t_key).strip()
    disp_name = str(meta.get("display_name") or t_key).strip()
    is_infra = bool(meta.get("is_infraspecific_or_novel", False)) or (" var. " in disp_name) or ("sp. nov." in disp_name)
    concept_row = meta.get("concept_row")
    lumped_syns = list(meta.get("lumped_synonyms") or [])

    clean_rows = [
        r for r in rows
        if str(r.get("synthesis_triage_action") or r.get("triage_category") or "").strip() not in EXCLUDED_TRIAGE_ACTIONS
    ] or list(rows)
    auth_rows = [
        r for r in clean_rows
        if str(r.get("determiner_tier") or "").strip() in AUTHORITATIVE_TIERS or _is_truthy(r.get("is_type_specimen"))
    ]
    ref_rows = auth_rows if len(auth_rows) >= 5 else clean_rows

    priors = dict(get_curated_field_prior(disp_name, parent_species=parent_sp))
    if custom_priors := meta.get("custom_priors"):
        priors.update(custom_priors)

    fallback_auth = next(
        (str(r.get("scientificName") or "").strip()[len(disp_name):].strip()
         for r in ref_rows if str(r.get("scientificName") or "").strip().startswith(disp_name) and len(str(r.get("scientificName") or "").strip()) > len(disp_name) + 1),
        "",
    )
    term_cit, syn_br = format_fsus_taxon_terminal(
        disp_name, parent_species=parent_sp, backbone_map=registries.get("backbone"),
        concept_row=concept_row, fallback_authorship=fallback_auth, primary_synonyms=tuple(priors.get("primary_synonyms") or ()),
    )
    key_term = format_fsus_abbreviated_key_terminal(disp_name, parent_species=parent_sp, concept_row=concept_row, plain_text=False)
    key_term_plain = format_fsus_abbreviated_key_terminal(disp_name, parent_species=parent_sp, concept_row=concept_row, plain_text=True)

    quants: Dict[str, QuantSummary] = {}
    has_cal_col = any("is_calibrated_mm" in r for r in ref_rows)
    for col, _unit, scale, _dec, needs_cal, is_basal in QUANT_FIELD_TRAITS:
        vals: List[float] = []
        for r in ref_rows:
            if needs_cal and has_cal_col and not _is_truthy(r.get("is_calibrated_mm"), default_if_missing=False):
                continue
            if is_basal and str(r.get("morph_tier_source") or "").strip() in PASSIVE_BASAL_SOURCES:
                continue
            v = _to_float(r.get(col))
            if v is None or v < 0.0 or (col == "capitula_count" and v < 1.0) or (col in {"corymb_span_mm", "involucre_height_mm"} and v <= 1.5) or (col == "petiole_length_mm" and v < 3.0) or (col == "plant_height_cm" and v < 4.0):
                continue
            vals.append(v * scale)
        if qs := _summarize_floats(vals):
            quants[col] = qs

    # Suppress dissected pinna-fragment basal/cauline inversions and optical involucre under-reads
    if priors.get("leaf_division") in {"bipinnatisect_filiform", "pinnatifid"}:
        if (b_qs := quants.get("blade_length_mm")) and (c_qs := quants.get("cauline_blade_length_mm")) and c_qs.p50 > 1.25 * b_qs.p50:
            for bad_c in ("blade_length_mm", "blade_width_mm", "petiole_length_mm", "cauline_blade_length_mm", "basal_vs_cauline_length_ratio"):
                quants.pop(bad_c, None)
    if (inv_qs := quants.get("involucre_height_mm")) is not None and parent_sp not in _SMALL_INVOLUCRE_SPECIES and (inv_qs.p50 < 4.2 or inv_qs.p75 < 4.6):
        quants.pop("involucre_height_mm", None)

    s6_meds = {
        col: _quantile_sorted(sorted(vals_s), 0.50)
        for col in STAGE6_TRAIT_PROSE_CONTRASTS
        if len(vals_s := [v for r in ref_rows if (v := _to_float(r.get(col))) is not None]) >= 3
    }
    is_novel = bool((concept_row or {}).get("is_novel_entity"))
    if (concept_row or {}).get("is_untypified_lineage") and not (concept_row or {}).get("is_typical_lineage"):
        if any(s6_meds.get(k, 1.0) < th for k, th in (("vest_white_wool_frac", 0.12), ("abaxial_cie_l_sheet_delta", 0.50), ("vest_wool_whiteness_idx", 0.70))):
            priors["vestiture_phrase"] = "abaxial basal leaf blades sparsely cobwebby-floccose to tardily glabrescent by anthesis"

    ph_qs = _summarize_floats(v for r in clean_rows if (v := (_to_float(r.get("fine_soil_ph")) or _to_float(r.get("soil_ph")))) is not None and 3.0 <= v <= 9.0)
    ph_str = (f"soil pH ca. {ph_qs.p25:.1f}" if f"{ph_qs.p25:.1f}" == f"{ph_qs.p75:.1f}" else f"soil pH {ph_qs.p25:.1f}-{ph_qs.p75:.1f}") if (ph_qs and ph_qs.n >= 3) else ""
    nwpl_c = Counter(str(r.get("nwpl_indicator_code") or "").strip().upper() for r in clean_rows if str(r.get("nwpl_indicator_code") or "").strip().upper() in {"OBL", "FACW", "FAC", "FACU", "UPL"})
    nwpl_str = nwpl_c.most_common(1)[0][0] if nwpl_c else ""

    hab_phrase = str(priors.get("habitat_phrase") or "").strip()
    if not hab_phrase:
        hab_c = Counter(str(r.get("habitat_text_class") or "").strip() for r in clean_rows if str(r.get("habitat_text_class") or "").strip() in HABITAT_CLASS_PHRASES)
        tot_h = sum(hab_c.values())
        if tot_h >= 2:
            min_hc = max(2, int(0.20 * tot_h)) if tot_h >= 10 else 1
            top_h = [HABITAT_CLASS_PHRASES[k] for k, cnt in hab_c.most_common(2) if cnt >= min_hc]
            hab_phrase = "; ".join(top_h or [HABITAT_CLASS_PHRASES[hab_c.most_common(1)[0][0]]])
        elif tot_h == 1 and len(clean_rows) <= 3:
            hab_phrase = HABITAT_CLASS_PHRASES[hab_c.most_common(1)[0][0]]
        else:
            hab_phrase = "habitat details pending curatorial label review"

    prov_counts: Counter[str] = Counter()
    for r in clean_rows:
        eco_s = str(r.get("regional_group") or r.get("biogeographic_sector") or "").strip()
        if eco_s and eco_s not in {"NA", "Unknown"}:
            for p_code in map_ecoregions_to_fsus_provinces([eco_s]):
                prov_counts[p_code] += 1
    tot_prov = sum(prov_counts.values())
    min_prov = max(3, int(0.02 * len(clean_rows))) if len(clean_rows) >= 150 else (2 if len(clean_rows) >= 30 else 1)
    provs = [c for c in FSUS_PROVINCE_ORDER if prov_counts.get(c, 0) >= min_prov] or [c for c in FSUS_PROVINCE_ORDER if prov_counts.get(c, 0) > 0]
    core_tot = sum(prov_counts.get(c, 0) for c in ("Mt", "Pd", "Cp", "Ip", "Oz"))
    if is_infra and not is_novel and (tot_prov - core_tot) >= 20 and (tot_prov - core_tot) >= 5 * max(1, core_tot):
        provs = [c for c in provs if c not in {"Mt", "Pd", "Cp", "Ip", "Oz"}] or provs

    use_sp_range = (not is_infra) or bool(meta.get("preserve_species_range", False))
    ns_native: Set[str] = set((registries.get("native_subnations") or {}).get(parent_sp, set())) if use_sp_range else set()
    st_counts = Counter(sc for r in clean_rows if (sc := normalize_postal_subnation(r.get("stateProvince"))))
    min_st = max(3, int(0.003 * len(clean_rows))) if len(clean_rows) >= 100 else (2 if len(clean_rows) >= 30 else 1)
    emp_states = {st for st, cnt in st_counts.items() if cnt >= min_st or (ns_native and st in ns_native)} or set(st_counts.keys())
    merged_states = (emp_states | ns_native) if use_sp_range else emp_states
    if disp_name == "Packera serpenticola":
        merged_states, provs = {"NC"}, ["Mt"]
    elif "memmingeri" in disp_name.lower() and not provs:
        provs = ["Mt"]
    east_st, west_st = sort_subnations_floristically(merged_states, eastern_scope_only=eastern_scope)
    fl_months, doy_med = _format_flowering_months(clean_rows)

    return TaxonFieldProfile(
        taxon_key=t_key, display_name=disp_name, parent_species=parent_sp, terminal_citation=term_cit,
        key_terminal=key_term, key_terminal_plain=key_term_plain, synonymy_bracket=syn_br, lumped_synonyms=lumped_syns,
        n_total=len({str(r.get("catalogNumber") or "").strip().upper() for r in rows if str(r.get("catalogNumber") or "").strip()}) or len(rows),
        n_ref=len(ref_rows), common_name=str(priors.get("common_name") or ""), priors=priors, quants=quants,
        stage6_medians=s6_meds, habitat_phrase=hab_phrase, diagnostic_cue=str(meta.get("diagnostic_cue") or priors.get("diagnostic_cue") or "").strip(),
        soil_ph_range=ph_str, nwpl_summary=nwpl_str, fsus_provinces=provs, subnations_east=east_st, subnations_west=west_st,
        is_in_fsus=is_taxon_in_fsus_footprint(merged_states), flowering_months=fl_months, anthesis_doy_med=doy_med,
        cytotypes=_resolve_sporophytic_2n(parent_sp, clean_rows, registries, priors, meta),
        taxonomic_verdict=str((concept_row or {}).get("taxonomic_verdict") or meta.get("taxonomic_verdict") or "").strip(),
        morph_summary=_build_morph_summary_sentence(priors, quants, min_n=1 if is_novel else 3), is_infraspecific_or_novel=is_infra,
    )


def build_taxon_field_profiles(
    grouped_rows: Mapping[str, Sequence[Mapping[str, Any]]],
    taxon_meta: Mapping[str, Mapping[str, Any]],
    registries: Mapping[str, Any],
    *,
    eastern_scope: bool = True,
    threads: Optional[int] = None,
) -> List[TaxonFieldProfile]:
    """Compute empirical and curated FSUS field profiles across taxa in parallel with 1-vs-N parity."""
    ordered_keys = sorted(grouped_rows.keys())
    tasks = [(k, taxon_meta.get(k, {}), grouped_rows[k], registries, eastern_scope) for k in ordered_keys]
    if not tasks:
        return []
    if os.environ.get("PLANTMATICS_IN_FORK_WORKER", "").strip() == "1":
        workers = 1
    elif threads is not None and int(threads) >= 1:
        workers = min(len(tasks), int(threads))
    else:
        workers = min(len(tasks), resolve_max_workers())
    if workers <= 1:
        return [_profile_single_taxon(t) for t in tasks]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(_profile_single_taxon, tasks))


def format_fsus_inline_bracket(prof: TaxonFieldProfile) -> str:
    """Return brief selective `[...]` habitat/range cue ONLY when diagnostic for separating a couplet."""
    return prof.diagnostic_cue or ""


def format_fsus_account_distribution(prof: TaxonFieldProfile, *, fsus_only: bool = False) -> str:
    """Format full FSUS species-account distribution string (`Mt, Pd, Cp (FSUS states) {extralimital}`)."""
    return format_fsus_distribution_string(prof.fsus_provinces, prof.subnations_east, prof.subnations_west, fsus_only=fsus_only)
