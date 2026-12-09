"""
Parallel empirical field-character profiler for Weakley FSUS dichotomous keys
and taxon accounts across North American Packera cohorts.
"""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
import math
import os
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from scripts.analysis.fsus_botanical_priors import (
    format_fsus_taxon_terminal,
    get_curated_field_prior,
    map_ecoregions_to_fsus_provinces,
    normalize_postal_subnation,
    sort_subnations_floristically,
)
from scripts.core.config import resolve_max_workers

MONTH_ABBR: Tuple[str, ...] = (
    "", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
)
AUTHORITATIVE_TIERS: Set[str] = {
    "Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver",
}
PASSIVE_BASAL_SOURCES: Set[str] = {"Cauline_Only_Fallback", "Transitional_Passive"}
EXCLUDED_TRIAGE_ACTIONS: Set[str] = {
    "Misidentification_Reassign", "Contact_Zone_Hybrid", "Spatial_Outlier_Quarantine",
}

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
    "Coastal_Plain_Sand": "sandy Coastal Plain pine-oak savannas, sandhills, and flatwoods",
    "Calcareous_Glade": "limestone and dolostone cedar glades, calcareous bluffs, and rocky woodlands",
    "Granitic_Flatrock": "exfoliating granitic flatrocks, gneissic domes, and acidic rock outcrops",
    "Shale_Siliceous_Barren": "Devonian shale barrens, cherty ledges, and dry siliceous rocky slopes",
    "Serpentine_Ultramafic": "open ultramafic olivine-serpentine barrens and rocky savannas",
}
LITHOLOGY_PHRASES: Dict[str, str] = {
    "Carbonate_Calcareous": "calcareous limestone and dolostone substrates",
    "Felsic_Granitic_Gneiss": "felsic granitic and gneissic rock substrates",
    "Mafic_Igneous_Metamorphic": "mafic amphibolite, diabase, and greenstone substrates",
    "Ultramafic_Serpentine": "ultramafic serpentine substrates",
    "Siliciclastic_Consolidated": "sandstone, shale, and consolidated siliciclastic substrates",
    "Unconsolidated_Sedimentary": "sandy and alluvial sedimentary terraces",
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
    lumped_synonyms: List[str] = field(default_factory=list)
    n_total: int = 0
    n_ref: int = 0
    common_name: str = ""
    priors: Dict[str, Any] = field(default_factory=dict)
    quants: Dict[str, QuantSummary] = field(default_factory=dict)
    habitat_phrase: str = ""
    soil_ph_range: str = ""
    nwpl_summary: str = ""
    fsus_provinces: List[str] = field(default_factory=list)
    subnations_east: List[str] = field(default_factory=list)
    subnations_west: List[str] = field(default_factory=list)
    flowering_months: str = ""
    anthesis_doy_med: Optional[float] = None
    cytotypes: str = ""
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
        n=len(vals),
        p10=_quantile_sorted(vals, 0.10),
        p25=_quantile_sorted(vals, 0.25),
        p50=_quantile_sorted(vals, 0.50),
        p75=_quantile_sorted(vals, 0.75),
        p90=_quantile_sorted(vals, 0.90),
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
        doy = _to_float(r.get("doy"))
        m_val = _to_float(r.get("month"))
        cap_c = _to_float(r.get("capitula_count"))
        p_state = str(r.get("voucher_phenological_state") or "").strip().lower()
        explicitly_sterile = (cap_c is not None and cap_c == 0.0) or p_state in {"vegetative", "sterile"}
        is_anth = _is_truthy(r.get("is_active_anthesis")) or _is_truthy(r.get("is_verified_anthesis"))
        if is_anth and doy is not None and 30 <= doy <= 320:
            anthesis_doys.append(doy)
        elif not explicitly_sterile and doy is not None and 35 <= doy <= 305:
            fallback_months.append(_doy_to_month(doy))
        elif not explicitly_sterile and m_val is not None and 2 <= int(round(m_val)) <= 10:
            fallback_months.append(int(round(m_val)))
    if len(anthesis_doys) >= 3:
        s_doys = sorted(anthesis_doys)
        m10 = _doy_to_month(_quantile_sorted(s_doys, 0.10))
        m20 = _doy_to_month(_quantile_sorted(s_doys, 0.20))
        m80 = _doy_to_month(_quantile_sorted(s_doys, 0.80))
        m90 = _doy_to_month(_quantile_sorted(s_doys, 0.90))
        med = _quantile_sorted(s_doys, 0.50)
        core = MONTH_ABBR[m20] if m20 == m80 else f"{MONTH_ABBR[m20]}-{MONTH_ABBR[m80]}"
        pre = f"({MONTH_ABBR[m10]}-)" if len(s_doys) >= 12 and m10 < m20 else ""
        suf = f"(-{MONTH_ABBR[m90]})" if len(s_doys) >= 12 and m90 > m80 else ""
        return f"{pre}{core}{suf}", med
    months = [_doy_to_month(d) for d in anthesis_doys] or fallback_months
    if not months:
        return "", None
    sm = sorted(months)
    lo_m = sm[max(0, int(0.15 * (len(sm) - 1)))]
    hi_m = sm[min(len(sm) - 1, int(0.85 * (len(sm) - 1)))]
    doy_m = _quantile_sorted(sorted(anthesis_doys), 0.50) if anthesis_doys else None
    return (MONTH_ABBR[lo_m] if lo_m == hi_m else f"{MONTH_ABBR[lo_m]}-{MONTH_ABBR[hi_m]}"), doy_m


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

    fallback_auth = ""
    for r in ref_rows:
        sci = str(r.get("scientificName") or "").strip()
        if sci.startswith(disp_name) and len(sci) > len(disp_name) + 1:
            fallback_auth = sci[len(disp_name):].strip()
            break

    term_cit, syn_br = format_fsus_taxon_terminal(
        disp_name,
        parent_species=parent_sp,
        backbone_map=registries.get("backbone"),
        concept_row=concept_row,
        fallback_authorship=fallback_auth,
    )
    priors = dict(get_curated_field_prior(disp_name, parent_species=parent_sp))
    if custom_priors := meta.get("custom_priors"):
        priors.update(custom_priors)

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
            if v is None or v < 0.0:
                continue
            if col == "capitula_count" and v < 1.0:
                continue
            if col in {"corymb_span_mm", "involucre_height_mm"} and v <= 1.5:
                continue
            if col == "plant_height_cm" and v < 4.0:
                continue
            vals.append(v * scale)
        if qs := _summarize_floats(vals):
            quants[col] = qs

    ph_vals = [
        v for r in clean_rows
        if (v := (_to_float(r.get("fine_soil_ph")) or _to_float(r.get("soil_ph")))) is not None and 3.0 <= v <= 9.0
    ]
    ph_qs = _summarize_floats(ph_vals)
    if ph_qs and ph_qs.n >= 3:
        p25_s, p75_s = f"{ph_qs.p25:.1f}", f"{ph_qs.p75:.1f}"
        ph_str = f"soil pH ca. {p25_s}" if p25_s == p75_s else f"soil pH {p25_s}-{p75_s}"
    else:
        ph_str = ""

    nwpl_counts = Counter(
        str(r.get("nwpl_indicator_code") or "").strip().upper()
        for r in clean_rows
        if str(r.get("nwpl_indicator_code") or "").strip().upper() in {"OBL", "FACW", "FAC", "FACU", "UPL"}
    )
    nwpl_str = nwpl_counts.most_common(1)[0][0] if nwpl_counts else ""

    hab_phrase = str(priors.get("habitat_phrase") or "").strip()
    if not hab_phrase:
        hab_c = Counter(
            str(r.get("habitat_text_class") or "").strip()
            for r in clean_rows
            if str(r.get("habitat_text_class") or "").strip() in HABITAT_CLASS_PHRASES
        )
        lith_c = Counter(
            str(r.get("sgmc_lithology_class") or "").strip()
            for r in clean_rows
            if str(r.get("sgmc_lithology_class") or "").strip() in LITHOLOGY_PHRASES
        )
        h_part = HABITAT_CLASS_PHRASES[hab_c.most_common(1)[0][0]] if hab_c else "rocky woodlands, meadows, and open slopes"
        l_part = LITHOLOGY_PHRASES[lith_c.most_common(1)[0][0]] if lith_c else ""
        hab_phrase = f"{h_part} on {l_part}" if l_part and l_part.split()[0] not in h_part else h_part

    eco_counts = Counter(
        str(r.get("regional_group") or r.get("biogeographic_sector") or "").strip()
        for r in clean_rows
        if str(r.get("regional_group") or r.get("biogeographic_sector") or "").strip() not in {"", "NA", "Unknown"}
    )
    min_eco = max(2, int(0.03 * len(clean_rows))) if len(clean_rows) >= 20 else 1
    vetted_ecos = [e for e, cnt in eco_counts.items() if cnt >= min_eco] or list(eco_counts.keys())
    provs = map_ecoregions_to_fsus_provinces(vetted_ecos)

    use_sp_range = (not is_infra) or bool(meta.get("preserve_species_range", False))
    ns_native: Set[str] = set((registries.get("native_subnations") or {}).get(parent_sp, set())) if use_sp_range else set()
    st_counts = Counter(sc for r in clean_rows if (sc := normalize_postal_subnation(r.get("stateProvince"))))
    min_st = max(3, int(0.003 * len(clean_rows))) if len(clean_rows) >= 100 else (2 if len(clean_rows) >= 30 else 1)
    emp_states = {st for st, cnt in st_counts.items() if cnt >= min_st or (ns_native and st in ns_native)} or set(st_counts.keys())
    merged_states = (emp_states | ns_native) if use_sp_range else emp_states
    if disp_name == "Packera serpenticola":
        merged_states, provs = {"NC"}, ["Mt"]
    east_st, west_st = sort_subnations_floristically(merged_states, eastern_scope_only=eastern_scope)

    fl_months, doy_med = _format_flowering_months(clean_rows)
    pl_set: Set[str] = set()
    for r in clean_rows:
        for pk in ("voucher_ploidy_level", "geno_ploidy_level", "ploidy_level"):
            pv = str(r.get(pk) or "").strip()
            if re.match(r"^[2-9]x$", pv):
                pl_set.add(pv)
    if not pl_set and meta.get("reported_cytotypes"):
        pl_set.update(re.findall(r"[2-9]x", str(meta.get("reported_cytotypes"))))
    cyto_str = ", ".join(sorted(pl_set, key=lambda x: int(x[:-1])))

    return TaxonFieldProfile(
        taxon_key=t_key,
        display_name=disp_name,
        parent_species=parent_sp,
        terminal_citation=term_cit,
        synonymy_bracket=syn_br,
        lumped_synonyms=lumped_syns,
        n_total=len({str(r.get("catalogNumber") or "").strip().upper() for r in rows if str(r.get("catalogNumber") or "").strip()}) or len(rows),
        n_ref=len(ref_rows),
        common_name=str(priors.get("common_name") or ""),
        priors=priors,
        quants=quants,
        habitat_phrase=hab_phrase,
        soil_ph_range=ph_str,
        nwpl_summary=nwpl_str,
        fsus_provinces=provs,
        subnations_east=east_st,
        subnations_west=west_st,
        flowering_months=fl_months,
        anthesis_doy_med=doy_med,
        cytotypes=cyto_str,
        is_infraspecific_or_novel=is_infra,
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
    """Format `[habitat; FSUS physiographic provinces: states; flowering months]` for key terminals."""
    parts: List[str] = []
    if prof.habitat_phrase:
        hab = prof.habitat_phrase
        if prof.soil_ph_range and "pH" not in hab:
            hab = f"{hab} ({prof.soil_ph_range})"
        parts.append(hab)
    prov_txt = ", ".join(prof.fsus_provinces)
    st_txt = ", ".join(prof.subnations_east)
    if prof.subnations_west and len(prof.subnations_west) <= 4:
        st_txt = f"{st_txt} (w. to {', '.join(prof.subnations_west)})" if st_txt else ", ".join(prof.subnations_west)
    elif prof.subnations_west:
        st_txt = f"{st_txt} (and w. North America)" if st_txt else "w. North America"
    if prov_txt and st_txt:
        parts.append(f"{prov_txt}: {st_txt}")
    elif st_txt:
        parts.append(st_txt)
    elif prov_txt:
        parts.append(prov_txt)
    if prof.flowering_months:
        parts.append(prof.flowering_months)
    return "; ".join(parts) if parts else "e. North America"
