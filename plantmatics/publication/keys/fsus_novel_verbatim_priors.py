"""
Verbatim herbarium-label habitat/habit extractor and calibrated foliar-geometry
prior builder for candidate novel Packera entities (zero GIS bedrock extrapolation).
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.publication.keys.fsus_botanical_priors import normalize_postal_subnation

_VERBATIM_HABITAT_KW_RE = re.compile(
    r"\b(?:flood\s*plain|floodplain|swamp|bottom\s*land|bottomland|alluvial|marsh|bog|fen|seep|"
    r"cypress|tupelo|slough|forest|woods|woodland|canopy|savanna|savannah|prairie|glade|barren|"
    r"outcrop|flatrock|flat\s*rock|cliff|boulders?|ledges?|talus|crevices?|cracks?|sandstone|"
    r"limestone|dolostone|dolomite|granite|gneiss|shale|serpentine|streambank|riverbank|meadow|"
    r"pasture|roadbank|ditch)\b",
    flags=re.IGNORECASE,
)


def short_loc_label(states_counties: str) -> str:
    parts = [p.strip() for p in str(states_counties or "").split(";") if p.strip()]
    formatted: List[str] = []
    for part in parts[:2]:
        if ":" in part:
            st_raw, co_raw = part.split(":", 1)
            st_ab = normalize_postal_subnation(st_raw) or st_raw.strip()
            formatted.append(f"{st_ab}: {co_raw.strip()} Co.")
        else:
            formatted.append(part)
    return ", ".join(formatted)


def _median_col(rows: Sequence[Mapping[str, Any]], col: str) -> Optional[float]:
    vals: List[float] = []
    for v in rows:
        raw = str(v.get(col) or "").strip()
        if not raw:
            continue
        try:
            f = float(raw)
            if f == f:
                vals.append(f)
        except ValueError:
            pass
    if not vals:
        return None
    vals.sort()
    mid = len(vals) // 2
    return vals[mid] if (len(vals) % 2 == 1) else 0.5 * (vals[mid - 1] + vals[mid])


def _clean_label_typos(text: str) -> str:
    s = re.sub(r"\s+", " ", str(text or "").strip())
    for pat, rep in ((r"\bsnadstone\b", "sandstone"), (r"\bgrwoing\b", "growing"), (r"\blimstone\b", "limestone")):
        s = re.sub(pat, rep, s, flags=re.IGNORECASE)
    return s


def _extract_verbatim_voucher_habitat_and_habit(
    ent_vouchers: Sequence[Mapping[str, Any]], loc_tag: str
) -> Tuple[str, str, str, str]:
    """Extract `(account_habitat, bracket_cue, stolon_habit, stolon_group)` strictly from physical label text."""
    sfx = f" ({loc_tag})" if loc_tag else ""
    raw_texts: List[str] = []
    for v in ent_vouchers:
        parts = [
            _clean_label_typos(str(v.get(k) or ""))
            for k in ("habitat", "locality", "occurrenceRemarks")
            if str(v.get(k) or "").strip() and str(v.get(k) or "").strip().upper() not in {"NA", "NONE", "NULL"}
        ]
        if parts:
            raw_texts.append(" ; ".join(parts))
    joined = " ; ".join(dict.fromkeys(raw_texts))
    stolon_habit, stolon_group = "", ""
    if re.search(r"\bstoloniferous\b", joined, flags=re.IGNORECASE):
        stolon_group = "stoloniferous"
        if re.search(r"\bclimb\w*\b.*\btree\b", joined, flags=re.IGNORECASE):
            stolon_habit = "colonial perennial forming dense stoloniferous colonies, with stems sometimes climbing vertically on tree trunks"
        else:
            stolon_habit = "colonial perennial forming dense stoloniferous colonies"

    hab_clauses: List[str] = []
    place_only: List[str] = []
    for seg_raw in joined.split(";"):
        seg = seg_raw.strip().strip("., ")
        if not seg:
            continue
        seg_no_stream = re.sub(r"\b[A-Z][a-z]+\s+(?:Run|Creek|River|Brook|Branch)\b", "", seg)
        if _VERBATIM_HABITAT_KW_RE.search(seg_no_stream):
            s_c = re.sub(r"^FLORA OF [A-Z\s]+(?=[A-Z][a-z])", "", seg).strip()
            s_c = re.sub(r"^(?:Abundant|Common|Frequent|Locally\s+abundant|Scattered)(?:\s+throughout)?[.,;\s]+", "", s_c, flags=re.IGNORECASE)
            s_c = re.sub(r"^[Gg]rowing\s+(?:in|on)\s+(?:the\s+|a\s+|an\s+)?", "", s_c).strip()
            s_c = re.sub(
                r"\bjust\s+(?:north|south|east|west)\s+of\s+the\s+[^,;]+?\s+that\s+crosses\s+(the\s+)",
                r"along \1",
                s_c,
                flags=re.IGNORECASE,
            )
            s_c = re.sub(r"\bflood\s+plain\b", "floodplain", s_c, flags=re.IGNORECASE)
            if s_c and s_c.lower() not in {h.lower() for h in hab_clauses}:
                keep_proper = bool(re.match(r"^[A-Z][a-z]+\s+[A-Z]", s_c))
                hab_clauses.append(s_c if (keep_proper or len(s_c) <= 1 or not s_c[1].islower()) else (s_c[0].lower() + s_c[1:]))
        else:
            p_c = re.sub(r'\s*\(".*?"\)', "", seg).strip(" .,")
            if p_c and len(p_c) <= 60 and p_c not in place_only:
                place_only.append(p_c)

    if not hab_clauses:
        place_str = place_only[0] if place_only else ""
        cue = f"{place_str}{sfx}".strip() if place_str else loc_tag
        acct_hab = f"{place_str}, habitat unrecorded on voucher label{sfx}" if place_str else f"habitat unrecorded on voucher label{sfx}".strip()
        return acct_hab, cue, stolon_habit, stolon_group

    acct_bits: List[str] = []
    for hc in hab_clauses[:2]:
        hc_hab = re.sub(r"\s+forming\s+dense\s+stoloniferous.*$", "", hc, flags=re.IGNORECASE).strip(" ,;")
        if hc_hab:
            acct_bits.append(hc_hab)
    acct_core = ", ".join(acct_bits) or hab_clauses[0]
    cue_core = "; ".join(hab_clauses[:2])
    return f"{acct_core}{sfx}", f"{cue_core}{sfx}", stolon_habit, stolon_group


def _novel_entity_habitat_and_foliar_priors(
    cr: Mapping[str, Any], ent_vouchers: Sequence[Mapping[str, Any]], sis: str
) -> Dict[str, Any]:
    """Build novel-entity priors strictly from verbatim label text and calibrated geometry (zero GIS extrapolation)."""
    loc_tag = short_loc_label(str(cr.get("states_counties") or ""))
    hab_acct, hab_cue, stolon_habit, stolon_group = _extract_verbatim_voucher_habitat_and_habit(ent_vouchers, loc_tag)

    med_ar = _median_col(ent_vouchers, "aspect_ratio")
    med_bl = _median_col(ent_vouchers, "blade_length_mm")
    med_pet = _median_col(ent_vouchers, "petiole_length_mm")
    med_pbr = (med_pet / med_bl) if (med_bl and med_pet and med_bl > 0) else _median_col(ent_vouchers, "petiole_to_blade_ratio")
    med_cord = _median_col(ent_vouchers, "basal_cordate_index")

    out: Dict[str, Any] = {
        "common_name": "",
        "stolon_habit": stolon_habit,
        "vestiture_phrase": "",
        "floral_phrase": "",
        "habitat_phrase": hab_acct,
        "diagnostic_cue": hab_cue,
        "polymorphic_axes": {},
    }
    if stolon_group:
        out["stolon_group"] = stolon_group
    if med_ar is not None and med_ar > 0:
        if med_ar <= 1.35:
            if med_cord is not None and med_cord >= 0.04:
                shape_p = "broadly ovate to suborbicular, cordate to subcordate at base"
                out["base_group"] = "cordate"
            else:
                shape_p = "broadly ovate to suborbicular, rounded to abruptly cuneate at base"
                out["base_group"] = "cuneate"
        elif med_ar <= 2.1:
            shape_p = "elliptic to ovate-oblong, cuneate to obtuse at base"
            if med_cord is not None and med_cord < 0.03:
                out["base_group"] = "cuneate"
        elif med_ar <= 3.2:
            shape_p = "oblanceolate to elliptic-oblong, cuneate-tapering at base"
            out["base_group"] = "cuneate"
        else:
            shape_p = "narrowly oblanceolate to linear-spatulate, long-cuneate at base"
            out["base_group"] = "cuneate"
    else:
        shape_p = f"allied in basal blade outline to *{sis}*"

    if med_pbr is not None and med_pbr >= 1.5:
        pet_p = "on slender elongate petioles"
    elif med_pbr is not None and 0.65 <= med_pbr <= 1.25:
        pet_p = "on petioles subequal to or slightly shorter than blades"
    elif med_pbr is not None and 0.0 < med_pbr < 0.65:
        pet_p = "on short petioles much shorter than blades"
    else:
        pet_p = ""

    out["base_phrase"] = f"{shape_p} {pet_p}".strip() if pet_p else shape_p
    return out
