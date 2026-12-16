"""
EPA-to-FSUS physiographic province mapping, floristic state/province ordering,
and ICN nomenclatural authorship resolver for North American Packera keys.
"""

from __future__ import annotations

import json
from pathlib import Path
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.publication.keys.fsus_registry_loader import (
    PROJECT_ROOT,
    load_taxonomy_registries_cached,
)

# Floristic N-to-S and E-to-W state and Canadian province postal ordering
FLORISTIC_SUBNATION_ORDER: Tuple[str, ...] = (
    "NL", "LB", "NF", "NS", "PE", "NB", "QC", "ON",
    "ME", "NH", "VT", "MA", "RI", "CT", "NY", "NJ", "PA", "DE", "MD", "DC",
    "VA", "WV", "NC", "SC", "GA", "FL",
    "OH", "MI", "IN", "WI", "IL", "MN", "IA", "MO",
    "KY", "TN", "AL", "MS", "AR", "LA",
    "ND", "SD", "NE", "KS", "OK", "TX",
    "MB", "SK", "AB", "BC", "YT", "NT", "NU",
    "MT", "WY", "CO", "NM", "ID", "UT", "AZ", "WA", "OR", "NV", "CA", "AK",
)
_ORDER_RANK: Dict[str, int] = {code: idx for idx, code in enumerate(FLORISTIC_SUBNATION_ORDER)}

# Weakley's Flora of the Southeastern United States (FSUS) core state/DC footprint (25 units)
FSUS_CORE_STATE_CODES: Set[str] = {
    "AL", "AR", "DC", "DE", "FL", "GA", "IL", "IN", "KS", "KY", "LA", "MD",
    "MO", "MS", "NC", "NJ", "OH", "OK", "PA", "SC", "TN", "TX", "VA", "WV",
}
EASTERN_NA_POSTAL_CODES: Set[str] = {
    "NL", "NS", "PE", "NB", "QC", "ON", "MB",
    "ME", "NH", "VT", "MA", "RI", "CT", "NY", "NJ", "PA", "DE", "MD", "DC",
    "VA", "WV", "NC", "SC", "GA", "FL",
    "OH", "MI", "IN", "WI", "IL", "MN", "IA", "MO",
    "KY", "TN", "AL", "MS", "AR", "LA", "KS", "OK", "TX", "ND", "SD", "NE",
}
STATE_NAME_TO_ABBR: Dict[str, str] = {
    "ALABAMA": "AL", "ALASKA": "AK", "ARIZONA": "AZ", "ARKANSAS": "AR", "CALIFORNIA": "CA",
    "COLORADO": "CO", "CONNECTICUT": "CT", "DELAWARE": "DE", "DISTRICT OF COLUMBIA": "DC",
    "FLORIDA": "FL", "GEORGIA": "GA", "IDAHO": "ID", "ILLINOIS": "IL", "INDIANA": "IN",
    "IOWA": "IA", "KANSAS": "KS", "KENTUCKY": "KY", "LOUISIANA": "LA", "MAINE": "ME",
    "MARYLAND": "MD", "MASSACHUSETTS": "MA", "MICHIGAN": "MI", "MINNESOTA": "MN",
    "MISSISSIPPI": "MS", "MISSOURI": "MO", "MONTANA": "MT", "NEBRASKA": "NE", "NEVADA": "NV",
    "NEW HAMPSHIRE": "NH", "NEW JERSEY": "NJ", "NEW MEXICO": "NM", "NEW YORK": "NY",
    "NORTH CAROLINA": "NC", "NORTH DAKOTA": "ND", "OHIO": "OH", "OKLAHOMA": "OK",
    "OREGON": "OR", "PENNSYLVANIA": "PA", "RHODE ISLAND": "RI", "SOUTH CAROLINA": "SC",
    "SOUTH DAKOTA": "SD", "TENNESSEE": "TN", "TEXAS": "TX", "UTAH": "UT", "VERMONT": "VT",
    "VIRGINIA": "VA", "WASHINGTON": "WA", "WEST VIRGINIA": "WV", "WISCONSIN": "WI",
    "WYOMING": "WY", "ALBERTA": "AB", "BRITISH COLUMBIA": "BC", "MANITOBA": "MB",
    "NEW BRUNSWICK": "NB", "NEWFOUNDLAND AND LABRADOR": "NL", "NEWFOUNDLAND": "NL",
    "LABRADOR": "NL", "NORTHWEST TERRITORIES": "NT", "NOVA SCOTIA": "NS", "NUNAVUT": "NU",
    "ONTARIO": "ON", "PRINCE EDWARD ISLAND": "PE", "QUEBEC": "QC", "QUÉBEC": "QC",
    "SASKATCHEWAN": "SK", "YUKON": "YT",
}
FSUS_PROVINCE_KEYWORDS: Tuple[Tuple[str, Tuple[str, ...]], ...] = (
    ("Mt", ("blue ridge", "ridge and valley", "central appalachians", "southwestern appalachians", "western allegheny", "allegheny", "cumberland")),
    ("Pd", ("piedmont",)),
    ("Cp", ("coastal plain", "southeastern plains", "south central plains", "mississippi alluvial", "loess plains", "pine barrens", "florida", "gulf coast")),
    ("Ip", ("interior plateau", "interior river valleys", "bluegrass", "nashville basin")),
    ("Oz", ("ozark", "boston mountains", "ouachita", "arkansas valley")),
    ("Gl", ("corn belt", "driftless", "drift plains", "erie drift", "lake plains", "northern lakes", "hardwood forests", "till plains", "great lakes", "mixed wood shield")),
    ("Gp", ("great plains", "irregular plains", "cross timbers", "blackland prairies", "flint hills", "agassiz", "glaciated plains", "prairie")),
    ("Ne", ("northeastern highlands", "northeastern coastal", "acadian", "laurentian", "atlantic maritime", "northern appalachian", "st lawrence")),
    ("Bor", ("boreal", "taiga", "hudson", "subarctic")),
)
FSUS_PROVINCE_ORDER: Tuple[str, ...] = ("Mt", "Pd", "Cp", "Ip", "Oz", "Gl", "Gp", "Ne", "Bor", "W")
FSUS_CORE_PROVINCES: Set[str] = {"Mt", "Pd", "Cp", "Ip", "Oz"}

CURATED_SPECIES_AUTHORSHIP: Dict[str, str] = {
    "Packera anonyma": "(Alph. Wood) W.A. Weber & Á. Löve",
    "Packera antennariifolia": "(Britton) W.A. Weber & Á. Löve",
    "Packera aurea": "(L.) Á. Löve & D. Löve",
    "Packera cana": "(Hook.) W.A. Weber & Á. Löve",
    "Packera crawfordii": "(Britton) A.M. Mahoney & R.R. Kowal",
    "Packera cymbalaria": "(Pursh) W.A. Weber & Á. Löve",
    "Packera debilis": "(Nutt.) W.A. Weber & Á. Löve",
    "Packera dimorphophylla": "(Greene) W.A. Weber & Á. Löve",
    "Packera dubia": "(Spreng.) Trock & Mabb.",
    "Packera fendleri": "(A. Gray) W.A. Weber & Á. Löve",
    "Packera glabella": "(Poir.) C. Jeffrey",
    "Packera hartiana": "(A. Heller) W.A. Weber & Á. Löve",
    "Packera hyperborealis": "(Greenm.) Á. Löve & D. Löve",
    "Packera indecora": "(Greene) Á. Löve & D. Löve",
    "Packera insulae-regalis": "R.R. Kowal",
    "Packera memmingeri": "(Britton ex Small) Weakley",
    "Packera × memmingeri": "(Britton ex Small) Weakley",
    "Packera millefolium": "(Torr. & A. Gray) W.A. Weber & Á. Löve",
    "Packera millelobata": "(Rydb.) W.A. Weber & Á. Löve",
    "Packera multilobata": "(Torr. & A. Gray) W.A. Weber & Á. Löve",
    "Packera neomexicana": "(A. Gray) W.A. Weber & Á. Löve",
    "Packera obovata": "(Muhl. ex Willd.) W.A. Weber & Á. Löve",
    "Packera ogotorukensis": "(Packer) Á. Löve & D. Löve",
    "Packera pauciflora": "(Pursh) Á. Löve & D. Löve",
    "Packera paupercula": "(Michx.) Á. Löve & D. Löve",
    "Packera plattensis": "(Nutt.) W.A. Weber & Á. Löve",
    "Packera pseudaurea": "(Rydb.) W.A. Weber & Á. Löve",
    "Packera schweinitziana": "(Nutt.) W.A. Weber & Á. Löve",
    "Packera serpenticola": "Boufford, Kartesz, S.H. Shi & R. Zhou",
    "Packera streptanthifolia": "(Greene) W.A. Weber & Á. Löve",
    "Packera subnuda": "(DC.) Trock & T.M. Barkley",
    "Packera tampicana": "(DC.) C. Jeffrey",
    "Packera texensis": "O'Kennon & Trock",
    "Packera thurberi": "(A. Gray) B.L. Turner",
}

CURATED_HOMOTYPIC_SYNONYMS: Dict[str, Tuple[str, ...]] = {
    "Packera anonyma": ("Senecio anonymus Alph. Wood", "Senecio smallii Britton"),
    "Packera aurea": ("Senecio aureus L.",),
    "Packera cymbalaria": ("Senecio cymbalaria Pursh",),
    "Packera dubia": ("Packera tomentosa (Michx.) C. Jeffrey", "Senecio tomentosus Michx."),
    "Packera glabella": ("Senecio glabellus Poir.",),
    "Packera millefolium": ("Senecio millefolium Torr. & A. Gray",),
    "Packera obovata": ("Senecio obovatus Muhl. ex Willd.",),
    "Packera paupercula": ("Senecio pauperculus Michx.",),
    "Packera plattensis": ("Senecio plattensis Nutt.",),
    "Packera pseudaurea": ("Senecio pseudaureus Rydb.",),
}


def normalize_author_spacing(auth: str) -> str:
    """Standardize botanical author spacing (for example 'W.A.Weber & Á.Löve' to 'W.A. Weber & Á. Löve')."""
    s = re.sub(r"\s+", " ", str(auth or "").strip())
    if not s:
        return ""
    s = re.sub(r"\.([A-ZÁÉÍÓÚÄÖÜ][a-z])", r". \1", s)
    return re.sub(r"\s*&\s*", " & ", s).strip()


def extract_basionym_author_citation(basionym_full: str) -> Tuple[str, str]:
    """Split a basionym string into `(italic_name_tokens, basionym_author_for_parentheses)`."""
    txt = re.sub(r"\s+", " ", str(basionym_full or "").strip())
    if not txt:
        return "", ""
    m_inf = re.match(
        r"^([A-Z][a-z-]+\s+[a-z][a-z-]+\s+(?:subsp|ssp|var|f|forma)\.?\s+[a-z][a-z-]+)\s*(.*)$", txt
    )
    if m_inf:
        name_part, auth_raw = m_inf.group(1).strip(), m_inf.group(2).strip()
    else:
        m_bin = re.match(r"^([A-Z][a-z-]+\s+(?:×\s*)?[a-z][a-z-]+)\s*(.*)$", txt)
        if not m_bin:
            return txt, ""
        name_part, auth_raw = m_bin.group(1).strip(), m_bin.group(2).strip()
    auth_clean = normalize_author_spacing(auth_raw)
    if not auth_clean:
        return name_part, ""
    m_par = re.match(r"^\(([^()]+)\)\s*.+$", auth_clean)
    return name_part, (m_par.group(1).strip() if m_par else auth_clean)


def format_icn_italic_binomial_or_trinomial(name_raw: str, bold: bool = False) -> str:
    """Format scientific name with ICN rank-aware italics (and optional bold-italics)."""
    txt = re.sub(r"\s+", " ", str(name_raw or "").strip())
    if not txt:
        return ""
    wrap = "***" if bold else "*"
    txt_norm = re.sub(r"^([A-Z][a-z-]+)\s+[xX×]\s*([a-z][a-z-]+)", r"\1 ×\2", txt)
    if re.match(r"^Packera\s+×[a-z][a-z-]+$", txt_norm):
        g, rest = txt_norm.split(" ", 1)
        return f"{wrap}{g}{wrap} ×{wrap}{rest[1:]}{wrap}"
    parts = txt_norm.split()
    if len(parts) == 2 and re.match(r"^[A-Z][a-z-]+$", parts[0]) and re.match(r"^[a-z][a-z-]+$", parts[1]):
        return f"{wrap}{parts[0]} {parts[1]}{wrap}"
    if len(parts) == 4 and parts[2] in {"var.", "subsp.", "f."}:
        return f"{wrap}{parts[0]} {parts[1]}{wrap} {parts[2]} {wrap}{parts[3]}{wrap}"
    return f"{wrap}{txt_norm}{wrap}"


def format_icn_italic_binomial_or_trinomial_with_author(raw_syn: str) -> str:
    """Italicize genus, species, and variety tokens while keeping rank words and authors Roman."""
    s = re.sub(r"\s+", " ", str(raw_syn or "").strip())
    if not s:
        return ""
    m_i = re.match(r"^([A-Z][a-z-]+)\s+([a-z][a-z-]+)\s+(subsp|ssp|var|f|forma)\.?\s+([a-z][a-z-]+)\s*(.*)$", s)
    if m_i:
        rk, au = m_i.group(3).rstrip(".") + ".", normalize_author_spacing(m_i.group(5))
        return f"*{m_i.group(1)} {m_i.group(2)}* {rk} *{m_i.group(4)}*" + (f" {au}" if au else "")
    m_h = re.match(r"^([A-Z][a-z-]+)\s+[xX×]\s*([a-z][a-z-]+)\s*(.*)$", s)
    if m_h:
        au = normalize_author_spacing(m_h.group(3))
        return f"*{m_h.group(1)}* ×*{m_h.group(2)}*" + (f" {au}" if au else "")
    m_b = re.match(r"^([A-Z][a-z-]+)\s+([a-z][a-z-]+)\s*(.*)$", s)
    if m_b:
        au = normalize_author_spacing(m_b.group(3))
        return f"*{m_b.group(1)} {m_b.group(2)}*" + (f" {au}" if au else "")
    return s


def format_fsus_abbreviated_key_terminal(
    taxon_name: str,
    *,
    parent_species: str = "",
    concept_row: Optional[Mapping[str, Any]] = None,
    in_part_note: str = "",
    plain_text: bool = False,
) -> str:
    """Format author-free FSUS abbreviated-genus key terminal (`***P. glabella***`, `***P.*** ×***memmingeri***`)."""
    clean = re.sub(r"\s+", " ", str(taxon_name or "").strip())
    w, it = ("", "") if plain_text else ("***", "*")

    def _with_part(base_str: str) -> str:
        note = str(in_part_note or "").strip()
        if not note:
            return base_str
        if not plain_text:
            note = re.sub(r"\b(var\.|subsp\.)\s+([a-z][a-z-]+)\b", rf"\1 {it}\2{it}", note)
        return f"{base_str} ({note})"

    if concept_row and bool(concept_row.get("is_novel_entity")):
        rk = str(concept_row.get("recommended_rank") or "").strip()
        idx_n = int(concept_row.get("novel_index") or 1)
        if rk in {"Recommended_New_Species", "Candidate_New_Species_Pending_DNA"} or not parent_species.startswith("Packera "):
            return _with_part(f"{w}P.{w} sp. {idx_n}")
        return _with_part(f"{w}P. {parent_species.split()[1]}{w} var. {idx_n}")
    if concept_row and bool(concept_row.get("is_untypified_lineage")):
        sp_ep = parent_species.split()[1] if parent_species.startswith("Packera ") else "sp"
        if bool(concept_row.get("is_typical_lineage")):
            return _with_part(f"{w}P. {sp_ep}{w} var. {w}{sp_ep}{w}")
        return _with_part(f"{w}P. {sp_ep}{w} var. {int(concept_row.get('provisional_var_index') or 1)}")
    if concept_row and str(concept_row.get("taxonomic_verdict") or "") in {"Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species"}:
        return _with_part(f"{w}P. {str(concept_row.get('epithet_key') or clean.split()[-1]).strip()}{w}")
    if "memmingeri" in clean.lower():
        return _with_part(f"{w}P.{w} ×{w}memmingeri{w}")
    if m_var := re.match(r"^Packera\s+([a-z-]+)\s+(var\.|subsp\.)\s+([a-z-]+)\b", clean):
        return _with_part(f"{w}P. {m_var.group(1)}{w} {m_var.group(2)} {w}{m_var.group(3)}{w}")
    if m_nv := re.match(r"^Packera\s+([a-z-]+)\s+var\.\s+(\d+)\b", clean):
        return _with_part(f"{w}P. {m_nv.group(1)}{w} var. {m_nv.group(2)}")
    if m_ns := re.match(r"^Packera\s+sp\.\s+(\d+)\b", clean):
        return _with_part(f"{w}P.{w} sp. {m_ns.group(1)}")
    if m_bin := re.match(r"^Packera\s+([a-z-]+)\b", clean):
        return _with_part(f"{w}P. {m_bin.group(1)}{w}")
    return _with_part(f"{w}{clean}{w}" if clean else f"{w}P.{w} sp.")


def _collect_homotypic_synonyms(
    sp_bin: str, bmap: Mapping[str, Mapping[str, Any]], primary_synonyms: Sequence[str] = ()
) -> List[str]:
    out: List[str] = []
    seen_low: Set[str] = {sp_bin.strip().lower()}
    for ps in primary_synonyms:
        ps_c = str(ps or "").strip()
        if ps_c and ps_c.lower() not in seen_low:
            seen_low.add(ps_c.lower())
            out.append(ps_c)
    raw_h = str((bmap.get(sp_bin) or {}).get("homotypic_synonyms_json") or "")
    if raw_h:
        try:
            for item in json.loads(raw_h):
                s = str(item).strip()
                if s and " ".join(s.split()[:2]).lower() != sp_bin.lower() and s.lower() not in seen_low:
                    seen_low.add(s.lower())
                    out.append(s)
        except Exception:
            pass
    for fallback_syn in CURATED_HOMOTYPIC_SYNONYMS.get(sp_bin, ()):
        if fallback_syn.lower() not in seen_low:
            seen_low.add(fallback_syn.lower())
            out.append(fallback_syn)
    return out


def format_fsus_taxon_terminal(
    taxon_name: str,
    *,
    parent_species: str = "",
    backbone_map: Optional[Mapping[str, Mapping[str, Any]]] = None,
    concept_row: Optional[Mapping[str, Any]] = None,
    fallback_authorship: str = "",
    primary_synonyms: Sequence[str] = (),
) -> Tuple[str, str]:
    """Return `(account_header_citation, synonymy_bracket_str)` following Weakley FSUS and ICN rules."""
    clean = re.sub(r"\s+", " ", str(taxon_name or "").strip())
    bmap = backbone_map or {}
    if not clean:
        return "***Packera*** sp.", ""

    def _sp_header(sp_b: str) -> str:
        au = (
            CURATED_SPECIES_AUTHORSHIP.get(sp_b)
            or normalize_author_spacing(str((bmap.get(sp_b) or {}).get("accepted_authorship") or ""))
            or normalize_author_spacing(fallback_authorship)
        )
        return f"***{sp_b}*** {au}".strip() if au else format_icn_italic_binomial_or_trinomial(sp_b, bold=True)

    def _fmt_hom(sp_b: str) -> str:
        hs = _collect_homotypic_synonyms(sp_b, bmap, primary_synonyms)
        return f"[{'; '.join(f'= {format_icn_italic_binomial_or_trinomial_with_author(s)}' for s in hs[:3])}]" if hs else ""

    if concept_row and bool(concept_row.get("is_novel_entity")):
        rk = str(concept_row.get("recommended_rank") or "").strip()
        idx_n = int(concept_row.get("novel_index") or 1)
        cats_n = str(concept_row.get("catalog_numbers") or concept_row.get("novel_entity_id") or "").replace(";", ", ").strip()
        syn_c = f"[candidate voucher(s), not published types: {cats_n}]" if cats_n else ""
        if rk in {"Recommended_New_Species", "Candidate_New_Species_Pending_DNA"} or not parent_species.startswith("Packera "):
            return f"***Packera*** sp. {idx_n} ined.", syn_c
        return f"{_sp_header(parent_species)} var. {idx_n} ined.", syn_c

    if concept_row and bool(concept_row.get("is_untypified_lineage")):
        sp_b = parent_species if parent_species.startswith("Packera ") else clean
        sp_ep = sp_b.split()[1] if len(sp_b.split()) >= 2 else "sp"
        if bool(concept_row.get("is_typical_lineage")):
            return f"{_sp_header(sp_b)} var. ***{sp_ep}***", _fmt_hom(sp_b)
        return f"{_sp_header(sp_b)} var. {int(concept_row.get('provisional_var_index') or 1)} ined.", ""

    if concept_row and str(concept_row.get("taxonomic_verdict") or "") in {"Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species"}:
        bas_raw = str(concept_row.get("basionym_name") or "").strip()
        _, orig_auth = extract_basionym_author_citation(bas_raw)
        comb_bin = f"Packera {str(concept_row.get('epithet_key') or clean.split()[-1]).strip()}"
        syn_res = f"[= {format_icn_italic_binomial_or_trinomial_with_author(bas_raw)}]" if bas_raw else ""
        if ex_auth := CURATED_SPECIES_AUTHORSHIP.get(comb_bin):
            return f"***{comb_bin}*** {ex_auth}", syn_res
        par_a = f"({orig_auth}) comb. nov. ined." if orig_auth else "comb. nov. ined."
        return f"***{comb_bin}*** {par_a}", syn_res

    if m_var := re.match(r"^(Packera\s+[a-z-]+)\s+(var\.|subsp\.)\s+([a-z-]+)(?:\s+(.+))?$", clean):
        sp_bin, rk_tok, v_ep, trailing_auth = m_var.group(1), m_var.group(2), m_var.group(3), (m_var.group(4) or "").strip()
        sp_fmt = _sp_header(sp_bin)
        if v_ep == sp_bin.split()[1]:
            return f"{sp_fmt} {rk_tok} ***{v_ep}***", _fmt_hom(sp_bin)
        nom_act = str((concept_row or {}).get("nomenclatural_action_needed") or "").strip()
        bas_raw = str((concept_row or {}).get("basionym_name") or "").strip()
        bas_nm, orig_auth = extract_basionym_author_citation(bas_raw)
        is_self_bas = bas_nm.lower() == f"{sp_bin} {rk_tok} {v_ep}".lower()
        if trailing_auth and (nom_act == "Existing_Packera_Comb_Available" or not nom_act):
            syn_s = f"[= {format_icn_italic_binomial_or_trinomial_with_author(bas_raw)}]" if (bas_raw and not is_self_bas) else ""
            return f"{sp_fmt} {rk_tok} ***{v_ep}*** {normalize_author_spacing(trailing_auth)}", syn_s
        stat_tag = "comb. et stat. nov. ined." if "Stat_Nov" in nom_act else "comb. nov. ined."
        par_auth = f"({orig_auth}) {stat_tag}" if orig_auth else stat_tag
        syn_part = f"[= {format_icn_italic_binomial_or_trinomial_with_author(bas_raw)}]" if (bas_nm and not is_self_bas) else ""
        return f"{sp_fmt} {rk_tok} ***{v_ep}*** {par_auth}".strip(), syn_part

    if clean == "Packera memmingeri" or "memmingeri" in clean.lower():
        return f"***Packera*** ×***memmingeri*** {CURATED_SPECIES_AUTHORSHIP['Packera memmingeri']}", "[= *Senecio* ×*memmingeri* Britton ex Small]"

    return _sp_header(clean), _fmt_hom(clean)


def map_ecoregions_to_fsus_provinces(ecoregions: Iterable[str]) -> List[str]:
    """Map EPA/CEC Level III ecoregion strings to ordered FSUS physiographic province codes."""
    found: Set[str] = set()
    for raw in ecoregions:
        low = re.sub(r"[._-]+", " ", str(raw or "").strip().lower())
        if not low or low in {"na", "unknown", "unassigned", "none"}:
            continue
        matched = False
        for code, kws in FSUS_PROVINCE_KEYWORDS:
            if any(kw in low for kw in kws):
                found.add(code)
                matched = True
        if not matched and any(w in low for w in ("rockies", "sierra", "cascade", "basin", "cordillera", "sonoran")):
            found.add("W")
    return [c for c in FSUS_PROVINCE_ORDER if c in found]


def normalize_postal_subnation(raw_state: Any) -> str:
    """Normalize state/province full names or abbreviations to 2-letter US/CA postal codes."""
    s = re.sub(r"\s+", " ", str(raw_state or "").strip()).upper()
    if not s or s in {"NA", "NAN", "NONE", "NULL", "UNKNOWN", "UNASSIGNED"}:
        return ""
    if re.match(r"^(?:US|CA)-([A-Z]{2})$", s):
        s = s.split("-", 1)[1]
    if len(s) == 2 and s in _ORDER_RANK:
        return "NL" if s in {"NF", "LB"} else s
    return STATE_NAME_TO_ABBR.get(s, "")


def sort_subnations_floristically(codes: Iterable[str], eastern_scope_only: bool = False) -> Tuple[List[str], List[str]]:
    """Return `(eastern_sorted_codes, western_extra_codes)` in floristic north-to-south, east-to-west order."""
    clean = {normalize_postal_subnation(c) for c in codes}
    clean.discard("")
    ordered = sorted(clean, key=lambda c: (_ORDER_RANK.get(c, 999), c))
    if not eastern_scope_only:
        return ordered, []
    east = [c for c in ordered if c in EASTERN_NA_POSTAL_CODES]
    west = [c for c in ordered if c not in EASTERN_NA_POSTAL_CODES]
    return (east if east else ordered), (west if east else [])


def is_taxon_in_fsus_footprint(subnations: Iterable[str]) -> bool:
    """Return True if at least one normalized subnation lies inside Weakley's FSUS core footprint."""
    return any(normalize_postal_subnation(c) in FSUS_CORE_STATE_CODES for c in subnations)


def format_fsus_distribution_string(
    provs: Sequence[str],
    subnations_east: Sequence[str],
    subnations_west: Sequence[str],
    *,
    fsus_only: bool = False,
) -> str:
    """Format authentic FSUS distribution line: `Mt, Pd, Cp (FSUS states) {extralimital}`."""
    _ = fsus_only
    fsus_st = sorted({c for c in subnations_east if c in FSUS_CORE_STATE_CODES})
    extra_east = sorted({c for c in subnations_east if c not in FSUS_CORE_STATE_CODES})
    west_clean = sorted(set(subnations_west))
    ext_bits: List[str] = []
    if extra_east:
        ext_bits.append(", ".join(extra_east))
    if west_clean:
        ext_bits.append(", ".join(west_clean) if len(west_clean) <= 4 else "w. North America")
    ext_str = f" {{{'; '.join(ext_bits)}}}" if ext_bits else ""
    if fsus_st:
        core_provs = [p for p in provs if p in FSUS_CORE_PROVINCES]
        p_txt = ", ".join(core_provs or provs[:3])
        return f"{p_txt} ({', '.join(fsus_st)}){ext_str}".strip()
    return f"{', '.join(provs)}{ext_str}".strip() or "e. North America"


def load_taxonomy_registries(workspace_root: Path = PROJECT_ROOT) -> Dict[str, Any]:
    """Load flat `data/taxonomy/` and `data/cytology/` registries for FSUS key and account synthesis."""
    return load_taxonomy_registries_cached(str(Path(workspace_root).resolve()), normalize_postal_subnation)
