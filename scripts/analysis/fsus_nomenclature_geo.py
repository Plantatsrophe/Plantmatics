"""
EPA-to-FSUS physiographic province mapping, floristic state/province ordering,
and ICN nomenclatural authorship resolver for North American Packera keys.
"""

from __future__ import annotations

import csv
import functools
import json
from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, Iterable, List, Mapping, Optional, Set, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]

# Floristic N-to-S and E-to-W state and Canadian province postal ordering (FSUS style)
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

TDWG_TO_POSTAL: Dict[str, str] = {
    "ALA": "AL", "ARK": "AR", "CNT": "CT", "DEL": "DE", "FLA": "FL", "GEO": "GA",
    "ILL": "IL", "INI": "IN", "IOW": "IA", "KAN": "KS", "KTY": "KY", "LAB": "NL",
    "LOU": "LA", "MAI": "ME", "MAN": "MB", "MAS": "MA", "MIC": "MI", "MIN": "MN",
    "MRY": "MD", "MSI": "MS", "MSO": "MO", "NBR": "NB", "NCA": "NC", "NDA": "ND",
    "NEB": "NE", "NFL": "NL", "NSC": "NS", "NUN": "NU", "NWH": "NH", "NWJ": "NJ",
    "NWT": "NT", "NWY": "NY", "OHI": "OH", "OKL": "OK", "ONT": "ON", "PEI": "PE",
    "PEN": "PA", "QUE": "QC", "RHO": "RI", "SAS": "SK", "SCA": "SC", "SDA": "SD",
    "TEN": "TN", "TEX": "TX", "VER": "VT", "VRG": "VA", "WDC": "DC", "WIS": "WI",
    "WVA": "WV", "ABT": "AB", "ASK": "AK", "BRC": "BC", "CAL": "CA", "COL": "CO",
    "IDA": "ID", "MNT": "MT", "NEV": "NV", "NWM": "NM", "ORE": "OR", "UTA": "UT",
    "WAS": "WA", "WYO": "WY", "YUK": "YT",
}

FSUS_PROVINCE_KEYWORDS: Tuple[Tuple[str, Tuple[str, ...]], ...] = (
    ("Cp", ("coastal plain", "southeastern plains", "south central plains", "mississippi alluvial", "loess plains", "pine barrens", "florida", "gulf coast")),
    ("Pd", ("piedmont",)),
    ("Mt", ("blue ridge", "ridge and valley", "central appalachians", "southwestern appalachians", "western allegheny", "allegheny", "cumberland")),
    ("Ip", ("interior plateau", "interior river valleys", "bluegrass", "nashville basin")),
    ("Oz", ("ozark", "boston mountains", "ouachita", "arkansas valley")),
    ("Gl", ("corn belt", "driftless", "drift plains", "erie drift", "lake plains", "northern lakes", "hardwood forests", "till plains", "great lakes", "mixed wood shield")),
    ("Gp", ("great plains", "irregular plains", "cross timbers", "blackland prairies", "flint hills", "agassiz", "glaciated plains", "prairie")),
    ("Ne", ("northeastern highlands", "northeastern coastal", "acadian", "laurentian", "atlantic maritime", "northern appalachian", "st lawrence")),
    ("Bor", ("boreal", "taiga", "hudson", "subarctic")),
)
FSUS_PROVINCE_ORDER: Tuple[str, ...] = ("Cp", "Pd", "Mt", "Ip", "Oz", "Gl", "Gp", "Ne", "Bor", "W")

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


def normalize_author_spacing(auth: str) -> str:
    """Standardize botanical author spacing (for example 'W.A.Weber & Á.Löve' to 'W.A. Weber & Á. Löve')."""
    s = re.sub(r"\s+", " ", str(auth or "").strip())
    if not s:
        return ""
    s = re.sub(r"\.([A-ZÁÉÍÓÚÄÖÜ][a-z])", r". \1", s)
    s = re.sub(r"\s*&\s*", " & ", s)
    return s.strip()


def extract_basionym_author_citation(basionym_full: str) -> Tuple[str, str]:
    """Split a basionym string into `(italic_name_tokens, basionym_author_for_parentheses)`."""
    txt = re.sub(r"\s+", " ", str(basionym_full or "").strip())
    if not txt:
        return "", ""
    m_inf = re.match(
        r"^([A-Z][a-z-]+\s+[a-z][a-z-]+\s+(?:subsp|ssp|var|f|forma)\.?\s+[a-z][a-z-]+)\s*(.*)$",
        txt,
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
    orig_auth = m_par.group(1).strip() if m_par else auth_clean
    return name_part, orig_auth


def format_icn_italic_binomial_or_trinomial(name_raw: str, bold: bool = False) -> str:
    """Format scientific name with ICN rank-aware italics (and optional bold-italics for key terminals)."""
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
    """Italicize genus, species, and variety tokens while keeping rank words and author citations Roman."""
    s = re.sub(r"\s+", " ", str(raw_syn or "").strip())
    if not s:
        return ""
    m_i = re.match(
        r"^([A-Z][a-z-]+)\s+([a-z][a-z-]+)\s+(subsp|ssp|var|f|forma)\.?\s+([a-z][a-z-]+)\s*(.*)$",
        s,
    )
    if m_i:
        rk = m_i.group(3).rstrip(".") + "."
        au = normalize_author_spacing(m_i.group(5))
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


def format_fsus_taxon_terminal(
    taxon_name: str,
    *,
    parent_species: str = "",
    backbone_map: Optional[Mapping[str, Mapping[str, Any]]] = None,
    concept_row: Optional[Mapping[str, Any]] = None,
    fallback_authorship: str = "",
) -> Tuple[str, str]:
    """Return `(terminal_key_citation, synonymy_bracket_str)` following Weakley FSUS and ICN rules."""
    clean = re.sub(r"\s+", " ", str(taxon_name or "").strip())
    bmap = backbone_map or {}
    if not clean:
        return "***Packera*** sp.", ""
    if concept_row and bool(concept_row.get("is_novel_entity")):
        rk_nov = str(concept_row.get("recommended_rank") or "").strip()
        eid_n = str(concept_row.get("novel_entity_id") or "").strip()
        loc_s = str(concept_row.get("short_loc") or "").strip()
        idx_n = int(concept_row.get("novel_index") or 1)
        cats_n = str(concept_row.get("catalog_numbers") or eid_n).replace(";", ", ").strip()
        syn_cand = f"[candidate voucher(s), not published types: {cats_n}]" if cats_n else ""
        tag_bits = [b for b in (loc_s, eid_n) if b]
        n_u_raw = concept_row.get("n_unique_vouchers") or concept_row.get("n_vouchers")
        prov_sfx = f" [Provisional; n={int(n_u_raw)}]" if (n_u_raw is not None and str(n_u_raw).strip().isdigit() and int(n_u_raw) > 0) else " [Provisional]"
        if rk_nov in {"Recommended_New_Species", "Candidate_New_Species_Pending_DNA"}:
            if parent_species and parent_species.startswith("Packera "):
                tag_bits.append(f"aff. *{parent_species}*")
            if rk_nov == "Candidate_New_Species_Pending_DNA":
                tag_bits.append("pending DNA")
            return f"***Packera*** sp. {idx_n} [{'; '.join(tag_bits)}] ined.{prov_sfx}", syn_cand
        sp_bin = parent_species if parent_species.startswith("Packera ") else clean
        sp_auth = (
            CURATED_SPECIES_AUTHORSHIP.get(sp_bin)
            or normalize_author_spacing(str((bmap.get(sp_bin) or {}).get("accepted_authorship") or ""))
        )
        sp_fmt = f"***{sp_bin}*** {sp_auth}".strip() if sp_auth else f"***{sp_bin}***"
        return f"{sp_fmt} var. {idx_n} [{'; '.join(tag_bits)}] ined.{prov_sfx}", syn_cand

    if "sp. nov." in clean or "var. nov." in clean or clean.startswith("Putative_Novel"):
        return clean, ""

    if concept_row and str(concept_row.get("taxonomic_verdict") or "") in {"Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species"}:
        bas_raw = str(concept_row.get("basionym_name") or "").strip()
        _, orig_auth = extract_basionym_author_citation(bas_raw)
        ep_r = str(concept_row.get("epithet_key") or clean.split()[-1]).strip()
        comb_bin = f"Packera {ep_r}"
        ex_auth = CURATED_SPECIES_AUTHORSHIP.get(comb_bin)
        syn_res = f"[= {format_icn_italic_binomial_or_trinomial_with_author(bas_raw)}]" if bas_raw else ""
        if ex_auth:
            return f"***{comb_bin}*** {ex_auth}", syn_res
        par_a = f"({orig_auth}) comb. nov. ined." if orig_auth else "comb. nov. ined."
        return f"***{comb_bin}*** {par_a}", syn_res

    m_var = re.match(r"^(Packera\s+[a-z-]+)\s+(var\.|subsp\.)\s+([a-z-]+)(?:\s+(.+))?$", clean)
    if m_var:
        sp_bin, rk_tok, v_ep, trailing_auth = (
            m_var.group(1),
            m_var.group(2),
            m_var.group(3),
            (m_var.group(4) or "").strip(),
        )
        sp_ep = sp_bin.split()[1]
        sp_auth = (
            CURATED_SPECIES_AUTHORSHIP.get(sp_bin)
            or normalize_author_spacing(str((bmap.get(sp_bin) or {}).get("accepted_authorship") or ""))
            or normalize_author_spacing(fallback_authorship)
        )
        sp_fmt = f"***{sp_bin}*** {sp_auth}".strip() if sp_auth else f"***{sp_bin}***"
        if v_ep == sp_ep:
            hom_syns: List[str] = []
            raw_h = str((bmap.get(sp_bin) or {}).get("homotypic_synonyms_json") or "")
            if raw_h:
                try:
                    hom_syns = [
                        str(x).strip()
                        for x in json.loads(raw_h)
                        if str(x).strip() and not str(x).strip().lower().startswith("packera ")
                    ]
                except Exception:
                    hom_syns = []
            syn_bits = [f"= {format_icn_italic_binomial_or_trinomial_with_author(s)}" for s in hom_syns[:2]]
            return f"{sp_fmt} {rk_tok} ***{v_ep}***", (f"[{'; '.join(syn_bits)}]" if syn_bits else "")

        nom_act = str((concept_row or {}).get("nomenclatural_action_needed") or "").strip()
        bas_raw = str((concept_row or {}).get("basionym_name") or "").strip()
        if trailing_auth and (nom_act == "Existing_Packera_Comb_Available" or not nom_act):
            v_auth = normalize_author_spacing(trailing_auth)
            syn_s = f"[= {format_icn_italic_binomial_or_trinomial_with_author(bas_raw)}]" if bas_raw else ""
            return f"{sp_fmt} {rk_tok} ***{v_ep}*** {v_auth}", syn_s

        bas_nm, orig_auth = extract_basionym_author_citation(bas_raw)
        stat_tag = "comb. et stat. nov. ined." if "Stat_Nov" in nom_act else "comb. nov. ined."
        par_auth = f"({orig_auth}) {stat_tag}" if orig_auth else stat_tag
        syn_part = f"[= {format_icn_italic_binomial_or_trinomial_with_author(bas_raw)}]" if bas_nm else ""
        return f"{sp_fmt} {rk_tok} ***{v_ep}*** {par_auth}".strip(), syn_part

    if clean == "Packera memmingeri" or "memmingeri" in clean.lower():
        auth_m = CURATED_SPECIES_AUTHORSHIP["Packera memmingeri"]
        return f"***Packera*** ×***memmingeri*** {auth_m}", "[= *Senecio* ×*memmingeri* Britton ex Small]"

    sp_auth = (
        CURATED_SPECIES_AUTHORSHIP.get(clean)
        or normalize_author_spacing(str((bmap.get(clean) or {}).get("accepted_authorship") or ""))
        or normalize_author_spacing(fallback_authorship)
    )
    term = f"***{clean}*** {sp_auth}".strip() if sp_auth else format_icn_italic_binomial_or_trinomial(clean, bold=True)
    hom_s: List[str] = []
    raw_h = str((bmap.get(clean) or {}).get("homotypic_synonyms_json") or "")
    if raw_h:
        try:
            hom_s = [
                str(x).strip()
                for x in json.loads(raw_h)
                if str(x).strip() and not str(x).strip().lower().startswith("packera ")
            ]
        except Exception:
            hom_s = []
    syn_b = (
        f"[= {'; = '.join(format_icn_italic_binomial_or_trinomial_with_author(s) for s in hom_s[:2])}]"
        if hom_s
        else ""
    )
    return term, syn_b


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


@functools.lru_cache(maxsize=8)
def _load_taxonomy_registries_cached(ws_str: str) -> Dict[str, Any]:
    ws = Path(ws_str)
    tax_dir = ws / "data" / "taxonomy"
    backbone: Dict[str, Dict[str, Any]] = {}
    ns_ranges: Dict[str, Set[str]] = {}
    concepts_by_id: Dict[str, Dict[str, Any]] = {}
    concepts_by_parent: Dict[str, List[Dict[str, Any]]] = {}

    prof_p = tax_dir / "public_taxon_backbone_profiles.csv"
    if prof_p.is_file():
        with prof_p.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                sp = str(row.get("species_standardized") or "").strip()
                if sp:
                    backbone[sp] = dict(row)
                    raw_tdwg = str(row.get("tdwg_native_codes_json") or "")
                    for m_id in re.finditer(r"'ID':\s*'([A-Z]{3})'", raw_tdwg):
                        if p_code := TDWG_TO_POSTAL.get(m_id.group(1), ""):
                            ns_ranges.setdefault(sp, set()).add(p_code)

    ns_p = tax_dir / "public_natureserve_subnational_ranges.csv"
    if ns_p.is_file():
        with ns_p.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                sp = str(row.get("species_standardized") or "").strip()
                sub = normalize_postal_subnation(row.get("subnation_code"))
                is_nat = str(row.get("is_native") or "0").strip() in {"1", "True", "true"}
                if sp and sub and is_nat:
                    ns_ranges.setdefault(sp, set()).add(sub)

    hic_p = tax_dir / "historical_infraspecific_concepts.csv"
    if hic_p.is_file():
        with hic_p.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                cid = str(row.get("concept_id") or "").strip()
                par = str(row.get("parent_species") or "").strip()
                if cid and par:
                    d = dict(row)
                    concepts_by_id[cid] = d
                    concepts_by_parent.setdefault(par, []).append(d)
    elif (db_p := ws / "data" / "plantmatics.sqlite").is_file():
        try:
            with sqlite3.connect(f"file:{db_p}?mode=ro", uri=True) as conn:
                conn.row_factory = sqlite3.Row
                tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
                if "historical_infraspecific_concepts" in tbls:
                    for r in conn.execute("SELECT * FROM historical_infraspecific_concepts").fetchall():
                        d = dict(r)
                        cid, par = str(d.get("concept_id") or ""), str(d.get("parent_species") or "")
                        if cid and par:
                            concepts_by_id[cid] = d
                            concepts_by_parent.setdefault(par, []).append(d)
        except sqlite3.Error:
            pass

    return {
        "backbone": backbone,
        "native_subnations": ns_ranges,
        "concepts_by_id": concepts_by_id,
        "concepts_by_parent": concepts_by_parent,
    }


def load_taxonomy_registries(workspace_root: Path = PROJECT_ROOT) -> Dict[str, Any]:
    """Load flat `data/taxonomy/` backbone profiles, NatureServe ranges, and historical concept registries."""
    return _load_taxonomy_registries_cached(str(Path(workspace_root).resolve()))
