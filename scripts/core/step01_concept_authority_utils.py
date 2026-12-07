"""step01_concept_authority_utils.py - Step 01 taxonomic concept tracking, hybrid/open-nomenclature
gating, typified basionym extraction, determination year parsing, specialist constants, and segregate caps."""

from __future__ import annotations

import csv, datetime, io, json, math, os, re, sqlite3, tempfile
from pathlib import Path
from typing import Any, Dict, FrozenSet, List, Mapping, Optional, Sequence, Set, Tuple, Union

try:
    import pandas as pd
except ImportError:
    pd = None  # type: ignore[assignment]

# Post-1960 Packera revisionists and segregate authors qualifying for Tier_1_Gold.
CORE_PACKERA_GOLD_SURNAMES: FrozenSet[str] = frozenset({"barkley", "kowal", "trock", "bain", "mahoney", "soderholm", "mandel", "moore-pollard", "weakley", "poindexter", "gramling", "boufford", "nesom", "uttal"})

# Initial/given-name-qualified patterns for core specialists with common surnames.
CORE_PACKERA_GOLD_REGEXES: Tuple[re.Pattern, ...] = tuple(re.compile(p, re.IGNORECASE) for p in (
    r"\b(?:c\.?\s*c\.?|craig(?:\s+c\.?)?)\s+freeman\b|\bfreeman\s*,\s*(?:c\.?\s*c\.?|craig)\b", r"\b(?:j\.?\s*l\.?|judith\s+l\.?)\s+golden\b|\bgolden\s*,\s*(?:j\.?\s*l\.?|judith)\b",
    r"\b(?:e\.?\s*r\.?|erika\s+r\.?)\s+moore\b|\bmoore\s*,\s*(?:e\.?\s*r\.?|erika)\b", r"\b(?:l\.?\s*d\.?|dwayne)\s+estes\b|\bestes\s*,\s*(?:l\.?\s*d\.?|dwayne)\b",
    r"\b(?:w\.?\s*a\.?|william\s+a\.?)\s+weber\b|\bweber\s*,\s*(?:w\.?\s*a\.?|william)\b", r"\b(?:j\.?\s*g\.?|john\s+g\.?)\s+packer\b|\bpacker\s*,\s*(?:j\.?\s*g\.?|john)\b",
))

# Study-author determination pattern routed to non-circular Tier_1b_Author_Hypothesis.
AUTHOR_HYPOTHESIS_REGEXES: Tuple[re.Pattern, ...] = (
    re.compile(r"\b(?:j\.?\s*)?(?:brandon|b\.?)\s+fuller\b|\bfuller\s*,\s*(?:j\.?\s*)?(?:brandon|b\.?)(?:\b|(?=\s|$))", re.IGNORECASE),
)

# Regional flora authorities and historical Senecioneae authors routed to Tier_2_Silver.
REGIONAL_AND_HISTORICAL_SILVER_SURNAMES: FrozenSet[str] = frozenset({"cronquist", "greenman", "pippen", "semple", "schilling", "strother", "brouillet", "kral", "godfrey", "sorrie", "floden", "wieboldt", "mcmillan", "judziewicz", "okennon", "okane", "ruyle-douglas", "yeatts", "spellenberg", "beauchamp", "mabberley", "fernald", "rydberg", "boivin"})
_SILVER_PATTERN_STRS: Tuple[str, ...] = (
    r"\b(?:c\.?|charles)\s+jeffrey\b|\bjeffrey\s*,\s*(?:c\.?|charles)\b", r"\b(?:b\.?\s*l\.?|billie\s*(?:l(?:ee)?\.?)?)\s+turner\b|\bturner\s*,\s*(?:b\.?\s*l\.?|billie)\b",
    r"(?:^|[\s|,;(])[áa]\.?\s*l[öo]ve\b|\bd\.?\s*l[öo]ve\b|\b[áa]skell\s+l[öo]ve\b|\bdoris\s+l[öo]ve\b", r"\b(?:g\.?\s*w\.?|george\s+w\.?)\s+douglas\b|\bdouglas\s*,\s*(?:g\.?\s*w\.?|george)\b",
    r"\b(?:e\.?\s*l\.?|edward\s+lee)\s+greene\b|\bgreene\s*,\s*(?:e\.?\s*l\.?|edward)\b", r"\b(?:a\.?|asa)\s+gray\b|\bgray\s*,\s*(?:a\.?|asa)\b",
    r"\b(?:j\.?\s*k\.?|john\s+kunkel)\s+small\b|\bsmall\s*,\s*(?:j\.?\s*k\.?|john)\b", r"\b(?:alph\.?|alphonso)\s+wood\b|\bwood\s*,\s*(?:alph\.?|alphonso)\b",
    r"\b(?:s\.?\s*f\.?|sidney\s+fay)\s+blake\b|\bblake\s*,\s*(?:s\.?\s*f\.?|sidney)\b", r"\b(?:s\.?|sereno)\s+watson\b|\bwatson\s*,\s*(?:s\.?|sereno)\b",
    r"\b(?:s\.?\s*l\.?|stanley\s+l\.?)\s+welsh\b|\bwelsh\s*,\s*(?:s\.?\s*l\.?|stanley)\b", r"\b(?:n\.?\s*d\.?|duane)\s+atwood\b|\batwood\s*,\s*(?:n\.?\s*d\.?|duane)\b",
    r"\b(?:r\.?\s*d\.?|robert\s+d\.?)\s+dorn\b|\bdorn\s*,\s*(?:r\.?\s*d\.?|robert)\b", r"\b(?:n\.?\s*l\.?|nathaniel\s+l(?:ord)?\.?)\s+britton\b|\bbritton\s*,\s*(?:n\.?\s*l\.?|nathaniel)\b",
    r"\b(?:a\.?\s*a\.?|amos\s+a(?:rthur)?\.?)\s+heller\b|\bheller\s*,\s*(?:a\.?\s*a\.?|amos)\b", r"\b(?:j\.?\s*j\.?\s*n\.?|julian(?:\s+j\.?\s*n\.?)?)\s+campbell\b|\bcampbell\s*,\s*(?:j\.?\s*j\.?\s*n\.?|julian)\b",
    r"\bo['’]?kennon\b|\br\.?\s*j\.?\s*o['’]?kennon\b|\bo['’]?kane\b|\bs\.?\s*l\.?\s*o['’]?kane\b",
)
REGIONAL_AND_HISTORICAL_SILVER_REGEXES: Tuple[re.Pattern, ...] = tuple(re.compile(p, re.IGNORECASE) for p in _SILVER_PATTERN_STRS)

_DEFAULT_GENERA: FrozenSet[str] = frozenset({"Packera", "Senecio", "Cineraria"})
_NON_EPITHET: FrozenSet[str] = frozenset({"sp", "spp", "cf", "aff", "vel", "indet", "hybrid", "unknown", "na", "x", "var", "subsp", "ssp", "f", "forma", "nothosubsp", "nothovar", "sensu", "auct", "ex", "in", "sl"})
_TYPE_OF_RE = re.compile(r"\b(?:holo|iso|lecto|neo|epi|syn|isolecto|isoneo|isosyn|para|isopara|co)?type\s+of\s+([A-Z][a-z]+(?:\s+[a-z][a-z-]+).*)$", re.IGNORECASE)
_OPEN_QUAL_RE = re.compile(r"(?:\b(?:cf|aff|vel\s+aff)\b\.?|\?|\bs\.?\s*l\.(?!\s+[A-Z][a-z])|\bsensu\s+lato\b)", re.IGNORECASE)
_HYBRID_REMARK_RE = re.compile(r"\b(?:putative\s+hybrid|hybrid\s+with|hybrid\s+between|intermediate\s+(?:between|toward)|intergrade\s+with|likely\s+hybrid)\b", re.IGNORECASE)
_KNOWN_HOMOTYPIC_PAIRS: FrozenSet[Tuple[str, str]] = frozenset({("senecio tomentosus", "packera dubia"), ("packera tomentosa", "packera dubia"), ("cineraria dubia", "packera dubia"), ("senecio dubius", "packera dubia")})

def _load_curated_locus_classicus() -> Dict[str, str]:
    p = Path(__file__).resolve().parents[2] / "data" / "taxonomy" / "curated_locus_classicus.csv"
    if not p.is_file():
        return {}
    with p.open(encoding="utf-8", newline="") as fh:
        return {str(r.get("species_standardized") or "").strip(): str(r.get("locus_classicus_text") or "").strip() for r in csv.DictReader(fh) if str(r.get("species_standardized") or "").strip() and str(r.get("locus_classicus_text") or "").strip()}

CURATED_LOCUS_CLASSICUS_BY_TAXON: Dict[str, str] = _load_curated_locus_classicus()
_FALLBACK_POST1980_SEGREGATES: Dict[str, Tuple[int, Set[str], Set[str]]] = {"Packera serpenticola": (2014, {"NC"}, {"clay"}), "Packera insulae-regalis": (2011, {"MI"}, {"keweenaw"})}
_SEGREGATE_LOCUS_COORDS: Dict[str, List[Tuple[float, float]]] = {"Packera serpenticola": [(35.0836, -83.6158)], "Packera insulae-regalis": [(48.0000, -88.8500)]}
_US_STATE_TO_ABBR: Dict[str, str] = {
    "ALABAMA": "AL", "ALASKA": "AK", "ARIZONA": "AZ", "ARKANSAS": "AR", "CALIFORNIA": "CA", "COLORADO": "CO", "CONNECTICUT": "CT", "DELAWARE": "DE",
    "DISTRICT OF COLUMBIA": "DC", "FLORIDA": "FL", "GEORGIA": "GA", "HAWAII": "HI", "IDAHO": "ID", "ILLINOIS": "IL", "INDIANA": "IN", "IOWA": "IA",
    "KANSAS": "KS", "KENTUCKY": "KY", "LOUISIANA": "LA", "MAINE": "ME", "MARYLAND": "MD", "MASSACHUSETTS": "MA", "MICHIGAN": "MI", "MINNESOTA": "MN",
    "MISSISSIPPI": "MS", "MISSOURI": "MO", "MONTANA": "MT", "NEBRASKA": "NE", "NEVADA": "NV", "NEW HAMPSHIRE": "NH", "NEW JERSEY": "NJ", "NEW MEXICO": "NM",
    "NEW YORK": "NY", "NORTH CAROLINA": "NC", "NORTH DAKOTA": "ND", "OHIO": "OH", "OKLAHOMA": "OK", "OREGON": "OR", "PENNSYLVANIA": "PA", "RHODE ISLAND": "RI",
    "SOUTH CAROLINA": "SC", "SOUTH DAKOTA": "SD", "TENNESSEE": "TN", "TEXAS": "TX", "UTAH": "UT", "VERMONT": "VT", "VIRGINIA": "VA", "WASHINGTON": "WA",
    "WEST VIRGINIA": "WV", "WISCONSIN": "WI", "WYOMING": "WY", "ALBERTA": "AB", "BRITISH COLUMBIA": "BC", "MANITOBA": "MB", "NEW BRUNSWICK": "NB",
    "NEWFOUNDLAND AND LABRADOR": "NL", "NEWFOUNDLAND": "NL", "NORTHWEST TERRITORIES": "NT", "NOVA SCOTIA": "NS", "NUNAVUT": "NU", "ONTARIO": "ON",
    "PRINCE EDWARD ISLAND": "PE", "QUEBEC": "QC", "SASKATCHEWAN": "SK", "YUKON": "YT",
}

def _clean_str(val: Any) -> str:
    """Normalize Darwin Core scalars to single-spaced text; map null markers to ''."""
    if val is None or (isinstance(val, float) and math.isnan(val)): return ""
    if pd is not None:
        try:
            if pd.isna(val): return ""
        except (TypeError, ValueError): pass
    s = re.sub(r"\s+", " ", str(val).strip())
    return "" if s.lower() in {"none", "nan", "null", "na", "n/a"} else s

def _has_author_hypothesis_match(text: Any) -> bool:
    """Return True if `text` matches study author J. Brandon Fuller (`Tier_1b_Author_Hypothesis`)."""
    s = _clean_str(text)
    if not s or re.search(r"\b(?:fide|sensu|sec\.|according\s+to|per|after|following)\s+[A-Z]", s, re.IGNORECASE): return False
    return any(rx.search(s) for rx in AUTHOR_HYPOTHESIS_REGEXES)

def is_interspecific_hybrid_formula(raw_text: Any, allowed_genera: Optional[Set[str]] = None) -> Tuple[bool, str, Optional[str]]:
    """Detect two-epithet hybrid formulas while never flagging single-epithet nothospecies."""
    if not (txt := _clean_str(raw_text)): return False, "", None
    allowed = {g.capitalize() for g in (allowed_genera or _DEFAULT_GENERA)}
    for m_sep in re.finditer(r"(?:\s*×\s*|\s+[xX]\s+)", txt):
        left, right = txt[: m_sep.start()].strip(), txt[m_sep.end() :].strip()
        m_left = re.match(r"^([A-Za-z]+)\s+([a-z][a-z-]+)\b", left) if (left and right) else None
        if not m_left: continue
        g1, ep1 = m_left.group(1).capitalize(), m_left.group(2).lower().strip("-")
        if g1 not in allowed or len(ep1) < 2 or ep1 in _NON_EPITHET: continue
        g2, ep2 = None, None
        m_full, m_abbr, m_bare = re.match(r"^([A-Za-z]+)\s+([a-z][a-z-]+)\b", right), re.match(r"^([A-Za-z])\.\s*([a-z][a-z-]+)\b", right), re.match(r"^([a-z][a-z-]+)(?:\s|$|\()", right)
        if m_full and m_full.group(1).capitalize() in allowed: g2, ep2 = m_full.group(1).capitalize(), m_full.group(2).lower().strip("-")
        elif m_abbr:
            hits = [g for g in allowed if g.upper().startswith(m_abbr.group(1).upper())]
            g2, ep2 = (hits[0] if len(hits) == 1 else None), m_abbr.group(2).lower().strip("-")
        elif m_bare: g2, ep2 = g1, m_bare.group(1).lower().strip("-")
        if g2 and ep2 and len(ep2) >= 2 and ep2 not in _NON_EPITHET: return True, f"{g1} {ep1} × {g2} {ep2}", f"{g1} {ep1}"
    return False, "", None

def has_open_nomenclature_qualifier(raw_name: Any = None, identification_qualifier: Any = None, verbatim_identification: Any = None, identification_remarks: Any = None) -> bool:
    """Return True when fields carry cf./aff./vel aff./?/s.l. or explicit hybrid remarks."""
    iq = _clean_str(identification_qualifier)
    if iq and (_OPEN_QUAL_RE.search(iq) or _HYBRID_REMARK_RE.search(iq) or iq.lower().strip(".") in {"cf", "aff", "vel aff", "s.l", "sensu lato", "?", "hybrid"}): return True
    if any((v := _clean_str(f)) and (_OPEN_QUAL_RE.search(v) or _HYBRID_REMARK_RE.search(v)) for f in (raw_name, verbatim_identification)): return True
    rem = _clean_str(identification_remarks)
    return bool(rem and (_HYBRID_REMARK_RE.search(rem) or re.search(r"(?:\bs\.l\.|\bsensu\s+lato\b)", rem)))

def _extract_taxon_concept_str(raw_txt: str, allowed: Optional[Set[str]] = None) -> Tuple[Optional[str], str]:
    """Extract canonical 'Genus epithet' and non-autonym var./subsp. rank (ignoring f./forma)."""
    cleaned = re.sub(r"\s+", " ", _OPEN_QUAL_RE.sub(" ", raw_txt)).strip()
    if not (m_bin := re.search(r"\b([A-Z][a-z]+)(?:\s*×\s*|\s+[xX×]\s+|\s+)([a-z][a-z-]+)\b", cleaned)): return None, ""
    g, ep = m_bin.group(1).capitalize(), m_bin.group(2).lower().strip("-")
    if len(ep) < 2 or ep in _NON_EPITHET or (allowed is not None and g not in allowed): return None, ""
    infra = ""
    if (m_inf := re.search(r"\b(subsp|ssp|var)\.?\s+([a-z][a-z-]+)\b", cleaned[m_bin.end() :], flags=re.IGNORECASE)):
        rk, iep = ("subsp." if m_inf.group(1).lower() in {"subsp", "ssp"} else "var."), m_inf.group(2).lower().strip("-")
        if len(iep) >= 2 and iep not in _NON_EPITHET and iep != ep: infra = f"{rk} {iep}"
    return f"{g} {ep}", infra

def extract_typified_basionym(rec: Mapping[str, Any], is_type_specimen: bool, allowed_genera: Optional[Set[str]] = None) -> str:
    """Resolve verbatim basionym/trinomial on verified types via typifiedName -> typeStatus -> verbatim fields."""
    if not is_type_specimen or not isinstance(rec, Mapping): return ""
    allowed = {g.capitalize() for g in (allowed_genera or _DEFAULT_GENERA)}
    cands: List[str] = [s for s in (_clean_str(rec.get("typifiedName")),) if s]
    for tfld in ("typeStatus", "type_status"):
        if (m_of := _TYPE_OF_RE.search(_clean_str(rec.get(tfld)))): cands.append(m_of.group(1))
    for entry in (rec.get("identifications") if isinstance(rec.get("identifications"), list) else ()):
        if isinstance(entry, Mapping) and (m_of := _TYPE_OF_RE.search(_clean_str(entry.get("typeStatus")))): cands.append(m_of.group(1))
    cands.extend(v for k in ("verbatimScientificName", "verbatimIdentification", "species_raw", "scientificName") if (v := _clean_str(rec.get(k))))
    for cand in cands:
        binom, infra = _extract_taxon_concept_str(cand, allowed=allowed)
        if binom: return f"{binom} {infra}".strip()
    return ""

def _parse_year_token(raw_val: Any, max_year: Optional[int] = None) -> Optional[int]:
    """Return the first standalone 4-digit year within [1753, max_year], else None."""
    hi = datetime.date.today().year if max_year is None else int(max_year)
    for m_y in re.finditer(r"(?<!\d)(1[7-9]\d{2}|20\d{2}|2100)(?!\d)", _clean_str(raw_val)):
        if 1753 <= (yr := int(m_y.group(1))) <= hi: return yr
    return None

def extract_identification_year(date_identified_raw: Any = None, identified_by_raw: Any = None, identifications: Any = None, max_year: int = 2100) -> Optional[int]:
    """Parse 4-digit determination year (1753..current_year) from dateIdentified, identifications, or identifiedBy."""
    hi = min(int(max_year), datetime.date.today().year)
    if (yr := _parse_year_token(date_identified_raw, hi)) is not None: return yr
    if isinstance(identifications, list):
        ordered = sorted([e for e in identifications if isinstance(e, Mapping)], key=lambda e: (1 if e.get("isCurrent") is True else 0, _clean_str(e.get("dateIdentified"))), reverse=True)
        for entry in ordered:
            if (yr := _parse_year_token(entry.get("dateIdentified"), hi) or _parse_year_token(entry.get("identifiedBy"), hi)) is not None: return yr
    return _parse_year_token(identified_by_raw, hi)

def _is_homotypic_pair(v_bin: str, r_bin: str, backbone_profiles: Optional[Mapping[str, Mapping[str, Any]]]) -> bool:
    """Return True when verbatim_bin and resolved_bin share a nomenclatural basionym."""
    v_low, r_low = v_bin.lower().strip(), r_bin.lower().strip()
    if v_low == r_low or (v_low, r_low) in _KNOWN_HOMOTYPIC_PAIRS: return True
    stem = lambda b: re.sub(r"(?:us|a|um|is|e|ii|i)$", "", re.sub(r"[^a-z-]", "", (b.lower().split() or [""])[-1]))
    if len(v_low.split()) >= 2 and len(r_low.split()) >= 2 and stem(v_low) and stem(v_low) == stem(r_low): return True
    if backbone_profiles and r_bin in backbone_profiles:
        prof = backbone_profiles[r_bin]
        if _clean_str(prof.get("basionym_name")).lower() == v_low: return True
        if (raw_homo := _clean_str(prof.get("homotypic_synonyms_json"))):
            try: return any(_clean_str(x).lower().startswith(v_low) for x in json.loads(raw_homo))
            except Exception: pass
    return False

def parse_voucher_taxonomic_concept(rec: Mapping[str, Any], resolved_species: Optional[str], is_type_specimen: bool, synonym_genera: Set[str], backbone_profiles: Optional[Mapping[str, Mapping[str, Any]]] = None) -> Dict[str, Any]:
    """Resolve pre-lumping verbatim concept, typified basionym, synonymy status, and open/hybrid flags."""
    allowed = {g.capitalize() for g in (synonym_genera or _DEFAULT_GENERA)}
    id_year = extract_identification_year(rec.get("dateIdentified"), rec.get("identifiedBy"), rec.get("identifications"))
    typ_bas = extract_typified_basionym(rec, is_type_specimen=is_type_specimen, allowed_genera=allowed)
    raw_fields = [v for k in ("verbatimScientificName", "verbatimIdentification", "species_raw", "scientificName") if (v := _clean_str(rec.get(k)))]
    raw_primary = raw_fields[0] if raw_fields else ""
    for cand in raw_fields + [_clean_str(rec.get("identificationQualifier"))]:
        is_hyb, norm_f, p1 = is_interspecific_hybrid_formula(cand, allowed_genera=allowed)
        if is_hyb:
            return {"species_standardized_hint": resolved_species or (p1 if (p1 and p1.startswith("Packera ")) else None), "infraspecific_taxon": "", "typified_basionym": typ_bas, "verbatim_taxon_concept": norm_f, "concept_synonymy_status": "Hybrid_Formula", "identification_year": id_year, "is_open_or_hybrid_concept": True}
    if has_open_nomenclature_qualifier(raw_primary, rec.get("identificationQualifier"), rec.get("verbatimIdentification"), rec.get("identificationRemarks")):
        hint_bin, verb_bin = None, ""
        for cand in raw_fields:
            b, inf = _extract_taxon_concept_str(cand, allowed=allowed)
            if b: verb_bin, hint_bin = f"{b} {inf}".strip(), (b if b.startswith("Packera ") else None); break
        return {"species_standardized_hint": resolved_species or hint_bin, "infraspecific_taxon": "", "typified_basionym": typ_bas, "verbatim_taxon_concept": verb_bin or raw_primary, "concept_synonymy_status": "Open_Nomenclature", "identification_year": id_year, "is_open_or_hybrid_concept": True}
    src = typ_bas if (is_type_specimen and typ_bas) else raw_primary
    v_bin, infra = _extract_taxon_concept_str(src, allowed=allowed)
    if not v_bin and resolved_species: v_bin, infra = _extract_taxon_concept_str(resolved_species, allowed=allowed)
    eff_res = resolved_species or (v_bin if (v_bin and v_bin.startswith("Packera ")) else None)
    status = ("Infraspecific_Taxon" if infra else ("Accepted_Sensu_Stricto" if not (v_bin and eff_res) or v_bin.lower() == eff_res.lower() else ("Homotypic_Synonym" if _is_homotypic_pair(v_bin, eff_res, backbone_profiles) else "Heterotypic_Synonym")))
    return {"species_standardized_hint": eff_res, "infraspecific_taxon": infra, "typified_basionym": typ_bas, "verbatim_taxon_concept": f"{v_bin} {infra}".strip() if v_bin else (resolved_species or ""), "concept_synonymy_status": status, "identification_year": id_year, "is_open_or_hybrid_concept": False}

def _norm_county(val: Any) -> str:
    return re.sub(r"\s+(?:county|parish|borough|co\.?)$", "", _clean_str(val).lower()).strip()

def _norm_state(val: Any) -> str:
    s = _clean_str(val).upper()
    return s if len(s) == 2 else _US_STATE_TO_ABBR.get(s, s)

def _load_post1980_segregate_specs(db_path: Optional[Union[str, Path]] = None, workspace_dir: Optional[Path] = None) -> Dict[str, Tuple[int, Set[str], Set[str], List[Tuple[float, float]]]]:
    """Load genuinely post-1980 newly described segregate specs (excluding pre-1980 Senecio/Cineraria transfers)."""
    segs = {sp: (yr, set(sts), set(cnts), list(_SEGREGATE_LOCUS_COORDS.get(sp, ()))) for sp, (yr, sts, cnts) in _FALLBACK_POST1980_SEGREGATES.items()}
    cand_db = Path(db_path) if (db_path and str(db_path) != ":memory:") else (Path(workspace_dir) / "data" / "plantmatics.sqlite" if workspace_dir else None)
    if cand_db is None or not cand_db.is_file(): return segs
    try:
        with sqlite3.connect(str(cand_db)) as conn:
            conn.row_factory = sqlite3.Row
            tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
            if "taxon_backbone_profiles" in tbls:
                for r in conn.execute("SELECT * FROM taxon_backbone_profiles WHERE publication_year >= 1980;").fetchall():
                    rm = dict(r)
                    sp, pyr = _clean_str(rm.get("species_standardized")), rm.get("publication_year")
                    if not sp or not pyr: continue
                    bas = _clean_str(rm.get("basionym_name"))
                    if not bas and _clean_str(rm.get("accepted_authorship")).startswith("(") and (hj := _clean_str(rm.get("homotypic_synonyms_json"))):
                        try: bas = next((_clean_str(x) for x in json.loads(hj) if _clean_str(x) and not _clean_str(x).lower().startswith("packera ")), "")
                        except Exception: bas = ""
                    bas_yr = _parse_year_token(bas) or (_parse_year_token(rm.get("publication_citation")) if (not bas or bas.lower().startswith("packera ")) else None)
                    if bas and not bas.lower().startswith("packera ") and (bas_yr is None or bas_yr < 1980): continue
                    if bas_yr is not None and bas_yr < 1980: continue
                    eff_yr = int(bas_yr) if (bas_yr is not None and bas_yr >= 1980) else int(pyr)
                    ent = segs.setdefault(sp, (eff_yr, set(), set(), list(_SEGREGATE_LOCUS_COORDS.get(sp, ()))))
                    segs[sp] = (min(ent[0], eff_yr), ent[1], ent[2], ent[3])
            if "usda_county_ranges" in tbls:
                for r in conn.execute("SELECT canonical_packera, state_norm, county_norm FROM usda_county_ranges;").fetchall():
                    if str(r[0]) in segs:
                        segs[str(r[0])][1].add(_norm_state(r[1]))
                        if _norm_county(r[2]): segs[str(r[0])][2].add(_norm_county(r[2]))
            if "natureserve_subnational_ranges" in tbls:
                for r in conn.execute("SELECT species_standardized, subnation_code FROM natureserve_subnational_ranges WHERE is_native = 1;").fetchall():
                    if str(r[0]) in segs and r[1]: segs[str(r[0])][1].add(_norm_state(r[1]))
            if "vouchers" in tbls:
                v_cols = {r[1] for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()}
                q_filt = " AND COALESCE(is_centroid_or_inst_coord, 0) = 0" if "is_centroid_or_inst_coord" in v_cols else ""
                for r in conn.execute(f"SELECT species_standardized, decimalLatitude, decimalLongitude FROM vouchers WHERE decimalLatitude IS NOT NULL AND decimalLongitude IS NOT NULL{q_filt};").fetchall():
                    if str(r[0]) in segs and r[1] is not None and r[2] is not None: segs[str(r[0])][3].append((float(r[1]), float(r[2])))
    except Exception:
        pass
    return segs

_load_segregate_profiles = _load_post1980_segregate_specs

def apply_concept_and_segregate_recency_caps(df: "pd.DataFrame", db_path: Optional[Union[str, Path]] = None, workspace_dir: Optional[Path] = None, county_buffer_km: float = 50.0) -> "pd.DataFrame":
    """Cap non-type determiner tiers for open/hybrid concepts, heterotypic synonyms, and pre-segregate sheets."""
    if pd is None or df is None or df.empty or "determiner_tier" not in df.columns: return df
    out = df.copy()
    segs = _load_post1980_segregate_specs(db_path, workspace_dir)
    if {"decimalLatitude", "decimalLongitude"}.issubset(out.columns):
        for i_s in out.index:
            sp_s = _clean_str(out.at[i_s, "species_standardized"] if "species_standardized" in out.columns else out.at[i_s, "scientificName"] if "scientificName" in out.columns else "")
            q_s = _clean_str(out.at[i_s, "is_centroid_or_inst_coord"]).lower() in {"1", "true", "yes"} if "is_centroid_or_inst_coord" in out.columns else False
            if sp_s in segs and not q_s and not pd.isna(out.at[i_s, "decimalLatitude"]) and not pd.isna(out.at[i_s, "decimalLongitude"]):
                segs[sp_s][3].append((float(out.at[i_s, "decimalLatitude"]), float(out.at[i_s, "decimalLongitude"])))
    for idx in out.index:
        ts_val = _clean_str(out.at[idx, "type_status"] if "type_status" in out.columns else "")
        if ts_val and ts_val.upper() not in {"NONE", "NOT A TYPE", "NON-TYPE", "NOTATYPE", "NONTYPE"}: continue
        v_oh = out.at[idx, "is_open_or_hybrid_concept"] if "is_open_or_hybrid_concept" in out.columns else False
        c_stat = _clean_str(out.at[idx, "concept_synonymy_status"] if "concept_synonymy_status" in out.columns else "")
        if bool(v_oh is True or str(v_oh).strip().lower() in {"1", "true", "yes"}) or c_stat in {"Open_Nomenclature", "Hybrid_Formula"}:
            out.at[idx, "determiner_tier"] = "Tier_3_Bronze"; continue
        if _clean_str(out.at[idx, "determiner_tier"]) != "Tier_1_Gold" or not (sp_row := _clean_str(out.at[idx, "species_standardized"] if "species_standardized" in out.columns else out.at[idx, "scientificName"])): continue
        if c_stat == "Heterotypic_Synonym":
            out.at[idx, "determiner_tier"] = "Tier_2_Silver"; continue
        id_yr = (_parse_year_token(out.at[idx, "identification_year"]) if "identification_year" in out.columns else None) or extract_identification_year(
            out.at[idx, "_raw_date_identified"] if "_raw_date_identified" in out.columns else (out.at[idx, "dateIdentified"] if "dateIdentified" in out.columns else None),
            out.at[idx, "_raw_identified_by"] if "_raw_identified_by" in out.columns else (out.at[idx, "identifiedBy"] if "identifiedBy" in out.columns else None),
        )
        coll_yr = next((yr_c for c in ("year", "eventDate") if c in out.columns and (yr_c := _parse_year_token(out.at[idx, c])) is not None), None)
        raw_sp_txt = _clean_str(out.at[idx, "species_raw"] if "species_raw" in out.columns else (out.at[idx, "verbatim_taxon_concept"] if "verbatim_taxon_concept" in out.columns else ""))
        raw_bin, _ = _extract_taxon_concept_str(raw_sp_txt)
        is_pre_gen = bool(raw_bin and raw_bin.split(" ", 1)[0] in {"Senecio", "Cineraria"})
        st_row = _norm_state(out.at[idx, "stateProvince"] if "stateProvince" in out.columns else "")
        cnt_row = _norm_county(out.at[idx, "county"] if "county" in out.columns else "")
        lat_r = out.at[idx, "decimalLatitude"] if "decimalLatitude" in out.columns else None
        lon_r = out.at[idx, "decimalLongitude"] if "decimalLongitude" in out.columns else None
        for seg_sp, (pub_yr, seg_sts, seg_cnts, seg_pts) in segs.items():
            if sp_row == seg_sp: continue
            raw_post = bool((raw_bin and raw_bin == seg_sp) or (raw_bin in segs and segs[raw_bin][0] >= pub_yr) or (sp_row in segs and segs[sp_row][0] >= pub_yr) or ((_parse_year_token(raw_sp_txt) or 0) >= pub_yr))
            is_pre_seg = (id_yr < pub_yr) if id_yr is not None else (((coll_yr is not None and coll_yr < pub_yr) or (coll_yr is None and is_pre_gen)) and not raw_post)
            if not is_pre_seg: continue
            in_cnt = bool(cnt_row and cnt_row in seg_cnts and (not seg_sts or st_row in seg_sts))
            in_sub = bool(not seg_cnts and st_row and st_row in seg_sts)
            in_buf = bool(seg_pts and lat_r is not None and lon_r is not None and not pd.isna(lat_r) and not pd.isna(lon_r) and any(
                12742.0 * math.asin(min(1.0, math.sqrt(math.sin((math.radians(sl) - math.radians(float(lat_r))) / 2) ** 2 + math.cos(math.radians(float(lat_r))) * math.cos(math.radians(sl)) * math.sin((math.radians(sn) - math.radians(float(lon_r))) / 2) ** 2))) <= county_buffer_km
                for sl, sn in seg_pts
            ))
            if in_cnt or in_sub or in_buf:
                out.at[idx, "determiner_tier"] = "Tier_2_Silver"; break
    return out

apply_post1980_segregate_recency_caps = apply_concept_and_segregate_recency_caps

def backfill_sqlite_voucher_concepts(db_or_conn: Union[str, Path, sqlite3.Connection], csv_paths: Sequence[Union[str, Path]] = ()) -> Dict[str, int]:
    """Idempotently backfill locus_classicus_text, voucher concept columns, and optional CSV snapshots."""
    own_conn = not isinstance(db_or_conn, sqlite3.Connection)
    conn = sqlite3.connect(str(db_or_conn)) if own_conn else db_or_conn
    conn.row_factory = sqlite3.Row
    try:
        tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        bb_map: Dict[str, Dict[str, Any]] = {}
        n_lc = n_up = n_csv = 0
        if "taxon_backbone_profiles" in tbls:
            for sp, lc_txt in CURATED_LOCUS_CLASSICUS_BY_TAXON.items():
                n_lc += max(0, conn.execute("UPDATE taxon_backbone_profiles SET locus_classicus_text = ? WHERE species_standardized = ? AND (locus_classicus_text IS NULL OR TRIM(locus_classicus_text) = '' OR TRIM(locus_classicus_text) = 'Flat Rock, Kershaw County, South Carolina');", (lc_txt, sp)).rowcount)
            bb_map = {str(r["species_standardized"]): dict(r) for r in conn.execute("SELECT * FROM taxon_backbone_profiles;").fetchall() if r["species_standardized"]}
        updated_by_cat: Dict[str, Dict[str, Any]] = {}
        if "vouchers" in tbls and {"catalogNumber", "concept_synonymy_status", "typified_basionym"}.issubset({r[1] for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()}):
            for r in conn.execute("SELECT * FROM vouchers;").fetchall():
                rm = dict(r)
                cat, ts, cur_cs, cur_tb = _clean_str(rm.get("catalogNumber")), _clean_str(rm.get("type_status")), _clean_str(rm.get("concept_synonymy_status")), _clean_str(rm.get("typified_basionym"))
                is_t = bool(ts and ts.upper() not in {"NONE", "NOT A TYPE", "NON-TYPE"})
                if not cat or (cur_cs and (not is_t or cur_tb)): continue
                ci = parse_voucher_taxonomic_concept(rm, _clean_str(rm.get("species_standardized")) or None, is_t, set(_DEFAULT_GENERA), bb_map)
                dt_cur = _clean_str(rm.get("determiner_tier"))
                dt_new = "Tier_3_Bronze" if (not is_t and ci["is_open_or_hybrid_concept"]) else ("Tier_2_Silver" if (not is_t and dt_cur == "Tier_1_Gold" and ci["concept_synonymy_status"] == "Heterotypic_Synonym") else dt_cur)
                vals = (ci["typified_basionym"] or cur_tb, ci["verbatim_taxon_concept"], ci["concept_synonymy_status"], ci["identification_year"] if ci["identification_year"] is not None else rm.get("identification_year"), 1 if ci["is_open_or_hybrid_concept"] else 0, ci["infraspecific_taxon"] or _clean_str(rm.get("infraspecific_taxon")), dt_new or None, cat)
                conn.execute("UPDATE vouchers SET typified_basionym=?, verbatim_taxon_concept=?, concept_synonymy_status=?, identification_year=?, is_open_or_hybrid_concept=?, infraspecific_taxon=?, determiner_tier=COALESCE(?, determiner_tier) WHERE catalogNumber=?;", vals)
                updated_by_cat[cat] = {"typified_basionym": vals[0], "verbatim_taxon_concept": vals[1], "concept_synonymy_status": vals[2], "identification_year": "" if vals[3] is None else str(vals[3]), "is_open_or_hybrid_concept": "True" if vals[4] else "False", "infraspecific_taxon": vals[5], "determiner_tier": dt_new or dt_cur}
                n_up += 1
        conn.commit()
        for cp in (Path(p) for p in csv_paths if Path(p).is_file()):
            rows = list(csv.DictReader(io.StringIO(cp.read_text(encoding="utf-8"), newline="")))
            if not rows or "catalogNumber" not in rows[0]: continue
            hdr, touched = list(rows[0].keys()), False
            for row in rows:
                for k, v in (updated_by_cat.get(_clean_str(row.get("catalogNumber"))) or {}).items():
                    if k in row and str(row.get(k) or "") != str(v): row[k], touched = v, True
            if touched:
                fd, tn = tempfile.mkstemp(dir=str(cp.parent), prefix=f".{cp.stem}_", suffix=".tmp")
                with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=hdr, lineterminator="\n"); w.writeheader(); w.writerows(rows); fh.flush(); os.fsync(fh.fileno())
                Path(tn).replace(cp); n_csv += 1
        return {"vouchers_updated": n_up, "locus_classicus_updated": n_lc, "csvs_updated": n_csv}
    finally:
        if own_conn: conn.close()
