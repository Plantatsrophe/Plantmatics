"""Taxonomic and geographic scope parsing, study metadata normalization, and BYO scope checks."""

from __future__ import annotations

import os
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from plantmatics.core.runtime.io_utils import safe_finite_float
from plantmatics.core.security.credential_vault import CredentialVault
from plantmatics.harvest.connectors.portal_registry import resolve_smart_portals_for_scope
from plantmatics.harvest.intake.universal_taxon_standardizer import strip_botanical_authors
from plantmatics.harvest.spatial.geographic_scope_catalog import (
    normalize_state_province_name,
    resolve_country_iso2,
    resolve_geographic_scope_def,
)
from plantmatics.harvest.spatial.step01_global_geo_scope import (
    is_nomenclatural_type_record,
    record_in_global_scope,
)

_INFRA_RE = re.compile(r"\b(subsp\.|ssp\.|var\.|f\.|forma)\s+([a-z][a-z-]+)\b", re.IGNORECASE)
_ABBREV_GENUS_RE = re.compile(r"^([A-Za-z])\.\s*(?:([xX×])\s*)?([a-z][a-z-]+)(.*)$")
_BARE_EPITHET_RE = re.compile(r"^(?:([xX×])\s*)?([a-z][a-z-]+)(?:\s+(?:subsp\.|ssp\.|var\.|f\.|forma)\s+[a-z][a-z-]+)?$", re.IGNORECASE)
_FULL_BINOM_RE = re.compile(r"^([A-Za-z][a-z-]{1,})\s+(?:([xX×])\s+)?([a-z][a-z-]+)(.*)$")


def _split_csv_tokens(raw: Union[str, Sequence[str], None]) -> List[str]:
    if raw is None:
        return []
    items = [raw] if isinstance(raw, str) else list(raw)
    out: List[str] = []
    for it in items:
        for part in re.split(r"[,;\n]+", str(it or "")):
            tok = re.sub(r"\s+", " ", part.strip())
            if tok:
                out.append(tok)
    return out


def parse_higher_taxon_input(
    raw_higher: str,
    *,
    rank_mode: str = "genus",
    explicit_family: Optional[str] = None,
) -> Dict[str, Any]:
    """Parse Genus (including comma-separated sister genera) or Family input cleanly."""
    mode = "family" if str(rank_mode or "genus").strip().lower() == "family" else "genus"
    toks = [t.strip(" .") for t in _split_csv_tokens(raw_higher) if re.match(r"^[A-Za-z][A-Za-z-]{1,}$", t.strip(" ."))]
    cap_toks = list(dict.fromkeys(t[0].upper() + t[1:].lower() for t in toks))
    fam_clean = str(explicit_family or "").strip()
    if fam_clean:
        fam_clean = fam_clean[0].upper() + fam_clean[1:].lower()

    if mode == "family":
        fam_val = fam_clean or (cap_toks[0] if cap_toks else "Asteraceae")
        return {
            "taxon_rank_mode": "family",
            "target_genus": fam_val,
            "target_genera": [],
            "target_family": fam_val,
        }
    genera = cap_toks or ["Packera"]
    return {
        "taxon_rank_mode": "genus",
        "target_genus": genera[0],
        "target_genera": genera,
        "target_family": fam_clean or None,
    }


def _extract_infra_suffix(rest: str) -> str:
    m = _INFRA_RE.search(rest or "")
    if not m:
        return ""
    rk = m.group(1).lower()
    if rk in {"ssp.", "subsp."}:
        rk = "subsp."
    elif rk in {"forma", "f."}:
        rk = "f."
    else:
        rk = "var."
    return f" {rk} {m.group(2).lower()}"


def parse_species_list_input(
    raw_species: Union[str, Sequence[str], None],
    *,
    primary_genus: str = "",
    allowed_genera: Sequence[str] = (),
) -> List[str]:
    """Parse comma-separated species accepting full binomials, P. dubia, bare epithets, and trinomials."""
    prim = primary_genus.strip()
    prim_cap = prim[0].upper() + prim[1:].lower() if prim else ""
    all_gen = list(dict.fromkeys([g[0].upper() + g[1:].lower() for g in (prim_cap, *allowed_genera) if g and g.strip()]))
    # Do not auto-prefix a family name ending in -aceae onto bare epithets
    can_prefix = bool(prim_cap and not prim_cap.lower().endswith("aceae"))

    out: List[str] = []
    seen_low: set[str] = set()
    for raw_tok in _split_csv_tokens(raw_species):
        cleaned = strip_botanical_authors(raw_tok)
        if not cleaned:
            continue
        parsed = ""
        m_abbr = _ABBREV_GENUS_RE.match(cleaned)
        if m_abbr and all_gen:
            init = m_abbr.group(1).upper()
            matched_g = next((g for g in all_gen if g.startswith(init)), prim_cap if can_prefix else "")
            if matched_g:
                notho = " × " if m_abbr.group(2) else " "
                infra = _extract_infra_suffix(m_abbr.group(4))
                parsed = f"{matched_g}{notho}{m_abbr.group(3).lower()}{infra}"
        if not parsed:
            m_full = _FULL_BINOM_RE.match(cleaned)
            if m_full and not cleaned.lower().startswith(("× ", "x ")):
                g_tok = m_full.group(1)
                g_cap = g_tok[0].upper() + g_tok[1:].lower()
                notho = " × " if m_full.group(2) else " "
                infra = _extract_infra_suffix(m_full.group(4))
                parsed = f"{g_cap}{notho}{m_full.group(3).lower()}{infra}"
        if not parsed and can_prefix:
            m_bare = _BARE_EPITHET_RE.match(cleaned)
            if m_bare:
                notho = " × " if m_bare.group(1) else " "
                infra = _extract_infra_suffix(cleaned)
                parsed = f"{prim_cap}{notho}{m_bare.group(2).lower()}{infra}"
        if parsed and parsed.lower() not in seen_low:
            seen_low.add(parsed.lower())
            out.append(parsed)
    return out


def normalize_country_tokens(raw_countries: Union[str, Sequence[str], None]) -> List[str]:
    """Normalize ISO-2 codes, ISO-3 codes, or common country names to uppercase ISO-2 list."""
    out: List[str] = []
    for tok in _split_csv_tokens(raw_countries):
        iso = resolve_country_iso2(tok)
        if iso and iso not in out:
            out.append(iso)
    return out


def normalize_state_tokens(raw_states: Union[str, Sequence[str], None]) -> List[str]:
    """Normalize state/province postal codes or names to Title Case display list."""
    out: List[str] = []
    seen: set[str] = set()
    for tok in _split_csv_tokens(raw_states):
        norm = normalize_state_province_name(tok)
        if norm and norm not in seen:
            seen.add(norm)
            out.append(norm.title())
    return out


def normalize_tdwg_tokens(raw_tdwg: Union[str, Sequence[str], None]) -> List[str]:
    out: List[str] = []
    for tok in _split_csv_tokens(raw_tdwg):
        up = tok.upper()
        if up and up not in out:
            out.append(up)
    return out


def normalize_bbox(raw_bbox: Any) -> Optional[List[float]]:
    if raw_bbox is None or raw_bbox == "":
        return None
    vals = _split_csv_tokens(raw_bbox) if isinstance(raw_bbox, str) else list(raw_bbox)
    if len(vals) != 4:
        return None
    nums = [safe_finite_float(v) for v in vals]
    if any(n is None for n in nums):
        return None
    min_lon, min_lat, max_lon, max_lat = [float(n) for n in nums if n is not None]
    if not (-180.0 <= min_lon <= 180.0 and -180.0 <= max_lon <= 180.0 and -90.0 <= min_lat <= 90.0 and -90.0 <= max_lat <= 90.0):
        return None
    if min_lon > max_lon:
        min_lon, max_lon = max_lon, min_lon
    if min_lat > max_lat:
        min_lat, max_lat = max_lat, min_lat
    return [round(min_lon, 4), round(min_lat, 4), round(max_lon, 4), round(max_lat, 4)]


def normalize_study_scope_fields(payload: Mapping[str, Any]) -> Dict[str, Any]:
    """Normalize taxonomic and geographic scope fields for study creation and updates."""
    raw_higher = str(payload.get("target_genus") or payload.get("target_family") or "Packera")
    if isinstance(payload.get("target_genera"), Sequence) and not isinstance(payload.get("target_genera"), str) and payload.get("target_genera"):
        raw_higher = ", ".join(str(g) for g in payload["target_genera"] if str(g).strip())
    higher = parse_higher_taxon_input(
        raw_higher,
        rank_mode=str(payload.get("taxon_rank_mode") or ("family" if payload.get("target_family") and not payload.get("target_genus") else "genus")),
        explicit_family=payload.get("target_family"),
    )
    species_list = parse_species_list_input(
        payload.get("target_species"),
        primary_genus=higher["target_genus"],
        allowed_genera=higher["target_genera"],
    )
    scope_def = resolve_geographic_scope_def(str(payload.get("geographic_scope") or "global"))
    countries = normalize_country_tokens(payload.get("countries"))
    states_provinces = normalize_state_tokens(payload.get("states_provinces"))
    tdwg_regions = normalize_tdwg_tokens(payload.get("tdwg_regions"))
    bbox = normalize_bbox(payload.get("bbox"))
    auto_neighbors = bool(payload.get("auto_recruit_neighbors", False)) and len(species_list) == 1
    focal_taxon = species_list[0] if len(species_list) == 1 else (higher["target_genus"] if higher["taxon_rank_mode"] == "genus" else str(higher["target_family"] or higher["target_genus"]))
    return {
        **higher,
        "target_species": species_list,
        "focal_taxon": focal_taxon,
        "auto_recruit_neighbors": auto_neighbors,
        "geographic_scope": scope_def.scope_id,
        "geographic_scope_label": scope_def.label,
        "countries": countries,
        "states_provinces": states_provinces,
        "tdwg_regions": tdwg_regions,
        "bbox": bbox,
    }


def build_study_harvester_plan(
    study_meta: Mapping[str, Any],
    *,
    vault: Optional[CredentialVault] = None,
) -> Dict[str, Any]:
    """Construct a study-synchronized `harvester_plan.json` from normalized `study.json` scope."""
    taxa = list(study_meta.get("target_species") or [])
    if not taxa:
        if study_meta.get("taxon_rank_mode") == "family" and study_meta.get("target_family"):
            taxa = [str(study_meta["target_family"])]
        elif study_meta.get("target_genera"):
            taxa = list(study_meta["target_genera"])
        else:
            taxa = [str(study_meta.get("target_genus") or "Packera")]
    geo_scope = str(study_meta.get("geographic_scope") or "global")
    countries = list(study_meta.get("countries") or [])
    states = list(study_meta.get("states_provinces") or [])
    tdwg = list(study_meta.get("tdwg_regions") or [])
    routing = resolve_smart_portals_for_scope(
        geographic_scope=geo_scope,
        countries=countries,
        tdwg_regions=tdwg,
        target_genus=str(study_meta.get("target_genus") or ""),
        bauplan_id=str(study_meta.get("bauplan_id") or "auto"),
        vault=vault,
    )
    return {
        "taxa": taxa,
        "target_genus": str(study_meta.get("target_genus") or "Packera"),
        "target_family": str(study_meta.get("target_family") or ""),
        "geographic_scope": geo_scope,
        "countries": countries,
        "states_provinces": states,
        "tdwg_regions": tdwg,
        "bbox": study_meta.get("bbox"),
        "portals": list(routing["selected_portals"]),
        "symbiota_portals": list(routing["recommended_symbiota_portals"]),
        "expand_synonyms": True,
        "retain_ungeoreferenced": True,
    }


def voucher_matches_study_scope(row: Mapping[str, Any], study_meta: Mapping[str, Any]) -> bool:
    """Return True when a BYO or local voucher row matches a study's taxonomic and geographic scope."""
    if is_nomenclatural_type_record(row):
        return True
    target_sp = [str(s).strip().lower() for s in (study_meta.get("target_species") or ()) if str(s).strip()]
    if target_sp:
        sp_raw = str(row.get("species_standardized") or row.get("scientificName") or "").strip().lower()
        sp_clean = strip_botanical_authors(sp_raw).lower()
        if sp_clean and not any(sp_clean == ts or sp_clean.startswith(f"{ts} ") for ts in target_sp):
            return False
    raw_bbox = study_meta.get("bbox")
    bbox_t = (float(raw_bbox[0]), float(raw_bbox[1]), float(raw_bbox[2]), float(raw_bbox[3])) if isinstance(raw_bbox, Sequence) and len(raw_bbox) == 4 else None
    return record_in_global_scope(
        row,
        geographic_scope=str(study_meta.get("geographic_scope") or "global"),
        countries=list(study_meta.get("countries") or ()),
        states_provinces=list(study_meta.get("states_provinces") or ()),
        tdwg_regions=list(study_meta.get("tdwg_regions") or ()),
        bbox=bbox_t,
        retain_ungeoreferenced=True,
        protect_target_types=True,
    )
