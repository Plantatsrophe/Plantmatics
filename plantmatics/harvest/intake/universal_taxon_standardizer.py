"""Universal vascular-plant taxon standardization across all genera, ranks, and nothospecies."""

from __future__ import annotations

import math
import re
from typing import Any, Mapping, Optional

from plantmatics.core.config.config import resolve_target_genus
from plantmatics.harvest.authority.step01_concept_authority_utils import is_interspecific_hybrid_formula
from plantmatics.harvest.intake.step01_harvester_filters import (
    _OPEN_NOMENCLATURE_EPITHETS,
    _extract_infraspecific_taxon,
)
from plantmatics.harvest.spatial.step01_biogeography_utils import normalize_packera_orthography

_NA_STRINGS = frozenset({"none", "nan", "null", "na", "unknown", "unassigned", "indet", "indeterminate"})
_BINOMIAL_PARSE_RE = re.compile(
    r"^([A-Za-z][A-Za-z-]{1,})\s*(?:([xX×])\s+|\s*×\s*|\s+)([a-zA-Z][a-zA-Z-]{1,})\b"
)
_SP_NOV_RE = re.compile(
    r"^([A-Za-z][A-Za-z-]{1,})\s+(?:sp\.?\s+nov\.?|nov\.?\s+sp\.?|spec\.?\s+nov\.?|sp\.?\s+ined\.?)\b",
    re.IGNORECASE,
)


def strip_botanical_authors(raw_name: Any) -> str:
    """Remove parenthetical/trailing authority citations and bracketed annotations from a taxon string."""
    txt = " ".join(str(raw_name or "").split())
    if not txt:
        return ""
    txt = re.sub(r"\s*\[[^\]]*\]", " ", txt)
    for _ in range(4):
        txt = re.sub(r"\([^()]*\)", " ", txt)
    txt = re.split(r"\s+\b(?:sensu|s\.l\.|s\.str\.|auct\.|non|nec|as)\b\s+", txt, maxsplit=1, flags=re.I)[0]
    return " ".join(txt.split()).strip(" ,.;:")


def standardize_vascular_taxon(
    raw_name: Any,
    *,
    target_genus: Optional[str] = None,
    allow_any_genus: bool = False,
    synonym_map: Optional[Mapping[str, str]] = None,
    preserve_infraspecific: bool = False,
) -> Optional[str]:
    """Standardize any vascular plant binomial, nothospecies, or infraspecific taxon string.

    Preserves 100% backward compatibility with *Packera* when `target_genus='Packera'`
    (and `allow_any_genus=False`), while supporting any vascular plant genus globally
    (e.g., *Quercus*, *Eucalyptus*, *Asplenium × ebenoides*, *Carex*, *Pinus*).
    """
    if raw_name is None or (isinstance(raw_name, float) and math.isnan(raw_name)):
        return None
    s_orig = str(raw_name).strip()
    if not s_orig:
        return None
    s_low = re.sub(r"\s+", " ", s_orig.lower())
    if s_low in _NA_STRINGS:
        return None

    eff_genus = str(target_genus or "").strip() or resolve_target_genus()
    eff_genus_cap = eff_genus[0].upper() + eff_genus[1:].lower() if eff_genus else ""

    if eff_genus_cap == "Packera" and not allow_any_genus and not preserve_infraspecific and synonym_map is None:
        from plantmatics.harvest.intake.step01_harvester_taxon_std import standardize_packera_taxon
        return standardize_packera_taxon(s_orig)

    # Check explicit sp. nov. placeholder cleanly
    m_nov = _SP_NOV_RE.match(s_orig)
    if m_nov:
        g_nov = m_nov.group(1).capitalize()
        if allow_any_genus or not eff_genus_cap or g_nov.lower() == eff_genus_cap.lower():
            return f"{g_nov} sp. nov."
        return None

    # Reject interspecific hybrid formulas (e.g., "Quercus alba x Quercus stellata")
    allowed_set = None if allow_any_genus else ({eff_genus_cap} if eff_genus_cap else None)
    if is_interspecific_hybrid_formula(s_orig, allowed_genera=allowed_set)[0]:
        return None

    # Check caller synonym map or runtime synonym dictionary first
    smap: dict[str, str] = {}
    if synonym_map:
        for k, v in synonym_map.items():
            if k and v:
                smap[re.sub(r"\s+", " ", str(k).strip().lower())] = str(v).strip()
    cleaned = strip_botanical_authors(s_orig)
    clean_low = cleaned.lower()
    for probe in (s_low, clean_low):
        if probe in smap:
            hit = smap[probe]
            if hit.lower().startswith("packera "):
                return normalize_packera_orthography(hit) or hit
            return hit

    # Parse binomial or flush/spaced nothospecies ("Asplenium x ebenoides" -> "Asplenium × ebenoides")
    m = _BINOMIAL_PARSE_RE.match(cleaned)
    if not m:
        return None
    genus_tok = m.group(1).capitalize()
    is_notho = bool(m.group(2) or "×" in cleaned[: m.end()])
    ep_tok = m.group(3).lower().strip("-")
    if len(ep_tok) < 2 or ep_tok in _OPEN_NOMENCLATURE_EPITHETS:
        return None
    if not allow_any_genus and eff_genus_cap and genus_tok.lower() != eff_genus_cap.lower():
        # Try synonym lookup on extracted binomial
        b_key = f"{genus_tok.lower()} {ep_tok}"
        if b_key in smap:
            return smap[b_key]
        return None

    base_name = f"{genus_tok} × {ep_tok}" if is_notho else f"{genus_tok} {ep_tok}"
    if base_name.lower() in smap:
        base_name = smap[base_name.lower()]
    if genus_tok == "Packera":
        base_name = normalize_packera_orthography(base_name) or base_name

    if preserve_infraspecific:
        infra = _extract_infraspecific_taxon(cleaned)
        if infra:
            return f"{base_name} {infra}"
    return base_name
