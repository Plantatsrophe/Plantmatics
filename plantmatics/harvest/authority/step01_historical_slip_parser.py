"""Symbiota full-pipe historical annotation-slip parser and exsiccatae duplicate link propagator."""

from __future__ import annotations

import re
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.harvest.authority.step01_concept_authority_utils import _clean_str, _parse_year_token

_ANN_DET_RE = re.compile(
    r"\[(?:Det\.?|Identified\s*by|Annot(?:ated)?\s*by)\s*:?\]\s*([^\[\]|;]+)",
    re.IGNORECASE,
)
_ANN_DATE_RE = re.compile(
    r"\[(?:Det\.?\s*date|Date\s*identified|Ann\.?\s*date)\s*:?\]\s*([^\[\]|;]+)",
    re.IGNORECASE,
)
_ANN_BODY_RE = re.compile(
    r"\[(?:Ann\.?|Annotation|Note|Remarks?)\s*:?\]\s*([^\[\]|;]+)",
    re.IGNORECASE,
)
_LEAD_DET_RE = re.compile(r"^(?:det\.?|annot\.?|rev\.?)\s*[:.]?\s*(.+)$", re.IGNORECASE)
_CLEAN_BRACKET_RE = re.compile(r"\[[^\]]+\]\s*")
_TYPE_STATUS_RE = re.compile(
    r"\b(holo|iso|lecto|neo|epi|syn|isolecto|isoneo|isosyn|para|isopara|co)?type\b",
    re.IGNORECASE,
)


def _extract_embedded_det_and_date(text: str) -> Tuple[str, str]:
    """Extract determiner name and date string from Symbiota bracketed tags like `[Det.:] ... [Det. date:] ...`."""
    s = _clean_str(text)
    if not s:
        return "", ""
    m_det = _ANN_DET_RE.search(s)
    m_dt = _ANN_DATE_RE.search(s)
    det = _clean_str(m_det.group(1)) if m_det else ""
    dt = _clean_str(m_dt.group(1)) if m_dt else ""
    return det, dt


def parse_verbatim_history_events(hist_str: str) -> List[Dict[str, str]]:
    """
    Parse semicolon-delimited, pipe-segmented `verbatim_identification_history` strings into
    structured dicts preserving `scientificName`, `identifiedBy`, `dateIdentified`, and
    `identificationRemarks` across every pipe segment.
    """
    raw = _clean_str(hist_str)
    if not raw:
        return []
    events: List[Dict[str, str]] = []
    for chunk in raw.split(";"):
        parts = [p.strip() for p in chunk.split("|") if p.strip()]
        if not parts:
            continue
        sci_p = parts[0]
        det_p = ""
        yr_p = ""
        rem_parts: List[str] = []
        for seg in parts[1:]:
            emb_det, emb_dt = _extract_embedded_det_and_date(seg)
            if emb_det and not det_p:
                det_p = emb_det
            if emb_dt and not yr_p:
                yr_p = emb_dt
            m_ld = _LEAD_DET_RE.match(seg)
            if m_ld:
                if not det_p:
                    det_p = _clean_str(m_ld.group(1))
                continue
            if not yr_p and _parse_year_token(seg) is not None and len(seg) <= 24 and not _ANN_BODY_RE.search(seg):
                yr_p = seg
                continue
            rem_parts.append(seg)
        # Also inspect parts[0] if an annotation tag was stored in the first segment
        emb_det0, emb_dt0 = _extract_embedded_det_and_date(sci_p)
        if emb_det0 and not det_p:
            det_p = emb_det0
        if emb_dt0 and not yr_p:
            yr_p = emb_dt0
        rem_txt = " | ".join(rem_parts)
        events.append({
            "scientificName": sci_p,
            "identifiedBy": det_p,
            "dateIdentified": yr_p,
            "identificationRemarks": rem_txt,
        })
    return events


def extract_event_concept_matches(
    hist_struct: Sequence[Mapping[str, Any]],
    parent_species: str,
    compiled_concepts: Sequence[Any],
    match_fn: Callable[[str, str, Sequence[Any]], Optional[Tuple[str, str, str]]],
    score_det_fn: Callable[[str, str], Tuple[str, float]],
) -> List[Tuple[int, str, str, float, str, str, str, str]]:
    """
    Evaluate every identification event across both `scientificName` and `identificationRemarks`
    (including embedded Symbiota `[Ann.:]` / `[Det.:]` / `[Det. date:]` slip blocks).
    """
    out: List[Tuple[int, str, str, float, str, str, str, str]] = []
    for idx, h in enumerate(hist_struct):
        sci_h = _clean_str(h.get("scientificName"))
        rem_h = _clean_str(h.get("identificationRemarks"))
        det_h = _clean_str(h.get("identifiedBy"))
        yr_raw = _clean_str(h.get("dateIdentified"))
        yr_h = _parse_year_token(yr_raw)

        # Check embedded Symbiota annotation-slip tags inside identificationRemarks first
        rem_hit: Optional[Tuple[str, str, str]] = None
        rem_det = det_h
        rem_yr = yr_h
        rem_snippet = rem_h
        if rem_h:
            emb_det, emb_dt = _extract_embedded_det_and_date(rem_h)
            if emb_det:
                rem_det = emb_det
            if emb_dt and _parse_year_token(emb_dt) is not None:
                rem_yr = _parse_year_token(emb_dt)
            ann_bodies = [_clean_str(m.group(1)) for m in _ANN_BODY_RE.finditer(rem_h) if _clean_str(m.group(1))]
            probe_rem = " ; ".join(ann_bodies) if ann_bodies else _CLEAN_BRACKET_RE.sub(" ", rem_h)
            rem_hit = match_fn(probe_rem, parent_species, compiled_concepts)
            if rem_hit is not None:
                rem_snippet = probe_rem[:240]

        sci_hit = match_fn(sci_h, parent_species, compiled_concepts) if sci_h else None

        # Emit remarks slip hit whenever it resolves a specific concept or differs from sci_hit
        if rem_hit is not None:
            cid_r, canon_r, role_r = rem_hit
            tier_r, wt_r = score_det_fn(rem_det, "")
            eff_yr_r = rem_yr or (1800 + idx)
            out.append((eff_yr_r, cid_r, canon_r, wt_r, tier_r, rem_snippet, "Historical_Annotation_Slip", role_r))

        if sci_hit is not None:
            cid_s, canon_s, role_s = sci_hit
            # Do not let a broad autonym in parts[0] override an explicit varietal [Ann.:] slip in the same event
            if not (rem_hit is not None and role_s == "Autonym_Control" and rem_hit[2] != "Autonym_Control"):
                if rem_hit is None or cid_s != rem_hit[0]:
                    tier_s, wt_s = score_det_fn(det_h, "")
                    eff_yr_s = yr_h or (1800 + idx)
                    out.append((eff_yr_s, cid_s, canon_s, wt_s, tier_s, sci_h, "Historical_Annotation_Slip", role_s))
    return out


def propagate_exsiccatae_historical_links(
    vouchers_rows: Sequence[Mapping[str, Any]],
    out_rows: List[Dict[str, Any]],
    type_cats_by_cid: Dict[str, List[str]],
) -> Tuple[List[Dict[str, Any]], Dict[str, List[str]]]:
    """
    Propagate non-superseded `Candidate_Concept` and `Nomenclatural_Type` links across duplicate
    vouchers sharing a numbered `exsiccatae_key` when `exsiccatae_taxonomic_conflict == 0` and
    all sheets in the gathering belong to one parent species with one consistent concept.
    """
    if not vouchers_rows or not out_rows:
        return out_rows, type_cats_by_cid

    # Index vouchers by numbered exsiccatae_key (must contain at least one digit to prevent unnumbered s.n. merges)
    exs_groups: Dict[str, List[Mapping[str, Any]]] = {}
    v_by_cat: Dict[str, Mapping[str, Any]] = {}
    for v in vouchers_rows:
        cat = _clean_str(v.get("catalogNumber"))
        if not cat:
            continue
        v_by_cat[cat] = v
        if int(v.get("is_open_or_hybrid_concept") or 0) == 1:
            continue
        if int(v.get("exsiccatae_taxonomic_conflict") or 0) == 1:
            continue
        ek = _clean_str(v.get("exsiccatae_key"))
        if not ek or not any(ch.isdigit() for ch in ek) or "_sn_" in ek.lower() or ek.lower().endswith("_sn"):
            continue
        exs_groups.setdefault(ek, []).append(v)

    links_by_cat: Dict[str, List[Dict[str, Any]]] = {}
    for r in out_rows:
        links_by_cat.setdefault(_clean_str(r.get("catalogNumber")), []).append(r)

    propagated: List[Dict[str, Any]] = []
    for ek, grp in exs_groups.items():
        if len(grp) < 2:
            continue
        parents = {_clean_str(v.get("species_standardized")) for v in grp if _clean_str(v.get("species_standardized"))}
        if len(parents) != 1:
            continue
        parent_sp = next(iter(parents))
        # Gather non-superseded Candidate_Concept / type donors across this numbered gathering
        donors_by_cid: Dict[str, Dict[str, Any]] = {}
        for v in grp:
            cat = _clean_str(v.get("catalogNumber"))
            for r in links_by_cat.get(cat, ()):
                if int(r.get("is_superseded_by_specialist") or 0) == 1:
                    continue
                if r.get("assignment_role") != "Candidate_Concept":
                    continue
                cid = _clean_str(r.get("concept_id"))
                if not cid:
                    continue
                cur = donors_by_cid.get(cid)
                score = (int(r.get("is_nomenclatural_type") or 0), float(r.get("authority_weight") or 0.0), int(r.get("annotation_year") or 0))
                cur_sc = (int(cur.get("is_nomenclatural_type") or 0), float(cur.get("authority_weight") or 0.0), int(cur.get("annotation_year") or 0)) if cur else (-1, -1.0, -1)
                if cur is None or score > cur_sc:
                    donors_by_cid[cid] = r
        # Refuse propagation if a gathering carries conflicting candidate concepts (mixed mount guard)
        if len(donors_by_cid) != 1:
            continue
        donor_cid, donor = next(iter(donors_by_cid.items()))
        donor_cat = _clean_str(donor.get("catalogNumber"))

        for v in grp:
            cat = _clean_str(v.get("catalogNumber"))
            if not cat or cat == donor_cat:
                continue
            existing = links_by_cat.get(cat, [])
            if any(_clean_str(e.get("concept_id")) == donor_cid for e in existing):
                continue
            # Do not overwrite an explicit specialist superseding autonym or rival concept on the sister sheet
            if any(
                int(e.get("is_superseded_by_specialist") or 0) == 0
                and e.get("assignment_role") in {"Autonym_Control", "Candidate_Concept"}
                and e.get("authority_tier") in {"Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis"}
                for e in existing
            ):
                continue
            t_stat_v = _clean_str(v.get("type_status"))
            is_typ_v = 1 if (int(donor.get("is_nomenclatural_type") or 0) == 1 or bool(t_stat_v and _TYPE_STATUS_RE.search(t_stat_v))) else 0
            new_row = {
                "catalogNumber": cat,
                "concept_id": donor_cid,
                "parent_species": parent_sp,
                "canonical_concept": donor["canonical_concept"],
                "assignment_role": "Candidate_Concept",
                "assignment_source": "Nomenclatural_Type" if is_typ_v == 1 else "Exsiccatae_Duplicate_Propagation",
                "authority_tier": "Tier_0_Type" if is_typ_v == 1 else donor["authority_tier"],
                "authority_weight": 1.0 if is_typ_v == 1 else float(donor.get("authority_weight") or 0.85),
                "matched_raw_text": f"[Exsiccatae duplicate of {donor_cat} ({ek})] {donor.get('matched_raw_text') or ''}"[:240],
                "annotation_year": donor.get("annotation_year"),
                "is_nomenclatural_type": is_typ_v,
                "is_superseded_by_specialist": 0,
                "superseded_to_concept": None,
            }
            propagated.append(new_row)
            links_by_cat.setdefault(cat, []).append(new_row)
            if is_typ_v == 1:
                type_cats_by_cid.setdefault(donor_cid, []).append(cat)

    if propagated:
        out_rows.extend(propagated)
    return out_rows, {k: sorted(set(v)) for k, v in type_cats_by_cid.items()}


__all__ = (
    "parse_verbatim_history_events",
    "extract_event_concept_matches",
    "propagate_exsiccatae_historical_links",
)
