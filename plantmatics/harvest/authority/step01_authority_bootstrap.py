"""Universal IPNI author and Bionomia ORCID specialist bootstrapper + Author Hypothesis gate."""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import unicodedata
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple
from urllib import parse as _uparse

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_text, default_http_get, to_text
from plantmatics.harvest.authority.step01_determiner_surnames import (
    GENERIC_DETERMINER_TOKENS,
    _AMBIGUOUS_COMMON_SURNAMES,
    _INVALID_INSTITUTION_CODES,
    _has_non_person_determination_token,
    _is_explicit_collector_reference,
    _is_missing_identified_by,
    _is_verified_type_status,
    normalize_determiner_surnames,
)

IPNI_SEARCH_URL = "https://www.ipni.org/api/1/search"
BIONOMIA_USER_SEARCH_URL = "https://api.bionomia.net/user.json"
_USER_AGENT = "Plantmatics-AuthorityBootstrap/2.0 (UNC-Chapel Hill Herbarium)"

TIER_PRIOR_WEIGHTS: Dict[str, float] = {
    "Tier_0_Type_Anchor": 3.0, "Tier_1_Gold": 2.0,
    "Tier_1b_Author_Hypothesis": 0.75, "Tier_2_Silver": 0.75, "Tier_3_Bronze": 0.0,
}
_TIER_SORT_ORDER: Dict[str, int] = {
    "Tier_1_Gold": 0, "Tier_1b_Author_Hypothesis": 1, "Tier_2_Silver": 2, "Tier_3_Bronze": 3,
}
_STOP_AUTHOR_TOKENS = frozenset({"ex", "in", "et", "al", "de", "da", "do", "van", "von", "der", "den", "la", "le", "f", "fil"})
_AFFILIATION_WORDS = frozenset({
    "university", "botanical", "herbarium", "institute", "college", "museum", "garden", "gardens",
    "department", "dept", "research", "survey", "center", "centre", "arboretum", "conservatory",
    "laboratory", "society", "academy", "natural", "history", "science", "sciences", "biology",
})
_DET_PREFIX_RE = re.compile(
    r"\b(?:det\.?\s*(?:by)?|determined\s+by|annot\.?\s*(?:by)?|annotated\s+by|"
    r"ver\.?\s*(?:by)?|verified\s+by|conf\.?\s*(?:by)?|confirmed\s+by|rev\.?\s*(?:by)?)\b",
    re.IGNORECASE,
)
_DATE_MONTH_RE = re.compile(
    r"[,\s]*(?:\d{1,2}\s+)?\b(?:jan(?:uary)?|feb(?:ruary)?|mar(?:ch)?|apr(?:il)?|may|jun(?:e)?|"
    r"jul(?:y)?|aug(?:ust)?|sep(?:t(?:ember)?)?|oct(?:ober)?|nov(?:ember)?|dec(?:ember)?)\.?\s*\d{0,4}\b",
    re.IGNORECASE,
)
_YEAR_RE = re.compile(r"[,\s]*\b\d{4}(?:[-/]\d{1,2}(?:[-/]\d{1,2})?)?\b")
_MULTI_PERSON_SPLIT_RE = re.compile(r"\s*(?:&|;|\band\b|\bwith\b|\bet\s+al\.?)\s*", re.IGNORECASE)
_IPNI_SEG_SPLIT_RE = re.compile(r"\s*(?:&|,|;|\bex\b|\bin\b|\bet\b)\s*", re.IGNORECASE)


def _fold_ascii_lower(txt: str) -> str:
    return "".join(ch for ch in unicodedata.normalize("NFKD", txt) if not unicodedata.combining(ch)).lower()


def _has_affiliation_noise(text: str) -> bool:
    return bool({re.sub(r"[^a-z]", "", t) for t in _fold_ascii_lower(text).split()} & _AFFILIATION_WORDS)


def _format_person_display_name(raw_piece: str) -> str:
    """Clean one person segment into readable 'First Last' form, splitting glued initials and stripping affiliations."""
    s = re.split(r"\s+[-–—]\s+", re.sub(r"\([^)]*\)", " ", str(raw_piece or "")).strip(), maxsplit=1)[0]
    s = _YEAR_RE.sub(" ", _DATE_MONTH_RE.sub(" ", _DET_PREFIX_RE.sub(" ", s)))
    s = re.sub(r"\b\d+\b", " ", s).replace("!", " ").strip(" ,;|-")
    if not s:
        return ""
    s = re.sub(r"\.([A-Za-z\u00C0-\u024F])", r". \1", s)
    if "," in s:
        left, right = [p.strip(" ,.") for p in s.split(",", 1)]
        s = left if (right and _has_affiliation_noise(right)) else (f"{right} {left}" if (left and right) else (left or right))
    return re.sub(r"\s+", " ", s).strip(" ,;|-")


def _select_best_display_name(name_counts: Counter[str], fallback: str = "") -> str:
    best, best_key = "", (-1, -1, -1, -1, -1)
    for nm, cnt in name_counts.items():
        clean_nm = nm.strip()
        if not clean_nm:
            continue
        toks = [t.strip(".") for t in clean_nm.split() if t.strip(".")]
        key = (
            0 if (_has_affiliation_noise(clean_nm) or len(toks) > 4) else 1,
            1 if (len(toks) >= 2 and any(len(t) >= 3 for t in toks[:-1])) else 0,
            1 if len(toks) >= 2 else 0,
            cnt,
            min(len(clean_nm), 36),
        )
        if key > best_key:
            best_key, best = key, clean_nm
    return best or fallback


def _extract_given_initials(display_name: str, surname: str) -> List[str]:
    if not display_name:
        return []
    folded = _fold_ascii_lower(re.sub(r"\.([A-Za-z\u00C0-\u024F])", r". \1", display_name))
    toks = [t for t in (re.sub(r"[^a-z-]", "", w) for w in folded.split()) if t]
    if len(toks) < 2:
        return []
    prefix = toks[:-1] if (toks[-1] == surname or toks[-1].endswith(surname)) else [t for t in toks if t != surname]
    return [t[0] for t in prefix if t and t not in _STOP_AUTHOR_TOKENS]


def _is_ignored_det(txt: str) -> bool:
    return (
        not txt or _is_missing_identified_by(txt)
        or _is_explicit_collector_reference(txt) or _has_non_person_determination_token(txt)
    )


def normalize_specialist_surname(raw_name: Any) -> str:
    """Fold diacritics and extract the canonical lowercase surname token from an author or determiner string."""
    txt = str(raw_name or "").strip()
    if _is_ignored_det(txt):
        return ""
    surnames = normalize_determiner_surnames(txt)
    if surnames:
        return surnames[0]
    cleaned = re.sub(r"[^a-z0-9,\s.-]+", " ", _fold_ascii_lower(re.sub(r"\.([A-Za-z\u00C0-\u024F])", r". \1", txt))).strip()
    head = cleaned.split(",", 1)[0].strip() if "," in cleaned else cleaned
    for tok in reversed([p.strip(".") for p in re.split(r"\s+", head) if p.strip(".")]):
        if len(tok) >= 2 and tok not in _STOP_AUTHOR_TOKENS and tok not in GENERIC_DETERMINER_TOKENS and not tok.isdigit():
            return tok.strip("-")
    return ""


def extract_specialist_surnames(raw_name: Any, *, exclude_genus: str = "") -> List[str]:
    """Extract all valid determiner surnames from a single- or multi-author `identifiedBy` string."""
    txt = str(raw_name or "").strip()
    if _is_ignored_det(txt):
        return []
    ex_low = str(exclude_genus or "").strip().lower()
    surnames = normalize_determiner_surnames(txt) or ([sn] if (sn := normalize_specialist_surname(txt)) else [])
    return [sn for sn in surnames if sn and sn != ex_low and sn not in GENERIC_DETERMINER_TOKENS]


def _extract_determiner_pairs(raw_name: Any, *, exclude_genus: str = "") -> List[Tuple[str, str]]:
    txt = str(raw_name or "").strip()
    if _is_ignored_det(txt):
        return []
    ex_low = str(exclude_genus or "").strip().lower()
    out: List[Tuple[str, str]] = []
    seen: Set[str] = set()
    for part in _MULTI_PERSON_SPLIT_RE.split(txt):
        disp = _format_person_display_name(part)
        if not disp:
            continue
        for sn in extract_specialist_surnames(part, exclude_genus=ex_low):
            if sn not in seen:
                seen.add(sn)
                out.append((sn, disp))
    return out


def _parse_ipni_author_entries(auth_str: str, *, exclude_genus: str = "") -> List[Tuple[str, str, bool]]:
    if not auth_str or not str(auth_str).strip():
        return []
    raw, ex_low = str(auth_str).strip(), str(exclude_genus or "").strip().lower()
    by_sn: Dict[str, Tuple[str, bool]] = {}
    for is_comb, chunk_list in ((False, re.findall(r"\(([^)]+)\)", raw)), (True, [re.sub(r"\([^)]*\)", " ", raw)])):
        for chunk in chunk_list:
            for seg in _IPNI_SEG_SPLIT_RE.split(chunk):
                seg_clean = seg.strip(" ,;().")
                sn = normalize_specialist_surname(seg_clean) if seg_clean else ""
                if not sn or len(sn) < 3 or sn == ex_low or sn in GENERIC_DETERMINER_TOKENS:
                    continue
                disp = _format_person_display_name(seg_clean) or sn.capitalize()
                prev = by_sn.get(sn)
                by_sn[sn] = (disp, is_comb) if prev is None else (
                    disp if len(disp) > len(prev[0]) else prev[0], bool(prev[1] or is_comb)
                )
    return [(sn, disp, is_comb) for sn, (disp, is_comb) in by_sn.items()]


def _http_get_json(url: str, *, http_get_fn: Optional[Callable[[str], Any]] = None, timeout: float = 8.0) -> Optional[Any]:
    try:
        if http_get_fn is not None:
            raw = http_get_fn(url)
            if isinstance(raw, (dict, list)):
                return raw
            txt = to_text(raw) if isinstance(raw, (bytes, bytearray, str)) else ""
            return json.loads(txt) if txt.strip() else None
        txt = to_text(default_http_get(url, timeout=timeout, user_agent=_USER_AGENT, headers={"Accept": "application/json"})).strip()
        return json.loads(txt) if txt else None
    except Exception:
        return None


def _mine_ipni_protologue_details(
    target_genus: str, *, http_get_fn: Optional[Callable[[str], Any]] = None,
    limit: int = 250, fallback_authors: Sequence[str] = (),
) -> Tuple[Dict[str, int], Dict[str, int], Dict[str, Counter[str]], int]:
    genus_clean = str(target_genus or "").strip()
    payload = _http_get_json(f"{IPNI_SEARCH_URL}?q={_uparse.quote(f'genus:{genus_clean}')}&perPage={int(limit)}", http_get_fn=http_get_fn)
    results = payload.get("results") if isinstance(payload, Mapping) else (payload if isinstance(payload, list) else [])
    auths = [
        a for rec in (results or []) if isinstance(rec, Mapping)
        if (a := str(rec.get("authors") or rec.get("publishingAuthor") or rec.get("basionymAuthor") or "").strip())
    ]
    n_ipni_recs = len(auths)
    if not auths and fallback_authors:
        auths = [str(a).strip() for a in fallback_authors if str(a).strip()]
    comb_counts, tot_counts, name_counts = {}, {}, {}
    for auth in auths:
        for sn, disp, is_comb in _parse_ipni_author_entries(auth, exclude_genus=genus_clean):
            tot_counts[sn] = tot_counts.get(sn, 0) + 1
            if is_comb:
                comb_counts[sn] = comb_counts.get(sn, 0) + 1
            name_counts.setdefault(sn, Counter())[disp] += 1
    return comb_counts, tot_counts, name_counts, n_ipni_recs


def mine_ipni_protologue_authors(
    target_genus: str, *, http_get_fn: Optional[Callable[[str], Any]] = None, limit: int = 250,
) -> Dict[str, int]:
    """Mine IPNI protologue and combination author counts for `target_genus`."""
    comb_counts, tot_counts, _, _ = _mine_ipni_protologue_details(target_genus, http_get_fn=http_get_fn, limit=limit)
    return comb_counts if comb_counts else tot_counts


def _extract_bionomia_hits(payload: Any) -> List[Mapping[str, Any]]:
    if isinstance(payload, list):
        return [h for h in payload if isinstance(h, Mapping)]
    if not isinstance(payload, Mapping):
        return []
    if isinstance(payload.get("results"), list):
        return [h for h in payload["results"] if isinstance(h, Mapping)]
    if isinstance(payload.get("dataFeedElement"), list):
        return [
            item for elem in payload["dataFeedElement"] if isinstance(elem, Mapping)
            for item in [elem.get("item") if isinstance(elem.get("item"), Mapping) else elem]
            if isinstance(item, Mapping)
        ]
    return []


def _select_verified_bionomia_hit(
    hits: Sequence[Mapping[str, Any]], *, target_surname: str, query_name: str
) -> Optional[Mapping[str, Any]]:
    q_inits = _extract_given_initials(query_name, target_surname)
    best_hit, best_score = None, -1
    for hit in hits:
        full = str(hit.get("fullname") or hit.get("name") or "").strip()
        fam = str(hit.get("family") or hit.get("familyName") or "").strip()
        hit_sn = normalize_specialist_surname(fam) if fam else normalize_specialist_surname(full)
        if not hit_sn or hit_sn != target_surname:
            continue
        given = str(hit.get("given") or hit.get("givenName") or "").strip()
        hit_inits = _extract_given_initials(full, target_surname)
        if given and (g0 := _fold_ascii_lower(given).split()[0][0]) not in hit_inits:
            hit_inits = [g0, *hit_inits]
        alt_inits = [_extract_given_initials(str(a), target_surname) for a in (hit.get("other_names") or hit.get("alternateName") or []) if a]
        if q_inits and not ((hit_inits and hit_inits[0] == q_inits[0]) or any(ai and ai[0] == q_inits[0] for ai in alt_inits)):
            continue
        score = (
            (4 if (len(q_inits) >= 2 and (hit_inits[:2] == q_inits[:2] or any(ai[:2] == q_inits[:2] for ai in alt_inits))) else 0)
            + (3 if any(kw in str(hit.get("description") or "").lower() for kw in ("botan", "herbarium", "plant", "flora", "taxonom")) else 0)
            + (2 if (hit.get("has_occurrences") or int(hit.get("identified_count") or hit.get("determinations_count") or 0) > 0) else 0)
            + (1 if str(hit.get("orcid") or "").strip() else 0)
        )
        if score > best_score:
            best_score, best_hit = score, hit
    return best_hit


def query_bionomia_orcid_profiles(
    candidate_names: Sequence[str], *, http_get_fn: Optional[Callable[[str], Any]] = None,
    max_workers: Optional[int] = None, query_hints: Optional[Mapping[str, str]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Resolve verified Bionomia ORCID/Wikidata determiner profiles concurrently for candidate specialists."""
    ordered, seen = [], set()
    for raw in candidate_names:
        sn = normalize_specialist_surname(raw) or str(raw).strip().lower()
        if sn and sn not in seen:
            seen.add(sn)
            ordered.append((sn, str((query_hints or {}).get(sn) or raw).strip() or sn))
    if not ordered:
        return {}
    base_cap = min(6, len(ordered))
    eff_cap = min(base_cap, int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else base_cap
    n_w = resolve_max_workers(cap=max(1, eff_cap))

    def _fetch_one(item: Tuple[str, str]) -> Tuple[str, Optional[Dict[str, Any]]]:
        sn, q_str = item
        payload = _http_get_json(f"{BIONOMIA_USER_SEARCH_URL}?q={_uparse.quote(q_str)}", http_get_fn=http_get_fn, timeout=5.0)
        top = _select_verified_bionomia_hit(_extract_bionomia_hits(payload), target_surname=sn, query_name=q_str)
        if not top:
            return sn, None
        raw_id = str(top.get("id") or "").strip()
        non_num_id = raw_id if (raw_id and not raw_id.isdigit()) else ""
        return sn, {
            "query": q_str, "fullname": str(top.get("fullname") or top.get("name") or q_str).strip(),
            "orcid": str(top.get("orcid") or top.get("wikidata") or non_num_id).strip() or None,
            "identified_count": int(top.get("identified_count") or top.get("determinations_count") or 0),
        }

    if n_w <= 1 or len(ordered) < 2:
        pairs = [_fetch_one(item) for item in ordered]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            pairs = list(pool.map(_fetch_one, ordered))
    return {sn: prof for sn, prof in pairs if prof is not None}


def bootstrap_genus_authority_roster(
    target_genus: str, *, corpus_records: Sequence[Mapping[str, Any]] = (),
    local_protologue_authors: Sequence[str] = (), active_user_name: Optional[str] = None,
    active_user_orcid: Optional[str] = None, min_ipni_gold_taxa: int = 2,
    min_corpus_gold_types: int = 2, min_corpus_silver_dets: int = 5,
    http_get_fn: Optional[Callable[[str], Any]] = None, max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Build an editable Gold/Silver/Author-Hypothesis roster from IPNI, Bionomia, and corpus graphs."""
    genus_clean = str(target_genus or "").strip()
    ipni_comb, ipni_tot, ipni_name_cts, n_ipni_recs = _mine_ipni_protologue_details(
        genus_clean, http_get_fn=http_get_fn, fallback_authors=local_protologue_authors,
    )
    det_cts: Dict[str, int] = {}; type_cts: Dict[str, int] = {}; orcids: Dict[str, str] = {}
    insts: Dict[str, Set[str]] = {}; species_map: Dict[str, Set[str]] = {}; corpus_name_cts: Dict[str, Counter[str]] = {}
    ek_taxa: Dict[str, Set[str]] = {}; ek_dup_n: Dict[str, int] = {}; ek_conf: Set[str] = set(); sn_eks: Dict[str, Set[str]] = {}

    for rec in corpus_records:
        sp = str(rec.get("species_standardized") or rec.get("scientificName") or "").strip()
        ek = str(rec.get("exsiccatae_key") or "").strip()
        if ek:
            ek_dup_n[ek] = max(ek_dup_n.get(ek, 0) + 1, int(rec.get("duplicate_count") or 0))
            if sp:
                ek_taxa.setdefault(ek, set()).add(sp)
            if str(rec.get("exsiccatae_taxonomic_conflict") or "").strip().lower() in {"1", "true", "yes"}:
                ek_conf.add(ek)
        pairs = _extract_determiner_pairs(rec.get("identifiedBy"), exclude_genus=genus_clean)
        if not pairs:
            continue
        inst = str(rec.get("institutionCode") or "").strip().upper()
        valid_inst = bool(inst and inst not in _INVALID_INSTITUTION_CODES)
        is_type, _ = _is_verified_type_status(rec.get("type_status") or rec.get("typeStatus"))
        oid = str(rec.get("identifiedByID") or rec.get("determiner_orcid") or "").strip()
        for sn, disp in pairs:
            det_cts[sn] = det_cts.get(sn, 0) + 1
            corpus_name_cts.setdefault(sn, Counter())[disp] += 1
            if valid_inst:
                insts.setdefault(sn, set()).add(inst)
            if is_type:
                type_cts[sn] = type_cts.get(sn, 0) + 1
            if sp:
                species_map.setdefault(sn, set()).add(sp)
            if oid and len(pairs) == 1:
                orcids[sn] = oid
            if ek:
                sn_eks.setdefault(sn, set()).add(ek)

    user_sn = normalize_specialist_surname(active_user_name) if active_user_name else ""
    user_oid = str(active_user_orcid or "").strip()
    all_surnames = sorted(set(ipni_tot) | set(det_cts))

    def _best_local_name(sn: str) -> str:
        c_nm = _select_best_display_name(corpus_name_cts.get(sn, Counter()))
        i_nm = _select_best_display_name(ipni_name_cts.get(sn, Counter()))
        if ipni_comb.get(sn, 0) >= int(min_ipni_gold_taxa) and det_cts.get(sn, 0) < 10 and len(i_nm.split()) >= 2:
            return i_nm
        return c_nm or i_nm or sn.capitalize()

    ranked_for_bio = [
        sn for sn in sorted(
            all_surnames,
            key=lambda s: (-(ipni_comb.get(s, 0) * 25 + type_cts.get(s, 0) * 30 + det_cts.get(s, 0)), s),
        )
        if sn != user_sn
    ][:25]
    bionomia_map = query_bionomia_orcid_profiles(
        ranked_for_bio, http_get_fn=http_get_fn, max_workers=max_workers,
        query_hints={sn: _best_local_name(sn) for sn in ranked_for_bio},
    )

    entries: List[Dict[str, Any]] = []
    for sn in all_surnames:
        ipni_c, ipni_t = int(ipni_comb.get(sn, 0)), int(ipni_tot.get(sn, 0))
        det_n, typ_n = int(det_cts.get(sn, 0)), int(type_cts.get(sn, 0))
        n_inst, n_sp = len(insts.get(sn, set())), len(species_map.get(sn, set()))
        bio = bionomia_map.get(sn) or {}
        is_ambig = sn in _AMBIGUOUS_COMMON_SURNAMES
        is_user = bool((user_sn and sn == user_sn) or (user_oid and orcids.get(sn) == user_oid))
        orcid = (user_oid or orcids.get(sn) or None) if is_user else (orcids.get(sn) or bio.get("orcid"))
        dup_eks = [k for k in sn_eks.get(sn, set()) if ek_dup_n.get(k, 0) >= 2]
        high_dup_conflict = bool(len(dup_eks) >= 2 and (sum(1 for k in dup_eks if k in ek_conf or len(ek_taxa.get(k, set())) >= 2) / float(len(dup_eks))) > 0.15)

        if is_user:
            tier, reason = "Tier_1b_Author_Hypothesis", "active_investigator_hypothesis_isolation"
        elif ipni_c >= int(min_ipni_gold_taxa):
            tier, reason = "Tier_1_Gold", "ipni_monographer"
        elif not high_dup_conflict and typ_n >= int(min_corpus_gold_types) and n_inst >= 2:
            tier, reason = "Tier_1_Gold", "corpus_type_determiner"
        elif not high_dup_conflict and det_n >= 50 and n_inst >= 4 and n_sp >= 6 and (not is_ambig or typ_n >= 1 or ipni_t >= 1):
            tier, reason = "Tier_1_Gold", "corpus_multi_herbarium_monographer"
        elif ipni_c >= 1:
            tier, reason = "Tier_2_Silver", "ipni_taxon_author"
        elif ipni_t >= 2:
            tier, reason = "Tier_2_Silver", "ipni_basionym_author"
        elif not high_dup_conflict and det_n >= int(min_corpus_silver_dets) and n_inst >= 2:
            tier, reason = "Tier_2_Silver", "corpus_regional_specialist"
        elif not high_dup_conflict and det_n >= 25 and n_sp >= 3 and not is_ambig:
            tier, reason = "Tier_2_Silver", "corpus_prolific_determiner"
        elif not high_dup_conflict and ((typ_n >= 1 and det_n >= 3) or int(bio.get("identified_count") or 0) >= 50):
            tier, reason = "Tier_2_Silver", "bionomia_or_type_annotator"
        else:
            continue

        disp = str(active_user_name).strip() if (is_user and active_user_name) else str(bio.get("fullname") or _best_local_name(sn))
        entries.append({
            "surname": sn, "display_name": disp, "orcid": orcid, "tier": tier,
            "prior_weight": float(TIER_PRIOR_WEIGHTS[tier]),
            "ipni_protologue_count": ipni_c if ipni_c > 0 else ipni_t,
            "corpus_determinations": det_n, "corpus_type_determinations": typ_n,
            "corpus_herbaria_count": n_inst, "corpus_species_count": n_sp, "source_reason": reason,
        })

    if user_sn and not any(e["surname"] == user_sn for e in entries):
        entries.append({
            "surname": user_sn, "display_name": str(active_user_name or user_sn.capitalize()),
            "orcid": user_oid or None, "tier": "Tier_1b_Author_Hypothesis", "prior_weight": 0.75,
            "ipni_protologue_count": 0, "corpus_determinations": 0, "corpus_type_determinations": 0,
            "corpus_herbaria_count": 0, "corpus_species_count": 0,
            "source_reason": "active_investigator_hypothesis_isolation",
        })

    entries.sort(key=lambda e: (
        _TIER_SORT_ORDER.get(str(e["tier"]), 9),
        -(int(e["corpus_determinations"]) + int(e["ipni_protologue_count"]) * 25 + int(e["corpus_type_determinations"]) * 30),
        str(e["surname"]),
    ))
    return {
        "target_genus": genus_clean, "active_user_name": active_user_name, "active_user_orcid": user_oid or None,
        "entries": entries,
        "summary": {
            "corpus_vouchers_scanned": len(corpus_records), "ipni_records_found": n_ipni_recs,
            "bionomia_matched": len(bionomia_map),
            "n_gold": sum(1 for e in entries if e["tier"] == "Tier_1_Gold"),
            "n_silver": sum(1 for e in entries if e["tier"] == "Tier_2_Silver"),
            "n_author_hypothesis": sum(1 for e in entries if e["tier"] == "Tier_1b_Author_Hypothesis"),
        },
    }


def apply_universal_authority_roster(records: Sequence[Mapping[str, Any]], roster: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """Assign `determiner_tier` and `authority_prior_weight` across vouchers using an editable roster."""
    by_sn = {str(e["surname"]).lower(): e for e in (roster.get("entries") or []) if e.get("surname")}
    by_oid = {str(e["orcid"]).strip(): e for e in (roster.get("entries") or []) if e.get("orcid")}
    user_oid = str(roster.get("active_user_orcid") or "").strip()
    user_sn = normalize_specialist_surname(roster.get("active_user_name")) if roster.get("active_user_name") else ""
    target_genus = str(roster.get("target_genus") or "").strip()

    out: List[Dict[str, Any]] = []
    for rec in records:
        row = dict(rec)
        is_type, _ = _is_verified_type_status(row.get("type_status") or row.get("typeStatus"))
        oid = str(row.get("identifiedByID") or row.get("determiner_orcid") or "").strip()
        surnames = extract_specialist_surnames(row.get("identifiedBy"), exclude_genus=target_genus)
        if is_type:
            tier = "Tier_0_Type_Anchor"
        elif (user_oid and oid and oid == user_oid) or (user_sn and user_sn in surnames):
            tier = "Tier_1b_Author_Hypothesis"
        elif oid and oid in by_oid:
            tier = str(by_oid[oid]["tier"])
        else:
            matched = [str(by_sn[sn]["tier"]) for sn in surnames if sn in by_sn]
            tier = min(matched, key=lambda t: _TIER_SORT_ORDER.get(t, 9)) if matched else "Tier_3_Bronze"
        row["determiner_tier"] = tier
        row["authority_prior_weight"] = float(TIER_PRIOR_WEIGHTS.get(tier, 0.0))
        out.append(row)
    return out


def export_authority_roster_json(roster: Mapping[str, Any], path: Path) -> Path:
    """Atomically write an editable specialist authority roster JSON for GUI/CLI reuse."""
    atomic_write_text(path, json.dumps(dict(roster), indent=2, sort_keys=True))
    return path
