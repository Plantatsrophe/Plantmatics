"""Universal IPNI author and Bionomia ORCID specialist bootstrapper + Author Hypothesis gate."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import unicodedata
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple
from urllib import parse as _uparse

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_text, default_http_get, to_text

IPNI_SEARCH_URL = "https://www.ipni.org/api/1/search"
BIONOMIA_USER_SEARCH_URL = "https://api.bionomia.net/users/search"
_USER_AGENT = "Plantmatics-AuthorityBootstrap/2.0 (UNC-Chapel Hill Herbarium)"

TIER_PRIOR_WEIGHTS: Dict[str, float] = {
    "Tier_0_Type_Anchor": 3.0,
    "Tier_1_Gold": 2.0,
    "Tier_1b_Author_Hypothesis": 0.75,
    "Tier_2_Silver": 0.75,
    "Tier_3_Bronze": 0.0,
}

_STOP_AUTHOR_TOKENS = frozenset({
    "ex", "in", "et", "al", "de", "da", "do", "van", "von", "der", "den", "la", "le", "f", "fil",
})


def normalize_specialist_surname(raw_name: Any) -> str:
    """Fold diacritics and extract the canonical lowercase surname token from an author or determiner string."""
    txt = str(raw_name or "").strip()
    if not txt:
        return ""
    folded = "".join(
        ch for ch in unicodedata.normalize("NFKD", txt) if not unicodedata.combining(ch)
    )
    cleaned = re.sub(r"[^A-Za-z0-9,\s.-]+", " ", folded).strip()
    if not cleaned:
        return ""
    if "," in cleaned:
        cand = cleaned.split(",", 1)[0].strip()
    else:
        parts = [p.strip(".") for p in re.split(r"\s+", cleaned) if p.strip(".")]
        cand = ""
        for tok in reversed(parts):
            low = tok.lower()
            if len(low) >= 2 and low not in _STOP_AUTHOR_TOKENS and not low.isdigit():
                cand = tok
                break
    return cand.lower()


def _parse_ipni_author_surnames(auth_str: str) -> List[str]:
    if not auth_str:
        return []
    cleaned = re.sub(r"[()]", " ", str(auth_str))
    segments = re.split(r"\s*(?:&|,|;|\bex\b|\bin\b|\bet\b)\s*", cleaned, flags=re.IGNORECASE)
    out: List[str] = []
    for seg in segments:
        sn = normalize_specialist_surname(seg)
        if sn and len(sn) >= 3 and sn not in out:
            out.append(sn)
    return out


def _http_get_json(url: str, *, http_get_fn: Optional[Callable[[str], Any]] = None) -> Optional[Any]:
    try:
        if http_get_fn is not None:
            raw = http_get_fn(url)
            if isinstance(raw, (dict, list)):
                return raw
            txt = to_text(raw) if isinstance(raw, (bytes, bytearray, str)) else ""
            return json.loads(txt) if txt.strip() else None
        raw_b = default_http_get(url, timeout=20.0, user_agent=_USER_AGENT, headers={"Accept": "application/json"})
        txt = to_text(raw_b).strip()
        return json.loads(txt) if txt else None
    except Exception:
        return None


def mine_ipni_protologue_authors(
    target_genus: str,
    *,
    http_get_fn: Optional[Callable[[str], Any]] = None,
    limit: int = 250,
) -> Dict[str, int]:
    """Mine IPNI protologue and combination author counts for `target_genus`."""
    q = _uparse.quote(f"genus:{target_genus.strip()}")
    url = f"{IPNI_SEARCH_URL}?q={q}&perPage={int(limit)}"
    payload = _http_get_json(url, http_get_fn=http_get_fn)
    results = payload.get("results") if isinstance(payload, Mapping) else (payload if isinstance(payload, list) else [])
    counts: Dict[str, int] = {}
    for rec in results or []:
        if not isinstance(rec, Mapping):
            continue
        auth = str(rec.get("authors") or rec.get("publishingAuthor") or rec.get("basionymAuthor") or "")
        for sn in _parse_ipni_author_surnames(auth):
            counts[sn] = counts.get(sn, 0) + 1
    return counts


def query_bionomia_orcid_profiles(
    candidate_names: Sequence[str],
    *,
    http_get_fn: Optional[Callable[[str], Any]] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Dict[str, Any]]:
    """Resolve Bionomia ORCID determiner profiles concurrently for candidate specialist names."""
    uniq = sorted({str(n).strip() for n in candidate_names if str(n).strip()})
    if not uniq:
        return {}
    base_cap = min(6, len(uniq))
    eff_cap = min(base_cap, int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else base_cap
    n_w = resolve_max_workers(cap=max(1, eff_cap))

    def _fetch_one(nm: str) -> Tuple[str, Optional[Dict[str, Any]]]:
        url = f"{BIONOMIA_USER_SEARCH_URL}?q={_uparse.quote(nm)}"
        payload = _http_get_json(url, http_get_fn=http_get_fn)
        hits = payload if isinstance(payload, list) else (payload.get("results") if isinstance(payload, Mapping) else [])
        if not hits:
            return nm, None
        top = hits[0] if isinstance(hits[0], Mapping) else {}
        orcid = str(top.get("orcid") or top.get("id") or "").strip() or None
        full_name = str(top.get("fullname") or top.get("name") or nm).strip()
        n_det = int(top.get("identified_count") or top.get("determinations_count") or 0)
        return nm, {"query": nm, "fullname": full_name, "orcid": orcid, "identified_count": n_det}

    if n_w <= 1 or len(uniq) < 2:
        pairs = [_fetch_one(nm) for nm in uniq]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            pairs = list(pool.map(_fetch_one, uniq))
    return {normalize_specialist_surname(k): v for k, v in pairs if v is not None}


def bootstrap_genus_authority_roster(
    target_genus: str,
    *,
    corpus_records: Sequence[Mapping[str, Any]] = (),
    active_user_name: Optional[str] = None,
    active_user_orcid: Optional[str] = None,
    min_ipni_gold_taxa: int = 2,
    min_corpus_gold_types: int = 2,
    min_corpus_silver_dets: int = 5,
    http_get_fn: Optional[Callable[[str], Any]] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Build an editable Gold/Silver/Author-Hypothesis roster from IPNI, Bionomia, and corpus graphs."""
    ipni_counts = mine_ipni_protologue_authors(target_genus, http_get_fn=http_get_fn)
    corpus_det_counts: Dict[str, int] = {}
    corpus_type_counts: Dict[str, int] = {}
    corpus_insts: Dict[str, Set[str]] = {}
    corpus_orcids: Dict[str, str] = {}

    for rec in corpus_records:
        raw_id = str(rec.get("identifiedBy") or "").strip()
        if not raw_id:
            continue
        sn = normalize_specialist_surname(raw_id)
        if not sn:
            continue
        corpus_det_counts[sn] = corpus_det_counts.get(sn, 0) + 1
        inst = str(rec.get("institutionCode") or "").strip().upper()
        if inst:
            corpus_insts.setdefault(sn, set()).add(inst)
        ts = str(rec.get("type_status") or rec.get("typeStatus") or "").strip().lower()
        if ts and ts not in {"none", "not a type", "non-type"}:
            corpus_type_counts[sn] = corpus_type_counts.get(sn, 0) + 1
        oid = str(rec.get("identifiedByID") or rec.get("determiner_orcid") or "").strip()
        if oid:
            corpus_orcids[sn] = oid

    user_sn = normalize_specialist_surname(active_user_name) if active_user_name else ""
    user_oid = str(active_user_orcid or "").strip()
    cand_surnames = sorted(set(ipni_counts) | set(corpus_det_counts))
    bionomia_map = query_bionomia_orcid_profiles(
        cand_surnames[:25],
        http_get_fn=http_get_fn,
        max_workers=max_workers,
    )

    entries: List[Dict[str, Any]] = []
    for sn in cand_surnames:
        ipni_n = int(ipni_counts.get(sn, 0))
        det_n = int(corpus_det_counts.get(sn, 0))
        typ_n = int(corpus_type_counts.get(sn, 0))
        n_inst = len(corpus_insts.get(sn, set()))
        bio = bionomia_map.get(sn) or {}
        orcid = corpus_orcids.get(sn) or bio.get("orcid")

        is_active_user = bool((user_sn and sn == user_sn) or (user_oid and orcid and user_oid == orcid))
        if is_active_user:
            tier = "Tier_1b_Author_Hypothesis"
            reason = "active_investigator_hypothesis_isolation"
        elif ipni_n >= int(min_ipni_gold_taxa) or (typ_n >= int(min_corpus_gold_types) and n_inst >= 2):
            tier = "Tier_1_Gold"
            reason = "ipni_monographer" if ipni_n >= int(min_ipni_gold_taxa) else "bionomia_type_determiner"
        elif ipni_n >= 1 or (det_n >= int(min_corpus_silver_dets) and n_inst >= 2) or int(bio.get("identified_count") or 0) >= 50:
            tier = "Tier_2_Silver"
            reason = "regional_specialist_or_ipni_author"
        else:
            continue

        entries.append({
            "surname": sn,
            "display_name": str(bio.get("fullname") or sn.capitalize()),
            "orcid": orcid,
            "tier": tier,
            "prior_weight": float(TIER_PRIOR_WEIGHTS[tier]),
            "ipni_protologue_count": ipni_n,
            "corpus_determinations": det_n,
            "corpus_type_determinations": typ_n,
            "corpus_herbaria_count": n_inst,
            "source_reason": reason,
        })

    if user_sn and not any(e["surname"] == user_sn for e in entries):
        entries.append({
            "surname": user_sn,
            "display_name": str(active_user_name or user_sn.capitalize()),
            "orcid": user_oid or None,
            "tier": "Tier_1b_Author_Hypothesis",
            "prior_weight": 0.75,
            "ipni_protologue_count": 0,
            "corpus_determinations": 0,
            "corpus_type_determinations": 0,
            "corpus_herbaria_count": 0,
            "source_reason": "active_investigator_hypothesis_isolation",
        })

    return {
        "target_genus": str(target_genus).strip(),
        "active_user_name": active_user_name,
        "active_user_orcid": user_oid or None,
        "entries": entries,
    }


def apply_universal_authority_roster(
    records: Sequence[Mapping[str, Any]],
    roster: Mapping[str, Any],
) -> List[Dict[str, Any]]:
    """Assign `determiner_tier` and `authority_prior_weight` across vouchers using an editable roster."""
    by_sn = {str(e["surname"]).lower(): e for e in (roster.get("entries") or []) if e.get("surname")}
    by_oid = {str(e["orcid"]).strip(): e for e in (roster.get("entries") or []) if e.get("orcid")}
    user_oid = str(roster.get("active_user_orcid") or "").strip()
    user_sn = normalize_specialist_surname(roster.get("active_user_name")) if roster.get("active_user_name") else ""

    out: List[Dict[str, Any]] = []
    for rec in records:
        row = dict(rec)
        ts = str(row.get("type_status") or row.get("typeStatus") or "").strip().lower()
        is_type = bool(ts and ts not in {"none", "not a type", "non-type"})
        oid = str(row.get("identifiedByID") or row.get("determiner_orcid") or "").strip()
        sn = normalize_specialist_surname(row.get("identifiedBy"))

        if is_type:
            tier = "Tier_0_Type_Anchor"
        elif (user_oid and oid and oid == user_oid) or (user_sn and sn == user_sn):
            tier = "Tier_1b_Author_Hypothesis"
        elif oid and oid in by_oid:
            tier = str(by_oid[oid]["tier"])
        elif sn and sn in by_sn:
            tier = str(by_sn[sn]["tier"])
        else:
            tier = "Tier_3_Bronze"

        row["determiner_tier"] = tier
        row["authority_prior_weight"] = float(TIER_PRIOR_WEIGHTS.get(tier, 0.0))
        out.append(row)
    return out


def export_authority_roster_json(roster: Mapping[str, Any], path: Path) -> Path:
    """Atomically write an editable specialist authority roster JSON for GUI/CLI reuse."""
    atomic_write_text(path, json.dumps(dict(roster), indent=2, sort_keys=True))
    return path
