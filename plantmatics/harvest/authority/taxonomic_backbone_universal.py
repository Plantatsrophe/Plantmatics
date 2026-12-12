"""Universal vascular-plant taxonomic backbone synthesizer (WCVP/POWO + World Ferns + Tropicos)."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
import re
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple
from urllib import parse as _uparse

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import default_http_get, to_text
from plantmatics.harvest.authority.download_taxonomic_backbone import COL_WCVP_DATASET_ID, PROFILE_FIELDS

WORLD_FERNS_COL_DATASET_ID = 314774
POWO_SEARCH_URL = "https://powo.science.kew.org/api/2/search"
TROPICOS_SEARCH_URL = "https://services.tropicos.org/Name/Search"
_USER_AGENT = "Plantmatics-UniversalBackbone/2.0 (UNC-Chapel Hill Herbarium)"


def _now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _http_json(
    url: str,
    *,
    http_get_fn: Optional[Callable[[str], Any]] = None,
    timeout: float = 20.0,
) -> Optional[Any]:
    try:
        if http_get_fn is not None:
            raw = http_get_fn(url)
            if isinstance(raw, (dict, list)):
                return raw
            txt = to_text(raw) if isinstance(raw, (bytes, bytearray, str)) else ""
            return json.loads(txt) if txt.strip() else None
        raw_b = default_http_get(
            url,
            timeout=timeout,
            user_agent=_USER_AGENT,
            headers={"Accept": "application/json"},
        )
        txt = to_text(raw_b).strip()
        return json.loads(txt) if txt else None
    except Exception:
        return None


def _normalize_binomial(raw_name: Any, target_genus: Optional[str] = None) -> Tuple[Optional[str], bool]:
    if not raw_name:
        return None, False
    txt = re.sub(r"\s+", " ", str(raw_name).strip())
    if re.search(r"\b(?:var|subsp|ssp|f|cv)\.?\s+", txt, flags=re.IGNORECASE):
        return None, False
    m = re.match(r"^([A-Za-z-]+)(?:\s*(×)\s*|\s+[xX]\s+|\s+)([a-z][a-z-]+)\b", txt)
    if not m:
        return None, False
    genus = m.group(1).capitalize()
    epithet = m.group(3).lower()
    if epithet in {"sp", "spp", "cf", "aff", "x"}:
        return None, False
    if target_genus and genus.lower() != target_genus.strip().lower():
        return None, False
    is_hybrid = bool(m.group(2) or re.match(r"^[A-Za-z-]+\s+[xX×]\s*[a-z]", txt))
    return f"{genus} {epithet}", is_hybrid


def resolve_backbone_source_priority(
    *,
    target_genus: str,
    target_family: Optional[str] = None,
    bauplan_id: Optional[str] = None,
    region_hint: Optional[str] = None,
) -> Tuple[str, ...]:
    """Select ordered taxonomic backbone sources tailored to clade and floristic region."""
    prof = resolve_bauplan_profile(
        bauplan_id=bauplan_id,
        target_genus=target_genus,
        target_family=target_family,
    )
    reg_low = str(region_hint or "").strip().lower()
    if prof.major_clade == "pteridophyte" or prof.bauplan_id == "lycophyte_monilophyte_frond":
        return ("world_ferns", "wcvp_powo", "tropicos")
    if any(tok in reg_low for tok in ("andes", "andean", "neotrop", "south_america", "peru", "ecuador", "bolivia", "colombia")):
        return ("wcvp_powo", "tropicos")
    return ("wcvp_powo", "tropicos")


def _extract_tdwg_codes(dist_obj: Any) -> Tuple[Set[str], Set[str]]:
    native: Set[str] = set()
    intro: Set[str] = set()
    if isinstance(dist_obj, Mapping):
        for bkey, target_set in (("natives", native), ("native", native), ("introduced", intro), ("exotic", intro)):
            for item in dist_obj.get(bkey) or []:
                code = str((item or {}).get("tdwgCode") or (item or {}).get("code") or (item or {}).get("area") or "").strip().upper()
                if code:
                    target_set.add(code)
    elif isinstance(dist_obj, list):
        for item in dist_obj:
            if isinstance(item, Mapping):
                code = str(item.get("tdwgCode") or item.get("areaId") or item.get("area") or "").strip().upper()
                if not code:
                    continue
                status = str(item.get("status") or item.get("establishmentMeans") or "").lower()
                if any(k in status for k in ("introduc", "exotic", "alien", "naturali")):
                    intro.add(code)
                else:
                    native.add(code)
            elif isinstance(item, str) and item.strip():
                native.add(item.strip().upper())
    return native, intro


def _parse_col_dataset_entries(
    entries: Sequence[Mapping[str, Any]],
    target_genus: str,
    source_tag: str,
) -> Dict[str, Dict[str, Any]]:
    profiles: Dict[str, Dict[str, Any]] = {}
    for item in entries:
        if not isinstance(item, Mapping):
            continue
        usage = item.get("usage") if isinstance(item.get("usage"), Mapping) else item
        name_obj = usage.get("name") if isinstance(usage.get("name"), Mapping) else usage
        sci = name_obj.get("scientificName") or name_obj.get("canonicalName") or item.get("scientificName") or ""
        auth = str(name_obj.get("authorship") or item.get("authorship") or "").strip() or None
        status = str(usage.get("status") or item.get("status") or "accepted").lower()
        acc_raw = usage.get("accepted") if usage.get("accepted") is not None else item.get("accepted")
        if "synonym" in status and acc_raw is not None:
            acc_obj = acc_raw if isinstance(acc_raw, Mapping) else {}
            acc_nm = acc_obj.get("name") if isinstance(acc_obj.get("name"), Mapping) else acc_obj
            acc_sci = acc_nm.get("scientificName") if isinstance(acc_nm, Mapping) else str(acc_raw)
            sp_std, is_hyb = _normalize_binomial(acc_sci, target_genus=target_genus)
            if not sp_std:
                continue
            prof = profiles.setdefault(sp_std, _blank_profile(sp_std, target_genus, source_tag, is_hyb))
            syn_str = f"{sci} {auth or ''}".strip()
            if syn_str:
                if "homotypic" in status:
                    prof["_homotypic"].add(syn_str)
                else:
                    prof["_heterotypic"].add(syn_str)
            continue

        sp_std, is_hyb = _normalize_binomial(sci, target_genus=target_genus)
        if not sp_std:
            continue
        prof = profiles.setdefault(sp_std, _blank_profile(sp_std, target_genus, source_tag, is_hyb))
        if auth and not prof["accepted_authorship"]:
            prof["accepted_authorship"] = auth
        bas = item.get("basionym") or usage.get("basionym")
        if isinstance(bas, Mapping):
            prof["basionym_name"] = str(bas.get("scientificName") or bas.get("name") or "").strip() or prof["basionym_name"]
            prof["basionym_authorship"] = str(bas.get("authorship") or "").strip() or prof["basionym_authorship"]
        elif isinstance(bas, str) and bas.strip():
            prof["basionym_name"] = bas.strip()
        pub = str(name_obj.get("publishedIn") or item.get("publishedIn") or "").strip()
        if pub and not prof["publication_citation"]:
            prof["publication_citation"] = pub
        nat, intro = _extract_tdwg_codes(item.get("distribution") or usage.get("distributions"))
        prof["_tdwg_native"].update(nat)
        prof["_tdwg_intro"].update(intro)
    return profiles


def _parse_tropicos_entries(entries: Sequence[Mapping[str, Any]], target_genus: str) -> Dict[str, Dict[str, Any]]:
    profiles: Dict[str, Dict[str, Any]] = {}
    for item in entries:
        if not isinstance(item, Mapping):
            continue
        sci = item.get("ScientificName") or item.get("ScientificNameWithAuthors") or ""
        acc_sci = item.get("AcceptedName") or sci
        sp_std, is_hyb = _normalize_binomial(acc_sci, target_genus=target_genus)
        if not sp_std:
            continue
        prof = profiles.setdefault(sp_std, _blank_profile(sp_std, target_genus, "tropicos", is_hyb))
        auth = str(item.get("Author") or "").strip() or None
        status = str(item.get("NomenclatureStatusName") or item.get("Status") or "accepted").lower()
        if acc_sci != sci or "synonym" in status:
            syn_str = f"{sci} {auth or ''}".strip()
            if syn_str:
                prof["_heterotypic"].add(syn_str)
        elif auth and not prof["accepted_authorship"]:
            prof["accepted_authorship"] = auth
        pub = str(item.get("DisplayReference") or "").strip()
        if pub and not prof["publication_citation"]:
            prof["publication_citation"] = pub
        yr_m = re.search(r"\b(1[789]\d{2}|20\d{2})\b", str(item.get("DisplayDate") or pub))
        if yr_m and not prof["publication_year"]:
            prof["publication_year"] = int(yr_m.group(1))
        nat, intro = _extract_tdwg_codes(item.get("Distributions") or item.get("tdwg"))
        prof["_tdwg_native"].update(nat)
        prof["_tdwg_intro"].update(intro)
    return profiles


def _blank_profile(sp_std: str, target_genus: str, source: str, is_hybrid: bool) -> Dict[str, Any]:
    return {
        **dict.fromkeys(PROFILE_FIELDS, None),
        "species_standardized": sp_std,
        "target_genus": target_genus,
        "accepted_scientific_name": sp_std,
        "is_hybrid_taxon": int(bool(is_hybrid)),
        "backbone_source": source,
        "updated_at": _now_iso(),
        "_homotypic": set(),
        "_heterotypic": set(),
        "_tdwg_native": set(),
        "_tdwg_intro": set(),
    }


def _query_one_backbone(
    source: str,
    target_genus: str,
    *,
    http_get_fn: Optional[Callable[[str], Any]],
    tropicos_api_key: Optional[str],
) -> Dict[str, Dict[str, Any]]:
    q_gen = _uparse.quote(target_genus)
    if source == "world_ferns":
        url = f"https://api.checklistbank.org/dataset/{WORLD_FERNS_COL_DATASET_ID}/nameusage/search?q={q_gen}&rank=species&limit=500"
        payload = _http_json(url, http_get_fn=http_get_fn)
        entries = payload.get("result") if isinstance(payload, Mapping) else (payload if isinstance(payload, list) else [])
        return _parse_col_dataset_entries(entries or [], target_genus, "world_ferns")
    if source == "wcvp_powo":
        url = f"https://api.checklistbank.org/dataset/{COL_WCVP_DATASET_ID}/nameusage/search?q={q_gen}&rank=species&limit=500"
        payload = _http_json(url, http_get_fn=http_get_fn)
        entries = payload.get("result") if isinstance(payload, Mapping) else (payload if isinstance(payload, list) else [])
        return _parse_col_dataset_entries(entries or [], target_genus, "wcvp_powo")
    if source == "tropicos":
        from plantmatics.core.security.credential_vault import get_default_vault
        key = str(tropicos_api_key or get_default_vault().get_api_key("tropicos") or os.environ.get("TROPICOS_API_KEY", "")).strip()
        if not key and http_get_fn is None:
            return {}
        url = f"{TROPICOS_SEARCH_URL}?name={q_gen}&type=wildcard&format=json&apikey={_uparse.quote(key or 'MOCK')}"
        payload = _http_json(url, http_get_fn=http_get_fn)
        entries = payload if isinstance(payload, list) else (payload.get("result") if isinstance(payload, Mapping) else [])
        return _parse_tropicos_entries(entries or [], target_genus)
    return {}


def synthesize_universal_taxonomic_backbone(
    target_genus: str,
    *,
    target_family: Optional[str] = None,
    bauplan_id: Optional[str] = None,
    region_hint: Optional[str] = None,
    http_get_fn: Optional[Callable[[str], Any]] = None,
    tropicos_api_key: Optional[str] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Query WCVP, World Ferns, and Tropicos in priority order and fuse into normalized profiles."""
    genus = str(target_genus or "").strip()
    if not genus:
        raise ValueError("target_genus must be non-empty")
    sources = resolve_backbone_source_priority(
        target_genus=genus,
        target_family=target_family,
        bauplan_id=bauplan_id,
        region_hint=region_hint,
    )
    base_cap = min(len(sources), 4)
    eff_cap = min(base_cap, int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else base_cap
    n_w = resolve_max_workers(cap=max(1, eff_cap))

    def _run_src(src: str) -> Tuple[str, Dict[str, Dict[str, Any]]]:
        return src, _query_one_backbone(src, genus, http_get_fn=http_get_fn, tropicos_api_key=tropicos_api_key)

    if n_w <= 1 or len(sources) < 2:
        fetched = [_run_src(s) for s in sources]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            fetched = list(pool.map(_run_src, sources))

    merged: Dict[str, Dict[str, Any]] = {}
    contributing_sources: List[str] = []
    for src, prof_map in fetched:
        if prof_map:
            contributing_sources.append(src)
        for sp_std in sorted(prof_map):
            cand = prof_map[sp_std]
            if sp_std not in merged:
                merged[sp_std] = cand
                continue
            dst = merged[sp_std]
            for fld in ("accepted_authorship", "basionym_name", "basionym_authorship", "publication_citation", "publication_year"):
                if not dst.get(fld) and cand.get(fld):
                    dst[fld] = cand[fld]
            dst["_homotypic"].update(cand["_homotypic"])
            dst["_heterotypic"].update(cand["_heterotypic"])
            dst["_tdwg_native"].update(cand["_tdwg_native"])
            dst["_tdwg_intro"].update(cand["_tdwg_intro"])
            if src not in str(dst["backbone_source"]):
                dst["backbone_source"] = f"{dst['backbone_source']}+{src}"

    final_profiles: List[Dict[str, Any]] = []
    synonym_rows: List[Dict[str, Any]] = []
    for sp_std in sorted(merged):
        p = merged[sp_std]
        hom = sorted(p.pop("_homotypic"))
        het = sorted(p.pop("_heterotypic"))
        nat = sorted(p.pop("_tdwg_native"))
        intro = sorted(p.pop("_tdwg_intro"))
        p["homotypic_synonyms_json"] = json.dumps(hom)
        p["heterotypic_synonyms_json"] = json.dumps(het)
        p["tdwg_native_codes_json"] = json.dumps(nat)
        p["tdwg_introduced_codes_json"] = json.dumps(intro)
        final_profiles.append({k: p.get(k) for k in PROFILE_FIELDS})
        for syn in hom + het + ([p["basionym_name"]] if p.get("basionym_name") else []):
            raw_clean = re.sub(r"\s+", " ", str(syn).strip()).lower()
            if raw_clean:
                synonym_rows.append({
                    "raw_name_lower": raw_clean,
                    "canonical_taxon": sp_std,
                    "canonical_packera": sp_std,
                })

    return {
        "target_genus": genus,
        "priority_sources": list(sources),
        "contributing_sources": contributing_sources,
        "profiles": final_profiles,
        "synonym_rows": synonym_rows,
    }
