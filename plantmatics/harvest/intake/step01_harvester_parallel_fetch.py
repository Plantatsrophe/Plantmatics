"""Parallel GBIF occurrence page prefetch and priority barcode lookup helpers for Step 01."""

from __future__ import annotations

import concurrent.futures
import math
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple

from plantmatics.core.config.config import resolve_max_workers


def _has_finite_lon_in_results(results: Sequence[Dict[str, Any]]) -> bool:
    for rec in results:
        lon_v = rec.get("decimalLongitude")
        try:
            if lon_v is not None and math.isfinite(float(lon_v)):
                return True
        except (TypeError, ValueError):
            pass
    return False


def _extract_page_gbif_keys(results: Sequence[Dict[str, Any]]) -> Tuple[Set[int], List[str]]:
    """Extract distinct speciesKey/acceptedTaxonKey ints and non-empty GBIF occurrence keys from a page."""
    sp_keys: Set[int] = set()
    occ_keys: List[str] = []
    for rec in results:
        sk_raw = rec.get("speciesKey") or rec.get("acceptedTaxonKey")
        if sk_raw is not None:
            try:
                sp_keys.add(int(sk_raw))
            except (TypeError, ValueError):
                pass
        ok_raw = str(rec.get("key") or "").strip()
        if ok_raw:
            occ_keys.append(ok_raw)
    return sp_keys, occ_keys


def _paginate_country_bucket(
    base_kwargs: Dict[str, Any],
    *,
    raw_cap: int,
    limit: int,
    occ_search_fn: Callable[..., Any],
    stop_if_finite_lon_page0: bool = False,
    logger: Any = None,
    err_prefix: str = "",
    start_recs: Optional[List[Dict[str, Any]]] = None,
    start_count: int = 0,
) -> Tuple[List[Dict[str, Any]], int, bool]:
    recs: List[Dict[str, Any]] = list(start_recs) if start_recs is not None else []
    offset = len(recs)
    eff_count = int(start_count)
    done = False
    if start_recs is not None and offset >= eff_count:
        return recs, max(eff_count, len(recs)), True
    while offset < raw_cap:
        try:
            resp = occ_search_fn(**{**base_kwargs, "limit": limit, "offset": offset})
        except Exception as exc:
            if logger is not None and err_prefix:
                logger.error(f"{err_prefix} at offset {offset}: {exc}")
            done = True
            break
        if not isinstance(resp, dict):
            done = True
            break
        page = resp.get("results", []) or []
        if not page or (stop_if_finite_lon_page0 and offset == 0 and _has_finite_lon_in_results(page)):
            done = True
            break
        raw_cnt = resp.get("count")
        eff_count = int(raw_cnt) if raw_cnt is not None else (offset + len(page))
        recs.extend(page)
        offset += len(page)
        if offset >= eff_count:
            done = True
            break
        time.sleep(0.05)
    return recs, max(eff_count, len(recs)), done


def _probe_page0(
    taxon: str,
    c_code: Optional[str],
    *,
    use_server_lon_filter: bool,
    eff_query_west_lon: float,
    genus_key: Optional[int],
    occ_search_fn: Callable[..., Any],
    logger: Any = None,
    limit: int = 300,
) -> Tuple[List[Dict[str, Any]], int, bool]:
    is_direct_genus = taxon.strip().lower() == "packera"
    taxon_kv = {"taxonKey": genus_key} if (is_direct_genus and genus_key is not None) else {"scientificName": taxon}
    kw: Dict[str, Any] = {"basisOfRecord": "PRESERVED_SPECIMEN", "mediaType": "StillImage", "limit": limit, "offset": 0, **taxon_kv}
    if c_code:
        kw["country"] = c_code
    if use_server_lon_filter:
        kw["decimalLongitude"] = f"{eff_query_west_lon},-50.0"
    try:
        resp = occ_search_fn(**kw)
    except Exception as exc:
        if logger is not None:
            logger.error(f"GBIF API query error for '{taxon}' (country={c_code}) at offset 0: {exc}")
        return [], 0, True
    if not isinstance(resp, dict):
        return [], 0, True
    page = resp.get("results", []) or []
    if not page:
        return [], 0, True
    raw_cnt = resp.get("count")
    eff_count = int(raw_cnt) if raw_cnt is not None else len(page)
    return page, max(eff_count, len(page)), len(page) >= eff_count


def _finish_single_taxon_prefetch(
    taxon: str,
    p0_by_country: Dict[Optional[str], Tuple[List[Dict[str, Any]], int, bool]],
    dup_by_country: Dict[Optional[str], bool],
    skip_ungeo: bool,
    *,
    country_targets: Sequence[Optional[str]],
    type_country_targets: Sequence[Optional[str]],
    max_records_per_taxon: int,
    use_server_lon_filter: bool,
    eff_query_west_lon: float,
    include_ungeoreferenced_state_vouchers: bool,
    genus_key: Optional[int],
    occ_search_fn: Callable[..., Any],
    logger: Any = None,
    limit: int = 300,
) -> Dict[str, Any]:
    """Complete remaining pages, ungeoreferenced rescue, and type fetches for one non-duplicate taxon."""
    is_direct_genus = taxon.strip().lower() == "packera"
    taxon_kv = {"taxonKey": genus_key} if (is_direct_genus and genus_key is not None) else {"scientificName": taxon}
    raw_cap = max(600, min(int(max_records_per_taxon) * 2, 12000))
    country_records: Dict[Optional[str], List[Dict[str, Any]]] = {}
    country_counts: Dict[Optional[str], int] = {}
    country_complete: Dict[Optional[str], bool] = {}

    for c_code in country_targets:
        p0_recs, p0_cnt, p0_done = p0_by_country[c_code]
        if dup_by_country.get(c_code, False):
            country_records[c_code], country_counts[c_code], country_complete[c_code] = p0_recs, p0_cnt, False
            continue
        if p0_done:
            country_records[c_code], country_counts[c_code], country_complete[c_code] = p0_recs, p0_cnt, True
            continue
        kw: Dict[str, Any] = {"basisOfRecord": "PRESERVED_SPECIMEN", "mediaType": "StillImage", **taxon_kv}
        if c_code:
            kw["country"] = c_code
        if use_server_lon_filter:
            kw["decimalLongitude"] = f"{eff_query_west_lon},-50.0"
        recs_c, cnt_c, done_c = _paginate_country_bucket(
            kw, raw_cap=raw_cap, limit=limit, occ_search_fn=occ_search_fn,
            logger=logger, err_prefix=f"GBIF API query error for '{taxon}' (country={c_code})",
            start_recs=p0_recs, start_count=p0_cnt,
        )
        country_records[c_code], country_counts[c_code], country_complete[c_code] = recs_c, cnt_c, done_c

    ungeo_records: Dict[Optional[str], List[Dict[str, Any]]] = {}
    ungeo_counts: Dict[Optional[str], int] = {}
    ungeo_complete: Dict[Optional[str], bool] = {}
    if use_server_lon_filter and include_ungeoreferenced_state_vouchers and not skip_ungeo:
        for c_code in country_targets:
            u_kw: Dict[str, Any] = {"basisOfRecord": "PRESERVED_SPECIMEN", "mediaType": "StillImage", "hasCoordinate": False, **taxon_kv}
            if c_code:
                u_kw["country"] = c_code
            recs_u, cnt_u, done_u = _paginate_country_bucket(
                u_kw, raw_cap=raw_cap, limit=limit, occ_search_fn=occ_search_fn, stop_if_finite_lon_page0=True,
            )
            ungeo_records[c_code], ungeo_counts[c_code], ungeo_complete[c_code] = recs_u, cnt_u, done_u

    type_records: Dict[Optional[str], List[Dict[str, Any]]] = {}
    for c_code in type_country_targets:
        t_kw: Dict[str, Any] = {"basisOfRecord": "PRESERVED_SPECIMEN", "typeStatus": "*", "limit": limit, "offset": 0, **taxon_kv}
        if c_code:
            t_kw["country"] = c_code
        try:
            t_resp = occ_search_fn(**t_kw)
            type_records[c_code] = t_resp.get("results", []) if isinstance(t_resp, dict) else []
        except Exception:
            type_records[c_code] = []

    return {
        "country_records": country_records, "country_counts": country_counts, "country_complete": country_complete,
        "ungeo_records": ungeo_records, "ungeo_counts": ungeo_counts, "ungeo_complete": ungeo_complete,
        "type_records": type_records,
    }


def prefetch_gbif_taxa_pages(
    taxa: Sequence[str], *, is_gbif_mocked: bool, country_targets: Sequence[Optional[str]],
    type_country_targets: Sequence[Optional[str]], max_records_per_taxon: int, use_server_lon_filter: bool,
    eff_query_west_lon: float, include_ungeoreferenced_state_vouchers: bool, genus_key: Optional[int],
    occ_search_fn: Callable[..., Any], logger: Any = None,
) -> Dict[str, Dict[str, Any]]:
    """Two-phase parallel GBIF prefetch: page-0 probe deduplicates synonym speciesKeys before full pagination."""
    if is_gbif_mocked or len(taxa) <= 1:
        return {}
    probe_jobs = [(tx, c_code) for tx in taxa for c_code in country_targets]
    n_workers = min(resolve_max_workers(default=8, cap=12), max(len(taxa), len(probe_jobs)))
    if n_workers <= 1:
        return {}
    def _run_probe(job: Tuple[str, Optional[str]]) -> Tuple[List[Dict[str, Any]], int, bool]:
        return _probe_page0(
            job[0], job[1], use_server_lon_filter=use_server_lon_filter, eff_query_west_lon=eff_query_west_lon,
            genus_key=genus_key, occ_search_fn=occ_search_fn, logger=logger,
        )
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as pool:
        probe_res = list(pool.map(_run_probe, probe_jobs))

    p0_map: Dict[str, Dict[Optional[str], Tuple[List[Dict[str, Any]], int, bool]]] = {tx: {} for tx in taxa}
    for (tx, c_code), res in zip(probe_jobs, probe_res):
        p0_map[tx][c_code] = res

    claimed_sp: Dict[Optional[str], Set[int]] = {}
    seen_p0_occ: Dict[Optional[str], Set[str]] = {}
    phase2_args: List[Tuple[str, Dict[Optional[str], bool], bool]] = []
    for tx in taxa:
        dup_c: Dict[Optional[str], bool] = {}
        sp_c: Dict[Optional[str], Set[int]] = {}
        for c_code in country_targets:
            p0_recs, _, _ = p0_map[tx][c_code]
            sp_k, occ_k = _extract_page_gbif_keys(p0_recs)
            sp_c[c_code] = sp_k
            is_dup = bool(
                p0_recs and sp_k and occ_k
                and all(sk in claimed_sp.get(c_code, set()) for sk in sp_k)
                and all(ok in seen_p0_occ.get(c_code, set()) for ok in occ_k)
            )
            dup_c[c_code] = is_dup
            if not is_dup and len(sp_k) == 1:
                claimed_sp.setdefault(c_code, set()).update(sp_k)
            if occ_k:
                seen_p0_occ.setdefault(c_code, set()).update(occ_k)
        skip_ungeo = bool(any(dup_c.values()) and all(dup_c[c] or not sp_c[c] for c in country_targets))
        phase2_args.append((tx, dup_c, skip_ungeo))

    def _run_p2(item: Tuple[str, Dict[Optional[str], bool], bool]) -> Dict[str, Any]:
        tx, dup_c, skip_u = item
        return _finish_single_taxon_prefetch(
            tx, p0_map[tx], dup_c, skip_u, country_targets=country_targets, type_country_targets=type_country_targets,
            max_records_per_taxon=max_records_per_taxon, use_server_lon_filter=use_server_lon_filter,
            eff_query_west_lon=eff_query_west_lon, include_ungeoreferenced_state_vouchers=include_ungeoreferenced_state_vouchers,
            genus_key=genus_key, occ_search_fn=occ_search_fn, logger=logger,
        )
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(n_workers, len(taxa))) as pool:
        fetched = list(pool.map(_run_p2, phase2_args))
    return dict(zip(taxa, fetched))


def prefetch_priority_gbif_barcodes(
    missing_prio_cats: Sequence[str], occ_search_fn: Callable[..., Any],
) -> List[Tuple[str, List[Dict[str, Any]]]]:
    """Concurrently prefetch missing priority GBIF barcodes while preserving input order."""
    cats = list(missing_prio_cats)
    if not cats:
        return []
    def _fetch_one(p_cat: str) -> Tuple[str, List[Dict[str, Any]]]:
        try:
            resp = occ_search_fn(catalogNumber=p_cat, basisOfRecord="PRESERVED_SPECIMEN", limit=20)
            return p_cat, (resp.get("results", []) if isinstance(resp, dict) else [])
        except Exception:
            return p_cat, []
    n_workers = min(resolve_max_workers(default=8, cap=12), len(cats))
    if n_workers > 1 and len(cats) > 1:
        with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as pool:
            return list(pool.map(_fetch_one, cats))
    return [_fetch_one(c) for c in cats]


def resolve_gbif_page(
    tx_prefetch: Optional[Dict[str, Any]], *, bucket: str, country_code: Optional[str], offset: int, limit: int,
    search_kwargs: Dict[str, Any], occ_search_fn: Callable[..., Any], logger: Any = None, err_label: str = "",
) -> Tuple[Optional[List[Dict[str, Any]]], Optional[int], bool]:
    """Return `(results_or_None, raw_count, from_prefetch)` from prefetch cache or live `occ.search`."""
    if tx_prefetch is not None:
        pf_recs = tx_prefetch[f"{bucket}_records"].get(country_code)
        pf_done = bool(tx_prefetch[f"{bucket}_complete"].get(country_code, False))
        if pf_recs is not None and (offset < len(pf_recs) or pf_done):
            return pf_recs[offset : offset + limit], tx_prefetch[f"{bucket}_counts"].get(country_code, 0), True
    try:
        resp = occ_search_fn(**search_kwargs)
    except Exception as exc:
        if logger is not None and err_label:
            logger.error(f"{err_label}: {exc}")
        return None, None, False
    if not isinstance(resp, dict):
        return None, None, False
    return resp.get("results", []), resp.get("count"), False
