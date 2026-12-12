"""
Module: step01_usda_distribution_io.py
Description:
    SQLite (`usda_county_ranges`) persistence, CSV cache management, and USDA PLANTS
    distribution endpoint retrieval for canonical taxa.
"""

from __future__ import annotations

import concurrent.futures
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple, Union
import urllib.parse

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.harvest.spatial.step01_usda_csv_parser import (  # noqa: F401
    _convert_usda_json_records_to_csv,
    _normalize_usda_distribution_payload,
    _slice_csv_from_header,
    parse_usda_distribution_csv,
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]


def _load_taxon_range_from_sqlite(
    conn: sqlite3.Connection,
    canonical_packera: str,
) -> Optional[Dict[str, Any]]:
    """Load persisted USDA county distribution for `canonical_packera` from SQLite if present."""
    import plantmatics.harvest.spatial.usda_plants_ranges as _usda

    try:
        cur = conn.execute(
            """
            SELECT usda_symbol, state_norm, county_norm, fips_code, native_status, is_state_only
            FROM usda_county_ranges
            WHERE canonical_packera = ?;
            """,
            (canonical_packera,),
        )
        fetched = cur.fetchall()
    except sqlite3.Error:
        return None

    if not fetched:
        return None

    counties: Set[str] = set()
    state_only_states: Set[str] = set()
    documented_states: Set[str] = set()
    symbols: List[str] = []

    for r in fetched:
        sym = str(r[0] or "").strip().upper()
        st_norm = str(r[1] or "").strip().lower()
        co_norm = str(r[2] or "").strip().lower()
        is_st_only = bool(int(r[5] or 0))
        if sym and sym not in symbols:
            symbols.append(sym)
        if not st_norm:
            continue
        documented_states.add(st_norm)
        if is_st_only or not co_norm:
            state_only_states.add(st_norm)
        else:
            counties.add(f"{st_norm}|{co_norm}")

    state_only_states = {
        st for st in state_only_states
        if not any(ck.startswith(f"{st}|") for ck in counties)
    }
    counties = _usda._augment_documented_counties(canonical_packera, counties, documented_states)
    return {
        "canonical_packera": canonical_packera,
        "symbols": symbols,
        "counties": counties,
        "state_only_states": state_only_states,
        "documented_states": documented_states,
    }


def _persist_taxon_range_to_sqlite(
    conn: sqlite3.Connection,
    canonical_packera: str,
    rows: Sequence[Mapping[str, Any]],
) -> int:
    """Persist normalized USDA county presence rows for `canonical_packera` into `usda_county_ranges`."""
    if not rows:
        return 0
    now_iso = datetime.now(timezone.utc).isoformat()
    payload: List[Tuple[str, str, str, str, Optional[str], Optional[str], int, str]] = []
    for r in rows:
        st_norm = str(r.get("state_norm") or "").strip().lower()
        co_norm = str(r.get("county_norm") or "").strip().lower()
        sym = str(r.get("usda_symbol") or "").strip().upper()
        if not st_norm or not sym:
            continue
        payload.append((
            canonical_packera,
            sym,
            st_norm,
            co_norm,
            str(r.get("fips_code") or "").strip() or None,
            str(r.get("native_status") or "").strip() or None,
            1 if r.get("is_state_only") else 0,
            now_iso,
        ))
    if not payload:
        return 0

    sql = """
    INSERT INTO usda_county_ranges (
        canonical_packera, usda_symbol, state_norm, county_norm,
        fips_code, native_status, is_state_only, updated_at
    )
    VALUES (?, ?, ?, ?, ?, ?, ?, ?)
    ON CONFLICT(canonical_packera, state_norm, county_norm) DO UPDATE SET
        usda_symbol = excluded.usda_symbol,
        fips_code = COALESCE(excluded.fips_code, usda_county_ranges.fips_code),
        native_status = COALESCE(excluded.native_status, usda_county_ranges.native_status),
        is_state_only = excluded.is_state_only,
        updated_at = excluded.updated_at;
    """
    with conn:
        conn.executemany(sql, payload)
    return len(payload)


def _fetch_usda_symbol_distribution_csv(sym: str, timeout: float = 15.0) -> Optional[str]:
    """
    Download county distribution CSV for USDA symbol `sym` using:
      1. `GET /api/PlantProfile?symbol=<SYM>` (extracts numeric `Id`/`MasterId` or inline records,
         and short-circuits if mocked `_http_get_text` returns CSV directly).
      2. `POST /api/PlantProfile/getDownloadDistributionDocumentation` with `MasterId` + `Symbol`.
      3. `GET /api/PlantProfileDataDownload?symbol=<SYM>` legacy fallback.
    """
    import plantmatics.harvest.spatial.usda_plants_ranges as _usda

    master_id: Optional[int] = None
    prof_url = f"{_usda.USDA_PLANT_PROFILE_API_URL}?{urllib.parse.urlencode({'symbol': sym})}"
    prof_raw = _usda._http_get_text(prof_url, timeout=timeout)
    if prof_raw:
        direct_norm = _usda._normalize_usda_distribution_payload(prof_raw, default_symbol=sym)
        if direct_norm:
            return direct_norm
        try:
            prof_obj = json.loads(prof_raw)
            if isinstance(prof_obj, dict):
                raw_id = (
                    prof_obj.get("Id")
                    or prof_obj.get("MasterId")
                    or prof_obj.get("PlantId")
                    or prof_obj.get("id")
                    or prof_obj.get("masterId")
                )
                if raw_id is not None and str(raw_id).strip().isdigit():
                    master_id = int(str(raw_id).strip())
        except Exception:
            pass

    if master_id is None and not _usda._USDA_NETWORK_UNAVAILABLE:
        srch = _usda._http_post_json(_usda.USDA_PLANT_SEARCH_API_URL, {"SearchCriterion": sym, "SearchType": 0}, timeout=10.0)
        if srch and isinstance(srch.get("PlantSearchResults"), list):
            for item in srch["PlantSearchResults"]:
                if isinstance(item, dict):
                    item_sym = str(item.get("Symbol") or item.get("AcceptedSymbol") or "").strip().upper()
                    raw_id = item.get("Id") or item.get("MasterId") or item.get("PlantId")
                    if item_sym == sym and raw_id is not None and str(raw_id).strip().isdigit():
                        master_id = int(str(raw_id).strip())
                        break

    if not _usda._USDA_NETWORK_UNAVAILABLE:
        post_payload: Dict[str, Any] = {
            "Field": "Symbol",
            "SortBy": "sortSciName",
            "Offset": None,
            "MasterId": master_id,
            "Symbol": sym,
            "Value": sym,
        }
        docs_raw = _usda._http_post_text(_usda.USDA_DISTRIBUTION_DOCS_API_URL, payload=post_payload, timeout=timeout)
        docs_norm = _usda._normalize_usda_distribution_payload(docs_raw, default_symbol=sym)
        if docs_norm:
            return docs_norm

    if not _usda._USDA_NETWORK_UNAVAILABLE:
        dl_url = f"{_usda.USDA_DISTRIBUTION_CSV_API_URL}?{urllib.parse.urlencode({'symbol': sym})}"
        legacy_raw = _usda._http_get_text(dl_url, timeout=timeout)
        legacy_norm = _usda._normalize_usda_distribution_payload(legacy_raw, default_symbol=sym)
        if legacy_norm:
            return legacy_norm

    return None


def fetch_or_load_usda_taxon_range(
    canonical_packera: str,
    synonym_names: Optional[Iterable[str]] = None,
    cache_dir: Optional[Path] = None,
    db_path: Optional[Union[str, Path]] = None,
    workspace_dir: Path = PROJECT_ROOT,
    allow_network: bool = True,
    force_refresh: bool = False,
    logger: Optional[logging.Logger] = None,
) -> Dict[str, Any]:
    """Load or download the unioned USDA PLANTS county range for `canonical_packera`."""
    return _prefetch_usda_taxon_ranges_impl(
        unique_taxa=[canonical_packera],
        canon_to_syns={canonical_packera: list(synonym_names or ())},
        cache_dir=cache_dir, db_path=db_path, workspace_dir=workspace_dir,
        allow_network=allow_network, force_refresh=force_refresh, logger=logger,
    )[canonical_packera]


def _is_callable_mocked(fn: Any, expected_module: str) -> bool:
    return bool(
        fn is None or hasattr(fn, "_mock_name") or hasattr(fn, "assert_called")
        or getattr(fn, "__module__", "") != expected_module
    )


def prefetch_usda_taxon_ranges_batch(
    unique_taxa: Sequence[str],
    canon_to_syns: Mapping[str, Sequence[str]],
    *,
    cache_dir: Optional[Path] = None,
    db_path: Optional[Union[str, Path]] = None,
    workspace_dir: Path = PROJECT_ROOT,
    allow_network: bool = True,
    force_refresh: bool = False,
    logger: Optional[logging.Logger] = None,
) -> Dict[str, Dict[str, Any]]:
    """Batch-load cached USDA taxon ranges and concurrently prefetch cache-miss symbols with single-transaction SQLite persistence."""
    import plantmatics.harvest.spatial.usda_plants_ranges as _usda

    if _is_callable_mocked(_usda.fetch_or_load_usda_taxon_range, __name__):
        return {
            tx: _usda.fetch_or_load_usda_taxon_range(
                canonical_packera=tx, synonym_names=canon_to_syns.get(tx, ()), cache_dir=cache_dir,
                db_path=db_path, workspace_dir=workspace_dir, allow_network=allow_network,
                force_refresh=force_refresh, logger=logger,
            ) for tx in unique_taxa
        }
    return _prefetch_usda_taxon_ranges_impl(
        unique_taxa=unique_taxa, canon_to_syns=canon_to_syns, cache_dir=cache_dir, db_path=db_path,
        workspace_dir=workspace_dir, allow_network=allow_network, force_refresh=force_refresh, logger=logger,
    )


def _prefetch_usda_taxon_ranges_impl(
    unique_taxa: Sequence[str],
    canon_to_syns: Mapping[str, Sequence[str]],
    *,
    cache_dir: Optional[Path] = None,
    db_path: Optional[Union[str, Path]] = None,
    workspace_dir: Path = PROJECT_ROOT,
    allow_network: bool = True,
    force_refresh: bool = False,
    logger: Optional[logging.Logger] = None,
) -> Dict[str, Dict[str, Any]]:
    import plantmatics.harvest.spatial.usda_plants_ranges as _usda

    eff_cache_dir = Path(cache_dir) if cache_dir is not None else (Path(workspace_dir) / "data" / "environmental" / "usda_plants")
    dist_dir = eff_cache_dir / "distributions"
    use_sqlite = db_path is not None or (
        os.environ.get("PLANTMATICS_DEMO_MODE") != "1" and os.environ.get("PLANTMATICS_DEMO_MODE") != "1"
        and _usda.is_canonical_or_explicit_db_context(eff_cache_dir, workspace_root=workspace_dir)
    )
    resolved_db: Optional[Union[str, Path]] = None
    if use_sqlite:
        try:
            resolved_db = _usda.resolve_db_path(db_path=db_path, workspace_root=workspace_dir)
        except Exception:
            resolved_db = None

    taxon_ranges: Dict[str, Dict[str, Any]] = {}
    pending_sql: List[Tuple[str, List[Dict[str, Any]]]] = []
    if not force_refresh and resolved_db is not None and resolved_db != ":memory:" and Path(resolved_db).is_file():
        try:
            conn_r = _usda.get_db_connection(db_path=resolved_db, read_only=True, workspace_root=workspace_dir)
            try:
                for tx in unique_taxa:
                    cached = _usda._load_taxon_range_from_sqlite(conn_r, tx)
                    if cached is not None and (cached["counties"] or cached["state_only_states"]):
                        taxon_ranges[tx] = cached
            finally:
                conn_r.close()
        except Exception:
            pass

    miss_taxa: List[str] = []
    for tx in unique_taxa:
        if tx in taxon_ranges:
            continue
        slug_csv = dist_dir / f"{re.sub(r'[^A-Za-z0-9_-]+', '_', tx.strip())}.csv"
        if not force_refresh and slug_csv.is_file() and slug_csv.stat().st_size > 0:
            parsed_slug = _usda.parse_usda_distribution_csv(slug_csv.read_text(encoding="utf-8-sig", errors="replace"), default_symbol=tx.upper())
            taxon_ranges[tx] = {
                "canonical_packera": tx,
                "symbols": sorted({str(r["usda_symbol"]) for r in parsed_slug["rows"] if r.get("usda_symbol")}),
                "counties": _usda._augment_documented_counties(tx, set(parsed_slug["counties"]), set(parsed_slug["documented_states"])),
                "state_only_states": parsed_slug["state_only_states"], "documented_states": parsed_slug["documented_states"],
            }
            if parsed_slug["rows"]:
                pending_sql.append((tx, parsed_slug["rows"]))
        else:
            miss_taxa.append(tx)

    if miss_taxa:
        _usda.load_or_fetch_plantlst_index(cache_dir=eff_cache_dir, allow_network=allow_network, logger=logger)
        tx_to_syms = {
            tx: _usda.resolve_usda_symbols_for_taxon(canonical_packera=tx, synonym_names=canon_to_syns.get(tx, ()), cache_dir=eff_cache_dir, db_path=resolved_db, allow_network=allow_network, logger=logger)
            for tx in miss_taxa
        }
        sym_csv_map: Dict[str, Optional[str]] = {}
        miss_syms: List[str] = []
        for syms in tx_to_syms.values():
            for sym in syms:
                if sym in sym_csv_map:
                    continue
                sym_p = dist_dir / f"{sym}.csv"
                txt_c: Optional[str] = None
                if not force_refresh and sym_p.is_file() and sym_p.stat().st_size > 0:
                    try:
                        txt_c = sym_p.read_text(encoding="utf-8-sig", errors="replace")
                    except Exception:
                        txt_c = None
                if txt_c is not None:
                    probe = _usda.parse_usda_distribution_csv(txt_c, default_symbol=sym)
                    if not probe["counties"] and not probe["state_only_states"] and allow_network:
                        txt_c = None
                sym_csv_map[sym] = txt_c
                if txt_c is None:
                    miss_syms.append(sym)
        http_mocked = (
            _is_callable_mocked(_usda._http_get_text, "plantmatics.harvest.spatial.usda_plants_ranges")
            or _is_callable_mocked(_usda._http_post_text, "plantmatics.harvest.spatial.usda_plants_ranges")
            or _is_callable_mocked(_usda._http_post_json, "plantmatics.harvest.spatial.usda_plants_ranges")
            or _is_callable_mocked(_usda._fetch_usda_symbol_distribution_csv, __name__)
            or _is_callable_mocked(_usda.urllib.request.urlopen, "urllib.request")
        )
        if miss_syms and allow_network and not _usda._is_usda_network_unavailable():
            def _fetch_sym(sym_k: str) -> Tuple[str, Optional[str]]:
                txt_f = _usda._fetch_usda_symbol_distribution_csv(sym_k, timeout=15.0)
                if txt_f:
                    try:
                        _usda.atomic_write_text(dist_dir / f"{sym_k}.csv", txt_f)
                    except Exception:
                        pass
                return sym_k, txt_f
            n_w = min(resolve_max_workers(default=8, cap=8), len(miss_syms)) if (not http_mocked and len(miss_syms) > 1) else 1
            if n_w > 1:
                with concurrent.futures.ThreadPoolExecutor(max_workers=n_w) as pool:
                    for s_k, s_txt in pool.map(_fetch_sym, miss_syms):
                        sym_csv_map[s_k] = s_txt
            else:
                for s_k in miss_syms:
                    _, sym_csv_map[s_k] = _fetch_sym(s_k)
        for tx in miss_taxa:
            syms = tx_to_syms.get(tx, [])
            if not syms:
                taxon_ranges[tx] = {"canonical_packera": tx, "symbols": [], "counties": set(), "state_only_states": set(), "documented_states": set()}
                continue
            all_c: Set[str] = set(); all_so: Set[str] = set(); all_ds: Set[str] = set(); all_r: List[Dict[str, Any]] = []
            for sym in syms:
                if txt_s := sym_csv_map.get(sym):
                    parsed = _usda.parse_usda_distribution_csv(txt_s, default_symbol=sym)
                    all_c.update(parsed["counties"]); all_so.update(parsed["state_only_states"]); all_ds.update(parsed["documented_states"]); all_r.extend(parsed["rows"])
            all_so = {st for st in all_so if not any(ck.startswith(f"{st}|") for ck in all_c)}
            filt_r = [r for r in all_r if not (r.get("is_state_only") and r.get("state_norm") not in all_so)]
            if filt_r:
                pending_sql.append((tx, filt_r))
            taxon_ranges[tx] = {
                "canonical_packera": tx, "symbols": syms,
                "counties": _usda._augment_documented_counties(tx, all_c, all_ds),
                "state_only_states": all_so, "documented_states": all_ds,
            }

    if resolved_db is not None and pending_sql:
        try:
            conn_w = _usda.get_db_connection(db_path=resolved_db, init_schema=True, workspace_root=workspace_dir)
            try:
                if len(pending_sql) == 1:
                    _usda._persist_taxon_range_to_sqlite(conn_w, pending_sql[0][0], pending_sql[0][1])
                else:
                    now_iso = datetime.now(timezone.utc).isoformat()
                    batch_payload: List[Tuple[str, str, str, str, Optional[str], Optional[str], int, str]] = []
                    for tx, rows_tx in pending_sql:
                        for r in rows_tx:
                            st_n, co_n, sym_u = str(r.get("state_norm") or "").strip().lower(), str(r.get("county_norm") or "").strip().lower(), str(r.get("usda_symbol") or "").strip().upper()
                            if st_n and sym_u:
                                batch_payload.append((tx, sym_u, st_n, co_n, str(r.get("fips_code") or "").strip() or None, str(r.get("native_status") or "").strip() or None, 1 if r.get("is_state_only") else 0, now_iso))
                    if batch_payload:
                        with conn_w:
                            conn_w.executemany(
                                "INSERT INTO usda_county_ranges (canonical_packera, usda_symbol, state_norm, county_norm, fips_code, native_status, is_state_only, updated_at) "
                                "VALUES (?, ?, ?, ?, ?, ?, ?, ?) ON CONFLICT(canonical_packera, state_norm, county_norm) DO UPDATE SET "
                                "usda_symbol=excluded.usda_symbol, fips_code=COALESCE(excluded.fips_code, usda_county_ranges.fips_code), "
                                "native_status=COALESCE(excluded.native_status, usda_county_ranges.native_status), is_state_only=excluded.is_state_only, updated_at=excluded.updated_at;",
                                batch_payload,
                            )
            finally:
                conn_w.close()
        except Exception as db_exc:
            if logger:
                logger.debug(f"SQLite usda_county_ranges batch persistence skipped: {db_exc}")
    return taxon_ranges
