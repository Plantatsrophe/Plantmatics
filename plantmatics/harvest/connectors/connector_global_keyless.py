"""Tier-1 keyless global connectors: GBIF v1 (+ optional DOI download), iDigBio v2, and ALA/Living Atlases Biocache."""

from __future__ import annotations

import base64
import time
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple
from urllib import parse as _uparse

from plantmatics.core.security.credential_vault import CredentialVault, get_default_vault
from plantmatics.harvest.connectors.connector_base import (
    ConnectorResult,
    HarvestQuery,
    clean_str,
    connector_http_json,
    normalize_portal_record,
)
from plantmatics.harvest.connectors.portal_registry import LIVING_ATLAS_PRESETS
from plantmatics.harvest.spatial.geographic_scope_catalog import resolve_geographic_scope_def

GBIF_OCC_SEARCH_URL = "https://api.gbif.org/v1/occurrence/search"
GBIF_DOWNLOAD_REQ_URL = "https://api.gbif.org/v1/occurrence/download/request"
IDIGBIO_RECORDS_URL = "https://api.idigbio.org/v2/search/records/"
IDIGBIO_MEDIA_BASE = "https://api.idigbio.org/v2/media"


def _bbox_to_wkt(bbox: Tuple[float, float, float, float]) -> str:
    min_lon, min_lat, max_lon, max_lat = bbox
    return (
        f"POLYGON(({min_lon} {min_lat},{max_lon} {min_lat},"
        f"{max_lon} {max_lat},{min_lon} {max_lat},{min_lon} {min_lat}))"
    )


def _gbif_params(taxon: str, query: HarvestQuery, *, limit: int, offset: int, country: Optional[str] = None) -> Dict[str, Any]:
    params: Dict[str, Any] = {
        "basisOfRecord": "PRESERVED_SPECIMEN",
        "scientificName": taxon,
        "limit": limit,
        "offset": offset,
    }
    if query.require_image:
        params["mediaType"] = "StillImage"
    if country:
        params["country"] = country.upper()
    else:
        scope_def = resolve_geographic_scope_def(query.geographic_scope)
        if len(scope_def.gbif_continents) == 1:
            params["continent"] = scope_def.gbif_continents[0]
        if query.bbox is None and len(scope_def.lonlat_boxes) == 1 and scope_def.scope_id != "global":
            params["geometry"] = _bbox_to_wkt(scope_def.lonlat_boxes[0])
    if query.states_provinces and len(query.states_provinces) == 1:
        params["stateProvince"] = query.states_provinces[0]
    if query.bbox is not None:
        params["geometry"] = _bbox_to_wkt(query.bbox)
    return params


def estimate_gbif_count(query: HarvestQuery, *, http_fn: Optional[Callable[..., Any]] = None) -> int:
    total = 0
    countries = query.countries or [None]
    for tx in query.taxa[:12]:
        for cc in countries[:8]:
            url = f"{GBIF_OCC_SEARCH_URL}?{_uparse.urlencode(_gbif_params(tx, query, limit=0, offset=0, country=cc))}"
            payload = connector_http_json(url, http_fn=http_fn)
            if isinstance(payload, Mapping):
                total += int(payload.get("count") or 0)
    return total


def fetch_gbif_occurrences(
    query: HarvestQuery,
    *,
    http_fn: Optional[Callable[..., Any]] = None,
    vault: Optional[CredentialVault] = None,
) -> ConnectorResult:
    """Query keyless GBIF Occurrence Search API v1 (and optionally request an authenticated DOI download)."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    countries = query.countries or [None]
    per_tx_cap = max(1, int(query.max_records_per_taxon))
    err_msg = ""

    for tx in query.taxa:
        tx_collected = 0
        for cc in countries:
            offset = 0
            while tx_collected < per_tx_cap and offset < 100_000:
                page_lim = min(300, per_tx_cap - tx_collected)
                url = f"{GBIF_OCC_SEARCH_URL}?{_uparse.urlencode(_gbif_params(tx, query, limit=page_lim, offset=offset, country=cc))}"
                try:
                    payload = connector_http_json(url, http_fn=http_fn)
                except Exception as exc:
                    err_msg = f"GBIF query error: {type(exc).__name__}"
                    break
                if not isinstance(payload, Mapping):
                    break
                if offset == 0:
                    total_avail += int(payload.get("count") or 0)
                batch = payload.get("results") or []
                if not isinstance(batch, list) or not batch:
                    break
                for item in batch:
                    if not isinstance(item, Mapping):
                        continue
                    media_urls = [
                        clean_str(m.get("identifier"))
                        for m in (item.get("media") or [])
                        if isinstance(m, Mapping) and clean_str(m.get("identifier"))
                    ]
                    if query.require_image and not media_urls:
                        continue
                    records.append(
                        normalize_portal_record(
                            portal_id="gbif",
                            portal_label="GBIF",
                            record_key=str(item.get("key") or ""),
                            scientific_name=clean_str(item.get("scientificName") or item.get("species") or tx),
                            accepted_name=clean_str(item.get("acceptedScientificName") or item.get("species")),
                            genus=clean_str(item.get("genus")),
                            catalog_number=clean_str(item.get("catalogNumber")),
                            institution_code=clean_str(item.get("institutionCode") or item.get("collectionCode")),
                            occurrence_id=clean_str(item.get("occurrenceID")),
                            persistent_pid=clean_str(item.get("occurrenceID")),
                            basis_of_record=clean_str(item.get("basisOfRecord") or "PRESERVED_SPECIMEN"),
                            type_status=clean_str(item.get("typeStatus")),
                            recorded_by=clean_str(item.get("recordedBy")),
                            record_number=clean_str(item.get("recordNumber")),
                            identified_by=clean_str(item.get("identifiedBy")),
                            date_identified=clean_str(item.get("dateIdentified")),
                            country=clean_str(item.get("country")),
                            country_code=clean_str(item.get("countryCode")),
                            state_province=clean_str(item.get("stateProvince")),
                            county=clean_str(item.get("county")),
                            locality=clean_str(item.get("locality") or item.get("verbatimLocality")),
                            habitat=clean_str(item.get("habitat")),
                            lat=item.get("decimalLatitude"),
                            lon=item.get("decimalLongitude"),
                            uncertainty_m=item.get("coordinateUncertaintyInMeters"),
                            event_date=clean_str(item.get("eventDate")),
                            year=item.get("year"),
                            month=item.get("month"),
                            day=item.get("day"),
                            media_urls=media_urls,
                            issues=item.get("issues") or (),
                        )
                    )
                    tx_collected += 1
                    if tx_collected >= per_tx_cap:
                        break
                if payload.get("endOfRecords") or len(batch) < page_lim:
                    break
                offset += len(batch)

    dl_doi, dl_key, needs_key = "", "", False
    if query.request_gbif_doi:
        doi_res = request_gbif_async_download_doi(query, vault=vault, http_fn=http_fn)
        dl_doi = doi_res.get("doi", "")
        dl_key = doi_res.get("download_key", "")
        needs_key = bool(doi_res.get("needs_api_key", False))

    return ConnectorResult(
        portal_id="gbif",
        portal_label="GBIF",
        records=records,
        total_available=max(total_avail, len(records)),
        needs_api_key=needs_key,
        error=err_msg,
        download_doi=dl_doi,
        download_key=dl_key,
        elapsed_s=time.monotonic() - t0,
    )


def request_gbif_async_download_doi(
    query: HarvestQuery,
    *,
    vault: Optional[CredentialVault] = None,
    http_fn: Optional[Callable[..., Any]] = None,
) -> Dict[str, Any]:
    """Request an official citable GBIF occurrence download DOI when user credentials are configured."""
    v = vault or get_default_vault()
    creds, _ = v.get_secret_record("gbif_downloads")
    if not creds.get("username") or not creds.get("password"):
        return {"ok": False, "needs_api_key": True, "download_key": "", "doi": ""}
    preds: List[Dict[str, Any]] = [
        {"type": "equals", "key": "BASIS_OF_RECORD", "value": "PRESERVED_SPECIMEN"},
    ]
    if query.taxa:
        preds.append({"type": "in", "key": "SCIENTIFIC_NAME", "values": list(query.taxa[:200])})
    if query.countries:
        preds.append({"type": "in", "key": "COUNTRY", "values": [c.upper() for c in query.countries]})
    if query.require_image:
        preds.append({"type": "equals", "key": "MEDIA_TYPE", "value": "StillImage"})
    body: Dict[str, Any] = {
        "creator": creds["username"],
        "notificationAddresses": [creds["email"]] if creds.get("email") else [],
        "sendNotification": bool(creds.get("email")),
        "format": "DWCA",
        "predicate": {"type": "and", "predicates": preds},
    }
    tok = base64.b64encode(f"{creds['username']}:{creds['password']}".encode("utf-8")).decode("ascii")
    try:
        resp = connector_http_json(
            GBIF_DOWNLOAD_REQ_URL,
            method="POST",
            post_body=body,
            headers={"Authorization": f"Basic {tok}"},
            http_fn=http_fn,
        )
        dl_key = clean_str(resp.get("key") if isinstance(resp, Mapping) else resp)
        doi = clean_str(resp.get("doi") if isinstance(resp, Mapping) else "")
        if dl_key and not doi:
            meta = connector_http_json(f"https://api.gbif.org/v1/occurrence/download/{_uparse.quote(dl_key)}", http_fn=http_fn)
            if isinstance(meta, Mapping):
                doi = clean_str(meta.get("doi"))
        return {"ok": bool(dl_key), "needs_api_key": False, "download_key": dl_key, "doi": doi}
    except Exception as exc:
        return {"ok": False, "needs_api_key": False, "download_key": "", "doi": "", "error": str(exc)}


def _build_idigbio_rq(taxon: str, query: HarvestQuery) -> Dict[str, Any]:
    parts = clean_str(taxon).split()
    rq: Dict[str, Any] = {"basisofrecord": "preservedspecimen"}
    if len(parts) == 1:
        rq["genus"] = parts[0].lower()
    else:
        rq["scientificname"] = clean_str(taxon).lower()
    if query.require_image:
        rq["hasImage"] = True
    if query.countries:
        rq["countrycode"] = [c.lower() for c in query.countries]
    if query.bbox is not None:
        min_lon, min_lat, max_lon, max_lat = query.bbox
        rq["geopoint"] = {
            "type": "geo_bounding_box",
            "top_left": {"lat": max_lat, "lon": min_lon},
            "bottom_right": {"lat": min_lat, "lon": max_lon},
        }
    return rq


def estimate_idigbio_count(query: HarvestQuery, *, http_fn: Optional[Callable[..., Any]] = None) -> int:
    total = 0
    for tx in query.taxa[:12]:
        payload = connector_http_json(
            IDIGBIO_RECORDS_URL,
            method="POST",
            post_body={"rq": _build_idigbio_rq(tx, query), "limit": 0},
            http_fn=http_fn,
        )
        if isinstance(payload, Mapping):
            total += int(payload.get("itemCount") or 0)
    return total


def fetch_idigbio_occurrences(query: HarvestQuery, *, http_fn: Optional[Callable[..., Any]] = None) -> ConnectorResult:
    """Query keyless iDigBio Search API v2 and synthesize direct full-resolution media URLs."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))

    for tx in query.taxa:
        offset = 0
        tx_n = 0
        rq = _build_idigbio_rq(tx, query)
        while tx_n < per_tx_cap:
            lim = min(500, per_tx_cap - tx_n)
            try:
                payload = connector_http_json(
                    IDIGBIO_RECORDS_URL,
                    method="POST",
                    post_body={"rq": rq, "limit": lim, "offset": offset},
                    http_fn=http_fn,
                )
            except Exception as exc:
                err_msg = f"iDigBio query error: {type(exc).__name__}"
                break
            if not isinstance(payload, Mapping):
                break
            if offset == 0:
                total_avail += int(payload.get("itemCount") or 0)
            items = payload.get("items") or []
            if not isinstance(items, list) or not items:
                break
            for it in items:
                if not isinstance(it, Mapping):
                    continue
                idx = it.get("indexTerms") if isinstance(it.get("indexTerms"), Mapping) else {}
                data = it.get("data") if isinstance(it.get("data"), Mapping) else {}
                geo = idx.get("geopoint") if isinstance(idx.get("geopoint"), Mapping) else {}
                media_urls: List[str] = []
                for acc_uri in (data.get("ac:accessURI"), data.get("dwc:associatedMedia")):
                    s_u = clean_str(acc_uri)
                    if s_u.startswith(("http://", "https://")):
                        media_urls.append(s_u)
                for m_uuid in idx.get("mediarecords") or ():
                    mu = clean_str(m_uuid)
                    if mu:
                        media_urls.append(f"{IDIGBIO_MEDIA_BASE}/{mu}?size=fullsize")
                if query.require_image and not media_urls:
                    continue
                records.append(
                    normalize_portal_record(
                        portal_id="idigbio",
                        portal_label="iDigBio",
                        record_key=clean_str(it.get("uuid")),
                        scientific_name=clean_str(data.get("dwc:scientificName") or idx.get("scientificname") or tx),
                        genus=clean_str(data.get("dwc:genus") or idx.get("genus")),
                        catalog_number=clean_str(data.get("dwc:catalogNumber") or idx.get("catalognumber")),
                        institution_code=clean_str(data.get("dwc:institutionCode") or idx.get("institutioncode")),
                        occurrence_id=clean_str(data.get("dwc:occurrenceID") or idx.get("occurrenceid")),
                        type_status=clean_str(data.get("dwc:typeStatus") or idx.get("typestatus")),
                        recorded_by=clean_str(data.get("dwc:recordedBy") or idx.get("collector")),
                        record_number=clean_str(data.get("dwc:recordNumber") or idx.get("recordnumber")),
                        identified_by=clean_str(data.get("dwc:identifiedBy")),
                        date_identified=clean_str(data.get("dwc:dateIdentified")),
                        country=clean_str(data.get("dwc:country") or idx.get("country")),
                        country_code=clean_str(data.get("dwc:countryCode") or idx.get("countrycode")),
                        state_province=clean_str(data.get("dwc:stateProvince") or idx.get("stateprovince")),
                        county=clean_str(data.get("dwc:county") or idx.get("county")),
                        locality=clean_str(data.get("dwc:locality") or idx.get("locality")),
                        habitat=clean_str(data.get("dwc:habitat")),
                        lat=geo.get("lat") if geo else data.get("dwc:decimalLatitude"),
                        lon=geo.get("lon") if geo else data.get("dwc:decimalLongitude"),
                        uncertainty_m=data.get("dwc:coordinateUncertaintyInMeters") or idx.get("coordinateuncertainty"),
                        event_date=clean_str(data.get("dwc:eventDate") or idx.get("datecollected")),
                        media_urls=media_urls,
                    )
                )
                tx_n += 1
                if tx_n >= per_tx_cap:
                    break
            if len(items) < lim:
                break
            offset += len(items)

    return ConnectorResult(
        portal_id="idigbio",
        portal_label="iDigBio",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )


def _resolve_biocache_targets(query: HarvestQuery, extra_urls: Sequence[Tuple[str, str]] = ()) -> List[Tuple[str, str]]:
    preset_by_id = {p["id"]: (p["name"], p["base_url"]) for p in LIVING_ATLAS_PRESETS}
    ids = query.living_atlas_ids or ["avh"]
    out: List[Tuple[str, str]] = []
    for aid in ids:
        if aid in preset_by_id:
            out.append(preset_by_id[aid])
    out.extend(extra_urls)
    return out or [("AVH / ALA", "https://biocache-ws.ala.org.au/ws")]


def estimate_biocache_count(
    query: HarvestQuery,
    *,
    http_fn: Optional[Callable[..., Any]] = None,
    extra_urls: Sequence[Tuple[str, str]] = (),
) -> int:
    total = 0
    for _lbl, base_url in _resolve_biocache_targets(query, extra_urls=extra_urls)[:4]:
        for tx in query.taxa[:10]:
            params = [("q", f'taxa:"{tx}"'), ("fq", "basis_of_record:PreservedSpecimen"), ("pageSize", "0")]
            if query.require_image:
                params.append(("fq", "multimedia:Image"))
            url = f"{base_url.rstrip('/')}/occurrences/search?{_uparse.urlencode(params)}"
            payload = connector_http_json(url, http_fn=http_fn)
            if isinstance(payload, Mapping):
                total += int(payload.get("totalRecords") or 0)
    return total


def fetch_biocache_occurrences(
    query: HarvestQuery,
    *,
    http_fn: Optional[Callable[..., Any]] = None,
    vault: Optional[CredentialVault] = None,
    extra_urls: Sequence[Tuple[str, str]] = (),
) -> ConnectorResult:
    """Query keyless ALA/AVH and national Living Atlases Biocache web services."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))
    v = vault or get_default_vault()
    jwt_tok = v.get_api_key("ala_jwt")
    hdrs = {"Authorization": f"Bearer {jwt_tok}"} if jwt_tok else None

    for lbl, base_url in _resolve_biocache_targets(query, extra_urls=extra_urls):
        for tx in query.taxa:
            start_idx = 0
            tx_n = 0
            while tx_n < per_tx_cap:
                ps = min(200, per_tx_cap - tx_n)
                params: List[Tuple[str, str]] = [
                    ("q", f'taxa:"{tx}"'),
                    ("fq", "basis_of_record:PreservedSpecimen"),
                    ("pageSize", str(ps)),
                    ("startIndex", str(start_idx)),
                ]
                if query.require_image:
                    params.append(("fq", "multimedia:Image"))
                if query.countries:
                    c_expr = " OR ".join(f'countryCode:"{c.upper()}"' for c in query.countries)
                    params.append(("fq", f"({c_expr})"))
                url = f"{base_url.rstrip('/')}/occurrences/search?{_uparse.urlencode(params)}"
                try:
                    payload = connector_http_json(url, headers=hdrs, http_fn=http_fn)
                except Exception as exc:
                    err_msg = f"Biocache ({lbl}) error: {type(exc).__name__}"
                    break
                if not isinstance(payload, Mapping):
                    break
                if start_idx == 0:
                    total_avail += int(payload.get("totalRecords") or 0)
                occs = payload.get("occurrences") or []
                if not isinstance(occs, list) or not occs:
                    break
                for item in occs:
                    if not isinstance(item, Mapping):
                        continue
                    imgs: List[str] = []
                    for fld in ("largeImageUrl", "imageUrl", "thumbnailUrl"):
                        u = clean_str(item.get(fld))
                        if u.startswith(("http://", "https://")):
                            imgs.append(u)
                    for u in item.get("images") or ():
                        us = clean_str(u)
                        if us.startswith(("http://", "https://")):
                            imgs.append(us)
                    if query.require_image and not imgs:
                        continue
                    records.append(
                        normalize_portal_record(
                            portal_id="avh_ala",
                            portal_label=lbl,
                            record_key=clean_str(item.get("uuid")),
                            scientific_name=clean_str(item.get("scientificName") or item.get("raw_scientificName") or tx),
                            genus=clean_str(item.get("genus")),
                            catalog_number=clean_str(item.get("catalogNumber") or item.get("raw_catalogNumber")),
                            institution_code=clean_str(item.get("institutionCode") or item.get("institutionName") or "AVH"),
                            occurrence_id=clean_str(item.get("occurrenceID") or item.get("uuid")),
                            type_status=clean_str(item.get("typeStatus")),
                            recorded_by=clean_str(item.get("collector") or item.get("recordedBy")),
                            record_number=clean_str(item.get("recordNumber")),
                            identified_by=clean_str(item.get("identifiedBy")),
                            country=clean_str(item.get("country")),
                            country_code=clean_str(item.get("countryCode")),
                            state_province=clean_str(item.get("stateProvince")),
                            county=clean_str(item.get("county")),
                            locality=clean_str(item.get("locality")),
                            habitat=clean_str(item.get("habitat")),
                            lat=item.get("decimalLatitude"),
                            lon=item.get("decimalLongitude"),
                            uncertainty_m=item.get("coordinateUncertaintyInMeters"),
                            event_date=clean_str(item.get("eventDate")),
                            year=item.get("year"),
                            month=item.get("month"),
                            media_urls=imgs,
                        )
                    )
                    tx_n += 1
                    if tx_n >= per_tx_cap:
                        break
                if len(occs) < ps:
                    break
                start_idx += len(occs)

    return ConnectorResult(
        portal_id="avh_ala",
        portal_label="AVH / Living Atlases",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )
