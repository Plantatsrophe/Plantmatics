"""Tier-1 keyless regional & institutional connectors: Symbiota v2, Naturalis NBA v2, DiSSCo, JACQ, Reflora/MNHN."""

from __future__ import annotations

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
from plantmatics.harvest.connectors.portal_registry import SYMBIOTA_PORTAL_PRESETS

NATURALIS_QUERY_URL = "https://api.biodiversitydata.nl/v2/specimen/query"
DISSCO_SEARCH_URL = "https://disscover.dissco.eu/api/digital-specimen/v1/searchTermValue"
JACQ_SEARCH_URL = "https://services.jacq.org/jacq-services/rest/objects/search"
GBIF_SEARCH_URL = "https://api.gbif.org/v1/occurrence/search"


def _resolve_symbiota_targets(query: HarvestQuery, extra_urls: Sequence[Tuple[str, str]] = ()) -> List[Tuple[str, str]]:
    by_id = {p["id"]: (p["name"], p["base_url"]) for p in SYMBIOTA_PORTAL_PRESETS}
    ids = query.symbiota_portals or ["sernec", "seinet"]
    out = [by_id[pid] for pid in ids if pid in by_id]
    out.extend(extra_urls)
    return out or [("SERNEC", "https://sernecportal.org/portal")]


def fetch_symbiota_occurrences(
    query: HarvestQuery,
    *,
    http_fn: Optional[Callable[..., Any]] = None,
    vault: Optional[CredentialVault] = None,
    extra_urls: Sequence[Tuple[str, str]] = (),
) -> ConnectorResult:
    """Query public Symbiota REST API v2 endpoints across regional consortia or custom user URLs."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))
    v = vault or get_default_vault()
    bearer = v.get_api_key("symbiota_token")
    hdrs = {"Authorization": f"Bearer {bearer}"} if bearer else None

    for lbl, base_url in _resolve_symbiota_targets(query, extra_urls=extra_urls):
        for tx in query.taxa:
            offset = 0
            tx_n = 0
            while tx_n < per_tx_cap:
                lim = min(200, per_tx_cap - tx_n)
                params: Dict[str, Any] = {"sciname": tx, "limit": lim, "offset": offset}
                if query.require_image:
                    params["hasImage"] = 1
                if query.countries and len(query.countries) == 1:
                    params["country"] = query.countries[0]
                url = f"{base_url.rstrip('/')}/api/v2/occurrence?{_uparse.urlencode(params)}"
                try:
                    payload = connector_http_json(url, headers=hdrs, http_fn=http_fn)
                except Exception as exc:
                    err_msg = f"Symbiota ({lbl}) error: {type(exc).__name__}"
                    break
                rows = (
                    payload.get("results") or payload.get("data") or []
                    if isinstance(payload, Mapping)
                    else (payload if isinstance(payload, list) else [])
                )
                if isinstance(payload, Mapping) and offset == 0:
                    total_avail += int(payload.get("count") or len(rows))
                if not rows:
                    break
                for item in rows:
                    if not isinstance(item, Mapping):
                        continue
                    imgs: List[str] = []
                    for m in item.get("media") or item.get("images") or ():
                        if isinstance(m, Mapping):
                            for k in ("originalUrl", "url", "accessURI", "identifier"):
                                u = clean_str(m.get(k))
                                if u.startswith(("http://", "https://")):
                                    imgs.append(u)
                                    break
                        elif isinstance(m, str) and m.startswith(("http://", "https://")):
                            imgs.append(m)
                    for k in ("originalUrl", "url", "accessURI"):
                        u = clean_str(item.get(k))
                        if u.startswith(("http://", "https://")):
                            imgs.append(u)
                    if query.require_image and not imgs:
                        continue
                    records.append(
                        normalize_portal_record(
                            portal_id="symbiota",
                            portal_label=f"Symbiota:{lbl}",
                            record_key=clean_str(item.get("occid") or item.get("id")),
                            scientific_name=clean_str(item.get("sciname") or item.get("scientificName") or tx),
                            catalog_number=clean_str(item.get("catalogNumber")),
                            institution_code=clean_str(item.get("institutionCode") or item.get("collectionCode") or lbl),
                            occurrence_id=clean_str(item.get("occurrenceID") or item.get("recordID")),
                            type_status=clean_str(item.get("typeStatus")),
                            recorded_by=clean_str(item.get("recordedBy")),
                            record_number=clean_str(item.get("recordNumber")),
                            identified_by=clean_str(item.get("identifiedBy")),
                            date_identified=clean_str(item.get("dateIdentified")),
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
                            day=item.get("day"),
                            media_urls=imgs,
                            is_sensitive_locality=bool(int(item.get("localitySecurity") or 0) > 0),
                        )
                    )
                    tx_n += 1
                    if tx_n >= per_tx_cap:
                        break
                if len(rows) < lim:
                    break
                offset += len(rows)

    return ConnectorResult(
        portal_id="symbiota",
        portal_label="Symbiota Networks",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )


def fetch_naturalis_occurrences(query: HarvestQuery, *, http_fn: Optional[Callable[..., Any]] = None) -> ConnectorResult:
    """Query keyless Naturalis BioPortal NBA v2 (`L`, `WAG`, `U`, `AMD` — Malesia, Africa, Suriname, Europe)."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))

    for tx in query.taxa:
        offset = 0
        tx_n = 0
        while tx_n < per_tx_cap:
            sz = min(200, per_tx_cap - tx_n)
            params = {
                "identifications.scientificName.fullScientificName": tx,
                "collectionType": "Botany",
                "_size": sz,
                "_from": offset,
            }
            url = f"{NATURALIS_QUERY_URL}?{_uparse.urlencode(params)}"
            try:
                payload = connector_http_json(url, http_fn=http_fn)
            except Exception as exc:
                err_msg = f"Naturalis NBA v2 error: {type(exc).__name__}"
                break
            if not isinstance(payload, Mapping):
                break
            if offset == 0:
                total_avail += int(payload.get("totalSize") or 0)
            hits = payload.get("resultSet") or []
            if not isinstance(hits, list) or not hits:
                break
            for hit in hits:
                item = hit.get("item") if isinstance(hit, Mapping) and isinstance(hit.get("item"), Mapping) else hit
                if not isinstance(item, Mapping):
                    continue
                mm = [
                    clean_str(m.get("accessUri") if isinstance(m, Mapping) else m)
                    for m in (item.get("associatedMultiMediaUris") or ())
                ]
                mm = [u for u in mm if u.startswith(("http://", "https://"))]
                if query.require_image and not mm:
                    continue
                ge = item.get("gatheringEvent") if isinstance(item.get("gatheringEvent"), Mapping) else {}
                coords = (ge.get("siteCoordinates") or [{}])[0] if isinstance(ge.get("siteCoordinates"), list) and ge.get("siteCoordinates") else {}
                idents = item.get("identifications") or []
                id0 = idents[0] if isinstance(idents, list) and idents and isinstance(idents[0], Mapping) else {}
                sci_obj = id0.get("scientificName") if isinstance(id0.get("scientificName"), Mapping) else {}
                collectors = ge.get("gatheringPersons") or []
                coll_str = ", ".join(clean_str(c.get("fullName")) for c in collectors if isinstance(c, Mapping) and clean_str(c.get("fullName")))
                records.append(
                    normalize_portal_record(
                        portal_id="naturalis",
                        portal_label="Naturalis (L/WAG/U)",
                        record_key=clean_str(item.get("id") or item.get("unitID")),
                        scientific_name=clean_str(sci_obj.get("fullScientificName") or tx),
                        genus=clean_str(sci_obj.get("genusOrMonomial")),
                        catalog_number=clean_str(item.get("unitID") or item.get("sourceSystemId")),
                        institution_code=clean_str(item.get("sourceInstitutionID") or "L"),
                        occurrence_id=clean_str(item.get("recordURI") or item.get("id")),
                        persistent_pid=clean_str(item.get("recordURI")),
                        type_status=clean_str(id0.get("typeStatus")),
                        recorded_by=coll_str,
                        record_number=clean_str(item.get("collectorsFieldNumber")),
                        country=clean_str(ge.get("country")),
                        state_province=clean_str(ge.get("provinceState")),
                        locality=clean_str(ge.get("localityText") or ge.get("locality")),
                        lat=coords.get("latitudeDecimal") if isinstance(coords, Mapping) else None,
                        lon=coords.get("longitudeDecimal") if isinstance(coords, Mapping) else None,
                        event_date=clean_str(ge.get("dateTimeBegin")),
                        media_urls=mm,
                    )
                )
                tx_n += 1
                if tx_n >= per_tx_cap:
                    break
            if len(hits) < sz:
                break
            offset += len(hits)

    return ConnectorResult(
        portal_id="naturalis",
        portal_label="Naturalis BioPortal",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )


def fetch_dissco_occurrences(query: HarvestQuery, *, http_fn: Optional[Callable[..., Any]] = None) -> ConnectorResult:
    """Query keyless DiSSCo OpenDS Digital Specimen API across European CETAF collections."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))

    for tx in query.taxa:
        url = f"{DISSCO_SEARCH_URL}?{_uparse.urlencode({'scientificName': tx, 'pageSize': min(100, per_tx_cap), 'pageNumber': 1})}"
        try:
            payload = connector_http_json(url, http_fn=http_fn)
        except Exception as exc:
            err_msg = f"DiSSCo OpenDS error: {type(exc).__name__}"
            continue
        rows = (
            payload.get("data") or payload.get("items") or []
            if isinstance(payload, Mapping)
            else (payload if isinstance(payload, list) else [])
        )
        if isinstance(payload, Mapping):
            meta = payload.get("meta") if isinstance(payload.get("meta"), Mapping) else {}
            total_avail += int(meta.get("totalRecords") or len(rows))
        for raw in rows[:per_tx_cap]:
            if not isinstance(raw, Mapping):
                continue
            attrs = raw.get("attributes") if isinstance(raw.get("attributes"), Mapping) else raw
            ods = attrs.get("ods:hasEvents") or []
            ev0 = ods[0] if isinstance(ods, list) and ods and isinstance(ods[0], Mapping) else {}
            loc_obj = ev0.get("ods:hasLocation") if isinstance(ev0.get("ods:hasLocation"), Mapping) else {}
            geo_obj = loc_obj.get("ods:hasGeoreference") if isinstance(loc_obj.get("ods:hasGeoreference"), Mapping) else {}
            media_urls: List[str] = []
            iiif_url = ""
            for m in attrs.get("ods:hasMedia") or attrs.get("media") or ():
                if isinstance(m, Mapping):
                    u = clean_str(m.get("ac:accessURI") or m.get("identifier") or m.get("url"))
                    if "manifest" in u.lower():
                        iiif_url = iiif_url or u
                    elif u.startswith(("http://", "https://")):
                        media_urls.append(u)
            if query.require_image and not media_urls and not iiif_url:
                continue
            pid = clean_str(raw.get("id") or attrs.get("dcterms:identifier") or attrs.get("ods:id"))
            records.append(
                normalize_portal_record(
                    portal_id="dissco",
                    portal_label="DiSSCo",
                    record_key=pid,
                    scientific_name=clean_str(attrs.get("ods:specimenName") or attrs.get("dwc:scientificName") or tx),
                    catalog_number=clean_str(attrs.get("ods:normalisedPhysicalSpecimenID") or attrs.get("dwc:catalogNumber") or pid),
                    institution_code=clean_str(attrs.get("ods:organisationCode") or attrs.get("dwc:institutionCode") or "DISSCO"),
                    occurrence_id=pid,
                    persistent_pid=pid,
                    type_status=clean_str(attrs.get("dwc:typeStatus")),
                    country=clean_str(loc_obj.get("dwc:country") or attrs.get("dwc:country")),
                    country_code=clean_str(loc_obj.get("dwc:countryCode") or attrs.get("dwc:countryCode")),
                    locality=clean_str(loc_obj.get("dwc:locality") or attrs.get("dwc:locality")),
                    lat=geo_obj.get("dwc:decimalLatitude") or attrs.get("dwc:decimalLatitude"),
                    lon=geo_obj.get("dwc:decimalLongitude") or attrs.get("dwc:decimalLongitude"),
                    event_date=clean_str(ev0.get("dwc:eventDate") or attrs.get("dwc:eventDate")),
                    media_urls=media_urls,
                    iiif_manifest_url=iiif_url,
                )
            )

    return ConnectorResult(
        portal_id="dissco",
        portal_label="DiSSCo OpenDS",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )


def fetch_jacq_occurrences(query: HarvestQuery, *, http_fn: Optional[Callable[..., Any]] = None) -> ConnectorResult:
    """Query keyless JACQ Virtual Herbaria REST API (WU, W, B, GZU, HAL, JE, LZ, PI)."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))

    for tx in query.taxa:
        url = f"{JACQ_SEARCH_URL}?{_uparse.urlencode({'sciname': tx, 'withImages': 1 if query.require_image else 0})}"
        try:
            payload = connector_http_json(url, http_fn=http_fn)
        except Exception as exc:
            err_msg = f"JACQ REST error: {type(exc).__name__}"
            continue
        rows = (
            payload.get("result") or payload.get("results") or []
            if isinstance(payload, Mapping)
            else (payload if isinstance(payload, list) else [])
        )
        total_avail += len(rows)
        for item in rows[:per_tx_cap]:
            if not isinstance(item, Mapping):
                continue
            iiif_m = clean_str(item.get("iiifManifest") or item.get("manifest"))
            img_u = clean_str(item.get("imageUrl") or item.get("image") or item.get("iiifImage"))
            media_urls = [img_u] if img_u.startswith(("http://", "https://")) else []
            if query.require_image and not media_urls and not iiif_m:
                continue
            records.append(
                normalize_portal_record(
                    portal_id="jacq",
                    portal_label="JACQ",
                    record_key=clean_str(item.get("specimenID") or item.get("id")),
                    scientific_name=clean_str(item.get("scientificName") or item.get("taxon") or tx),
                    catalog_number=clean_str(item.get("herbNumber") or item.get("catalogNumber") or item.get("specimenID")),
                    institution_code=clean_str(item.get("institutionCode") or item.get("herbarium") or "JACQ"),
                    occurrence_id=clean_str(item.get("stableIdentifier") or item.get("occurrenceID")),
                    persistent_pid=clean_str(item.get("stableIdentifier")),
                    type_status=clean_str(item.get("typeStatus") or item.get("typus")),
                    recorded_by=clean_str(item.get("collector") or item.get("recordedBy")),
                    record_number=clean_str(item.get("collectorNumber") or item.get("recordNumber")),
                    country=clean_str(item.get("country")),
                    country_code=clean_str(item.get("countryCode")),
                    locality=clean_str(item.get("locality")),
                    lat=item.get("lat") if item.get("lat") is not None else item.get("decimalLatitude"),
                    lon=item.get("lon") if item.get("lon") is not None else item.get("decimalLongitude"),
                    event_date=clean_str(item.get("collectionDate") or item.get("eventDate")),
                    media_urls=media_urls,
                    iiif_manifest_url=iiif_m,
                )
            )

    return ConnectorResult(
        portal_id="jacq",
        portal_label="JACQ Virtual Herbaria",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )


def fetch_reflora_mnhn_occurrences(query: HarvestQuery, *, http_fn: Optional[Callable[..., Any]] = None) -> ConnectorResult:
    """Query keyless open Reflora (RB) and MNHN Paris / Recolnat (P) herbarium sheets via institutional filters."""
    t0 = time.monotonic()
    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))

    for inst_code, lbl in (("RB", "Reflora (JBRJ)"), ("P", "MNHN Paris (P)")):
        for tx in query.taxa:
            params: Dict[str, Any] = {
                "basisOfRecord": "PRESERVED_SPECIMEN",
                "institutionCode": inst_code,
                "scientificName": tx,
                "limit": min(200, per_tx_cap),
            }
            if query.require_image:
                params["mediaType"] = "StillImage"
            url = f"{GBIF_SEARCH_URL}?{_uparse.urlencode(params)}"
            try:
                payload = connector_http_json(url, http_fn=http_fn)
            except Exception as exc:
                err_msg = f"{lbl} query error: {type(exc).__name__}"
                continue
            if not isinstance(payload, Mapping):
                continue
            total_avail += int(payload.get("count") or 0)
            for item in (payload.get("results") or [])[:per_tx_cap]:
                if not isinstance(item, Mapping):
                    continue
                imgs = [
                    clean_str(m.get("identifier"))
                    for m in (item.get("media") or [])
                    if isinstance(m, Mapping) and clean_str(m.get("identifier"))
                ]
                if query.require_image and not imgs:
                    continue
                records.append(
                    normalize_portal_record(
                        portal_id="reflora_mnhn",
                        portal_label=lbl,
                        record_key=str(item.get("key") or ""),
                        scientific_name=clean_str(item.get("scientificName") or tx),
                        genus=clean_str(item.get("genus")),
                        catalog_number=clean_str(item.get("catalogNumber")),
                        institution_code=clean_str(item.get("institutionCode") or inst_code),
                        occurrence_id=clean_str(item.get("occurrenceID")),
                        persistent_pid=clean_str(item.get("occurrenceID")),
                        type_status=clean_str(item.get("typeStatus")),
                        recorded_by=clean_str(item.get("recordedBy")),
                        record_number=clean_str(item.get("recordNumber")),
                        identified_by=clean_str(item.get("identifiedBy")),
                        country=clean_str(item.get("country")),
                        country_code=clean_str(item.get("countryCode")),
                        state_province=clean_str(item.get("stateProvince")),
                        locality=clean_str(item.get("locality")),
                        lat=item.get("decimalLatitude"),
                        lon=item.get("decimalLongitude"),
                        event_date=clean_str(item.get("eventDate")),
                        year=item.get("year"),
                        month=item.get("month"),
                        day=item.get("day"),
                        media_urls=imgs,
                    )
                )

    return ConnectorResult(
        portal_id="reflora_mnhn",
        portal_label="Reflora & MNHN/Recolnat",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )
