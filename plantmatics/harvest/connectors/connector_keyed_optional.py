"""Tier-2 optional free API-key connectors: speciesLink / CRIA (Brazil) and Tropicos (MO Herbarium)."""

from __future__ import annotations

import time
from typing import Any, Callable, Dict, List, Mapping, Optional
from urllib import parse as _uparse

from plantmatics.core.security.credential_vault import CredentialVault, get_default_vault
from plantmatics.harvest.connectors.connector_base import (
    ConnectorResult,
    HarvestQuery,
    clean_str,
    connector_http_json,
    normalize_portal_record,
)

SPECIESLINK_SEARCH_URL = "https://specieslink.net/ws/1.0/search"
TROPICOS_NAME_SEARCH_URL = "https://services.tropicos.org/Name/Search"
TROPICOS_SPECIMENS_URL = "https://services.tropicos.org/Name/{name_id}/Specimens"


def fetch_specieslink_occurrences(
    query: HarvestQuery,
    *,
    vault: Optional[CredentialVault] = None,
    http_fn: Optional[Callable[..., Any]] = None,
) -> ConnectorResult:
    """Query speciesLink CRIA v1 (Brazil & South America) using user's optional free API key."""
    t0 = time.monotonic()
    v = vault or get_default_vault()
    api_key = v.get_api_key("specieslink")
    if not api_key:
        return ConnectorResult(
            portal_id="specieslink",
            portal_label="speciesLink (CRIA)",
            needs_api_key=True,
            error="Free speciesLink API key not configured. Add it in Settings -> Portals & API Keys.",
            elapsed_s=time.monotonic() - t0,
        )

    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))

    for tx in query.taxa:
        params: Dict[str, Any] = {
            "scientificname": tx,
            "limit": min(500, per_tx_cap),
            "apikey": api_key,
        }
        if query.require_image:
            params["images"] = "yes"
        if query.countries and len(query.countries) == 1:
            params["country"] = query.countries[0]
        url = f"{SPECIESLINK_SEARCH_URL}?{_uparse.urlencode(params)}"
        try:
            payload = connector_http_json(url, http_fn=http_fn)
        except Exception as exc:
            err_msg = f"speciesLink error: {type(exc).__name__}"
            continue
        if not isinstance(payload, Mapping):
            continue
        total_avail += int(payload.get("numberMatched") or 0)
        features = payload.get("features") or []
        for feat in features[:per_tx_cap]:
            if not isinstance(feat, Mapping):
                continue
            props = feat.get("properties") if isinstance(feat.get("properties"), Mapping) else feat
            geom = feat.get("geometry") if isinstance(feat.get("geometry"), Mapping) else {}
            coords = geom.get("coordinates") if isinstance(geom.get("coordinates"), list) else []
            lon_v = coords[0] if len(coords) >= 2 else props.get("decimallongitude")
            lat_v = coords[1] if len(coords) >= 2 else props.get("decimallatitude")
            imgs: List[str] = []
            for img_field in ("imageurl", "associatedmedia", "images"):
                val = props.get(img_field)
                if isinstance(val, list):
                    for item in val:
                        u = clean_str(item.get("url") if isinstance(item, Mapping) else item)
                        if u.startswith(("http://", "https://")):
                            imgs.append(u)
                elif isinstance(val, str):
                    for tok in val.split("|"):
                        u = clean_str(tok)
                        if u.startswith(("http://", "https://")):
                            imgs.append(u)
            if query.require_image and not imgs:
                continue
            records.append(
                normalize_portal_record(
                    portal_id="specieslink",
                    portal_label="speciesLink (CRIA)",
                    record_key=clean_str(props.get("barcode") or props.get("catalognumber") or feat.get("id")),
                    scientific_name=clean_str(props.get("scientificname") or tx),
                    genus=clean_str(props.get("genus")),
                    catalog_number=clean_str(props.get("catalognumber") or props.get("barcode")),
                    institution_code=clean_str(props.get("institutioncode") or props.get("collectioncode") or "CRIA"),
                    occurrence_id=clean_str(props.get("occurrenceid") or props.get("barcode")),
                    type_status=clean_str(props.get("typestatus")),
                    recorded_by=clean_str(props.get("recordedby") or props.get("collector")),
                    record_number=clean_str(props.get("recordnumber") or props.get("collectornumber")),
                    identified_by=clean_str(props.get("identifiedby")),
                    country=clean_str(props.get("country")),
                    country_code=clean_str(props.get("countrycode")),
                    state_province=clean_str(props.get("stateprovince")),
                    county=clean_str(props.get("county")),
                    locality=clean_str(props.get("locality")),
                    habitat=clean_str(props.get("habitat")),
                    lat=lat_v,
                    lon=lon_v,
                    event_date=clean_str(props.get("eventdate")),
                    year=props.get("yearcollected") or props.get("year"),
                    month=props.get("monthcollected") or props.get("month"),
                    day=props.get("daycollected") or props.get("day"),
                    media_urls=imgs,
                )
            )

    return ConnectorResult(
        portal_id="specieslink",
        portal_label="speciesLink (CRIA)",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )


def fetch_tropicos_occurrences(
    query: HarvestQuery,
    *,
    vault: Optional[CredentialVault] = None,
    http_fn: Optional[Callable[..., Any]] = None,
) -> ConnectorResult:
    """Query Missouri Botanical Garden Tropicos specimens using user's optional free API key."""
    t0 = time.monotonic()
    v = vault or get_default_vault()
    api_key = v.get_api_key("tropicos")
    if not api_key:
        return ConnectorResult(
            portal_id="tropicos",
            portal_label="Tropicos (MO)",
            needs_api_key=True,
            error="Free Tropicos API key not configured. Add it in Settings -> Portals & API Keys.",
            elapsed_s=time.monotonic() - t0,
        )

    records: List[Dict[str, Any]] = []
    total_avail = 0
    err_msg = ""
    per_tx_cap = max(1, int(query.max_records_per_taxon))

    for tx in query.taxa:
        search_url = f"{TROPICOS_NAME_SEARCH_URL}?{_uparse.urlencode({'name': tx, 'type': 'exact', 'format': 'json', 'apikey': api_key})}"
        try:
            name_hits = connector_http_json(search_url, http_fn=http_fn)
        except Exception as exc:
            err_msg = f"Tropicos name lookup error: {type(exc).__name__}"
            continue
        if not isinstance(name_hits, list) or not name_hits:
            continue
        name_id = clean_str(name_hits[0].get("NameId")) if isinstance(name_hits[0], Mapping) else ""
        if not name_id:
            continue
        spec_url = f"{TROPICOS_SPECIMENS_URL.format(name_id=_uparse.quote(name_id))}?{_uparse.urlencode({'format': 'json', 'apikey': api_key})}"
        try:
            spec_hits = connector_http_json(spec_url, http_fn=http_fn)
        except Exception as exc:
            err_msg = f"Tropicos specimen error: {type(exc).__name__}"
            continue
        if not isinstance(spec_hits, list):
            continue
        total_avail += len(spec_hits)
        for sp in spec_hits[:per_tx_cap]:
            if not isinstance(sp, Mapping) or "Error" in sp:
                continue
            imgs: List[str] = []
            for k in ("ImageUrl", "DetailJpgUrl", "ThumbnailUrl"):
                u = clean_str(sp.get(k))
                if u.startswith(("http://", "https://")):
                    imgs.append(u)
            if query.require_image and not imgs:
                continue
            records.append(
                normalize_portal_record(
                    portal_id="tropicos",
                    portal_label="Tropicos (MO)",
                    record_key=clean_str(sp.get("SpecimenId") or sp.get("Barcode")),
                    scientific_name=clean_str(sp.get("ScientificName") or tx),
                    catalog_number=clean_str(sp.get("Barcode") or sp.get("SpecimenId")),
                    institution_code=clean_str(sp.get("InstitutionCode") or "MO"),
                    occurrence_id=clean_str(sp.get("SpecimenUrl") or sp.get("SpecimenId")),
                    type_status=clean_str(sp.get("TypeStatus")),
                    recorded_by=clean_str(sp.get("CollectorString") or sp.get("Collector")),
                    record_number=clean_str(sp.get("CollectionNumber")),
                    identified_by=clean_str(sp.get("Determiner")),
                    country=clean_str(sp.get("CountryName")),
                    state_province=clean_str(sp.get("UpperName")),
                    locality=clean_str(sp.get("Locality") or sp.get("ShortLocality")),
                    lat=sp.get("Latitude"),
                    lon=sp.get("Longitude"),
                    event_date=clean_str(sp.get("CollectionDateDisplay")),
                    media_urls=imgs,
                )
            )

    return ConnectorResult(
        portal_id="tropicos",
        portal_label="Tropicos (MO)",
        records=records,
        total_available=max(total_avail, len(records)),
        error=err_msg,
        elapsed_s=time.monotonic() - t0,
    )
