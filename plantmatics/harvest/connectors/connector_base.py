"""Shared dataclasses, HTTP helpers, and Darwin Core normalizer for global herbarium connectors."""

from __future__ import annotations

from dataclasses import dataclass, field
import json
import re
import time
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.runtime.io_utils import default_http_get, safe_finite_float, to_text

HARVESTER_USER_AGENT = "PlantmaticsHarvester/2.0 (Universal Botanical Voucher Engine; +https://github.com/Plantatsrophe/Plantmatics)"


@dataclass
class HarvestQuery:
    """Normalized query specification fanned out across global herbarium portals."""

    taxa: List[str]
    target_genus: str = ""
    target_family: str = ""
    geographic_scope: str = "global"
    countries: List[str] = field(default_factory=list)
    states_provinces: List[str] = field(default_factory=list)
    tdwg_regions: List[str] = field(default_factory=list)
    bbox: Optional[Tuple[float, float, float, float]] = None  # (min_lon, min_lat, max_lon, max_lat)
    max_records_per_taxon: int = 1000
    include_types: bool = True
    require_image: bool = True
    symbiota_portals: List[str] = field(default_factory=list)
    living_atlas_ids: List[str] = field(default_factory=list)
    request_gbif_doi: bool = False


@dataclass
class ConnectorResult:
    """Structured result bundle returned by a single digital herbarium portal connector."""

    portal_id: str
    portal_label: str
    records: List[Dict[str, Any]] = field(default_factory=list)
    total_available: int = 0
    needs_api_key: bool = False
    error: str = ""
    download_doi: str = ""
    download_key: str = ""
    elapsed_s: float = 0.0

    def to_summary_dict(self) -> Dict[str, Any]:
        return {
            "portal_id": self.portal_id,
            "portal_label": self.portal_label,
            "fetched_count": len(self.records),
            "total_available": int(self.total_available),
            "needs_api_key": bool(self.needs_api_key),
            "error": self.error,
            "download_doi": self.download_doi,
            "download_key": self.download_key,
            "elapsed_s": round(float(self.elapsed_s), 3),
        }


def clean_str(val: Any) -> str:
    if val is None or isinstance(val, bool):
        return ""
    s = re.sub(r"\s+", " ", str(val).strip())
    return "" if s.lower() in {"nan", "none", "null", "na", "n/a"} else s


def parse_opt_int(val: Any) -> Optional[int]:
    fv = safe_finite_float(val)
    return int(round(fv)) if fv is not None else None


def parse_ymd_from_event_date(event_date: str) -> Tuple[Optional[int], Optional[int], Optional[int]]:
    s = clean_str(event_date)
    if not s:
        return None, None, None
    m = re.match(r"^(\d{4})(?:-(\d{1,2})(?:-(\d{1,2}))?)?", s)
    if not m:
        return None, None, None
    yr = int(m.group(1))
    mo = int(m.group(2)) if m.group(2) and 1 <= int(m.group(2)) <= 12 else None
    dy = int(m.group(3)) if m.group(3) and 1 <= int(m.group(3)) <= 31 else None
    return yr, mo, dy


def connector_http_json(
    url: str,
    *,
    method: str = "GET",
    post_body: Optional[Mapping[str, Any]] = None,
    headers: Optional[Mapping[str, str]] = None,
    timeout: float = 25.0,
    http_fn: Optional[Callable[..., Any]] = None,
) -> Optional[Any]:
    """Execute a polite HTTP JSON request with injectable test hook."""
    req_headers: Dict[str, str] = {"Accept": "application/json"}
    if headers:
        req_headers.update({str(k): str(v) for k, v in headers.items()})
    if http_fn is not None:
        raw = http_fn(url, method=method, post_body=post_body, headers=req_headers)
        if isinstance(raw, (dict, list)):
            return raw
        txt = to_text(raw).strip() if isinstance(raw, (bytes, bytearray, str)) else ""
        return json.loads(txt) if txt else None
    data = None
    if post_body is not None:
        data = json.dumps(post_body).encode("utf-8")
        req_headers.setdefault("Content-Type", "application/json")
    raw_b = default_http_get(
        url,
        timeout=timeout,
        user_agent=HARVESTER_USER_AGENT,
        headers=req_headers,
        data=data,
    )
    txt = to_text(raw_b).strip()
    return json.loads(txt) if txt else None


def normalize_portal_record(
    *,
    portal_id: str,
    portal_label: str,
    record_key: str,
    scientific_name: str,
    catalog_number: str,
    institution_code: str = "",
    occurrence_id: str = "",
    persistent_pid: str = "",
    accepted_name: str = "",
    genus: str = "",
    basis_of_record: str = "PRESERVED_SPECIMEN",
    type_status: str = "",
    recorded_by: str = "",
    record_number: str = "",
    identified_by: str = "",
    date_identified: str = "",
    identification_history: str = "",
    country: str = "",
    country_code: str = "",
    state_province: str = "",
    county: str = "",
    locality: str = "",
    habitat: str = "",
    lat: Any = None,
    lon: Any = None,
    uncertainty_m: Any = None,
    event_date: str = "",
    year: Any = None,
    month: Any = None,
    day: Any = None,
    media_urls: Sequence[str] = (),
    iiif_manifest_url: str = "",
    issues: Sequence[str] = (),
    is_sensitive_locality: bool = False,
) -> Dict[str, Any]:
    """Build a canonical Darwin Core occurrence dict uniform across all global portals."""
    ev_s = clean_str(event_date)
    yr_v, mo_v, dy_v = parse_opt_int(year), parse_opt_int(month), parse_opt_int(day)
    if yr_v is None and ev_s:
        p_yr, p_mo, p_dy = parse_ymd_from_event_date(ev_s)
        yr_v = yr_v if yr_v is not None else p_yr
        mo_v = mo_v if mo_v is not None else p_mo
        dy_v = dy_v if dy_v is not None else p_dy

    clean_media: List[Dict[str, str]] = []
    seen_u: set[str] = set()
    for u in media_urls:
        us = clean_str(u)
        if us and us.startswith(("http://", "https://")) and us not in seen_u:
            seen_u.add(us)
            clean_media.append({"type": "StillImage", "identifier": us})

    inst_clean = clean_str(institution_code).upper() or portal_id.upper()
    cat_clean = clean_str(catalog_number) or f"{inst_clean}_{clean_str(record_key) or int(time.time() * 1000)}"
    pid_clean = clean_str(persistent_pid) or clean_str(occurrence_id)
    cc_clean = clean_str(country_code).upper()
    if len(cc_clean) != 2:
        cc_clean = ""

    return {
        "key": f"{portal_id}:{clean_str(record_key) or cat_clean}",
        "occurrenceID": clean_str(occurrence_id) or pid_clean,
        "persistent_specimen_pid": pid_clean,
        "catalogNumber": cat_clean,
        "institutionCode": inst_clean,
        "basisOfRecord": clean_str(basis_of_record) or "PRESERVED_SPECIMEN",
        "scientificName": clean_str(scientific_name),
        "acceptedScientificName": clean_str(accepted_name),
        "genus": clean_str(genus).capitalize() if clean_str(genus) else "",
        "typeStatus": clean_str(type_status),
        "recordedBy": clean_str(recorded_by),
        "recordNumber": clean_str(record_number),
        "identifiedBy": clean_str(identified_by),
        "dateIdentified": clean_str(date_identified),
        "verbatimIdentificationHistory": clean_str(identification_history),
        "country": clean_str(country),
        "countryCode": cc_clean,
        "stateProvince": clean_str(state_province),
        "county": clean_str(county),
        "locality": clean_str(locality),
        "habitat": clean_str(habitat),
        "decimalLatitude": safe_finite_float(lat),
        "decimalLongitude": safe_finite_float(lon),
        "coordinateUncertaintyInMeters": safe_finite_float(uncertainty_m),
        "eventDate": ev_s,
        "year": yr_v,
        "month": mo_v,
        "day": dy_v,
        "media": clean_media,
        "iiif_manifest_url": clean_str(iiif_manifest_url),
        "issues": [clean_str(i) for i in issues if clean_str(i)],
        "is_sensitive_locality": int(bool(is_sensitive_locality)),
        "_portal_id": portal_id,
        "_portal_label": portal_label,
        "data_source": portal_label,
    }
