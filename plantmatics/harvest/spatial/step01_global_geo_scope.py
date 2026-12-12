"""Global geographic scope validation, hemisphere sanity checks, and WCVP TDWG native-range flagging."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.core.runtime.io_utils import safe_finite_float
from plantmatics.harvest.spatial.coord_hygiene_utils import haversine_distance_m
from plantmatics.harvest.spatial.step01_index_herbariorum import get_global_herbarium_coords

# Broad continental bounding envelopes by ISO 3166-1 alpha-2 country code for hemisphere sign validation
_COUNTRY_HEMISPHERE_BOXES: Dict[str, Tuple[float, float, float, float]] = {
    # (min_lat, max_lat, min_lon, max_lon)
    "US": (18.0, 72.0, -179.9, -65.0), "CA": (41.0, 84.0, -142.0, -52.0), "MX": (14.0, 33.0, -119.0, -86.0),
    "BR": (-34.5, 6.0, -74.5, -34.0), "CO": (-5.0, 13.5, -82.0, -66.0), "PE": (-19.0, 0.5, -82.0, -68.0),
    "EC": (-5.5, 2.0, -92.0, -75.0), "BO": (-23.5, -9.0, -70.0, -57.0), "AR": (-56.0, -21.0, -74.0, -53.0),
    "CL": (-56.5, -17.0, -76.0, -66.0), "VE": (0.5, 13.0, -74.0, -59.5), "CR": (8.0, 11.5, -86.5, -82.0),
    "AU": (-44.5, -9.0, 112.0, 155.0), "NZ": (-48.0, -34.0, 165.0, 179.9), "PG": (-12.0, -0.5, 140.5, 156.5),
    "NC": (-23.0, -19.0, 163.0, 168.5), "GB": (49.5, 61.5, -9.0, 2.5), "FR": (41.0, 51.5, -6.0, 10.0),
    "DE": (47.0, 55.5, 5.5, 15.5), "AT": (46.0, 49.5, 9.0, 17.5), "CH": (45.5, 48.0, 5.5, 11.0),
    "NL": (50.5, 54.0, 3.0, 7.5), "BE": (49.0, 52.0, 2.5, 6.8), "ES": (27.5, 44.0, -18.5, 5.0),
    "PT": (32.0, 42.5, -32.0, -6.0), "IT": (36.0, 47.5, 6.5, 19.0), "SE": (55.0, 69.5, 10.5, 24.5),
    "NO": (57.5, 71.5, 4.0, 31.5), "ZA": (-35.5, -22.0, 16.0, 33.5), "MG": (-26.0, -11.5, 43.0, 51.0),
    "KE": (-5.0, 5.5, 33.5, 42.5), "TZ": (-12.0, -0.5, 29.0, 41.0), "MA": (27.0, 36.2, -13.5, -0.5),
    "ID": (-11.5, 6.5, 94.5, 141.5), "MY": (0.5, 7.8, 99.0, 119.8), "PH": (4.5, 21.5, 116.0, 127.0),
    "CN": (18.0, 54.0, 73.0, 135.5), "JP": (24.0, 46.0, 122.5, 146.5), "IN": (6.5, 36.0, 68.0, 98.0),
    "TH": (5.5, 21.0, 97.0, 106.0), "VN": (8.0, 23.8, 102.0, 110.0), "SG": (1.1, 1.6, 103.5, 104.2),
}

# ISO country -> representative TDWG Level-3 prefix codes for non-destructive native-range flagging
ISO_TO_TDWG_LEVEL3: Dict[str, Tuple[str, ...]] = {
    "US": ("ALA", "ARI", "ARK", "CAL", "COL", "CNT", "DEL", "FLA", "GEO", "IDA", "ILL", "INI", "IOW", "KAN", "KTY", "LOU", "MAI", "MRY", "MAS", "MIC", "MIN", "MSI", "MSO", "MNT", "NEB", "NEV", "NWH", "NWJ", "NWM", "NWY", "NCA", "NDA", "OHI", "OKL", "ORE", "PEN", "RHO", "SCA", "SDA", "TEN", "TEX", "UTA", "VER", "VRG", "WAS", "WVA", "WIS", "WYO", "ASK", "HAW"),
    "CA": ("ABT", "BRC", "LAB", "MAN", "NBR", "NFL", "NSC", "NWT", "NUN", "ONT", "PEI", "QUE", "SAS", "YUK"),
    "MX": ("MXC", "MXE", "MXG", "MXN", "MXS", "MXT"),
    "BR": ("BZC", "BZE", "BZL", "BZN", "BZS"),
    "CO": ("CLM",), "PE": ("PER",), "EC": ("ECU",), "BO": ("BOL",), "AR": ("AGE", "AGS", "AGW"),
    "CL": ("CLC", "CLN", "CLS"), "VE": ("VEN",), "CR": ("COS",),
    "AU": ("NSW", "NTA", "QLD", "SOA", "TAS", "VIC", "WAU"), "NZ": ("NZN", "NZS"), "PG": ("NWG",), "NC": ("NWC",),
    "GB": ("GRB",), "FR": ("FRA", "COR"), "DE": ("GER",), "AT": ("AUT",), "CH": ("SWI",),
    "NL": ("NET",), "BE": ("BGM",), "ES": ("SPA",), "PT": ("POR",), "IT": ("ITA", "SAR", "SIC"),
    "SE": ("SWE",), "NO": ("NOR",), "ZA": ("CPP", "NAT", "OFS", "TVL"), "MG": ("MDG",),
    "KE": ("KEN",), "TZ": ("TAN",), "MA": ("MOR",),
    "ID": ("JAW", "SUM", "BOR", "SUL", "MOL", "LSI", "NWG"), "MY": ("MLY", "BOR"), "PH": ("PHI",),
    "CN": ("CHC", "CHH", "CHI", "CHM", "CHN", "CHQ", "CHS", "CHT", "CHX"), "JP": ("JAP",),
    "IN": ("ASS", "EHM", "IND", "WHM"), "TH": ("THA",), "VN": ("VIE",), "SG": ("MLY",),
}


def is_near_global_herbarium_rooftop(
    lat: Any,
    lon: Any,
    *,
    radius_m: float = 2000.0,
    workspace_root: Optional[Path] = None,
) -> Tuple[bool, str]:
    """Return `(True, inst_code)` when coordinates fall within `radius_m` of a global herbarium."""
    lat_f, lon_f = safe_finite_float(lat), safe_finite_float(lon)
    if lat_f is None or lon_f is None:
        return False, ""
    for code, (ilat, ilon) in get_global_herbarium_coords(workspace_root=workspace_root).items():
        if abs(lat_f - ilat) > 0.05 or abs(lon_f - ilon) > 0.05:
            continue
        if haversine_distance_m(lat_f, lon_f, ilat, ilon) <= float(radius_m):
            return True, code
    return False, ""


def validate_global_coordinates(
    lat: Any,
    lon: Any,
    *,
    country_code: str = "",
    issues: Iterable[str] = (),
    workspace_root: Optional[Path] = None,
) -> Dict[str, Any]:
    """Perform global hemisphere, bounds, zero-island, and Index Herbariorum rooftop validation."""
    lat_f, lon_f = safe_finite_float(lat), safe_finite_float(lon)
    if lat_f is None or lon_f is None:
        return {"lat": None, "lon": None, "georef_qc_status": "ungeoreferenced_morph_only", "is_rooftop": False, "reason": ""}

    iss_up = {str(i).strip().upper() for i in issues if i}
    if iss_up & {"ZERO_COORDINATE", "COORDINATE_OUT_OF_RANGE", "COUNTRY_COORDINATE_MISMATCH", "COORDINATE_INVALID"}:
        return {"lat": None, "lon": None, "georef_qc_status": "portal_geo_issue_nullified", "is_rooftop": False, "reason": "portal_geo_issue"}
    if not (-90.0 <= lat_f <= 90.0 and -180.0 <= lon_f <= 180.0):
        return {"lat": None, "lon": None, "georef_qc_status": "out_of_bounds_nullified", "is_rooftop": False, "reason": "out_of_bounds"}
    if abs(lat_f) < 0.01 and abs(lon_f) < 0.01:
        return {"lat": None, "lon": None, "georef_qc_status": "zero_coord_nullified", "is_rooftop": False, "reason": "null_island"}

    cc = str(country_code or "").strip().upper()
    if cc in _COUNTRY_HEMISPHERE_BOXES:
        min_lat, max_lat, min_lon, max_lon = _COUNTRY_HEMISPHERE_BOXES[cc]
        margin = 2.0
        if not ((min_lat - margin) <= lat_f <= (max_lat + margin) and (min_lon - margin) <= lon_f <= (max_lon + margin)):
            return {
                "lat": None,
                "lon": None,
                "georef_qc_status": "country_hemisphere_mismatch_nullified",
                "is_rooftop": False,
                "reason": f"outside_{cc}_envelope",
            }

    near_roof, roof_code = is_near_global_herbarium_rooftop(lat_f, lon_f, workspace_root=workspace_root)
    if near_roof:
        return {
            "lat": lat_f,
            "lon": lon_f,
            "georef_qc_status": "quarantined_centroid_or_inst",
            "is_rooftop": True,
            "reason": f"herbarium_rooftop:{roof_code}",
        }
    return {"lat": lat_f, "lon": lon_f, "georef_qc_status": "valid", "is_rooftop": False, "reason": ""}


def record_in_global_scope(
    rec: Mapping[str, Any],
    *,
    geographic_scope: str = "global",
    countries: Sequence[str] = (),
    bbox: Optional[Tuple[float, float, float, float]] = None,
    retain_ungeoreferenced: bool = True,
) -> bool:
    """Return True if a record matches the requested global, country, or bounding-box scope."""
    scope = str(geographic_scope or "global").strip().lower()
    if countries:
        req_cc = {c.strip().upper() for c in countries if c and c.strip()}
        rec_cc = str(rec.get("countryCode") or "").strip().upper()
        if rec_cc and rec_cc not in req_cc:
            return False
    lat_f = safe_finite_float(rec.get("decimalLatitude"))
    lon_f = safe_finite_float(rec.get("decimalLongitude"))
    if lat_f is None or lon_f is None:
        return bool(retain_ungeoreferenced)
    if bbox is not None:
        min_lon, min_lat, max_lon, max_lat = bbox
        if not (min_lat <= lat_f <= max_lat and min_lon <= lon_f <= max_lon):
            return False
    if scope == "eastern_na" and lon_f < -104.0:
        return False
    return True


def classify_tdwg_range_status(
    country_code: str,
    *,
    native_tdwg_codes: Optional[Set[str]] = None,
    introduced_tdwg_codes: Optional[Set[str]] = None,
    lat: Any = None,
    lon: Any = None,
) -> str:
    """Flag (non-destructively) whether a voucher falls in native, introduced, or unknown TDWG range."""
    if safe_finite_float(lat) is None or safe_finite_float(lon) is None:
        if not str(country_code or "").strip():
            return "ungeoreferenced_morph_only"
    cc = str(country_code or "").strip().upper()
    nat = {c.upper() for c in (native_tdwg_codes or set()) if c}
    intro = {c.upper() for c in (introduced_tdwg_codes or set()) if c}
    if not nat and not intro:
        return "unassessed_global"
    cand_codes = set(ISO_TO_TDWG_LEVEL3.get(cc, ()))
    if not cand_codes:
        return "unmapped_country"
    if cand_codes & nat:
        return "native_tdwg"
    if cand_codes & intro:
        return "introduced_tdwg_flagged"
    return "outside_native_tdwg_flagged"
