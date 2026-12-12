"""coord_hygiene_utils.py - Stdlib-only coordinate quarantine classifier flagging herbarium
rooftops (<= 2 km), US/CA county and state political centroids (<= 2 km), and non-type coarse
gridded coordinates without mutating raw Darwin Core latitude/longitude fields."""

from __future__ import annotations

import math, re, unicodedata
from typing import Any, Dict, Iterable, List, Mapping, Optional, Set, Tuple

from plantmatics.core.runtime.io_utils import safe_finite_float as _parse_optional_finite_float

_EARTH_RADIUS_M: float = 6371008.8

HERBARIUM_AND_BOTANICAL_INSTITUTION_COORDS: Dict[str, Tuple[float, float]] = {
    "NCU": (35.9108, -79.0505), "DUKE": (36.0014, -78.9382), "NCSC": (35.7877, -78.6703),
    "NY": (40.8623, -73.8803), "GH": (42.3785, -71.1160), "US": (38.8889, -77.0260),
    "MO": (38.6128, -90.2594), "F": (41.8663, -87.6170), "PH": (39.9571, -75.1714),
    "BRIT": (32.7397, -97.3631), "TEX": (30.2850, -97.7340), "WIS": (43.0742, -89.4012),
    "MIN": (44.9845, -93.1832), "TENN": (35.9544, -83.9295), "GA": (33.9480, -83.3773),
    "WILLI": (37.2707, -76.7153), "LSU": (30.4133, -91.1800), "CM": (40.4433, -79.9496),
    "MU": (39.5097, -84.7345), "CSCN": (42.8186, -103.0005), "DAO": (45.3920, -75.7160),
    "CAN": (45.3920, -75.7160), "MT": (45.5569, -73.5575), "TRT": (43.6677, -79.3948),
}

STATE_AND_PROVINCE_CENTROIDS: Dict[str, Tuple[float, float]] = {
    "alabama": (32.7794, -86.8287), "alaska": (64.0685, -152.2782), "arizona": (34.2744, -111.6602),
    "arkansas": (34.8938, -92.4426), "california": (37.1841, -119.4696), "colorado": (38.9972, -105.5478),
    "connecticut": (41.6219, -72.7273), "delaware": (38.9896, -75.5050), "district of columbia": (38.9041, -77.0171),
    "florida": (28.6305, -82.4497), "georgia": (32.6415, -83.4426), "hawaii": (20.2927, -156.3737),
    "idaho": (44.3509, -114.6130), "illinois": (40.0417, -89.1965), "indiana": (39.8942, -86.2816),
    "iowa": (42.0751, -93.4960), "kansas": (38.4937, -98.3804), "kentucky": (37.5347, -85.3021),
    "louisiana": (31.0689, -91.9968), "maine": (45.3695, -69.2428), "maryland": (39.0550, -76.7909),
    "massachusetts": (42.2596, -71.8083), "michigan": (44.3467, -85.4102), "minnesota": (46.2807, -94.3053),
    "mississippi": (32.7364, -89.6678), "missouri": (38.3566, -92.4580), "montana": (47.0527, -109.6333),
    "nebraska": (41.5378, -99.7951), "nevada": (39.3289, -116.6312), "new hampshire": (43.6805, -71.5811),
    "new jersey": (40.1907, -74.6728), "new mexico": (34.4071, -106.1126), "new york": (42.9538, -75.5268),
    "north carolina": (35.5397, -79.1309), "north dakota": (47.4501, -100.4659), "ohio": (40.2862, -82.7937),
    "oklahoma": (35.5889, -97.4943), "oregon": (43.9336, -120.5583), "pennsylvania": (40.8781, -77.7996),
    "rhode island": (41.6762, -71.5562), "south carolina": (33.8361, -81.1637), "south dakota": (44.4443, -100.2263),
    "tennessee": (35.8580, -86.3505), "texas": (31.4757, -99.3312), "utah": (39.3055, -111.6703),
    "vermont": (44.0687, -72.6658), "virginia": (37.5215, -78.8537), "washington": (47.3826, -120.4472),
    "west virginia": (38.6409, -80.6227), "wisconsin": (44.6243, -89.9941), "wyoming": (42.9957, -107.5512),
    "ontario": (50.0000, -85.0000), "quebec": (53.0000, -70.0000), "new brunswick": (46.4984, -66.1597),
    "nova scotia": (45.0000, -63.0000), "prince edward island": (46.2500, -63.0000),
    "newfoundland and labrador": (53.1355, -57.6604), "manitoba": (55.0000, -97.0000),
    "saskatchewan": (55.0000, -106.0000), "alberta": (55.0000, -115.0000), "british columbia": (53.7267, -127.6476),
    "yukon": (64.2823, -135.0000), "northwest territories": (64.8255, -124.8457), "nunavut": (70.2998, -83.1076),
}

_WILD_HABITAT_ESCAPE_RE = re.compile(
    r"\b(?:\d+(?:\.\d+)?\s*(?:mi|miles?|km|m)\.?\s+(?:[NSEW]{1,3}|north|south|east|west)\b"
    r"|outcrop|flatrock|serpentine|ultramafic|diabase|gabbro|limestone|dolomite|bluff"
    r"|cliff|gorge|seep|fen|bog|swamp|creek|river|branch|ridge|summit|gap"
    r"|national\s+forest|state\s+park|wildlife\s+management|nature\s+preserve"
    r"|biological\s+reserve|mason\s+farm)\b",
    re.IGNORECASE,
)

_VERBATIM_COORD_DIGITS_RE = re.compile(
    r"(?:\b\d{2,3}\.\d{3,}\b|\b\d{1,3}\s*[°º]\s*\d{1,2}|\b(?:lat|lon|gps)\b[:\s]*[-+]?\d{2})",
    re.IGNORECASE,
)

_US_STATE_ABBR_TO_FULL: Dict[str, str] = {
    "al": "alabama", "ak": "alaska", "az": "arizona", "ar": "arkansas", "ca": "california",
    "co": "colorado", "ct": "connecticut", "de": "delaware", "dc": "district of columbia",
    "fl": "florida", "ga": "georgia", "hi": "hawaii", "id": "idaho", "il": "illinois",
    "in": "indiana", "ia": "iowa", "ks": "kansas", "ky": "kentucky", "la": "louisiana",
    "me": "maine", "md": "maryland", "ma": "massachusetts", "mi": "michigan", "mn": "minnesota",
    "ms": "mississippi", "mo": "missouri", "mt": "montana", "ne": "nebraska", "nv": "nevada",
    "nh": "new hampshire", "nj": "new jersey", "nm": "new mexico", "ny": "new york",
    "nc": "north carolina", "nd": "north dakota", "oh": "ohio", "ok": "oklahoma", "or": "oregon",
    "pa": "pennsylvania", "ri": "rhode island", "sc": "south carolina", "sd": "south dakota",
    "tn": "tennessee", "tx": "texas", "ut": "utah", "vt": "vermont", "va": "virginia",
    "wa": "washington", "wv": "west virginia", "wi": "wisconsin", "wy": "wyoming",
}

_CA_PROV_ABBR_TO_FULL: Dict[str, str] = {
    "on": "ontario", "ont": "ontario", "qc": "quebec", "pq": "quebec", "que": "quebec",
    "nb": "new brunswick", "ns": "nova scotia", "pe": "prince edward island",
    "pei": "prince edward island", "nl": "newfoundland and labrador",
    "nf": "newfoundland and labrador", "mb": "manitoba", "man": "manitoba",
    "sk": "saskatchewan", "sask": "saskatchewan", "ab": "alberta", "alta": "alberta",
    "bc": "british columbia", "yt": "yukon", "nt": "northwest territories",
    "nwt": "northwest territories", "nu": "nunavut",
}

_ADMIN_LOCALITY_TOKENS: Set[str] = {"county", "parish", "borough", "co", "usa", "us", "united", "states", "canada"}
_STATE_PROV_TOKENS: Set[str] = set()
for _abbr, _full in (*_US_STATE_ABBR_TO_FULL.items(), *_CA_PROV_ABBR_TO_FULL.items()):
    _STATE_PROV_TOKENS.add(_abbr)
    _STATE_PROV_TOKENS.update(re.findall(r"[a-z]+", _full))


def haversine_distance_km(lat1: float, lon1: float, lat2: float, lon2: float, earth_radius_km: float = 6371.0088) -> float:
    """Compute great-circle distance in kilometers with configurable spherical Earth radius."""
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    dphi, dlam = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    a = math.sin(dphi / 2.0) ** 2 + math.cos(phi1) * math.cos(phi2) * math.sin(dlam / 2.0) ** 2
    return 2.0 * float(earth_radius_km) * math.asin(min(1.0, math.sqrt(max(0.0, a))))


def haversine_distance_m(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Compute great-circle distance in meters using mean Earth radius 6,371,008.8 m."""
    return haversine_distance_km(lat1, lon1, lat2, lon2, earth_radius_km=_EARTH_RADIUS_M / 1000.0) * 1000.0


def _clean_text(val: Any) -> str:
    if val is None or isinstance(val, bool) or (isinstance(val, float) and math.isnan(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() in {"", "na", "nan", "none", "null"} else s


def _fold_ascii_lower(text: str) -> str:
    folded = unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode("ascii").lower()
    return re.sub(r"\b(?:[a-z]\.){2,}", lambda m: m.group(0).replace(".", ""), folded)


def _normalize_state(state_prov: Any) -> str:
    s = re.sub(r"\s+", " ", _fold_ascii_lower(_clean_text(state_prov)).rstrip("."))
    return "" if (not s or s in {"unknown", "unspecified", "unrecorded"}) else (_US_STATE_ABBR_TO_FULL.get(s) or _CA_PROV_ABBR_TO_FULL.get(s) or s)


def _normalize_county(county: Any) -> str:
    raw = _fold_ascii_lower(_clean_text(county))
    if not raw or raw in {"unknown", "unplaced", "indeterminate"}:
        return ""
    s = re.sub(r"^(?:county\s+of|parish\s+of|city\s+of)\s+", "", re.sub(r"[\[\]\(\)]", "", raw).strip())
    s = re.sub(r"\s+(?:county|parish|par\.?|borough|census\s+area|municipality|co\.?)$", "", s)
    s = re.sub(r"^(?:st\.|saint)\s+", "st ", re.sub(r"\s+city$", "", s))
    return re.sub(r"[^a-z0-9]+", " ", s).strip()


def _extract_county_centroids(rec: Mapping[str, Any]) -> List[Tuple[float, float]]:
    pts: List[Tuple[float, float]] = []
    clat, clon = _parse_optional_finite_float(rec.get("centroid_lat")), _parse_optional_finite_float(rec.get("centroid_lon"))
    if clat is not None and clon is not None:
        pts.append((clat, clon))
    geom = rec.get("geom")
    if geom is not None and hasattr(geom, "centroid"):
        try:
            c = geom.centroid
            cy, cx = _parse_optional_finite_float(getattr(c, "y", None)), _parse_optional_finite_float(getattr(c, "x", None))
            if cy is not None and cx is not None and (not pts or abs(cy - pts[0][0]) > 1e-6 or abs(cx - pts[0][1]) > 1e-6):
                pts.append((cy, cx))
        except Exception:
            pass
    return pts


def locality_only_county_or_state(locality: Any, county: Any = "", state_prov: Any = "") -> bool:
    """Return True if all alphabetic tokens in `locality` only name county/state/country terms."""
    loc_str = _clean_text(locality)
    loc_tokens = re.findall(r"[a-z]+", _fold_ascii_lower(loc_str)) if loc_str else []
    if not loc_tokens:
        return False
    county_words = set(re.findall(r"[a-z]+", _fold_ascii_lower(_clean_text(county))))
    state_words = set(re.findall(r"[a-z]+", _fold_ascii_lower(_clean_text(state_prov))))
    allowed = _ADMIN_LOCALITY_TOKENS | _STATE_PROV_TOKENS | county_words | state_words
    return all(tok in allowed for tok in loc_tokens)


def evaluate_coordinate_centroid_quarantine(
    lat: Any, lon: Any, locality: str = "", habitat: str = "", county: str = "", state_prov: str = "",
    uncertainty_m: Any = None, issues: Optional[Iterable[str]] = None, is_type_specimen: bool = False,
    us_spatial_graph: Optional[Mapping[str, Any]] = None, hit_county_keys: Optional[Iterable[str]] = None,
    inst_radius_m: float = 2000.0, county_centroid_radius_m: float = 2000.0,
) -> Tuple[bool, str]:
    """Quarantine herbarium rooftops (<= 2 km), county/state centroids (<= 2 km), and non-type coarse grids."""
    lat_f, lon_f = _parse_optional_finite_float(lat), _parse_optional_finite_float(lon)
    if lat_f is None or lon_f is None:
        return False, ""

    loc_str, hab_str = _clean_text(locality), _clean_text(habitat)
    loc_hab = f"{loc_str} {hab_str}".strip()
    has_verbatim_gps = bool(_VERBATIM_COORD_DIGITS_RE.search(loc_hab))

    for ilat, ilon in HERBARIUM_AND_BOTANICAL_INSTITUTION_COORDS.values():
        if haversine_distance_m(lat_f, lon_f, ilat, ilon) <= float(inst_radius_m):
            return True, "herbarium_institution_rooftop"

    from plantmatics.harvest.spatial.step01_index_herbariorum import GLOBAL_HERBARIUM_SEED
    for h_rec in GLOBAL_HERBARIUM_SEED.values():
        ilat, ilon = h_rec.get("lat"), h_rec.get("lon")
        if ilat is not None and ilon is not None and abs(lat_f - ilat) <= 0.05 and abs(lon_f - ilon) <= 0.05:
            if haversine_distance_m(lat_f, lon_f, float(ilat), float(ilon)) <= float(inst_radius_m):
                return True, "herbarium_institution_rooftop"

    unc_val = _parse_optional_finite_float(uncertainty_m)
    admin_only_loc = bool(loc_str) and locality_only_county_or_state(loc_str, county, state_prov)
    unc_ok = (unc_val is None) or (unc_val >= 1000.0) or admin_only_loc
    norm_state = _normalize_state(state_prov)
    counties = (us_spatial_graph or {}).get("counties") or {}

    if counties and unc_ok and not has_verbatim_gps:
        norm_county = _normalize_county(county)
        hit_list = [str(k) for k in (hit_county_keys or ()) if k and str(k) in counties]
        ns_map = (us_spatial_graph or {}).get("counties_nospace") or {}
        if not norm_county and not hit_list:
            cand_iter = (rec for ck, rec in counties.items() if not (norm_state and "|" in ck and ck.split("|", 1)[0] != norm_state))
            bbox_guard = True
        else:
            cand_keys = list(dict.fromkeys(hit_list))
            if norm_state and norm_county:
                exact_ck = f"{norm_state}|{norm_county}"
                mapped_ck = exact_ck if exact_ck in counties else ns_map.get(f"{norm_state}|{norm_county.replace(' ', '')}")
                if mapped_ck and mapped_ck in counties and mapped_ck not in cand_keys:
                    cand_keys.append(mapped_ck)
            elif norm_county and not norm_state and not hit_list:
                cand_keys.extend(ck for ck in counties if ck.endswith(f"|{norm_county}") and ck not in cand_keys)
            cand_iter = (counties[ck] for ck in cand_keys if ck in counties)
            bbox_guard = False
        for rec in cand_iter:
            for clat, clon in (_extract_county_centroids(rec) if isinstance(rec, Mapping) else ()):
                if bbox_guard and (abs(lat_f - clat) > 0.03 or abs(lon_f - clon) > 0.03):
                    continue
                if haversine_distance_m(lat_f, lon_f, clat, clon) <= float(county_centroid_radius_m):
                    return True, "county_centroid_suspect"

    if unc_ok and not has_verbatim_gps:
        st_cands = [STATE_AND_PROVINCE_CENTROIDS[norm_state]] if norm_state in STATE_AND_PROVINCE_CENTROIDS else (
            list(STATE_AND_PROVINCE_CENTROIDS.values()) if not norm_state else []
        )
        for slat, slon in st_cands:
            if haversine_distance_m(lat_f, lon_f, slat, slon) <= float(county_centroid_radius_m):
                return True, "state_centroid_suspect"

    has_wild_escape = bool(_WILD_HABITAT_ESCAPE_RE.search(loc_hab))
    if not is_type_specimen and not has_wild_escape:
        issue_set = {str(x).strip().upper() for x in (issues or ()) if x}
        is_half_deg = abs(lat_f * 2.0 - round(lat_f * 2.0)) < 1e-6 and abs(lon_f * 2.0 - round(lon_f * 2.0)) < 1e-6
        is_centi_deg = abs(lat_f * 100.0 - round(lat_f * 100.0)) < 1e-6 and abs(lon_f * 100.0 - round(lon_f * 100.0)) < 1e-6
        if is_half_deg and ("COORDINATE_ROUNDED" in issue_set or (admin_only_loc and unc_ok) or (unc_val is not None and unc_val >= 10000.0 and not has_verbatim_gps)):
            return True, "coarse_grid_rounded"
        if is_centi_deg and ("COORDINATE_ROUNDED" in issue_set or (unc_val is None and admin_only_loc)):
            return True, "coarse_grid_rounded"

    from plantmatics.harvest.spatial.step01_coord_consensus_utils import detect_dms_concatenation_error, evaluate_polygon_admin_mismatch

    is_dms_bad, dms_reason = detect_dms_concatenation_error(lat_f, lon_f, loc_hab)
    if is_dms_bad:
        return True, dms_reason
    if us_spatial_graph:
        is_poly_bad, poly_reason = evaluate_polygon_admin_mismatch(
            lat_f, lon_f, county=county, state_prov=state_prov, us_spatial_graph=us_spatial_graph, hit_county_keys=hit_county_keys
        )
        if is_poly_bad:
            return True, poly_reason

    return False, ""
