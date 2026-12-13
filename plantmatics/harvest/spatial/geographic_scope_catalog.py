"""Canonical 25-region global, continental, and floristic biogeographic scope catalog."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple


@dataclass(frozen=True)
class GeographicScopeDef:
    """Descriptor for a Global, Continental (TDWG L1), or Biogeographic/Floristic scope."""

    scope_id: str
    label: str
    group: str  # "global" | "continent" | "biogeographic_region"
    portal_region: str
    countries: Tuple[str, ...] = ()
    quick_countries: Tuple[str, ...] = ()
    states_provinces: Tuple[str, ...] = ()
    tdwg_prefixes: Tuple[str, ...] = ()
    gbif_continents: Tuple[str, ...] = ()
    lonlat_boxes: Tuple[Tuple[float, float, float, float], ...] = ()  # (min_lon, min_lat, max_lon, max_lat)

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        for k in ("countries", "quick_countries", "states_provinces", "tdwg_prefixes", "gbif_continents"):
            d[k] = list(d[k])
        d["lonlat_boxes"] = [list(b) for b in self.lonlat_boxes]
        return d


_NA_COUNTRIES = ("US", "CA", "MX", "GL", "BM", "PM")
_CA_CARIB_COUNTRIES = (
    "MX", "GT", "BZ", "HN", "SV", "NI", "CR", "PA", "CU", "JM", "HT", "DO", "PR",
    "BS", "TT", "BB", "LC", "VC", "GD", "AG", "DM", "KN", "GP", "MQ", "VI", "KY",
)
_SA_COUNTRIES = ("CO", "VE", "GY", "SR", "GF", "EC", "PE", "BR", "BO", "PY", "UY", "AR", "CL", "FK")
_EU_COUNTRIES = (
    "GB", "IE", "FR", "ES", "PT", "BE", "NL", "LU", "DE", "CH", "AT", "IT", "NO", "SE", "FI", "DK",
    "IS", "PL", "CZ", "SK", "HU", "RO", "BG", "GR", "HR", "SI", "RS", "BA", "ME", "MK", "AL", "UA",
    "BY", "LT", "LV", "EE", "MD", "CY", "MT", "AD", "MC", "SM", "LI", "RU",
)
_AF_COUNTRIES = (
    "MA", "DZ", "TN", "LY", "EG", "MR", "ML", "NE", "TD", "SD", "SS", "ER", "ET", "DJ", "SO",
    "SN", "GM", "GW", "GN", "SL", "LR", "CI", "BF", "GH", "TG", "BJ", "NG", "CM", "CF", "GQ",
    "GA", "CG", "CD", "UG", "KE", "RW", "BI", "TZ", "AO", "ZM", "MW", "MZ", "ZW", "BW", "NA",
    "ZA", "LS", "SZ", "MG", "MU", "RE", "KM", "SC", "CV", "ST",
)
_SUBSAHARAN_COUNTRIES = tuple(c for c in _AF_COUNTRIES if c not in {"MA", "DZ", "TN", "LY", "EG"})
_TEMP_ASIA_COUNTRIES = ("CN", "JP", "KR", "KP", "TW", "MN", "RU", "KZ", "UZ", "TM", "KG", "TJ", "AF", "IR", "TR", "GE", "AM", "AZ", "IQ", "SY", "LB", "IL", "JO", "SA", "YE", "OM", "AE", "NP", "BT")
_TROP_ASIA_COUNTRIES = ("IN", "PK", "LK", "BD", "MM", "TH", "LA", "VN", "KH", "MY", "SG", "BN", "ID", "PH", "TL", "NP", "BT", "PG")
_MALESIA_COUNTRIES = ("ID", "MY", "PH", "SG", "BN", "TL", "PG")
_OCEANIA_COUNTRIES = ("AU", "NZ", "PG", "NC", "FJ", "VU", "SB", "WS", "TO", "PF", "GU", "FM", "PW", "CK", "KI", "NU", "NF")
_MED_COUNTRIES = ("PT", "ES", "FR", "IT", "GR", "HR", "SI", "ME", "AL", "MT", "CY", "TR", "SY", "LB", "IL", "PS", "JO", "EG", "LY", "TN", "DZ", "MA")
_SE_US_STATES = (
    "alabama", "arkansas", "delaware", "district of columbia", "florida", "georgia", "kentucky",
    "louisiana", "maryland", "mississippi", "north carolina", "south carolina", "tennessee",
    "virginia", "west virginia", "texas", "oklahoma", "missouri", "pennsylvania", "new jersey",
)
_EASTERN_NA_STATES = _SE_US_STATES + (
    "connecticut", "illinois", "indiana", "iowa", "kansas", "maine", "massachusetts", "michigan",
    "minnesota", "nebraska", "new hampshire", "new york", "north dakota", "ohio", "rhode island",
    "south dakota", "vermont", "wisconsin", "ontario", "quebec", "québec", "nova scotia",
    "new brunswick", "newfoundland and labrador", "prince edward island", "manitoba",
)
_WESTERN_NA_STATES = (
    "alaska", "arizona", "california", "colorado", "idaho", "montana", "nevada", "new mexico",
    "oregon", "utah", "washington", "wyoming", "british columbia", "alberta", "yukon",
    "saskatchewan", "northwest territories", "baja california", "sonora", "chihuahua",
)
_CALIF_FP_STATES = ("california", "oregon", "baja california")

GEOGRAPHIC_SCOPE_CATALOG: Tuple[GeographicScopeDef, ...] = (
    # Group 1: Global (1)
    GeographicScopeDef("global", "Global (All Continents)", "global", "global", quick_countries=("US", "CA", "AU", "BR", "GB", "ZA")),
    # Group 2: Continents / TDWG Level-1 (8)
    GeographicScopeDef(
        "north_america", "North America (US, Canada & Mexico)", "continent", "north_america",
        countries=_NA_COUNTRIES, quick_countries=("US", "CA", "MX"), tdwg_prefixes=("7", "70", "71", "72", "73", "74", "75", "76", "77", "78", "79"),
        gbif_continents=("NORTH_AMERICA",), lonlat_boxes=((-170.0, 14.0, -50.0, 84.0),),
    ),
    GeographicScopeDef(
        "central_america", "Central America & Caribbean", "continent", "central_america",
        countries=_CA_CARIB_COUNTRIES, quick_countries=("MX", "CR", "PA", "GT", "CU", "PR"), tdwg_prefixes=("79", "80", "81"),
        gbif_continents=("NORTH_AMERICA",), lonlat_boxes=((-119.0, 7.0, -59.0, 33.0),),
    ),
    GeographicScopeDef(
        "south_america", "South America", "continent", "south_america",
        countries=_SA_COUNTRIES, quick_countries=("BR", "CO", "PE", "EC", "AR", "CL", "BO"), tdwg_prefixes=("8", "82", "83", "84", "85"),
        gbif_continents=("SOUTH_AMERICA",), lonlat_boxes=((-92.0, -57.0, -33.0, 14.0),),
    ),
    GeographicScopeDef(
        "europe", "Europe", "continent", "europe",
        countries=_EU_COUNTRIES, quick_countries=("GB", "FR", "DE", "ES", "IT", "AT", "SE", "CH"), tdwg_prefixes=("1", "10", "11", "12", "13", "14"),
        gbif_continents=("EUROPE",), lonlat_boxes=((-26.0, 34.0, 62.0, 72.5),),
    ),
    GeographicScopeDef(
        "africa", "Africa", "continent", "africa",
        countries=_AF_COUNTRIES, quick_countries=("ZA", "MG", "KE", "TZ", "CM", "MA", "ET"), tdwg_prefixes=("2", "20", "21", "22", "23", "24", "25", "26", "27", "28", "29"),
        gbif_continents=("AFRICA",), lonlat_boxes=((-26.0, -36.0, 58.0, 38.0),),
    ),
    GeographicScopeDef(
        "asia", "Temperate & East Asia", "continent", "asia",
        countries=_TEMP_ASIA_COUNTRIES, quick_countries=("CN", "JP", "KR", "TW", "TR", "IR", "NP"), tdwg_prefixes=("3", "30", "31", "32", "33", "34", "36", "37", "38"),
        gbif_continents=("ASIA",), lonlat_boxes=((25.0, 18.0, 150.0, 75.0),),
    ),
    GeographicScopeDef(
        "tropical_asia", "Tropical South & Southeast Asia (Indo-Malaya)", "continent", "malesia",
        countries=_TROP_ASIA_COUNTRIES, quick_countries=("IN", "ID", "MY", "TH", "VN", "PH", "LK"), tdwg_prefixes=("4", "40", "41", "42"),
        gbif_continents=("ASIA",), lonlat_boxes=((66.0, -12.0, 152.0, 36.0),),
    ),
    GeographicScopeDef(
        "oceania", "Australasia & Pacific (Australia, NZ & Islands)", "continent", "oceania",
        countries=_OCEANIA_COUNTRIES, quick_countries=("AU", "NZ", "NC", "PG", "FJ"), tdwg_prefixes=("5", "50", "51", "6", "60", "61", "62", "63"),
        gbif_continents=("OCEANIA",), lonlat_boxes=((110.0, -50.0, 180.0, 22.0), (-180.0, -30.0, -130.0, 22.0)),
    ),
    # Group 3: Biogeographic & Floristic Regions (16)
    GeographicScopeDef(
        "eastern_na", "Eastern North America (East of 104°W)", "biogeographic_region", "eastern_na",
        countries=("US", "CA"), quick_countries=("US", "CA"), states_provinces=_EASTERN_NA_STATES,
        tdwg_prefixes=("72", "74", "75", "78"), gbif_continents=("NORTH_AMERICA",), lonlat_boxes=((-104.0, 24.0, -52.0, 62.0),),
    ),
    GeographicScopeDef(
        "western_na", "Western North America (West of 104°W)", "biogeographic_region", "north_america",
        countries=("US", "CA", "MX"), quick_countries=("US", "CA", "MX"), states_provinces=_WESTERN_NA_STATES,
        tdwg_prefixes=("70", "71", "73", "76", "77", "79"), gbif_continents=("NORTH_AMERICA",), lonlat_boxes=((-170.0, 22.0, -100.0, 72.0),),
    ),
    GeographicScopeDef(
        "southeastern_us", "Southeastern US (FSUS Floristic Province)", "biogeographic_region", "eastern_na",
        countries=("US",), quick_countries=("US",), states_provinces=_SE_US_STATES,
        tdwg_prefixes=("78", "NCA", "SCA", "VRG", "GEO", "FLA", "ALA", "MSI", "TEN", "KTY", "LOU", "ARK", "WVA", "MRY", "DEL"),
        gbif_continents=("NORTH_AMERICA",), lonlat_boxes=((-96.0, 24.3, -74.5, 40.5),),
    ),
    GeographicScopeDef(
        "california_fp", "California Floristic Province", "biogeographic_region", "north_america",
        countries=("US", "MX"), quick_countries=("US", "MX"), states_provinces=_CALIF_FP_STATES,
        tdwg_prefixes=("76", "CAL", "ORE", "MXN"), gbif_continents=("NORTH_AMERICA",), lonlat_boxes=((-125.0, 29.5, -114.0, 44.0),),
    ),
    GeographicScopeDef(
        "circumboreal", "Circumboreal / Holarctic (Boreal & Arctic)", "biogeographic_region", "global",
        countries=("CA", "US", "GL", "IS", "NO", "SE", "FI", "RU", "GB", "MN"), quick_countries=("CA", "NO", "SE", "FI", "RU", "US"),
        tdwg_prefixes=("10", "30", "31", "70", "71", "72"), lonlat_boxes=((-180.0, 48.0, 180.0, 84.0),),
    ),
    GeographicScopeDef(
        "neotropics", "Neotropics (Mesoamerica, Caribbean & Tropical SA)", "biogeographic_region", "neotropics",
        countries=tuple(dict.fromkeys(_CA_CARIB_COUNTRIES + ("CO", "VE", "GY", "SR", "GF", "EC", "PE", "BR", "BO", "PY"))),
        quick_countries=("BR", "CO", "PE", "EC", "MX", "CR", "BO"), tdwg_prefixes=("79", "80", "81", "82", "83", "84"),
        lonlat_boxes=((-118.0, -28.0, -34.0, 26.0),),
    ),
    GeographicScopeDef(
        "andes", "Andean Cordillera (Venezuela to Chile)", "biogeographic_region", "south_america",
        countries=("VE", "CO", "EC", "PE", "BO", "CL", "AR"), quick_countries=("CO", "EC", "PE", "BO", "CL", "AR"),
        tdwg_prefixes=("82", "83", "85", "CLM", "ECU", "PER", "BOL", "CLN", "CLC", "CLS", "AGW"),
        gbif_continents=("SOUTH_AMERICA",), lonlat_boxes=((-82.0, -56.0, -62.0, 12.5),),
    ),
    GeographicScopeDef(
        "amazonia", "Amazonia & Guiana Shield", "biogeographic_region", "south_america",
        countries=("BR", "PE", "CO", "EC", "BO", "VE", "GY", "SR", "GF"), quick_countries=("BR", "PE", "CO", "GY", "SR", "VE"),
        tdwg_prefixes=("82", "83", "84", "BZN", "GUY", "SUR", "FRG"),
        gbif_continents=("SOUTH_AMERICA",), lonlat_boxes=((-79.5, -18.0, -44.0, 9.5),),
    ),
    GeographicScopeDef(
        "mediterranean", "Mediterranean Basin (S. Europe, N. Africa & Levant)", "biogeographic_region", "europe",
        countries=_MED_COUNTRIES, quick_countries=("ES", "IT", "GR", "FR", "PT", "TR", "MA"),
        tdwg_prefixes=("12", "13", "20", "34"), lonlat_boxes=((-10.5, 29.5, 37.5, 46.5),),
    ),
    GeographicScopeDef(
        "subsaharan_africa", "Sub-Saharan Africa", "biogeographic_region", "africa",
        countries=_SUBSAHARAN_COUNTRIES, quick_countries=("ZA", "KE", "TZ", "CM", "ET", "MG", "NG"),
        tdwg_prefixes=("22", "23", "24", "25", "26", "27", "29"), gbif_continents=("AFRICA",), lonlat_boxes=((-18.0, -35.5, 52.0, 18.0),),
    ),
    GeographicScopeDef(
        "cape_floristic", "Cape Floristic Region (Southern Africa)", "biogeographic_region", "africa",
        countries=("ZA", "NA", "LS", "SZ"), quick_countries=("ZA", "NA"),
        states_provinces=("western cape", "eastern cape", "northern cape"),
        tdwg_prefixes=("27", "CPP", "NAT", "OFS", "TVL"), gbif_continents=("AFRICA",), lonlat_boxes=((16.0, -35.5, 33.5, -26.0),),
    ),
    GeographicScopeDef(
        "madagascar", "Madagascar & Western Indian Ocean Islands", "biogeographic_region", "africa",
        countries=("MG", "MU", "RE", "KM", "SC"), quick_countries=("MG", "RE", "MU"),
        tdwg_prefixes=("29", "MDG", "MAU", "REU", "COM", "SEY"), gbif_continents=("AFRICA",), lonlat_boxes=((42.5, -26.5, 64.0, -4.0),),
    ),
    GeographicScopeDef(
        "himalaya_hengduan", "Himalaya & Hengduan Mountains", "biogeographic_region", "asia",
        countries=("CN", "NP", "BT", "IN", "PK", "MM"), quick_countries=("CN", "NP", "IN", "BT", "MM"),
        states_provinces=("yunnan", "sichuan", "tibet", "xizang", "qinghai", "sikkim", "uttarakhand", "himachal pradesh", "arunachal pradesh"),
        tdwg_prefixes=("36", "40", "CHC", "CHT", "EHM", "WHM", "NEP"), gbif_continents=("ASIA",), lonlat_boxes=((72.0, 23.0, 105.0, 36.5),),
    ),
    GeographicScopeDef(
        "sino_japanese", "Sino-Japanese East Asia", "biogeographic_region", "asia",
        countries=("CN", "JP", "KR", "KP", "TW"), quick_countries=("CN", "JP", "KR", "TW"),
        tdwg_prefixes=("36", "38", "JAP", "KOR", "TAI", "CHS", "CHN", "CHC"), gbif_continents=("ASIA",), lonlat_boxes=((98.0, 20.0, 146.5, 46.5),),
    ),
    GeographicScopeDef(
        "malesia", "Malesia (Malay Archipelago & New Guinea)", "biogeographic_region", "malesia",
        countries=_MALESIA_COUNTRIES, quick_countries=("ID", "MY", "PH", "PG", "SG", "BN"),
        tdwg_prefixes=("42", "BOR", "JAW", "MLY", "PHI", "SUM", "SUL", "MOL", "LSI", "NWG"),
        lonlat_boxes=((94.5, -12.0, 156.5, 21.5),),
    ),
    GeographicScopeDef(
        "australia", "Australia & Tasmania", "biogeographic_region", "oceania",
        countries=("AU",), quick_countries=("AU",),
        tdwg_prefixes=("50", "NSW", "NTA", "QLD", "SOA", "TAS", "VIC", "WAU"),
        gbif_continents=("OCEANIA",), lonlat_boxes=((112.0, -44.5, 155.0, -9.0),),
    ),
)

GEOGRAPHIC_SCOPE_BY_ID: Dict[str, GeographicScopeDef] = {s.scope_id: s for s in GEOGRAPHIC_SCOPE_CATALOG}

_SCOPE_ALIASES: Dict[str, str] = {
    "auto": "global",
    "world": "global",
    "all": "global",
    "na": "north_america",
    "ena": "eastern_na",
    "wna": "western_na",
    "se_us": "southeastern_us",
    "fsus": "southeastern_us",
    "cfp": "california_fp",
    "sa": "south_america",
    "eu": "europe",
    "med": "mediterranean",
    "af": "africa",
    "aus": "australia",
    "nz": "oceania",
    "asia_temperate": "asia",
    "asia_tropical": "tropical_asia",
    "indo_malaya": "tropical_asia",
}

COUNTRY_NAME_TO_ISO: Dict[str, str] = {
    "united states": "US", "united states of america": "US", "usa": "US", "u.s.a.": "US", "u.s.": "US",
    "canada": "CA", "can": "CA", "mexico": "MX", "méxico": "MX", "mex": "MX", "greenland": "GL",
    "costa rica": "CR", "panama": "PA", "panamá": "PA", "guatemala": "GT", "belize": "BZ", "honduras": "HN",
    "nicaragua": "NI", "el salvador": "SV", "cuba": "CU", "jamaica": "JM", "puerto rico": "PR",
    "dominican republic": "DO", "haiti": "HT", "brazil": "BR", "brasil": "BR", "bra": "BR",
    "colombia": "CO", "col": "CO", "peru": "PE", "perú": "PE", "per": "PE", "ecuador": "EC", "ecu": "EC",
    "bolivia": "BO", "bol": "BO", "argentina": "AR", "arg": "AR", "chile": "CL", "chl": "CL",
    "venezuela": "VE", "ven": "VE", "guyana": "GY", "suriname": "SR", "french guiana": "GF",
    "paraguay": "PY", "uruguay": "UY", "australia": "AU", "aus": "AU", "new zealand": "NZ", "nzl": "NZ",
    "papua new guinea": "PG", "png": "PG", "new caledonia": "NC", "fiji": "FJ",
    "united kingdom": "GB", "uk": "GB", "great britain": "GB", "england": "GB", "scotland": "GB", "wales": "GB",
    "ireland": "IE", "france": "FR", "fra": "FR", "germany": "DE", "deutschland": "DE", "deu": "DE",
    "austria": "AT", "switzerland": "CH", "netherlands": "NL", "holland": "NL", "belgium": "BE",
    "spain": "ES", "españa": "ES", "portugal": "PT", "italy": "IT", "italia": "IT", "greece": "GR",
    "sweden": "SE", "norway": "NO", "finland": "FI", "denmark": "DK", "iceland": "IS", "poland": "PL",
    "czechia": "CZ", "czech republic": "CZ", "russia": "RU", "russian federation": "RU", "turkey": "TR", "türkiye": "TR",
    "south africa": "ZA", "zaf": "ZA", "namibia": "NA", "madagascar": "MG", "mdg": "MG", "reunion": "RE", "réunion": "RE",
    "mauritius": "MU", "kenya": "KE", "tanzania": "TZ", "cameroon": "CM", "ethiopia": "ET", "morocco": "MA",
    "algeria": "DZ", "tunisia": "TN", "egypt": "EG", "nigeria": "NG", "ghana": "GH", "uganda": "UG",
    "indonesia": "ID", "idn": "ID", "malaysia": "MY", "mys": "MY", "philippines": "PH", "phl": "PH",
    "singapore": "SG", "brunei": "BN", "china": "CN", "chn": "CN", "japan": "JP", "jpn": "JP",
    "south korea": "KR", "korea": "KR", "taiwan": "TW", "india": "IN", "ind": "IN", "nepal": "NP",
    "bhutan": "BT", "pakistan": "PK", "sri lanka": "LK", "thailand": "TH", "vietnam": "VN", "viet nam": "VN",
    "myanmar": "MM", "burma": "MM", "laos": "LA", "cambodia": "KH", "iran": "IR", "mongolia": "MN",
}

STATE_ABBREV_TO_NAME: Dict[str, str] = {
    "al": "alabama", "ak": "alaska", "az": "arizona", "ar": "arkansas", "ca": "california", "co": "colorado",
    "ct": "connecticut", "de": "delaware", "dc": "district of columbia", "fl": "florida", "ga": "georgia",
    "hi": "hawaii", "id": "idaho", "il": "illinois", "in": "indiana", "ia": "iowa", "ks": "kansas",
    "ky": "kentucky", "la": "louisiana", "me": "maine", "md": "maryland", "ma": "massachusetts", "mi": "michigan",
    "mn": "minnesota", "ms": "mississippi", "mo": "missouri", "mt": "montana", "ne": "nebraska", "nv": "nevada",
    "nh": "new hampshire", "nj": "new jersey", "nm": "new mexico", "ny": "new york", "nc": "north carolina",
    "nd": "north dakota", "oh": "ohio", "ok": "oklahoma", "or": "oregon", "pa": "pennsylvania", "ri": "rhode island",
    "sc": "south carolina", "sd": "south dakota", "tn": "tennessee", "tx": "texas", "ut": "utah", "vt": "vermont",
    "va": "virginia", "wa": "washington", "wv": "west virginia", "wi": "wisconsin", "wy": "wyoming",
    "ab": "alberta", "bc": "british columbia", "mb": "manitoba", "nb": "new brunswick",
    "nl": "newfoundland and labrador", "ns": "nova scotia", "nt": "northwest territories", "nu": "nunavut",
    "on": "ontario", "pe": "prince edward island", "qc": "quebec", "sk": "saskatchewan", "yt": "yukon",
    "nsw": "new south wales", "qld": "queensland", "sa": "south australia", "tas": "tasmania",
    "vic": "victoria", "wa_au": "western australia", "act": "australian capital territory",
}


def resolve_geographic_scope_def(scope_id: Optional[str]) -> GeographicScopeDef:
    """Resolve a geographic scope ID or alias to its canonical `GeographicScopeDef`."""
    raw = re.sub(r"[\s-]+", "_", str(scope_id or "global").strip().lower()).strip("_")
    canon = _SCOPE_ALIASES.get(raw, raw)
    return GEOGRAPHIC_SCOPE_BY_ID.get(canon, GEOGRAPHIC_SCOPE_BY_ID["global"])


def resolve_country_iso2(token: Any) -> str:
    """Normalize an ISO-2 code, ISO-3 code, or common country name to uppercase ISO-2."""
    raw = re.sub(r"\s+", " ", str(token or "").strip())
    if not raw:
        return ""
    low = raw.lower()
    if low in COUNTRY_NAME_TO_ISO:
        return COUNTRY_NAME_TO_ISO[low]
    if len(raw) == 2 and raw.isalpha():
        return raw.upper()
    return ""


def normalize_state_province_name(token: Any) -> str:
    """Normalize a state/province postal abbreviation or full name to canonical lowercase."""
    raw = re.sub(r"\s+", " ", str(token or "").strip()).strip(" .;,")
    if not raw:
        return ""
    low = raw.lower()
    return STATE_ABBREV_TO_NAME.get(low, low)


def list_geographic_scope_catalog() -> List[Dict[str, Any]]:
    """Return all 25 canonical geographic scopes as JSON-ready dictionaries."""
    return [s.to_dict() for s in GEOGRAPHIC_SCOPE_CATALOG]
