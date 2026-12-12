"""Global Index Herbariorum registry (keyless NYBG API + built-in 68-herbarium offline seed)."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Callable, Dict, Mapping, Optional, Tuple

from plantmatics.core.runtime.io_utils import default_http_get, safe_finite_float, to_text

INDEX_HERBARIORUM_API_URL = "https://sweetgum.nybg.org/science/api/v1/institutions"
_USER_AGENT = "PlantmaticsHarvester/2.0 (Index Herbariorum Registry Cache)"

# Built-in 6-continent offline seed covering major world herbaria for zero-network rooftop quarantine
GLOBAL_HERBARIUM_SEED: Dict[str, Dict[str, Any]] = {
    # North America
    "NCU": {"name": "University of North Carolina at Chapel Hill", "country": "US", "lat": 35.9108, "lon": -79.0505},
    "DUKE": {"name": "Duke University", "country": "US", "lat": 36.0014, "lon": -78.9382},
    "NCSC": {"name": "North Carolina State University", "country": "US", "lat": 35.7877, "lon": -78.6703},
    "NY": {"name": "New York Botanical Garden", "country": "US", "lat": 40.8623, "lon": -73.8803},
    "GH": {"name": "Harvard University Herbaria", "country": "US", "lat": 42.3785, "lon": -71.1160},
    "A": {"name": "Arnold Arboretum, Harvard University", "country": "US", "lat": 42.3785, "lon": -71.1160},
    "US": {"name": "United States National Herbarium (Smithsonian)", "country": "US", "lat": 38.8889, "lon": -77.0260},
    "MO": {"name": "Missouri Botanical Garden", "country": "US", "lat": 38.6128, "lon": -90.2594},
    "F": {"name": "Field Museum of Natural History", "country": "US", "lat": 41.8663, "lon": -87.6170},
    "PH": {"name": "Academy of Natural Sciences of Drexel University", "country": "US", "lat": 39.9571, "lon": -75.1714},
    "BRIT": {"name": "Botanical Research Institute of Texas", "country": "US", "lat": 32.7397, "lon": -97.3631},
    "TEX": {"name": "University of Texas at Austin", "country": "US", "lat": 30.2850, "lon": -97.7340},
    "CAS": {"name": "California Academy of Sciences", "country": "US", "lat": 37.7699, "lon": -122.4661},
    "UC": {"name": "University of California, Berkeley", "country": "US", "lat": 37.8719, "lon": -122.2585},
    "WIS": {"name": "University of Wisconsin-Madison", "country": "US", "lat": 43.0742, "lon": -89.4012},
    "MIN": {"name": "University of Minnesota", "country": "US", "lat": 44.9845, "lon": -93.1832},
    "TENN": {"name": "University of Tennessee", "country": "US", "lat": 35.9544, "lon": -83.9295},
    "GA": {"name": "University of Georgia", "country": "US", "lat": 33.9480, "lon": -83.3773},
    "DAO": {"name": "Agriculture and Agri-Food Canada, Ottawa", "country": "CA", "lat": 45.3920, "lon": -75.7160},
    "CAN": {"name": "Canadian Museum of Nature", "country": "CA", "lat": 45.3920, "lon": -75.7160},
    "MT": {"name": "Herbier Marie-Victorin, Montréal", "country": "CA", "lat": 45.5569, "lon": -73.5575},
    "TRT": {"name": "Royal Ontario Museum", "country": "CA", "lat": 43.6677, "lon": -79.3948},
    "MEXU": {"name": "Herbario Nacional de México, UNAM", "country": "MX", "lat": 19.3210, "lon": -99.1945},
    # Europe
    "K": {"name": "Royal Botanic Gardens, Kew", "country": "GB", "lat": 51.4844, "lon": -0.2912},
    "BM": {"name": "Natural History Museum, London", "country": "GB", "lat": 51.4967, "lon": -0.1764},
    "E": {"name": "Royal Botanic Garden Edinburgh", "country": "GB", "lat": 55.9653, "lon": -3.2093},
    "P": {"name": "Muséum National d'Histoire Naturelle, Paris", "country": "FR", "lat": 48.8439, "lon": 2.3596},
    "L": {"name": "Naturalis Biodiversity Center, Leiden", "country": "NL", "lat": 52.1649, "lon": 4.4730},
    "WAG": {"name": "Naturalis Biodiversity Center (Wageningen)", "country": "NL", "lat": 52.1649, "lon": 4.4730},
    "U": {"name": "Naturalis Biodiversity Center (Utrecht)", "country": "NL", "lat": 52.1649, "lon": 4.4730},
    "G": {"name": "Conservatoire et Jardin botaniques de Genève", "country": "CH", "lat": 46.2260, "lon": 6.1469},
    "Z": {"name": "Universität Zürich", "country": "CH", "lat": 47.3586, "lon": 8.5608},
    "B": {"name": "Botanischer Garten und Botanisches Museum Berlin", "country": "DE", "lat": 52.4550, "lon": 13.3065},
    "M": {"name": "Botanische Staatssammlung München", "country": "DE", "lat": 48.1636, "lon": 11.5008},
    "W": {"name": "Naturhistorisches Museum Wien", "country": "AT", "lat": 48.2052, "lon": 16.3598},
    "WU": {"name": "Universität Wien", "country": "AT", "lat": 48.1917, "lon": 16.3842},
    "GZU": {"name": "Karl-Franzens-Universität Graz", "country": "AT", "lat": 47.0819, "lon": 15.4566},
    "BR": {"name": "Meise Botanic Garden", "country": "BE", "lat": 50.9272, "lon": 4.3266},
    "S": {"name": "Swedish Museum of Natural History", "country": "SE", "lat": 59.3689, "lon": 18.0537},
    "UPS": {"name": "Uppsala University", "country": "SE", "lat": 59.8520, "lon": 17.6285},
    "C": {"name": "Natural History Museum of Denmark", "country": "DK", "lat": 55.6870, "lon": 12.5738},
    "FI": {"name": "Università degli Studi di Firenze", "country": "IT", "lat": 43.7779, "lon": 11.2587},
    "MA": {"name": "Real Jardín Botánico de Madrid", "country": "ES", "lat": 40.4112, "lon": -3.6904},
    "LE": {"name": "Komarov Botanical Institute, St. Petersburg", "country": "RU", "lat": 59.9704, "lon": 30.3245},
    # South America
    "RB": {"name": "Jardim Botânico do Rio de Janeiro", "country": "BR", "lat": -22.9669, "lon": -43.2248},
    "SP": {"name": "Instituto de Pesquisas Ambientais, São Paulo", "country": "BR", "lat": -23.6426, "lon": -46.6251},
    "INPA": {"name": "Instituto Nacional de Pesquisas da Amazônia", "country": "BR", "lat": -3.0956, "lon": -59.9868},
    "COL": {"name": "Herbario Nacional Colombiano", "country": "CO", "lat": 4.6368, "lon": -74.0836},
    "LPB": {"name": "Herbario Nacional de Bolivia", "country": "BO", "lat": -16.5382, "lon": -68.0686},
    "USM": {"name": "Universidad Nacional Mayor de San Marcos, Lima", "country": "PE", "lat": -12.0764, "lon": -77.0372},
    "QCA": {"name": "Pontificia Universidad Católica del Ecuador", "country": "EC", "lat": -0.2094, "lon": -78.4912},
    "SI": {"name": "Instituto de Botánica Darwinion, Buenos Aires", "country": "AR", "lat": -34.4743, "lon": -58.5105},
    # Africa
    "PRE": {"name": "South African National Biodiversity Institute, Pretoria", "country": "ZA", "lat": -25.7385, "lon": 28.2733},
    "NBG": {"name": "Compton Herbarium, Kirstenbosch", "country": "ZA", "lat": -33.9875, "lon": 18.4327},
    "BOL": {"name": "Bolus Herbarium, University of Cape Town", "country": "ZA", "lat": -33.9577, "lon": 18.4612},
    "EA": {"name": "East African Herbarium, Nairobi", "country": "KE", "lat": -1.2742, "lon": 36.8143},
    "TAN": {"name": "Parc Botanique et Zoologique de Tsimbazaza", "country": "MG", "lat": -18.9288, "lon": 47.5269},
    # Asia & Malesia
    "PE": {"name": "Institute of Botany, Chinese Academy of Sciences", "country": "CN", "lat": 39.9888, "lon": 116.2121},
    "KUN": {"name": "Kunming Institute of Botany", "country": "CN", "lat": 25.1404, "lon": 102.7429},
    "IBSC": {"name": "South China Botanical Garden, Guangzhou", "country": "CN", "lat": 23.1823, "lon": 113.3645},
    "TI": {"name": "University of Tokyo", "country": "JP", "lat": 35.7195, "lon": 139.7448},
    "KYO": {"name": "Kyoto University", "country": "JP", "lat": 35.0262, "lon": 135.7808},
    "SING": {"name": "Singapore Botanic Gardens", "country": "SG", "lat": 1.3138, "lon": 103.8159},
    "BO": {"name": "Herbarium Bogoriense, Indonesia", "country": "ID", "lat": -6.4931, "lon": 106.8529},
    "CAL": {"name": "Central National Herbarium, Botanical Survey of India", "country": "IN", "lat": 22.5594, "lon": 88.2913},
    # Oceania
    "MEL": {"name": "National Herbarium of Victoria, Melbourne", "country": "AU", "lat": -37.8304, "lon": 144.9803},
    "NSW": {"name": "National Herbarium of New South Wales, Sydney", "country": "AU", "lat": -33.8642, "lon": 151.2166},
    "CANB": {"name": "Australian National Herbarium, Canberra", "country": "AU", "lat": -35.2788, "lon": 149.1095},
    "PERTH": {"name": "Western Australian Herbarium", "country": "AU", "lat": -31.9953, "lon": 115.8855},
    "BRI": {"name": "Queensland Herbarium, Brisbane", "country": "AU", "lat": -27.4765, "lon": 152.9756},
    "AD": {"name": "State Herbarium of South Australia, Adelaide", "country": "AU", "lat": -34.9182, "lon": 138.6107},
    "CHR": {"name": "Allan Herbarium, Manaaki Whenua, Lincoln", "country": "NZ", "lat": -43.6401, "lon": 172.4762},
    "AK": {"name": "Auckland War Memorial Museum Herbarium", "country": "NZ", "lat": -36.8602, "lon": 174.7777},
}

_IH_CACHE_MEM: Optional[Dict[str, Dict[str, Any]]] = None


def parse_index_herbariorum_payload(payload: Any) -> Dict[str, Dict[str, Any]]:
    """Parse NYBG Index Herbariorum JSON into `{code: {name, country, lat, lon}}`."""
    rows = payload.get("data") if isinstance(payload, Mapping) else (payload if isinstance(payload, list) else [])
    parsed: Dict[str, Dict[str, Any]] = {}
    for item in rows or ():
        if not isinstance(item, Mapping):
            continue
        code = str(item.get("code") or "").strip().upper()
        if not code:
            continue
        loc = item.get("location") if isinstance(item.get("location"), Mapping) else {}
        lat = safe_finite_float(loc.get("lat") if loc else item.get("lat"))
        lon = safe_finite_float(loc.get("lon") if loc else item.get("lon"))
        parsed[code] = {
            "name": str(item.get("organization") or item.get("name") or code).strip(),
            "country": str((item.get("address") or {}).get("physicalCountry") or loc.get("country") or "").strip(),
            "lat": lat,
            "lon": lon,
        }
    return parsed


def load_index_herbariorum_registry(
    workspace_root: Optional[Path] = None,
    *,
    allow_network: bool = False,
    http_get_fn: Optional[Callable[[str], Any]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Return merged global Index Herbariorum registry (offline 73-herbarium seed + optional live cache)."""
    global _IH_CACHE_MEM
    cache_path = (
        (Path(workspace_root) / "data" / ".pipeline_cache" / "index_herbariorum_v1.json")
        if workspace_root is not None
        else None
    )
    if _IH_CACHE_MEM is not None and not allow_network and http_get_fn is None and cache_path is None:
        return dict(_IH_CACHE_MEM)

    merged: Dict[str, Dict[str, Any]] = {k: dict(v) for k, v in GLOBAL_HERBARIUM_SEED.items()}
    if cache_path is not None and cache_path.is_file():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            if isinstance(cached, Mapping):
                for code, rec in cached.items():
                    if isinstance(rec, Mapping):
                        merged[str(code).upper()] = dict(rec)
        except Exception:
            pass
    elif allow_network or http_get_fn is not None:
        try:
            if http_get_fn is not None:
                raw = http_get_fn(INDEX_HERBARIORUM_API_URL)
                payload = raw if isinstance(raw, (dict, list)) else json.loads(to_text(raw))
            else:
                raw_b = default_http_get(
                    INDEX_HERBARIORUM_API_URL,
                    timeout=20.0,
                    user_agent=_USER_AGENT,
                    headers={"Accept": "application/json"},
                )
                payload = json.loads(to_text(raw_b))
            fetched = parse_index_herbariorum_payload(payload)
            if fetched:
                merged.update(fetched)
                if cache_path is not None:
                    cache_path.parent.mkdir(parents=True, exist_ok=True)
                    tmp = cache_path.parent / f"{cache_path.name}.{os.getpid()}.tmp"
                    tmp.write_text(json.dumps(merged, sort_keys=True), encoding="utf-8")
                    os.replace(tmp, cache_path)
        except Exception:
            pass

    if workspace_root is None and http_get_fn is None:
        _IH_CACHE_MEM = dict(merged)
    return merged


def get_global_herbarium_coords(workspace_root: Optional[Path] = None) -> Dict[str, Tuple[float, float]]:
    """Return `{code: (lat, lon)}` across all georeferenced global Index Herbariorum institutions."""
    reg = load_index_herbariorum_registry(workspace_root=workspace_root, allow_network=False)
    out: Dict[str, Tuple[float, float]] = {}
    for code, rec in reg.items():
        lat, lon = safe_finite_float(rec.get("lat")), safe_finite_float(rec.get("lon"))
        if lat is not None and lon is not None and -90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0:
            out[code] = (lat, lon)
    return out
