#!/usr/bin/env python3
"""Vectorized and cKDTree-accelerated USGS DS-801 inverse-distance soil geochemistry."""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

import numpy as np

from plantmatics.core.config.config_resolvers import resolve_max_workers
from plantmatics.harvest.spatial.coord_hygiene_utils import haversine_distance_km

try:
    from scipy.spatial import cKDTree as _SciPyKDTree
    _HAS_CKDTREE = isinstance(_SciPyKDTree, type)
except Exception:
    _SciPyKDTree, _HAS_CKDTREE = None, False

_GEOCHEM_KEYS: Tuple[str, ...] = ("ca_pct", "mg_pct", "ni_ppm", "cr_ppm", "c_inorg_pct")
_EARTH_RADIUS_KM = 6371.0088
_EMPTY_GEOCHEM: Dict[str, Optional[float]] = {
    "soil_ca_mg_molar_ratio": None,
    "soil_ultramafic_ni_cr_index": None,
    "soil_carbonate_c_pct": None,
}


@dataclass
class PreparedDS801Sites:
    """Pre-indexed DS-801 site coordinates, unit-sphere cKDTree, and elemental matrix."""

    lats: np.ndarray
    lons: np.ndarray
    rlats: np.ndarray
    rlons: np.ndarray
    cos_rlats: np.ndarray
    xyz: np.ndarray
    values: np.ndarray
    tree: Any


_SITE_INDEX_CACHE: Dict[Tuple[int, int, int], Tuple[Any, PreparedDS801Sites]] = {}


def _haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Compute exact spherical Haversine distance in km (R = 6371.0 km, D = 12742.0 km)."""
    return haversine_distance_km(lat1, lon1, lat2, lon2, earth_radius_km=6371.0)


def _opt_site_float(raw: Any) -> float:
    if raw in (None, ""):
        return math.nan
    try:
        fv = float(raw)
        return fv if math.isfinite(fv) else math.nan
    except (TypeError, ValueError):
        return math.nan


def prepare_ds801_site_index(ds801_sites: Sequence[Dict[str, Any]]) -> PreparedDS801Sites:
    """Build unit-sphere cKDTree and float64 elemental value matrix from DS-801 site dicts."""
    lats_l, lons_l, rows_v = [], [], []
    for s in ds801_sites:
        try:
            slat = float(s.get("latitude") if s.get("latitude") is not None else s.get("lat"))
            slon = float(s.get("longitude") if s.get("longitude") is not None else s.get("lon"))
        except (TypeError, ValueError):
            continue
        if math.isfinite(slat) and math.isfinite(slon):
            lats_l.append(slat)
            lons_l.append(slon)
            rows_v.append(tuple(_opt_site_float(s.get(k_col)) for k_col in _GEOCHEM_KEYS))
    if not lats_l:
        z1 = np.empty(0, dtype=np.float64)
        return PreparedDS801Sites(z1, z1, z1, z1, z1, np.empty((0, 3), dtype=np.float64), np.empty((0, 5), dtype=np.float64), None)
    lats, lons = np.asarray(lats_l, dtype=np.float64), np.asarray(lons_l, dtype=np.float64)
    rlats, rlons = np.radians(lats), np.radians(lons)
    cos_rlats = np.cos(rlats)
    xyz = np.column_stack((cos_rlats * np.cos(rlons), cos_rlats * np.sin(rlons), np.sin(rlats)))
    values = np.asarray(rows_v, dtype=np.float64)
    tree = _SciPyKDTree(xyz) if (_HAS_CKDTREE and len(lats) >= 64) else None
    return PreparedDS801Sites(lats, lons, rlats, rlons, cos_rlats, xyz, values, tree)


def _get_site_index(ds801_sites: Union[Sequence[Dict[str, Any]], PreparedDS801Sites]) -> PreparedDS801Sites:
    if isinstance(ds801_sites, PreparedDS801Sites):
        return ds801_sites
    if isinstance(ds801_sites, (list, tuple)):
        n_s = len(ds801_sites)
        sig = (id(ds801_sites), n_s, id(ds801_sites[0]) if n_s else 0)
        cached = _SITE_INDEX_CACHE.get(sig)
        if cached is not None and cached[0] is ds801_sites:
            return cached[1]
        built = prepare_ds801_site_index(ds801_sites)
        if len(_SITE_INDEX_CACHE) >= 8:
            _SITE_INDEX_CACHE.clear()
        _SITE_INDEX_CACHE[sig] = (ds801_sites, built)
        return built
    return prepare_ds801_site_index(ds801_sites)


def _chord_radius(max_dist_km: float) -> float:
    half_ang = min(math.pi * 0.5, max(0.0, float(max_dist_km)) / (2.0 * _EARTH_RADIUS_KM))
    return min(2.0, 2.0 * math.sin(half_ang) * 1.0002 + 1e-12)


def _eval_candidates_idw(
    lat: float, lon: float, idx: PreparedDS801Sites, cand_indices: Sequence[int],
    max_dist_km: float, k_use: int, power: float,
) -> Dict[str, Optional[float]]:
    slats, slons, vals_mat = idx.lats, idx.lons, idx.values
    nearby = [(d, int(j)) for j in cand_indices if (d := _haversine_km(lat, lon, float(slats[j]), float(slons[j]))) <= max_dist_km]
    if not nearby:
        return dict(_EMPTY_GEOCHEM)
    nearest = sorted(nearby, key=lambda item: item[0])[:k_use]
    weights = [1.0 / (max(d, 0.25) ** power) for d, _ in nearest]

    def _idw_col(c_pos: int) -> Optional[float]:
        w_sum, v_sum = 0.0, 0.0
        for w, (_, row_j) in zip(weights, nearest):
            if math.isfinite(val := float(vals_mat[row_j, c_pos])):
                w_sum, v_sum = w_sum + w, v_sum + w * val
        return (v_sum / w_sum) if w_sum > 0.0 else None

    ca, mg, ni, cr, c_inorg = (_idw_col(i) for i in range(5))
    return {
        "soil_ca_mg_molar_ratio": round((ca / 40.078) / max(mg / 24.305, 1e-4), 6) if (ca is not None and mg is not None) else None,
        "soil_ultramafic_ni_cr_index": round(math.log1p(max(ni or 0.0, 0.0) + max(cr or 0.0, 0.0)), 6) if (ni is not None or cr is not None) else None,
        "soil_carbonate_c_pct": round(max(c_inorg, 0.0), 6) if c_inorg is not None else None,
    }


def compute_idw_soil_geochem(
    lat: float, lon: float, ds801_sites: Union[Sequence[Dict[str, Any]], PreparedDS801Sites],
    max_dist_km: float = 10.0, k: int = 5, power: float = 2.0,
) -> Dict[str, Optional[float]]:
    """Interpolate USGS DS-801 Ca/Mg molar ratio, ultramafic Ni+Cr index, and carbonate C%."""
    if not (math.isfinite(lat) and math.isfinite(lon)) or not ds801_sites or max_dist_km < 0.0:
        return dict(_EMPTY_GEOCHEM)
    idx = _get_site_index(ds801_sites)
    if len(idx.lats) == 0:
        return dict(_EMPTY_GEOCHEM)
    k_use = max(1, int(k))
    if idx.tree is not None:
        rlat, rlon = math.radians(lat), math.radians(lon)
        clat = math.cos(rlat)
        cands = idx.tree.query_ball_point([clat * math.cos(rlon), clat * math.sin(rlon), math.sin(rlat)], r=_chord_radius(max_dist_km))
        return _eval_candidates_idw(lat, lon, idx, sorted(cands), max_dist_km, k_use, power) if cands else dict(_EMPTY_GEOCHEM)
    p1, l1 = math.radians(lat), math.radians(lon)
    a_vec = np.sin((idx.rlats - p1) * 0.5) ** 2 + math.cos(p1) * idx.cos_rlats * (np.sin((idx.rlons - l1) * 0.5) ** 2)
    d_vec = 12742.0 * np.arcsin(np.clip(np.sqrt(np.maximum(0.0, a_vec)), 0.0, 1.0))
    cands_arr = np.flatnonzero(d_vec <= max_dist_km + 1e-7)
    return _eval_candidates_idw(lat, lon, idx, cands_arr.tolist(), max_dist_km, k_use, power) if cands_arr.size else dict(_EMPTY_GEOCHEM)


def compute_idw_soil_geochem_batch(
    pts: Mapping[str, Tuple[float, float]], ds801_sites: Union[Sequence[Dict[str, Any]], PreparedDS801Sites],
    max_dist_km: float = 10.0, k: int = 5, power: float = 2.0,
) -> Dict[str, Dict[str, Optional[float]]]:
    """Batch-interpolate DS-801 soil geochemistry across `pts` via a single vectorized cKDTree ball query."""
    if not pts:
        return {}
    idx = _get_site_index(ds801_sites) if ds801_sites else None
    if idx is None or len(idx.lats) == 0 or max_dist_km < 0.0:
        return {key: dict(_EMPTY_GEOCHEM) for key in pts}
    keys = list(pts.keys())
    if idx.tree is None or len(keys) < 8:
        return {key: compute_idw_soil_geochem(pts[key][0], pts[key][1], idx, max_dist_km=max_dist_km, k=k, power=power) for key in keys}
    coords = np.asarray([pts[key] for key in keys], dtype=np.float64)
    rlat, rlon = np.radians(coords[:, 0]), np.radians(coords[:, 1])
    clat = np.cos(rlat)
    cand_lists = idx.tree.query_ball_point(np.column_stack((clat * np.cos(rlon), clat * np.sin(rlon), np.sin(rlat))), r=_chord_radius(max_dist_km), workers=resolve_max_workers())
    k_use = max(1, int(k))
    return {
        key: (_eval_candidates_idw(float(coords[i, 0]), float(coords[i, 1]), idx, sorted(cands), max_dist_km, k_use, power) if cands else dict(_EMPTY_GEOCHEM))
        for i, (key, cands) in enumerate(zip(keys, cand_lists))
    }
