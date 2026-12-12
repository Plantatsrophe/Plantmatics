"""
Step 01 polygon-level state/county mismatch quarantine, DMS-as-decimal detection,
multi-collector centroid detection, and exsiccatae duplicate coordinate consensus.
"""

from __future__ import annotations

import math
import re
from statistics import median
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.harvest.spatial.coord_hygiene_utils import (
    _CA_PROV_ABBR_TO_FULL,
    _US_STATE_ABBR_TO_FULL,
    _VERBATIM_COORD_DIGITS_RE,
    _WILD_HABITAT_ESCAPE_RE,
    _clean_text,
    _normalize_county,
    _normalize_state,
    _parse_optional_finite_float,
    haversine_distance_km,
    locality_only_county_or_state,
)
from plantmatics.harvest.intake.step01_harvester_filters import (
    _NA_STATE_PROVINCE_BBOXES,
    _normalize_ca_province_bbox_key,
)

_CONUS_FULL_STATES: Set[str] = set(_US_STATE_ABBR_TO_FULL.values()) - {"alaska", "hawaii"}
_DMS_VERBATIM_RE = re.compile(
    r"(\d{1,2})\s*[°º]\s*(\d{1,2})\s*['’′]\s*(\d{1,2}(?:\.\d+)?)?\s*(?:[\"”″])?\s*([NS])?"
    r"[,;\s/]+[-+]?(\d{2,3})\s*[°º]\s*(\d{1,2})\s*['’′]\s*(\d{1,2}(?:\.\d+)?)?\s*(?:[\"”″])?\s*([EW])?",
    re.IGNORECASE,
)


def _append_audit_flag(existing: Any, flag: str) -> str:
    cur = [x.strip() for x in str(existing or "").split(";") if x.strip()]
    if flag and flag not in cur:
        cur.append(flag)
    return ";".join(cur)


def detect_dms_concatenation_error(lat: float, lon: float, locality: str = "") -> Tuple[bool, str]:
    """Detect literal DD.MMSS entry when verbatim DMS coordinates appear in `locality`."""
    loc = _clean_text(locality)
    if not loc:
        return False, ""
    m = _DMS_VERBATIM_RE.search(loc)
    if not m:
        return False, ""
    try:
        lat_d, lat_m, lat_s = float(m.group(1)), float(m.group(2)), float(m.group(3) or 0.0)
        lon_d, lon_m, lon_s = float(m.group(5)), float(m.group(6)), float(m.group(7) or 0.0)
        if not (0.0 <= lat_m < 60.0 and 0.0 <= lat_s < 60.0 and 0.0 <= lon_m < 60.0 and 0.0 <= lon_s < 60.0):
            return False, ""
        true_lat = lat_d + lat_m / 60.0 + lat_s / 3600.0
        if (m.group(4) or "").upper() == "S":
            true_lat = -true_lat
        true_lon = -(lon_d + lon_m / 60.0 + lon_s / 3600.0)
        if (m.group(8) or "").upper() == "E":
            true_lon = abs(true_lon)
        fake_lat = lat_d + lat_m / 100.0 + lat_s / 10000.0
        fake_lon = -(lon_d + lon_m / 100.0 + lon_s / 10000.0)
        d_true = haversine_distance_km(lat, lon, true_lat, true_lon)
        d_fake = haversine_distance_km(lat, lon, fake_lat, fake_lon)
        if d_true > 3.5 and d_fake <= 1.0 and (lat_m >= 6.0 or lon_m >= 6.0):
            return True, "dms_entered_as_decimal"
    except (TypeError, ValueError):
        return False, ""
    return False, ""


def evaluate_polygon_admin_mismatch(
    lat: Any,
    lon: Any,
    county: str = "",
    state_prov: str = "",
    us_spatial_graph: Optional[Mapping[str, Any]] = None,
    hit_county_keys: Optional[Iterable[str]] = None,
) -> Tuple[bool, str]:
    """
    Quarantine coordinates that fall outside their stated US state/CA province or in a
    non-adjacent US county (`> 1` ring away in `us_counties_neighbors.json`).
    """
    lat_f, lon_f = _parse_optional_finite_float(lat), _parse_optional_finite_float(lon)
    if lat_f is None or lon_f is None:
        return False, ""
    if not (-90.0 <= lat_f <= 90.0 and -180.0 <= lon_f <= 180.0) or (abs(lat_f) < 0.01 and abs(lon_f) < 0.01):
        return True, "null_island_or_out_of_bounds_coord"

    norm_state = _normalize_state(state_prov)
    norm_county = _normalize_county(county)
    if norm_state in _CONUS_FULL_STATES or norm_state in _CA_PROV_ABBR_TO_FULL.values():
        if lon_f > -45.0 or lat_f < 15.0 or lat_f > 84.0:
            return True, "hemisphere_or_ocean_coord_mismatch"

    sg = us_spatial_graph or {}
    counties = sg.get("counties") or {}
    neighbors = sg.get("neighbors") or {}
    ns_map = sg.get("counties_nospace") or {}
    is_national = bool(sg.get("is_complete_national_layer"))

    hits: List[str] = [str(k) for k in (hit_county_keys or ()) if k and str(k) in counties]
    if not hits and sg.get("tree") is not None:
        try:
            from shapely.geometry import Point
            import numpy as np

            pt = Point(lon_f, lat_f)
            tree = sg["tree"]
            geoms = sg["geoms"]
            cks = sg["ck_list"]
            gid = sg["geom_id_map"]
            for h_it in tree.query(pt):
                idx = int(h_it) if isinstance(h_it, (int, np.integer)) else gid.get(id(h_it), -1)
                if idx >= 0 and geoms[idx].covers(pt):
                    hits.append(cks[idx])
            if not hits and norm_state in _CONUS_FULL_STATES:
                from plantmatics.harvest.spatial.step01_county_spatial_graph import _to_epsg5070

                pt_5070 = _to_epsg5070(pt)
                use_5070 = pt_5070 is not None
                pt_buf_q = pt.buffer(0.06 if use_5070 else 0.03)
                pt_buf_m = pt_5070.buffer(3000.0) if use_5070 else pt_buf_q
                for h_it in tree.query(pt_buf_q):
                    idx = int(h_it) if isinstance(h_it, (int, np.integer)) else gid.get(id(h_it), -1)
                    if idx < 0:
                        continue
                    g_cmp = _to_epsg5070(geoms[idx]) if use_5070 else geoms[idx]
                    if g_cmp is not None and g_cmp.intersects(pt_buf_m):
                        hits.append(cks[idx])
        except Exception:
            hits = []

    if norm_state in _CONUS_FULL_STATES and is_national:
        if not hits:
            return True, "state_or_ocean_polygon_mismatch"
        state_ok = any(
            ck.split("|", 1)[0] == norm_state
            or any(nb.split("|", 1)[0] == norm_state for nb in neighbors.get(ck, ()))
            for ck in hits
        )
        if not state_ok:
            return True, "state_polygon_mismatch"

    if norm_state and not hits:
        bbox_key = norm_state if norm_state in _NA_STATE_PROVINCE_BBOXES else _normalize_ca_province_bbox_key(state_prov)
        if bbox_key and bbox_key in _NA_STATE_PROVINCE_BBOXES:
            b_lat_min, b_lat_max, b_lon_min, b_lon_max = _NA_STATE_PROVINCE_BBOXES[bbox_key]
            if not ((b_lat_min - 0.5) <= lat_f <= (b_lat_max + 0.5) and (b_lon_min - 0.5) <= lon_f <= (b_lon_max + 0.5)):
                return True, "state_bbox_mismatch"

    if norm_state in _CONUS_FULL_STATES and norm_county and hits and neighbors:
        raw_ck = f"{norm_state}|{norm_county}"
        exp_ck = raw_ck if raw_ck in counties else ns_map.get(f"{norm_state}|{norm_county.replace(' ', '')}")
        if not exp_ck and norm_state == "virginia":
            va_city = f"virginia|{norm_county} city"
            if va_city in counties:
                exp_ck = va_city
        if exp_ck and exp_ck in counties:
            allowed_cks: Set[str] = {exp_ck} | set(neighbors.get(exp_ck, ()))
            if norm_state == "virginia":
                for va_alt in (f"virginia|{norm_county}", f"virginia|{norm_county} city"):
                    if va_alt in counties:
                        allowed_cks.add(va_alt)
                        allowed_cks.update(neighbors.get(va_alt, ()))
            if not any(ck in allowed_cks for ck in hits):
                return True, "county_polygon_non_adjacent_mismatch"

    return False, ""


def detect_empirical_multicollector_centroids(
    rows: Sequence[Mapping[str, Any]],
    min_sheets: int = 6,
    min_collectors: int = 4,
    min_years: int = 4,
) -> Set[str]:
    """
    Identify catalogNumbers sitting on an exact rounded `0.0001` deg town/county gazetteer
    point shared by `>= min_sheets` specimens across `>= min_collectors` collectors and
    `>= min_years` years without verbatim GPS digits or point-outcrop habitat escapes.
    """
    buckets: Dict[Tuple[float, float], List[Mapping[str, Any]]] = {}
    for r in rows:
        lat = _parse_optional_finite_float(r.get("decimalLatitude"))
        lon = _parse_optional_finite_float(r.get("decimalLongitude"))
        if lat is None or lon is None:
            continue
        buckets.setdefault((round(lat, 4), round(lon, 4)), []).append(r)

    flagged_cats: Set[str] = set()
    for _, grp in buckets.items():
        if len(grp) < min_sheets:
            continue
        colls = {
            re.sub(r"[^a-z]+", "", str(r.get("recordedBy") or "").lower())[:14]
            for r in grp
            if str(r.get("recordedBy") or "").strip() and str(r.get("recordedBy") or "").strip().lower() != "unknown"
        }
        yrs = {int(r["year"]) for r in grp if r.get("year") is not None and str(r.get("year")).strip().isdigit()}
        if len(colls) < min_collectors or len(yrs) < min_years:
            continue
        for r in grp:
            cat = str(r.get("catalogNumber") or "").strip()
            loc = _clean_text(r.get("locality"))
            cnty = _clean_text(r.get("county"))
            st = _clean_text(r.get("stateProvince"))
            if not cat or _VERBATIM_COORD_DIGITS_RE.search(loc):
                continue
            if locality_only_county_or_state(loc, cnty, st) or not _WILD_HABITAT_ESCAPE_RE.search(loc):
                flagged_cats.add(cat)
    return flagged_cats


def reconcile_exsiccatae_duplicate_coordinates(
    rows: List[Dict[str, Any]],
    us_spatial_graph: Optional[Mapping[str, Any]] = None,
    consensus_radius_km: float = 2.0,
    outlier_snap_km: float = 10.0,
) -> Dict[str, int]:
    """
    Reconcile duplicate coordinates within numbered `exsiccatae_key` gatherings:
      - Finds tight consensus clusters (`>= 2` valid unquarantined duplicates within `<= 2 km`).
      - Snaps outlier (`> 10 km`) or quarantined/ungeoreferenced sibling duplicates to the
        verified gathering consensus coordinate, logging `exsiccatae_coord_consensus_snapped`.
    """
    stats = {"gatherings_checked": 0, "snapped": 0, "hydrated_ungeo": 0, "unresolved_spread": 0}
    by_ek: Dict[str, List[int]] = {}
    for idx, r in enumerate(rows):
        ek = str(r.get("exsiccatae_key") or "").strip()
        rec_num = str(r.get("recordNumber") or "").strip().lower()
        if not ek or ek.startswith("singleton_") or "_sn_" in ek or rec_num in {"", "s.n.", "s.n", "sn", "none"}:
            continue
        by_ek.setdefault(ek, []).append(idx)

    for ek, idxs in by_ek.items():
        if len(idxs) < 2:
            continue
        stats["gatherings_checked"] += 1
        valid_pts: List[Tuple[int, float, float]] = []
        all_pts: List[Tuple[int, float, float]] = []
        for i in idxs:
            lat = _parse_optional_finite_float(rows[i].get("decimalLatitude"))
            lon = _parse_optional_finite_float(rows[i].get("decimalLongitude"))
            if lat is None or lon is None:
                continue
            all_pts.append((i, lat, lon))
            is_q = bool(rows[i].get("is_centroid_or_inst_coord") in {1, True, "1", "True", "true"})
            if not is_q and us_spatial_graph is not None:
                bad_poly, _ = evaluate_polygon_admin_mismatch(
                    lat, lon, str(rows[i].get("county") or ""), str(rows[i].get("stateProvince") or ""), us_spatial_graph
                )
                is_q = bad_poly
            if not is_q:
                valid_pts.append((i, lat, lon))

        if len(valid_pts) < 2:
            if len(all_pts) >= 2:
                max_d = max(
                    haversine_distance_km(a[1], a[2], b[1], b[2])
                    for p_idx, a in enumerate(all_pts)
                    for b in all_pts[p_idx + 1 :]
                )
                if max_d > outlier_snap_km:
                    stats["unresolved_spread"] += 1
                    for i, _, _ in all_pts:
                        rows[i]["curation_audit_flags"] = _append_audit_flag(
                            rows[i].get("curation_audit_flags"), "exsiccatae_coord_spread_unresolved"
                        )
            continue

        best_cluster: List[Tuple[int, float, float]] = []
        for _, clat, clon in valid_pts:
            members = [p for p in valid_pts if haversine_distance_km(clat, clon, p[1], p[2]) <= consensus_radius_km]
            if len(members) > len(best_cluster):
                best_cluster = members

        medoid = min(
            best_cluster,
            key=lambda m: (sum(haversine_distance_km(m[1], m[2], q[1], q[2]) for q in best_cluster), m[0]),
        )
        medoid_lat, medoid_lon = medoid[1], medoid[2]
        cluster_ids = {m[0] for m in best_cluster}
        outside_valid = [
            p for p in valid_pts
            if p[0] not in cluster_ids
            and haversine_distance_km(medoid_lat, medoid_lon, p[1], p[2]) > consensus_radius_km
        ]
        if len(best_cluster) < 2 or len(best_cluster) <= len(outside_valid):
            if outside_valid:
                stats["unresolved_spread"] += 1
                for i in idxs:
                    rows[i]["curation_audit_flags"] = _append_audit_flag(
                        rows[i].get("curation_audit_flags"), "exsiccatae_coord_spread_unresolved"
                    )
            continue

        med_lat = round(float(median([m[1] for m in best_cluster])), 6)
        med_lon = round(float(median([m[2] for m in best_cluster])), 6)
        ref_row = rows[medoid[0]]
        for i in idxs:
            lat = _parse_optional_finite_float(rows[i].get("decimalLatitude"))
            lon = _parse_optional_finite_float(rows[i].get("decimalLongitude"))
            is_q = bool(rows[i].get("is_centroid_or_inst_coord") in {1, True, "1", "True", "true"})
            if lat is None or lon is None:
                rows[i]["decimalLatitude"] = med_lat
                rows[i]["decimalLongitude"] = med_lon
                rows[i]["is_centroid_or_inst_coord"] = 0
                rows[i]["coord_quarantine_reason"] = ""
                rows[i]["georef_qc_status"] = "exsiccatae_consensus_hydrated"
                if not _clean_text(rows[i].get("county")) and _clean_text(ref_row.get("county")):
                    rows[i]["county"] = ref_row["county"]
                rows[i]["curation_audit_flags"] = _append_audit_flag(
                    rows[i].get("curation_audit_flags"), "exsiccatae_coord_consensus_hydrated"
                )
                stats["hydrated_ungeo"] += 1
            else:
                d_km = haversine_distance_km(lat, lon, med_lat, med_lon)
                if d_km > outlier_snap_km or is_q:
                    rows[i]["decimalLatitude"] = med_lat
                    rows[i]["decimalLongitude"] = med_lon
                    rows[i]["is_centroid_or_inst_coord"] = 0
                    rows[i]["coord_quarantine_reason"] = ""
                    rows[i]["georef_qc_status"] = "exsiccatae_consensus_snapped"
                    rows[i]["curation_audit_flags"] = _append_audit_flag(
                        rows[i].get("curation_audit_flags"), "exsiccatae_coord_consensus_snapped"
                    )
                    stats["snapped"] += 1

    return stats


__all__ = (
    "_append_audit_flag", "detect_dms_concatenation_error", "evaluate_polygon_admin_mismatch",
    "detect_empirical_multicollector_centroids", "reconcile_exsiccatae_duplicate_coordinates",
)
