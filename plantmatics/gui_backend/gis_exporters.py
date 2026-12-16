"""GIS exporters (OGC GeoPackage .gpkg, GeoJSON, KML 2.2) and IUCN EOO/AOO geometry helpers."""

from __future__ import annotations

from collections import defaultdict
import json
import math
import os
from pathlib import Path
import sqlite3
import struct
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple
from xml.sax.saxutils import escape as xml_escape

from shapely.geometry import MultiPoint, Polygon

from plantmatics.publication.monograph.iucn_redlist_redaction import (
    EARTH_RADIUS_KM,
    _classify_iucn_b_and_natureserve,
    _compute_min_covering_aoo_km2,
    _project_laea_km,
)

GPKG_MAGIC = b"GP"
WKB_POINT = 1
WKB_POLYGON = 3


def _inverse_laea_km(
    xy_km: Sequence[Tuple[float, float]], lat0_deg: float, lon0_deg: float
) -> List[Tuple[float, float]]:
    """Inverse spherical Lambert Azimuthal Equal-Area `(x_km, y_km)` -> `(lon_deg, lat_deg)`."""
    lat0 = math.radians(lat0_deg)
    lon0 = math.radians(lon0_deg)
    sin_p0, cos_p0 = math.sin(lat0), math.cos(lat0)
    out: List[Tuple[float, float]] = []
    for x, y in xy_km:
        rho = math.hypot(x, y)
        if rho < 1e-9:
            out.append((round(lon0_deg, 6), round(lat0_deg, 6)))
            continue
        arg = max(-1.0, min(1.0, rho / (2.0 * EARTH_RADIUS_KM)))
        c = 2.0 * math.asin(arg)
        sin_c, cos_c = math.sin(c), math.cos(c)
        lat = math.asin(max(-1.0, min(1.0, cos_c * sin_p0 + (y * sin_c * cos_p0) / rho)))
        lon = lon0 + math.atan2(x * sin_c, rho * cos_p0 * cos_c - y * sin_p0 * sin_c)
        lon_d = ((math.degrees(lon) + 180.0) % 360.0) - 180.0
        out.append((round(lon_d, 6), round(math.degrees(lat), 6)))
    return out


def _valid_lon_lat(v: Mapping[str, Any]) -> Optional[Tuple[float, float]]:
    try:
        lon = float(v.get("decimalLongitude"))  # type: ignore[arg-type]
        lat = float(v.get("decimalLatitude"))  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    if not (math.isfinite(lon) and math.isfinite(lat)):
        return None
    if not (-180.0 <= lon <= 180.0 and -90.0 <= lat <= 90.0):
        return None
    if abs(lat) < 1e-5 and abs(lon) < 1e-5:
        return None
    return lon, lat


def compute_taxon_eoo_and_aoo_geometries(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    cell_km: float = 2.0,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Compute per-taxon IUCN EOO convex hull polygons and 2x2 km AOO grid cell polygons (WGS84)."""
    pts_by_tx: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    for v in vouchers:
        tx = str(v.get("species_standardized") or v.get("scientificName") or "Unknown taxon").strip()
        ll = _valid_lon_lat(v)
        if ll is not None:
            pts_by_tx[tx].append((ll[1], ll[0]))  # (lat, lon)

    hulls: List[Dict[str, Any]] = []
    aoo_cells: List[Dict[str, Any]] = []
    for tx, raw_pts in sorted(pts_by_tx.items()):
        uniq = sorted({(round(la, 5), round(lo, 5)) for la, lo in raw_pts})
        if not uniq:
            continue
        lats = [p[0] for p in uniq]
        lons = [p[1] for p in uniq]
        lat0_deg = sorted(lats)[len(lats) // 2]
        lon0_deg = sorted(lons)[len(lons) // 2]
        xy = _project_laea_km(uniq)
        eoo_km2 = round(float(MultiPoint(xy).convex_hull.area), 2) if len(xy) >= 3 else 0.0
        aoo_km2, n_cells = _compute_min_covering_aoo_km2(xy, cell_km=cell_km)
        iucn_cat, g_rank = _classify_iucn_b_and_natureserve(eoo_km2, aoo_km2, len(uniq))

        if len(uniq) >= 3:
            poly = MultiPoint([(lo, la) for la, lo in uniq]).convex_hull
            if isinstance(poly, Polygon) and len(poly.exterior.coords) >= 4:
                ring = [(round(float(x), 6), round(float(y), 6)) for x, y in poly.exterior.coords]
                hulls.append({
                    "taxon": tx,
                    "n_vouchers": len(raw_pts),
                    "n_unique_localities": len(uniq),
                    "eoo_km2": eoo_km2,
                    "aoo_km2": aoo_km2,
                    "aoo_grid_cells": n_cells,
                    "iucn_category": iucn_cat,
                    "natureserve_g_rank": g_rank,
                    "ring": ring,
                })

        seen_cells = sorted({(int(math.floor(x / cell_km)), int(math.floor(y / cell_km))) for x, y in xy})
        for cx, cy in seen_cells:
            x0, y0 = cx * cell_km, cy * cell_km
            corners_xy = [(x0, y0), (x0 + cell_km, y0), (x0 + cell_km, y0 + cell_km), (x0, y0 + cell_km), (x0, y0)]
            ring_ll = _inverse_laea_km(corners_xy, lat0_deg, lon0_deg)
            aoo_cells.append({
                "taxon": tx,
                "cell_id": f"{tx}:{cx}_{cy}",
                "cell_km": cell_km,
                "ring": ring_ll,
            })

    return hulls, aoo_cells


def _gpkg_wkb_point(lon: float, lat: float, srid: int = 4326) -> bytes:
    # GeoPackage Binary Header: magic 'GP', version 0, flags=0x01 (little-endian, no envelope), srid
    header = GPKG_MAGIC + struct.pack("<BBi", 0, 1, srid)
    wkb = struct.pack("<BIdd", 1, WKB_POINT, float(lon), float(lat))
    return header + wkb


def _gpkg_wkb_polygon(ring: Sequence[Tuple[float, float]], srid: int = 4326) -> bytes:
    pts = list(ring)
    if pts and pts[0] != pts[-1]:
        pts.append(pts[0])
    header = GPKG_MAGIC + struct.pack("<BBi", 0, 1, srid)
    buf = bytearray(struct.pack("<BIII", 1, WKB_POLYGON, 1, len(pts)))
    for x, y in pts:
        buf.extend(struct.pack("<dd", float(x), float(y)))
    return header + bytes(buf)


def build_geojson_collection(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    include_eoo_hulls: bool = True,
    include_aoo_grid: bool = False,
) -> Tuple[Dict[str, Any], Dict[str, int]]:
    """Build an RFC 7946 GeoJSON FeatureCollection with vouchers, EOO hulls, and optional AOO cells."""
    features: List[Dict[str, Any]] = []
    n_vouchers = 0
    for v in vouchers:
        ll = _valid_lon_lat(v)
        if ll is None:
            continue
        n_vouchers += 1
        features.append({
            "type": "Feature",
            "geometry": {"type": "Point", "coordinates": [ll[0], ll[1]]},
            "properties": {
                "layer": "voucher",
                "catalogNumber": str(v.get("catalogNumber") or ""),
                "species_standardized": str(v.get("species_standardized") or ""),
                "recommended_taxon": str(v.get("recommended_taxon") or ""),
                "triage_status": str(v.get("triage_status") or ""),
                "institutionCode": str(v.get("institutionCode") or ""),
                "county": str(v.get("county") or ""),
                "stateProvince": str(v.get("stateProvince") or ""),
                "coordinateUncertaintyInMeters": v.get("coordinateUncertaintyInMeters"),
                "is_type_specimen": bool(v.get("is_type_specimen")),
                "determiner_tier": str(v.get("determiner_tier") or ""),
            },
        })

    hulls, aoo_cells = compute_taxon_eoo_and_aoo_geometries(vouchers)
    n_hulls = 0
    if include_eoo_hulls:
        for h in hulls:
            n_hulls += 1
            features.append({
                "type": "Feature",
                "geometry": {"type": "Polygon", "coordinates": [h["ring"]]},
                "properties": {
                    "layer": "taxon_eoo_hull",
                    "taxon": h["taxon"],
                    "n_vouchers": h["n_vouchers"],
                    "n_unique_localities": h["n_unique_localities"],
                    "eoo_km2": h["eoo_km2"],
                    "aoo_km2": h["aoo_km2"],
                    "iucn_category": h["iucn_category"],
                    "natureserve_g_rank": h["natureserve_g_rank"],
                },
            })
    n_aoo = 0
    if include_aoo_grid:
        for c in aoo_cells:
            n_aoo += 1
            features.append({
                "type": "Feature",
                "geometry": {"type": "Polygon", "coordinates": [c["ring"]]},
                "properties": {
                    "layer": "taxon_aoo_cell",
                    "taxon": c["taxon"],
                    "cell_id": c["cell_id"],
                    "cell_km": c["cell_km"],
                },
            })

    fc = {
        "type": "FeatureCollection",
        "name": "Plantmatics_Filtered_Vouchers_and_Ranges",
        "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:OGC:1.3:CRS84"}},
        "features": features,
    }
    return fc, {"n_vouchers": n_vouchers, "n_hulls": n_hulls, "n_aoo_cells": n_aoo}


def build_kml_document(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    include_eoo_hulls: bool = True,
    include_aoo_grid: bool = False,
) -> Tuple[str, Dict[str, int]]:
    """Serialize vouchers, IUCN EOO hulls, and optional AOO cells as OGC KML 2.2."""
    hulls, aoo_cells = compute_taxon_eoo_and_aoo_geometries(vouchers)
    lines: List[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<kml xmlns="http://www.opengis.net/kml/2.2">',
        "  <Document>",
        "    <name>Plantmatics Filtered Herbarium Vouchers &amp; Ranges</name>",
        '    <Style id="pm_voucher"><IconStyle><scale>0.85</scale></IconStyle></Style>',
        '    <Style id="pm_hull"><LineStyle><color>cc7ea33f</color><width>2</width></LineStyle>'
        "<PolyStyle><color>337ea33f</color></PolyStyle></Style>",
        '    <Style id="pm_aoo"><LineStyle><color>cc5ba9d8</color><width>1.5</width></LineStyle>'
        "<PolyStyle><color>445ba9d8</color></PolyStyle></Style>",
        "    <Folder><name>Vouchers</name>",
    ]
    n_vouchers = 0
    for v in vouchers:
        ll = _valid_lon_lat(v)
        if ll is None:
            continue
        n_vouchers += 1
        cat = xml_escape(str(v.get("catalogNumber") or f"voucher_{n_vouchers}"))
        sp = xml_escape(str(v.get("species_standardized") or ""))
        st = xml_escape(str(v.get("triage_status") or ""))
        inst = xml_escape(str(v.get("institutionCode") or ""))
        lines.append(
            f"      <Placemark><name>{cat}</name><styleUrl>#pm_voucher</styleUrl>"
            f"<description>{sp} ({inst}) — {st}</description>"
            f"<ExtendedData>"
            f'<Data name="species_standardized"><value>{sp}</value></Data>'
            f'<Data name="triage_status"><value>{st}</value></Data>'
            f'<Data name="institutionCode"><value>{inst}</value></Data>'
            f"</ExtendedData>"
            f"<Point><coordinates>{ll[0]:.6f},{ll[1]:.6f},0</coordinates></Point></Placemark>"
        )
    lines.append("    </Folder>")

    n_hulls = 0
    if include_eoo_hulls and hulls:
        lines.append("    <Folder><name>Species Range Hulls (IUCN EOO)</name>")
        for h in hulls:
            n_hulls += 1
            coords_s = " ".join(f"{x:.6f},{y:.6f},0" for x, y in h["ring"])
            tx_e = xml_escape(h["taxon"])
            lines.append(
                f"      <Placemark><name>{tx_e} EOO</name><styleUrl>#pm_hull</styleUrl>"
                f"<description>EOO: {h['eoo_km2']} km2 | AOO: {h['aoo_km2']} km2 | IUCN: {h['iucn_category']}</description>"
                f"<Polygon><outerBoundaryIs><LinearRing><coordinates>{coords_s}</coordinates>"
                f"</LinearRing></outerBoundaryIs></Polygon></Placemark>"
            )
        lines.append("    </Folder>")

    n_aoo = 0
    if include_aoo_grid and aoo_cells:
        lines.append("    <Folder><name>IUCN 2x2 km AOO Grid Cells</name>")
        for c in aoo_cells:
            n_aoo += 1
            coords_s = " ".join(f"{x:.6f},{y:.6f},0" for x, y in c["ring"])
            cid_e = xml_escape(c["cell_id"])
            lines.append(
                f"      <Placemark><name>{cid_e}</name><styleUrl>#pm_aoo</styleUrl>"
                f"<Polygon><outerBoundaryIs><LinearRing><coordinates>{coords_s}</coordinates>"
                f"</LinearRing></outerBoundaryIs></Polygon></Placemark>"
            )
        lines.append("    </Folder>")

    lines.extend(["  </Document>", "</kml>"])
    return "\n".join(lines) + "\n", {"n_vouchers": n_vouchers, "n_hulls": n_hulls, "n_aoo_cells": n_aoo}


def write_geopackage(
    dest_path: Path,
    vouchers: Sequence[Mapping[str, Any]],
    *,
    include_eoo_hulls: bool = True,
    include_aoo_grid: bool = False,
) -> Dict[str, int]:
    """Write an OGC GeoPackage 1.2+ SQLite database readable directly in QGIS, ArcGIS, and R sf."""
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.parent / f"{dest_path.name}.{os.getpid()}.tmp"
    if tmp_path.exists():
        tmp_path.unlink()

    hulls, aoo_cells = compute_taxon_eoo_and_aoo_geometries(vouchers)
    valid_vouchers = [(v, ll) for v in vouchers if (ll := _valid_lon_lat(v)) is not None]
    conn = sqlite3.connect(str(tmp_path))
    try:
        conn.execute("PRAGMA application_id = 1196444487;")  # 'GPKG'
        conn.execute("PRAGMA user_version = 10200;")
        conn.executescript(
            """
            CREATE TABLE gpkg_spatial_ref_sys (
                srs_name TEXT NOT NULL, srs_id INTEGER NOT NULL PRIMARY KEY,
                organization TEXT NOT NULL, organization_coordsys_id INTEGER NOT NULL,
                definition TEXT NOT NULL, description TEXT
            );
            CREATE TABLE gpkg_contents (
                table_name TEXT NOT NULL PRIMARY KEY, data_type TEXT NOT NULL,
                identifier TEXT UNIQUE, description TEXT DEFAULT '',
                last_change DATETIME NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ','now')),
                min_x DOUBLE, min_y DOUBLE, max_x DOUBLE, max_y DOUBLE, srs_id INTEGER
            );
            CREATE TABLE gpkg_geometry_columns (
                table_name TEXT NOT NULL, column_name TEXT NOT NULL,
                geometry_type_name TEXT NOT NULL, srs_id INTEGER NOT NULL,
                z TINYINT NOT NULL, m TINYINT NOT NULL,
                PRIMARY KEY (table_name, column_name)
            );
            """
        )
        wgs84_wkt = (
            'GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],'
            'PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]]'
        )
        conn.executemany(
            "INSERT INTO gpkg_spatial_ref_sys VALUES (?, ?, ?, ?, ?, ?);",
            [
                ("Undefined cartesian SRS", -1, "NONE", -1, "undefined", None),
                ("Undefined geographic SRS", 0, "NONE", 0, "undefined", None),
                ("WGS 84 geodetic", 4326, "EPSG", 4326, wgs84_wkt, "longitude/latitude WGS84"),
            ],
        )

        # Layer 1: vouchers (POINT)
        conn.execute(
            """
            CREATE TABLE vouchers (
                fid INTEGER PRIMARY KEY AUTOINCREMENT, geom BLOB,
                catalogNumber TEXT, species_standardized TEXT, recommended_taxon TEXT,
                triage_status TEXT, institutionCode TEXT, county TEXT, stateProvince TEXT,
                decimalLatitude REAL, decimalLongitude REAL, coordinateUncertaintyInMeters REAL,
                is_type_specimen INTEGER, determiner_tier TEXT
            );
            """
        )
        xs = [ll[0] for _, ll in valid_vouchers] or [-180.0, 180.0]
        ys = [ll[1] for _, ll in valid_vouchers] or [-90.0, 90.0]
        conn.execute(
            "INSERT INTO gpkg_contents (table_name, data_type, identifier, description, min_x, min_y, max_x, max_y, srs_id) "
            "VALUES ('vouchers', 'features', 'vouchers', 'Plantmatics filtered herbarium vouchers', ?, ?, ?, ?, 4326);",
            (min(xs), min(ys), max(xs), max(ys)),
        )
        conn.execute("INSERT INTO gpkg_geometry_columns VALUES ('vouchers', 'geom', 'POINT', 4326, 0, 0);")
        conn.executemany(
            "INSERT INTO vouchers (geom, catalogNumber, species_standardized, recommended_taxon, triage_status, "
            "institutionCode, county, stateProvince, decimalLatitude, decimalLongitude, coordinateUncertaintyInMeters, "
            "is_type_specimen, determiner_tier) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);",
            [
                (
                    _gpkg_wkb_point(ll[0], ll[1]),
                    str(v.get("catalogNumber") or ""),
                    str(v.get("species_standardized") or ""),
                    str(v.get("recommended_taxon") or ""),
                    str(v.get("triage_status") or ""),
                    str(v.get("institutionCode") or ""),
                    str(v.get("county") or ""),
                    str(v.get("stateProvince") or ""),
                    ll[1],
                    ll[0],
                    float(v["coordinateUncertaintyInMeters"]) if v.get("coordinateUncertaintyInMeters") is not None else None,
                    1 if v.get("is_type_specimen") else 0,
                    str(v.get("determiner_tier") or ""),
                )
                for v, ll in valid_vouchers
            ],
        )

        # Layer 2: taxon_eoo_hulls (POLYGON)
        n_hulls = 0
        if include_eoo_hulls and hulls:
            conn.execute(
                """
                CREATE TABLE taxon_eoo_hulls (
                    fid INTEGER PRIMARY KEY AUTOINCREMENT, geom BLOB,
                    taxon TEXT, n_vouchers INTEGER, n_unique_localities INTEGER,
                    eoo_km2 REAL, aoo_km2 REAL, iucn_category TEXT, natureserve_g_rank TEXT
                );
                """
            )
            hxs = [p[0] for h in hulls for p in h["ring"]]
            hys = [p[1] for h in hulls for p in h["ring"]]
            conn.execute(
                "INSERT INTO gpkg_contents (table_name, data_type, identifier, description, min_x, min_y, max_x, max_y, srs_id) "
                "VALUES ('taxon_eoo_hulls', 'features', 'taxon_eoo_hulls', 'IUCN EOO convex hulls', ?, ?, ?, ?, 4326);",
                (min(hxs), min(hys), max(hxs), max(hys)),
            )
            conn.execute("INSERT INTO gpkg_geometry_columns VALUES ('taxon_eoo_hulls', 'geom', 'POLYGON', 4326, 0, 0);")
            conn.executemany(
                "INSERT INTO taxon_eoo_hulls (geom, taxon, n_vouchers, n_unique_localities, eoo_km2, aoo_km2, iucn_category, natureserve_g_rank) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?);",
                [
                    (
                        _gpkg_wkb_polygon(h["ring"]), h["taxon"], h["n_vouchers"],
                        h["n_unique_localities"], h["eoo_km2"], h["aoo_km2"],
                        h["iucn_category"], h["natureserve_g_rank"],
                    )
                    for h in hulls
                ],
            )
            n_hulls = len(hulls)

        # Layer 3: taxon_aoo_grid (POLYGON)
        n_aoo = 0
        if include_aoo_grid and aoo_cells:
            conn.execute(
                "CREATE TABLE taxon_aoo_grid (fid INTEGER PRIMARY KEY AUTOINCREMENT, geom BLOB, taxon TEXT, cell_id TEXT, cell_km REAL);"
            )
            axs = [p[0] for c in aoo_cells for p in c["ring"]]
            ays = [p[1] for c in aoo_cells for p in c["ring"]]
            conn.execute(
                "INSERT INTO gpkg_contents (table_name, data_type, identifier, description, min_x, min_y, max_x, max_y, srs_id) "
                "VALUES ('taxon_aoo_grid', 'features', 'taxon_aoo_grid', 'IUCN 2x2 km AOO cells', ?, ?, ?, ?, 4326);",
                (min(axs), min(ays), max(axs), max(ays)),
            )
            conn.execute("INSERT INTO gpkg_geometry_columns VALUES ('taxon_aoo_grid', 'geom', 'POLYGON', 4326, 0, 0);")
            conn.executemany(
                "INSERT INTO taxon_aoo_grid (geom, taxon, cell_id, cell_km) VALUES (?, ?, ?, ?);",
                [(_gpkg_wkb_polygon(c["ring"]), c["taxon"], c["cell_id"], c["cell_km"]) for c in aoo_cells],
            )
            n_aoo = len(aoo_cells)
        conn.commit()
    finally:
        conn.close()

    os.replace(tmp_path, dest_path)
    return {"n_vouchers": len(valid_vouchers), "n_hulls": n_hulls, "n_aoo_cells": n_aoo}


def export_map_gis_file(
    *,
    fmt: str,
    vouchers: Sequence[Mapping[str, Any]],
    output_dir: Path,
    filename_stem: str = "plantmatics_vouchers",
    include_eoo_hulls: bool = True,
    include_aoo_grid: bool = False,
) -> Dict[str, Any]:
    """Export filtered vouchers & range hulls to GeoPackage (.gpkg), GeoJSON (.geojson), or KML (.kml)."""
    clean_fmt = str(fmt or "geojson").strip().lower().lstrip(".")
    if clean_fmt not in {"gpkg", "geojson", "kml"}:
        raise ValueError(f"Unsupported GIS export format '{fmt}'. Choose from gpkg, geojson, or kml.")
    safe_stem = "".join(ch if (ch.isalnum() or ch in {"_", "-"}) else "_" for ch in filename_stem).strip("_") or "plantmatics_vouchers"
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / f"{safe_stem}.{clean_fmt}"

    inline_text: Optional[str] = None
    if clean_fmt == "geojson":
        fc, counts = build_geojson_collection(vouchers, include_eoo_hulls=include_eoo_hulls, include_aoo_grid=include_aoo_grid)
        inline_text = json.dumps(fc, indent=2) + "\n"
        tmp = dest.parent / f"{dest.name}.{os.getpid()}.tmp"
        tmp.write_text(inline_text, encoding="utf-8")
        os.replace(tmp, dest)
    elif clean_fmt == "kml":
        inline_text, counts = build_kml_document(vouchers, include_eoo_hulls=include_eoo_hulls, include_aoo_grid=include_aoo_grid)
        tmp = dest.parent / f"{dest.name}.{os.getpid()}.tmp"
        tmp.write_text(inline_text, encoding="utf-8")
        os.replace(tmp, dest)
    else:
        counts = write_geopackage(dest, vouchers, include_eoo_hulls=include_eoo_hulls, include_aoo_grid=include_aoo_grid)

    return {
        "format": clean_fmt,
        "filename": dest.name,
        "path": str(dest.resolve()),
        "size_bytes": dest.stat().st_size,
        **counts,
        "inline_text": inline_text,
    }
