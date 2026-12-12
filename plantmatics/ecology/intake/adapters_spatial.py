"""Spatial occurrence parsers, coordinate quarantine audit, and raster/vector overlap inspection."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import datetime
import json
import math
from pathlib import Path
import re
import struct
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple
import xml.etree.ElementTree as ET
import zipfile

import pandas as pd

from plantmatics.harvest.spatial.coord_hygiene_utils import evaluate_coordinate_centroid_quarantine

_DMS_PAT = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*[°d:\s]\s*(\d+(?:\.\d+)?)?\s*['m:\s]?\s*(\d+(?:\.\d+)?)?\s*[\"s]?\s*([NSEW])?\s*$", re.I)


@dataclass
class OccurrenceRecord:
    """Normalized ecological occurrence with coordinate hygiene status."""

    record_id: str
    catalogNumber: str
    species_standardized: str
    decimalLatitude: Optional[float] = None
    decimalLongitude: Optional[float] = None
    coordinateUncertaintyInMeters: Optional[float] = None
    eventDate: str = ""
    doy: Optional[int] = None
    phenophase: str = ""
    type_status: str = ""
    quarantined: bool = False
    quarantine_reason: str = ""
    user_override: str = "auto"

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def parse_coord_value(raw: Any) -> Optional[float]:
    """Parse decimal degree or DMS coordinate string (`35°54'47\"N`) into signed float."""
    if raw is None or (isinstance(raw, float) and math.isnan(raw)):
        return None
    s = str(raw).strip()
    if not s or s.lower() in ("na", "nan", "null", "none"):
        return None
    try:
        fv = float(s)
        return fv if math.isfinite(fv) else None
    except ValueError:
        pass
    m = _DMS_PAT.match(s)
    if not m:
        return None
    deg = abs(float(m.group(1)))
    mins = float(m.group(2) or 0.0)
    secs = float(m.group(3) or 0.0)
    hemi = (m.group(4) or "").upper()
    val = deg + mins / 60.0 + secs / 3600.0
    if s.startswith("-") or hemi in ("S", "W"):
        val = -val
    return round(val, 6)


def parse_doy_from_date(raw: Any) -> Optional[int]:
    """Extract day-of-year (`1..366`) from ISO or common herbarium date strings."""
    s = str(raw or "").strip()
    if not s:
        return None
    m = re.search(r"(\d{4})[-/](\d{1,2})[-/](\d{1,2})", s)
    if m:
        try:
            dt = datetime(int(m.group(1)), int(m.group(2)), int(m.group(3)))
            return dt.timetuple().tm_yday
        except ValueError:
            return None
    return None


def parse_occurrence_csv(path: Path) -> List[OccurrenceRecord]:
    """Parse GBIF, iDigBio, SERNEC, iNaturalist, or custom CSV/TSV occurrence tables."""
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    if df.empty:
        return []
    cmap = {str(c).strip().lower(): c for c in df.columns}
    def _pick(*names: str) -> Optional[str]:
        return next((cmap[n] for n in names if n in cmap), None)

    c_cat = _pick("catalognumber", "voucher", "record_id", "gbifid", "id", "occurrenceid")
    c_sp = _pick("species_standardized", "scientificname", "species", "taxon", "name")
    c_lat = _pick("decimallatitude", "latitude", "lat", "y")
    c_lon = _pick("decimallongitude", "longitude", "lon", "lng", "long", "x")
    c_unc = _pick("coordinateuncertaintyinmeters", "coordinateuncertainty", "uncertainty_m", "uncertainty")
    c_dt = _pick("eventdate", "date", "observed_on", "collection_date")
    c_doy = _pick("doy", "day_of_year", "anthesis_doy")
    c_ph = _pick("phenophase", "reproductivecondition", "flowering_stage")
    c_ty = _pick("type_status", "typestatus")

    out: List[OccurrenceRecord] = []
    for idx, rec in enumerate(df.to_dict("records"), start=1):
        cat = str(rec.get(c_cat, "")).strip() if c_cat else f"OCC_{idx:04d}"
        sp = str(rec.get(c_sp, "")).strip() if c_sp else ""
        lat = parse_coord_value(rec.get(c_lat)) if c_lat else None
        lon = parse_coord_value(rec.get(c_lon)) if c_lon else None
        unc = None
        if c_unc and rec.get(c_unc):
            try:
                unc = float(rec[c_unc])
            except ValueError:
                pass
        ev_dt = str(rec.get(c_dt, "")).strip() if c_dt else ""
        doy = None
        if c_doy and rec.get(c_doy):
            try:
                dv = int(float(rec[c_doy]))
                if 1 <= dv <= 366:
                    doy = dv
            except ValueError:
                pass
        if doy is None and ev_dt:
            doy = parse_doy_from_date(ev_dt)
        out.append(OccurrenceRecord(
            record_id=cat or f"OCC_{idx:04d}", catalogNumber=cat, species_standardized=sp,
            decimalLatitude=lat, decimalLongitude=lon, coordinateUncertaintyInMeters=unc,
            eventDate=ev_dt, doy=doy,
            phenophase=str(rec.get(c_ph, "")).strip() if c_ph else "",
            type_status=str(rec.get(c_ty, "")).strip() if c_ty else "",
        ))
    return out


def parse_occurrence_file(path: Path, format_id: str) -> List[OccurrenceRecord]:
    """Parse occurrences from CSV/TSV, DwC-A `.zip`, GeoJSON points, GPX, or KML."""
    if format_id == "occurrence_csv":
        return parse_occurrence_csv(path)
    if format_id == "dwca_zip":
        with zipfile.ZipFile(path, "r") as zf:
            target = next((n for n in zf.namelist() if n.lower().endswith(("occurrence.txt", "occurrences.csv", "occurrence.csv"))), None)
            if not target:
                return []
            raw_txt = zf.read(target).decode("utf-8-sig", errors="replace")
            tmp_p = path.parent / f".{path.stem}_occ.tsv"
            tmp_p.write_text(raw_txt, encoding="utf-8")
            try:
                return parse_occurrence_csv(tmp_p)
            finally:
                tmp_p.unlink(missing_ok=True)
    if format_id == "geojson_points":
        obj = json.loads(path.read_text(encoding="utf-8-sig", errors="replace"))
        out: List[OccurrenceRecord] = []
        for idx, feat in enumerate(obj.get("features") or [], start=1):
            geom = feat.get("geometry") or {}
            coords = geom.get("coordinates") or []
            props = feat.get("properties") or {}
            if len(coords) >= 2:
                out.append(OccurrenceRecord(
                    record_id=str(props.get("catalogNumber") or props.get("id") or f"GJ_{idx:04d}"),
                    catalogNumber=str(props.get("catalogNumber") or props.get("id") or ""),
                    species_standardized=str(props.get("species_standardized") or props.get("species") or props.get("taxon") or ""),
                    decimalLatitude=float(coords[1]), decimalLongitude=float(coords[0]),
                    eventDate=str(props.get("eventDate") or ""), doy=parse_doy_from_date(props.get("eventDate")),
                ))
        return out
    if format_id == "gpx":
        tree = ET.parse(path)
        out = []
        for idx, elem in enumerate(tree.getroot().iter(), start=1):
            if elem.tag.lower().endswith("wpt") and "lat" in elem.attrib and "lon" in elem.attrib:
                name_el = next((c for c in elem if c.tag.lower().endswith("name")), None)
                nm = (name_el.text or "").strip() if name_el is not None else f"WPT_{idx:04d}"
                out.append(OccurrenceRecord(
                    record_id=nm, catalogNumber=nm, species_standardized=nm.replace("_", " "),
                    decimalLatitude=float(elem.attrib["lat"]), decimalLongitude=float(elem.attrib["lon"]),
                ))
        return out
    if format_id == "kml":
        tree = ET.parse(path)
        out = []
        for idx, elem in enumerate(tree.getroot().iter(), start=1):
            if elem.tag.lower().endswith("placemark"):
                nm_el = next((c for c in elem.iter() if c.tag.lower().endswith("name")), None)
                co_el = next((c for c in elem.iter() if c.tag.lower().endswith("coordinates")), None)
                if co_el is not None and co_el.text:
                    parts = co_el.text.strip().split()[0].split(",")
                    if len(parts) >= 2:
                        nm = (nm_el.text or "").strip() if nm_el is not None else f"KML_{idx:04d}"
                        out.append(OccurrenceRecord(
                            record_id=nm, catalogNumber=nm, species_standardized=nm.replace("_", " "),
                            decimalLatitude=float(parts[1]), decimalLongitude=float(parts[0]),
                        ))
        return out
    return []


def audit_occurrence_coordinates(
    records: Sequence[OccurrenceRecord],
    *,
    max_uncertainty_m: float = 5000.0,
    auto_quarantine: bool = True,
    point_overrides: Optional[Mapping[str, str]] = None,
) -> Tuple[List[OccurrenceRecord], Dict[str, int]]:
    """Flag centroids, institutions, zero-zero/OOB, and high-uncertainty records with optional overrides."""
    ov = {str(k): str(v).strip().lower() for k, v in (point_overrides or {}).items()}
    out: List[OccurrenceRecord] = []
    stats = {"total": len(records), "clean_georef": 0, "quarantined_centroid": 0, "quarantined_uncertainty": 0, "ungeoreferenced": 0, "with_dates": 0}
    for rec in records:
        if rec.doy is not None:
            stats["with_dates"] += 1
        user_ov = ov.get(rec.record_id, rec.user_override or "auto")
        if rec.decimalLatitude is None or rec.decimalLongitude is None:
            stats["ungeoreferenced"] += 1
            out.append(OccurrenceRecord(**{**rec.to_dict(), "quarantined": True, "quarantine_reason": "ungeoreferenced", "user_override": user_ov}))
            continue
        la, lo = float(rec.decimalLatitude), float(rec.decimalLongitude)
        q_flag, q_reason = False, ""
        if not (-90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0) or (abs(la) < 1e-4 and abs(lo) < 1e-4):
            q_flag, q_reason = True, "zero_or_out_of_bounds"
            stats["quarantined_centroid"] += 1
        elif rec.coordinateUncertaintyInMeters is not None and rec.coordinateUncertaintyInMeters > float(max_uncertainty_m):
            q_flag, q_reason = True, f"uncertainty_gt_{int(max_uncertainty_m)}m"
            stats["quarantined_uncertainty"] += 1
        else:
            is_cent, reason = evaluate_coordinate_centroid_quarantine(la, lo, rec.coordinateUncertaintyInMeters)
            if is_cent:
                q_flag, q_reason = True, reason or "political_centroid_or_institution"
                stats["quarantined_centroid"] += 1

        if user_ov == "keep":
            q_flag = False
        elif user_ov == "exclude":
            q_flag, q_reason = True, "manual_exclude"
        elif not auto_quarantine and q_reason not in ("zero_or_out_of_bounds", "manual_exclude"):
            q_flag = False

        if not q_flag:
            stats["clean_georef"] += 1
        out.append(OccurrenceRecord(**{**rec.to_dict(), "quarantined": q_flag, "quarantine_reason": q_reason, "user_override": user_ov}))
    return out, stats


def inspect_raster_spatial_bounds(path: Path, format_id: str) -> Dict[str, Any]:
    """Read raster bounding box, resolution, and CRS cleanly (pure-Python ASC/GeoTIFF IFD reader)."""
    info: Dict[str, Any] = {"crs": "", "bbox": None, "resolution_m": None, "n_bands": 1}
    if format_id == "esri_ascii_grid":
        hdr: Dict[str, float] = {}
        for ln in path.read_text(encoding="utf-8-sig", errors="replace").splitlines()[:10]:
            parts = ln.split()
            if len(parts) >= 2:
                try:
                    hdr[parts[0].lower()] = float(parts[1])
                except ValueError:
                    pass
        if {"ncols", "nrows", "cellsize"} <= set(hdr):
            cs = hdr["cellsize"]
            xmin = hdr.get("xllcorner", hdr.get("xllcenter", 0.0) - 0.5 * cs)
            ymin = hdr.get("yllcorner", hdr.get("yllcenter", 0.0) - 0.5 * cs)
            xmax = xmin + hdr["ncols"] * cs
            ymax = ymin + hdr["nrows"] * cs
            info.update({"crs": "EPSG:4326", "bbox": (round(xmin, 5), round(ymin, 5), round(xmax, 5), round(ymax, 5)), "resolution_m": round(cs * 111320.0 if cs < 10.0 else cs, 1)})
            return info

    if format_id == "geotiff":
        # Lightweight pure-Python GeoTIFF IFD parser for ModelPixelScale (33550) & ModelTiepoint (33922)
        try:
            raw = path.read_bytes()
            if len(raw) >= 16 and raw[:2] in (b"II", b"MM"):
                bo = "<" if raw[:2] == b"II" else ">"
                ifd_off = struct.unpack(f"{bo}I", raw[4:8])[0]
                n_tags = struct.unpack(f"{bo}H", raw[ifd_off : ifd_off + 2])[0]
                width = height = 0
                scale = tie = None
                for i in range(n_tags):
                    ep = ifd_off + 2 + i * 12
                    if ep + 12 > len(raw):
                        break
                    tag, typ, cnt, val_off = struct.unpack(f"{bo}HHII", raw[ep : ep + 12])
                    if tag == 256:
                        width = val_off if typ == 4 else struct.unpack(f"{bo}H", raw[ep + 8 : ep + 10])[0]
                    elif tag == 257:
                        height = val_off if typ == 4 else struct.unpack(f"{bo}H", raw[ep + 8 : ep + 10])[0]
                    elif tag == 33550 and cnt >= 2 and val_off + cnt * 8 <= len(raw):
                        scale = struct.unpack(f"{bo}{cnt}d", raw[val_off : val_off + cnt * 8])
                    elif tag == 33922 and cnt >= 6 and val_off + cnt * 8 <= len(raw):
                        tie = struct.unpack(f"{bo}{cnt}d", raw[val_off : val_off + cnt * 8])
                if width > 0 and height > 0 and scale and tie:
                    xmin, ymax = tie[3], tie[4]
                    xmax = xmin + width * scale[0]
                    ymin = ymax - height * scale[1]
                    res_m = round(scale[0] * 111320.0 if abs(scale[0]) < 10.0 else abs(scale[0]), 1)
                    info.update({"crs": "EPSG:4326", "bbox": (round(xmin, 5), round(ymin, 5), round(xmax, 5), round(ymax, 5)), "resolution_m": res_m})
        except Exception:
            pass
    return info


def compute_bbox_overlap_pct(
    cohort_bbox: Optional[Sequence[float]],
    layer_bbox: Optional[Sequence[float]],
) -> Optional[float]:
    """Return percentage (`0..100`) of `cohort_bbox` covered by `layer_bbox`."""
    if not cohort_bbox or not layer_bbox or len(cohort_bbox) < 4 or len(layer_bbox) < 4:
        return None
    cx1, cy1, cx2, cy2 = [float(v) for v in cohort_bbox[:4]]
    lx1, ly1, lx2, ly2 = [float(v) for v in layer_bbox[:4]]
    c_area = max(1e-9, (cx2 - cx1) * (cy2 - cy1))
    ix = max(0.0, min(cx2, lx2) - max(cx1, lx1))
    iy = max(0.0, min(cy2, ly2) - max(cy1, ly1))
    return round(min(100.0, max(0.0, (ix * iy / c_area) * 100.0)), 1)
