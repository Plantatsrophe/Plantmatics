"""Content-based format sniffer for spatial rasters, vectors, occurrences, and field/lab ecology tables."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
import json
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union
import zipfile

from plantmatics.core.config.config import resolve_max_workers

_FUTURE_TOKENS = ("cmip6", "ssp126", "ssp245", "ssp370", "ssp585", "2050", "2070", "2080", "2100", "future")
_PALEO_TOKENS = ("lgm", "21k", "midholocene", "mid_holocene", "paleo", "pleistocene", "last_glacial")
_SOIL_TOKENS = ("soil", "phh2o", "sand", "clay", "silt", "cec", "soc", "solus", "ssurgo", "polaris", "edaphic")
_TERRAIN_TOKENS = ("dem", "elev", "slope", "aspect", "tpi", "twi", "fabdem", "3dep", "topo", "hli")
_LITH_TOKENS = ("sgmc", "glim", "litho", "geol", "bedrock", "outcrop", "serpentine", "karst")
_WETLAND_TOKENS = ("nwi", "wetland", "hydro", "water", "flood", "marsh", "bog")
_CLIMATE_TOKENS = ("chelsa", "worldclim", "bio1", "bio12", "prec", "temp", "tas", "vpd", "pet", "aridity", "clim")
_TRANSIENT_EXTS = (".tmp", ".part", ".crdownload", ".aux.xml", ".ovr", ".shx", ".dbf", ".prj", ".cpg", ".sbn", ".sbx")


@dataclass(frozen=True)
class DetectedEcologicalFile:
    """Sniffed metadata for one ecological raster, vector, occurrence, or field/lab table."""

    path: str
    filename: str
    format_id: str
    family: str
    domain: str
    var_type: str = "continuous"
    crs: str = ""
    bbox: Optional[Tuple[float, float, float, float]] = None
    resolution_m: Optional[float] = None
    n_bands: int = 1
    estimated_rows: int = 0
    size_bytes: int = 0
    summary: str = ""
    warnings: Tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["bbox"] = list(self.bbox) if self.bbox is not None else None
        d["warnings"] = list(self.warnings)
        return d


def infer_spatial_domain(name: str) -> Tuple[str, str]:
    """Infer `(domain, var_type)` from layer filename tokens."""
    low = name.lower()
    if any(t in low for t in _FUTURE_TOKENS):
        return "future_climate", "continuous"
    if any(t in low for t in _PALEO_TOKENS):
        return "paleo_climate", "continuous"
    if any(t in low for t in _LITH_TOKENS):
        return "lithology", "categorical"
    if any(t in low for t in _WETLAND_TOKENS):
        return "wetland", "categorical"
    if any(t in low for t in _SOIL_TOKENS):
        return "soil", "continuous"
    if any(t in low for t in _TERRAIN_TOKENS):
        return "terrain", "continuous"
    if any(t in low for t in _CLIMATE_TOKENS):
        return "climate", "continuous"
    return "custom", "continuous"


def _peek_header(path: Path, max_lines: int = 35) -> Tuple[bytes, List[str]]:
    try:
        with open(path, "rb") as fh:
            magic = fh.read(16)
    except OSError:
        return b"", []
    if magic.startswith((b"II*\x00", b"MM\x00*", b"II+\x00", b"MM\x00+", b"CDF", b"\x89HDF", b"SQLite format 3", b"PK\x03\x04", b"\x00\x00\x27\x0a")):
        return magic, []
    lines: List[str] = []
    try:
        with open(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            for _ in range(max_lines):
                ln = fh.readline()
                if not ln:
                    break
                lines.append(ln.rstrip("\r\n"))
    except OSError:
        pass
    return magic, lines


def _sniff_csv_tsv(path: Path, lines: List[str], size_b: int) -> DetectedEcologicalFile:
    non_empty = [ln for ln in lines if ln.strip() and not ln.strip().startswith("#")]
    if not non_empty:
        return DetectedEcologicalFile(str(path), path.name, "unknown_table", "occurrences", "custom", "tabular", size_bytes=size_b)
    hdr = non_empty[0]
    sep = "\t" if hdr.count("\t") >= hdr.count(",") else ","
    cols = [c.strip().strip('"').lower() for c in hdr.split(sep)]
    cset = set(cols)
    low = path.name.lower()
    n_est = max(0, len(non_empty) - 1)

    # 1. Lab soil chemistry / substrate assays
    soil_cols = {"soil_ph", "ph", "ph_h2o", "ph_cacl2", "ca_ppm", "mg_ppm", "ca_mg_ratio", "ec_us", "ec_ds", "organic_matter", "soil_n", "soil_p", "soil_k", "soil_moisture", "substrate_type", "substrate"}
    if (cset & soil_cols) and ("lab" in low or "soil" in low or "chem" in low or "edaph" in low or len(cset & soil_cols) >= 2):
        return DetectedEcologicalFile(
            str(path), path.name, "lab_soil_chemistry", "field_soil", "soil", "tabular",
            estimated_rows=n_est, size_bytes=size_b, summary="In-situ lab soil chemistry & substrate assay table",
        )

    # 2. Microclimate / canopy / logger table
    micro_cols = {"canopy_openness", "canopy_cover", "par_umol", "vpd_kpa", "soil_temp", "soil_temp_c", "air_temp_c", "micro_rh", "snowmelt_doy", "light_lux", "logger_id"}
    if (cset & micro_cols) or any(t in low for t in ("microclim", "hobo", "logger", "canopy")):
        return DetectedEcologicalFile(
            str(path), path.name, "microclimate_logger", "microclimate", "climate", "tabular",
            estimated_rows=n_est, size_bytes=size_b, summary="In-situ microclimate & canopy logger data",
        )

    # 3. Phenology & pollinator field log
    pheno_cols = {"pollinator", "pollinator_guild", "visitor_guild", "phenophase", "anthesis_doy", "flowering_doy", "flowering_date", "sporulation_date"}
    if (cset & pheno_cols) and not ({"decimallatitude", "decimallongitude"} <= cset):
        return DetectedEcologicalFile(
            str(path), path.name, "phenology_pollinator", "phenology_pollinator", "biotic", "tabular",
            estimated_rows=n_est, size_bytes=size_b, summary="Field phenology & pollinator guild observations",
        )

    # 4. Community / associate-species plot matrix
    comm_hints = ("community", "assoc", "plot", "veg", "braun", "cooccur", "species_matrix")
    sp_like_cols = [c for c in cols[1:] if re.match(r"^[a-z]+[_ ][a-z]{3,}$", c)]
    if any(t in low for t in comm_hints) or (len(sp_like_cols) >= 4 and not ({"decimallatitude", "latitude", "lat"} & cset)):
        return DetectedEcologicalFile(
            str(path), path.name, "community_matrix", "community", "biotic", "tabular",
            estimated_rows=n_est, size_bytes=size_b, summary=f"Associate-species community matrix ({max(1, len(cols) - 1)} taxa)",
        )

    # 5. Occurrence / locality table (GBIF, iDigBio, SERNEC, iNaturalist, DMS, or UTM)
    lat_hit = bool(cset & {"decimallatitude", "latitude", "lat", "y", "northing", "utm_n"})
    lon_hit = bool(cset & {"decimallongitude", "longitude", "lon", "lng", "long", "x", "easting", "utm_e"})
    if lat_hit and lon_hit:
        return DetectedEcologicalFile(
            str(path), path.name, "occurrence_csv", "occurrences", "occurrences", "tabular",
            crs="EPSG:4326", estimated_rows=n_est, size_bytes=size_b, summary="Georeferenced occurrence & locality table",
        )

    return DetectedEcologicalFile(
        str(path), path.name, "phenology_pollinator" if (cset & {"eventdate", "doy"}) else "unknown_table",
        "phenology_pollinator" if (cset & {"eventdate", "doy"}) else "occurrences",
        "biotic" if (cset & {"eventdate", "doy"}) else "custom", "tabular",
        estimated_rows=n_est, size_bytes=size_b, summary="Tabular ecological dataset",
    )


def sniff_ecological_file(path: Union[str, Path]) -> DetectedEcologicalFile:
    """Classify any spatial raster, vector, occurrence archive, or ecological CSV by content."""
    p = Path(path)
    low = p.name.lower()
    size_b = p.stat().st_size if p.is_file() else 0
    if any(low.endswith(ext) for ext in _TRANSIENT_EXTS):
        return DetectedEcologicalFile(str(p), p.name, "ignored_sidecar", "occurrences", "custom", size_bytes=size_b)

    magic, lines = _peek_header(p)
    dom, vtype = infer_spatial_domain(p.name)

    # 1. GeoTIFF / COG / BigTIFF
    if magic.startswith((b"II*\x00", b"MM\x00*", b"II+\x00", b"MM\x00+")) or low.endswith((".tif", ".tiff", ".cog")):
        fam = "scenario_raster" if dom in ("future_climate", "paleo_climate") else "raster"
        return DetectedEcologicalFile(str(p), p.name, "geotiff", fam, dom, vtype, size_bytes=size_b, summary=f"GeoTIFF raster ({dom}, {vtype})")

    # 2. NetCDF climate / scenario stack
    if magic.startswith((b"CDF", b"\x89HDF")) and low.endswith((".nc", ".nc4", ".cdf")):
        fam = "scenario_raster" if dom in ("future_climate", "paleo_climate") else "raster"
        return DetectedEcologicalFile(str(p), p.name, "netcdf", fam, dom, "continuous", size_bytes=size_b, summary=f"NetCDF multi-band raster ({dom})")

    # 3. GeoPackage (vector or raster)
    if magic.startswith(b"SQLite format 3") and low.endswith(".gpkg"):
        vdom = "lithology" if dom == "custom" and "geol" in low else dom
        return DetectedEcologicalFile(str(p), p.name, "geopackage", "vector", vdom, "categorical", size_bytes=size_b, summary=f"OGC GeoPackage vector ({vdom})")

    # 4. Shapefile (.shp)
    if magic.startswith(b"\x00\x00\x27\x0a") or low.endswith(".shp"):
        return DetectedEcologicalFile(str(p), p.name, "shapefile", "vector", dom, "categorical", size_bytes=size_b, summary=f"ESRI Shapefile vector ({dom})")

    # 5. ZIP archive: Darwin Core Archive (DwC-A) vs zipped Shapefile
    if magic.startswith(b"PK\x03\x04") and low.endswith(".zip"):
        try:
            with zipfile.ZipFile(p, "r") as zf:
                names_l = [n.lower() for n in zf.namelist()]
                if any(n.endswith(("meta.xml", "occurrence.txt", "occurrences.csv")) for n in names_l):
                    return DetectedEcologicalFile(str(p), p.name, "dwca_zip", "occurrences", "occurrences", "tabular", crs="EPSG:4326", size_bytes=size_b, summary="Darwin Core Archive (DwC-A) occurrence bundle")
                if any(n.endswith(".shp") for n in names_l):
                    return DetectedEcologicalFile(str(p), p.name, "shapefile_zip", "vector", dom, "categorical", size_bytes=size_b, summary=f"Zipped ESRI Shapefile ({dom})")
        except zipfile.BadZipFile:
            pass

    blob = "\n".join(lines[:15])
    first = next((ln.strip() for ln in lines if ln.strip()), "")

    # 6. ESRI ASCII Grid (.asc)
    if re.search(r"^\s*ncols\s+\d+", blob, flags=re.I | re.M) and re.search(r"^\s*nrows\s+\d+", blob, flags=re.I | re.M):
        fam = "scenario_raster" if dom in ("future_climate", "paleo_climate") else "raster"
        return DetectedEcologicalFile(str(p), p.name, "esri_ascii_grid", fam, dom, vtype, size_bytes=size_b, summary=f"ESRI ASCII Grid raster ({dom})")

    # 7. GeoJSON (Point occurrences vs Polygon habitat/Accessible-M vector)
    if first.startswith("{") and ("featurecollection" in blob.lower() or low.endswith((".geojson", ".json"))):
        try:
            obj = json.loads(p.read_text(encoding="utf-8-sig", errors="replace"))
            feats = obj.get("features") or []
            gtypes = {str((f.get("geometry") or {}).get("type") or "") for f in feats[:50]}
            if gtypes and gtypes <= {"Point", "MultiPoint"}:
                return DetectedEcologicalFile(str(p), p.name, "geojson_points", "occurrences", "occurrences", "tabular", crs="EPSG:4326", estimated_rows=len(feats), size_bytes=size_b, summary=f"GeoJSON occurrence points ({len(feats)} features)")
            return DetectedEcologicalFile(str(p), p.name, "geojson_polygons", "vector", dom, "categorical", crs="EPSG:4326", estimated_rows=len(feats), size_bytes=size_b, summary=f"GeoJSON vector polygons ({len(feats)} features)")
        except Exception:
            pass

    # 8. GPX / KML field GPS tracks
    if "<gpx" in blob.lower() or low.endswith(".gpx"):
        return DetectedEcologicalFile(str(p), p.name, "gpx", "occurrences", "occurrences", "tabular", crs="EPSG:4326", size_bytes=size_b, summary="GPX field GPS waypoints")
    if "<kml" in blob.lower() or low.endswith(".kml"):
        return DetectedEcologicalFile(str(p), p.name, "kml", "occurrences", "occurrences", "tabular", crs="EPSG:4326", size_bytes=size_b, summary="KML locality waypoints")

    # 9. Tabular CSV/TSV
    if low.endswith((".csv", ".tsv", ".txt")):
        return _sniff_csv_tsv(p, lines, size_b)

    return DetectedEcologicalFile(str(p), p.name, "unknown", "occurrences", "custom", "tabular", size_bytes=size_b, summary="Unrecognized ecological file")


def scan_ecological_inputs(
    inputs: Sequence[Union[str, Path]],
    *,
    max_workers: Optional[int] = None,
) -> List[DetectedEcologicalFile]:
    """Scan ecological files and folders deterministically in parallel."""
    paths: List[Path] = []
    seen: set = set()
    for item in inputs:
        p = Path(item).expanduser()
        if not p.exists():
            continue
        if p.is_file():
            rp = p.resolve()
            if rp not in seen:
                seen.add(rp)
                paths.append(rp)
        elif p.is_dir():
            for child in sorted(p.rglob("*")):
                if child.is_file():
                    rp = child.resolve()
                    if rp not in seen:
                        seen.add(rp)
                        paths.append(rp)
    if not paths:
        return []
    n_w = min(resolve_max_workers(max_workers, cap=16), len(paths))
    if n_w <= 1 or len(paths) < 6:
        out = [sniff_ecological_file(fp) for fp in paths]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            out = list(pool.map(sniff_ecological_file, paths))
    return [f for f in out if f.format_id != "ignored_sidecar"]
