"""
Module: scripts/core/step01_epa_level4_utils.py
Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
Description: Official US EPA Level IV Ecoregion provisioning (`us_eco_l4.zip`),
GeoPackage caching, and spatial point-in-polygon lookup (Omernik & Griffith 2014).
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import tempfile
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

try:
    from shapely.geometry import Point, shape
    from shapely.strtree import STRtree
except ImportError:
    Point = shape = STRtree = None  # type: ignore[assignment]

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EPA_L4_OFFICIAL_ZIP_URL = (
    "https://dmap-prod-oms-edc.s3.us-east-1.amazonaws.com/ORD/Ecoregions/us/us_eco_l4.zip"
)
DEFAULT_EPA_L4_DIR = PROJECT_ROOT / "data" / "environmental" / "epa_ecoregions_l4"
DEFAULT_EPA_L4_GPKG = DEFAULT_EPA_L4_DIR / "us_eco_l4.gpkg"
DEFAULT_EPA_L4_GEOJSON = DEFAULT_EPA_L4_DIR / "us_eco_l4.geojson"
_MIN_GPKG_BYTES = 4096
_EPA_L4_INDEX_CACHE: Dict[Tuple[str, float], Dict[str, Any]] = {}


def _is_valid_gpkg(path: Path) -> bool:
    try:
        if not path.is_file() or path.stat().st_size < _MIN_GPKG_BYTES:
            return False
        with path.open("rb") as fh:
            return fh.read(16) == b"SQLite format 3\x00"
    except OSError:
        return False


def inspect_epa_level4_cache(env_dir: Optional[Path] = None) -> Optional[Path]:
    """Return path to valid cached `us_eco_l4.gpkg` if present."""
    base = (Path(env_dir) / "epa_ecoregions_l4") if env_dir is not None else DEFAULT_EPA_L4_DIR
    cand = base / "us_eco_l4.gpkg"
    return cand if _is_valid_gpkg(cand) else None


def ensure_epa_level4_cache(
    env_dir: Optional[Path] = None,
    force: bool = False,
    rscript_bin: Optional[str] = None,
    urlopen_fn: Callable[..., Any] = urllib.request.urlopen,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Dict[str, Any]:
    """Idempotently download official US EPA Level IV Ecoregions and build `us_eco_l4.gpkg` atomically."""
    dest_dir = (Path(env_dir) / "epa_ecoregions_l4") if env_dir is not None else DEFAULT_EPA_L4_DIR
    gpkg_path = dest_dir / "us_eco_l4.gpkg"
    if not force and _is_valid_gpkg(gpkg_path):
        return {"status": "cached", "path": str(gpkg_path)}

    rscript = rscript_bin or shutil.which("Rscript")
    if not rscript:
        return {"status": "missing_rscript", "path": str(gpkg_path)}

    dest_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp_d:
        tmp_dir = Path(tmp_d)
        zip_path = tmp_dir / "us_eco_l4.zip"
        try:
            req = urllib.request.Request(EPA_L4_OFFICIAL_ZIP_URL, headers={"User-Agent": "Plantmatics/1.0"})
            with urlopen_fn(req, timeout=180.0) as resp, zip_path.open("wb") as out_f:
                shutil.copyfileobj(resp, out_f)
            with zipfile.ZipFile(zip_path, "r") as zf:
                zf.extractall(tmp_dir)
        except Exception as exc:
            return {"status": "download_failed", "error": str(exc), "path": str(gpkg_path)}

        shp_cands = sorted(tmp_dir.rglob("*.shp"))
        if not shp_cands:
            return {"status": "invalid_zip", "path": str(gpkg_path)}
        shp_path = shp_cands[0]
        tmp_gpkg = dest_dir / f"us_eco_l4.{os.getpid()}.tmp.gpkg"
        r_script = tmp_dir / "build_epa_l4.R"
        r_script.write_text(
            "suppressPackageStartupMessages(library(sf)); sf_use_s2(FALSE)\n"
            "args <- commandArgs(trailingOnly = TRUE)\n"
            "eco <- st_read(args[1], quiet = TRUE)\n"
            "c4 <- intersect(c('US_L4CODE', 'L4_KEY'), names(eco))[1]\n"
            "n4 <- intersect(c('US_L4NAME', 'L4_KEY'), names(eco))[1]\n"
            "c3 <- intersect(c('US_L3CODE', 'NA_L3CODE'), names(eco))[1]\n"
            "n3 <- intersect(c('US_L3NAME', 'NA_L3NAME'), names(eco))[1]\n"
            "eco$epa_l4_code <- trimws(as.character(eco[[c4]]))\n"
            "eco$epa_l4_name <- trimws(as.character(eco[[n4]]))\n"
            "eco$epa_l3_code <- if (!is.na(c3)) trimws(as.character(eco[[c3]])) else NA_character_\n"
            "eco$epa_l3_name <- if (!is.na(n3)) trimws(as.character(eco[[n3]])) else NA_character_\n"
            "keep <- !is.na(eco$epa_l4_code) & nzchar(eco$epa_l4_code) & tolower(eco$epa_l4_name) != 'water'\n"
            "eco <- eco[keep, c('epa_l4_code', 'epa_l4_name', 'epa_l3_code', 'epa_l3_name')]\n"
            "eco <- st_make_valid(st_transform(eco, 4326))\n"
            "if (file.exists(args[2])) unlink(args[2])\n"
            "st_write(eco, args[2], layer = 'epa_level4', driver = 'GPKG', quiet = TRUE)\n",
            encoding="utf-8",
        )
        try:
            proc = run_fn([rscript, str(r_script), str(shp_path), str(tmp_gpkg)], capture_output=True, text=True, timeout=300.0)
            if proc.returncode != 0 or not _is_valid_gpkg(tmp_gpkg):
                if tmp_gpkg.exists():
                    tmp_gpkg.unlink()
                return {"status": "convert_failed", "stderr": (proc.stderr or "")[-400:], "path": str(gpkg_path)}
            os.replace(tmp_gpkg, gpkg_path)
            return {"status": "downloaded", "path": str(gpkg_path)}
        except Exception as exc:
            if tmp_gpkg.exists():
                tmp_gpkg.unlink()
            return {"status": "convert_failed", "error": str(exc), "path": str(gpkg_path)}


def load_epa_level4_geojson_index(geojson_path: Path) -> Optional[Dict[str, Any]]:
    """Load an optional pre-converted GeoJSON index into a Shapely STRtree."""
    if shape is None or STRtree is None or not geojson_path.is_file():
        return None
    mtime = geojson_path.stat().st_mtime
    ck = (str(geojson_path.resolve()), mtime)
    if ck in _EPA_L4_INDEX_CACHE:
        return _EPA_L4_INDEX_CACHE[ck]
    with geojson_path.open("r", encoding="utf-8") as fh:
        fc = json.load(fh)
    geoms: List[Any] = []
    codes: List[str] = []
    names: List[str] = []
    for feat in fc.get("features", []):
        props = feat.get("properties") or {}
        code = str(props.get("epa_l4_code") or props.get("US_L4CODE") or "").strip()
        nm = str(props.get("epa_l4_name") or props.get("US_L4NAME") or "").strip()
        gd = feat.get("geometry")
        if code and gd:
            g_obj = shape(gd)
            if not g_obj.is_empty:
                geoms.append(g_obj)
                codes.append(code)
                names.append(nm)
    if not geoms:
        return None
    bundle = {
        "tree": STRtree(geoms),
        "geoms": geoms,
        "codes": codes,
        "names": names,
        "id_map": {id(g): i for i, g in enumerate(geoms)},
    }
    _EPA_L4_INDEX_CACHE[ck] = bundle
    return bundle


def extract_epa_level4_batch_r(
    coords: Sequence[Tuple[float, float]],
    env_dir: Optional[Path] = None,
    rscript_bin: Optional[str] = None,
) -> List[Tuple[Optional[str], Optional[str]]]:
    """Batch point-in-polygon lookup of `(epa_l4_code, epa_l4_name)` against cached `us_eco_l4.gpkg`."""
    n = len(coords)
    out: List[Tuple[Optional[str], Optional[str]]] = [(None, None)] * n
    gpkg = inspect_epa_level4_cache(env_dir)
    rscript = rscript_bin or shutil.which("Rscript")
    if n == 0 or gpkg is None or not rscript:
        return out
    valid_idx = [i for i, (la, lo) in enumerate(coords) if math.isfinite(la) and math.isfinite(lo)]
    if not valid_idx:
        return out
    with tempfile.TemporaryDirectory() as td:
        in_csv = Path(td) / "pts.csv"
        out_csv = Path(td) / "hits.csv"
        with in_csv.open("w", encoding="utf-8") as fh:
            fh.write("idx,lat,lon\n")
            for i in valid_idx:
                fh.write(f"{i},{coords[i][0]:.6f},{coords[i][1]:.6f}\n")
        r_code = (
            "suppressPackageStartupMessages(library(sf)); sf_use_s2(FALSE);"
            f"eco <- st_read({json.dumps(str(gpkg))}, quiet = TRUE);"
            f"pts <- read.csv({json.dumps(str(in_csv))});"
            "ps <- st_as_sf(pts, coords = c('lon', 'lat'), crs = 4326);"
            "ix <- st_intersects(ps, eco);"
            "hit <- vapply(ix, function(v) if (length(v) > 0L) v[1L] else NA_integer_, integer(1));"
            "res <- data.frame(idx = pts$idx, code = ifelse(is.na(hit), '', eco$epa_l4_code[hit]), "
            "name = ifelse(is.na(hit), '', eco$epa_l4_name[hit]), stringsAsFactors = FALSE);"
            f"write.csv(res, {json.dumps(str(out_csv))}, row.names = FALSE)"
        )
        try:
            proc = subprocess.run([rscript, "-e", r_code], capture_output=True, text=True, timeout=180.0)
            if proc.returncode == 0 and out_csv.is_file():
                import csv as _csv
                with out_csv.open("r", encoding="utf-8") as fh:
                    for row in _csv.DictReader(fh):
                        ii = int(row["idx"])
                        cd = str(row.get("code") or "").strip() or None
                        nm = str(row.get("name") or "").strip() or None
                        out[ii] = (cd, nm)
        except Exception:
            pass
    return out


__all__ = (
    "DEFAULT_EPA_L4_DIR",
    "DEFAULT_EPA_L4_GEOJSON",
    "DEFAULT_EPA_L4_GPKG",
    "EPA_L4_OFFICIAL_ZIP_URL",
    "ensure_epa_level4_cache",
    "extract_epa_level4_batch_r",
    "inspect_epa_level4_cache",
    "load_epa_level4_geojson_index",
)
