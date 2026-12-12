#!/usr/bin/env python3
"""
===============================================================================
Module: plantmatics/ecology/layers/env_climate_soil_utils.py
Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)

Description:
    Idempotent North America cropped provisioners for:
      1. CHELSA v2.1 30-arc-second (~1 km) mechanistic bioclimatic rasters
         (bio1..bio19, 1981-2010 climatology; Karger et al. 2017/2021) streamed
         via GDAL /vsicurl/ and written as DEFLATE-compressed Float32 GeoTIFFs
         in standard °C / mm units into data/environmental/climate_chelsa_1km/.
      2. SoilGrids 250 m / 30s surface rhizosphere (0-5 cm and missing 5-15 cm)
         layers cropped to North America [-168, -50, 14, 72] in
         data/environmental/soil_world/.
===============================================================================
"""

from __future__ import annotations

import concurrent.futures
import json
import logging
import shutil
import subprocess
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.ecology.layers.env_sgmc_3dep_utils import MIN_VALID_FILE_BYTES, _is_valid_tiff

logger = logging.getLogger("packera.env_layers")

CHELSA_V2_BASE_URL = (
    "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio"
)
NA_CLIP_BBOX: Tuple[float, float, float, float] = (-168.0, -50.0, 14.0, 72.0)

CHELSA_BIO_SPECS: Tuple[Dict[str, Any], ...] = tuple(
    {
        "bio_idx": idx,
        "remote_name": f"CHELSA_bio{idx}_1981-2010_V.2.1.tif",
        "local_name": f"CHELSA_bio{idx:02d}_1981-2010_V.2.1_NA.tif",
        "url": f"{CHELSA_V2_BASE_URL}/CHELSA_bio{idx}_1981-2010_V.2.1.tif",
    }
    for idx in range(1, 20)
)

SOILGRIDS_SURFACE_SPECS: Tuple[Dict[str, str], ...] = (
    {"var": "phh2o", "depth_cm": "0-5cm", "filename": "phh2o_0-5cm_mean_30s.tif"},
    {"var": "sand", "depth_cm": "0-5cm", "filename": "sand_0-5cm_mean_30s.tif"},
    {"var": "clay", "depth_cm": "0-5cm", "filename": "clay_0-5cm_mean_30s.tif"},
    {"var": "silt", "depth_cm": "0-5cm", "filename": "silt_0-5cm_mean_30s.tif"},
    {"var": "cec", "depth_cm": "0-5cm", "filename": "cec_0-5cm_mean_30s.tif"},
    {"var": "cfvo", "depth_cm": "0-5cm", "filename": "cfvo_0-5cm_mean_30s.tif"},
    {"var": "bdod", "depth_cm": "0-5cm", "filename": "bdod_0-5cm_mean_30s.tif"},
    {"var": "clay", "depth_cm": "5-15cm", "filename": "clay_5-15cm_mean_30s.tif"},
    {"var": "silt", "depth_cm": "5-15cm", "filename": "silt_5-15cm_mean_30s.tif"},
    {"var": "cfvo", "depth_cm": "5-15cm", "filename": "cfvo_5-15cm_mean_30s.tif"},
)

SOILGRIDS_ISRIC_BASE = "https://files.isric.org/soilgrids/latest/data"


def _resolve_rscript(rscript_bin: Optional[str] = None) -> Optional[str]:
    if rscript_bin and Path(rscript_bin).exists():
        return str(rscript_bin)
    return shutil.which("Rscript")


def inspect_chelsa_1km_cache(
    chelsa_dir: Path,
) -> Tuple[bool, List[Dict[str, Any]]]:
    """Return (all_ready, missing_specs) for CHELSA v2.1 1 km North America rasters."""
    if not chelsa_dir.is_dir():
        return False, list(CHELSA_BIO_SPECS)
    missing: List[Dict[str, Any]] = []
    for spec in CHELSA_BIO_SPECS:
        local_p = chelsa_dir / str(spec["local_name"])
        alt_p = chelsa_dir / str(spec["remote_name"])
        if not (_is_valid_tiff(local_p) or _is_valid_tiff(alt_p)):
            missing.append(spec)
    return (len(missing) == 0), missing


def inspect_soilgrids_surface_cache(
    soil_dir: Path,
) -> Tuple[bool, List[Dict[str, str]]]:
    """Return (all_ready, missing_specs) for SoilGrids 0-5 cm and 5-15 cm layers."""
    if not soil_dir.is_dir():
        return False, list(SOILGRIDS_SURFACE_SPECS)
    missing = [
        spec
        for spec in SOILGRIDS_SURFACE_SPECS
        if not _is_valid_tiff(soil_dir / spec["filename"])
    ]
    return (len(missing) == 0), missing


def _fetch_chelsa_one_via_terra(
    spec: Dict[str, Any],
    dest_dir: Path,
    rscript: str,
    na_bbox: Tuple[float, float, float, float] = NA_CLIP_BBOX,
    timeout: float = 600.0,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Tuple[str, bool, str]:
    """Stream one CHELSA v2.1 global COG via /vsicurl/, crop to NA, and write Float32 GeoTIFF."""
    local_name = str(spec["local_name"])
    dest = dest_dir / local_name
    tmp_dest = dest_dir / f"{local_name}.tmp.tif"
    bio_idx = int(spec["bio_idx"])
    url = str(spec["url"])
    xmin, xmax, ymin, ymax = na_bbox

    # CHELSA v2.1 bio1..11 scale/offset are automatically decoded by terra/GDAL into °C (or °C*100 for bio4),
    # and bio12..19 into kg m^-2 (mm). Guard raw unscaled Kelvin values (> 150 on bio1/5/6/8/9/10/11).
    r_code = (
        "suppressPackageStartupMessages(library(terra)); "
        "Sys.setenv(GDAL_HTTP_TIMEOUT='120', GDAL_HTTP_MAX_RETRY='4', GDAL_HTTP_RETRY_DELAY='2', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif,.tiff'); "
        f"r <- terra::rast('/vsicurl/{url}'); "
        f"rc <- terra::crop(r, terra::ext({xmin}, {xmax}, {ymin}, {ymax})); "
        f"bi <- {bio_idx}L; "
        "v_med <- as.numeric(terra::global(rc, 'mean', na.rm = TRUE)[1, 1]); "
        "if (bi %in% c(1L, 5L, 6L, 8L, 9L, 10L, 11L) && is.finite(v_med) && v_med > 150.0) { "
        "  rc <- if (v_med > 1500.0) rc * 0.1 - 273.15 else rc - 273.15; "
        "} else if (bi %in% c(2L, 7L) && is.finite(v_med) && v_med > 80.0) { "
        "  rc <- rc * 0.1; "
        "} else if (bi == 3L && is.finite(v_med) && v_med < 1.5) { "
        "  rc <- rc * 100.0; "
        "}; "
        f"terra::writeRaster(rc, filename = '{tmp_dest.as_posix()}', overwrite = TRUE, datatype = 'FLT4S', "
        "gdal = c('COMPRESS=DEFLATE', 'PREDICTOR=2', 'ZLEVEL=6', 'TILED=YES')); "
        "cat('OK_MEAN=', round(as.numeric(terra::global(rc, 'mean', na.rm = TRUE)[1, 1]), 3), '\\n', sep = '')"
    )
    try:
        proc = run_fn(
            [rscript, "--vanilla", "-e", r_code],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        if proc.returncode == 0 and _is_valid_tiff(tmp_dest) and tmp_dest.stat().st_size >= MIN_VALID_FILE_BYTES:
            tmp_dest.replace(dest)
            return local_name, True, (proc.stdout or "").strip()
        tmp_dest.unlink(missing_ok=True)
        err = (proc.stderr or proc.stdout or f"rc={proc.returncode}").strip()
        return local_name, False, err[:240]
    except Exception as exc:
        tmp_dest.unlink(missing_ok=True)
        return local_name, False, str(exc)[:240]


def ensure_chelsa_1km_layers(
    env_dir: Path,
    force: bool = False,
    max_workers: Optional[int] = None,
    rscript_bin: Optional[str] = None,
    timeout: float = 600.0,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Dict[str, Any]:
    """Ensure CHELSA v2.1 30s (~1 km) North America bioclimatic rasters exist atomically."""
    chelsa_dir = Path(env_dir) / "climate_chelsa_1km"
    chelsa_dir.mkdir(parents=True, exist_ok=True)
    if not force:
        ready, missing_specs = inspect_chelsa_1km_cache(chelsa_dir)
        if ready:
            return {"status": "cached", "downloaded": 0, "dir": str(chelsa_dir)}
    else:
        missing_specs = list(CHELSA_BIO_SPECS)

    rscript = _resolve_rscript(rscript_bin)
    if not rscript:
        return {"status": "failed", "downloaded": 0, "failed": [s["local_name"] for s in missing_specs], "error": "Rscript not found"}

    logger.info(
        f"Streaming and cropping {len(missing_specs)} CHELSA v2.1 1 km North America bio raster(s) into {chelsa_dir}..."
    )
    chelsa_cap = 8 if max_workers is None else min(8, max(1, int(max_workers)))
    workers = max(1, min(resolve_max_workers(default=chelsa_cap, cap=chelsa_cap), len(missing_specs)))
    downloaded, failed = 0, []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for fname, ok, note in pool.map(
            lambda sp: _fetch_chelsa_one_via_terra(sp, chelsa_dir, rscript, NA_CLIP_BBOX, timeout, run_fn),
            missing_specs,
        ):
            if ok:
                downloaded += 1
                logger.info(f"  [CHELSA 1km] {fname}: {note}")
            else:
                failed.append(fname)
                logger.warning(f"  [CHELSA 1km] FAILED {fname}: {note}")

    manifest_path = chelsa_dir / "chelsa_v2_1km_manifest.json"
    manifest_payload = {
        "source": "CHELSA v2.1 (1981-2010 Climatology, 30 arc-seconds / ~1 km)",
        "citation": "Karger et al. (2017) Scientific Data 4:170122; Karger et al. (2021) EnviDat",
        "base_url": CHELSA_V2_BASE_URL,
        "na_clip_bbox": list(NA_CLIP_BBOX),
        "units": "bio1..bio11 in degC (bio3 %, bio4 SD*100); bio12..bio19 in mm",
        "layers": [s["local_name"] for s in CHELSA_BIO_SPECS],
    }
    tmp_m = manifest_path.with_suffix(".json.tmp")
    tmp_m.write_text(json.dumps(manifest_payload, indent=2) + "\n", encoding="utf-8")
    tmp_m.replace(manifest_path)

    status = "downloaded" if not failed else ("partial" if downloaded > 0 else "failed")
    return {"status": status, "downloaded": downloaded, "failed": failed, "dir": str(chelsa_dir)}


def _fetch_soilgrids_one_via_terra(
    spec: Dict[str, str],
    soil_dir: Path,
    rscript: str,
    na_bbox: Tuple[float, float, float, float] = NA_CLIP_BBOX,
    timeout: float = 240.0,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Tuple[str, bool, str]:
    """Fetch one SoilGrids 0-5 cm / 5-15 cm 30s layer cropped to North America."""
    var = spec["var"]
    depth_cm = spec["depth_cm"]
    depth_int = 5 if depth_cm == "0-5cm" else 15
    fname = spec["filename"]
    dest = soil_dir / fname
    tmp_dest = soil_dir / f"{fname}.tmp.tif"
    xmin, xmax, ymin, ymax = na_bbox
    vrt_url = f"{SOILGRIDS_ISRIC_BASE}/{var}/{var}_{depth_cm}_mean.vrt"

    r_code = (
        "suppressPackageStartupMessages(library(terra)); "
        "Sys.setenv(GDAL_HTTP_TIMEOUT='120', GDAL_HTTP_MAX_RETRY='3', GDAL_HTTP_RETRY_DELAY='2'); "
        f"na_ext <- terra::ext({xmin}, {xmax}, {ymin}, {ymax}); "
        "rc <- NULL; "
        "if (requireNamespace('geodata', quietly = TRUE)) { "
        "  td <- tempfile('sg_'); dir.create(td, recursive = TRUE, showWarnings = FALSE); "
        f"  rg <- tryCatch(geodata::soil_world(var = '{var}', depth = {depth_int}L, path = td), error = function(e) NULL); "
        "  if (!is.null(rg)) rc <- tryCatch(terra::crop(rg, na_ext), error = function(e) NULL); "
        "}; "
        "if (is.null(rc)) { "
        f"  rv <- terra::rast('/vsicurl/{vrt_url}'); "
        "  tmpl <- terra::rast(extent = na_ext, resolution = 1/120, crs = 'EPSG:4326'); "
        "  bb_p <- terra::project(terra::as.polygons(na_ext, crs = 'EPSG:4326'), terra::crs(rv)); "
        "  rc_h <- terra::crop(rv, terra::ext(bb_p)); "
        "  rc <- terra::project(rc_h, tmpl, method = 'bilinear'); "
        "}; "
        f"terra::writeRaster(rc, filename = '{tmp_dest.as_posix()}', overwrite = TRUE, datatype = 'FLT4S', "
        "gdal = c('COMPRESS=DEFLATE', 'PREDICTOR=2', 'ZLEVEL=6', 'TILED=YES')); "
        "cat('OK_NC=', terra::ncell(rc), '\\n', sep = '')"
    )
    try:
        proc = run_fn(
            [rscript, "--vanilla", "-e", r_code],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        if proc.returncode == 0 and _is_valid_tiff(tmp_dest) and tmp_dest.stat().st_size >= MIN_VALID_FILE_BYTES:
            tmp_dest.replace(dest)
            return fname, True, (proc.stdout or "").strip()
        tmp_dest.unlink(missing_ok=True)
        err = (proc.stderr or proc.stdout or f"rc={proc.returncode}").strip()
        return fname, False, err[:240]
    except Exception as exc:
        tmp_dest.unlink(missing_ok=True)
        return fname, False, str(exc)[:240]


def ensure_soilgrids_surface_layers(
    env_dir: Path,
    force: bool = False,
    max_workers: Optional[int] = None,
    rscript_bin: Optional[str] = None,
    timeout: float = 240.0,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Dict[str, Any]:
    """Ensure SoilGrids 0-5 cm and missing 5-15 cm layers exist in env_dir/soil_world."""
    soil_dir = Path(env_dir) / "soil_world"
    soil_dir.mkdir(parents=True, exist_ok=True)
    if not force:
        ready, missing_specs = inspect_soilgrids_surface_cache(soil_dir)
        if ready:
            return {"status": "cached", "downloaded": 0, "dir": str(soil_dir)}
    else:
        missing_specs = list(SOILGRIDS_SURFACE_SPECS)

    rscript = _resolve_rscript(rscript_bin)
    if not rscript:
        return {"status": "failed", "downloaded": 0, "failed": [s["filename"] for s in missing_specs], "error": "Rscript not found"}

    logger.info(
        f"Provisioning {len(missing_specs)} SoilGrids 0-15 cm North America layer(s) into {soil_dir}..."
    )
    soil_cap = 4 if max_workers is None else min(4, max(1, int(max_workers)))
    workers = max(1, min(resolve_max_workers(default=soil_cap, cap=soil_cap), len(missing_specs)))
    downloaded, failed = 0, []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for fname, ok, note in pool.map(
            lambda sp: _fetch_soilgrids_one_via_terra(sp, soil_dir, rscript, NA_CLIP_BBOX, timeout, run_fn),
            missing_specs,
        ):
            if ok:
                downloaded += 1
                logger.info(f"  [SoilGrids 0-15cm] {fname}: {note}")
            else:
                failed.append(fname)
                logger.warning(f"  [SoilGrids 0-15cm] FAILED {fname}: {note}")

    status = "downloaded" if not failed else ("partial" if downloaded > 0 else "failed")
    return {"status": status, "downloaded": downloaded, "failed": failed, "dir": str(soil_dir)}


__all__ = (
    "CHELSA_BIO_SPECS",
    "CHELSA_V2_BASE_URL",
    "NA_CLIP_BBOX",
    "SOILGRIDS_ISRIC_BASE",
    "SOILGRIDS_SURFACE_SPECS",
    "ensure_chelsa_1km_layers",
    "ensure_soilgrids_surface_layers",
    "inspect_chelsa_1km_cache",
    "inspect_soilgrids_surface_cache",
)
