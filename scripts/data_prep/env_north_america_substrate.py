#!/usr/bin/env python3
"""
Module: scripts/data_prep/env_north_america_substrate.py
Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)

Description:
    Transboundary North American (`CONUS + Canada`) physical substrate layer
    provisioner and Macrostrat API v2 client:
      1. ISRIC 250 m borehole-trained global depth-to-bedrock & R-horizon rasters
         (Shangguan, Hengl et al. 2017; `BDTICM_M_250m_ll.tif` & `BDRLOG_M_250m_ll.tif`)
         stream-cropped via GDAL /vsicurl/ to North America (`NA_CLIP_BBOX`) with
         optional local Pelletier et al. (2016) `ORNL DAAC 1304` integration.
      2. USGS Data Series 425 (`DS-425`, Soller et al. 2009) CONUS Surficial
         Materials GeoPackage (`surficial_material_class`).
      3. Polite rate-limited parallel Macrostrat API v2 multi-scale geological
         lookup (`1:24,000` to `1:250,000` across both the United States and Canada).
"""

from __future__ import annotations

import concurrent.futures
import json
import logging
import math
import os
import re
import shutil
import subprocess
import tempfile
import threading
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from scripts.core.config import resolve_max_workers
from scripts.core.step01_epa_level4_utils import ensure_epa_level4_cache, inspect_epa_level4_cache
from scripts.data_prep.env_climate_soil_utils import NA_CLIP_BBOX, _resolve_rscript
from scripts.data_prep.env_sgmc_3dep_utils import MIN_VALID_FILE_BYTES, USER_AGENT, _is_valid_tiff

logger = logging.getLogger("packera.env_layers")

ISRIC_DTB_BASE_URL = "https://files.isric.org/soilgrids/former/2017-03-10/aggregated/1km"
ISRIC_REGOLITH_250M_SPECS: Tuple[Dict[str, str], ...] = (
    {
        "remote_name": "BDTICM_M_1km_ll.tif",
        "local_name": "BDTICM_M_250m_NA.tif",
        "column": "dtb_abs_cm_250m",
        "url": f"{ISRIC_DTB_BASE_URL}/BDTICM_M_1km_ll.tif",
    },
    {
        "remote_name": "BDRLOG_M_1km_ll.tif",
        "local_name": "BDRLOG_M_250m_NA.tif",
        "column": "r_horizon_prob_250m",
        "url": f"{ISRIC_DTB_BASE_URL}/BDRLOG_M_1km_ll.tif",
    },
)

USGS_DS425_INDEX_URL = "https://pubs.usgs.gov/ds/425/"
USGS_DS425_FALLBACK_ZIPS: Tuple[str, ...] = (
    "https://pubs.usgs.gov/ds/425/GIS_Data/Surficial_materials_shapefile.zip",
    "https://pubs.usgs.gov/ds/425/GIS_Data/ds425_shapefiles.zip",
    "https://pubs.usgs.gov/ds/425/Surficial_materials.zip",
)
MACROSTRAT_MAP_URL = "https://macrostrat.org/api/v2/geologic_units/map"


def _is_valid_gpkg(path: Path) -> bool:
    try:
        if not path.is_file() or path.stat().st_size < MIN_VALID_FILE_BYTES:
            return False
        with path.open("rb") as fh:
            return fh.read(16) == b"SQLite format 3\x00"
    except OSError:
        return False


def inspect_regolith_250m_cache(regolith_dir: Path) -> Tuple[bool, List[Dict[str, str]]]:
    """Return `(all_ready, missing_specs)` for ISRIC 250 m North America regolith rasters."""
    if not regolith_dir.is_dir():
        return False, list(ISRIC_REGOLITH_250M_SPECS)
    missing = [s for s in ISRIC_REGOLITH_250M_SPECS if not _is_valid_tiff(regolith_dir / s["local_name"])]
    return (len(missing) == 0), missing


def inspect_pelletier_regolith_cache(env_dir: Path) -> Optional[Path]:
    """Return path to optional Pelletier et al. (2016) `ORNL DAAC 1304` GeoTIFF folder if staged locally."""
    pdir = Path(env_dir) / "pelletier_regolith"
    if not pdir.is_dir():
        return None
    tifs = [p for p in pdir.glob("*.tif*") if _is_valid_tiff(p)]
    return pdir if tifs else None


def inspect_usgs_ds425_cache(env_dir: Path) -> Optional[Path]:
    """Return path to cached `ds425_conus_surficial.gpkg` if valid."""
    cand = Path(env_dir) / "surficial_ds425" / "ds425_conus_surficial.gpkg"
    return cand if _is_valid_gpkg(cand) else None


def _download_ranged_to_temp(url: str, dest: Path, chunk_bytes: int = 4 * 1024 * 1024, workers: int = 8) -> bool:
    """Download a large remote GeoTIFF via bounded parallel HTTP Range chunks with per-chunk retries."""
    try:
        head_req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(head_req, timeout=30.0) as resp:
            total = int(resp.headers.get("Content-Length") or 0)
        if total < MIN_VALID_FILE_BYTES:
            return False
        ranges = [(s, min(total - 1, s + chunk_bytes - 1)) for s in range(0, total, chunk_bytes)]
        with dest.open("wb") as fh:
            fh.truncate(total)
        def _fetch_range(rng: Tuple[int, int]) -> bool:
            s0, e0 = rng
            exp_len = e0 - s0 + 1
            for att in range(4):
                try:
                    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Range": f"bytes={s0}-{e0}"})
                    with urllib.request.urlopen(req, timeout=60.0) as resp:
                        buf = resp.read()
                    if len(buf) == exp_len:
                        with dest.open("r+b") as fh:
                            fh.seek(s0)
                            fh.write(buf)
                        return True
                except Exception:
                    time.sleep(1.5 * (att + 1))
            return False
        eff_w = min(8, max(1, int(workers)), len(ranges))
        with concurrent.futures.ThreadPoolExecutor(max_workers=eff_w) as pool:
            return all(pool.map(_fetch_range, ranges))
    except Exception:
        return False


def _stream_crop_regolith_one(
    spec: Dict[str, str],
    dest_dir: Path,
    rscript: str,
    na_bbox: Tuple[float, float, float, float] = NA_CLIP_BBOX,
    timeout: float = 900.0,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Tuple[str, bool, str]:
    local_name = spec["local_name"]
    dest = dest_dir / local_name
    tmp_dest = dest_dir / f"{local_name}.{os.getpid()}.tmp.tif"
    xmin, xmax, ymin, ymax = na_bbox
    with tempfile.TemporaryDirectory(prefix="isric_dtb_") as td:
        src_str = f"/vsicurl/{spec['url']}"
        if run_fn is subprocess.run:
            raw_p = Path(td) / spec["remote_name"]
            if _download_ranged_to_temp(spec["url"], raw_p, workers=8) and _is_valid_tiff(raw_p):
                src_str = str(raw_p)
        r_code = (
            "Sys.setenv(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', GDAL_CACHEMAX='512'); "
            f"src <- {json.dumps(src_str)}; dst <- {json.dumps(str(tmp_dest))}; "
            "if (requireNamespace('sf', quietly = TRUE)) { "
            f"sf::gdal_utils('translate', source = src, destination = dst, options = c('-projwin', '{xmin}', '{ymax}', '{xmax}', '{ymin}', '-co', 'COMPRESS=DEFLATE', '-co', 'PREDICTOR=2', '-co', 'TILED=YES', '-co', 'NUM_THREADS=4')) "
            "} else { suppressPackageStartupMessages(library(terra)); "
            f"rc <- terra::crop(terra::rast(src), terra::ext({xmin}, {xmax}, {ymin}, {ymax})); "
            "terra::writeRaster(rc, dst, overwrite=TRUE, gdal=c('COMPRESS=DEFLATE', 'PREDICTOR=2', 'TILED=YES')) }; cat('OK\\n')"
        )
        try:
            proc = run_fn([rscript, "-e", r_code], capture_output=True, text=True, timeout=timeout)
            if proc.returncode == 0 and _is_valid_tiff(tmp_dest):
                os.replace(tmp_dest, dest)
                return local_name, True, "downloaded"
            if tmp_dest.exists():
                tmp_dest.unlink()
            err_msg = (proc.stderr or proc.stdout or f"rc={proc.returncode}").strip()[-240:]
            logger.warning(f"ISRIC regolith crop failed for {local_name}: {err_msg}")
            return local_name, False, err_msg
        except Exception as exc:
            if tmp_dest.exists():
                tmp_dest.unlink()
            logger.warning(f"ISRIC regolith crop exception for {local_name}: {exc}")
            return local_name, False, str(exc)


def ensure_regolith_250m_layers(
    env_dir: Path,
    force: bool = False,
    max_workers: Optional[int] = None,
    rscript_bin: Optional[str] = None,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Dict[str, Any]:
    """Download ISRIC `BDTICM` and `BDRLOG` rasters via parallel HTTP Range chunks and crop to North America."""
    reg_dir = Path(env_dir) / "regolith_na"
    all_ok, missing = inspect_regolith_250m_cache(reg_dir)
    if not force and all_ok:
        return {"status": "cached", "downloaded": 0, "failed": 0, "dir": str(reg_dir)}
    rscript = _resolve_rscript(rscript_bin)
    if not rscript:
        return {"status": "missing_rscript", "downloaded": 0, "failed": len(missing), "dir": str(reg_dir)}
    reg_dir.mkdir(parents=True, exist_ok=True)
    targets = list(ISRIC_REGOLITH_250M_SPECS) if force else missing
    dl_ok = 0
    failed: List[str] = []
    for s in targets:
        nm, ok, _ = _stream_crop_regolith_one(s, reg_dir, rscript, NA_CLIP_BBOX, 900.0, run_fn)
        if ok:
            dl_ok += 1
        else:
            failed.append(nm)
    st = "downloaded" if not failed else ("partial" if dl_ok > 0 else "failed")
    return {"status": st, "downloaded": dl_ok, "failed": len(failed), "dir": str(reg_dir)}


def classify_surficial_material_text(raw_desc: Optional[str]) -> str:
    """Standardize USGS DS-425 surficial unit descriptions into physical parent-material classes."""
    txt = re.sub(r"\s*\|.*$", "", str(raw_desc or "")).strip().lower()
    if not txt or txt in {"na", "nan", "none", "null", "water"}:
        return "Unknown_Surficial"
    if re.search(r"coastal|marine|beach|barrier|terrace.*sand|quartz.*sand|sand\s+sheet", txt):
        return "Coastal_Marine_Sand"
    if re.search(r"loess|eolian|aeolian|windblown|dune\s+sand", txt):
        return "Eolian_Loess_Sand"
    if re.search(r"alluv|floodplain|fluvial|river|stream|delta", txt):
        return "Alluvial_Floodplain"
    if re.search(r"glacial|proglacial|till|moraine|drift|outwash|lacustrine|glaciolacustrine|glaciofluvial", txt):
        return "Glacial_Till_Outwash"
    if re.search(r"peat|muck|swamp|marsh|organic|bog|fen", txt):
        return "Organic_Wetland_Peat"
    if re.search(r"carbonate|calcareous|limestone|dolomite|karst|chalk|marl", txt):
        return "Carbonate_Karst_Residuum"
    if re.search(r"igneous|metamorphic|volcanic|basaltic|rhyolitic|saprolite|crystalline|granit|piedmont|appalachian", txt):
        return "Residual_Crystalline_Saprolite"
    if re.search(r"exposed\s+bedrock|bare\s+rock|thin.*colluv|colluvial|bedrock.*exposed|rock\s+outcrop|talus|scree", txt):
        return "Exposed_Bedrock_Thin_Colluvium"
    return "Residual_Mixed_Regolith"


def resolve_usgs_ds425_zip_urls(
    urlopen_fn: Callable[..., Any] = urllib.request.urlopen,
) -> List[str]:
    """Parse USGS DS-425 publication HTML for `.zip` shapefile/FGDB packages."""
    cands: List[str] = []
    try:
        req = urllib.request.Request(USGS_DS425_INDEX_URL, headers={"User-Agent": USER_AGENT})
        with urlopen_fn(req, timeout=45.0) as resp:
            html = resp.read().decode("utf-8", errors="replace")
        hrefs = re.findall(r'href=["\']([^"\']+\.zip)["\']', html, flags=re.IGNORECASE)
        for h in sorted(hrefs, key=lambda s: (0 if any(k in s.lower() for k in ("shapes", "shapefile", "shp")) else 1, s)):
            full = urllib.parse.urljoin(USGS_DS425_INDEX_URL, h)
            if full not in cands:
                cands.append(full)
    except Exception:
        pass
    for fb in USGS_DS425_FALLBACK_ZIPS:
        if fb not in cands:
            cands.append(fb)
    return cands


def ensure_usgs_ds425_surficial(
    env_dir: Path,
    force: bool = False,
    rscript_bin: Optional[str] = None,
    urlopen_fn: Callable[..., Any] = urllib.request.urlopen,
    run_fn: Callable[..., subprocess.CompletedProcess] = subprocess.run,
) -> Dict[str, Any]:
    """Download USGS DS-425 Surficial Materials and write `ds425_conus_surficial.gpkg` atomically."""
    ds_dir = Path(env_dir) / "surficial_ds425"
    gpkg = ds_dir / "ds425_conus_surficial.gpkg"
    if not force and _is_valid_gpkg(gpkg):
        return {"status": "cached", "path": str(gpkg)}
    rscript = _resolve_rscript(rscript_bin)
    if not rscript:
        return {"status": "missing_rscript", "path": str(gpkg)}
    ds_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp_d:
        tmp_dir = Path(tmp_d)
        zip_p = tmp_dir / "ds425.zip"
        downloaded = False
        for url in resolve_usgs_ds425_zip_urls(urlopen_fn=urlopen_fn):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
                with urlopen_fn(req, timeout=240.0) as resp, zip_p.open("wb") as fh:
                    shutil.copyfileobj(resp, fh)
                if zip_p.stat().st_size >= 65536 and zipfile.is_zipfile(zip_p):
                    downloaded = True
                    break
            except Exception:
                continue
        if not downloaded:
            return {"status": "download_failed", "path": str(gpkg)}
        with zipfile.ZipFile(zip_p, "r") as zf:
            zf.extractall(tmp_dir)
        vec_cands = list(tmp_dir.rglob("*.shp")) or list(tmp_dir.rglob("*.gdb"))
        if not vec_cands:
            return {"status": "invalid_zip", "path": str(gpkg)}
        vec_cands.sort(key=lambda p: (0 if "surficial" in p.name.lower() else 1, -p.stat().st_size if p.is_file() else 0, p.name))
        src_vec = vec_cands[0]
        tmp_gpkg = ds_dir / f"ds425_conus_surficial.{os.getpid()}.tmp.gpkg"
        r_script = tmp_dir / "build_ds425.R"
        r_script.write_text(
            "suppressPackageStartupMessages(library(sf)); sf_use_s2(FALSE)\n"
            "args <- commandArgs(trailingOnly = TRUE)\n"
            "src <- args[1]; out_p <- args[2]\n"
            "lyr <- tryCatch({ ls_l <- st_layers(src)$name; hit <- grep('surficial|material|poly', ls_l, ignore.case = TRUE, value = TRUE); if (length(hit) > 0L) hit[1L] else ls_l[1L] }, error = function(e) NULL)\n"
            "v <- if (!is.null(lyr)) st_read(src, layer = lyr, quiet = TRUE) else st_read(src, quiet = TRUE)\n"
            "txt_cols <- intersect(c('UNIT_NAME', 'UNIT_THICK', 'UNIT_DESC', 'MAP_UNIT', 'MATERIAL', 'DESCRIPT', 'GENESIS', 'CLASS', 'TYPE', 'NAME'), names(v))\n"
            "if (length(txt_cols) == 0L) txt_cols <- names(v)[vapply(v, is.character, logical(1))]\n"
            "desc_v <- if (length(txt_cols) > 0L) apply(st_drop_geometry(v)[, txt_cols, drop = FALSE], 1L, function(rw) paste(rw[!is.na(rw) & nzchar(trimws(as.character(rw)))], collapse = ' | ')) else rep('', nrow(v))\n"
            "v$surficial_desc <- as.character(desc_v)\n"
            "v <- st_make_valid(st_transform(v[, c('surficial_desc')], 4326))\n"
            "if (file.exists(out_p)) unlink(out_p)\n"
            "st_write(v, out_p, layer = 'ds425_surficial', driver = 'GPKG', quiet = TRUE)\n",
            encoding="utf-8",
        )
        try:
            proc = run_fn([rscript, str(r_script), str(src_vec), str(tmp_gpkg)], capture_output=True, text=True, timeout=360.0)
            if proc.returncode == 0 and _is_valid_gpkg(tmp_gpkg):
                os.replace(tmp_gpkg, gpkg)
                return {"status": "downloaded", "path": str(gpkg)}
            if tmp_gpkg.exists():
                tmp_gpkg.unlink()
            return {"status": "convert_failed", "stderr": (proc.stderr or "")[-400:], "path": str(gpkg)}
        except Exception as exc:
            if tmp_gpkg.exists():
                tmp_gpkg.unlink()
            return {"status": "convert_failed", "error": str(exc), "path": str(gpkg)}


def classify_macrostrat_lithology(unit_row: Dict[str, Any]) -> str:
    """Map a Macrostrat API v2 map-unit payload into canonical Plantmatics lithology classes."""
    parts = [
        str(unit_row.get("lith") or ""),
        str(unit_row.get("descrip") or ""),
        str(unit_row.get("name") or ""),
        str(unit_row.get("strat_name") or ""),
        str(unit_row.get("comments") or ""),
    ]
    txt = " ".join(parts).lower()
    if not txt.strip():
        return "Unknown_Lithology"
    if re.search(r"ultramafic|serpentin|peridotit|dunite|harzburgite|soapstone|pyroxenite", txt):
        return "Ultramafic_Serpentine"
    if re.search(r"unconsolidated|alluvi|fluvial|coastal\s+plain|marine\s+sand|beach|dune|terrace|glacial|till|drift|loess|peat|muck|gravel|quaternary|holocene|pleistocene", txt) and not re.search(r"granit|gneiss|schist|basalt|limestone|dolomite|sandstone|quartzite|shale", txt):
        return "Unconsolidated_Sedimentary"
    if re.search(r"limestone|dolomite|dolostone|marble|carbonate|calcareous|chalk|marl|travertine|karst", txt):
        return "Carbonate_Calcareous"
    if re.search(r"diabase|gabbro|basalt|amphibolite|greenstone|metabasalt|mafic|diorite|anorthosite|hornblende|norite", txt):
        return "Mafic_Igneous_Metamorphic"
    if re.search(r"granit|gneiss|rhyolite|felsic|pegmatite|monzonite|granodiorite|tonalite|quartz\s+monzonite|syenite|migmatite|schist|phyllite", txt):
        return "Felsic_Granitic_Gneiss"
    if re.search(r"sandstone|quartzite|shale|siltstone|conglomerate|chert|argillite|slate|greywacke|graywacke|arkose|mudstone", txt):
        return "Siliciclastic_Consolidated"
    if re.search(r"sand|clay|silt|unconsolidated|sediment", txt):
        return "Unconsolidated_Sedimentary"
    return "Unknown_Lithology"


def fetch_macrostrat_lithology_batch(
    coords: Sequence[Tuple[float, float]],
    max_workers: Optional[int] = None,
    rate_delay_s: float = 0.08,
    timeout: float = 20.0,
    urlopen_fn: Callable[..., Any] = urllib.request.urlopen,
) -> List[Tuple[Optional[str], Optional[str]]]:
    """Bounded parallel Macrostrat API v2 lookup returning deterministic `(lith_class, map_scale)` pairs."""
    n = len(coords)
    if n == 0:
        return []
    out: List[Tuple[Optional[str], Optional[str]]] = [(None, None)] * n
    unique_keys: Dict[Tuple[float, float], List[int]] = {}
    for idx, (lat, lon) in enumerate(coords):
        if math.isfinite(lat) and math.isfinite(lon) and -90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0:
            unique_keys.setdefault((round(float(lat), 5), round(float(lon), 5)), []).append(idx)
    if not unique_keys:
        return out

    key_list = sorted(unique_keys.keys())
    rate_lock = threading.Lock()
    last_ts = [0.0]

    def _query_one(pt: Tuple[float, float]) -> Tuple[Tuple[float, float], Optional[str], Optional[str]]:
        lat_v, lon_v = pt
        if rate_delay_s > 0.0:
            with rate_lock:
                now = time.monotonic()
                wait_s = rate_delay_s - (now - last_ts[0])
                if wait_s > 0.0:
                    time.sleep(wait_s)
                last_ts[0] = time.monotonic()
        url = f"{MACROSTRAT_MAP_URL}?lat={lat_v:.5f}&lng={lon_v:.5f}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
            with urlopen_fn(req, timeout=timeout) as resp:
                payload = json.loads(resp.read().decode("utf-8", errors="replace"))
            data_rows = ((payload or {}).get("success") or {}).get("data") or []
            if not data_rows:
                return pt, None, None
            scale_rank = {"tiny": 4, "small": 3, "medium": 2, "large": 1}
            best = sorted(data_rows, key=lambda r: (scale_rank.get(str(r.get("scale") or "").lower(), 5), str(r.get("map_id") or "")))[0]
            return pt, classify_macrostrat_lithology(best), str(best.get("scale") or "").strip() or None
        except Exception:
            return pt, None, None

    eff_w = min(8, resolve_max_workers(default=6, cap=8) if max_workers is None else max(1, min(8, int(max_workers))))
    use_par = eff_w > 1 and len(key_list) > 1 and urlopen_fn is urllib.request.urlopen
    results: List[Tuple[Tuple[float, float], Optional[str], Optional[str]]]
    if use_par:
        with concurrent.futures.ThreadPoolExecutor(max_workers=eff_w) as pool:
            results = list(pool.map(_query_one, key_list))
    else:
        results = [_query_one(pt) for pt in key_list]

    for pt, lith_cls, mscale in results:
        for orig_i in unique_keys[pt]:
            out[orig_i] = (lith_cls, mscale)
    return out


def ensure_na_substrate_layers(
    env_dir: Path,
    force: bool = False,
    max_workers: Optional[int] = None,
    rscript_bin: Optional[str] = None,
) -> Dict[str, Any]:
    """Provision ISRIC 250 m regolith, USGS DS-425 surficial geology, and EPA Level IV ecoregions."""
    env_p = Path(env_dir)
    reg_res = ensure_regolith_250m_layers(env_p, force=force, max_workers=max_workers, rscript_bin=rscript_bin)
    ds425_res = ensure_usgs_ds425_surficial(env_p, force=force, rscript_bin=rscript_bin)
    epa4_res = ensure_epa_level4_cache(env_p, force=force, rscript_bin=rscript_bin)
    pel_dir = inspect_pelletier_regolith_cache(env_p)
    layers = {
        "regolith_na_250m": reg_res,
        "surficial_ds425": ds425_res,
        "epa_level4": epa4_res,
        "pelletier_regolith": {"status": "cached", "path": str(pel_dir)} if pel_dir else {"status": "optional_not_staged"},
    }
    core_st = {str(reg_res["status"]), str(ds425_res["status"]), str(epa4_res["status"])}
    overall = "cached" if core_st == {"cached"} else ("ready" if core_st <= {"cached", "downloaded"} else "partial")
    return {"status": overall, "layers": layers}


__all__ = (
    "ISRIC_DTB_BASE_URL",
    "ISRIC_REGOLITH_250M_SPECS",
    "MACROSTRAT_MAP_URL",
    "USGS_DS425_FALLBACK_ZIPS",
    "USGS_DS425_INDEX_URL",
    "classify_macrostrat_lithology",
    "classify_surficial_material_text",
    "ensure_epa_level4_cache",
    "ensure_na_substrate_layers",
    "ensure_regolith_250m_layers",
    "ensure_usgs_ds425_surficial",
    "fetch_macrostrat_lithology_batch",
    "inspect_epa_level4_cache",
    "inspect_pelletier_regolith_cache",
    "inspect_regolith_250m_cache",
    "inspect_usgs_ds425_cache",
    "resolve_usgs_ds425_zip_urls",
)
