"""Windowed `/vsicurl/` STAC global COG streaming, Regional Data Packs, and custom GeoTIFF staging."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from plantmatics.core.config.bauplan_registry import infer_rhizosphere_depth_profile, resolve_bauplan_profile
from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.store.db_purge_maintenance import resolve_pipeline_cache_root
from plantmatics.core.runtime.io_utils import atomic_write_text

CHELSA_COG_BASE = "/vsicurl/https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio"
SOILGRIDS_COG_BASE = "/vsicurl/https://files.isric.org/soilgrids/latest/data"
FABDEM_STAC_COLLECTION = "https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn"
GLIM_MACROSTRAT_API = "https://macrostrat.org/api/v2/geologic_units/map"
WWF_RESOLVE_ECOREGIONS_URL = "https://storage.googleapis.com/teow2016/Ecoregions2017.zip"
TDWG_WGSRPD_L3_URL = "https://raw.githubusercontent.com/tdwg/wgsrpd/master/level3/level3.geojson"

SOILGRIDS_PROPERTIES: Tuple[Tuple[str, float], ...] = (
    ("phh2o", 10.0),
    ("sand", 10.0),
    ("clay", 10.0),
    ("silt", 10.0),
    ("cec", 10.0),
    ("cfvo", 10.0),
    ("soc", 10.0),
)

CHELSA_CORE_BIOS: Tuple[int, ...] = tuple(range(1, 20))

REGIONAL_DATA_PACKS: Dict[str, Dict[str, Any]] = {
    "CONUS-Pack": {
        "pack_id": "CONUS-Pack",
        "title": "Conterminous US High-Resolution Edaphic & Lithology Pack",
        "bbox": [-125.0, 24.0, -66.5, 49.5],
        "estimated_gb": 19.0,
        "layers": ["SSURGO", "SOLUS100", "USGS_SGMC", "USGS_3DEP_30m", "USFWS_NWI", "EPA_L3_L4"],
    },
    "Andean-Neotropics-Pack": {
        "pack_id": "Andean-Neotropics-Pack",
        "title": "Andean & Neotropical Montane Cloud-Forest Pack",
        "bbox": [-82.0, -25.0, -60.0, 12.5],
        "estimated_gb": 4.2,
        "layers": ["CHELSA_v2.1", "SoilGrids_2.0_0_200cm", "FABDEM_30m", "GLiM", "TDWG_L3"],
    },
    "Australasia-Pack": {
        "pack_id": "Australasia-Pack",
        "title": "Australia & New Zealand Mediterranean/Temperate Pack",
        "bbox": [112.0, -47.5, 179.0, -10.0],
        "estimated_gb": 4.8,
        "layers": ["CHELSA_v2.1", "SoilGrids_2.0_0_200cm", "FABDEM_30m", "GLiM", "TDWG_L3"],
    },
    "Southern-Africa-Pack": {
        "pack_id": "Southern-Africa-Pack",
        "title": "Cape Floristic & Southern African Karoo Pack",
        "bbox": [14.0, -35.5, 34.0, -21.0],
        "estimated_gb": 2.1,
        "layers": ["CHELSA_v2.1", "SoilGrids_2.0_0_200cm", "FABDEM_30m", "GLiM", "TDWG_L3"],
    },
    "Eurasia-Pack": {
        "pack_id": "Eurasia-Pack",
        "title": "Temperate Eurasia & Alpine Pack",
        "bbox": [-11.0, 34.0, 146.0, 72.0],
        "estimated_gb": 11.5,
        "layers": ["CHELSA_v2.1", "SoilGrids_2.0_0_200cm", "FABDEM_30m", "GLiM", "TDWG_L3"],
    },
}


def compute_cohort_accessible_m_bbox(
    coords_lat_lon: Sequence[Tuple[float, float]],
    *,
    buffer_km: float = 150.0,
    snap_deg: float = 0.25,
) -> Dict[str, Any]:
    """Compute a snapped WGS84 bounding box around valid `(lat, lon)` voucher coordinates."""
    pts: List[Tuple[float, float]] = []
    for item in coords_lat_lon:
        try:
            la, lo = float(item[0]), float(item[1])
        except (TypeError, ValueError, IndexError):
            continue
        if math.isfinite(la) and math.isfinite(lo) and -90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0:
            if not (abs(la) < 1e-4 and abs(lo) < 1e-4):
                pts.append((la, lo))
    if not pts:
        raise ValueError("No valid finite (lat, lon) coordinates supplied for COG bounding box")

    lats = [p[0] for p in pts]
    lons = [p[1] for p in pts]
    lat_mid = 0.5 * (min(lats) + max(lats))
    buf_lat = max(0.25, float(buffer_km) / 110.57)
    buf_lon = max(0.25, float(buffer_km) / max(25.0, 111.32 * abs(math.cos(math.radians(lat_mid)))))
    step = max(0.05, float(snap_deg))

    ymin = max(-85.0, math.floor((min(lats) - buf_lat) / step) * step)
    ymax = min(85.0, math.ceil((max(lats) + buf_lat) / step) * step)
    xmin = max(-180.0, math.floor((min(lons) - buf_lon) / step) * step)
    xmax = min(180.0, math.ceil((max(lons) + buf_lon) / step) * step)
    bbox = [round(xmin, 4), round(ymin, 4), round(xmax, 4), round(ymax, 4)]
    key_str = f"{bbox[0]:.4f}_{bbox[1]:.4f}_{bbox[2]:.4f}_{bbox[3]:.4f}"
    bbox_hash = hashlib.sha256(key_str.encode("utf-8")).hexdigest()[:12]
    in_na = (xmin >= -170.0 and xmax <= -50.0 and ymin >= 14.0 and ymax <= 75.0)
    return {
        "bbox": bbox,
        "bbox_hash": bbox_hash,
        "center_lat": round(lat_mid, 4),
        "center_lon": round(0.5 * (min(lons) + max(lons)), 4),
        "n_points": len(pts),
        "in_north_america": in_na,
        "hemisphere": "southern" if lat_mid < -10.0 else ("tropical" if abs(lat_mid) <= 23.5 else "northern"),
    }


def recommend_regional_data_packs(bbox: Sequence[float]) -> List[Dict[str, Any]]:
    """Return offline Regional Data Packs intersecting `[xmin, ymin, xmax, ymax]`."""
    xmin, ymin, xmax, ymax = [float(x) for x in bbox[:4]]
    hits: List[Dict[str, Any]] = []
    for pack in REGIONAL_DATA_PACKS.values():
        px1, py1, px2, py2 = pack["bbox"]
        if not (xmax < px1 or xmin > px2 or ymax < py1 or ymin > py2):
            hits.append(dict(pack))
    return hits


def build_vsicurl_window_plan(
    coords_lat_lon: Sequence[Tuple[float, float]],
    *,
    bauplan_id: Optional[str] = None,
    target_genus: Optional[str] = None,
    target_family: Optional[str] = None,
    buffer_km: float = 150.0,
    include_climate: bool = True,
    include_soil: bool = True,
    include_terrain: bool = True,
    workspace_root: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Assemble a windowed `/vsicurl/` COG streaming plan matched to the active Bauplan soil depth."""
    bb = compute_cohort_accessible_m_bbox(coords_lat_lon, buffer_km=buffer_km)
    prof = resolve_bauplan_profile(bauplan_id=bauplan_id, target_genus=target_genus, target_family=target_family)
    rhizo = infer_rhizosphere_depth_profile(bauplan_id=prof.bauplan_id)
    cache_root = resolve_pipeline_cache_root(workspace_root) / "global_cog_windows" / f"{bb['bbox_hash']}_{rhizo.regime}"

    layers: List[Dict[str, Any]] = []
    if include_climate:
        for b_idx in CHELSA_CORE_BIOS:
            fname = f"CHELSA_bio{b_idx}_1981-2010_V.2.1.tif"
            layers.append({
                "layer_id": f"chelsa_bio{b_idx}",
                "group": "climate",
                "vsicurl_uri": f"{CHELSA_COG_BASE}/{fname}",
                "local_path": str(cache_root / "climate" / fname),
                "scalar": 1.0,
                "horizon": None,
            })
    if include_soil:
        for prop, scalar in SOILGRIDS_PROPERTIES:
            for hz in rhizo.soilgrids_horizons:
                fname = f"{prop}_{hz}_mean.tif"
                layers.append({
                    "layer_id": f"soilgrids_{prop}_{hz}",
                    "group": "soil",
                    "vsicurl_uri": f"{SOILGRIDS_COG_BASE}/{prop}/{prop}_{hz}_mean.vrt",
                    "local_path": str(cache_root / "soil" / fname),
                    "scalar": float(scalar),
                    "horizon": hz,
                    "horizon_weight": float(rhizo.trapezoidal_weights.get(hz, 1.0)),
                })
    if include_terrain:
        layers.append({
            "layer_id": "fabdem_elevation_30m",
            "group": "terrain",
            "vsicurl_uri": f"/vsicurl/{FABDEM_STAC_COLLECTION}/fabdem_mosaic.vrt",
            "local_path": str(cache_root / "terrain" / "fabdem_window_30m.tif"),
            "scalar": 1.0,
            "horizon": None,
        })

    return {
        "bauplan_id": prof.bauplan_id,
        "rhizosphere_regime": rhizo.regime,
        "depth_max_cm": rhizo.depth_max_cm,
        "soilgrids_horizons": list(rhizo.soilgrids_horizons),
        "trapezoidal_weights": dict(rhizo.trapezoidal_weights),
        "bbox_info": bb,
        "cache_dir": str(cache_root),
        "recommended_regional_packs": recommend_regional_data_packs(bb["bbox"]),
        "vector_references": {
            "glim_macrostrat": GLIM_MACROSTRAT_API,
            "wwf_resolve_ecoregions": WWF_RESOLVE_ECOREGIONS_URL,
            "tdwg_wgsrpd_l3": TDWG_WGSRPD_L3_URL,
        },
        "layers": layers,
    }


def _default_gdalwarp_window(uri: str, dest: Path, bbox: Sequence[float]) -> bool:
    gdalwarp = shutil.which("gdalwarp")
    if not gdalwarp:
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = Path(f"{dest}.{os.getpid()}.tmp.tif")
    cmd = [
        gdalwarp, "-q", "-overwrite",
        "-te", str(bbox[0]), str(bbox[1]), str(bbox[2]), str(bbox[3]),
        "-te_srs", "EPSG:4326", "-t_srs", "EPSG:4326",
        "-co", "COMPRESS=DEFLATE", "-co", "TILED=YES",
        uri, str(tmp_path),
    ]
    env = dict(os.environ)
    env.setdefault("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    env.setdefault("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", ".tif,.tiff,.vrt")
    try:
        res = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=180, check=False)
        if res.returncode == 0 and tmp_path.is_file() and tmp_path.stat().st_size > 256:
            os.replace(tmp_path, dest)
            return True
    except Exception:
        pass
    if tmp_path.exists():
        tmp_path.unlink(missing_ok=True)
    return False


def stream_vsicurl_window_batch(
    plan: Mapping[str, Any],
    *,
    fetch_window_fn: Optional[Callable[[str, Path, Sequence[float]], bool]] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Stream windowed COGs in parallel with polite HTTP range cap and atomic cache writes."""
    layers = list(plan.get("layers") or [])
    bbox = list((plan.get("bbox_info") or {}).get("bbox") or [-180.0, -85.0, 180.0, 85.0])
    fetcher = fetch_window_fn or _default_gdalwarp_window
    base_cap = min(8, max(1, len(layers)))
    eff_cap = min(base_cap, int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else base_cap
    n_w = resolve_max_workers(cap=max(1, eff_cap))

    def _run_one(spec: Mapping[str, Any]) -> Dict[str, Any]:
        dest = Path(str(spec["local_path"]))
        if dest.is_file() and dest.stat().st_size > 256:
            return {"layer_id": spec["layer_id"], "status": "cached", "local_path": str(dest)}
        ok = bool(fetcher(str(spec["vsicurl_uri"]), dest, bbox))
        return {"layer_id": spec["layer_id"], "status": "streamed" if ok else "failed", "local_path": str(dest)}

    if n_w <= 1 or len(layers) < 2:
        statuses = [_run_one(sp) for sp in layers]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            statuses = list(pool.map(_run_one, layers))

    cache_dir = Path(str(plan.get("cache_dir") or "."))
    if cache_dir.parent.exists() or any(s["status"] in ("cached", "streamed") for s in statuses):
        cache_dir.mkdir(parents=True, exist_ok=True)
        manifest_path = cache_dir / "window_stream_manifest.json"
        atomic_write_text(
            manifest_path,
            json.dumps({"plan": dict(plan), "results": statuses}, indent=2, sort_keys=True),
        )
    return {
        "n_total": len(statuses),
        "n_ready": sum(1 for s in statuses if s["status"] in ("cached", "streamed")),
        "n_failed": sum(1 for s in statuses if s["status"] == "failed"),
        "results": statuses,
    }


def stage_custom_user_env_layers(
    layer_paths: Sequence[Union[str, Path]],
    *,
    dest_dir: Union[str, Path],
    copy_files: bool = True,
) -> Dict[str, Any]:
    """Validate and stage drag-and-drop user GeoTIFF/GeoPackage layers for Step 05 extraction."""
    out_dir = Path(dest_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    staged: List[Dict[str, Any]] = []
    valid_exts = {".tif", ".tiff", ".gpkg", ".shp", ".geojson"}

    for raw_p in layer_paths:
        src = Path(raw_p)
        if not src.is_file():
            raise FileNotFoundError(f"Custom environmental layer not found: {src}")
        ext = src.suffix.lower()
        if ext not in valid_exts:
            raise ValueError(f"Unsupported custom layer extension '{ext}' for {src.name}")
        clean_stem = re.sub(r"[^A-Za-z0-9]+", "_", src.stem).strip("_").lower() or "layer"
        pred_name = clean_stem if clean_stem.startswith("custom_") else f"custom_{clean_stem}"
        target = out_dir / f"{pred_name}{ext}"
        if copy_files and src.resolve() != target.resolve():
            tmp = Path(f"{target}.{os.getpid()}.tmp")
            shutil.copy2(src, tmp)
            os.replace(tmp, target)
            eff_path = target
        else:
            eff_path = src.resolve()
        h = hashlib.sha256(eff_path.read_bytes()).hexdigest()
        staged.append({
            "predictor_name": pred_name,
            "layer_type": "raster" if ext in {".tif", ".tiff"} else "vector",
            "path": str(eff_path),
            "sha256": h,
        })

    manifest = {
        "collinearity_gate": {"max_abs_r": 0.70, "max_vif": 5.0},
        "layers": staged,
    }
    manifest_path = out_dir / "custom_layers_manifest.json"
    atomic_write_text(manifest_path, json.dumps(manifest, indent=2, sort_keys=True))
    return {"manifest_path": str(manifest_path), "n_staged": len(staged), "layers": staged}


def classify_cohort_env_region(
    *,
    vouchers_csv: Optional[Union[str, Path]] = None,
    db_path: Optional[Union[str, Path]] = None,
    coords_lat_lon: Optional[Sequence[Tuple[float, float]]] = None,
) -> Dict[str, Any]:
    """Inspect voucher coordinates to route CONUS high-res layers vs. global COG STAC streaming."""
    pts: List[Tuple[float, float]] = []
    if coords_lat_lon:
        for item in coords_lat_lon:
            try:
                la, lo = float(item[0]), float(item[1])
                if math.isfinite(la) and math.isfinite(lo) and -90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0 and not (abs(la) < 1e-4 and abs(lo) < 1e-4):
                    pts.append((la, lo))
            except (TypeError, ValueError, IndexError):
                continue
    if not pts and vouchers_csv is not None and Path(vouchers_csv).is_file():
        try:
            with Path(vouchers_csv).open("r", encoding="utf-8-sig", newline="") as fh:
                for row in csv.DictReader(fh):
                    try:
                        la = float(row.get("decimalLatitude") or row.get("latitude") or "nan")
                        lo = float(row.get("decimalLongitude") or row.get("longitude") or "nan")
                        if math.isfinite(la) and math.isfinite(lo) and -90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0 and not (abs(la) < 1e-4 and abs(lo) < 1e-4):
                            pts.append((la, lo))
                    except (TypeError, ValueError):
                        continue
        except Exception:
            pass
    if not pts and db_path is not None and Path(db_path).is_file():
        try:
            conn = sqlite3.connect(str(db_path))
            try:
                for la_r, lo_r in conn.execute("SELECT decimalLatitude, decimalLongitude FROM vouchers WHERE decimalLatitude IS NOT NULL AND decimalLongitude IS NOT NULL;").fetchall():
                    la, lo = float(la_r), float(lo_r)
                    if math.isfinite(la) and math.isfinite(lo) and -90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0 and not (abs(la) < 1e-4 and abs(lo) < 1e-4):
                        pts.append((la, lo))
            finally:
                conn.close()
        except Exception:
            pass
    if not pts:
        return {"is_conus": True, "region": "conus_default", "n_coords": 0, "coords": []}
    in_conus_cnt = sum(1 for la, lo in pts if 24.0 <= la <= 50.0 and -126.0 <= lo <= -66.0)
    is_conus = (in_conus_cnt / len(pts)) >= 0.50
    return {
        "is_conus": is_conus,
        "region": "conus" if is_conus else "global_non_conus",
        "n_coords": len(pts),
        "n_conus": in_conus_cnt,
        "coords": pts,
    }
