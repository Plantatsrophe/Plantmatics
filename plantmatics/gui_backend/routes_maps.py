"""FastAPI map tile proxy with persistent disk cache, raster overlay renderer, and GIS exports."""

from __future__ import annotations

import base64
from io import BytesIO
import math
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
import urllib.error
import urllib.request

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import FileResponse, Response
import numpy as np
from PIL import Image
from pydantic import BaseModel, Field

from plantmatics.core.runtime.tls_utils import build_verified_ssl_context
from plantmatics.gui_backend.gis_exporters import export_map_gis_file
from plantmatics.packaging_tools.resumable_downloader import is_airgapped_mode

router = APIRouter(prefix="/api/v2/maps", tags=["maps"])

_TILE_USER_AGENT = "PlantmaticsStudio/1.1 (+https://github.com/Plantatsrophe/Plantmatics)"

BASEMAP_STYLES: List[Dict[str, Any]] = [
    {
        "style_id": "dark_carto",
        "label": "Dark Carto",
        "attribution": "© OpenStreetMap contributors © CARTO",
        "max_zoom": 18,
        "requires_network": True,
        "urls": [
            "https://a.basemaps.cartocdn.com/dark_all/{z}/{x}/{y}@2x.png",
            "https://b.basemaps.cartocdn.com/dark_all/{z}/{x}/{y}.png",
        ],
    },
    {
        "style_id": "light_carto",
        "label": "Light Carto",
        "attribution": "© OpenStreetMap contributors © CARTO",
        "max_zoom": 18,
        "requires_network": True,
        "urls": [
            "https://a.basemaps.cartocdn.com/light_all/{z}/{x}/{y}@2x.png",
            "https://b.basemaps.cartocdn.com/light_all/{z}/{x}/{y}.png",
        ],
    },
    {
        "style_id": "satellite",
        "label": "Satellite Imagery",
        "attribution": "Tiles © Esri — World Imagery",
        "max_zoom": 17,
        "requires_network": True,
        "urls": [
            "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}",
        ],
    },
    {
        "style_id": "topo",
        "label": "Topographic",
        "attribution": "© OpenTopoMap (CC-BY-SA) / Esri World Topo",
        "max_zoom": 17,
        "requires_network": True,
        "urls": [
            "https://tile.opentopomap.org/{z}/{x}/{y}.png",
            "https://server.arcgisonline.com/ArcGIS/rest/services/World_Topo_Map/MapServer/tile/{z}/{y}/{x}",
        ],
    },
    {
        "style_id": "offline_vector",
        "label": "Offline Vector",
        "attribution": "Plantmatics Built-In Offline Vector Basemap",
        "max_zoom": 12,
        "requires_network": False,
        "urls": [],
    },
]
_STYLE_BY_ID: Dict[str, Dict[str, Any]] = {s["style_id"]: s for s in BASEMAP_STYLES}


class GisExportRequest(BaseModel):
    format: str = Field(default="gpkg", description="gpkg | geojson | kml")
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    include_eoo_hulls: bool = True
    include_aoo_grid: bool = False
    output_dir: Optional[str] = None
    filename_stem: str = "plantmatics_filtered_vouchers"
    return_inline: bool = False


class RasterOverlayRequest(BaseModel):
    raster_path: Optional[str] = None
    ramp: str = "viridis"
    bounds: Optional[List[float]] = None  # [west, south, east, north]
    occurrences: List[Dict[str, Any]] = Field(default_factory=list)
    label: str = "SDM Habitat Suitability (terra)"


def _tile_cache_root(request: Request) -> Path:
    ws = Path(getattr(request.app.state, "workspace_root", Path.cwd()))
    return ws / "tile_cache"


def _map_exports_root(request: Request, explicit_dir: Optional[str] = None) -> Path:
    if explicit_dir and str(explicit_dir).strip():
        return Path(explicit_dir).expanduser().resolve() / "map_exports"
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and act.get("exports_dir"):
        return Path(str(act["exports_dir"])) / "map_exports"
    ws = Path(getattr(request.app.state, "workspace_root", Path.cwd()))
    return ws / "data" / ".gui_exports" / "map_exports"


def _detect_image_media_type(raw: bytes) -> Optional[str]:
    if raw.startswith(b"\x89PNG\r\n\x1a\n"):
        return "image/png"
    if raw.startswith(b"\xff\xd8\xff"):
        return "image/jpeg"
    if raw.startswith(b"RIFF") and raw[8:12] == b"WEBP":
        return "image/webp"
    return None


def _fetch_upstream_tile(urls: List[str], z: int, x: int, y: int) -> Tuple[bytes, str]:
    ctx = build_verified_ssl_context()
    last_err: Optional[Exception] = None
    for tmpl in urls:
        url = tmpl.format(z=z, x=x, y=y)
        req = urllib.request.Request(url, headers={"User-Agent": _TILE_USER_AGENT, "Accept": "image/png,image/jpeg,image/*"})
        try:
            with urllib.request.urlopen(req, timeout=8.0, context=ctx) as resp:
                data = resp.read()
                mtype = _detect_image_media_type(data)
                if mtype:
                    return data, mtype
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
    raise HTTPException(status_code=502, detail=f"Upstream map tile unavailable: {last_err or 'invalid image response'}")


def _colorize_grid(arr: np.ndarray, ramp: str = "viridis") -> Image.Image:
    # Perceptually uniform 5-stop LUTs (RGBA with 0 alpha for NaN/low-nodata)
    stops: Dict[str, List[Tuple[int, int, int]]] = {
        "viridis": [(68, 1, 84), (59, 82, 139), (33, 145, 140), (94, 201, 98), (253, 231, 37)],
        "magma": [(15, 11, 35), (106, 28, 129), (182, 54, 121), (241, 96, 93), (252, 253, 191)],
        "botanical": [(16, 42, 46), (29, 98, 92), (63, 163, 122), (168, 214, 114), (244, 234, 134)],
    }
    palette = stops.get(str(ramp or "viridis").lower(), stops["viridis"])
    valid = np.isfinite(arr)
    rgba = np.zeros((arr.shape[0], arr.shape[1], 4), dtype=np.uint8)
    if not np.any(valid):
        return Image.fromarray(rgba, mode="RGBA")
    vmin = float(np.nanpercentile(arr[valid], 2))
    vmax = float(np.nanpercentile(arr[valid], 98))
    span = max(1e-9, vmax - vmin)
    norm = np.clip((np.where(valid, arr, vmin) - vmin) / span, 0.0, 1.0)
    scaled = norm * (len(palette) - 1)
    idx0 = np.floor(scaled).astype(np.int32)
    idx1 = np.minimum(len(palette) - 1, idx0 + 1)
    frac = (scaled - idx0)[..., None]
    lut = np.asarray(palette, dtype=np.float32)
    rgb = (lut[idx0] * (1.0 - frac) + lut[idx1] * frac).astype(np.uint8)
    rgba[..., :3] = rgb
    alpha = np.where(valid & (norm > 0.04), np.clip(45 + norm * 195, 0, 235), 0).astype(np.uint8)
    rgba[..., 3] = alpha
    return Image.fromarray(rgba, mode="RGBA")


def _read_ascii_grid(path: Path) -> Tuple[np.ndarray, List[float]]:
    header: Dict[str, float] = {}
    rows: List[List[float]] = []
    for raw_ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        parts = ln.split()
        if len(parts) == 2 and parts[0].lower() in {"ncols", "nrows", "xllcorner", "yllcorner", "xllcenter", "yllcenter", "cellsize", "nodata_value"}:
            header[parts[0].lower()] = float(parts[1])
        else:
            rows.append([float(t) for t in parts])
    arr = np.asarray(rows, dtype=np.float32)
    nodata = header.get("nodata_value", -9999.0)
    arr = np.where(np.isclose(arr, nodata), np.nan, arr)
    ncols = int(header.get("ncols", arr.shape[1]))
    nrows = int(header.get("nrows", arr.shape[0]))
    cs = float(header.get("cellsize", 0.1))
    west = float(header.get("xllcorner", header.get("xllcenter", -86.0) - 0.5 * cs))
    south = float(header.get("yllcorner", header.get("yllcenter", 32.0) - 0.5 * cs))
    return arr, [round(west, 5), round(south, 5), round(west + ncols * cs, 5), round(south + nrows * cs, 5)]


def _extract_pil_geotiff_bounds(img: Image.Image, fallback_bounds: List[float]) -> List[float]:
    """Read WGS84 ModelPixelScale (33550) and ModelTiepoint (33922) tags via Pillow."""
    tags = getattr(img, "tag_v2", None)
    if not tags:
        return fallback_bounds
    scale = tags.get(33550)
    tie = tags.get(33922)
    if scale and tie and len(scale) >= 2 and len(tie) >= 6:
        sx, sy = float(scale[0]), float(scale[1])
        px, py, ox, oy = float(tie[0]), float(tie[1]), float(tie[3]), float(tie[4])
        west = ox - px * sx
        north = oy + py * sy
        east = west + img.width * sx
        south = north - img.height * sy
        if -180.5 <= west <= 180.5 and -90.5 <= south <= 90.5 and east > west and north > south:
            return [round(west, 5), round(south, 5), round(east, 5), round(north, 5)]
    return fallback_bounds


def _read_geotiff_or_image(path: Path, fallback_bounds: List[float]) -> Tuple[np.ndarray, List[float]]:
    try:
        from osgeo import gdal  # type: ignore[import-untyped]
        ds = gdal.Open(str(path))
        if ds is not None:
            band = ds.GetRasterBand(1)
            arr = band.ReadAsArray().astype(np.float32)
            nd = band.GetNoDataValue()
            if nd is not None:
                arr = np.where(np.isclose(arr, float(nd)), np.nan, arr)
            gt = ds.GetGeoTransform()
            w, h = ds.RasterXSize, ds.RasterYSize
            west, north = gt[0], gt[3]
            east, south = west + gt[1] * w, north + gt[5] * h
            ds = None
            return arr, [round(min(west, east), 5), round(min(south, north), 5), round(max(west, east), 5), round(max(south, north), 5)]
    except Exception:
        pass
    with Image.open(path) as img:
        bounds = _extract_pil_geotiff_bounds(img, fallback_bounds)
        arr = np.asarray(img.convert("F"), dtype=np.float32)
    arr = np.where((np.abs(arr) > 1e20) | (arr <= -9990.0), np.nan, arr)
    return arr, bounds


def _discover_study_rasters(request: Request) -> List[Dict[str, Any]]:
    """List real GeoTIFF / ASCII rasters staged or computed inside the active study."""
    act = getattr(request.app.state, "active_study", None)
    study_dir = Path(str(act["study_dir"])) if isinstance(act, dict) and act.get("study_dir") else None
    if not study_dir or not study_dir.is_dir():
        return []
    found: List[Dict[str, Any]] = []
    seen: set[str] = set()
    search_roots = [
        ("sdm_output", study_dir / "runs" / "latest"),
        ("environmental", study_dir / "data" / "environmental"),
        ("exports", study_dir / "exports"),
    ]
    for category, root in search_roots:
        if not root.is_dir():
            continue
        for p in sorted(root.rglob("*")):
            if not p.is_file() or p.suffix.lower() not in {".tif", ".tiff", ".asc"}:
                continue
            rp = str(p.resolve())
            if rp in seen:
                continue
            seen.add(rp)
            found.append({
                "path": str(p),
                "label": p.name,
                "category": category,
                "size_kb": round(p.stat().st_size / 1024.0, 1),
            })
    return found


@router.get("/styles")
def api_map_styles(request: Request) -> Dict[str, Any]:
    cache_dir = _tile_cache_root(request)
    tile_count = 0
    total_bytes = 0
    if cache_dir.is_dir():
        for p in cache_dir.rglob("*"):
            if p.is_file() and not p.name.endswith(".tmp"):
                tile_count += 1
                total_bytes += p.stat().st_size
    return {
        "styles": [
            {
                "style_id": s["style_id"],
                "label": s["label"],
                "attribution": s["attribution"],
                "max_zoom": s["max_zoom"],
                "requires_network": s["requires_network"],
            }
            for s in BASEMAP_STYLES
        ],
        "airgapped": is_airgapped_mode(),
        "tile_cache_dir": str(cache_dir),
        "cached_tiles": tile_count,
        "cache_mb": round(total_bytes / (1024.0 * 1024.0), 2),
    }


@router.get("/tiles/{style}/{z}/{x}/{y_raw}")
def api_proxy_map_tile(request: Request, style: str, z: int, x: int, y_raw: str) -> Response:
    spec = _STYLE_BY_ID.get(str(style).strip().lower())
    if spec is None or not spec["urls"]:
        raise HTTPException(status_code=404, detail=f"Unknown or non-raster basemap style '{style}'.")
    y_clean = y_raw[:-4] if y_raw.lower().endswith(".png") else y_raw
    if not y_clean.isdigit():
        raise HTTPException(status_code=422, detail=f"Invalid tile y coordinate '{y_raw}'.")
    y = int(y_clean)
    if z < 0 or z > 20 or x < 0 or y < 0 or x >= (1 << z) or y >= (1 << z):
        raise HTTPException(status_code=422, detail=f"Tile coordinate out of bounds: z={z}, x={x}, y={y}.")

    cache_file = _tile_cache_root(request) / spec["style_id"] / str(z) / str(x) / f"{y}.png"
    if cache_file.is_file() and cache_file.stat().st_size > 0:
        data = cache_file.read_bytes()
        mtype = _detect_image_media_type(data) or "image/png"
        return Response(
            content=data,
            media_type=mtype,
            headers={"Cache-Control": "public, max-age=604800", "X-Plantmatics-Tile-Cache": "HIT"},
        )

    if is_airgapped_mode():
        raise HTTPException(
            status_code=503,
            detail="PLANTMATICS_AIRGAPPED=1 is active: uncached outbound map tile fetch blocked.",
        )

    data, mtype = _fetch_upstream_tile(spec["urls"], z, x, y)
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache_file.parent / f"{cache_file.name}.{os.getpid()}.tmp"
    tmp.write_bytes(data)
    os.replace(tmp, cache_file)
    return Response(
        content=data,
        media_type=mtype,
        headers={"Cache-Control": "public, max-age=604800", "X-Plantmatics-Tile-Cache": "MISS"},
    )


@router.post("/export-gis")
def api_export_gis(request: Request, body: GisExportRequest) -> Dict[str, Any]:
    out_dir = _map_exports_root(request, body.output_dir)
    try:
        res = export_map_gis_file(
            fmt=body.format,
            vouchers=body.vouchers,
            output_dir=out_dir,
            filename_stem=body.filename_stem,
            include_eoo_hulls=body.include_eoo_hulls,
            include_aoo_grid=body.include_aoo_grid,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    payload: Dict[str, Any] = {
        "format": res["format"],
        "filename": res["filename"],
        "path": res["path"],
        "size_bytes": res["size_bytes"],
        "n_vouchers": res["n_vouchers"],
        "n_hulls": res["n_hulls"],
        "n_aoo_cells": res["n_aoo_cells"],
        "download_url": f"/api/v2/maps/export-download/{res['filename']}",
    }
    if body.return_inline and res.get("inline_text") is not None:
        payload["content_text"] = res["inline_text"]
    return payload


@router.get("/export-download/{filename}")
def api_download_gis_export(request: Request, filename: str) -> FileResponse:
    safe_name = Path(filename).name
    if safe_name != filename or Path(safe_name).suffix.lower() not in {".gpkg", ".geojson", ".kml"}:
        raise HTTPException(status_code=400, detail="Invalid GIS export filename.")
    target = _map_exports_root(request) / safe_name
    if not target.is_file():
        raise HTTPException(status_code=404, detail=f"GIS export '{safe_name}' not found.")
    media = {
        ".gpkg": "application/geopackage+sqlite3",
        ".geojson": "application/geo+json",
        ".kml": "application/vnd.google-earth.kml+xml",
    }[target.suffix.lower()]
    return FileResponse(path=str(target), media_type=media, filename=safe_name)


@router.get("/study-rasters")
def api_list_study_rasters(request: Request) -> Dict[str, Any]:
    act = getattr(request.app.state, "active_study", None)
    rasters = _discover_study_rasters(request)
    return {
        "study_id": act.get("study_id") if isinstance(act, dict) else None,
        "rasters": rasters,
        "count": len(rasters),
    }


@router.post("/raster-overlay")
def api_raster_overlay(request: Request, body: RasterOverlayRequest) -> Dict[str, Any]:
    fallback_bounds = body.bounds if (body.bounds and len(body.bounds) == 4) else [-86.0, 32.0, -75.0, 41.0]
    rp: Optional[Path] = None
    if body.raster_path and str(body.raster_path).strip():
        cand = Path(str(body.raster_path)).expanduser()
        if cand.is_file():
            rp = cand
    else:
        study_rasters = _discover_study_rasters(request)
        if study_rasters:
            rp = Path(study_rasters[0]["path"])

    if rp is None or rp.suffix.lower() not in {".asc", ".tif", ".tiff", ".png", ".jpg", ".jpeg"}:
        return {
            "available": False,
            "image_data_url": None,
            "bounds": fallback_bounds,
            "min_val": None,
            "max_val": None,
            "label": body.label,
            "ramp": body.ramp,
            "width": 0,
            "height": 0,
            "source_kind": "none",
            "reason": (
                "No real GeoTIFF or ASCII raster is available for the active study. "
                "Stage environmental rasters or run Step 05 Ecological Modeling."
            ),
        }

    ext = rp.suffix.lower()
    if ext == ".asc":
        grid, bounds = _read_ascii_grid(rp)
        source_kind = "ascii_grid"
    else:
        grid, bounds = _read_geotiff_or_image(rp, fallback_bounds)
        source_kind = "geotiff" if ext in {".tif", ".tiff"} else "image_raster"
    label = rp.name

    # Downsample huge rasters smoothly for interactive WebGL overlay
    max_dim = 512
    if grid.shape[0] > max_dim or grid.shape[1] > max_dim:
        sy = max(1, grid.shape[0] // max_dim)
        sx = max(1, grid.shape[1] // max_dim)
        grid = grid[::sy, ::sx]

    img = _colorize_grid(grid, ramp=body.ramp)
    buf = BytesIO()
    img.save(buf, format="PNG")
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    finite = grid[np.isfinite(grid)]
    return {
        "available": True,
        "image_data_url": f"data:image/png;base64,{b64}",
        "bounds": bounds,
        "min_val": round(float(finite.min()), 4) if finite.size else 0.0,
        "max_val": round(float(finite.max()), 4) if finite.size else 1.0,
        "label": label,
        "raster_path": str(rp),
        "ramp": body.ramp,
        "width": img.width,
        "height": img.height,
        "source_kind": source_kind,
    }
