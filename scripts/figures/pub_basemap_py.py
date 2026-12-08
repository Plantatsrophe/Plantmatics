#!/usr/bin/env python3
"""
Shared EPSG:5070 North American (US states + Canadian provinces + Great Lakes)
cartographic renderer, degree graticule formatter, metric scale bar, and
continental locator inset for Python publication plates.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
_BASEMAP_CACHE: Optional[Dict[str, List[Tuple[np.ndarray, np.ndarray]]]] = None

# Snyder (1987) NAD83 / Conus Albers Equal-Area (EPSG:5070) constants in meters
_A_M = 6378137.0
_E2 = 0.00669438002290
_E = math.sqrt(_E2)
_LON0_RAD = math.radians(-96.0)


def _albers_q(phi_rad: np.ndarray) -> np.ndarray:
    sin_p = np.sin(phi_rad)
    e_sin = _E * sin_p
    return (1.0 - _E2) * (
        sin_p / (1.0 - e_sin * e_sin) - (1.0 / (2.0 * _E)) * np.log((1.0 - e_sin) / (1.0 + e_sin))
    )


def _albers_m(phi_f: float) -> float:
    s = math.sin(phi_f)
    return math.cos(phi_f) / math.sqrt(1.0 - _E2 * s * s)


_PHI1, _PHI2, _PHI0 = math.radians(29.5), math.radians(45.5), math.radians(23.0)
_M1, _M2 = _albers_m(_PHI1), _albers_m(_PHI2)
_Q1 = float(_albers_q(np.asarray(_PHI1)))
_Q2 = float(_albers_q(np.asarray(_PHI2)))
_Q0 = float(_albers_q(np.asarray(_PHI0)))
_N_CONE = (_M1 * _M1 - _M2 * _M2) / (_Q2 - _Q1)
_C_CONE = _M1 * _M1 + _N_CONE * _Q1
_RHO0_M = _A_M * math.sqrt(_C_CONE - _N_CONE * _Q0) / _N_CONE


def project_albers_5070_km(lon_deg: Any, lat_deg: Any) -> Tuple[np.ndarray, np.ndarray]:
    """Project WGS84/NAD83 `(lon, lat)` degrees to EPSG:5070 `(x_km, y_km)`."""
    lon_a = np.asarray(lon_deg, dtype=np.float64)
    lat_a = np.asarray(lat_deg, dtype=np.float64)
    q = _albers_q(np.radians(np.clip(lat_a, -89.5, 89.5)))
    rho = _A_M * np.sqrt(np.maximum(_C_CONE - _N_CONE * q, 0.0)) / _N_CONE
    theta = _N_CONE * (np.radians(lon_a) - _LON0_RAD)
    return (rho * np.sin(theta)) * 1e-3, (_RHO0_M - rho * np.cos(theta)) * 1e-3


def invert_albers_5070_lonlat(x_km: Any, y_km: Any) -> Tuple[np.ndarray, np.ndarray]:
    """Invert EPSG:5070 `(x_km, y_km)` back to `(lon_deg, lat_deg)` for graticule ticks."""
    xm = np.asarray(x_km, dtype=np.float64) * 1e3
    ym = np.asarray(y_km, dtype=np.float64) * 1e3
    dy = _RHO0_M - ym
    rho = np.hypot(xm, dy)
    theta = np.arctan2(xm, dy)
    q = (_C_CONE - (rho * _N_CONE / _A_M) ** 2) / _N_CONE
    beta = np.arcsin(np.clip(q / (1.0 - ((1.0 - _E2) / (2.0 * _E)) * math.log((1.0 - _E) / (1.0 + _E))), -1.0, 1.0))
    lat_r = (
        beta
        + (_E2 / 3.0 + 31.0 * _E2**2 / 180.0 + 517.0 * _E2**3 / 5040.0) * np.sin(2.0 * beta)
        + (23.0 * _E2**2 / 360.0 + 251.0 * _E2**3 / 3780.0) * np.sin(4.0 * beta)
    )
    lon_d = np.degrees(_LON0_RAD + theta / _N_CONE)
    return lon_d, np.degrees(lat_r)


def _load_na_rings_projected_km() -> Dict[str, List[Tuple[np.ndarray, np.ndarray]]]:
    global _BASEMAP_CACHE
    if _BASEMAP_CACHE is not None:
        return _BASEMAP_CACHE

    json_p = PROJECT_ROOT / "data" / "environmental" / "basemap" / "na_basemap_lonlat.json"
    if not json_p.is_file():
        r_script = (
            "source('scripts/figures/theme_packera_pub.R'); "
            "invisible(.build_na_basemap_5070_bundle(allow_download = TRUE))"
        )
        try:
            subprocess.run(["Rscript", "-e", r_script], cwd=str(PROJECT_ROOT), check=False, timeout=45, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except Exception:
            pass

    out: Dict[str, List[Tuple[np.ndarray, np.ndarray]]] = {"admin1": [], "lakes": []}
    if json_p.is_file():
        try:
            raw = json.loads(json_p.read_text(encoding="utf-8"))
            for key in ("admin1", "lakes"):
                for ring in raw.get(key, []):
                    xk, yk = project_albers_5070_km(ring["lon"], ring["lat"])
                    if xk.size >= 4:
                        out[key].append((xk, yk))
        except Exception:
            pass

    if not out["admin1"]:
        cnty_p = PROJECT_ROOT / "data" / "environmental" / "epa_ecoregions_l3" / "us_counties.geojson"
        if cnty_p.is_file():
            try:
                gj = json.loads(cnty_p.read_text(encoding="utf-8"))
                for feat in gj.get("features", [])[::4]:
                    geom = feat.get("geometry") or {}
                    polys = geom.get("coordinates", [])
                    if geom.get("type") == "Polygon":
                        polys = [polys]
                    for poly in polys:
                        if poly and len(poly[0]) >= 4:
                            arr = np.asarray(poly[0], dtype=np.float64)
                            out["admin1"].append(project_albers_5070_km(arr[:, 0], arr[:, 1]))
            except Exception:
                pass

    if out["admin1"]:
        _BASEMAP_CACHE = out
    return out


def draw_na_basemap_py(
    ax: Any,
    lon_vals: Sequence[float],
    lat_vals: Sequence[float],
    geographic_scope: str = "eastern_na",
    add_locator_inset: bool = True,
) -> Tuple[Tuple[float, float], Tuple[float, float]]:
    """Render EPSG:5070 US states + Canadian provinces + Great Lakes, graticules, scale bar, and locator inset."""
    from matplotlib.collections import PolyCollection

    lon_a = np.asarray(lon_vals, dtype=np.float64)
    lat_a = np.asarray(lat_vals, dtype=np.float64)
    ok = np.isfinite(lon_a) & np.isfinite(lat_a) & (lat_a >= 10.0) & (lat_a <= 75.0) & (lon_a >= -170.0) & (lon_a <= -50.0)
    lon_ok = lon_a[ok] if np.any(ok) else np.array([-94.0, -72.0])
    lat_ok = lat_a[ok] if np.any(ok) else np.array([29.0, 47.0])

    east_m = (lon_ok >= -103.5) & (lat_ok <= 54.5)
    has_west = bool(np.any(~east_m) and np.any(east_m))
    use_east = (geographic_scope == "eastern_na" and bool(np.any(east_m))) or (
        geographic_scope == "auto" and has_west and float(np.mean(east_m)) >= 0.72
    )
    lon_f = lon_ok[east_m] if use_east else lon_ok
    lat_f = lat_ok[east_m] if use_east else lat_ok

    pad_lon = max(2.2, 0.12 * float(np.ptp(lon_f)))
    pad_lat = max(1.8, 0.12 * float(np.ptp(lat_f)))
    ll_xmin = max(-104.5 if use_east else -168.0, float(lon_f.min()) - pad_lon)
    ll_xmax = min(-52.0, float(lon_f.max()) + pad_lon)
    ll_ymin = max(24.0 if use_east else 18.0, float(lat_f.min()) - pad_lat)
    ll_ymax = min(54.0 if use_east else 72.0, float(lat_f.max()) + pad_lat)

    bb_x, bb_y = project_albers_5070_km(
        [ll_xmin, ll_xmax, ll_xmax, ll_xmin, 0.5 * (ll_xmin + ll_xmax)],
        [ll_ymin, ll_ymin, ll_ymax, ll_ymax, ll_ymax],
    )
    xlim_km = (float(bb_x.min()), float(bb_x.max()))
    ylim_km = (float(bb_y.min()), float(bb_y.max()))

    ax.set_facecolor("#EBF2F7")
    rings = _load_na_rings_projected_km()
    if rings["admin1"]:
        adm_verts = [np.column_stack((xk, yk)) for xk, yk in rings["admin1"]]
        ax.add_collection(PolyCollection(adm_verts, facecolors="#F8FAFC", edgecolors="#CBD5E1", linewidths=0.55, zorder=1))
    if rings["lakes"]:
        lk_verts = [np.column_stack((xk, yk)) for xk, yk in rings["lakes"]]
        ax.add_collection(PolyCollection(lk_verts, facecolors="#EBF2F7", edgecolors="#94A3B8", linewidths=0.45, zorder=1.4))

    # Graticules + clean °W / °N axis tick labels
    step_lon = 5 if (ll_xmax - ll_xmin) <= 26 else 10
    step_lat = 5 if (ll_ymax - ll_ymin) <= 22 else 10
    lat_samp = np.linspace(ll_ymin - 6.0, ll_ymax + 6.0, 60)
    lon_samp = np.linspace(ll_xmin - 10.0, ll_xmax + 10.0, 60)
    xt_pos, xt_lbl = [], []
    for m_lon in range(int(math.floor(ll_xmin / step_lon)) * step_lon, int(math.ceil(ll_xmax / step_lon) + 1) * step_lon, step_lon):
        gx, gy = project_albers_5070_km(np.full_like(lat_samp, float(m_lon)), lat_samp)
        ax.plot(gx, gy, color="#CBD5E1", lw=0.45, ls=":", alpha=0.80, zorder=1.6)
        bx_pt, _ = project_albers_5070_km(float(m_lon), ll_ymin + 0.12 * (ll_ymax - ll_ymin))
        if xlim_km[0] + 40.0 < float(bx_pt) < xlim_km[1] - 40.0:
            xt_pos.append(float(bx_pt))
            xt_lbl.append(f"{abs(m_lon)}\u00b0W" if m_lon < 0 else f"{m_lon}\u00b0E")
    yt_pos, yt_lbl = [], []
    for p_lat in range(int(math.floor(ll_ymin / step_lat)) * step_lat, int(math.ceil(ll_ymax / step_lat) + 1) * step_lat, step_lat):
        gx, gy = project_albers_5070_km(lon_samp, np.full_like(lon_samp, float(p_lat)))
        ax.plot(gx, gy, color="#CBD5E1", lw=0.45, ls=":", alpha=0.80, zorder=1.6)
        _, ly_pt = project_albers_5070_km(ll_xmin + 0.08 * (ll_xmax - ll_xmin), float(p_lat))
        if ylim_km[0] + 40.0 < float(ly_pt) < ylim_km[1] - 40.0:
            yt_pos.append(float(ly_pt))
            yt_lbl.append(f"{p_lat}\u00b0N")

    ax.set_xlim(*xlim_km)
    ax.set_ylim(*ylim_km)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks(xt_pos)
    ax.set_xticklabels(xt_lbl, fontsize=9.2, color="#334155")
    ax.set_yticks(yt_pos)
    ax.set_yticklabels(yt_lbl, fontsize=9.2, color="#334155")
    for sp in ax.spines.values():
        sp.set_edgecolor("#94A3B8")
        sp.set_linewidth(0.8)

    # Metric scale bar + North arrow positioned over Atlantic bottom-right corner
    sx = xlim_km[1] - xlim_km[0]
    sy = ylim_km[1] - ylim_km[0]
    bar_opts = (50, 100, 200, 250, 500, 1000)
    bar_km = min(bar_opts, key=lambda b: abs(b - 0.20 * sx))
    bx1 = xlim_km[1] - 0.06 * sx
    bx0 = bx1 - float(bar_km)
    by0 = ylim_km[0] + 0.065 * sy
    ax.plot([bx0, bx1], [by0, by0], color="white", lw=4.2, solid_capstyle="butt", zorder=6)
    ax.plot([bx0, bx1], [by0, by0], color="#1E293B", lw=2.0, solid_capstyle="butt", zorder=6.2)
    ax.text(0.5 * (bx0 + bx1), by0 + 0.025 * sy, f"{bar_km} km", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#1E293B",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.86), zorder=6.3)
    nx, ny0, ny1 = bx1 - 0.03 * sx, by0 + 0.085 * sy, by0 + 0.155 * sy
    ax.annotate("", xy=(nx, ny1), xytext=(nx, ny0), arrowprops=dict(arrowstyle="-|>", lw=1.4, color="#1E293B"), zorder=6.3)
    ax.text(nx, ny1 + 0.012 * sy, "N", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#1E293B",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.86), zorder=6.3)

    show_inset = add_locator_inset and rings["admin1"] and ((use_east and has_west) or (ll_xmax - ll_xmin) < 32.0)
    if show_inset:
        ax_in = ax.inset_axes([0.018, 0.72, 0.27, 0.26])
        ax_in.set_facecolor("#EBF2F7")
        ax_in.add_collection(PolyCollection([np.column_stack((xk, yk)) for xk, yk in rings["admin1"]], facecolors="#F8FAFC", edgecolors="#94A3B8", linewidths=0.28, zorder=1))
        if rings["lakes"]:
            ax_in.add_collection(PolyCollection([np.column_stack((xk, yk)) for xk, yk in rings["lakes"]], facecolors="#EBF2F7", edgecolors="#94A3B8", linewidths=0.20, zorder=1.3))
        px_all, py_all = project_albers_5070_km(lon_ok, lat_ok)
        step = max(1, int(math.ceil(px_all.size / 1000.0)))
        ax_in.scatter(px_all[::step], py_all[::step], s=1.2, c="#475569", alpha=0.22, linewidths=0, zorder=2)
        rx = [xlim_km[0], xlim_km[1], xlim_km[1], xlim_km[0], xlim_km[0]]
        ry = [ylim_km[0], ylim_km[0], ylim_km[1], ylim_km[1], ylim_km[0]]
        ax_in.fill(rx, ry, facecolor="#D55E00", alpha=0.14, zorder=2.8)
        ax_in.plot(rx, ry, color="#D55E00", lw=1.25, zorder=3.0)
        lo_w, lo_e, la_s, la_n = (-154.0, -52.0, 20.0, 66.0) if has_west else (-106.0, -54.0, 22.0, 54.0)
        na_lon = np.concatenate([np.linspace(lo_w, lo_e, 36), np.full(24, lo_e), np.linspace(lo_e, lo_w, 36), np.full(24, lo_w)])
        na_lat = np.concatenate([np.full(36, la_s), np.linspace(la_s, la_n, 24), np.full(36, la_n), np.linspace(la_n, la_s, 24)])
        na_x, na_y = project_albers_5070_km(na_lon, na_lat)
        ax_in.set_xlim(float(na_x.min()), float(na_x.max()))
        ax_in.set_ylim(float(na_y.min()), float(na_y.max()))
        ax_in.set_aspect("equal", adjustable="box")
        ax_in.set_anchor("NW")
        ax_in.set_xticks([])
        ax_in.set_yticks([])
        for sp in ax_in.spines.values():
            sp.set_edgecolor("#475569")
            sp.set_linewidth(0.85)

    return xlim_km, ylim_km
