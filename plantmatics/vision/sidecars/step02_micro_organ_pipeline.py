"""Layer B dissecting-scope micro-organ extractor and Layer C bench-CSV MFA ingestor."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import cv2
import numpy as np

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.store.db import (
    get_db_connection,
    upsert_micro_organ_images,
    upsert_tabular_organ_measurements,
)
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows

_ID_COLS_LOWER = frozenset({
    "catalognumber",
    "plant_individual_id",
    "species_standardized",
    "scientificname",
    "institutioncode",
    "organ_class",
    "trait_unit",
    "measurement_method",
    "mfa_block_name",
    "curator_orcid",
    "notes",
})


def sanitize_trait_col_name(raw_name: str) -> str:
    """Normalize arbitrary anatomical bench column headers into safe SQLite/R identifiers."""
    clean = re.sub(r"[^A-Za-z0-9]+", "_", str(raw_name or "").strip()).strip("_").lower()
    if not clean:
        return "unnamed_trait"
    if clean[0].isdigit():
        clean = f"t_{clean}"
    return clean


def calibrate_pixels_per_mm_from_caliper(
    p1_xy: Tuple[float, float],
    p2_xy: Tuple[float, float],
    known_mm: float,
) -> float:
    """Compute exact `pixels_per_mm` from two GUI/caliper endpoints and a known physical span."""
    span_mm = float(known_mm)
    if not math.isfinite(span_mm) or span_mm <= 0.0:
        raise ValueError(f"known_mm must be positive finite, got {known_mm}")
    dist_px = math.hypot(float(p2_xy[0]) - float(p1_xy[0]), float(p2_xy[1]) - float(p1_xy[1]))
    if not math.isfinite(dist_px) or dist_px <= 0.0:
        raise ValueError("Caliper endpoints must be distinct pixels")
    return round(dist_px / span_mm, 6)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _segment_micro_organ_mask(img_bgr: np.ndarray) -> np.ndarray:
    """Segment the primary micro-organ silhouette against either light-field or dark-field stages."""
    gray = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2GRAY)
    h, w = gray.shape[:2]
    border_px = np.concatenate([gray[0, :], gray[-1, :], gray[:, 0], gray[:, -1]])
    border_med = float(np.median(border_px))
    blur = cv2.GaussianBlur(gray, (5, 5), 0)
    if border_med >= 128.0:
        _, mask = cv2.threshold(blur, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    else:
        _, mask = cv2.threshold(blur, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, kernel)
    mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, kernel)

    num_labels, labels, stats, _ = cv2.connectedComponentsWithStats(mask, connectivity=8)
    if num_labels <= 1:
        return np.zeros_like(mask)
    best_lbl = 1 + int(np.argmax(stats[1:, cv2.CC_STAT_AREA]))
    if int(stats[best_lbl, cv2.CC_STAT_AREA]) < max(16, int(0.002 * h * w)):
        return np.zeros_like(mask)
    out = np.zeros_like(mask)
    out[labels == best_lbl] = 255
    return out


def _resample_contour_120(contour: np.ndarray) -> List[List[float]]:
    pts = contour.reshape(-1, 2).astype(np.float64)
    if len(pts) < 4:
        return []
    closed = np.vstack([pts, pts[0:1]])
    seg = np.hypot(np.diff(closed[:, 0]), np.diff(closed[:, 1]))
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    tot = float(cum[-1])
    if tot <= 1e-6:
        return []
    grid = np.linspace(0.0, tot, 120, endpoint=False)
    xs = np.interp(grid, cum, closed[:, 0])
    ys = np.interp(grid, cum, closed[:, 1])
    cx, cy = float(np.mean(xs)), float(np.mean(ys))
    xs -= cx
    ys -= cy
    span = max(float(np.ptp(xs)), float(np.ptp(ys)), 1e-6)
    return [[round(float(x / span), 5), round(float(y / span), 5)] for x, y in zip(xs, ys)]


def extract_micro_organ_morphology(
    image_path: Union[str, Path],
    *,
    catalog_number: str,
    micro_image_id: str,
    organ_class: str,
    plant_individual_id: int = 0,
    bauplan_id: Optional[str] = None,
    pixels_per_mm: Optional[float] = None,
    magnification_x: Optional[float] = None,
    caliper_points: Optional[Tuple[Tuple[float, float], Tuple[float, float], float]] = None,
    scale_source: Optional[str] = None,
    sidecar_model_id: str = "classical_micro_contour_v2",
    notes: Optional[str] = None,
) -> Dict[str, Any]:
    """Extract calibrated dissecting-scope or macro-lens micro-organ descriptors for one image."""
    ipath = Path(image_path)
    if caliper_points is not None:
        pixels_per_mm = calibrate_pixels_per_mm_from_caliper(
            caliper_points[0], caliper_points[1], caliper_points[2]
        )
        scale_source = scale_source or "digital_caliper_2pt"
    ppm = float(pixels_per_mm) if (pixels_per_mm is not None and float(pixels_per_mm) > 0.0) else None
    is_cal = bool(ppm is not None and ppm > 0.0)

    img_bgr = cv2.imread(str(ipath), cv2.IMREAD_COLOR) if ipath.is_file() else None
    sha = _sha256_file(ipath) if ipath.is_file() else None
    if img_bgr is None or img_bgr.size == 0:
        return {
            "catalogNumber": str(catalog_number).strip(),
            "plant_individual_id": int(plant_individual_id),
            "micro_image_id": str(micro_image_id).strip(),
            "organ_class": str(organ_class).strip().lower(),
            "bauplan_id": bauplan_id,
            "image_path": str(ipath),
            "image_sha256": sha,
            "magnification_x": magnification_x,
            "pixels_per_mm": ppm,
            "is_calibrated_mm": int(is_cal),
            "scale_source": scale_source or ("calibrated" if is_cal else "uncalibrated"),
            "sidecar_model_id": sidecar_model_id,
            "qc_status": "FAILED_QC",
            "extracted_traits_json": {"failure_reason": "UNREADABLE_IMAGE"},
            "notes": notes,
        }

    mask = _segment_micro_organ_mask(img_bgr)
    cnts, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return {
            "catalogNumber": str(catalog_number).strip(),
            "plant_individual_id": int(plant_individual_id),
            "micro_image_id": str(micro_image_id).strip(),
            "organ_class": str(organ_class).strip().lower(),
            "bauplan_id": bauplan_id,
            "image_path": str(ipath),
            "image_sha256": sha,
            "magnification_x": magnification_x,
            "pixels_per_mm": ppm,
            "is_calibrated_mm": int(is_cal),
            "scale_source": scale_source or ("calibrated" if is_cal else "uncalibrated"),
            "sidecar_model_id": sidecar_model_id,
            "qc_status": "FAILED_QC",
            "extracted_traits_json": {"failure_reason": "NO_ORGAN_MASK"},
            "notes": notes,
        }

    cnt = max(cnts, key=cv2.contourArea)
    area_px = float(cv2.contourArea(cnt))
    perim_px = float(cv2.arcLength(cnt, True))
    hull = cv2.convexHull(cnt)
    hull_area = max(float(cv2.contourArea(hull)), 1e-6)
    solidity = min(1.0, max(0.0, area_px / hull_area))
    circularity = min(1.0, max(0.0, (4.0 * math.pi * area_px) / max(perim_px * perim_px, 1e-6)))
    rect = cv2.minAreaRect(cnt)
    rw, rh = float(rect[1][0]), float(rect[1][1])
    maj_px, min_px = max(rw, rh, 1.0), max(min(rw, rh), 1e-3)
    aspect_ratio = maj_px / min_px

    # Compute distal taper / beak projection ratio along major axis (key for Carex perigynia / mericarps)
    pts = cnt.reshape(-1, 2).astype(np.float64)
    centered = pts - pts.mean(axis=0, keepdims=True)
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    proj = centered @ vt[0]
    p_lo, p_hi = float(np.min(proj)), float(np.max(proj))
    span_maj = max(p_hi - p_lo, 1e-6)
    ortho = np.abs(centered @ vt[1])
    mid_w = float(np.percentile(ortho[np.abs(proj) <= 0.25 * span_maj], 90)) if np.any(np.abs(proj) <= 0.25 * span_maj) else 1.0
    tip_hi_w = float(np.percentile(ortho[proj >= p_hi - 0.15 * span_maj], 90)) if np.any(proj >= p_hi - 0.15 * span_maj) else mid_w
    tip_lo_w = float(np.percentile(ortho[proj <= p_lo + 0.15 * span_maj], 90)) if np.any(proj <= p_lo + 0.15 * span_maj) else mid_w
    beak_taper_ratio = round(min(tip_hi_w, tip_lo_w) / max(mid_w, 1e-4), 4)

    lab = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2LAB)
    fg = mask > 0
    mean_l = float(np.mean(lab[:, :, 0][fg])) * (100.0 / 255.0)
    gray = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2GRAY)
    lap_var = float(np.var(cv2.Laplacian(gray, cv2.CV_64F)[fg]))

    traits: Dict[str, Any] = {
        "area_px": round(area_px, 2),
        "length_px": round(maj_px, 3),
        "width_px": round(min_px, 3),
        "aspect_ratio": round(aspect_ratio, 4),
        "solidity": round(solidity, 4),
        "circularity": round(circularity, 4),
        "beak_taper_ratio": beak_taper_ratio,
        "surface_lap_var": round(lap_var, 3),
        "mean_cie_l": round(mean_l, 3),
        "contour_120_xy": _resample_contour_120(cnt),
    }
    if is_cal and ppm is not None:
        traits["length_mm"] = round(maj_px / ppm, 4)
        traits["width_mm"] = round(min_px / ppm, 4)
        traits["area_mm2"] = round(area_px / (ppm * ppm), 5)
        traits["perimeter_mm"] = round(perim_px / ppm, 4)

    return {
        "catalogNumber": str(catalog_number).strip(),
        "plant_individual_id": int(plant_individual_id),
        "micro_image_id": str(micro_image_id).strip(),
        "organ_class": str(organ_class).strip().lower(),
        "bauplan_id": bauplan_id,
        "image_path": str(ipath),
        "image_sha256": sha,
        "magnification_x": magnification_x,
        "pixels_per_mm": ppm,
        "is_calibrated_mm": int(is_cal),
        "scale_source": scale_source or ("calibrated" if is_cal else "uncalibrated"),
        "sidecar_model_id": sidecar_model_id,
        "qc_status": "PASS",
        "extracted_traits_json": traits,
        "notes": notes,
    }


def _micro_record_to_tabular_rows(rec: Mapping[str, Any]) -> List[Dict[str, Any]]:
    if str(rec.get("qc_status") or "").upper() != "PASS":
        return []
    raw_t = rec.get("extracted_traits_json")
    tdict = json.loads(raw_t) if isinstance(raw_t, str) else (raw_t if isinstance(raw_t, Mapping) else {})
    org = sanitize_trait_col_name(str(rec.get("organ_class") or "micro"))
    out: List[Dict[str, Any]] = []
    for k, v in sorted(tdict.items()):
        if isinstance(v, (list, dict, bool)) or v is None:
            continue
        try:
            fv = float(v)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(fv) or k.endswith("_px"):
            continue
        out.append({
            "catalogNumber": rec["catalogNumber"],
            "plant_individual_id": int(rec.get("plant_individual_id") or 0),
            "trait_name": f"micro_{org}_{sanitize_trait_col_name(k)}",
            "trait_value": fv,
            "trait_unit": "mm" if k.endswith("_mm") else ("mm2" if k.endswith("_mm2") else "ratio"),
            "organ_class": org,
            "measurement_method": str(rec.get("sidecar_model_id") or "micro_vision"),
            "mfa_block_name": "Micro_Organ",
            "source_file": str(rec.get("image_path") or ""),
            "qc_status": "PASS",
        })
    return out


def process_micro_organ_batch(
    items: Sequence[Mapping[str, Any]],
    *,
    db_path: Optional[Union[str, Path]] = None,
    max_workers: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """Run parallel bit-exact micro-organ extraction and persist results in one SQLite write."""
    if not items:
        return []
    eff_cap = min(16, len(items), int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else min(16, len(items))
    n_w = resolve_max_workers(cap=max(1, eff_cap))

    def _run_item(it: Mapping[str, Any]) -> Dict[str, Any]:
        return extract_micro_organ_morphology(
            it["image_path"],
            catalog_number=str(it["catalogNumber"]),
            micro_image_id=str(it["micro_image_id"]),
            organ_class=str(it["organ_class"]),
            plant_individual_id=int(it.get("plant_individual_id") or 0),
            bauplan_id=it.get("bauplan_id"),
            pixels_per_mm=it.get("pixels_per_mm"),
            magnification_x=it.get("magnification_x"),
            caliper_points=it.get("caliper_points"),
            scale_source=it.get("scale_source"),
            sidecar_model_id=str(it.get("sidecar_model_id") or "classical_micro_contour_v2"),
            notes=it.get("notes"),
        )

    if n_w <= 1 or len(items) < 2:
        results = [_run_item(it) for it in items]
    else:
        old_t = cv2.getNumThreads()
        cv2.setNumThreads(1)
        try:
            with ThreadPoolExecutor(max_workers=n_w) as pool:
                results = list(pool.map(_run_item, items))
        finally:
            cv2.setNumThreads(old_t)

    if db_path is not None:
        conn: sqlite3.Connection = get_db_connection(db_path)
        try:
            upsert_micro_organ_images(conn, results)
            tab_rows = [row for r in results for row in _micro_record_to_tabular_rows(r)]
            if tab_rows:
                upsert_tabular_organ_measurements(conn, tab_rows)
        finally:
            conn.close()
    return results


def ingest_tabular_bench_measurements_csv(
    csv_path: Union[str, Path],
    *,
    db_path: Optional[Union[str, Path]] = None,
    mfa_block_name: str = "Bench_Anatomy",
    curator_orcid: Optional[str] = None,
    output_wide_csv: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Ingest wide or long anatomical bench CSV measurements into SQLite and optional wide matrix."""
    src = Path(csv_path)
    if not src.is_file():
        raise FileNotFoundError(f"Bench measurement CSV not found: {src}")
    with src.open("r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return {"n_records": 0, "n_specimens": 0, "trait_names": []}

    cols_low = {c.lower(): c for c in rows[0].keys() if c}
    cat_col = cols_low.get("catalognumber")
    if not cat_col:
        raise ValueError(f"Bench CSV '{src}' requires a 'catalogNumber' column")
    pid_col = cols_low.get("plant_individual_id")
    is_long = "trait_name" in cols_low and "trait_value" in cols_low

    long_records: List[Dict[str, Any]] = []
    wide_map: Dict[Tuple[str, int], Dict[str, Any]] = {}
    trait_set: set[str] = set()

    for r in rows:
        cat = str(r.get(cat_col) or "").strip()
        if not cat:
            continue
        pid_raw = r.get(pid_col) if pid_col else 0
        try:
            pid = int(float(pid_raw)) if pid_raw not in (None, "") else 0
        except (TypeError, ValueError):
            pid = 0
        key = (cat, pid)
        wide_map.setdefault(key, {"catalogNumber": cat, "plant_individual_id": pid})

        if is_long:
            tn = sanitize_trait_col_name(str(r.get(cols_low["trait_name"]) or ""))
            raw_v = r.get(cols_low["trait_value"])
            try:
                fv = float(raw_v) if raw_v not in (None, "", "NA", "NaN") else float("nan")
            except (TypeError, ValueError):
                fv = float("nan")
            if math.isfinite(fv):
                trait_set.add(tn)
                wide_map[key][f"bench_{tn}"] = fv
                long_records.append({
                    "catalogNumber": cat,
                    "plant_individual_id": pid,
                    "trait_name": f"bench_{tn}",
                    "trait_value": fv,
                    "trait_unit": str(r.get(cols_low.get("trait_unit", "")) or "").strip() or None,
                    "organ_class": str(r.get(cols_low.get("organ_class", "")) or "bench_organ").strip(),
                    "measurement_method": str(r.get(cols_low.get("measurement_method", "")) or "bench_csv").strip(),
                    "mfa_block_name": str(r.get(cols_low.get("mfa_block_name", "")) or mfa_block_name).strip(),
                    "source_file": src.name,
                    "curator_orcid": curator_orcid,
                    "qc_status": "PASS",
                })
        else:
            for col_nm, raw_v in r.items():
                if not col_nm or col_nm.lower() in _ID_COLS_LOWER:
                    continue
                if raw_v in (None, "", "NA", "NaN", "null"):
                    continue
                try:
                    fv = float(raw_v)
                except (TypeError, ValueError):
                    continue
                if not math.isfinite(fv):
                    continue
                tn = sanitize_trait_col_name(col_nm)
                b_col = tn if tn.startswith("bench_") else f"bench_{tn}"
                trait_set.add(b_col)
                wide_map[key][b_col] = fv
                long_records.append({
                    "catalogNumber": cat,
                    "plant_individual_id": pid,
                    "trait_name": b_col,
                    "trait_value": fv,
                    "organ_class": "bench_organ",
                    "measurement_method": "bench_csv",
                    "mfa_block_name": mfa_block_name,
                    "source_file": src.name,
                    "curator_orcid": curator_orcid,
                    "qc_status": "PASS",
                })

    if db_path is not None and long_records:
        conn = get_db_connection(db_path)
        try:
            upsert_tabular_organ_measurements(conn, long_records)
        finally:
            conn.close()

    sorted_traits = sorted(trait_set)
    if output_wide_csv is not None and wide_map:
        out_cols = ["catalogNumber", "plant_individual_id"] + sorted_traits
        out_rows = [wide_map[k] for k in sorted(wide_map)]
        atomic_write_csv_rows(Path(output_wide_csv), out_cols, out_rows)

    return {
        "n_records": len(long_records),
        "n_specimens": len(wide_map),
        "trait_names": sorted_traits,
    }
