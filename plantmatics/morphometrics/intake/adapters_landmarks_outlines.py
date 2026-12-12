"""Parsers for 2D/3D geometric landmarks (.tps, .nts, CSV) and organ outlines / binary masks."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
import pandas as pd

_LM_WIDE_PAT = re.compile(r"^(?:(?:lm|land|pt|p)_?(\d+)_?([xyz])|([xyz])_?(\d+))$", re.I)


@dataclass
class LandmarkSpecimen:
    """Canonical 2D or 3D geometric morphometric landmark configuration for one specimen."""

    specimen_id: str
    catalogNumber: str
    species_standardized: str
    coords: List[List[float]]          # shape: (p_landmarks, 2 or 3)
    dim: int = 2
    scale_units_per_px: Optional[float] = None
    is_calibrated_mm: bool = False
    organ_zone: str = ""
    type_status: str = ""
    institutionCode: str = ""
    source_file: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class OutlineSpecimen:
    """Canonical 2D closed outline coordinates and summary geometry for one organ."""

    specimen_id: str
    catalogNumber: str
    species_standardized: str
    coords_xy: List[List[float]]       # resampled 120-vertex closed outline
    area_px: float = 0.0
    solidity: float = 1.0
    aspect_ratio: float = 1.0
    pixels_per_mm: Optional[float] = None
    is_calibrated_mm: bool = False
    organ_zone: str = ""
    source_file: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _infer_taxon_from_id(raw_id: str) -> str:
    clean = Path(raw_id).stem
    parts = [p for p in re.split(r"[\s_\-]+", clean) if p]
    if len(parts) >= 2 and parts[0].isalpha() and parts[1].isalpha():
        return f"{parts[0].capitalize()} {parts[1].lower()}"
    return ""


def parse_tps_landmarks(path: Path) -> List[LandmarkSpecimen]:
    """Parse tpsDig2 `.tps` files (2D `LM=` or 3D `LM3=`, `SCALE=`, `ID=`, `IMAGE=`)."""
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    specimens: List[LandmarkSpecimen] = []
    i = 0
    idx_counter = 0

    while i < len(lines):
        m = re.match(r"^LM(3?)\s*=\s*(\d+)", lines[i], re.I)
        if not m:
            i += 1
            continue
        is_3d = bool(m.group(1))
        dim = 3 if is_3d else 2
        n_lm = int(m.group(2))
        i += 1
        coords: List[List[float]] = []
        while i < len(lines) and len(coords) < n_lm:
            toks = lines[i].split()
            if len(toks) >= dim:
                try:
                    coords.append([float(toks[k]) for k in range(dim)])
                    i += 1
                    continue
                except ValueError:
                    break
            break

        sp_id = ""
        img_name = ""
        scale_val: Optional[float] = None
        species = ""
        while i < len(lines) and not re.match(r"^LM3?\s*=", lines[i], re.I):
            ln = lines[i]
            up = ln.upper()
            if up.startswith("ID="):
                sp_id = ln.split("=", 1)[1].strip()
            elif up.startswith("IMAGE="):
                img_name = ln.split("=", 1)[1].strip()
            elif up.startswith("SCALE="):
                try:
                    sv = float(ln.split("=", 1)[1].strip())
                    if math.isfinite(sv) and sv > 0.0:
                        scale_val = sv
                except ValueError:
                    pass
            elif up.startswith("COMMENT=") and "species:" in ln.lower():
                species = ln.lower().split("species:", 1)[1].strip().capitalize()
            i += 1

        if len(coords) >= 3:
            idx_counter += 1
            rec_id = sp_id or Path(img_name).stem or f"{path.stem}_{idx_counter:03d}"
            # Apply SCALE factor directly to physical units if present
            eff_coords = [[round(v * scale_val, 5) for v in pt] for pt in coords] if scale_val else coords
            specimens.append(LandmarkSpecimen(
                specimen_id=rec_id,
                catalogNumber=rec_id,
                species_standardized=species or _infer_taxon_from_id(rec_id),
                coords=eff_coords,
                dim=dim,
                scale_units_per_px=scale_val,
                is_calibrated_mm=bool(scale_val is not None),
                source_file=path.name,
            ))
    return specimens


def parse_nts_landmarks(path: Path) -> List[LandmarkSpecimen]:
    """Parse NTSYS `.nts` landmark matrix (`1 n_spec p_coords 0 dim=2`)."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if ln.strip() and not ln.strip().startswith('"')]
    if len(lines) < 2:
        return []
    hdr = lines[0]
    m_dim = re.search(r"DIM\s*=\s*(\d+)", hdr, re.I)
    dim = int(m_dim.group(1)) if m_dim else 2
    hdr_nums = re.findall(r"\d+", re.sub(r"DIM\s*=\s*\d+", "", hdr, flags=re.I))
    if len(hdr_nums) < 3:
        return []
    n_spec = int(hdr_nums[1])
    n_cols = int(hdr_nums[2])
    n_lm = n_cols // max(2, dim)
    if n_lm < 3:
        return []

    tokens: List[str] = []
    for ln in lines[1:]:
        tokens.extend(ln.split())
    # Skip optional leading specimen label row if non-numeric
    labels: List[str] = []
    if len(tokens) >= n_spec * (n_cols + 1):
        try:
            float(tokens[0])
        except ValueError:
            labels = tokens[:n_spec]
            tokens = tokens[n_spec:]

    nums: List[float] = []
    for tk in tokens:
        try:
            nums.append(float(tk))
        except ValueError:
            continue
    out: List[LandmarkSpecimen] = []
    for s_idx in range(n_spec):
        start = s_idx * n_cols
        chunk = nums[start : start + n_cols]
        if len(chunk) < n_cols:
            break
        pts = [chunk[k * dim : (k + 1) * dim] for k in range(n_lm)]
        sid = labels[s_idx] if s_idx < len(labels) else f"{path.stem}_{s_idx + 1:03d}"
        out.append(LandmarkSpecimen(
            specimen_id=sid, catalogNumber=sid, species_standardized=_infer_taxon_from_id(sid),
            coords=pts, dim=dim, is_calibrated_mm=False, source_file=path.name,
        ))
    return out


def parse_landmark_csv(path: Path) -> List[LandmarkSpecimen]:
    """Parse wide (`lm1_x, lm1_y, ...`) or long (`catalogNumber, landmark_id, x, y`) landmark CSVs."""
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    if df.empty:
        return []
    cols_low = {c.lower().strip(): c for c in df.columns}
    cat_c = next((cols_low[k] for k in ("catalognumber", "specimen_id", "id", "voucher_id") if k in cols_low), None)
    sp_c = next((cols_low[k] for k in ("species_standardized", "scientificname", "taxon", "species") if k in cols_low), None)
    sc_c = next((cols_low[k] for k in ("scale", "pixels_per_mm", "scale_mm") if k in cols_low), None)
    inst_c = next((cols_low[k] for k in ("institutioncode", "herbarium") if k in cols_low), None)
    tp_c = next((cols_low[k] for k in ("type_status", "typestatus") if k in cols_low), None)
    zn_c = next((cols_low[k] for k in ("organ_zone", "leaf_zone") if k in cols_low), None)

    # Long format
    if ("landmark_id" in cols_low or "landmark" in cols_low) and "x" in cols_low and "y" in cols_low:
        lm_c = cols_low.get("landmark_id") or cols_low["landmark"]
        z_c = cols_low.get("z")
        dim = 3 if z_c else 2
        grouped: Dict[str, List[Tuple[str, List[float]]]] = {}
        meta_by_id: Dict[str, Dict[str, str]] = {}
        for rec in df.to_dict("records"):
            sid = str(rec.get(cat_c) or "").strip() if cat_c else path.stem
            if not sid:
                continue
            try:
                pt = [float(rec[cols_low["x"]]), float(rec[cols_low["y"]])]
                if z_c:
                    pt.append(float(rec[z_c]))
            except ValueError:
                continue
            grouped.setdefault(sid, []).append((str(rec.get(lm_c) or ""), pt))
            meta_by_id.setdefault(sid, {
                "sp": str(rec.get(sp_c) or "").strip() if sp_c else "",
                "sc": str(rec.get(sc_c) or "").strip() if sc_c else "",
                "inst": str(rec.get(inst_c) or "").strip() if inst_c else "",
                "tp": str(rec.get(tp_c) or "").strip() if tp_c else "",
                "zn": str(rec.get(zn_c) or "").strip() if zn_c else "",
            })
        out_l: List[LandmarkSpecimen] = []
        for sid, pairs in grouped.items():
            if len(pairs) < 3:
                continue
            m = meta_by_id[sid]
            sc_v = float(m["sc"]) if m["sc"] and m["sc"].replace(".", "", 1).isdigit() else None
            out_l.append(LandmarkSpecimen(
                specimen_id=sid, catalogNumber=sid,
                species_standardized=m["sp"] or _infer_taxon_from_id(sid),
                coords=[pt for _, pt in pairs], dim=dim,
                scale_units_per_px=sc_v, is_calibrated_mm=bool(sc_v and sc_v > 0),
                organ_zone=m["zn"], type_status=m["tp"], institutionCode=m["inst"], source_file=path.name,
            ))
        return out_l

    # Wide format: group by landmark index
    lm_map: Dict[int, Dict[str, str]] = {}
    for raw_c in df.columns:
        m = _LM_WIDE_PAT.match(raw_c.strip())
        if not m:
            continue
        idx = int(m.group(1) or m.group(4))
        axis = (m.group(2) or m.group(3)).lower()
        lm_map.setdefault(idx, {})[axis] = raw_c
    lm_indices = sorted(k for k, v in lm_map.items() if "x" in v and "y" in v)
    if len(lm_indices) < 3:
        return []
    has_z = all("z" in lm_map[k] for k in lm_indices)
    dim = 3 if has_z else 2

    out_w: List[LandmarkSpecimen] = []
    for row_i, rec in enumerate(df.to_dict("records"), start=1):
        sid = str(rec.get(cat_c) or f"{path.stem}_{row_i:03d}").strip() if cat_c else f"{path.stem}_{row_i:03d}"
        pts: List[List[float]] = []
        ok = True
        for li in lm_indices:
            try:
                pt = [float(rec[lm_map[li]["x"]]), float(rec[lm_map[li]["y"]])]
                if has_z:
                    pt.append(float(rec[lm_map[li]["z"]]))
                pts.append(pt)
            except ValueError:
                ok = False
                break
        if not ok or len(pts) < 3:
            continue
        sc_raw = str(rec.get(sc_c) or "").strip() if sc_c else ""
        try:
            sc_v = float(sc_raw) if sc_raw else None
        except ValueError:
            sc_v = None
        out_w.append(LandmarkSpecimen(
            specimen_id=sid, catalogNumber=sid,
            species_standardized=(str(rec.get(sp_c) or "").strip() if sp_c else "") or _infer_taxon_from_id(sid),
            coords=pts, dim=dim, scale_units_per_px=sc_v, is_calibrated_mm=bool(sc_v and sc_v > 0),
            organ_zone=str(rec.get(zn_c) or "").strip() if zn_c else "",
            type_status=str(rec.get(tp_c) or "").strip() if tp_c else "",
            institutionCode=str(rec.get(inst_c) or "").strip() if inst_c else "",
            source_file=path.name,
        ))
    return out_w


def _resample_2d_outline(pts: np.ndarray, n_pts: int = 120) -> Tuple[List[List[float]], float, float, float]:
    if pts.shape[0] < 6:
        return [], 0.0, 1.0, 1.0
    cnt = pts.reshape(-1, 1, 2).astype(np.float32)
    area = abs(float(cv2.contourArea(cnt)))
    hull = cv2.convexHull(cnt)
    hull_a = max(1e-6, abs(float(cv2.contourArea(hull))))
    solidity = min(1.0, max(0.0, area / hull_a))
    rect = cv2.minAreaRect(cnt)
    rw, rh = float(rect[1][0]), float(rect[1][1])
    ar = max(rw, rh, 1.0) / max(min(rw, rh), 1e-3)

    closed = np.vstack([pts, pts[0:1]])
    seg = np.hypot(np.diff(closed[:, 0]), np.diff(closed[:, 1]))
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    tot = float(cum[-1])
    if tot <= 1e-6:
        return [], area, solidity, ar
    grid = np.linspace(0.0, tot, n_pts, endpoint=False)
    xs = np.interp(grid, cum, closed[:, 0])
    ys = np.interp(grid, cum, closed[:, 1])
    return [[round(float(x), 4), round(float(y), 4)] for x, y in zip(xs, ys)], round(area, 2), round(solidity, 4), round(ar, 4)


def parse_outline_contour_csv(path: Path) -> Optional[OutlineSpecimen]:
    """Parse a 2D organ outline coordinate CSV (`x, y`) into a canonical `OutlineSpecimen`."""
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    df = pd.read_csv(path, sep=sep)
    cols_low = {c.lower().strip(): c for c in df.columns}
    xc = cols_low.get("x") or cols_low.get("x_px")
    yc = cols_low.get("y") or cols_low.get("y_px")
    if not xc or not yc:
        return None
    xs = pd.to_numeric(df[xc], errors="coerce").to_numpy(dtype=np.float64)
    ys = pd.to_numeric(df[yc], errors="coerce").to_numpy(dtype=np.float64)
    ok = np.isfinite(xs) & np.isfinite(ys)
    if int(np.count_nonzero(ok)) < 6:
        return None
    pts = np.column_stack([xs[ok], ys[ok]])
    coords, area, sol, ar = _resample_2d_outline(pts)
    sid = re.sub(r"(_leaf\d+|_contour|_outline)$", "", path.stem, flags=re.I)
    return OutlineSpecimen(
        specimen_id=path.stem, catalogNumber=sid, species_standardized=_infer_taxon_from_id(sid),
        coords_xy=coords, area_px=area, solidity=sol, aspect_ratio=ar, source_file=path.name,
    )


def extract_contour_from_binary_mask(path: Path) -> Optional[OutlineSpecimen]:
    """Extract the largest external contour from a pre-segmented binary mask image."""
    gray = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    if gray is None or gray.size == 0:
        return None
    _, bw = cv2.threshold(gray, 127, 255, cv2.THRESH_BINARY)
    if int(np.count_nonzero(bw)) > int(0.85 * bw.size):
        bw = 255 - bw
    cnts, _ = cv2.findContours(bw, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return None
    best = max(cnts, key=cv2.contourArea)
    pts = best.reshape(-1, 2).astype(np.float64)
    coords, area, sol, ar = _resample_2d_outline(pts)
    if not coords:
        return None
    sid = re.sub(r"(_mask|_silhouette|_leaf\d+)$", "", path.stem, flags=re.I)
    return OutlineSpecimen(
        specimen_id=path.stem, catalogNumber=sid, species_standardized=_infer_taxon_from_id(sid),
        coords_xy=coords, area_px=area, solidity=sol, aspect_ratio=ar, source_file=path.name,
    )
