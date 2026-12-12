"""Content-based morphometric and visual file format sniffer across all vascular-plant workflows."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path
import re
from typing import Any, Dict, List, Sequence, Tuple, Union

import cv2
import numpy as np

from plantmatics.core.config.config import resolve_max_workers

_IMG_EXTS = {".jpg", ".jpeg", ".png", ".tif", ".tiff", ".webp", ".bmp"}
_MICRO_HINTS = (
    "micro", "scope", "perigyn", "sorus", "sori", "spore", "pollen", "achene",
    "seed", "stigma", "anther", "areole", "spine", "cone_scale", "ligule",
    "trichome", "labellum", "indusium", "mericar", "glume", "lemma",
)
_MASK_HINTS = ("_mask", "silhouette", "binary_mask", "seg_mask")
_SKIP_EXTS = {".json", ".md", ".pdf", ".log", ".sqlite", ".db", ".yaml", ".yml", ".py", ".r", ".sh"}
_LM_WIDE_PAT = re.compile(r"^(?:lm|land|pt|p)?_?(\d+)_?[xyz]$|^[xyz]_?(\d+)$", re.I)


@dataclass(frozen=True)
class DetectedMorphFile:
    """Sniffed metadata for one morphometric or visual input file."""

    path: str
    filename: str
    format_id: str
    family: str       # image | micro_organ | mask | outline | landmarks | traits_continuous | traits_discrete | traits_mixed
    mfa_block: str    # Outline | ECT | Landmarks | Micro_Organ | Bench_Anatomy | Discrete_Traits | Vision_Sheet
    size_bytes: int = 0
    estimated_records: int = 0
    is_calibrated_hint: bool = False
    summary: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _read_head_lines(path: Path, max_lines: int = 40) -> List[str]:
    out: List[str] = []
    try:
        with open(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            for _ in range(max_lines):
                ln = fh.readline()
                if not ln:
                    break
                out.append(ln.rstrip("\r\n"))
    except OSError:
        return []
    return out


def _sniff_image_file(path: Path, size_b: int) -> DetectedMorphFile:
    low = path.name.lower()
    parent_low = path.parent.name.lower()
    img = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    h, w = (int(img.shape[0]), int(img.shape[1])) if img is not None and img.size > 0 else (0, 0)

    # Check if strictly binary silhouette mask (1-channel or identical channels with <= 3 unique values)
    is_binary = False
    if any(t in low or t in parent_low for t in _MASK_HINTS):
        is_binary = True
    elif img is not None and img.size > 0:
        sample = img[:: max(1, h // 64), :: max(1, w // 64)]
        if sample.ndim == 2 and len(np.unique(sample)) <= 3:
            is_binary = True
    if is_binary:
        return DetectedMorphFile(
            str(path), path.name, "binary_silhouette_mask", "mask", "Outline",
            size_bytes=size_b, estimated_records=1,
            summary=f"Pre-segmented binary organ mask ({w}x{h} px)",
        )

    if any(t in low or t in parent_low for t in _MICRO_HINTS) or (0 < max(h, w) <= 1400 and path.suffix.lower() in (".png", ".tif", ".tiff")):
        return DetectedMorphFile(
            str(path), path.name, "micro_organ_image", "micro_organ", "Micro_Organ",
            size_bytes=size_b, estimated_records=1,
            summary=f"Dissecting-scope / macro micro-organ image ({w}x{h} px)",
        )

    return DetectedMorphFile(
        str(path), path.name, "herbarium_sheet_image", "image", "Vision_Sheet",
        size_bytes=size_b, estimated_records=1,
        summary=f"Herbarium voucher / specimen image ({w}x{h} px)",
    )


def _sniff_tabular_morph(path: Path, lines: List[str], size_b: int) -> DetectedMorphFile:
    non_empty = [ln for ln in lines if ln.strip() and not ln.strip().startswith("#")]
    if not non_empty:
        return DetectedMorphFile(str(path), path.name, "unknown_morph_table", "traits_continuous", "Bench_Anatomy", size_bytes=size_b)
    hdr = non_empty[0]
    sep = "\t" if hdr.count("\t") >= hdr.count(",") else ","
    raw_cols = [c.strip().strip('"') for c in hdr.split(sep)]
    cols_low = [c.lower() for c in raw_cols]
    cset = set(cols_low)
    n_rows = max(0, len(non_empty) - 1)

    # 1. Closed 2D outline coordinate CSV (x, y)
    if ({"x", "y"} <= cset and len(cols_low) <= 4) or ({"x_px", "y_px"} <= cset and len(cols_low) <= 5):
        return DetectedMorphFile(
            str(path), path.name, "outline_contour_csv", "outline", "Outline",
            size_bytes=size_b, estimated_records=1,
            summary=f"2D organ outline contour coordinates ({n_rows} vertices)",
        )

    # 2. Geometric landmarks CSV (wide lm1_x, lm1_y... OR long landmark_id, x, y)
    lm_wide = [c for c in cols_low if _LM_WIDE_PAT.match(c)]
    if len(lm_wide) >= 6 or ({"landmark_id", "x", "y"} <= cset) or ({"landmark", "x", "y"} <= cset):
        has_scale = any(k in cset for k in ("scale", "pixels_per_mm", "centroid_size_mm", "scale_mm"))
        return DetectedMorphFile(
            str(path), path.name, "landmarks_csv", "landmarks", "Landmarks",
            size_bytes=size_b, estimated_records=n_rows, is_calibrated_hint=has_scale,
            summary=f"Geometric landmark coordinates CSV ({len(lm_wide) // 2 if lm_wide else 'long'} landmarks)",
        )

    # 3. Inspect sample data rows to partition continuous vs. discrete/categorical columns
    id_skip = {
        "catalognumber", "specimen_id", "id", "voucher_id", "plant_individual_id",
        "species_standardized", "scientificname", "taxon", "species", "institutioncode",
        "herbarium", "organ_zone", "leaf_zone", "type_status", "typestatus",
        "pixels_per_mm", "scale_mm", "is_calibrated_mm", "notes", "mfa_block_name",
    }
    trait_indices = [i for i, c in enumerate(cols_low) if c and c not in id_skip]
    n_cont = 0
    n_disc = 0
    has_metric_unit = any(
        c.endswith(("_mm", "_cm", "_um", "_mm2", "_cm2")) or c in ("pixels_per_mm", "scale_mm", "length_mm", "width_mm")
        for c in cols_low
    )
    sample_rows = [ln.split(sep) for ln in non_empty[1:25]]

    for idx in trait_indices:
        vals = [r[idx].strip().strip('"') for r in sample_rows if idx < len(r) and r[idx].strip().strip('"') not in ("", "NA", "NaN", "null", "?")]
        if not vals:
            continue
        nums: List[float] = []
        non_num = 0
        for v in vals:
            try:
                nums.append(float(v))
            except ValueError:
                non_num += 1
        if non_num > 0:
            n_disc += 1
        else:
            uniq = set(nums)
            all_int = all(float(x).is_integer() for x in nums)
            if uniq <= {0.0, 1.0} or (all_int and len(uniq) <= 5 and ("count" in cols_low[idx] or "n_" in cols_low[idx] or "state" in cols_low[idx] or "score" in cols_low[idx])):
                n_disc += 1
            else:
                n_cont += 1

    if n_cont > 0 and n_disc > 0:
        return DetectedMorphFile(
            str(path), path.name, "mixed_morph_trait_csv", "traits_mixed", "Bench_Anatomy",
            size_bytes=size_b, estimated_records=n_rows, is_calibrated_hint=has_metric_unit,
            summary=f"Mixed botanical matrix ({n_cont} continuous + {n_disc} discrete/meristic traits)",
        )
    if n_disc > 0 and n_cont == 0:
        return DetectedMorphFile(
            str(path), path.name, "discrete_character_csv", "traits_discrete", "Discrete_Traits",
            size_bytes=size_b, estimated_records=n_rows, is_calibrated_hint=False,
            summary=f"Discrete / meristic taxonomic character matrix ({n_disc} characters)",
        )
    return DetectedMorphFile(
        str(path), path.name, "continuous_bench_csv", "traits_continuous", "Bench_Anatomy",
        size_bytes=size_b, estimated_records=n_rows, is_calibrated_hint=has_metric_unit,
        summary=f"Continuous caliper / ImageJ bench measurements ({max(1, n_cont)} traits)",
    )


def sniff_morphometric_file(path: Union[str, Path]) -> DetectedMorphFile:
    """Classify any vascular-plant image, mask, outline, landmark file, or trait table by content."""
    p = Path(path)
    if not p.is_file():
        return DetectedMorphFile(str(p), p.name, "missing", "traits_continuous", "Bench_Anatomy", summary="File not found")
    size_b = p.stat().st_size
    ext = p.suffix.lower()

    if ext in _IMG_EXTS:
        return _sniff_image_file(p, size_b)

    lines = _read_head_lines(p)
    joined = "\n".join(lines)
    upper = joined.upper()

    # 1. tpsDig2 landmark file (.tps)
    if ext == ".tps" or re.search(r"^\s*LM3?\s*=\s*\d+", upper, re.M):
        n_lm = len(re.findall(r"^\s*LM3?\s*=\s*\d+", upper, re.M))
        has_scale = bool(re.search(r"^\s*SCALE\s*=", upper, re.M))
        is_3d = bool(re.search(r"^\s*LM3\s*=", upper, re.M))
        return DetectedMorphFile(
            str(p), p.name, "landmarks_tps", "landmarks", "Landmarks",
            size_bytes=size_b, estimated_records=max(1, n_lm), is_calibrated_hint=has_scale,
            summary=f"{'3D' if is_3d else '2D'} tpsDig landmarks ({max(1, n_lm)}+ specimens{', SCALE calibrated' if has_scale else ''})",
        )

    # 2. NTSYS landmark file (.nts)
    if ext == ".nts" or (lines and re.match(r"^\s*1\s+\d+L?\s+\d+L?\s+", lines[0])):
        return DetectedMorphFile(
            str(p), p.name, "landmarks_nts", "landmarks", "Landmarks",
            size_bytes=size_b, estimated_records=1,
            summary="NTSYS geometric morphometric landmark matrix (.nts)",
        )

    # 3. Morphological NEXUS character matrix (.nex / .nexus)
    if ext in (".nex", ".nexus") or ("#NEXUS" in upper and "BEGIN CHARACTERS" in upper):
        is_cont = "DATATYPE=CONTINUOUS" in upper.replace(" ", "")
        return DetectedMorphFile(
            str(p), p.name, "morph_nexus_matrix",
            "traits_continuous" if is_cont else "traits_discrete",
            "Bench_Anatomy" if is_cont else "Discrete_Traits",
            size_bytes=size_b, estimated_records=1,
            summary=f"Morphological NEXUS matrix ({'continuous' if is_cont else 'discrete standard'})",
        )

    # 4. CSV / TSV / TXT tabular or outline file
    return _sniff_tabular_morph(p, lines, size_b)


def _expand_morph_paths(inputs: Sequence[Union[str, Path]]) -> List[Path]:
    found: List[Path] = []
    seen: set[str] = set()
    for raw in inputs:
        p = Path(raw)
        if p.is_dir():
            for child in sorted(p.rglob("*")):
                if child.is_file() and child.suffix.lower() not in _SKIP_EXTS and not child.name.startswith("."):
                    sp = str(child.resolve())
                    if sp not in seen:
                        seen.add(sp)
                        found.append(child)
        elif p.is_file():
            sp = str(p.resolve())
            if sp not in seen:
                seen.add(sp)
                found.append(p)
    return found


def scan_morphometric_inputs(
    inputs: Sequence[Union[str, Path]],
    *,
    max_workers: int | None = None,
) -> List[DetectedMorphFile]:
    """Scan mixed morphometric files and folders in parallel with bit-exact canonical order."""
    paths = _expand_morph_paths(inputs)
    if not paths:
        return []
    n_w = resolve_max_workers(cap=min(16, len(paths), int(max_workers) if max_workers else 16))
    if n_w <= 1 or len(paths) < 3:
        return [sniff_morphometric_file(p) for p in paths]
    old_cv = cv2.getNumThreads()
    cv2.setNumThreads(1)
    try:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            return list(pool.map(sniff_morphometric_file, paths))
    finally:
        cv2.setNumThreads(old_cv)
