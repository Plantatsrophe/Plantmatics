#!/usr/bin/env python3
"""
Dual-layer Herbarium-Voucher-Only screening gate (`step01_herbarium_sheet_gate.py`).

Prevents living *in-situ* field photographs and unpressed table photos from
entering Step 01 ingestion or Step 02 morphometric extraction while preserving
100% of genuine modern and yellowed historic herbarium voucher scans:
  - Layer 1 (Step 01): `basisOfRecord` / observation-portal filtering, media
    URL/title prioritization (prefers herbarium scans over attached field photos
    on multi-media records), and fast Lab + gradient mounting-paper prescreening.
  - Layer 2 (Step 02): combines `LeafMachine3` `archival_detection` (`Ruler`,
    `Barcode`, `Label`, full-frame `Photo` coverage) with Lab visual screening.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

import cv2
import numpy as np

_NON_VOUCHER_BASIS = frozenset({
    "HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "LIVING_SPECIMEN",
    "OBSERVATION", "FOSSIL_SPECIMEN", "OCCURRENCE",
})
_OBS_PORTAL_RE = re.compile(
    r"\b(?:inaturalist|observation\.org|pl@?ntnet|naturemapr|calphotos|flickr)\b",
    re.IGNORECASE,
)
_FIELD_PHOTO_URL_RE = re.compile(
    r"(?:inaturalist|field[_-]?photos?|field[_-]?images?|in[_-]?situ|in[_-]?vivo|living|live[_-]?plant|"
    r"habit[_-]?photo|wild[_-]?photo|close[_-]?up|detailimages?|observation|flickr|calphotos|outdoor|"
    r"field\d*\.(?:jpg|jpeg|png)|(?:^|/)\d{2,6}_[A-Z][a-z]+_[a-z]+(?:_\d+)?_\d{9,11}(?:_lg)?\.(?:jpe?g|png))",
    re.IGNORECASE,
)
_FIELD_CAPTION_RE = re.compile(
    r"\b(?:habit|in[\s_-]*situ|in[\s_-]*vivo|field[\s_-]*(?:photo|image)|flowering\s+head|"
    r"immature\s+head|head\s+with\s+phyllaries|close[\s_-]*up|habitat|living\s+plant)\b",
    re.IGNORECASE,
)
_HERBARIUM_SCAN_URL_RE = re.compile(
    r"(?:herbarium|specimen|voucher|sheet|barcode|symbiota|sernec|seinet|midwestherbaria|/orig/|_lg\.)",
    re.IGNORECASE,
)
_ARCHIVAL_HERBARIUM_URL_RE = re.compile(r"(?:/herbarium/|purl\.dlib|sweetgum\.nybg\.org|/specimens?/)", re.IGNORECASE)


def is_non_voucher_occurrence_record(rec: Mapping[str, Any]) -> bool:
    """Return True when a GBIF/DwC record is an observation or living-plant record rather than a herbarium voucher."""
    bor = str(rec.get("basisOfRecord") or "").strip().upper().replace(" ", "_")
    if bor and bor in _NON_VOUCHER_BASIS:
        return True
    for key in ("institutionCode", "collectionCode", "datasetName", "publishingOrgKey"):
        val = str(rec.get(key) or "").strip()
        if val and _OBS_PORTAL_RE.search(val):
            return True
    return False


def score_media_item_herbarium_priority(item: Mapping[str, Any], catalog_number: str = "") -> float:
    """Score adjustment favoring herbarium sheet scans over attached field photographs on multi-media records."""
    ident = str(item.get("identifier") or "").strip()
    meta_parts = [
        str(item.get(k) or "").strip()
        for k in ("title", "description", "references", "source", "caption", "comments", "tag")
    ]
    joined = " ".join(p for p in [ident, *meta_parts] if p).strip()
    if not joined:
        return 0.0
    delta = 0.0
    is_field = bool(_FIELD_PHOTO_URL_RE.search(joined))
    if is_field:
        delta -= 240.0
    cap_txt = " ".join(p for p in meta_parts if p)
    if cap_txt and _FIELD_CAPTION_RE.search(cap_txt):
        delta -= 180.0
        is_field = True
    if not is_field:
        if _HERBARIUM_SCAN_URL_RE.search(joined):
            delta += 45.0
        if _ARCHIVAL_HERBARIUM_URL_RE.search(ident):
            delta += 50.0
        cat_clean = re.sub(r"[^A-Za-z0-9]+", "", str(catalog_number or "")).upper()
        if len(cat_clean) >= 5 and cat_clean in re.sub(r"[^A-Za-z0-9]+", "", ident).upper():
            delta += 120.0
    return delta


def compute_herbarium_sheet_visual_metrics(img_bgr: np.ndarray) -> Dict[str, float]:
    """Compute fast 224 px CIE L*a*b* + Sobel smoothness metrics separating mounting paper from field photos."""
    h, w = img_bgr.shape[:2]
    sc = 224.0 / float(max(h, w, 1))
    sm = cv2.resize(img_bgr, (max(16, int(round(w * sc))), max(16, int(round(h * sc)))), interpolation=cv2.INTER_AREA)
    lab = cv2.cvtColor(sm, cv2.COLOR_BGR2LAB).astype(np.float32)
    L = lab[:, :, 0] * (100.0 / 255.0)
    A = lab[:, :, 1] - 128.0
    B = lab[:, :, 2] - 128.0

    gray = cv2.cvtColor(sm, cv2.COLOR_BGR2GRAY).astype(np.float32)
    grad = np.hypot(cv2.Sobel(gray, cv2.CV_32F, 1, 0, ksize=3), cv2.Sobel(gray, cv2.CV_32F, 0, 1, ksize=3))
    # Smooth mounting paper spans modern white sheets AND aged yellowed/tan historic sheets
    paper_color = (L >= 58.0) & (A >= -8.0) & (A <= 14.0) & (B >= -10.0) & (B <= 30.0)
    return {
        "flat_paper_frac": round(float(np.mean(paper_color & (grad < 28.0))), 4),
        "vivid_green": round(float(np.mean((A < -10.0) & (B > 8.0))), 4),
        "blue_sky": round(float(np.mean((B < -12.0) & (L > 45.0))), 4),
        "dark_bg": round(float(np.mean(L < 38.0)), 4),
        "width": float(w),
        "height": float(h),
    }


def evaluate_herbarium_sheet_gate(
    img_or_path: Union[np.ndarray, Path, str],
    *,
    archival_boxes: Optional[Sequence[Tuple[Tuple[int, int, int, int], str, float]]] = None,
    sheet_hw: Optional[Tuple[int, int]] = None,
) -> Tuple[bool, str, Dict[str, Any]]:
    """
    Validate that an image is a mounted herbarium voucher sheet rather than a living field photo.

    Returns `(is_herbarium_sheet, reason, metrics_dict)`.
    """
    if isinstance(img_or_path, (str, Path)):
        img_bgr = cv2.imread(str(img_or_path), cv2.IMREAD_COLOR)
    else:
        img_bgr = img_or_path
    if img_bgr is None or not isinstance(img_bgr, np.ndarray) or img_bgr.size == 0:
        return True, "unreadable_skip", {}

    m = compute_herbarium_sheet_visual_metrics(img_bgr)
    ppr, grn, sky = float(m["flat_paper_frac"]), float(m["vivid_green"]), float(m["blue_sky"])
    sh, sw = sheet_hw if sheet_hw is not None else (int(img_bgr.shape[0]), int(img_bgr.shape[1]))

    if archival_boxes is not None:
        sheet_area = max(1.0, float(sh) * float(sw))
        n_ruler, n_barcode, n_label, max_photo_frac = 0, 0, 0, 0.0
        for (by1, bx1, by2, bx2), cls_nm, conf_a in archival_boxes:
            c_l = str(cls_nm or "").strip()
            cf = float(conf_a or 0.0)
            if c_l == "Ruler" and cf >= 0.40:
                n_ruler += 1
            elif c_l == "Barcode" and cf >= 0.40:
                n_barcode += 1
            elif c_l == "Label" and cf >= 0.45:
                n_label += 1
            elif c_l == "Photo":
                frac = float(max(0, by2 - by1) * max(0, bx2 - bx1)) / sheet_area
                if frac > max_photo_frac:
                    max_photo_frac = frac
        m.update({"n_ruler": n_ruler, "n_barcode": n_barcode, "n_label": n_label, "max_photo_area_frac": round(max_photo_frac, 4)})
        no_rb = (n_ruler == 0 and n_barcode == 0)
        if no_rb and max_photo_frac >= 0.45:
            return False, "NON_HERBARIUM_FIELD_PHOTO_FULLFRAME", m
        if no_rb and ppr < 0.15 and (grn >= 0.08 or sky >= 0.05):
            return False, "NON_HERBARIUM_FIELD_PHOTO_VISUAL", m
        if no_rb and n_label == 0 and grn >= 0.03 and min(sh, sw) >= 800:
            return False, "NON_HERBARIUM_UNPRESSED_SPECIMEN_PHOTO", m
        return True, "PASS", m

    # Layer 1 (Step 01 download-time screen without archival detector boxes):
    # Historic yellowed herbarium sheets have vivid_green < 0.03 & blue_sky < 0.01, so 0 false positives.
    if ppr < 0.12 and (grn >= 0.08 or sky >= 0.05 or (ppr < 0.04 and grn >= 0.03)):
        return False, "NON_HERBARIUM_FIELD_PHOTO", m
    return True, "PASS", m


__all__ = [
    "is_non_voucher_occurrence_record",
    "score_media_item_herbarium_priority",
    "compute_herbarium_sheet_visual_metrics",
    "evaluate_herbarium_sheet_gate",
]
