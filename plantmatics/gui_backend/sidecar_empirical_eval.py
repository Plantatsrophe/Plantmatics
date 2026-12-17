"""Real Step 02 organ-crop feature extraction and voucher-grouped CV for Sidecar 4-Gate audits."""

from __future__ import annotations

import math
from pathlib import Path
import sqlite3
from typing import Any, Dict, List, Optional, Tuple, Union

import cv2
import numpy as np
from sklearn.linear_model import Ridge


def _resolve_organ_image(raw_path: str, study_dir: Optional[Path]) -> Optional[Path]:
    s = str(raw_path or "").strip()
    if not s:
        return None
    p = Path(s)
    if p.is_file():
        return p
    if study_dir is not None:
        for cand in (
            study_dir / s,
            study_dir / "data" / "raw_vouchers" / p.name,
            study_dir / "cropped_patches" / "micro_organs" / p.name,
        ):
            if cand.is_file():
                return cand
    return None


def _extract_crop_descriptor(crop_bgr: np.ndarray, *, retest_jpeg: bool = False, scale: float = 1.0) -> Tuple[np.ndarray, np.ndarray]:
    img = crop_bgr
    if retest_jpeg:
        ok, buf = cv2.imencode(".jpg", img, [int(cv2.IMWRITE_JPEG_QUALITY), 92])
        if ok:
            dec = cv2.imdecode(buf, cv2.IMREAD_COLOR)
            if dec is not None and dec.size > 0:
                img = dec
    if abs(scale - 1.0) > 1e-3:
        h, w = img.shape[:2]
        sh, sw = max(24, int(round(h * scale))), max(24, int(round(w * scale)))
        img = cv2.resize(img, (sw, sh), interpolation=cv2.INTER_AREA)
    std = cv2.resize(img, (128, 128), interpolation=cv2.INTER_AREA)
    lab = cv2.cvtColor(std, cv2.COLOR_BGR2LAB).astype(np.float32)
    gray = cv2.cvtColor(std, cv2.COLOR_BGR2GRAY).astype(np.float32)
    lap = cv2.Laplacian(gray, cv2.CV_32F)
    grad = np.hypot(cv2.Sobel(gray, cv2.CV_32F, 1, 0, ksize=3), cv2.Sobel(gray, cv2.CV_32F, 0, 1, ksize=3))
    _, fg = cv2.threshold(gray.astype(np.uint8), 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    fg_mask = fg > 0
    fill_ratio = float(np.mean(fg_mask))
    h0, w0 = crop_bgr.shape[:2]
    aspect = float(max(h0, w0)) / float(max(1, min(h0, w0)))
    vec = np.array([
        aspect,
        math.log1p(float(h0 * w0)) / 15.0,
        fill_ratio,
        float(np.mean(lab[:, :, 0])) / 255.0,
        float(np.std(lab[:, :, 0])) / 128.0,
        float(np.mean(lab[:, :, 1])) / 255.0,
        float(np.mean(lab[:, :, 2])) / 255.0,
        math.log1p(float(np.var(lap))) / 12.0,
        float(np.mean(grad)) / 128.0,
        float(np.percentile(gray, 20)) / 255.0,
    ], dtype=float)
    return vec, fg_mask


def evaluate_real_study_organ_crops(
    study_dir: Optional[Union[str, Path]],
    db_path: Union[str, Path],
    *,
    organ_target: str = "leaf",
    permute_labels: bool = False,
    seed: int = 2027,
) -> List[Dict[str, Any]]:
    """Extract real pixel features & grouped-CV OOF predictions from active study Step 02 organ crops."""
    db_p = Path(db_path)
    st_dir = Path(study_dir) if study_dir else None
    if not db_p.is_file():
        raise ValueError(
            "No active study database found. Launch a study and run Step 02 Vision Extraction before running the 4-Gate Sidecar Audit."
        )
    conn = sqlite3.connect(f"file:{db_p.resolve()}?mode=ro", uri=True, timeout=5.0)
    conn.row_factory = sqlite3.Row
    try:
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
        if "extracted_leaves" not in tables or "vouchers" not in tables:
            raise ValueError(
                "4-Gate Sidecar Audit requires real segmented organs from Step 02. Run Step 02 Vision Extraction on the active study first."
            )
        rows = conn.execute(
            "SELECT l.leaf_id, l.bbox_x1, l.bbox_y1, l.bbox_x2, l.bbox_y2, "
            "       l.aspect_ratio, l.solidity, l.area_mm2, l.pixels_per_mm, "
            "       v.catalogNumber, v.species_standardized, v.image_path "
            "FROM extracted_leaves l "
            "JOIN vouchers v ON v.catalogNumber = l.catalogNumber "
            "ORDER BY l.catalogNumber ASC, l.leaf_id ASC LIMIT 64"
        ).fetchall()
    finally:
        conn.close()

    img_cache: Dict[str, np.ndarray] = {}
    records: List[Dict[str, Any]] = []
    for r in rows:
        img_p = _resolve_organ_image(str(r["image_path"] or ""), st_dir)
        if img_p is None:
            continue
        key = str(img_p)
        if key not in img_cache:
            loaded = cv2.imread(key, cv2.IMREAD_COLOR)
            if loaded is None or loaded.size == 0:
                continue
            img_cache[key] = loaded
        sheet = img_cache[key]
        sh, sw = sheet.shape[:2]
        x1 = max(0, min(sw - 2, int(round(float(r["bbox_x1"] or 0)))))
        y1 = max(0, min(sh - 2, int(round(float(r["bbox_y1"] or 0)))))
        x2 = max(x1 + 8, min(sw, int(round(float(r["bbox_x2"] or 0)))))
        y2 = max(y1 + 8, min(sh, int(round(float(r["bbox_y2"] or 0)))))
        if (x2 - x1) < 16 or (y2 - y1) < 16:
            continue
        crop = sheet[y1:y2, x1:x2]
        f1, m1 = _extract_crop_descriptor(crop, retest_jpeg=False, scale=1.0)
        f2, _ = _extract_crop_descriptor(crop, retest_jpeg=True, scale=1.0)
        fs, ms = _extract_crop_descriptor(crop, retest_jpeg=False, scale=0.85)
        inter = float(np.sum(m1 & ms))
        union = float(np.sum(m1 | ms))
        iou = inter / union if union > 0 else 0.0

        ar = r["aspect_ratio"]
        area = r["area_mm2"]
        if ar is not None and math.isfinite(float(ar)) and float(ar) > 0:
            gt_val = float(ar)
        elif area is not None and math.isfinite(float(area)) and float(area) > 0:
            gt_val = math.log1p(float(area))
        else:
            gt_val = float(max(y2 - y1, x2 - x1)) / float(max(1, min(y2 - y1, x2 - x1)))

        records.append({
            "sample_id": f"{r['catalogNumber']}::L{r['leaf_id']}",
            "group": str(r["catalogNumber"] or r["leaf_id"]),
            "taxon": str(r["species_standardized"] or "Unknown"),
            "gt": gt_val,
            "f1": f1,
            "f2": f2,
            "fs": fs,
            "iou": iou,
        })

    if len(records) < 6:
        raise ValueError(
            f"Only {len(records)} real segmented organ crops found on disk (need >= 6). "
            "Run Step 02 Vision Extraction on the active study first, or submit explicit annotated samples."
        )

    X1 = np.vstack([rec["f1"] for rec in records])
    X2 = np.vstack([rec["f2"] for rec in records])
    Xs = np.vstack([rec["fs"] for rec in records])
    y = np.array([rec["gt"] for rec in records], dtype=float)
    if permute_labels:
        rng = np.random.default_rng(seed)
        y = rng.permutation(y)

    groups: Dict[str, List[int]] = {}
    for idx, rec in enumerate(records):
        groups.setdefault(rec["group"], []).append(idx)
    k = min(5, max(2, len(groups)))
    folds: List[List[int]] = [[] for _ in range(k)]
    for _, idxs in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        b = min(range(k), key=lambda i: len(folds[i]))
        folds[b].extend(idxs)

    p1 = np.zeros(len(records), dtype=float)
    p2 = np.zeros(len(records), dtype=float)
    ps = np.zeros(len(records), dtype=float)
    for val_idx in folds:
        if not val_idx:
            continue
        val_set = set(val_idx)
        tr_idx = [i for i in range(len(records)) if i not in val_set]
        if len(tr_idx) < 2:
            tr_idx = list(range(len(records)))
        reg = Ridge(alpha=0.5)
        reg.fit(X1[tr_idx], y[tr_idx])
        p1[val_idx] = reg.predict(X1[val_idx])
        p2[val_idx] = reg.predict(X2[val_idx])
        ps[val_idx] = reg.predict(Xs[val_idx])

    shift = 2.0
    return [
        {
            "sample_id": rec["sample_id"],
            "taxon": rec["taxon"],
            "organ_target": organ_target,
            "ground_truth": round(float(y[idx]) + shift, 4),
            "pred_pass1": round(float(p1[idx]) + shift, 4),
            "pred_pass2": round(float(p2[idx]) + shift, 4),
            "pred_scaled": round(float(ps[idx]) + shift, 4),
            "iou": round(float(rec["iou"]), 4),
        }
        for idx, rec in enumerate(records)
    ]
