"""Real Step 02 SQLite annotation seeding helper for the Vision Training Studio."""

from __future__ import annotations

from pathlib import Path
import sqlite3
from typing import Any, Dict, List, Optional

from fastapi import HTTPException
from PIL import Image


def _resolve_active_voucher_image(raw_path: str, study_dir: Optional[Path]) -> Optional[Path]:
    s = str(raw_path or "").strip()
    if not s:
        return None
    p = Path(s)
    if p.is_file():
        return p
    if study_dir is not None:
        for cand in (study_dir / s, study_dir / "data" / "raw_vouchers" / p.name):
            if cand.is_file():
                return cand
    return None


def resolve_study_voucher_image_path(
    db_path: Optional[Path],
    study_dir: Optional[Path],
    catalog_number: str,
) -> Optional[str]:
    """Resolve a voucher's real on-disk image path from the active study SQLite database."""
    if not db_path or not db_path.is_file() or not catalog_number:
        return None
    conn = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True, timeout=5.0)
    try:
        row = conn.execute(
            "SELECT image_path FROM vouchers WHERE catalogNumber = ? LIMIT 1",
            (catalog_number,),
        ).fetchone()
    except sqlite3.OperationalError:
        row = None
    finally:
        conn.close()
    if not row or not row[0]:
        return None
    resolved = _resolve_active_voucher_image(str(row[0]), study_dir)
    return str(resolved) if resolved else None


def seed_starter_annotations_from_step02(
    *,
    schema: Dict[str, Any],
    db_path: Optional[Path],
    study_dir: Optional[Path],
) -> List[Dict[str, Any]]:
    """Hydrate starter annotations strictly from real Step 02 `extracted_leaves` detections on disk."""
    tid = str(schema["template_id"])
    if not db_path or not db_path.is_file():
        raise HTTPException(
            status_code=422,
            detail="No active study database found. Launch a study and run Step 02 Vision Extraction first.",
        )

    conn = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True, timeout=5.0)
    conn.row_factory = sqlite3.Row
    try:
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
        if "extracted_leaves" not in tables or "vouchers" not in tables:
            raise HTTPException(
                status_code=422,
                detail="No Step 02 organ detections found in the active study. Run Step 02 Vision Extraction first or annotate sheets manually.",
            )
        rows = conn.execute(
            "SELECT l.leaf_id, l.bbox_x1, l.bbox_y1, l.bbox_x2, l.bbox_y2, "
            "       l.aspect_ratio, l.solidity, l.area_mm2, l.pixels_per_mm, "
            "       v.catalogNumber, v.species_standardized, v.institutionCode, "
            "       v.recordedBy, v.recordNumber, v.image_path "
            "FROM extracted_leaves l "
            "JOIN vouchers v ON v.catalogNumber = l.catalogNumber "
            "ORDER BY l.catalogNumber ASC, l.leaf_id ASC LIMIT 36"
        ).fetchall()
    finally:
        conn.close()

    by_voucher: Dict[str, Dict[str, Any]] = {}
    dim_cache: Dict[str, tuple[int, int]] = {}
    for r in rows:
        img_p = _resolve_active_voucher_image(str(r["image_path"] or ""), study_dir)
        if img_p is None:
            continue
        key = str(img_p)
        if key not in dim_cache:
            try:
                with Image.open(img_p) as im:
                    dim_cache[key] = (max(1, im.width), max(1, im.height))
            except Exception:
                continue
        iw, ih = dim_cache[key]
        cat = str(r["catalogNumber"] or "").strip()
        if not cat:
            continue
        bx = round(max(0.0, min(98.0, float(r["bbox_x1"] or 0.0) / iw * 100.0)), 2)
        by = round(max(0.0, min(98.0, float(r["bbox_y1"] or 0.0) / ih * 100.0)), 2)
        bw = round(max(1.5, min(100.0 - bx, (float(r["bbox_x2"] or 0.0) - float(r["bbox_x1"] or 0.0)) / iw * 100.0)), 2)
        bh = round(max(1.5, min(100.0 - by, (float(r["bbox_y2"] or 0.0) - float(r["bbox_y1"] or 0.0)) / ih * 100.0)), 2)
        rec = by_voucher.setdefault(cat, {
            "catalogNumber": cat,
            "species": str(r["species_standardized"] or "Unknown"),
            "institutionCode": str(r["institutionCode"] or "LOCAL"),
            "recordedBy": str(r["recordedBy"] or ""),
            "recordNumber": str(r["recordNumber"] or ""),
            "pixels_per_mm": float(r["pixels_per_mm"]) if r["pixels_per_mm"] else None,
            "image_path": str(img_p),
            "boxes": [],
            "aspect_ratios": [],
            "areas": [],
        })
        rec["boxes"].append({"x": bx, "y": by, "w": bw, "h": bh, "label": str(schema.get("organ_target") or "leaf")})
        if r["aspect_ratio"] is not None:
            rec["aspect_ratios"].append(float(r["aspect_ratio"]))
        if r["area_mm2"] is not None:
            rec["areas"].append(float(r["area_mm2"]))

    vouchers_found = list(by_voucher.values())
    if len(vouchers_found) < 6:
        raise HTTPException(
            status_code=422,
            detail=(
                f"Only {len(vouchers_found)} voucher(s) have real Step 02 organ detections on disk (need >= 6). "
                "Run Step 02 Vision Extraction on the active study first or annotate sheets manually."
            ),
        )

    taxa_sorted = sorted({v["species"] for v in vouchers_found})
    seeded: List[Dict[str, Any]] = []
    for idx, v in enumerate(vouchers_found):
        base: Dict[str, Any] = {
            "annotation_id": f"step02_{idx + 1:02d}",
            "catalogNumber": v["catalogNumber"],
            "species": v["species"],
            "institutionCode": v["institutionCode"],
            "recordedBy": v["recordedBy"],
            "recordNumber": v["recordNumber"],
            "pixels_per_mm": v["pixels_per_mm"],
            "image_path": v["image_path"],
            "boxes": v["boxes"][:4],
            "is_hard_negative": False,
        }
        ar = float(sum(v["aspect_ratios"]) / len(v["aspect_ratios"])) if v["aspect_ratios"] else 1.5
        if tid == "coral_ordinal":
            anchors = list(schema.get("ordinal_anchors") or [])
            k_n = max(2, len(anchors))
            sc = min(k_n - 1, max(0, int(round((ar - 1.0) / 1.5 * (k_n - 1)))))
            anc = anchors[sc] if sc < len(anchors) else {}
            base.update({"ordinal_score": sc, "value": float(sc), "label": str(anc.get("label") or f"Level {sc}")})
        elif tid == "discrete_classifier":
            lbls = list(schema.get("class_labels") or taxa_sorted or ["state_a", "state_b"])
            t_idx = taxa_sorted.index(v["species"]) % len(lbls) if taxa_sorted else (idx % len(lbls))
            base.update({"label": lbls[t_idx], "value": float(t_idx)})
        elif tid == "continuous_regressor":
            val = round(float(sum(v["areas"]) / len(v["areas"])) if v["areas"] else ar, 2)
            base.update({"value": val, "label": f"{val} {schema.get('unit', 'mm')}"})
        elif tid == "keypoint_landmarker":
            bx0 = v["boxes"][0]
            lm_names = list(schema.get("landmark_names") or ["Apex", "Base", "Left", "Right"])
            pts = [
                (bx0["x"] + bx0["w"] * 0.5, bx0["y"]),
                (bx0["x"] + bx0["w"] * 0.5, bx0["y"] + bx0["h"]),
                (bx0["x"], bx0["y"] + bx0["h"] * 0.5),
                (bx0["x"] + bx0["w"], bx0["y"] + bx0["h"] * 0.5),
            ]
            base["keypoints"] = [
                {"name": nm, "x": round(pts[j % len(pts)][0], 2), "y": round(pts[j % len(pts)][1], 2)}
                for j, nm in enumerate(lm_names)
            ]
            base.update({"value": round(bx0["w"] + bx0["h"], 2), "label": f"{len(lm_names)} landmarks"})
        else:
            n_bx = len(v["boxes"])
            base.update({"value": float(n_bx), "label": f"{n_bx}x {schema.get('organ_target') or 'organ'}"})
        seeded.append(base)

    if tid in {"organ_detection_mask", "discrete_classifier"}:
        for hn_i, v in enumerate(vouchers_found[:2], start=1):
            kind = "herbarium_label_corner" if hn_i == 1 else "barcode_margin"
            box_hn = {"x": 68.0, "y": 78.0, "w": 28.0, "h": 18.0, "label": kind} if hn_i == 1 else {"x": 2.0, "y": 2.0, "w": 24.0, "h": 14.0, "label": kind}
            seeded.append({
                "annotation_id": f"step02_hn_{hn_i:02d}",
                "catalogNumber": v["catalogNumber"],
                "species": "Archival_Background",
                "institutionCode": v["institutionCode"],
                "recordedBy": v["recordedBy"],
                "recordNumber": v["recordNumber"],
                "pixels_per_mm": v["pixels_per_mm"],
                "image_path": v["image_path"],
                "boxes": [box_hn],
                "is_hard_negative": True,
                "hard_negative_kind": kind,
                "label": f"hard_negative:{kind}",
                "value": -1.0,
            })
    return seeded
