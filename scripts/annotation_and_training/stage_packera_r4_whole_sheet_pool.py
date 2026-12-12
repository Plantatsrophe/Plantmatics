#!/usr/bin/env python3
"""
Stage Batch 1 whole-sheet annotation pool (`60` sheets) with pre-loaded Round 2
`plant_detector` boxes and a strictly disjoint unseen test reserve.

Run under `LeafMachine3/.venv/bin/python` (GPU ONNX Runtime):
  NVLIBS=$(python3 -c "import glob; print(':'.join(sorted(glob.glob('LeafMachine3/.venv/lib/python*/site-packages/nvidia/*/lib'))))")
  LD_LIBRARY_PATH="${NVLIBS}:${LD_LIBRARY_PATH:-}" LeafMachine3/.venv/bin/python \
      scripts/annotation_and_training/stage_packera_r4_whole_sheet_pool.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sqlite3
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from scripts.annotation_and_training.evaluate_packera_dissected_det import _predict_boxes
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES

DEFAULT_DB = PROJECT_ROOT / "data" / "plantmatics.sqlite"
DEFAULT_MODEL = LM3_ROOT / "models" / "plant_detector" / "model.onnx"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4_batch1"

# Strictly disjoint unseen test counts reserved BEFORE selecting Batch 1 / Batch 2
UNSEEN_RESERVE_QUOTAS: Dict[str, int] = {
    "Packera millefolia": 10,
    "Packera dubia": 15,
    "Packera glabella": 15,
    "Packera tampicana": 10,
    "Packera anonyma": 10,
    "Packera plattensis": 10,
}

# Batch 1 whole-sheet quotas: (species, total, prefer_partial_heavy, prefer_mixed_or_nested)
BATCH1_QUOTAS: List[Tuple[str, int, int, int]] = [
    ("Packera millefolia", 18, 12, 6),
    ("Packera dubia", 14, 7, 7),
    ("Packera glabella", 12, 6, 6),
    ("Packera tampicana", 8, 5, 3),
    ("Packera anonyma", 4, 2, 2),
    ("Packera plattensis", 4, 2, 2),
]

# Batch 2 active-learning quotas (pre-loaded with r4a_soup50 predictions on hardest remaining sheets)
BATCH2_QUOTAS: List[Tuple[str, int, int, int]] = [
    ("Packera millefolia", 14, 10, 4),
    ("Packera dubia", 6, 3, 3),
    ("Packera glabella", 4, 2, 2),
    ("Packera tampicana", 4, 2, 2),
    ("Packera anonyma", 2, 1, 1),
    ("Packera plattensis", 2, 1, 1),
]


def _resolve_img(raw: str) -> Optional[Path]:
    if not raw or str(raw).lower() in {"nan", "none", ""}:
        return None
    for cand in (Path(raw), PROJECT_ROOT / raw, PROJECT_ROOT / "data" / raw):
        if cand.is_file():
            return cand
    return None


def _stable_hash(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


def _count_nested_lw_pairs(lw_boxes: List[List[float]]) -> int:
    """Count inner Leaf_WHOLE boxes >= 70% contained in a >= 1.6x larger Leaf_WHOLE box."""
    n = 0
    for i, a in enumerate(lw_boxes):
        aa = max((a[2] - a[0]) * (a[3] - a[1]), 1.0)
        for j, b in enumerate(lw_boxes):
            if i == j:
                continue
            ba = max((b[2] - b[0]) * (b[3] - b[1]), 1.0)
            if ba < 1.6 * aa:
                continue
            iw = max(0.0, min(a[2], b[2]) - max(a[0], b[0]))
            ih = max(0.0, min(a[3], b[3]) - max(a[1], b[1]))
            if (iw * ih) / aa >= 0.70:
                n += 1
                break
    return n


def _write_yolo_txt(
    out_path: Path,
    preds: List[Tuple[int, float, List[float]]],
    w: int,
    h: int,
) -> None:
    lines: List[str] = []
    for cid, _sc, box in preds:
        x1 = float(np.clip(box[0] / max(w, 1), 0.0, 1.0))
        y1 = float(np.clip(box[1] / max(h, 1), 0.0, 1.0))
        x2 = float(np.clip(box[2] / max(w, 1), 0.0, 1.0))
        y2 = float(np.clip(box[3] / max(h, 1), 0.0, 1.0))
        bw, bh = x2 - x1, y2 - y1
        if bw < 0.003 or bh < 0.003:
            continue
        cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        lines.append(f"{int(cid)} {cx:.6f} {cy:.6f} {bw:.6f} {bh:.6f}")
    out_path.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")


def _safe_stem(species: str, catalog: str) -> str:
    sp = species.replace("Packera ", "P_").replace(" ", "_")
    cat = "".join(ch if (ch.isalnum() or ch in "-_") else "_" for ch in str(catalog).strip())
    return f"{sp}__{cat}"


def stage_batch1(
    db_path: Path,
    model_path: Path,
    out_dir: Path,
    conf: float = 0.28,
    max_preview_side: int = 2200,
    scan_cap_per_species: int = 85,
    batch_preset: str = "batch1",
    exclude_batch_dirs: Optional[List[Path]] = None,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    img_dir = out_dir / "images"
    r2_dir = out_dir / "labels_r2_init"
    ver_dir = out_dir / "labels_verified"
    for d in (img_dir, r2_dir, ver_dir):
        d.mkdir(parents=True, exist_ok=True)

    exclude_cats = set()
    frozen_reserve_cats: Dict[str, set] = {}
    for bdir in (exclude_batch_dirs or []):
        mp = bdir / "manifest.json"
        if mp.is_file():
            for s in json.loads(mp.read_text(encoding="utf-8")).get("sheets", []):
                exclude_cats.add(str(s["catalogNumber"]).strip())
        rp = bdir / "unseen_test_reserve.json"
        if rp.is_file():
            for sp_k, items in json.loads(rp.read_text(encoding="utf-8")).items():
                frozen_reserve_cats.setdefault(sp_k, set()).update(str(it["catalogNumber"]).strip() for it in items)

    quotas = BATCH2_QUOTAS if batch_preset == "batch2" else BATCH1_QUOTAS
    conn = sqlite3.connect(str(db_path))
    model = ultra_rep.YOLO(str(model_path), task="detect")

    unseen_reserve: Dict[str, List[Dict[str, str]]] = {}
    manifest_sheets: List[Dict[str, Any]] = []

    for species, total_q, partial_q, mixed_q in quotas:
        rows = conn.execute(
            """
            SELECT v.catalogNumber, v.image_path,
                   COUNT(el.leaf_id) AS n_db_lw,
                   SUM(CASE WHEN el.solidity < 0.72 THEN 1 ELSE 0 END) AS n_db_dissected
            FROM vouchers v
            LEFT JOIN extracted_leaves el ON el.catalogNumber = v.catalogNumber
            WHERE v.species_standardized = ?
              AND v.image_path IS NOT NULL AND v.image_path != ''
            GROUP BY v.catalogNumber
            """,
            (species,),
        ).fetchall()

        valid: List[Tuple[str, Path, int, int]] = []
        for cat, raw_p, n_lw, n_dis in rows:
            p = _resolve_img(raw_p)
            if p is not None:
                valid.append((str(cat), p, int(n_lw or 0), int(n_dis or 0)))

        # Deterministic shuffle so unseen test reserve is unbiased and permanently frozen
        valid.sort(key=lambda r: _stable_hash(f"r4_reserve_v1|{species}|{r[0]}"))
        if species in frozen_reserve_cats:
            res_set = frozen_reserve_cats[species]
            reserved = [r for r in valid if r[0] in res_set]
            pool = [r for r in valid if r[0] not in res_set and r[0] not in exclude_cats]
        else:
            n_res = min(UNSEEN_RESERVE_QUOTAS.get(species, 10), max(0, len(valid) - total_q - 4))
            reserved = valid[:n_res]
            pool = [r for r in valid[n_res:] if r[0] not in exclude_cats]
        unseen_reserve[species] = [
            {"catalogNumber": c, "image_path": str(p)} for c, p, _, _ in reserved
        ]

        # Prioritize candidate pool so we inspect a rich mix of 0-LW, dissected, and high-leaf sheets
        pool_zero_low = [r for r in pool if r[2] <= 2]
        pool_dissected = sorted([r for r in pool if r[2] > 2], key=lambda r: (-r[3], -r[2], _stable_hash(r[0])))
        sp_scan_cap = min(len(pool), min(scan_cap_per_species, max(total_q * 3 + 8, 22)))
        interleaved: List[Tuple[str, Path, int, int]] = []
        i, j = 0, 0
        while len(interleaved) < sp_scan_cap:
            if i < len(pool_zero_low):
                interleaved.append(pool_zero_low[i])
                i += 1
            if j < len(pool_dissected) and len(interleaved) < sp_scan_cap:
                interleaved.append(pool_dissected[j])
                j += 1
            if i >= len(pool_zero_low) and j >= len(pool_dissected):
                break

        scored: List[Dict[str, Any]] = []
        min_leaf_boxes = 1 if (batch_preset == "batch2" and species == "Packera millefolia") else 4
        for cat, img_p, _n_db_lw, n_db_dis in interleaved:
            bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
            if bgr is None:
                continue
            h, w = bgr.shape[:2]
            if min(h, w) < 900:
                continue
            preds = _predict_boxes(model, bgr, conf=conf)
            lw_boxes = [b for c, _, b in preds if c == 0]
            lp_boxes = [b for c, _, b in preds if c == 1]
            if len(lw_boxes) + len(lp_boxes) < min_leaf_boxes:
                continue
            nested_n = _count_nested_lw_pairs(lw_boxes)
            scored.append(
                {
                    "species": species,
                    "catalogNumber": cat,
                    "source_image_path": str(img_p),
                    "orig_w": w,
                    "orig_h": h,
                    "r2_lw": len(lw_boxes),
                    "r2_lp": len(lp_boxes),
                    "r2_nested": nested_n,
                    "db_dissected": n_db_dis,
                    "preds": preds,
                }
            )

        # Bucket 1: Partial-heavy mis-binned sheets (lots of LP, very few LW)
        b_partial = sorted(
            [s for s in scored if s["r2_lp"] >= 5 and s["r2_lw"] <= 3],
            key=lambda s: (s["r2_lw"], -min(s["r2_lp"], 30)),
        )
        picked: List[Dict[str, Any]] = []
        used_cats = set()
        for s in b_partial[:partial_q]:
            s["reason_selected"] = "partial_misbinned"
            picked.append(s)
            used_cats.add(s["catalogNumber"])

        # Bucket 2: Nested lobes / dissected mixed / overlapping contrast sheets
        b_mixed = sorted(
            [s for s in scored if s["catalogNumber"] not in used_cats],
            key=lambda s: (-s["r2_nested"], -s["db_dissected"], -(s["r2_lw"] + s["r2_lp"])),
        )
        for s in b_mixed[:mixed_q]:
            s["reason_selected"] = "nested_or_mixed_dissected"
            picked.append(s)
            used_cats.add(s["catalogNumber"])

        # Top up to total_q if Bucket 1 ran slightly short
        if len(picked) < total_q:
            rem = sorted(
                [s for s in scored if s["catalogNumber"] not in used_cats],
                key=lambda s: -(s["r2_lp"] + s["r2_lw"]),
            )
            for s in rem[: total_q - len(picked)]:
                s["reason_selected"] = "topup_rich_foliage"
                picked.append(s)
                used_cats.add(s["catalogNumber"])

        print(
            f"[{species:18s}] scanned={len(scored):3d} reserved_unseen={len(reserved):2d} "
            f"staged={len(picked):2d} (sum LW={sum(x['r2_lw'] for x in picked):3d}, "
            f"sum LP={sum(x['r2_lp'] for x in picked):3d}, nested={sum(x['r2_nested'] for x in picked):2d})",
            flush=True,
        )

        for item in picked:
            stem = _safe_stem(species, item["catalogNumber"])
            bgr = cv2.imread(item["source_image_path"], cv2.IMREAD_COLOR)
            h, w = bgr.shape[:2]
            scale = min(1.0, max_preview_side / float(max(h, w)))
            vis = cv2.resize(bgr, (int(round(w * scale)), int(round(h * scale))), interpolation=cv2.INTER_AREA) if scale < 1.0 else bgr
            jpg_p = img_dir / f"{stem}.jpg"
            cv2.imwrite(str(jpg_p), vis, [int(cv2.IMWRITE_JPEG_QUALITY), 92])
            _write_yolo_txt(r2_dir / f"{stem}.txt", item["preds"], w, h)
            manifest_sheets.append(
                {
                    "stem": stem,
                    "species": species,
                    "catalogNumber": item["catalogNumber"],
                    "source_image_path": item["source_image_path"],
                    "preview_image": f"images/{stem}.jpg",
                    "orig_w": w,
                    "orig_h": h,
                    "r2_lw": item["r2_lw"],
                    "r2_lp": item["r2_lp"],
                    "r2_nested": item["r2_nested"],
                    "reason_selected": item["reason_selected"],
                    "status": "pending",
                }
            )

    conn.close()
    (out_dir / "unseen_test_reserve.json").write_text(json.dumps(unseen_reserve, indent=2), encoding="utf-8")
    manifest = {
        "batch": f"packera_det_r4_{batch_preset}",
        "init_conf": conf,
        "init_model": str(model_path),
        "classes": list(LM3_PLANT_CLASSES),
        "n_sheets": len(manifest_sheets),
        "sheets": manifest_sheets,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\nStaged {len(manifest_sheets)} {batch_preset} sheets cleanly to {out_dir}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage whole-sheet Round 4 annotation pool.")
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--model", type=Path, default=DEFAULT_MODEL)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--conf", type=float, default=0.28)
    ap.add_argument("--batch-preset", type=str, choices=("batch1", "batch2"), default="batch1")
    ap.add_argument("--exclude-batch-dirs", type=Path, nargs="*", default=[])
    args = ap.parse_args()
    stage_batch1(
        args.db, args.model, args.out_dir, conf=args.conf,
        batch_preset=args.batch_preset, exclude_batch_dirs=args.exclude_batch_dirs,
    )


if __name__ == "__main__":
    main()
