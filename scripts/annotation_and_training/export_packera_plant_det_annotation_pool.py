#!/usr/bin/env python3
"""
Export a species-stratified pre-labeled 9-class YOLO bounding-box annotation pool
(compatible with CVAT, Label Studio, X-AnyLabeling, and Roboflow) from native
LeafMachine3 SQLite shards for Packera `plant_detector` fine-tuning (`Roots`,
`Flower_ONE`, `Flower_MANY`, `Seed_Fruit_ONE`, `Seed_Fruit_MANY`, `Bud`,
`Leaf_WHOLE`, `Leaf_PARTIAL`, `Wood`), pre-applying lyrate basal box expansions.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import cv2
import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES
from scripts.annotation_and_training.packera_lm3_shard_scanner import (
    extract_sheet_candidates,
    load_plantmatics_meta,
)

_CLS_COLORS_BGR: Dict[int, Tuple[int, int, int]] = {
    0: (50, 220, 40),    # Leaf_WHOLE (green)
    1: (160, 200, 120),  # Leaf_PARTIAL (pale green)
    2: (0, 140, 255),    # Seed_Fruit_ONE (orange)
    3: (0, 90, 220),     # Seed_Fruit_MANY (dark orange)
    4: (255, 60, 220),   # Flower_ONE (magenta)
    5: (190, 30, 160),   # Flower_MANY (purple)
    6: (0, 230, 255),    # Bud (yellow)
    7: (40, 60, 220),    # Roots (red)
    8: (140, 110, 90),   # Wood (brown)
}


def _render_box_preview(sheet_bgr: np.ndarray, boxes: List[Tuple[int, float, float, float, float]], title: str) -> np.ndarray:
    """Render a downscaled 900px-tall annotated bounding-box preview for fast visual review."""
    vis = sheet_bgr.copy()
    h, w = vis.shape[:2]
    sc = min(1.0, 900.0 / max(h, 1))
    if sc < 1.0:
        vis = cv2.resize(vis, (int(round(w * sc)), int(round(h * sc))), interpolation=cv2.INTER_AREA)
    for cid, x1, y1, x2, y2 in boxes:
        p1 = (int(round(x1 * sc)), int(round(y1 * sc)))
        p2 = (int(round(x2 * sc)), int(round(y2 * sc)))
        col = _CLS_COLORS_BGR.get(cid, (200, 200, 200))
        thick = 2 if cid in (0, 4, 5, 7) else 1
        cv2.rectangle(vis, p1, p2, col, thick, cv2.LINE_AA)
        cv2.putText(vis, LM3_PLANT_CLASSES[cid], (p1[0] + 2, max(12, p1[1] - 3)), cv2.FONT_HERSHEY_SIMPLEX, 0.38, col, 1, cv2.LINE_AA)
    cv2.rectangle(vis, (0, 0), (vis.shape[1], 30), (25, 28, 34), -1)
    cv2.putText(vis, title[:85], (8, 20), cv2.FONT_HERSHEY_SIMPLEX, 0.50, (255, 255, 255), 1, cv2.LINE_AA)
    return vis


def export_annotation_pool(
    plantmatics_db: Path,
    shard_specs: List[str],
    out_dir: Path,
    target_sheets: int = 180,
    val_frac: float = 0.20,
) -> Dict[str, Any]:
    """Select diverse Packera sheets enriched for Roots/Capitula/Lyrate boxes and export YOLO package."""
    sp_by_cat, leaves_by_cat = load_plantmatics_meta(plantmatics_db)
    all_sheets: Dict[str, Dict[str, Any]] = {}
    seen_cats: Set[str] = set()
    seen_hashes: Set[str] = set()

    for spec in shard_specs:
        db_s, map_s = spec.split("::", 1)
        smap = json.loads(Path(map_s).read_text(encoding="utf-8")) if Path(map_s).is_file() else {}
        cands, sheets = extract_sheet_candidates(
            Path(db_s), smap, sp_by_cat, leaves_by_cat, seen_cats, set(), seen_img_hashes=seen_hashes,
        )
        for rec in cands:
            if rec["category"] == "lyrate_recovered" and rec["catalogNumber"] in sheets:
                sheets[rec["catalogNumber"]]["expanded_overrides"][rec["detection_id"]] = (
                    rec["orig_det_box"], rec["new_det_box"],
                )
        all_sheets.update(sheets)

    # Score sheets to prioritize: (1) expanded lyrate boxes, (2) missing/present Roots mix, (3) corymbs/fruiting heads
    by_sp: Dict[str, List[Tuple[float, str, Dict[str, Any]]]] = defaultdict(list)
    for cat, srec in all_sheets.items():
        cids = [cid for cid, *_ in srec["det_boxes"].values()]
        n_lw = cids.count(0)
        n_fl = cids.count(4) + cids.count(5)
        n_fr = cids.count(2) + cids.count(3) + cids.count(6)
        n_rt = cids.count(7)
        n_exp = len(srec["expanded_overrides"])
        score = (
            min(n_exp, 3) * 2.5
            + (1.5 if n_rt == 0 else 1.0)
            + min(n_fl, 8) * 0.25
            + min(n_fr, 4) * 0.6
            + min(n_lw, 10) * 0.15
        )
        by_sp[srec["species"]].append((score, cat, srec))

    # Round-robin across species up to target_sheets for maximal taxonomic diversity
    for sp in by_sp:
        by_sp[sp].sort(key=lambda t: (-t[0], t[1]))
    chosen: List[Tuple[str, Dict[str, Any]]] = []
    idx_sp = {sp: 0 for sp in sorted(by_sp)}
    while len(chosen) < target_sheets:
        progressed = False
        for sp in sorted(by_sp):
            i = idx_sp[sp]
            if i < len(by_sp[sp]):
                chosen.append((by_sp[sp][i][1], by_sp[sp][i][2]))
                idx_sp[sp] += 1
                progressed = True
                if len(chosen) >= target_sheets:
                    break
        if not progressed:
            break

    # Deterministic per-species voucher-disjoint train/val assignment
    chosen_by_sp: Dict[str, List[str]] = defaultdict(list)
    for cat, srec in chosen:
        chosen_by_sp[srec["species"]].append(cat)
    val_cats: Set[str] = set()
    for _sp, clist in sorted(chosen_by_sp.items()):
        clist = sorted(clist)
        nv = max(1, int(round(len(clist) * val_frac))) if len(clist) >= 3 else 0
        for j in range(nv):
            step = len(clist) / float(nv)
            val_cats.add(clist[min(len(clist) - 1, int(round((j + 0.5) * step)) - 1)])

    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "classes.txt").write_text("\n".join(LM3_PLANT_CLASSES) + "\n", encoding="utf-8")
    (out_dir / "data.yaml").write_text(
        yaml.safe_dump(
            {
                "path": str(out_dir),
                "train": "images/train",
                "val": "images/val",
                "nc": len(LM3_PLANT_CLASSES),
                "names": {i: n for i, n in enumerate(LM3_PLANT_CLASSES)},
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    manifest_rows: List[Dict[str, Any]] = []
    cls_totals: Dict[str, int] = defaultdict(int)
    n_roots_missing = 0
    for idx, (cat, srec) in enumerate(sorted(chosen, key=lambda x: (x[1]["species"], x[0])), start=1):
        split = "val" if cat in val_cats else "train"
        stem = srec["stem"]
        bgr = srec["sheet_bgr"]
        h, w = bgr.shape[:2]
        boxes: List[Tuple[int, float, float, float, float]] = []
        for did, (cid, x1, y1, x2, y2) in srec["det_boxes"].items():
            if did in srec["expanded_overrides"]:
                _, nb = srec["expanded_overrides"][did]
                boxes.append((cid, nb[0], nb[1], nb[2], nb[3]))
            else:
                boxes.append((cid, x1, y1, x2, y2))
            cls_totals[LM3_PLANT_CLASSES[cid]] += 1
        if not any(cid == 7 for cid, *_ in boxes):
            n_roots_missing += 1

        img_p = out_dir / "images" / split / f"{stem}.jpg"
        lbl_p = out_dir / "labels" / split / f"{stem}.txt"
        img_p.parent.mkdir(parents=True, exist_ok=True)
        lbl_p.parent.mkdir(parents=True, exist_ok=True)
        cv2.imwrite(str(img_p), bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
        lines = []
        for cid, x1, y1, x2, y2 in boxes:
            bx1, by1 = max(0.0, min(float(w), x1)), max(0.0, min(float(h), y1))
            bx2, by2 = max(0.0, min(float(w), x2)), max(0.0, min(float(h), y2))
            bw, bh = bx2 - bx1, by2 - by1
            if bw >= 2.0 and bh >= 2.0:
                lines.append(f"{cid} {(0.5*(bx1+bx2))/w:.6f} {(0.5*(by1+by2))/h:.6f} {bw/w:.6f} {bh/h:.6f}")
        lbl_p.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")

        if idx <= 24:
            prev_p = out_dir / "previews" / f"{idx:03d}_{split}_{stem}.jpg"
            prev_p.parent.mkdir(parents=True, exist_ok=True)
            cv2.imwrite(str(prev_p), _render_box_preview(bgr, boxes, f"#{idx:03d} [{split}] {srec['species']} | {cat} | boxes={len(boxes)}"))

        manifest_rows.append({
            "sheet_id": idx, "catalogNumber": cat, "stem": stem,
            "species": srec["species"], "split": split,
            "n_boxes": len(boxes), "n_lyrate_expanded": len(srec["expanded_overrides"]),
            "has_roots_prelabel": any(cid == 7 for cid, *_ in boxes),
        })

    guide = (
        "# Packera 9-Class plant_detector Annotation Pool\n\n"
        "Import `images/train` + `labels/train` (and `val`) with `classes.txt` into CVAT, Label Studio, or X-AnyLabeling.\n\n"
        "## Class IDs (Native LeafMachine3 `yolo26x_det_1280`)\n"
        + "\n".join(f"- `{i}`: `{nm}`" for i, nm in enumerate(LM3_PLANT_CLASSES))
        + "\n\n## Priority Box Corrections\n"
        "1. **Roots (`7`)**: Box missed fibrous crowns, taproots, rhizomes, and short stolons.\n"
        "2. **Capitula (`4` `Flower_ONE`, `5` `Flower_MANY`, `2` `Seed_Fruit_ONE`, `3` `Seed_Fruit_MANY`, `6` `Bud`)**: "
        "Add missed discoid or fruiting pappus heads and split dense corymbs where single heads are clearly resolvable.\n"
        "3. **Basal `Leaf_WHOLE` (`0`)**: Verify pre-expanded lyrate basal leaf boxes enclose all lower lateral pinnae plus petiole.\n"
    )
    (out_dir / "README_ANNOTATION_GUIDE.md").write_text(guide, encoding="utf-8")
    summary = {
        "n_sheets": len(manifest_rows),
        "n_train": sum(1 for r in manifest_rows if r["split"] == "train"),
        "n_val": sum(1 for r in manifest_rows if r["split"] == "val"),
        "n_roots_missing_prelabel": n_roots_missing,
        "class_box_counts": dict(sorted(cls_totals.items())),
        "sheets": manifest_rows,
    }
    (out_dir / "pool_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[Export] Exported {len(manifest_rows)} pre-labeled 9-class YOLO sheets ({summary['n_train']} train / {summary['n_val']} val) -> {out_dir}")
    print(f"[Export] Class counts: {json.dumps(summary['class_box_counts'])}")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Export pre-labeled 9-class YOLO pool for Packera plant_detector QA.")
    parser.add_argument("--plantmatics-db", type=Path, required=True)
    parser.add_argument("--lm3-shard", type=str, action="append", required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--target-sheets", type=int, default=180)
    args = parser.parse_args()
    export_annotation_pool(args.plantmatics_db, args.lm3_shard, args.out_dir, target_sheets=args.target_sheets)


if __name__ == "__main__":
    main()

