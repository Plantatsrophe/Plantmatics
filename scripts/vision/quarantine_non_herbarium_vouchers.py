#!/usr/bin/env python3
"""
Quarantine non-herbarium / living field photographs from `data/plantmatics.sqlite`
and synchronize `curated_vouchers.csv`, `extracted_leaf_manifest.csv`, and
`voucher_phenological_states.csv` using the Layer-2 `evaluate_herbarium_sheet_gate`.
"""

from __future__ import annotations

import argparse
import logging
import sqlite3
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.core.db import get_db_connection
from scripts.core.io_utils import atomic_write_text
from scripts.core.step01_herbarium_sheet_gate import evaluate_herbarium_sheet_gate

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("QuarantineNonHerbarium")


def _init_w() -> None:
    cv2.setNumThreads(1)


def _eval_one(task: Tuple[str, str, Optional[List[Tuple[Tuple[int, int, int, int], str, float]]], Optional[Tuple[int, int]]]) -> Optional[Dict[str, Any]]:
    cat, raw_dir_s, arch_boxes, shw = task
    if arch_boxes is not None:
        has_rb = any(
            (str(c or "") == "Ruler" and float(cf or 0.0) >= 0.40)
            or (str(c or "") == "Barcode" and float(cf or 0.0) >= 0.40)
            for _b, c, cf in arch_boxes
        )
        if has_rb:
            return None
    raw_dir = Path(raw_dir_s)
    img_p = None
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        c = raw_dir / f"{cat}{ext}"
        if c.is_file():
            img_p = c
            break
    if img_p is None:
        return None
    ok, reason, metrics = evaluate_herbarium_sheet_gate(img_p, archival_boxes=arch_boxes, sheet_hw=shw)
    if ok:
        return None
    return {"catalogNumber": cat, "reason": reason, "metrics": metrics}


def quarantine_non_herbarium_vouchers(
    db_path: Path,
    lm3_db: Path,
    raw_dir: Path,
    tables_dir: Path,
    workers: int = 24,
    dry_run: bool = False,
) -> List[Dict[str, Any]]:
    arch_by_cat: Dict[str, List[Tuple[Tuple[int, int, int, int], str, float]]] = {}
    hw_by_cat: Dict[str, Tuple[int, int]] = {}
    if lm3_db.is_file():
        lm = sqlite3.connect(f"file:{lm3_db.resolve()}?mode=ro", uri=True)
        try:
            sid_to_cat: Dict[int, str] = {}
            for sid, stem, w, h in lm.execute("SELECT specimen_id, image_stem, width, height FROM specimen").fetchall():
                cat_s = str(stem or "").strip()
                sid_to_cat[int(sid)] = cat_s
                hw_by_cat[cat_s] = (int(h or 1), int(w or 1))
                arch_by_cat[cat_s] = []
            for sid, cn, cf, x1, y1, x2, y2 in lm.execute(
                "SELECT specimen_id, cls_name, conf, x1, y1, x2, y2 FROM archival_detection WHERE COALESCE(suppressed,0)=0"
            ).fetchall():
                cat_s = sid_to_cat.get(int(sid))
                if cat_s is not None:
                    arch_by_cat[cat_s].append(((int(y1 or 0), int(x1 or 0), int(y2 or 0), int(x2 or 0)), str(cn or ""), float(cf or 0.0)))
        finally:
            lm.close()

    with get_db_connection(db_path) as conn:
        active_cats = [
            str(r[0])
            for r in conn.execute("SELECT catalogNumber FROM vouchers WHERE COALESCE(failure_reason, '') != 'NON_HERBARIUM_FIELD_PHOTO'").fetchall()
        ]

    tasks = [
        (cat, str(raw_dir), arch_by_cat.get(cat), hw_by_cat.get(cat))
        for cat in active_cats
    ]
    n_w = max(1, min(int(workers), len(tasks) or 1))
    logger.info("Screening %d active vouchers for non-herbarium / living field photos (%d workers)...", len(tasks), n_w)
    flagged: List[Dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=n_w, initializer=_init_w) as pool:
        for res in pool.map(_eval_one, tasks, chunksize=max(1, len(tasks) // (n_w * 4) or 1)):
            if res is not None:
                flagged.append(res)

    flagged.sort(key=lambda d: d["catalogNumber"])
    logger.info("Identified %d non-herbarium / living field photos.", len(flagged))
    if dry_run or not flagged:
        return flagged

    cat_ids = [d["catalogNumber"] for d in flagged]
    with get_db_connection(db_path) as conn:
        for d in flagged:
            m = d["metrics"]
            det_str = (
                f"Herbarium-voucher gate rejected non-herbarium image ({d['reason']}): "
                f"flat_paper={m.get('flat_paper_frac')}, vivid_green={m.get('vivid_green')}, "
                f"photo_frac={m.get('max_photo_area_frac')}, ruler={m.get('n_ruler')}, barcode={m.get('n_barcode')}, label={m.get('n_label')}"
            )
            conn.execute(
                "UPDATE vouchers SET qc_status='FAILED_QC', failure_reason='NON_HERBARIUM_FIELD_PHOTO', failure_details=? WHERE catalogNumber=?",
                (det_str, d["catalogNumber"]),
            )
        ph_q = ",".join("?" for _ in cat_ids)
        n_el = conn.execute(f"DELETE FROM extracted_leaves WHERE catalogNumber IN ({ph_q})", cat_ids).rowcount
        n_pi = conn.execute(f"DELETE FROM plant_individuals WHERE catalogNumber IN ({ph_q})", cat_ids).rowcount
        n_rp = conn.execute(f"DELETE FROM voucher_reproductive_phenology WHERE catalogNumber IN ({ph_q})", cat_ids).rowcount
        conn.commit()
        logger.info(
            "Quarantined %d vouchers in SQLite (removed %d extracted_leaves, %d plant_individuals, %d repro rows).",
            len(cat_ids), n_el, n_pi, n_rp,
        )

        # Synchronize CSV snapshots cleanly
        cv_p = tables_dir / "curated_vouchers.csv"
        if cv_p.is_file():
            df_cv = pd.read_sql_query("SELECT * FROM vouchers WHERE COALESCE(qc_status, '') != 'FAILED_QC' ORDER BY catalogNumber", conn)
            atomic_write_text(cv_p, df_cv.to_csv(index=False))
        el_p = tables_dir / "extracted_leaf_manifest.csv"
        if el_p.is_file():
            df_el = pd.read_sql_query("SELECT * FROM extracted_leaves ORDER BY catalogNumber, leaf_id", conn)
            atomic_write_text(el_p, df_el.to_csv(index=False))
        ph_p = tables_dir / "voucher_phenological_states.csv"
        if ph_p.is_file():
            df_ph = pd.read_csv(ph_p, dtype={"catalogNumber": str})
            df_ph = df_ph[~df_ph["catalogNumber"].isin(set(cat_ids))]
            atomic_write_text(ph_p, df_ph.to_csv(index=False))
    logger.info("Synchronized curated_vouchers.csv, extracted_leaf_manifest.csv, and voucher_phenological_states.csv.")
    return flagged


def main() -> None:
    ap = argparse.ArgumentParser(description="Quarantine non-herbarium / living field photos from SQLite & CSVs.")
    ap.add_argument("--db", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--lm3-db", type=Path, default=PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite")
    ap.add_argument("--raw-dir", type=Path, default=PROJECT_ROOT / "data" / "raw_vouchers")
    ap.add_argument("--tables-dir", type=Path, default=PROJECT_ROOT / "data" / "tables")
    ap.add_argument("--workers", "-j", type=int, default=resolve_max_workers(24))
    ap.add_argument("--dry-run", action="store_true", default=False)
    args = ap.parse_args()
    flagged = quarantine_non_herbarium_vouchers(args.db, args.lm3_db, args.raw_dir, args.tables_dir, args.workers, args.dry_run)
    for d in flagged:
        print(f"  QUARANTINED: {d['catalogNumber']:16s} | {d['reason']} | {d['metrics']}")


if __name__ == "__main__":
    main()
