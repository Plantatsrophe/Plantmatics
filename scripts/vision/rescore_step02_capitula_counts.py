#!/usr/bin/env python3
"""
Fast Step 02 GPU capitula-per-plant count rescorer (`rescore_step02_capitula_counts.py`).

Runs LeafMachine3 Stage 1 `LM3PlantDetector` (`yolo26x_det_1280` on GPU) across
`PASS` herbarium vouchers in `data/plantmatics.sqlite`, counts all single capitula
(`Bud = 6`, `Flower_ONE = 4`, `Seed_Fruit_ONE = 2`, including radial face-on heads)
plus deconvolved `Flower_MANY` / `Seed_Fruit_MANY` corymb clusters per
`(catalogNumber, plant_individual_id)`, updates `voucher_reproductive_phenology`,
and atomically refreshes `data/tables/voucher_reproductive_metrics.csv`.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import logging
import math
from pathlib import Path
import sqlite3
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_cpu_threads, resolve_gpu_batch_size  # noqa: E402
from scripts.core.db import get_db_connection  # noqa: E402
from scripts.vision.lm3_data_loader import LM3_REPRODUCTIVE_CLASS_IDS  # noqa: E402
from scripts.vision.lm3_inference_engines import LM3PlantDetector  # noqa: E402
from scripts.vision.step02_photometry_corymb_utils import estimate_corymb_cluster_head_count  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
logger = logging.getLogger("RescoreCapitulaCounts")


def _resolve_voucher_image(raw_path: Optional[str], cat: str, data_dir: Path) -> Optional[Path]:
    if raw_path:
        for cand in (Path(raw_path), PROJECT_ROOT / raw_path):
            if cand.is_file():
                return cand
    raw_dir = data_dir / "raw_vouchers"
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        cand = raw_dir / f"{cat}{ext}"
        if cand.is_file():
            return cand
    return None


def _query_vouchers(
    conn: sqlite3.Connection, taxa: Optional[Sequence[str]], fertile_only: bool, data_dir: Path,
) -> Tuple[List[Tuple[str, Path, Optional[float], bool]], Dict[str, List[Tuple[int, Optional[Tuple[float, float]]]]]]:
    where_parts = ["v.qc_status = 'PASS'"]
    params: List[Any] = []
    if taxa:
        clean_t = [t.strip() for t in taxa if t and t.strip()]
        if clean_t:
            where_parts.append(f"v.species_standardized IN ({', '.join('?' for _ in clean_t)})")
            params.extend(clean_t)
    if fertile_only:
        where_parts.append(
            "EXISTS (SELECT 1 FROM voucher_reproductive_phenology vrp "
            "WHERE vrp.catalogNumber = v.catalogNumber AND (COALESCE(vrp.capitula_count, 0) > 0 OR COALESCE(vrp.total_capitula, 0) > 0))"
        )
    rows = conn.execute(
        f"SELECT v.catalogNumber, v.image_path, v.pixels_per_mm, v.is_calibrated_mm FROM vouchers v WHERE {' AND '.join(where_parts)} ORDER BY v.catalogNumber;",
        params,
    ).fetchall()
    vouchers: List[Tuple[str, Path, Optional[float], bool]] = []
    cats: List[str] = []
    for cat_r, img_r, ppm_r, cal_r in rows:
        cat = str(cat_r).strip()
        img_p = _resolve_voucher_image(str(img_r) if img_r else None, cat, data_dir)
        if img_p is None:
            continue
        ppm = float(ppm_r) if (ppm_r is not None and np.isfinite(float(ppm_r)) and float(ppm_r) > 0) else None
        vouchers.append((cat, img_p, ppm, bool(cal_r)))
        cats.append(cat)

    pids_by_cat: Dict[str, List[Tuple[int, Optional[Tuple[float, float]]]]] = defaultdict(list)
    for i in range(0, len(cats), 500):
        chunk = cats[i : i + 500]
        ph = ", ".join("?" for _ in chunk)
        for cat_p, pid_p, crx, cry, rcx, rcy in conn.execute(
            f"SELECT catalogNumber, plant_individual_id, crown_x, crown_y, rosette_centroid_x, rosette_centroid_y "
            f"FROM plant_individuals WHERE catalogNumber IN ({ph}) ORDER BY catalogNumber, plant_individual_id;",
            chunk,
        ).fetchall():
            anc = (float(crx), float(cry)) if (crx is not None and cry is not None) else ((float(rcx), float(rcy)) if (rcx is not None and rcy is not None) else None)
            pids_by_cat[str(cat_p)].append((int(pid_p or 0), anc))
    return vouchers, pids_by_cat


def _count_for_items(
    items: List[Dict[str, Any]], ppm: Optional[float], is_cal: bool, sh: int, sw: int,
) -> Tuple[int, int]:
    singles = [it for it in items if int(it["class_id"]) in (2, 4, 6)]
    clusters = [it for it in items if int(it["class_id"]) in (3, 5)]
    extra, _ = estimate_corymb_cluster_head_count(
        clusters, singles, pixels_per_mm=ppm if is_cal else None, sheet_shape_hw=(sh, sw),
    )
    return len(singles) + int(extra), int(extra)


def _score_voucher_counts(
    cat: str, img_bgr: np.ndarray, dets: Sequence[Tuple[Tuple[int, int, int, int], float, int]],
    ppm: Optional[float], is_cal: bool, pid_anchors: Sequence[Tuple[int, Optional[Tuple[float, float]]]],
) -> List[Tuple[int, int, int, str, int]]:
    sh, sw = img_bgr.shape[:2]
    repro_dets = [(bb, sc, int(cid)) for bb, sc, cid in dets if int(cid) in LM3_REPRODUCTIVE_CLASS_IDS]
    pids = list(pid_anchors) if pid_anchors else [(0, None)]
    if not repro_dets:
        return [(0, 0, 0, cat, int(pid)) for pid, _ in pids]

    items_by_pid: Dict[int, List[Dict[str, Any]]] = {int(pid): [] for pid, _ in pids}
    all_items: List[Dict[str, Any]] = []
    multi_pid = len(pids) > 1
    for bbox, score, cid in repro_dets:
        ymin, xmin, ymax, xmax = [int(v) for v in bbox]
        y0, y1, x0, x1 = max(0, ymin), min(sh, max(0, ymax)), max(0, xmin), min(sw, max(0, xmax))
        crop_bgr = img_bgr[y0:y1, x0:x1] if int(cid) in (3, 5) else None
        cx, cy = 0.5 * float(x0 + x1), 0.5 * float(y0 + y1)
        assigned_pid = int(pids[0][0])
        if multi_pid:
            best_d = float("inf")
            for pid_cand, anc_cand in pids:
                if anc_cand is None:
                    continue
                d_c = math.hypot(cx - anc_cand[0], cy - anc_cand[1]) * (1.35 if cy > anc_cand[1] + 40.0 else 1.0)
                if d_c < best_d:
                    best_d, assigned_pid = d_c, int(pid_cand)
        it = {"bbox": (y0, x0, y1, x1), "center_xy": (cx, cy), "mask": None, "crop_bgr": crop_bgr, "score": score, "class_id": cid}
        items_by_pid.setdefault(assigned_pid, []).append(it)
        all_items.append(it)

    updates: List[Tuple[int, int, int, str, int]] = []
    seen = set()
    for pid, _ in pids:
        seen.add(int(pid))
        c_tot, c_ext = _count_for_items(items_by_pid.get(int(pid), []), ppm, is_cal, sh, sw)
        updates.append((c_tot, c_ext, c_tot, cat, int(pid)))
    if 0 not in seen and multi_pid:
        c0, e0 = _count_for_items(all_items, ppm, is_cal, sh, sw)
        updates.append((c0, e0, c0, cat, 0))
    return updates


def rescore_capitula_counts(
    db_path: Optional[Path] = None, data_dir: Optional[Path] = None, taxa: Optional[Sequence[str]] = None,
    device: str = "cuda", threads: Optional[int] = None, batch_size: Optional[int] = None,
    wave_size: int = 128, fertile_only: bool = True,
) -> int:
    eff_data = Path(data_dir) if data_dir is not None else (PROJECT_ROOT / "data")
    n_threads, eff_bs = resolve_cpu_threads(threads), resolve_gpu_batch_size(batch_size)
    conn = get_db_connection(db_path=db_path, init_schema=True)
    vouchers, pids_by_cat = _query_vouchers(conn, taxa=taxa, fertile_only=fertile_only, data_dir=eff_data)
    if not vouchers:
        conn.close()
        return 0

    detector = LM3PlantDetector(device=device, conf_thres=0.25, iou_thres=0.95)
    logger.info(f"Refreshing capitula_count per plant on {len(vouchers)} sheets (providers={detector.providers}, threads={n_threads}, batch={eff_bs})...")
    upd_sql = "UPDATE voucher_reproductive_phenology SET capitula_count = ?, corymb_head_count_est = ?, total_capitula = ? WHERE catalogNumber = ? AND plant_individual_id = ?;"

    def _load_item(vt: Tuple[str, Path, Optional[float], bool]) -> Tuple[str, Optional[np.ndarray], Optional[np.ndarray], Optional[float], bool]:
        cat_i, img_p, ppm_i, cal_i = vt
        img = cv2.imread(str(img_p))
        return (cat_i, img, detector.prepare_letterbox(img) if (img is not None and img.size) else None, ppm_i, cal_i)

    total_updated = 0
    with ThreadPoolExecutor(max_workers=max(2, min(n_threads, 32))) as pool:
        for w0 in range(0, len(vouchers), wave_size):
            wave = vouchers[w0 : w0 + wave_size]
            valid_w = [it for it in pool.map(_load_item, wave) if it[1] is not None]
            if not valid_w:
                continue
            det_batches = detector.predict_batch(
                [(img_i, cat_i, lb_i) for cat_i, img_i, lb_i, _, _ in valid_w],
                use_cache=False, max_batch_size=eff_bs, executor=pool,
            )
            nested = list(pool.map(
                lambda t: _score_voucher_counts(*t),
                [(cat_i, img_i, d_i, ppm_i, cal_i, pids_by_cat.get(cat_i, [])) for (cat_i, img_i, _, ppm_i, cal_i), d_i in zip(valid_w, det_batches)],
            ))
            with conn:
                conn.executemany(upd_sql, [u for sub in nested for u in sub])
            total_updated += len(valid_w)
            logger.info(f"Refreshed {min(w0 + wave_size, len(vouchers))} / {len(vouchers)} sheets...")

    repro_csv = eff_data / "tables" / "voucher_reproductive_metrics.csv"
    if repro_csv.parent.is_dir():
        cur = conn.execute(
            """
            SELECT vrp.catalogNumber, vrp.plant_individual_id, vrp.capitula_count, vrp.corymb_head_count_est,
                   vrp.involucre_height_px, vrp.involucre_width_px, vrp.involucre_height_mm, vrp.involucre_width_mm,
                   vrp.AR_inv, pi.plant_height_cm, pi.scape_to_basal_leaf_ratio, pi.is_bent_stem, vrp.radiate_head_fraction
            FROM voucher_reproductive_phenology vrp
            LEFT JOIN plant_individuals pi ON pi.catalogNumber = vrp.catalogNumber AND pi.plant_individual_id = vrp.plant_individual_id
            ORDER BY vrp.catalogNumber, vrp.plant_individual_id;
            """
        )
        tmp_p = repro_csv.with_suffix(".csv.tmp")
        with open(tmp_p, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow([d[0] for d in cur.description])
            w.writerows(cur.fetchall())
        tmp_p.replace(repro_csv)
    conn.close()
    logger.info(f"Completed capitula_count refresh on {total_updated} vouchers.")
    return total_updated


def main() -> None:
    ap = argparse.ArgumentParser(description="Refresh Step 02 capitula_count per plant in SQLite.")
    ap.add_argument("--db-path", type=Path, default=None)
    ap.add_argument("--data-dir", type=Path, default=PROJECT_ROOT / "data")
    ap.add_argument("--taxon", action="append", dest="taxa", default=None)
    ap.add_argument("--species-list", type=str, default="")
    ap.add_argument("--device", type=str, default="cuda")
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--gpu-batch-size", type=int, default=None)
    ap.add_argument("--wave-size", type=int, default=128)
    ap.add_argument("--all-pass", action="store_true", default=False)
    args = ap.parse_args()
    taxa_l = list(args.taxa or []) + ([s.strip() for s in args.species_list.split(",") if s.strip()] if args.species_list else [])
    rescore_capitula_counts(
        db_path=args.db_path, data_dir=args.data_dir, taxa=taxa_l or None, device=args.device,
        threads=args.threads, batch_size=args.gpu_batch_size, wave_size=args.wave_size, fertile_only=not args.all_pass,
    )


if __name__ == "__main__":
    main()

