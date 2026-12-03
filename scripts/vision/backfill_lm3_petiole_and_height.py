#!/usr/bin/env python3
"""
Fast zero-GPU CPU backfill reconciling native LeafMachine3 petiole & blade lengths
(`step02_lm3_petiole_reconcile.py`) and UNet++ geodesic stem heights
(`step02_geodesic_plant_height.py`) into `data/plantmatics.sqlite` (`extracted_leaves`,
`plant_individuals`) and `data/tables/extracted_leaf_manifest.csv`.
"""

from __future__ import annotations

import argparse
import json
import logging
import math
import sqlite3
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.core.db import get_db_connection
from scripts.core.io_utils import atomic_write_text
from scripts.vision.step02_geodesic_plant_height import compute_geodesic_plant_heights_on_sheet
from scripts.vision.step02_lm3_petiole_reconcile import (
    measure_petiole_polygon_arc_px,
    reconcile_lm3_native_petiole_and_blade,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("BackfillPetioleHeight")


def _fopt(v: Any) -> Optional[float]:
    if v is None:
        return None
    try:
        fv = float(v)
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def _load_lm3_sheet_index(lm3_db: Path, stem_json: Path) -> Dict[str, int]:
    stem_to_cat: Dict[str, str] = {}
    if stem_json.is_file():
        raw = json.loads(stem_json.read_text(encoding="utf-8"))
        for stem, info in raw.items():
            if isinstance(info, dict) and info.get("catalogNumber"):
                stem_to_cat[str(stem)] = str(info["catalogNumber"]).strip()
            elif isinstance(info, str):
                stem_to_cat[str(stem)] = info.strip()
    conn = sqlite3.connect(f"file:{lm3_db.resolve()}?mode=ro", uri=True)
    try:
        cat_to_sid: Dict[str, int] = {}
        for sid, stem in conn.execute("SELECT specimen_id, image_stem FROM specimen").fetchall():
            st = str(stem or "").strip()
            cat_to_sid[stem_to_cat.get(st, st)] = int(sid)
        return cat_to_sid
    finally:
        conn.close()


_WORKER_LM3: Optional[sqlite3.Connection] = None


def _init_worker(lm3_db_str: str) -> None:
    global _WORKER_LM3
    cv2.setNumThreads(1)
    _WORKER_LM3 = sqlite3.connect(f"file:{lm3_db_str}?mode=ro", uri=True)
    _WORKER_LM3.row_factory = sqlite3.Row


def _process_sheet_worker(task: Tuple[str, int, List[Dict[str, Any]], List[Dict[str, Any]], Optional[float], bool]) -> Dict[str, Any]:
    cat, sid, el_rows, pi_rows, px_mm, is_cal = task
    conn = _WORKER_LM3
    if conn is None:
        return {"cat": cat, "leaf_updates": [], "pi_updates": [], "stats": {}}

    srow = conn.execute("SELECT work_scale, original_width, original_height, width, height FROM specimen WHERE specimen_id = ?", (sid,)).fetchone()
    if srow is None:
        return {"cat": cat, "leaf_updates": [], "pi_updates": [], "stats": {}}
    ws = float(srow["work_scale"] or 1.0)
    if not math.isfinite(ws) or ws <= 0.0:
        ws = 1.0
    ow = int(srow["original_width"] or srow["width"] or 1)
    oh = int(srow["original_height"] or srow["height"] or 1)

    # 1. Reconcile native LM3 petiole & blade per leaf
    det_boxes: Dict[int, Tuple[float, float, float, float]] = {}
    root_dets: List[Tuple[Tuple[float, float, float, float], float]] = []
    fl_boxes: List[Tuple[float, float, float, float]] = []
    for pr in conn.execute(
        "SELECT detection_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE specimen_id = ? AND COALESCE(suppressed,0) = 0",
        (sid,),
    ).fetchall():
        did = int(pr["detection_id"])
        x1, y1, x2, y2 = float(pr["x1"] or 0), float(pr["y1"] or 0), float(pr["x2"] or 0), float(pr["y2"] or 0)
        det_boxes[did] = (x1, y1, x2, y2)
        cn = str(pr["cls_name"] or "")
        if cn == "Roots":
            root_dets.append(((x1 / ws, y1 / ws, x2 / ws, y2 / ws), float(pr["conf"] or 0.0)))
        elif cn in ("Flower_ONE", "Flower_MANY"):
            fl_boxes.append((x1 / ws, y1 / ws, x2 / ws, y2 / ws))

    pet_polys_by_det: Dict[int, List[str]] = {}
    leaf_segs: List[Dict[str, Any]] = []
    seen_det: set[int] = set()
    for sr in conn.execute(
        "SELECT leaf_id, detection_id, instance_index, cls_name, mask_data, bbox_x1, bbox_y1, bbox_x2, bbox_y2 "
        "FROM leaf_segmentation WHERE specimen_id = ? ORDER BY detection_id, instance_index, leaf_id",
        (sid,),
    ).fetchall():
        did, cn = int(sr["detection_id"]), str(sr["cls_name"] or "")
        if cn == "Petiole" and sr["mask_data"]:
            pet_polys_by_det.setdefault(did, []).append(str(sr["mask_data"]))
        elif cn == "Leaf" and did not in seen_det:
            seen_det.add(did)
            bx = det_boxes.get(did, (float(sr["bbox_x1"] or 0), float(sr["bbox_y1"] or 0), float(sr["bbox_x2"] or 0), float(sr["bbox_y2"] or 0)))
            leaf_segs.append({"lm3_lid": int(sr["leaf_id"]), "did": did, "inst_i": int(sr["instance_index"] or 0), "cx": 0.5 * (bx[0] + bx[2]) / ws, "cy": 0.5 * (bx[1] + bx[3]) / ws, "bbox_w": bx})

    pet_by_lid = {int(r["leaf_id"]): r for r in conn.execute("SELECT leaf_id, length_px, touches_leaf FROM leaf_petiole WHERE specimen_id = ?", (sid,)).fetchall()}
    morph_by_lid = {int(r["leaf_id"]): r for r in conn.execute("SELECT leaf_id, rotated_bbox_length FROM leaf_morphology WHERE specimen_id = ?", (sid,)).fetchall()}
    lmm_by_det = {(int(r["detection_id"]), int(r["instance_index"] or 0)): r for r in conn.execute("SELECT detection_id, instance_index, petiole_trace_length, lamina_tip_base_length FROM leaf_landmark_measurement WHERE specimen_id = ?", (sid,)).fetchall()}
    kpt_by_det: Dict[Tuple[int, int], Dict[str, Tuple[float, float, float]]] = {}
    for kr in conn.execute("SELECT detection_id, instance_index, kpt_name, x, y, conf FROM leaf_landmark WHERE specimen_id = ?", (sid,)).fetchall():
        if kr["x"] is not None and kr["y"] is not None:
            kpt_by_det.setdefault((int(kr["detection_id"]), int(kr["instance_index"] or 0)), {})[str(kr["kpt_name"])] = (float(kr["x"]), float(kr["y"]), float(kr["conf"] or 0.0))

    stats = {"n_leaves": 0, "n_slipped": 0, "n_clipped": 0, "n_geo_stems": 0}
    leaf_updates: List[Tuple[Any, ...]] = []
    updated_by_pid: Dict[int, List[Dict[str, Any]]] = {}

    for er in el_rows:
        lid_out, pid = int(er["leaf_id"]), int(er["plant_individual_id"] or 0)
        is_caul = str(er.get("leaf_zone") or "basal").strip().lower() == "cauline"
        bx1, by1, bx2, by2 = _fopt(er.get("bbox_x1")), _fopt(er.get("bbox_y1")), _fopt(er.get("bbox_x2")), _fopt(er.get("bbox_y2"))
        seg_m = None
        if leaf_segs:
            if bx1 is not None and by1 is not None and bx2 is not None and by2 is not None:
                ecx, ecy = 0.5 * (bx1 + bx2), 0.5 * (by1 + by2)
                seg_m = min(leaf_segs, key=lambda s: math.hypot(s["cx"] - ecx, s["cy"] - ecy))
            elif 1 <= lid_out <= len(leaf_segs):
                seg_m = leaf_segs[lid_out - 1]
        if seg_m is None:
            continue

        did, lm3_lid, inst_i = seg_m["did"], seg_m["lm3_lid"], seg_m["inst_i"]
        p_r, m_r = pet_by_lid.get(lm3_lid), morph_by_lid.get(lm3_lid)
        lmm_r = lmm_by_det.get((did, inst_i)) or lmm_by_det.get((did, 0))
        kps_w = kpt_by_det.get((did, inst_i)) or kpt_by_det.get((did, 0)) or {}
        p7 = [(kps_w[k][0] / ws, kps_w[k][1] / ws) for k in ("lamina_base", "petiole_0", "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_tip") if k in kps_w and kps_w[k][2] >= 0.25]
        pose7_px = float(sum(math.hypot(p7[i + 1][0] - p7[i][0], p7[i + 1][1] - p7[i][1]) for i in range(len(p7) - 1))) if len(p7) >= 2 else None
        pt_kp = kps_w.get("petiole_tip") or kps_w.get("lamina_base")
        pt_work = (pt_kp[0], pt_kp[1]) if (pt_kp is not None and pt_kp[2] >= 0.25) else None
        pet_poly_px = measure_petiole_polygon_arc_px(pet_polys_by_det.get(did, []), work_scale=ws)
        span_px = (_fopt(m_r["rotated_bbox_length"]) / ws) if (m_r is not None and _fopt(m_r["rotated_bbox_length"])) else _fopt(er.get("blade_length_px"))

        rec = reconcile_lm3_native_petiole_and_blade(
            lp_len_work=_fopt(p_r["length_px"]) if p_r is not None else None,
            lp_touches_leaf=int(p_r["touches_leaf"]) if (p_r is not None and p_r["touches_leaf"] is not None) else 1,
            lm_pet_trace_work=_fopt(lmm_r["petiole_trace_length"]) if lmm_r is not None else None,
            lm_blade_len_work=_fopt(lmm_r["lamina_tip_base_length"]) if lmm_r is not None else None,
            pose7_px_native=pose7_px,
            pet_poly_px_native=pet_poly_px,
            leaf_mask_span_px_native=span_px,
            det_bbox_work=seg_m["bbox_w"],
            pet_tip_work=pt_work,
            work_scale=ws,
            is_cauline=is_caul,
        )
        pet_px = rec["petiole_length_px"]
        bl_px = rec["blade_length_px"] or _fopt(er.get("blade_length_px"))
        if is_caul and pet_px is not None and not rec["has_native_petiole_mask"] and bl_px and (pet_px / bl_px) < 0.12:
            pet_px = 0.0
        elif not is_caul and pet_px is not None and pet_px <= 0.0:
            pet_px = None

        cal_ok = bool(is_cal and px_mm and px_mm > 0.0)
        pet_mm = round(pet_px / px_mm, 3) if (pet_px is not None and cal_ok and px_mm) else None
        bl_mm = round(bl_px / px_mm, 3) if (bl_px is not None and cal_ok and px_mm) else None
        pbr = round(pet_px / bl_px, 4) if (pet_px is not None and bl_px and bl_px > 0.0) else None

        stats["n_leaves"] += 1
        if rec["slipped_base_recovered"]:
            stats["n_slipped"] += 1
        if rec["is_petiole_border_clipped"]:
            stats["n_clipped"] += 1
        leaf_updates.append((pet_px, pet_mm, bl_px, bl_mm, pbr, cat, lid_out))
        updated_by_pid.setdefault(pid, []).append({
            "is_caul": is_caul, "efa_ok": int(er.get("efa_qc_pass") or 0) == 1,
            "pet_px": pet_px, "pet_mm": pet_mm, "bl_px": bl_px, "bl_mm": bl_mm, "pbr": pbr,
        })

    # 2. Compute UNet++ geodesic stem heights for rooted flowering stems
    sm_row = conn.execute("SELECT mask_path FROM specimen_mask WHERE specimen_id = ?", (sid,)).fetchone()
    geo_stems: List[Dict[str, Any]] = []
    if sm_row is not None and sm_row["mask_path"] and Path(str(sm_row["mask_path"])).is_file() and root_dets and fl_boxes:
        sm = cv2.imread(str(sm_row["mask_path"]), cv2.IMREAD_GRAYSCALE)
        if sm is not None and sm.size > 0:
            if sm.shape[:2] != (oh, ow):
                sm = cv2.resize(sm, (ow, oh), interpolation=cv2.INTER_NEAREST)
            geo_stems = compute_geodesic_plant_heights_on_sheet(
                sm, root_dets, fl_boxes, pixels_per_mm=px_mm, is_calibrated_mm=is_cal, boxes_are_yxyx=False,
            )
    stats["n_geo_stems"] = len(geo_stems)

    def _p75(vals: List[Optional[float]], dec: int) -> Optional[float]:
        fin = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
        return round(float(np.percentile(fin, 75)), dec) if fin else None

    pi_updates: List[Tuple[Any, ...]] = []
    for pr in pi_rows:
        pid = int(pr["plant_individual_id"] or 0)
        pool_all = updated_by_pid.get(pid, [])
        pool_bas_ok = [x for x in pool_all if not x["is_caul"] and x["efa_ok"]]
        pool_bas = [x for x in pool_all if not x["is_caul"]]
        pool = pool_bas_ok or pool_bas or pool_all
        pet_px_p75 = _p75([x["pet_px"] for x in pool], 4)
        pet_mm_p75 = _p75([x["pet_mm"] for x in pool], 3)
        bl_px_p75 = _p75([x["bl_px"] for x in pool], 4)
        bl_mm_p75 = _p75([x["bl_mm"] for x in pool], 3)
        pbr_p75 = _p75([x["pbr"] for x in pool], 4)

        ht_px, ht_mm, ht_cm, is_bent, sbr = None, None, None, 0, None
        if geo_stems:
            cx_r, cy_r = _fopt(pr.get("rosette_centroid_x")) or _fopt(pr.get("crown_x")), _fopt(pr.get("rosette_centroid_y")) or _fopt(pr.get("crown_y"))
            best_g = min(geo_stems, key=lambda g: math.hypot(g["root_anchor_xy"][0] - cx_r, g["root_anchor_xy"][1] - cy_r)) if (cx_r is not None and cy_r is not None) else geo_stems[0]
            ht_px = float(best_g["plant_height_px"])
            ht_mm = float(best_g["plant_height_mm"]) if math.isfinite(float(best_g["plant_height_mm"])) else None
            ht_cm = float(best_g["plant_height_cm"]) if math.isfinite(float(best_g["plant_height_cm"])) else None
            is_bent = 1 if best_g["is_bent_stem"] else 0
            if pet_px_p75 and bl_px_p75 and pet_px_p75 > 0.0 and (pet_px_p75 + bl_px_p75) > 1e-6:
                sbr = round(ht_px / (pet_px_p75 + bl_px_p75), 4)
        pi_updates.append((pet_px_p75, pet_mm_p75, bl_px_p75, bl_mm_p75, pbr_p75, ht_px, ht_mm, ht_cm, is_bent, sbr, cat, pid))
    return {"cat": cat, "leaf_updates": leaf_updates, "pi_updates": pi_updates, "stats": stats}


def run_backfill(db_path: Path, lm3_db: Path, stem_json: Path, manifest_csv: Path, workers: int) -> None:
    cat_to_sid = _load_lm3_sheet_index(lm3_db, stem_json)
    logger.info("Indexed %d LM3 specimens from %s", len(cat_to_sid), lm3_db)

    with get_db_connection(db_path) as conn:
        v_meta = {
            str(r[0]): (_fopt(r[1]), int(r[2] or 0) == 1)
            for r in conn.execute("SELECT catalogNumber, pixels_per_mm, is_calibrated_mm FROM vouchers").fetchall()
        }
        el_by_cat: Dict[str, List[Dict[str, Any]]] = {}
        for r in conn.execute(
            "SELECT catalogNumber, plant_individual_id, leaf_id, leaf_zone, efa_qc_pass, blade_length_px, bbox_x1, bbox_y1, bbox_x2, bbox_y2 FROM extracted_leaves"
        ).fetchall():
            el_by_cat.setdefault(str(r[0]), []).append({
                "plant_individual_id": r[1], "leaf_id": r[2], "leaf_zone": r[3], "efa_qc_pass": r[4],
                "blade_length_px": r[5], "bbox_x1": r[6], "bbox_y1": r[7], "bbox_x2": r[8], "bbox_y2": r[9],
            })
        pi_by_cat: Dict[str, List[Dict[str, Any]]] = {}
        for r in conn.execute("SELECT catalogNumber, plant_individual_id, crown_x, crown_y, rosette_centroid_x, rosette_centroid_y FROM plant_individuals").fetchall():
            pi_by_cat.setdefault(str(r[0]), []).append({
                "plant_individual_id": r[1], "crown_x": r[2], "crown_y": r[3], "rosette_centroid_x": r[4], "rosette_centroid_y": r[5],
            })

    tasks = []
    all_cats = sorted(set(el_by_cat.keys()) | set(pi_by_cat.keys()))
    for cat in all_cats:
        sid = cat_to_sid.get(cat)
        if sid is None:
            continue
        px_mm, is_cal = v_meta.get(cat, (None, False))
        tasks.append((cat, sid, el_by_cat.get(cat, []), pi_by_cat.get(cat, []), px_mm, is_cal))

    n_w = max(1, min(int(workers), len(tasks) or 1))
    logger.info("Reconciling LM3 petioles & UNet++ geodesic plant heights across %d vouchers (%d workers)...", len(tasks), n_w)
    leaf_upd_all: List[Tuple[Any, ...]] = []
    pi_upd_all: List[Tuple[Any, ...]] = []
    tot = {"n_leaves": 0, "n_slipped": 0, "n_clipped": 0, "n_geo_stems": 0, "n_sheets_geo": 0}
    with ProcessPoolExecutor(max_workers=n_w, initializer=_init_worker, initargs=(str(lm3_db.resolve()),)) as pool:
        for res in pool.map(_process_sheet_worker, tasks, chunksize=max(1, len(tasks) // (n_w * 4) or 1)):
            leaf_upd_all.extend(res["leaf_updates"])
            pi_upd_all.extend(res["pi_updates"])
            st = res["stats"]
            for k in ("n_leaves", "n_slipped", "n_clipped", "n_geo_stems"):
                tot[k] += int(st.get(k, 0))
            if int(st.get("n_geo_stems", 0)) > 0:
                tot["n_sheets_geo"] += 1

    with get_db_connection(db_path) as conn:
        conn.executemany(
            "UPDATE extracted_leaves SET petiole_length_px=?, petiole_length_mm=?, blade_length_px=?, blade_length_mm=?, petiole_to_blade_ratio=? "
            "WHERE catalogNumber=? AND leaf_id=?",
            leaf_upd_all,
        )
        conn.executemany(
            "UPDATE plant_individuals SET petiole_length_px=?, petiole_length_mm=?, blade_length_px=?, blade_length_mm=?, petiole_to_blade_ratio=?, "
            "plant_height_px=?, plant_height_mm=?, plant_height_cm=?, is_bent_stem=?, scape_to_basal_leaf_ratio=? "
            "WHERE catalogNumber=? AND plant_individual_id=?",
            pi_upd_all,
        )
        conn.commit()
        if manifest_csv.is_file():
            df_el = pd.read_sql_query("SELECT * FROM extracted_leaves ORDER BY catalogNumber, leaf_id", conn)
            atomic_write_text(manifest_csv, df_el.to_csv(index=False))

    logger.info(
        "Backfill complete: %d leaves updated (slipped_base_recovered=%d, border_clipped_masked=%d); %d plant_individuals updated (%d rooted geodesic stems across %d sheets).",
        tot["n_leaves"], tot["n_slipped"], tot["n_clipped"], len(pi_upd_all), tot["n_geo_stems"], tot["n_sheets_geo"],
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Backfill reconciled LM3 petioles & UNet++ geodesic plant heights.")
    ap.add_argument("--db", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--lm3-db", type=Path, default=PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite")
    ap.add_argument("--stem-json", type=Path, default=PROJECT_ROOT / "data" / "lm3_project" / "stem_to_catalog.json")
    ap.add_argument("--manifest", type=Path, default=PROJECT_ROOT / "data" / "tables" / "extracted_leaf_manifest.csv")
    ap.add_argument("--workers", "-j", type=int, default=resolve_max_workers(24))
    args = ap.parse_args()
    run_backfill(args.db, args.lm3_db, args.stem_json, args.manifest, args.workers)


if __name__ == "__main__":
    main()
