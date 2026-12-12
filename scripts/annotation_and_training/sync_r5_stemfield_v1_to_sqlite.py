#!/usr/bin/env python3
"""
Atomic SQLite + CSV Backfill for Priority 1 (`plant_detector` R5 `r5_soup_5050`)
and Priority 2 (`PackeraStemFieldNet` v1 + Stage 2 `BaseCls`).

Reads `corpus_r5_stemfield_v1_cache.jsonl` and updates:
  - `plant_individuals`: separated per-ramet `plant_height_px/mm/cm`,
    `is_bent_stem`, `scape_to_basal_leaf_ratio` (strictly quarantining
    `stem_cut` heights to NULL), plus R5 `root_spread_ar`, `stolon_bridge_score`,
    and `root_crown_width_mm`.
  - `voucher_reproductive_phenology`: clean R5 `capitula_count`,
    `corymb_head_count_est`, `corymb_span_mm`, `corymb_flatness_ratio`, and
    `corymb_peduncle_spacing_mm` while preserving 100% of Model A v2 and
    Model B involucre/ray/phyllary/phenology columns.
  - `extracted_leaves`: bent-stem cauline zoning rescue (`dist_from_crown_norm`,
    `leaf_zone`, `leaf_zone_confidence`) along predicted `PackeraStemFieldNet`
    polylines.
  - Synchronizes `voucher_reproductive_metrics.csv`,
    `voucher_phenological_states.csv`, and `extracted_leaf_manifest.csv`.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import sqlite3
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.run_gpu_corpus_r5_stemfield_v1 import DEFAULT_CACHE, DEFAULT_DB
from scripts.core.io_utils import atomic_write_text
from scripts.vision.step02_botanical_extractors import extract_root_habit_and_corymb_geometry
from scripts.vision.step02_photometry_corymb_utils import estimate_corymb_cluster_head_count
from scripts.vision.step02_stem_field_sidecar import apply_stem_field_to_ramets_and_zones

EASTERN_NA_15: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolium",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)


def _fin_or_none(v: Any) -> Optional[float]:
    if v is None:
        return None
    try:
        fv = float(v)
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def _backup_sqlite(src: Path, dst: Path) -> None:
    t0 = time.time()
    src_c = sqlite3.connect(str(src), timeout=30.0)
    dst_c = sqlite3.connect(str(dst))
    try:
        src_c.backup(dst_c)
    finally:
        dst_c.close()
        src_c.close()
    print(f"[Backup] Online SQLite backup -> {dst} ({time.time() - t0:.1f}s)", flush=True)


def run_sync(args: argparse.Namespace) -> None:
    t0 = time.time()
    cache: Dict[str, Dict[str, Any]] = {}
    with args.cache_jsonl.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            cache[str(rec["catalogNumber"])] = rec
    print(f"[Sync] Loaded {len(cache)} cached R5+StemFieldNet voucher predictions.", flush=True)
    if not cache:
        return

    if not args.dry_run and not args.no_backup:
        bak = args.db_path.with_suffix(".sqlite.pre_r5_stemfield_bak")
        if not bak.exists():
            _backup_sqlite(args.db_path, bak)

    conn = sqlite3.connect(str(args.db_path), timeout=60.0)
    try:
        sp_map = dict(conn.execute("SELECT catalogNumber, species_standardized FROM vouchers").fetchall())
        pi_df = pd.read_sql_query(
            """
            SELECT catalogNumber, plant_individual_id, crown_x, crown_y,
                   petiole_length_px, blade_length_px, plant_height_px, plant_height_mm,
                   plant_height_cm, is_bent_stem, scape_to_basal_leaf_ratio,
                   root_spread_ar, stolon_bridge_score, root_crown_width_mm
            FROM plant_individuals
            """,
            conn,
        )
        vrp_df = pd.read_sql_query(
            """
            SELECT catalogNumber, plant_individual_id, capitula_count, corymb_head_count_est,
                   corymb_span_mm, corymb_flatness_ratio, corymb_peduncle_spacing_mm
            FROM voucher_reproductive_phenology
            """,
            conn,
        )
        el_df = pd.read_sql_query(
            """
            SELECT catalogNumber, plant_individual_id, leaf_id, leaf_zone, leaf_zone_confidence,
                   dist_from_crown_norm, bbox_x1, bbox_y1, bbox_x2, bbox_y2, petiole_length_px
            FROM extracted_leaves
            """,
            conn,
        )

        # Group rows cleanly in memory (zero hot iterrows!)
        pi_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
        for r in pi_df.to_dict("records"):
            pi_by_cat[str(r["catalogNumber"])].append(r)
        vrp_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
        for r in vrp_df.to_dict("records"):
            vrp_by_cat[str(r["catalogNumber"])].append(r)
        el_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
        for r in el_df.to_dict("records"):
            el_by_cat[str(r["catalogNumber"])].append(r)

        pi_updates: List[Tuple[Any, ...]] = []
        vrp_updates: List[Tuple[Any, ...]] = []
        el_updates: List[Tuple[Any, ...]] = []

        # Track before/after diagnostics across Eastern NA 15
        stats_rows: List[Dict[str, Any]] = []
        n_cut_quarantined = 0
        n_cauline_rescued = 0
        n_stems_applied = 0

        for cat, pred in cache.items():
            pi_rows = pi_by_cat.get(cat)
            if not pi_rows:
                continue
            oh, ow = int(pred["oh"]), int(pred["ow"])
            ppm = _fin_or_none(pred.get("pixels_per_mm"))
            is_cal = bool(pred.get("is_calibrated_mm") and ppm is not None and ppm > 0.0)

            # Parse R5 detections into native sheet pixel yxyx boxes
            r5_roots_yxyx: List[Tuple[int, int, int, int]] = []
            r5_caps: List[Dict[str, Any]] = []
            for d in pred.get("r5_dets") or ():
                xn1, yn1, xn2, yn2, cf, cid = float(d[0]), float(d[1]), float(d[2]), float(d[3]), float(d[4]), int(d[5])
                y1, x1, y2, x2 = int(round(yn1 * oh)), int(round(xn1 * ow)), int(round(yn2 * oh)), int(round(xn2 * ow))
                if cid == 7:
                    r5_roots_yxyx.append((y1, x1, y2, x2))
                elif cid in (2, 3, 4, 5, 6):
                    r5_caps.append({
                        "bbox": (y1, x1, y2, x2),
                        "center_xy": (0.5 * (x1 + x2), 0.5 * (y1 + y2)),
                        "class_id": cid,
                        "score": cf,
                    })

            # Prepare per-ramet structures matching Step 02 production contract
            by_plant_pet: Dict[int, Dict[str, Any]] = {}
            crowns_by_pid: Dict[int, Tuple[float, float]] = {}
            old_ht_by_pid: Dict[int, Optional[float]] = {}
            for r in pi_rows:
                pid = int(r["plant_individual_id"])
                old_ht_by_pid[pid] = _fin_or_none(r.get("plant_height_cm"))
                by_plant_pet[pid] = {
                    "petiole_length_px": _fin_or_none(r.get("petiole_length_px")),
                    "blade_length_px": _fin_or_none(r.get("blade_length_px")),
                    "plant_height_px": _fin_or_none(r.get("plant_height_px")),
                    "plant_height_mm": _fin_or_none(r.get("plant_height_mm")),
                    "plant_height_cm": _fin_or_none(r.get("plant_height_cm")),
                    "is_bent_stem": bool(int(r.get("is_bent_stem") or 0) == 1),
                    "scape_to_basal_leaf_ratio": _fin_or_none(r.get("scape_to_basal_leaf_ratio")),
                }
                cx, cy = _fin_or_none(r.get("crown_x")), _fin_or_none(r.get("crown_y"))
                if cx is not None and cy is not None:
                    crowns_by_pid[pid] = (cx, cy)

            # Build pose_inputs & leaf_zones for bent-stem cauline zoning rescue
            leaf_zones: Dict[int, Dict[str, Any]] = {}
            pose_inputs: List[Dict[str, Any]] = []
            orig_zones: Dict[int, Tuple[str, Optional[float]]] = {}
            for lr in el_by_cat.get(cat) or ():
                lid = int(lr["leaf_id"])
                lz0 = str(lr.get("leaf_zone") or "basal")
                d0 = _fin_or_none(lr.get("dist_from_crown_norm"))
                orig_zones[lid] = (lz0, d0)
                leaf_zones[lid] = {
                    "leaf_zone": lz0,
                    "dist_from_crown_norm": d0 if d0 is not None else float("nan"),
                    "leaf_zone_confidence": _fin_or_none(lr.get("leaf_zone_confidence")) or 0.5,
                }
                bx1, by1, bx2, by2 = _fin_or_none(lr.get("bbox_x1")), _fin_or_none(lr.get("bbox_y1")), _fin_or_none(lr.get("bbox_x2")), _fin_or_none(lr.get("bbox_y2"))
                if bx1 is not None and by1 is not None and bx2 is not None and by2 is not None:
                    pet_px = _fin_or_none(lr.get("petiole_length_px"))
                    pose_inputs.append({
                        "leaf_id": lid,
                        "plant_individual_id": int(lr["plant_individual_id"]),
                        "p_base_sheet": (0.5 * (bx1 + bx2), by2),
                        "has_petiole_mask": bool(pet_px is not None and pet_px > 5.0),
                    })

            # Apply PackeraStemFieldNet v1 + BaseCls predictions
            stems_raw = pred.get("stems") or []
            repro_summary: Dict[str, Any] = {}
            if stems_raw:
                n_stems_applied += 1
                stems_conv = []
                for s in stems_raw:
                    stems_conv.append({
                        **s,
                        "path_xy": np.asarray(s["path_xy"], dtype=np.float64),
                        "base_xy": tuple(s["base_xy"]),
                        "apex_xy": tuple(s["apex_xy"]),
                        "plant_height_mm": float("nan") if s["plant_height_mm"] is None else float(s["plant_height_mm"]),
                        "plant_height_cm": float("nan") if s["plant_height_cm"] is None else float(s["plant_height_cm"]),
                    })
                apply_stem_field_to_ramets_and_zones(
                    stems_conv, by_plant_pet, crowns_by_pid, repro_summary,
                    leaf_zones=leaf_zones, pose_inputs=pose_inputs,
                    pixels_per_mm=ppm, is_calibrated_mm=is_cal, sheet_hw=(oh, ow),
                )
                for s in stems_raw:
                    if bool(s.get("is_cut_stem", False)):
                        n_cut_quarantined += 1
            elif not r5_caps:
                # Truly sterile rosette (0 stems & 0 R5 floral heads): clear any legacy spurious height
                for pid in by_plant_pet:
                    by_plant_pet[pid]["plant_height_px"] = None
                    by_plant_pet[pid]["plant_height_mm"] = None
                    by_plant_pet[pid]["plant_height_cm"] = None
                    by_plant_pet[pid]["scape_to_basal_leaf_ratio"] = None
                    by_plant_pet[pid]["is_bent_stem"] = False

            # Check rescued cauline leaves
            for lid, lz_new in leaf_zones.items():
                lz_old, d_old = orig_zones[lid]
                d_new = _fin_or_none(lz_new.get("dist_from_crown_norm"))
                if lz_new["leaf_zone"] != lz_old or (d_new is not None and (d_old is None or abs(d_new - d_old) > 0.02)):
                    if lz_new["leaf_zone"] == "cauline" and lz_old != "cauline":
                        n_cauline_rescued += 1
                    el_updates.append((
                        str(lz_new["leaf_zone"]),
                        _fin_or_none(lz_new.get("leaf_zone_confidence")),
                        d_new,
                        cat,
                        lid,
                    ))

            # R5 corymb / capitula + root geometry per plant individual
            pids = sorted(by_plant_pet.keys())
            n_shoots = max(1, len(pids))
            for pid in pids:
                if len(pids) > 1 and crowns_by_pid:
                    c_sub = [
                        it for it in r5_caps
                        if min(
                            crowns_by_pid,
                            key=lambda k: (it["center_xy"][0] - crowns_by_pid[k][0]) ** 2 + (it["center_xy"][1] - crowns_by_pid[k][1]) ** 2,
                        ) == pid
                    ]
                    r_sub = [
                        b for b in r5_roots_yxyx
                        if min(
                            crowns_by_pid,
                            key=lambda k: (0.5 * (b[1] + b[3]) - crowns_by_pid[k][0]) ** 2 + (0.5 * (b[0] + b[2]) - crowns_by_pid[k][1]) ** 2,
                        ) == pid
                    ]
                else:
                    c_sub, r_sub = r5_caps, r5_roots_yxyx

                singles = [it for it in c_sub if int(it["class_id"]) in (2, 4, 6)]
                clusters = [it for it in c_sub if int(it["class_id"]) in (3, 5)]
                extra_h, _ = estimate_corymb_cluster_head_count(
                    clusters, singles, pixels_per_mm=(ppm if is_cal else None), sheet_shape_hw=(oh, ow),
                )
                cap_cnt = int(len(singles) + extra_h)
                fl_boxes = [it["bbox"] for it in c_sub]
                rh = extract_root_habit_and_corymb_geometry(
                    r_sub, fl_boxes, crowns_by_pid.get(pid), ppm, is_cal, n_rosette_shoots=n_shoots,
                )

                ps = by_plant_pet[pid]
                pi_updates.append((
                    _fin_or_none(ps.get("plant_height_px")),
                    _fin_or_none(ps.get("plant_height_mm")),
                    _fin_or_none(ps.get("plant_height_cm")),
                    1 if bool(ps.get("is_bent_stem", False)) else 0,
                    _fin_or_none(ps.get("scape_to_basal_leaf_ratio")),
                    _fin_or_none(rh.get("root_spread_ar")),
                    _fin_or_none(rh.get("stolon_bridge_score")),
                    _fin_or_none(rh.get("root_crown_width_mm")),
                    cat,
                    pid,
                ))
                vrp_updates.append((
                    cap_cnt,
                    int(extra_h),
                    _fin_or_none(rh.get("corymb_span_mm")),
                    _fin_or_none(rh.get("corymb_flatness_ratio")),
                    _fin_or_none(rh.get("corymb_peduncle_spacing_mm")),
                    cat,
                    pid,
                ))

                old_cap = next((r.get("capitula_count") for r in vrp_by_cat.get(cat, ()) if int(r["plant_individual_id"]) == pid), None)
                stats_rows.append({
                    "species": str(sp_map.get(cat) or pred.get("species") or ""),
                    "old_ht": old_ht_by_pid.get(pid),
                    "new_ht": _fin_or_none(ps.get("plant_height_cm")),
                    "old_cap": _fin_or_none(old_cap),
                    "new_cap": float(cap_cnt),
                })

        # Build Before vs After 15-species summary report
        sdf = pd.DataFrame(stats_rows)
        lines = [
            f"=== R5 + PackeraStemFieldNet v1 + BaseCls BACKFILL SUMMARY (dry_run={args.dry_run}) ===",
            f"Vouchers cached: {len(cache)} | Stems applied: {n_stems_applied} | Cut stems quarantined: {n_cut_quarantined} | Folded cauline rescued: {n_cauline_rescued}",
            f"DB updates prepared: plant_individuals={len(pi_updates)}, voucher_reproductive_phenology={len(vrp_updates)}, extracted_leaves={len(el_updates)}",
            "",
            f"{'Species':25s} | {'N_oldHt':>7s} | {'OldMed':>6s} | {'N_newHt':>7s} | {'NewMed':>6s} | {'OldCap':>6s} | {'NewCap':>6s}",
            "-" * 82,
        ]
        if not sdf.empty:
            for sp in EASTERN_NA_15:
                sub = sdf[sdf["species"] == sp]
                oh_v = sub["old_ht"].dropna()
                nh_v = sub["new_ht"].dropna()
                oc_v = sub["old_cap"].dropna()
                nc_v = sub["new_cap"].dropna()
                lines.append(
                    f"{sp:25s} | {len(oh_v):7d} | {(oh_v.median() if len(oh_v) else float('nan')):6.1f} | "
                    f"{len(nh_v):7d} | {(nh_v.median() if len(nh_v) else float('nan')):6.1f} | "
                    f"{(oc_v.median() if len(oc_v) else float('nan')):6.1f} | {(nc_v.median() if len(nc_v) else float('nan')):6.1f}"
                )
        report_txt = "\n".join(lines) + "\n"
        print(report_txt, flush=True)
        atomic_write_text(args.report_out, report_txt)

        if args.dry_run:
            print("[Sync] Dry-run finished — zero SQLite/CSV changes written.", flush=True)
            return

        with conn:
            conn.executemany(
                """
                UPDATE plant_individuals
                SET plant_height_px = ?, plant_height_mm = ?, plant_height_cm = ?,
                    is_bent_stem = ?, scape_to_basal_leaf_ratio = ?,
                    root_spread_ar = COALESCE(?, root_spread_ar),
                    stolon_bridge_score = COALESCE(?, stolon_bridge_score),
                    root_crown_width_mm = COALESCE(?, root_crown_width_mm)
                WHERE catalogNumber = ? AND plant_individual_id = ?;
                """,
                pi_updates,
            )
            conn.executemany(
                """
                UPDATE voucher_reproductive_phenology
                SET capitula_count = ?, corymb_head_count_est = ?,
                    corymb_span_mm = ?, corymb_flatness_ratio = ?, corymb_peduncle_spacing_mm = ?
                WHERE catalogNumber = ? AND plant_individual_id = ?;
                """,
                vrp_updates,
            )
            if el_updates:
                conn.executemany(
                    """
                    UPDATE extracted_leaves
                    SET leaf_zone = ?, leaf_zone_confidence = COALESCE(?, leaf_zone_confidence),
                        dist_from_crown_norm = COALESCE(?, dist_from_crown_norm)
                    WHERE catalogNumber = ? AND leaf_id = ?;
                    """,
                    el_updates,
                )
        print(f"[Sync] Committed atomic SQLite updates in {time.time() - t0:.1f}s.", flush=True)

        # Synchronize canonical CSV bridges from SQLite
        tables_dir = args.data_dir / "tables"
        ph_df = pd.read_sql_query(
            """
            SELECT catalogNumber, plant_individual_id, total_capitula, n_anthesis, n_fruiting, n_bud,
                   n_senescent, voucher_phenological_state, is_verified_anthesis,
                   reproductive_stage_confidence, dominant_pappus_ratio, radiate_head_fraction
            FROM voucher_reproductive_phenology
            ORDER BY catalogNumber, plant_individual_id
            """,
            conn,
        )
        atomic_write_text(tables_dir / "voucher_phenological_states.csv", ph_df.to_csv(index=False))

        rm_df = pd.read_sql_query(
            """
            SELECT r.catalogNumber, r.plant_individual_id, r.capitula_count, r.corymb_head_count_est,
                   r.involucre_height_px, r.involucre_width_px, r.involucre_height_mm, r.involucre_width_mm,
                   r.AR_inv, pi.plant_height_cm, pi.scape_to_basal_leaf_ratio, pi.is_bent_stem,
                   r.radiate_head_fraction, r.ray_corona_protrusion,
                   r.phyllary_tip_melanism_l, r.phyllary_tip_melanism_a,
                   r.corymb_span_mm, r.corymb_flatness_ratio, r.corymb_peduncle_spacing_mm
            FROM voucher_reproductive_phenology r
            LEFT JOIN plant_individuals pi
              ON r.catalogNumber = pi.catalogNumber AND r.plant_individual_id = pi.plant_individual_id
            ORDER BY r.catalogNumber, r.plant_individual_id
            """,
            conn,
        )
        atomic_write_text(tables_dir / "voucher_reproductive_metrics.csv", rm_df.to_csv(index=False))

        man_p = tables_dir / "extracted_leaf_manifest.csv"
        if man_p.is_file() and el_updates:
            mdf = pd.read_csv(man_p, low_memory=False)
            upd_map = {(c, int(lid)): (lz, lc, dc) for lz, lc, dc, c, lid in el_updates}
            keys = list(zip(mdf["catalogNumber"].astype(str), mdf["leaf_id"].astype(int)))
            for idx_r, k in enumerate(keys):
                if k in upd_map:
                    lz, lc, dc = upd_map[k]
                    mdf.at[idx_r, "leaf_zone"] = lz
                    if lc is not None and "leaf_zone_confidence" in mdf.columns:
                        mdf.at[idx_r, "leaf_zone_confidence"] = lc
                    if dc is not None and "dist_from_crown_norm" in mdf.columns:
                        mdf.at[idx_r, "dist_from_crown_norm"] = dc
            atomic_write_text(man_p, mdf.to_csv(index=False))
        print(f"[Sync] Synchronized canonical CSV bridges cleanly in {time.time() - t0:.1f}s total.", flush=True)
    finally:
        conn.close()


def main() -> None:
    ap = argparse.ArgumentParser(description="Atomically backfill R5 + PackeraStemFieldNet v1 + BaseCls predictions to SQLite/CSVs.")
    ap.add_argument("--db-path", type=Path, default=DEFAULT_DB)
    ap.add_argument("--data-dir", type=Path, default=PROJECT_ROOT / "data")
    ap.add_argument("--cache-jsonl", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--report-out", type=Path, default=DEFAULT_CACHE.parent / "r5_stemfield_backfill_report.txt")
    ap.add_argument("--no-backup", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    run_sync(args)


if __name__ == "__main__":
    main()
