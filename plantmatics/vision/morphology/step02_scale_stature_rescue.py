#!/usr/bin/env python3
"""
Step 02 audited landmark scale overrides (`curated_scale_overrides.csv`),
detached vertical cauline shoot zoning, missed terminal-corymb reproductive
height rescue, and single-rosette detached-stem scape height pairing.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import logging
import math
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_text, open_sqlite_readonly

logger = logging.getLogger("RescoreStep02")

MANUAL_LANDMARK_SOURCE = "manual_landmark_calibrated"


def resolve_scale_overrides_csv(data_dir: Path) -> Optional[Path]:
    """Locate `data/taxonomy/curated_scale_overrides.csv` relative to `data_dir` or project root."""
    d_path = Path(data_dir).resolve()
    for cand in (
        d_path / "taxonomy" / "curated_scale_overrides.csv",
        d_path.parent / "taxonomy" / "curated_scale_overrides.csv",
        d_path.parent / "data" / "taxonomy" / "curated_scale_overrides.csv",
    ):
        if cand.is_file() and cand.stat().st_size > 0:
            return cand
    return None


def load_curated_scale_overrides(data_dir: Path) -> Dict[str, float]:
    """Load validated `catalogNumber -> pixels_per_mm` entries from `curated_scale_overrides.csv`."""
    csv_path = resolve_scale_overrides_csv(data_dir)
    if csv_path is None:
        return {}
    try:
        df = pd.read_csv(csv_path)
    except Exception as exc:
        logger.warning("Could not parse %s: %s", csv_path, exc)
        return {}
    if df.empty or "catalogNumber" not in df.columns:
        return {}

    out: Dict[str, float] = {}
    for _, row in df.iterrows():
        cat = str(row.get("catalogNumber") or "").strip()
        if not cat or cat.lower() in {"nan", "none", "null"}:
            continue
        px_mm = pd.to_numeric(row.get("pixels_per_mm", np.nan), errors="coerce")
        if pd.isna(px_mm) or not math.isfinite(float(px_mm)) or float(px_mm) <= 0.0:
            sp_px = pd.to_numeric(row.get("span_px", np.nan), errors="coerce")
            sp_mm = pd.to_numeric(row.get("span_mm", np.nan), errors="coerce")
            if pd.notna(sp_px) and pd.notna(sp_mm) and float(sp_px) > 0.0 and float(sp_mm) > 0.0:
                px_mm = float(sp_px) / float(sp_mm)
        if pd.notna(px_mm) and 4.0 <= float(px_mm) <= 45.0:
            out[cat] = round(float(px_mm), 4)
    return out


def rezone_detached_vertical_cauline_shoots(el_df: pd.DataFrame) -> int:
    """
    Re-zone leaves on headless/detached elongated vertical flowering stems (`eff_capitula_count == 0`)
    to `leaf_zone = 'cauline'` when co-mounted on the same sheet alongside >= 1 compact basal rosette.
    """
    if el_df.empty or not {"catalogNumber", "plant_individual_id", "leaf_zone"}.issubset(el_df.columns):
        return 0
    rezone_cnt = 0
    for _cat, sheet_grp in el_df.groupby("catalogNumber", sort=False):
        pids = sheet_grp["plant_individual_id"].dropna().astype(int).unique()
        if len(pids) < 2:
            continue
        basal_pids: List[Tuple[int, float, float]] = []
        by_pid = {int(pid): grp for pid, grp in sheet_grp.groupby("plant_individual_id", sort=False)}
        for pid_i, grp_i in by_pid.items():
            lz_i = grp_i["leaf_zone"].fillna("basal").astype(str).str.lower()
            bas_i = grp_i[lz_i == "basal"]
            if len(bas_i) >= 2:
                sol_m = float(pd.to_numeric(bas_i["solidity"], errors="coerce").median())
                area_m = float(pd.to_numeric(bas_i["area_px"], errors="coerce").median())
                if math.isfinite(sol_m) and sol_m >= 0.72 and math.isfinite(area_m) and area_m > 0.0:
                    basal_pids.append((pid_i, sol_m, area_m))
        if not basal_pids:
            continue
        ref_sol = float(np.median([x[1] for x in basal_pids]))
        ref_area = float(np.median([x[2] for x in basal_pids]))

        for pid_c, grp_c in by_pid.items():
            if any(pid_c == bp[0] for bp in basal_pids):
                continue
            r0 = grp_c.iloc[0]
            if int(r0.get("eff_capitula_count") or 0) > 0:
                continue
            sol_c = float(pd.to_numeric(grp_c["solidity"], errors="coerce").median())
            area_c = float(pd.to_numeric(grp_c["area_px"], errors="coerce").median())
            bld_c = float(pd.to_numeric(grp_c["blade_length_px"], errors="coerce").median())
            if not (math.isfinite(sol_c) and math.isfinite(area_c)):
                continue
            much_more_dissected_or_tiny = (sol_c <= ref_sol - 0.20) or (area_c <= 0.55 * ref_area)
            if not much_more_dissected_or_tiny:
                continue

            x_c = 0.5 * (pd.to_numeric(grp_c.get("bbox_x1"), errors="coerce") + pd.to_numeric(grp_c.get("bbox_x2"), errors="coerce"))
            y_c = 0.5 * (pd.to_numeric(grp_c.get("bbox_y1"), errors="coerce") + pd.to_numeric(grp_c.get("bbox_y2"), errors="coerce"))
            x_v, y_v = x_c.dropna().to_numpy(dtype=float), y_c.dropna().to_numpy(dtype=float)
            v_span = float(y_v.max() - y_v.min()) if len(y_v) >= 2 else 0.0
            h_span = float(x_v.max() - x_v.min()) if len(x_v) >= 2 else 1.0
            cy_cr = float(r0["crown_y"]) if pd.notna(r0.get("crown_y")) else float("nan")
            elev_above_crown = (cy_cr - float(np.median(y_v))) if (math.isfinite(cy_cr) and len(y_v) > 0) else 0.0
            bld_ref = max(bld_c if math.isfinite(bld_c) else 80.0, 60.0)
            is_vertical_stem = (
                (len(y_v) >= 2 and v_span >= 2.2 * bld_ref and (v_span / max(h_span, 25.0)) >= 1.65)
                or (elev_above_crown >= 2.5 * bld_ref)
            )
            if not is_vertical_stem:
                continue
            for idx_r in grp_c.index:
                if str(el_df.at[idx_r, "leaf_zone"]).strip().lower() != "cauline":
                    el_df.at[idx_r, "leaf_zone"] = "cauline"
                    el_df.at[idx_r, "leaf_zone_confidence"] = 0.88
                    for c_z in ("petiole_length_px", "petiole_to_blade_ratio"):
                        if c_z in el_df.columns:
                            el_df.at[idx_r, c_z] = 0.0
                    if "petiole_length_mm" in el_df.columns:
                        is_cal = int(el_df.at[idx_r, "is_calibrated_mm"] or 0) == 1
                        el_df.at[idx_r, "petiole_length_mm"] = 0.0 if is_cal else np.nan
                    rezone_cnt += 1
    return rezone_cnt


def _eval_sheet_corymb_stature(
    item: Tuple[str, float, float, float, Optional[pd.DataFrame]],
) -> Tuple[str, List[Tuple[float, float, float]]]:
    """Evaluate rooted vertical flowering-shoot geometry on one sheet (read-only)."""
    cat, ws, ow, oh, det = item
    if det is None or det.empty or ws <= 0.0:
        return cat, []
    roots = det[(det["cls_name"] == "Roots") & (det["conf"] >= 0.35)]
    if roots.empty:
        return cat, []
    others = det[det["cls_name"] != "Roots"].copy()
    if len(others) < 2:
        return cat, []
    others["cx"] = 0.5 * (others["x1"] + others["x2"]) / ws
    others["cy"] = 0.5 * (others["y1"] + others["y2"]) / ws
    others["h_nat"] = (others["y2"] - others["y1"]) / ws
    hits: List[Tuple[float, float, float]] = []
    for _, rr in roots.iterrows():
        rcx = 0.5 * (float(rr["x1"]) + float(rr["x2"])) / ws
        rcy = (float(rr["y1"]) + 0.30 * (float(rr["y2"]) - float(rr["y1"]))) / ws
        if rcy < 0.40 * oh:
            continue
        corridor = others[(others["cy"] < rcy - 150.0) & ((others["cx"] - rcx).abs() <= 0.16 * ow)].sort_values("cy", ascending=False)
        if len(corridor) < 3:
            continue
        y_apex = float(corridor["cy"].min())
        v_span = rcy - y_apex
        med_h = float(corridor["h_nat"].median())
        apex_boxes = corridor[corridor["cy"] <= y_apex + 220.0]
        has_compact_apex = any(
            str(cn) in {"Flower_ONE", "Flower_MANY", "Seed_Fruit_ONE", "Seed_Fruit_MANY", "Bud"}
            or (str(cn) == "Leaf_PARTIAL" and float(hn) <= 180.0)
            for cn, hn in zip(apex_boxes["cls_name"], apex_boxes["h_nat"])
        )
        if v_span >= max(1400.0, 4.5 * max(med_h, 80.0)) and has_compact_apex:
            pts_x = [rcx, *corridor["cx"].tolist()]
            pts_y = [rcy, *corridor["cy"].tolist()]
            arc_px = float(sum(math.hypot(pts_x[k + 1] - pts_x[k], pts_y[k + 1] - pts_y[k]) for k in range(len(pts_x) - 1)))
            arc_px = min(arc_px, 1.35 * math.hypot(pts_x[-1] - rcx, pts_y[-1] - rcy))
            hits.append((rcx, rcy, round(arc_px, 2)))
    return cat, hits


def _rescue_missed_corymb_stem_heights_from_lm3(
    eff_data_dir: Path,
    unmeasured_cats: set[str],
) -> Dict[str, List[Tuple[float, float, float]]]:
    """
    For vouchers lacking `plant_height_px`, inspect `lm3.sqlite` `plant_detection` for rooted
    upright flowering shoots whose tiny apical capitula were typed as `Leaf_PARTIAL` / `Bud`.
    Returns `catalogNumber -> [(root_cx_nat, root_cy_nat, arc_height_px_nat), ...]`.
    """
    if not unmeasured_cats:
        return {}
    lm3_dbs = sorted((Path(eff_data_dir) / "lm3_project").glob("**/*.sqlite"))
    if not lm3_dbs:
        return {}
    rescued: Dict[str, List[Tuple[float, float, float]]] = {}
    for db_p in lm3_dbs:
        try:
            ro = open_sqlite_readonly(db_p, timeout=5.0)
        except Exception:
            continue
        try:
            tbls = {str(r[0]) for r in ro.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
            if not {"specimen", "plant_detection"}.issubset(tbls):
                continue
            placeholders = ",".join(["?"] * min(len(unmeasured_cats), 900))
            if len(unmeasured_cats) <= 900:
                s_df = pd.read_sql_query(
                    f"SELECT specimen_id, image_stem, original_width, original_height, work_scale FROM specimen WHERE image_stem IN ({placeholders})",
                    ro, params=tuple(sorted(unmeasured_cats)),
                )
            else:
                s_df = pd.read_sql_query("SELECT specimen_id, image_stem, original_width, original_height, work_scale FROM specimen", ro)
                s_df = s_df[s_df["image_stem"].isin(unmeasured_cats)]
            if s_df.empty:
                continue
            sid_list = tuple(int(x) for x in s_df["specimen_id"].tolist())
            p_sql = f"SELECT specimen_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE suppressed = 0 AND specimen_id IN ({','.join(['?'] * len(sid_list))})" if len(sid_list) <= 900 else "SELECT specimen_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE suppressed = 0"
            pd_df = pd.read_sql_query(p_sql, ro, params=sid_list if len(sid_list) <= 900 else ())
        finally:
            ro.close()

        by_sid = {int(sid): g for sid, g in pd_df.groupby("specimen_id", sort=False)}
        sheet_tasks = [
            (
                str(sr["image_stem"]).strip(),
                float(sr["work_scale"]) if (pd.notna(sr["work_scale"]) and float(sr["work_scale"]) > 0.0) else 1.0,
                float(sr["original_width"]) if (pd.notna(sr["original_width"]) and float(sr["original_width"]) > 0.0) else 3200.0,
                float(sr["original_height"]) if (pd.notna(sr["original_height"]) and float(sr["original_height"]) > 0.0) else 4800.0,
                by_sid.get(int(sr["specimen_id"])),
            )
            for _, sr in s_df.iterrows()
        ]
        n_w = min(resolve_max_workers(cap=16), len(sheet_tasks)) if len(sheet_tasks) >= 16 else 1
        if n_w > 1:
            with ThreadPoolExecutor(max_workers=n_w) as pool:
                sheet_res = list(pool.map(_eval_sheet_corymb_stature, sheet_tasks))
        else:
            sheet_res = [_eval_sheet_corymb_stature(t) for t in sheet_tasks]
        for cat_r, hits in sheet_res:
            if hits:
                rescued.setdefault(cat_r, []).extend(hits)
    return rescued


def sync_plant_individuals_scale_and_stature(
    conn: sqlite3.Connection,
    el_df: pd.DataFrame,
    eff_data_dir: Path,
) -> int:
    """
    Synchronize calibrated `pixels_per_mm` onto `plant_individuals`, rescue missed apical-corymb
    stem heights on rooted vertical shoots, and propagate verified sheet-level scape height onto
    co-mounted conspecific basal rosettes on the same voucher.
    """
    if el_df.empty:
        return 0
    cal_by_cat: Dict[str, Tuple[int, Optional[float], str]] = {}
    basal_pids_by_cat: Dict[str, set[int]] = {}
    bas_pet_bld_p75: Dict[Tuple[str, int], Tuple[Optional[float], Optional[float]]] = {}
    for cat_k, grp in el_df.groupby("catalogNumber", sort=False):
        cat_s = str(cat_k).strip()
        is_c = int(pd.to_numeric(grp["is_calibrated_mm"], errors="coerce").fillna(0).max() > 0)
        px_s = pd.to_numeric(grp["pixels_per_mm"], errors="coerce").dropna()
        px_v = float(px_s.iloc[0]) if len(px_s) > 0 and float(px_s.iloc[0]) > 0.0 else None
        ss_v = str(grp["scale_source"].dropna().iloc[0] if grp["scale_source"].notna().any() else "").strip()
        cal_by_cat[cat_s] = (is_c, px_v, ss_v)
        sub_b = grp[grp["leaf_zone"].fillna("basal").astype(str).str.lower() == "basal"]
        bas_p = set(sub_b["plant_individual_id"].dropna().astype(int).tolist())
        if bas_p:
            basal_pids_by_cat[cat_s] = bas_p
            for pid_b, p_sub in sub_b.groupby(sub_b["plant_individual_id"].astype(int), sort=False):
                pv = pd.to_numeric(p_sub["petiole_length_px"], errors="coerce").dropna() if "petiole_length_px" in p_sub.columns else pd.Series(dtype=float)
                pv = pv[pv > 0.0]
                bv = pd.to_numeric(p_sub["blade_length_px"], errors="coerce").dropna() if "blade_length_px" in p_sub.columns else pd.Series(dtype=float)
                bv = bv[bv > 1.0]
                bas_pet_bld_p75[(cat_s, int(pid_b))] = (
                    float(np.percentile(pv, 75)) if len(pv) > 0 else None,
                    float(np.percentile(bv, 75)) if len(bv) > 0 else None,
                )

    pi_df = pd.read_sql_query(
        "SELECT catalogNumber, plant_individual_id, crown_x, crown_y, rosette_centroid_x, rosette_centroid_y, "
        "plant_height_px, plant_height_mm, plant_height_cm, petiole_length_px, petiole_length_mm, "
        "petiole_width_px, petiole_width_mm, blade_length_px, blade_length_mm, scape_to_basal_leaf_ratio "
        "FROM plant_individuals;",
        conn,
    )
    if pi_df.empty:
        return 0

    cats_with_h = set(pi_df.loc[pd.to_numeric(pi_df["plant_height_px"], errors="coerce") > 20.0, "catalogNumber"].astype(str).str.strip())
    unmeasured = set(cal_by_cat.keys()) - cats_with_h
    rescued_map = _rescue_missed_corymb_stem_heights_from_lm3(eff_data_dir, unmeasured)

    updates: List[Tuple[Any, ...]] = []
    for cat_s, p_grp in pi_df.groupby("catalogNumber", sort=False):
        cat_k = str(cat_s).strip()
        is_c, px_v, _ss = cal_by_cat.get(cat_k, (0, None, ""))
        use_cal = bool(is_c == 1 and px_v is not None and px_v > 0.0)
        rows_c = [dict(r) for _, r in p_grp.iterrows()]

        if cat_k in rescued_map and not any(pd.notna(r.get("plant_height_px")) and float(r["plant_height_px"]) > 20.0 for r in rows_c):
            for rcx, rcy, arc_px in rescued_map[cat_k]:
                best_i = min(range(len(rows_c)), key=lambda idx: math.hypot(
                    float(rows_c[idx].get("crown_x") or rows_c[idx].get("rosette_centroid_x") or rcx) - rcx,
                    float(rows_c[idx].get("crown_y") or rows_c[idx].get("rosette_centroid_y") or rcy) - rcy,
                ))
                rows_c[best_i]["plant_height_px"] = arc_px
        bas_set = basal_pids_by_cat.get(cat_k, set())
        detached_h = [
            float(r["plant_height_px"]) for r in rows_c
            if int(r["plant_individual_id"]) not in bas_set
            and pd.notna(r.get("plant_height_px")) and float(r["plant_height_px"]) > 20.0
        ]
        detached_h_px = float(np.median(detached_h)) if (len(bas_set) == 1 and detached_h) else None
        for r in rows_c:
            pid_i = int(r["plant_individual_id"])
            own_h = float(r["plant_height_px"]) if (pd.notna(r.get("plant_height_px")) and float(r["plant_height_px"]) > 20.0) else None
            h_px = own_h if own_h is not None else (detached_h_px if (pid_i in bas_set and len(bas_set) == 1) else None)
            def _conv(val_raw: Any, div: float, dec: int, allow_zero: bool = False) -> Optional[float]:
                if not use_cal or val_raw is None or pd.isna(val_raw):
                    return None
                fv = float(val_raw)
                return round(fv / div, dec) if (math.isfinite(fv) and (fv >= 0.0 if allow_zero else fv > 0.0)) else None
            h_mm = _conv(h_px, float(px_v or 1.0), 2)
            h_cm = round(h_mm / 10.0, 3) if h_mm is not None else None
            pet_mm, pw_mm, bl_mm = _conv(r.get("petiole_length_px"), float(px_v or 1.0), 3, allow_zero=False), _conv(r.get("petiole_width_px"), float(px_v or 1.0), 4), _conv(r.get("blade_length_px"), float(px_v or 1.0), 3)
            fb_pet, fb_bld = bas_pet_bld_p75.get((cat_k, pid_i), (None, None))
            pet_px = float(r["petiole_length_px"]) if (pid_i in bas_set and pd.notna(r.get("petiole_length_px")) and float(r["petiole_length_px"]) > 0.0) else fb_pet
            bl_px = float(r["blade_length_px"]) if (pid_i in bas_set and pd.notna(r.get("blade_length_px")) and float(r["blade_length_px"]) > 1.0) else fb_bld
            s_rat = round(h_px / (pet_px + bl_px), 4) if (pid_i in bas_set and h_px is not None and pet_px is not None and pet_px > 0.0 and bl_px is not None and bl_px > 1.0) else None
            updates.append((h_px, h_mm, h_cm, pet_mm, pw_mm, bl_mm, s_rat, cat_k, pid_i))

    if updates:
        with conn:
            conn.executemany(
                "UPDATE plant_individuals SET plant_height_px = ?, plant_height_mm = ?, plant_height_cm = ?, "
                "petiole_length_mm = ?, petiole_width_mm = ?, blade_length_mm = ?, scape_to_basal_leaf_ratio = ? "
                "WHERE catalogNumber = ? AND plant_individual_id = ?;",
                updates,
            )
        repro_csv = Path(eff_data_dir) / "tables" / "voucher_reproductive_metrics.csv"
        if repro_csv.is_file() and repro_csv.stat().st_size > 0:
            r_df = pd.read_csv(repro_csv, low_memory=False)
            if {"catalogNumber", "plant_individual_id"}.issubset(r_df.columns):
                upd_map = {(str(u[7]), int(u[8])): u for u in updates}
                seen_keys: set[Tuple[str, int]] = set()
                for idx_r, rr in r_df.iterrows():
                    rk = (str(rr["catalogNumber"]).strip(), int(pd.to_numeric(rr["plant_individual_id"], errors="coerce") or 0))
                    seen_keys.add(rk)
                    is_c, px_v, _ss = cal_by_cat.get(rk[0], (0, None, ""))
                    cap_ok = int(pd.to_numeric(rr.get("capitula_count"), errors="coerce") or 0) > 0
                    if is_c == 1 and px_v and px_v > 0.0 and cap_ok:
                        for px_c, mm_c, lo_v, hi_v in (("involucre_height_px", "involucre_height_mm", 2.0, 16.0), ("involucre_width_px", "involucre_width_mm", 1.5, 18.0)):
                            if px_c in r_df.columns and mm_c in r_df.columns and pd.notna(rr.get(px_c)) and float(rr[px_c]) > 0.0:
                                val_m = round(float(rr[px_c]) / float(px_v), 3)
                                r_df.at[idx_r, mm_c] = val_m if (lo_v <= val_m <= hi_v) else np.nan
                    else:
                        for mm_c in ("involucre_height_mm", "involucre_width_mm", "AR_inv", "plant_height_cm"):
                            if mm_c in r_df.columns and (mm_c != "plant_height_cm" or not (is_c == 1 and px_v and px_v > 0.0)):
                                r_df.at[idx_r, mm_c] = np.nan
                    if rk in upd_map:
                        u_row = upd_map[rk]
                        if "plant_height_cm" in r_df.columns:
                            r_df.at[idx_r, "plant_height_cm"] = u_row[2] if u_row[2] is not None else np.nan
                        if "scape_to_basal_leaf_ratio" in r_df.columns:
                            r_df.at[idx_r, "scape_to_basal_leaf_ratio"] = u_row[6] if u_row[6] is not None else np.nan
                extra_rows = []
                for (ck, pk), u_row in upd_map.items():
                    if (ck, pk) not in seen_keys and u_row[2] is not None:
                        nr = {c: np.nan for c in r_df.columns}
                        nr.update({"catalogNumber": ck, "plant_individual_id": pk, "capitula_count": 0, "corymb_head_count_est": 0, "plant_height_cm": u_row[2], "scape_to_basal_leaf_ratio": u_row[6], "is_bent_stem": 0})
                        extra_rows.append(nr)
                if extra_rows:
                    r_df = pd.concat([r_df, pd.DataFrame(extra_rows, columns=r_df.columns)], ignore_index=True)
                atomic_write_text(repro_csv, r_df.to_csv(index=False))
    return len(updates)
