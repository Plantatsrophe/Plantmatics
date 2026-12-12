#!/usr/bin/env python3
"""Idempotent backfill of the 14 transboundary NA substrate & uncertainty-disk columns into SQLite `environmental_cache`."""

from __future__ import annotations

import argparse
import csv
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.store.db import get_db_connection, init_db_schema
from plantmatics.core.runtime.io_utils import safe_finite_float as _to_float
from plantmatics.ecology.layers.env_north_america_substrate import fetch_macrostrat_lithology_batch

NA_SUBSTRATE_SQL_COLS: Tuple[str, ...] = (
    "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "ssurgo_disk_hydric_prob",
    "outcrop_ler_10km", "solus_lithicdpt_q05_cm", "dtb_abs_cm_250m",
    "r_horizon_prob_250m", "sedimentary_thickness_m", "surficial_material_class",
    "macrostrat_lith_class", "macrostrat_map_scale",
    "topo_tpi_100m", "topo_tpi_1000m", "epa_l4_code",
)
_TEXT_COLS = frozenset({"surficial_material_class", "macrostrat_lith_class", "macrostrat_map_scale", "epa_l4_code"})


def _run_r_na_substrate_extraction(
    pts_csv: Path,
    out_csv: Path,
    env_dir: Path,
    *,
    workers: int,
    allow_live_sda: bool = False,
    rscript_bin: Optional[str] = None,
) -> bool:
    """Invoke `edaphic_uncertainty_disk_utils.R` to extract rasters, DS-425, EPA L4, multi-scale TPI, and disk SSURGO."""
    rscript = rscript_bin or shutil.which("Rscript")
    if not rscript:
        raise RuntimeError("Rscript not found on PATH.")
    util_r = (PROJECT_ROOT / "plantmatics" / "ecology" / "edaphic" / "edaphic_uncertainty_disk_utils.R").resolve()
    db_r = (PROJECT_ROOT / "plantmatics" / "core" / "r_bridge" / "db_r_env_parallel.R").resolve()
    r_code = f"""\
suppressPackageStartupMessages({{ library(data.table) }})
Sys.setenv(PLANTMATICS_MAX_WORKERS = "{int(workers)}", PLANTMATICS_MAX_WORKERS = "{int(workers)}")
if (file.exists("{db_r.as_posix()}")) source("{db_r.as_posix()}")
source("{util_r.as_posix()}")
df <- as.data.frame(data.table::fread("{pts_csv.as_posix()}", showProgress = FALSE))
df <- enrich_na_substrate_and_disk_features(df, env_dir = "{env_dir.as_posix()}", demo = FALSE, allow_live_sda = {"TRUE" if allow_live_sda else "FALSE"})
keep <- intersect(c("lat_lon_key", "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "ssurgo_disk_hydric_prob", "outcrop_ler_10km", "solus_lithicdpt_q05_cm", "dtb_abs_cm_250m", "r_horizon_prob_250m", "sedimentary_thickness_m", "surficial_material_class", "topo_tpi_100m", "topo_tpi_1000m", "epa_l4_code"), names(df))
data.table::fwrite(df[, keep, drop = FALSE], "{out_csv.as_posix()}", na = "")
cat("NA_SUBSTRATE_ROWS=", nrow(df), "\\n", sep = "")
"""
    with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False, encoding="utf-8") as tf:
        tf.write(r_code)
        tf_path = Path(tf.name)
    try:
        proc = subprocess.run([rscript, str(tf_path)], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"R NA substrate extraction failed (rc={proc.returncode}): {proc.stderr[-800:]}")
        return True
    finally:
        tf_path.unlink(missing_ok=True)


def enrich_na_substrate_cache(
    db_path: Path = PROJECT_ROOT / "data" / "plantmatics.sqlite",
    env_dir: Path = PROJECT_ROOT / "data" / "environmental",
    *,
    workers: Optional[int] = None,
    allow_live_sda: bool = False,
    skip_macrostrat: bool = False,
    only_species: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Backfill all 14 NA substrate & uncertainty-disk columns into SQLite `environmental_cache`."""
    eff_w = int(workers) if workers is not None else resolve_max_workers()
    conn = get_db_connection(db_path)
    init_db_schema(conn)
    conn.row_factory = sqlite3.Row

    # Join voucher coordinateUncertainty so disk radius uses true per-voucher precision
    sp_filter_sql = ""
    params: Tuple[Any, ...] = ()
    if only_species:
        clean_sp = [s.strip() for s in only_species if s and s.strip()]
        if clean_sp:
            ph = ",".join("?" for _ in clean_sp)
            sp_filter_sql = f" WHERE v.species_standardized IN ({ph})"
            params = tuple(clean_sp)

    q_sql = (
        "SELECT ec.lat_lon_key, ec.latitude, ec.longitude, ec.ssurgo_rock_outcrop_pct, "
        "ec.ssurgo_lithic_series_pct, ec.ssurgo_disk_outcrop_prob, ec.ssurgo_disk_lithic_prob, "
        "ec.ssurgo_disk_hydric_prob, ec.outcrop_ler_10km, ec.solus_lithicdpt_q05_cm, "
        "ec.dtb_abs_cm_250m, ec.r_horizon_prob_250m, ec.sedimentary_thickness_m, "
        "ec.surficial_material_class, ec.macrostrat_lith_class, ec.macrostrat_map_scale, "
        "ec.topo_tpi_100m, ec.topo_tpi_1000m, ec.epa_l4_code, "
        "MIN(v.coordinateUncertainty) AS coordinateUncertaintyInMeters "
        "FROM environmental_cache ec "
        "LEFT JOIN vouchers v ON (v.catalogNumber = ec.catalogNumber OR "
        "(printf('%.5f_%.5f', ROUND(v.decimalLatitude, 5), ROUND(v.decimalLongitude, 5)) = ec.lat_lon_key))"
        f"{sp_filter_sql} "
        "GROUP BY ec.lat_lon_key;"
    )
    rows = [dict(r) for r in conn.execute(q_sql, params).fetchall()]
    if not rows:
        conn.close()
        return {"rows_checked": 0, "rows_updated": 0, "macrostrat_queried": 0}

    # Filter strictly to rows missing at least one of the 14 columns
    def _needs_r(r: Dict[str, Any]) -> bool:
        req_c = (
            "solus_lithicdpt_q05_cm", "dtb_abs_cm_250m", "r_horizon_prob_250m",
            "sedimentary_thickness_m", "surficial_material_class", "epa_l4_code",
            "topo_tpi_100m", "topo_tpi_1000m", "outcrop_ler_10km", "ssurgo_disk_outcrop_prob",
        ) + (("ssurgo_disk_hydric_prob",) if allow_live_sda else ())
        for c in req_c:
            v = r.get(c)
            if v is None or (isinstance(v, str) and not v.strip()):
                return True
        return False

    r_rows = [r for r in rows if _needs_r(r) and _to_float(r.get("latitude")) is not None and _to_float(r.get("longitude")) is not None]
    r_map: Dict[str, Dict[str, Any]] = {}
    if r_rows:
        with tempfile.TemporaryDirectory(prefix="na_sub_enrich_") as td:
            pts_csv = Path(td) / "pts.csv"
            out_csv = Path(td) / "out.csv"
            p_cols = [
                "lat_lon_key", "latitude", "longitude", "coordinateUncertaintyInMeters",
                "ssurgo_rock_outcrop_pct", "ssurgo_lithic_series_pct",
                "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "ssurgo_disk_hydric_prob",
                "outcrop_ler_10km", "solus_lithicdpt_q05_cm", "dtb_abs_cm_250m",
                "r_horizon_prob_250m", "sedimentary_thickness_m", "surficial_material_class",
                "topo_tpi_100m", "topo_tpi_1000m", "epa_l4_code",
            ]
            with pts_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=p_cols)
                w.writeheader()
                for r in r_rows:
                    w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in p_cols})
            _run_r_na_substrate_extraction(pts_csv, out_csv, env_dir, workers=eff_w, allow_live_sda=allow_live_sda)
            with out_csv.open("r", encoding="utf-8", newline="") as fh:
                for rr in csv.DictReader(fh):
                    r_map[str(rr["lat_lon_key"])] = rr

    macro_map: Dict[str, Tuple[str, str]] = {}
    if not skip_macrostrat:
        need_ms = [
            (str(r["lat_lon_key"]), float(r["latitude"]), float(r["longitude"]))
            for r in rows
            if (not str(r.get("macrostrat_lith_class") or "").strip())
            and _to_float(r.get("latitude")) is not None
            and _to_float(r.get("longitude")) is not None
        ]
        if need_ms:
            ms_res = fetch_macrostrat_lithology_batch(
                [(lat, lon) for _, lat, lon in need_ms],
                max_workers=min(8, max(1, eff_w)),
            )
            for (llk, _, _), (lith_c, m_sc) in zip(need_ms, ms_res):
                if lith_c is not None:
                    macro_map[llk] = (str(lith_c), str(m_sc or ""))

    existing_cols = {r[1] for r in conn.execute("PRAGMA table_info(environmental_cache)").fetchall()}
    upd_cols = [c for c in NA_SUBSTRATE_SQL_COLS if c in existing_cols]
    sql_upd = f"UPDATE environmental_cache SET {', '.join(f'{c} = ?' for c in upd_cols)} WHERE lat_lon_key = ?;"

    batch_vals: List[Tuple[Any, ...]] = []
    for r in rows:
        llk = str(r["lat_lon_key"])
        rm = r_map.get(llk, {})
        mm = macro_map.get(llk)
        if not rm and mm is None:
            continue
        vals: List[Any] = []
        changed = False
        for c in upd_cols:
            old_v = r.get(c)
            if c == "macrostrat_lith_class" and mm is not None:
                new_v: Any = mm[0]
            elif c == "macrostrat_map_scale" and mm is not None:
                new_v = mm[1]
            elif c in rm and str(rm[c]).strip() != "":
                new_v = str(rm[c]).strip() if c in _TEXT_COLS else _to_float(rm[c])
            else:
                new_v = old_v
            if new_v != old_v and new_v is not None:
                changed = True
            vals.append(new_v)
        if changed:
            batch_vals.append(tuple(vals) + (llk,))

    if batch_vals:
        with conn:
            conn.executemany(sql_upd, batch_vals)
        # Sync CSV mirror atomically
        all_rows = [dict(r) for r in conn.execute("SELECT * FROM environmental_cache").fetchall()]
        fg_csv = env_dir / "fine_grain_edaphic_cache.csv"
        if all_rows:
            tmp_fg = fg_csv.with_suffix(f".{Path(__file__).stem}.tmp")
            with tmp_fg.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(all_rows[0].keys()))
                w.writeheader()
                w.writerows(all_rows)
            tmp_fg.replace(fg_csv)
    conn.close()
    return {
        "rows_checked": len(rows),
        "rows_r_extracted": len(r_rows),
        "macrostrat_queried": len(macro_map),
        "rows_updated": len(batch_vals),
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Backfill transboundary NA substrate and uncertainty-disk SSURGO columns into SQLite.")
    ap.add_argument("--db", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--env-dir", type=Path, default=PROJECT_ROOT / "data" / "environmental")
    ap.add_argument("-j", "--workers", type=int, default=None)
    ap.add_argument("--live-sda", action="store_true", default=False, help="Query live NRCS SSURGO SDA for exact disk polygon integration.")
    ap.add_argument("--skip-macrostrat", action="store_true", default=False, help="Skip remote Macrostrat API v2 queries.")
    ap.add_argument("--species", nargs="*", default=None, help="Optional list of species_standardized names to enrich.")
    args = ap.parse_args(argv)
    res = enrich_na_substrate_cache(
        db_path=args.db, env_dir=args.env_dir, workers=args.workers,
        allow_live_sda=bool(args.live_sda), skip_macrostrat=bool(args.skip_macrostrat),
        only_species=args.species,
    )
    print(f"[Enrich NA Substrate Cache] Complete: {res}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
