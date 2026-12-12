#!/usr/bin/env python3
"""Atomic repair and enrichment tool for SQLite `environmental_cache` and `fine_grain_edaphic_cache.csv`."""

from __future__ import annotations

import argparse
import csv
import re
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
from plantmatics.core.db.schema.db_schema_env_cols import WC_BIO_COLUMNS
from plantmatics.core.runtime.io_utils import safe_finite_float as _to_float

_LITHIC_SERIES_RE = re.compile(
    r"(^|[^a-z0-9_])(rock outcrop|rock land|flatrock|glade|boulders|wake|ashlar|"
    r"gladeville|barfield|goldston|manteo|ramsey|lily|chrome|conowingo|weikert|"
    r"louisburg|wateree)($|[^a-z0-9_])",
    re.I,
)
_LITHIC_WORD_RE = re.compile(r"(^|[^a-z0-9_])lithic($|[^a-z0-9_])", re.I)
_ANTHRO_NONROCK_RE = re.compile(r"(^|[^a-z0-9_])(urban land|water|dumps|pits|quarries|udorthents|borrow|beaches)($|[^a-z0-9_])", re.I)
_SYNTHETIC_LEGACY_MUNAMES = frozenset({
    "Rock outcrop-Wake complex, 2 to 10 percent slopes", "Gladeville-Rock outcrop complex, 2 to 12 percent slopes",
    "Cecil sandy clay loam, 2 to 8 percent slopes", "Appling sandy loam, 2 to 6 percent slopes",
    "Wagram sand, 0 to 6 percent slopes", "Tama silt loam, 0 to 2 percent slopes",
    "Generic Upland loam, 1 to 5 percent slopes",
})


def _to_bool(val: Any) -> Optional[bool]:
    if val is None or isinstance(val, bool):
        return val
    s = str(val).strip().lower()
    return True if s in ("true", "t", "1", "1.0", "yes") else (False if s in ("false", "f", "0", "0.0", "no") else None)


def _classify_outcrop_row(
    muname: str,
    taxsuborder: str,
    taxgreatgroup: str,
    sgmc_lith: str,
    ro_pct: Optional[float],
    ss_bed: Optional[float],
    ph: Optional[float],
    sand: Optional[float],
    cec: Optional[float],
    existing_outcrop_flag: Optional[bool] = None,
    existing_outcrop_class: str = "",
) -> Tuple[int, str]:
    desc = f"{muname} {taxsuborder} {taxgreatgroup}".lower()
    mu_lc = (muname or "").lower()
    if _ANTHRO_NONROCK_RE.search(mu_lc) and not re.search(r"rock outcrop|rock land|flatrock|glade", mu_lc):
        return 0, "Non-outcrop matrix"
    is_shallow = (ro_pct is not None and ro_pct >= 15.0) or (ss_bed is not None and ss_bed <= 50.0)
    is_txt = bool(_LITHIC_SERIES_RE.search(desc) or _LITHIC_WORD_RE.search(desc))
    is_serp = bool(re.search(r"chrome|trego|conowingo|aldino|serpentin|ultramafic|peridotit", desc)) or (
        sgmc_lith == "Ultramafic_Serpentine"
    )
    is_mafic = bool(re.search(r"iredell|mecklenburg|wilkes|enon|poindexter|diabas|gabbro|basalt|amphibolit|mafic", desc))
    is_lime = bool(re.search(r"gladeville|barfield|talbott|colbert|limeston|dolomit|calcareous|karst|rendolls", desc))
    is_sand = bool(re.search(r"ramsey|lily|sewanee|goldston|manteo|berks|weikert|shale|sandstone|quartzit|channery", desc))
    is_gran = bool(re.search(r"wake|louisburg|ashlar|rion|wateree|flatrock|granit|gneiss|felsic", desc))

    is_out = bool(is_shallow or is_txt or is_serp or (existing_outcrop_flag is True and not mu_lc))
    if not is_out:
        return 0, "Non-outcrop matrix"
    if existing_outcrop_class and existing_outcrop_class not in ("Non-outcrop matrix", "NA", ""):
        return 1, existing_outcrop_class
    if is_serp: return 1, "Serpentine"
    if is_mafic or sgmc_lith == "Mafic_Igneous_Metamorphic": return 1, "Diabase/Mafic glade"
    if is_lime or sgmc_lith == "Carbonate_Calcareous": return 1, "Limestone glade"
    if is_gran or sgmc_lith == "Felsic_Granitic_Gneiss": return 1, "Granitic flatrock"
    if is_sand or sgmc_lith == "Siliciclastic_Consolidated": return 1, "Sandstone/Siliceous"
    if ph is not None and ph >= 6.8: return 1, "Limestone glade"
    if cec is not None and cec >= 20.0 and (sand is None or sand < 50.0): return 1, "Diabase/Mafic glade"
    if sand is not None and sand >= 60.0 and (ph is None or ph <= 5.5): return 1, "Granitic flatrock"
    return 1, "Sandstone/Siliceous"


def _load_ssurgo_batch_records(ssurgo_dir: Path) -> Dict[str, Dict[str, Any]]:
    """Index strongest SSURGO record per catalogNumber from ssurgo_cache/*.csv."""
    out: Dict[str, Dict[str, Any]] = {}
    if not ssurgo_dir.is_dir():
        return out
    for csv_p in sorted(ssurgo_dir.glob("ssurgo_batch_*.csv")):
        try:
            with csv_p.open("r", encoding="utf-8", errors="replace", newline="") as fh:
                reader = csv.DictReader(fh)
                fnames = set(reader.fieldnames or [])
                has_full_sda = "ssurgo_bedrock_depth_cm" in fnames and "ssurgo_rock_outcrop_pct" in fnames
                batch_rows = list(reader)
            # Reject legacy 9-col synthetic demo fallback batches (only hardcoded demo soil names)
            if not has_full_sda:
                mus = {str(rw.get("muname") or "").strip() for rw in batch_rows if str(rw.get("muname") or "").strip()}
                if mus and mus.issubset(_SYNTHETIC_LEGACY_MUNAMES):
                    continue
            mtime = csv_p.stat().st_mtime
            for row in batch_rows:
                cat = str(row.get("catalogNumber") or "").strip()
                if not cat:
                    continue
                cur = out.get(cat)
                ro, bd, is_o = _to_float(row.get("ssurgo_rock_outcrop_pct")), _to_float(row.get("ssurgo_bedrock_depth_cm")), _to_bool(row.get("is_rock_outcrop"))
                oc, mu_s = str(row.get("outcrop_class") or "").strip(), str(row.get("muname") or "").strip()
                score = (10 if has_full_sda else 0) + (4 if bd is not None else 0) + (3 if ro is not None else 0) + (2 if mu_s else 0)
                if cur is None or (score, mtime) > (cur["_score"], cur["_mtime"]):
                    out[cat] = {
                        "_score": score, "_mtime": mtime, "_has_full_sda": has_full_sda,
                        "musym": str(row.get("musym") or "").strip() or None, "muname": mu_s or None,
                        "taxsuborder": str(row.get("taxsuborder") or "").strip() or None,
                        "taxgreatgroup": str(row.get("taxgreatgroup") or "").strip() or None,
                        "is_rock_outcrop": is_o, "outcrop_class": oc or None,
                        "ssurgo_rock_outcrop_pct": ro, "ssurgo_lithic_series_pct": _to_float(row.get("ssurgo_lithic_series_pct")),
                        "ssurgo_bedrock_depth_cm": bd, "ssurgo_aws_0_50cm": _to_float(row.get("ssurgo_aws_0_50cm")),
                    }
        except Exception:
            continue
    return out


def _run_r_raster_backfill(
    pts_csv: Path, out_csv: Path, env_dir: Path,
    workers: Optional[int] = None, rscript_bin: Optional[str] = None,
) -> bool:
    """Extract CHELSA 1 km bio1..bio19, SoilGrids 0-15 cm, buffered SOLUS100, and 500 m 3DEP TRI via R terra."""
    rscript = rscript_bin or shutil.which("Rscript")
    if not rscript:
        raise RuntimeError("Rscript not found on PATH.")
    eff_w = resolve_max_workers(default=58) if workers is None else max(1, resolve_max_workers(default=int(workers), cap=int(workers)))
    r_script = f"""\
suppressPackageStartupMessages({{ library(terra); library(data.table); library(parallel) }})
Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", GDAL_NUM_THREADS="1", PLANTMATICS_IN_FORK_WORKER="1")
pts <- as.data.frame(data.table::fread("{pts_csv.as_posix()}", showProgress = FALSE))
n <- nrow(pts); env_dir <- "{env_dir.as_posix()}"
w_cores <- max(1L, min({int(eff_w)}L, as.integer(parallel::detectCores(logical = TRUE))))
run_par <- function(X, FUN) if (.Platform$OS.type != "windows" && w_cores > 1L && length(X) > 1L) parallel::mclapply(X, FUN, mc.cores = min(w_cores, length(X)), mc.preschedule = FALSE) else lapply(X, FUN)
out <- data.frame(lat_lon_key = pts$lat_lon_key, stringsAsFactors = FALSE)
valid <- is.finite(pts$latitude) & is.finite(pts$longitude)
v_idx <- which(valid); v_lon <- pts$longitude[v_idx]; v_lat <- pts$latitude[v_idx]

# 1. CHELSA v2.1 1 km bio1..bio19 (parallelized across 19 layers; SpatVector constructed inside each worker)
chelsa_dir <- file.path(env_dir, "climate_chelsa_1km")
bio_names <- c({", ".join(f'"{c}"' for c in WC_BIO_COLUMNS)})
out$climate_source <- rep(NA_character_, n)
if (dir.exists(chelsa_dir) && length(v_idx) > 0L) {{
  cf <- list.files(chelsa_dir, pattern = "\\\\.(tif|tiff)$", full.names = TRUE, ignore.case = TRUE)
  if (length(cf) >= 19L) {{
    c_tasks <- lapply(1:19, function(bi) {{ m <- cf[grepl(sprintf("bio0?%d(_|\\\\.)", bi), basename(cf), ignore.case = TRUE)]; list(bi = bi, f = if (length(m) > 0L) m[1L] else NA_character_) }})
    c_res <- run_par(c_tasks, function(tk) {{
      if (is.na(tk$f)) return(NULL)
      pv <- terra::vect(data.frame(longitude = v_lon, latitude = v_lat), geom = c("longitude", "latitude"), crs = "EPSG:4326")
      list(bi = tk$bi, vv = as.numeric(terra::extract(terra::rast(tk$f), pv)[[2L]]))
    }})
    hit_any <- rep(FALSE, length(v_idx))
    for (bi in 1:19) out[[bio_names[bi]]] <- rep(NA_real_, n)
    for (el in c_res) if (is.list(el) && !is.null(el$vv)) {{
      ok <- is.finite(el$vv); hit_any <- hit_any | ok
      out[[bio_names[el$bi]]][v_idx[ok]] <- round(el$vv[ok], 4)
    }}
    out$climate_source[v_idx[hit_any]] <- "CHELSA_v2.1_1km"
  }}
}}

# 2. SoilGrids 0-15 cm weighted rhizosphere (parallelized across up to 14 rasters; SpatVector inside workers)
sg_dir <- file.path(env_dir, "soil_world")
if (dir.exists(sg_dir) && length(v_idx) > 0L) {{
  sg_tifs <- list.files(sg_dir, pattern = "\\\\.(tif|tiff)$", full.names = TRUE, ignore.case = TRUE)
  sg_map <- list(soil_ph="phh2o", soil_sand="sand", soil_clay="clay", soil_silt="silt", soil_cec="cec", soil_cfvo="cfvo", soil_bulk_density="bdod")
  sg_tasks <- list()
  for (nm in names(sg_map)) {{
    tok <- sg_map[[nm]]
    for (dep in c("0-5cm", "5-15cm")) {{
      mf <- sg_tifs[grepl(paste0("^", tok, ".*", dep), basename(sg_tifs), ignore.case = TRUE)]
      if (length(mf) > 0L) sg_tasks[[length(sg_tasks) + 1L]] <- list(nm = nm, dep = dep, f = mf[1L])
    }}
  }}
  sg_res <- run_par(sg_tasks, function(tk) {{
    pv <- terra::vect(data.frame(longitude = v_lon, latitude = v_lat), geom = c("longitude", "latitude"), crs = "EPSG:4326")
    list(nm = tk$nm, dep = tk$dep, vv = as.numeric(terra::extract(terra::rast(tk$f), pv)[[2L]]))
  }})
  sg_vals <- list()
  for (el in sg_res) if (is.list(el)) sg_vals[[paste0(el$nm, "__", el$dep)]] <- el$vv
  for (nm in names(sg_map)) {{
    v05 <- if (!is.null(sg_vals[[paste0(nm, "__0-5cm")]])) sg_vals[[paste0(nm, "__0-5cm")]] else rep(NA_real_, length(v_idx))
    v515 <- if (!is.null(sg_vals[[paste0(nm, "__5-15cm")]])) sg_vals[[paste0(nm, "__5-15cm")]] else rep(NA_real_, length(v_idx))
    vc <- ifelse(is.finite(v05) & is.finite(v515), (v05 + 2.0 * v515) / 3.0, ifelse(is.finite(v05), v05, v515))
    fin <- vc[is.finite(vc)]
    if (length(fin) > 0L) {{
      med <- median(fin)
      if (nm == "soil_ph" && med > 14.5) vc <- if (med > 100) vc / 100 else vc / 10
      if (nm %in% c("soil_sand", "soil_clay", "soil_silt", "soil_cfvo") && med > 105) vc <- vc / 10
      if (nm == "soil_cec" && med > 90) vc <- vc / 10
      if (nm == "soil_bulk_density" && med > 10) vc <- vc / 100
    }}
    out[[nm]] <- rep(NA_real_, n); out[[nm]][v_idx] <- round(vc, 3)
  }}
}}

# 3. 300m / 500m buffered SOLUS100 (parallelized across rasters; buf300/buf500 constructed inside each worker)
sol_dir <- file.path(env_dir, "solus_100m")
for (bc in c("min_bedrock_depth_buffer_cm", "max_cfvo_buffer_pct", "ph_q10_buffer", "ph_q90_buffer", "topo_tri_500m", "topo_elev_range_500m")) out[[bc]] <- rep(NA_real_, n)
in_conus <- valid & pts$latitude >= 24.0 & pts$latitude <= 49.5 & pts$longitude >= -125.0 & pts$longitude <= -66.0
c_idx <- which(in_conus); c_lon <- pts$longitude[c_idx]; c_lat <- pts$latitude[c_idx]
if (length(c_idx) > 0L && dir.exists(sol_dir)) {{
  sol_tasks <- Filter(Negate(is.null), list(
    if (length(bd_f <- list.files(sol_dir, pattern = "anylithicdpt.*\\\\.tif$", full.names = TRUE, ignore.case = TRUE)) > 0L) list(kind = "bd", f = bd_f[1L], w = 300.0),
    if (length(cf_f <- list.files(sol_dir, pattern = "fragvol_5_cm.*\\\\.tif$", full.names = TRUE, ignore.case = TRUE)) > 0L) list(kind = "cf", f = cf_f[1L], w = 500.0),
    if (length(ph_f <- list.files(sol_dir, pattern = "ph1to1h2o_5_cm.*\\\\.tif$", full.names = TRUE, ignore.case = TRUE)) > 0L) list(kind = "ph", f = ph_f[1L], w = 500.0)
  ))
  sol_res <- run_par(sol_tasks, function(tk) {{
    pts_c <- terra::vect(data.frame(longitude = c_lon, latitude = c_lat), geom = c("longitude", "latitude"), crs = "EPSG:4326")
    r_s <- terra::rast(tk$f); bp <- terra::project(terra::buffer(pts_c, width = tk$w), terra::crs(r_s))
    if (tk$kind == "bd") return(list(kind = "bd", v = terra::extract(r_s, bp, fun = function(x) {{ xf <- x[is.finite(x)]; if (length(xf)==0L) NA_real_ else min(xf) }})[[2L]]))
    if (tk$kind == "cf") return(list(kind = "cf", v = terra::extract(r_s, bp, fun = function(x) {{ xf <- x[is.finite(x)]; if (length(xf)==0L) NA_real_ else max(xf) }})[[2L]]))
    q10 <- terra::extract(r_s, bp, fun = function(x) {{ xf <- x[is.finite(x)]; if (length(xf)==0L) NA_real_ else as.numeric(quantile(xf, 0.10)) }})[[2L]]
    q90 <- terra::extract(r_s, bp, fun = function(x) {{ xf <- x[is.finite(x)]; if (length(xf)==0L) NA_real_ else as.numeric(quantile(xf, 0.90)) }})[[2L]]
    list(kind = "ph", q10 = q10, q90 = q90)
  }})
  for (el in sol_res) if (is.list(el)) {{
    if (el$kind == "bd") {{ ok <- is.finite(el$v) & el$v >= 0; out$min_bedrock_depth_buffer_cm[c_idx[ok]] <- round(pmin(200, pmax(0, el$v[ok])), 1)
    }} else if (el$kind == "cf") {{ ok <- is.finite(el$v) & el$v >= 0; out$max_cfvo_buffer_pct[c_idx[ok]] <- round(pmin(100, pmax(0, el$v[ok])), 1)
    }} else if (el$kind == "ph") {{
      fq <- el$q10[is.finite(el$q10)]; mq <- if (length(fq) > 0L) median(fq) else 0.0
      sc <- if (mq > 100) 100.0 else if (mq > 14.5) 10.0 else 1.0
      out$ph_q10_buffer[c_idx[is.finite(el$q10)]] <- round(el$q10[is.finite(el$q10)] / sc, 2); out$ph_q90_buffer[c_idx[is.finite(el$q90)]] <- round(el$q90[is.finite(el$q90)] / sc, 2)
    }}
  }}
}}

# 4. 500 m 3DEP Topographic Ruggedness Index (TRI) & elevation range (parallelized by 1x1 deg tile)
dem_dir <- file.path(env_dir, "dem_3dep_30m")
if (length(v_idx) > 0L && dir.exists(dem_dir)) {{
  dem_f <- list.files(dem_dir, pattern = "^[NS][0-9]{{2}}[EW][0-9]{{3}}\\\\.tif$", full.names = TRUE, ignore.case = TRUE)
  if (length(dem_f) > 0L) {{
    stems <- toupper(sub("\\\\.tif$", "", basename(dem_f), ignore.case = TRUE))
    tmap <- setNames(dem_f, stems)
    pt_t <- sprintf("%s%02d%s%03d", ifelse(floor(pts$latitude[v_idx]) >= 0, "N", "S"), abs(as.integer(floor(pts$latitude[v_idx]))),
                    ifelse(floor(pts$longitude[v_idx]) >= 0, "E", "W"), abs(as.integer(floor(pts$longitude[v_idx]))))
    matched <- intersect(unique(pt_t), names(tmap))
    run_tile <- function(tid) {{
      rs_i <- v_idx[pt_t == tid]
      r <- tryCatch(terra::rast(tmap[[tid]]), error = function(e) NULL); if (is.null(r)) return(NULL)
      pv <- terra::vect(pts[rs_i, c("longitude", "latitude"), drop = FALSE], geom = c("longitude", "latitude"), crs = "EPSG:4326")
      bv <- terra::project(terra::buffer(pv, width = 500.0), terra::crs(r))
      ex <- terra::ext(bv); rc <- tryCatch(terra::crop(r, terra::ext(ex[1]-0.01, ex[2]+0.01, ex[3]-0.01, ex[4]+0.01)), error = function(e) r)
      tri_r <- tryCatch(terra::terrain(rc, v = "TRI"), error = function(e) NULL)
      tri_v <- if (!is.null(tri_r)) suppressWarnings(as.numeric(terra::extract(tri_r, bv, fun = mean, na.rm = TRUE)[[2L]])) else rep(NA_real_, length(rs_i))
      rng_v <- suppressWarnings(as.numeric(terra::extract(rc, bv, fun = function(x) {{ xf <- x[is.finite(x)]; if (length(xf)<2L) NA_real_ else max(xf) - min(xf) }})[[2L]]))
      list(idx = rs_i, tri = round(tri_v, 3), rng = round(rng_v, 2))
    }}
    res_l <- run_par(matched, run_tile)
    for (el in res_l) if (is.list(el) && length(el$idx) > 0L) {{
      ok1 <- is.finite(el$tri); if (any(ok1)) out$topo_tri_500m[el$idx[ok1]] <- el$tri[ok1]
      ok2 <- is.finite(el$rng); if (any(ok2)) out$topo_elev_range_500m[el$idx[ok2]] <- el$rng[ok2]
    }}
  }}
}}
data.table::fwrite(out, "{out_csv.as_posix()}", na = "")
cat("BACKFILL_ROWS=", nrow(out), "\\n", sep = "")
"""
    with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False, encoding="utf-8") as tf:
        tf.write(r_script)
        tf_path = Path(tf.name)
    try:
        proc = subprocess.run([rscript, "--vanilla", str(tf_path)], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"R raster backfill failed (rc={proc.returncode}): {proc.stderr[-600:]}")
        return True
    finally:
        tf_path.unlink(missing_ok=True)


def repair_environmental_cache(
    db_path: Path = PROJECT_ROOT / "data" / "plantmatics.sqlite",
    env_dir: Path = PROJECT_ROOT / "data" / "environmental",
    backup_path: Optional[Path] = None,
    workers: Optional[int] = None,
    skip_raster_backfill: bool = False,
) -> Dict[str, Any]:
    """Back up SQLite when requested, repair SSURGO outcrop/bedrock corruption, and backfill 1 km CHELSA + 500 m buffers."""
    eff_workers = int(workers) if workers is not None else resolve_max_workers()
    if backup_path is not None and not backup_path.exists():
        backup_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_bk = backup_path.with_suffix(".sqlite.tmp")
        src_con = sqlite3.connect(str(db_path))
        dst_con = sqlite3.connect(str(tmp_bk))
        with dst_con:
            src_con.backup(dst_con)
        dst_con.close()
        src_con.close()
        tmp_bk.replace(backup_path)

    conn = get_db_connection(db_path)
    init_db_schema(conn)
    existing_cols = {r[1] for r in conn.execute("PRAGMA table_info(environmental_cache)").fetchall()}
    for col_nm, col_t in (
        ("topo_tri_500m", "REAL"),
        ("topo_elev_range_500m", "REAL"),
        ("climate_source", "TEXT"),
    ):
        if col_nm not in existing_cols:
            conn.execute(f"ALTER TABLE environmental_cache ADD COLUMN {col_nm} {col_t};")
            existing_cols.add(col_nm)
    conn.commit()

    ss_map = _load_ssurgo_batch_records(env_dir / "ssurgo_cache")
    conn.row_factory = sqlite3.Row
    rows = [dict(r) for r in conn.execute("SELECT * FROM environmental_cache").fetchall()]
    if not rows:
        conn.close()
        return {"rows": 0, "outcrops_repaired": 0}

    raster_map: Dict[str, Dict[str, Any]] = {}
    if not skip_raster_backfill:
        with tempfile.TemporaryDirectory(prefix="env_repair_") as td:
            pts_csv = Path(td) / "pts.csv"
            out_csv = Path(td) / "out.csv"
            with pts_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["lat_lon_key", "latitude", "longitude"])
                for r in rows:
                    w.writerow([r["lat_lon_key"], r.get("latitude", ""), r.get("longitude", "")])
            _run_r_raster_backfill(pts_csv, out_csv, env_dir, workers=eff_workers)
            with out_csv.open("r", encoding="utf-8", newline="") as fh:
                for rr in csv.DictReader(fh):
                    raster_map[str(rr["lat_lon_key"])] = rr

    n_outcrop_on, n_bedrock_ss, n_chelsa = 0, 0, 0
    upd_cols = [
        "musym", "muname", "taxsuborder", "taxgreatgroup", "is_rock_outcrop", "outcrop_class",
        "ssurgo_rock_outcrop_pct", "ssurgo_lithic_series_pct", "ssurgo_bedrock_depth_cm",
        "ssurgo_aws_0_50cm", "fine_bedrock_depth_cm", "is_azonal_lithology",
        "min_bedrock_depth_buffer_cm", "max_cfvo_buffer_pct", "ph_q10_buffer", "ph_q90_buffer",
        "azonal_lithology_presence_buffer", "topo_tri_500m", "topo_elev_range_500m", "climate_source",
        *WC_BIO_COLUMNS, "soil_ph", "soil_sand", "soil_clay", "soil_silt", "soil_cec", "soil_cfvo", "soil_bulk_density",
    ]
    upd_cols = [c for c in upd_cols if c in existing_cols]
    set_sql = ", ".join(f"{c} = ?" for c in upd_cols)
    sql_upd = f"UPDATE environmental_cache SET {set_sql} WHERE lat_lon_key = ?;"

    batch_vals: List[Tuple[Any, ...]] = []
    for r in rows:
        llk = str(r["lat_lon_key"])
        cat = str(r.get("catalogNumber") or "").strip()
        ss = ss_map.get(cat, {})
        rb = raster_map.get(llk, {})

        raw_mu = str(r.get("muname") or "").strip()
        is_poisoned_legacy = raw_mu in _SYNTHETIC_LEGACY_MUNAMES and not ss.get("_has_full_sda") and not ss.get("muname")
        if is_poisoned_legacy:
            muname, musym, taxsub, taxgg = "", "", "", ""
            ro_pct, lith_pct, ss_bed = None, 0.0, None
            ex_out_flag, ex_out_cls = False, "Non-outcrop matrix"
        elif ss.get("muname") or ss.get("_has_full_sda"):
            muname = str(ss.get("muname") or "").strip()
            musym = str(ss.get("musym") or "").strip()
            taxsub = str(ss.get("taxsuborder") or "").strip()
            taxgg = str(ss.get("taxgreatgroup") or "").strip()
            ro_pct = ss.get("ssurgo_rock_outcrop_pct") if ss.get("ssurgo_rock_outcrop_pct") is not None else _to_float(r.get("ssurgo_rock_outcrop_pct"))
            lith_pct = ss.get("ssurgo_lithic_series_pct")
            ss_bed = ss.get("ssurgo_bedrock_depth_cm") if ss.get("ssurgo_bedrock_depth_cm") is not None else _to_float(r.get("ssurgo_bedrock_depth_cm"))
            ex_out_flag = ss.get("is_rock_outcrop")
            ex_out_cls = str(ss.get("outcrop_class") or "").strip()
        else:
            muname, musym = raw_mu, str(r.get("musym") or "").strip()
            taxsub, taxgg = str(r.get("taxsuborder") or "").strip(), str(r.get("taxgreatgroup") or "").strip()
            ro_pct, lith_pct = _to_float(r.get("ssurgo_rock_outcrop_pct")), _to_float(r.get("ssurgo_lithic_series_pct"))
            ss_bed = _to_float(r.get("ssurgo_bedrock_depth_cm"))
            ex_out_flag, ex_out_cls = _to_bool(r.get("is_rock_outcrop")), str(r.get("outcrop_class") or "").strip()
        sol_bed = _to_float(r.get("solus_resdept_cm"))
        aws50 = ss.get("ssurgo_aws_0_50cm") if ss.get("ssurgo_aws_0_50cm") is not None else _to_float(r.get("ssurgo_aws_0_50cm"))
        sgmc_l = str(r.get("sgmc_lithology_class") or "").strip()

        # Recompute SSURGO-first bedrock (0 cm when >= 15% exposed rock outcrop)
        ss_bed_eff = 0.0 if (ro_pct is not None and ro_pct >= 15.0 and (ss_bed is None or ss_bed > 50.0)) else ss_bed
        if ss_bed_eff is not None:
            fine_bed = round(min(200.0, max(0.0, ss_bed_eff)), 1)
            n_bedrock_ss += 1
        elif sol_bed is not None:
            fine_bed = round(min(200.0, max(0.0, sol_bed)), 1)
        else:
            fine_bed = _to_float(r.get("fine_bedrock_depth_cm"))

        is_out, ocl = _classify_outcrop_row(
            muname, taxsub, taxgg, sgmc_l, ro_pct, ss_bed_eff,
            _to_float(r.get("fine_soil_ph")), _to_float(r.get("fine_soil_sand")), _to_float(r.get("fine_soil_cec")),
            existing_outcrop_flag=ex_out_flag,
            existing_outcrop_class=ex_out_cls,
        )
        if is_out == 1:
            n_outcrop_on += 1
        if lith_pct is None:
            lith_pct = 50.0 if (is_out == 1 and (ro_pct is None or ro_pct < 15.0)) else 0.0

        is_az = int(
            (sgmc_l == "Ultramafic_Serpentine")
            or (
                sgmc_l in ("Ultramafic_Serpentine", "Mafic_Igneous_Metamorphic", "Carbonate_Calcareous", "Felsic_Granitic_Gneiss")
                and (is_out == 1 or (ro_pct is not None and ro_pct >= 15.0) or (fine_bed is not None and fine_bed <= 50.0))
            )
        )
        min_bd_buf = _to_float(rb.get("min_bedrock_depth_buffer_cm"))
        if min_bd_buf is None:
            min_bd_buf = _to_float(r.get("min_bedrock_depth_buffer_cm"))
        if fine_bed is not None and (min_bd_buf is None or fine_bed < min_bd_buf):
            min_bd_buf = fine_bed
        az_buf = int(bool(is_az or is_out or (ro_pct is not None and ro_pct >= 15.0) or (min_bd_buf is not None and min_bd_buf <= 40.0)))

        rec: Dict[str, Any] = {
            "musym": musym or None, "muname": muname or None,
            "taxsuborder": taxsub or None, "taxgreatgroup": taxgg or None,
            "is_rock_outcrop": is_out, "outcrop_class": ocl,
            "ssurgo_rock_outcrop_pct": ro_pct, "ssurgo_lithic_series_pct": lith_pct,
            "ssurgo_bedrock_depth_cm": ss_bed_eff, "ssurgo_aws_0_50cm": aws50,
            "fine_bedrock_depth_cm": fine_bed, "is_azonal_lithology": is_az,
            "min_bedrock_depth_buffer_cm": min_bd_buf,
            "max_cfvo_buffer_pct": _to_float(rb.get("max_cfvo_buffer_pct")) if rb.get("max_cfvo_buffer_pct") else _to_float(r.get("max_cfvo_buffer_pct")),
            "ph_q10_buffer": _to_float(rb.get("ph_q10_buffer")) if rb.get("ph_q10_buffer") else _to_float(r.get("ph_q10_buffer")),
            "ph_q90_buffer": _to_float(rb.get("ph_q90_buffer")) if rb.get("ph_q90_buffer") else _to_float(r.get("ph_q90_buffer")),
            "azonal_lithology_presence_buffer": az_buf,
            "topo_tri_500m": _to_float(rb.get("topo_tri_500m")) if rb.get("topo_tri_500m") else _to_float(r.get("topo_tri_500m")),
            "topo_elev_range_500m": _to_float(rb.get("topo_elev_range_500m")) if rb.get("topo_elev_range_500m") else _to_float(r.get("topo_elev_range_500m")),
            "climate_source": (rb.get("climate_source") or "").strip() or r.get("climate_source") or "WorldClim_v2.1_2.5m",
        }
        if rec["climate_source"] == "CHELSA_v2.1_1km":
            n_chelsa += 1
        for bc in WC_BIO_COLUMNS:
            v_new = _to_float(rb.get(bc))
            rec[bc] = v_new if v_new is not None else _to_float(r.get(bc))
        for sc in ("soil_ph", "soil_sand", "soil_clay", "soil_silt", "soil_cec", "soil_cfvo", "soil_bulk_density"):
            v_new = _to_float(rb.get(sc))
            rec[sc] = v_new if v_new is not None else _to_float(r.get(sc))
        batch_vals.append(tuple(rec[c] for c in upd_cols) + (llk,))

    with conn:
        conn.executemany(sql_upd, batch_vals)
    # Sync fine_grain_edaphic_cache.csv atomically from repaired SQLite environmental_cache
    all_repaired = [dict(r) for r in conn.execute("SELECT * FROM environmental_cache").fetchall()]
    conn.close()
    fg_csv = env_dir / "fine_grain_edaphic_cache.csv"
    if all_repaired:
        tmp_fg = fg_csv.with_suffix(".csv.tmp")
        cols_fg = list(all_repaired[0].keys())
        with tmp_fg.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols_fg)
            w.writeheader()
            w.writerows(all_repaired)
        tmp_fg.replace(fg_csv)

    return {
        "rows": len(rows),
        "outcrops_flagged": n_outcrop_on,
        "bedrock_ssurgo_primary": n_bedrock_ss,
        "chelsa_1km_rows": n_chelsa,
        "backup_path": str(backup_path) if backup_path else None,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Repair SQLite environmental_cache SSURGO outcrop/bedrock fields and backfill CHELSA 1 km + 500 m buffers.")
    ap.add_argument("--db", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--env-dir", type=Path, default=PROJECT_ROOT / "data" / "environmental")
    ap.add_argument("--backup-db", "--backup", dest="backup", type=Path, default=None)
    ap.add_argument("-j", "--workers", type=int, default=None)
    ap.add_argument("--skip-raster-backfill", action="store_true", default=False)
    args = ap.parse_args(argv)
    res = repair_environmental_cache(
        db_path=args.db, env_dir=args.env_dir, backup_path=args.backup,
        workers=args.workers, skip_raster_backfill=args.skip_raster_backfill,
    )
    print(f"[Repair Environmental Cache] Complete: {res}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
