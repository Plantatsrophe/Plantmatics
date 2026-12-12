"""
Zero-tolerance read-only SQLite data-curation and relational-hygiene auditor
consumed by `check-env --strict-db`, `curate_and_harden_sqlite_db.py`, and CI tests.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import date
import os
from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, List, Optional, Set, Tuple

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.schema.db_schema_vouchers_rebuild import _CANONICAL_VOUCHERS_COLS
from plantmatics.harvest.curation.step01_catalog_dedup_utils import (
    collector_matches_determiner,
    is_symbiota_batch_zero_date,
)
from plantmatics.harvest.spatial.step01_coord_consensus_utils import evaluate_polygon_admin_mismatch
from plantmatics.harvest.authority.step01_determiner_surnames import (
    _INVALID_INSTITUTION_CODES,
    _has_non_person_determination_token,
    _is_missing_identified_by,
)
from plantmatics.harvest.spatial.usda_plants_ranges import load_us_county_spatial_graph

PROJECT_ROOT = Path(__file__).resolve().parents[3]


def _has_valid_ymd(yr: Any, mo: Any, dy: Any) -> bool:
    if yr is None or mo is None or dy is None:
        return False
    try:
        y_i, m_i, d_i = int(yr), int(mo), int(dy)
        if not (1700 <= y_i <= 2100 and 1 <= m_i <= 12 and 1 <= d_i <= 31):
            return False
        date(y_i, m_i, d_i)
        return True
    except (TypeError, ValueError):
        return False


def audit_sqlite_database_integrity(
    db_path: Path,
    workspace_root: Path = PROJECT_ROOT,
    check_webp_files: bool = True,
) -> Dict[str, Any]:
    """
    Execute a comprehensive read-only curation audit on `plantmatics.sqlite`.
    Returns `{"passed": bool, "violations": Dict[str, int], "samples": Dict[str, List[str]], "summary": Dict[str, int]}`.
    """
    db_p = Path(db_path).resolve()
    ws_root = Path(workspace_root).resolve()
    if not db_p.is_file():
        return {
            "passed": False,
            "violations": {"missing_database_file": 1},
            "samples": {"missing_database_file": [str(db_p)]},
            "summary": {"total_vouchers": 0},
        }

    us_sg = load_us_county_spatial_graph(allow_download=False)
    conn = sqlite3.connect(f"file:{db_p.as_posix()}?mode=ro", uri=True, timeout=30.0)
    conn.row_factory = sqlite3.Row
    try:
        integ_row = conn.execute("PRAGMA integrity_check;").fetchone()
        integ_ok = bool(integ_row and str(integ_row[0]).strip().lower() == "ok")
        fk_rows = conn.execute("PRAGMA foreign_key_check;").fetchall()

        v_cols = [str(r[1]) for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()]
        v_col_set = set(v_cols)
        canon_set = set(_CANONICAL_VOUCHERS_COLS)
        zombie_cols = sorted(v_col_set - canon_set)
        missing_cols = sorted(canon_set - v_col_set)

        v_rows = conn.execute("SELECT * FROM vouchers;").fetchall()
        bare_num: List[str] = []
        missing_webp: List[str] = []
        bad_ident: List[str] = []
        bad_author_stamp: List[str] = []
        missing_doy: List[str] = []
        oob_coords: List[str] = []
        poly_jobs: List[Tuple[str, float, float, str, str]] = []
        sha_buckets: Dict[str, List[str]] = {}
        ek_num_buckets: Dict[Tuple[str, str], List[str]] = {}
        ek_taxa: Dict[str, Set[str]] = {}
        ek_rows: Dict[str, List[sqlite3.Row]] = {}

        raw_dir = ws_root / "data" / "raw_vouchers"
        raw_files_set: Set[str] = set()
        if check_webp_files and raw_dir.is_dir():
            with os.scandir(raw_dir) as it_d:
                raw_files_set = {e.name for e in it_d if e.is_file()}

        for r in v_rows:
            cat = str(r["catalogNumber"] or "").strip()
            inst = str(r["institutionCode"] or "").strip().upper()
            if re.fullmatch(r"\d+", cat) and inst not in _INVALID_INSTITUTION_CODES:
                bare_num.append(f"{cat} ({inst})")

            if check_webp_files and f"{cat}.webp" not in raw_files_set:
                img_rel = str(r["image_path"] or f"data/raw_vouchers/{cat}.webp").strip()
                img_p = Path(img_rel) if Path(img_rel).is_absolute() else (ws_root / img_rel)
                if not img_p.is_file():
                    missing_webp.append(cat)

            sha_v = str(r["image_sha256"] or "").strip() if "image_sha256" in v_col_set else ""
            if sha_v:
                sha_buckets.setdefault(sha_v, []).append(cat)

            id_by = str(r["identifiedBy"] or "").strip()
            if id_by and (_is_missing_identified_by(id_by) or _has_non_person_determination_token(id_by)):
                bad_ident.append(f"{cat}: {id_by}")

            tier = str(r["determiner_tier"] or "").strip()
            dt_raw = str(r["date_identified_raw"] or "").strip() if "date_identified_raw" in v_col_set else ""
            id_yr = r["identification_year"] if "identification_year" in v_col_set else None
            if tier == "Tier_1b_Author_Hypothesis" and not collector_matches_determiner(r["recordedBy"], id_by):
                if is_symbiota_batch_zero_date(dt_raw) or (id_yr is None and not dt_raw):
                    bad_author_stamp.append(cat)

            if _has_valid_ymd(r["year"], r["month"], r["day"]) and r["doy"] is None:
                missing_doy.append(cat)

            lat, lon = r["decimalLatitude"], r["decimalLongitude"]
            is_q = bool(r["is_centroid_or_inst_coord"] in {1, True, "1"}) if "is_centroid_or_inst_coord" in v_col_set else False
            if lat is not None or lon is not None:
                if lat is None or lon is None or not (-90.0 <= float(lat) <= 90.0 and -180.0 <= float(lon) <= 180.0) or (
                    abs(float(lat)) < 0.01 and abs(float(lon)) < 0.01
                ):
                    oob_coords.append(cat)
                elif not is_q:
                    poly_jobs.append((cat, float(lat), float(lon), str(r["county"] or ""), str(r["stateProvince"] or "")))

            ek = str(r["exsiccatae_key"] or "").strip()
            rec_num = str(r["recordNumber"] or "").strip().lower()
            sp_s = str(r["species_standardized"] or "").strip()
            m_bnum = re.search(r"(\d{4,})$", cat)
            if ek and not ek.startswith("singleton_") and "_sn_" not in ek and m_bnum:
                ek_num_buckets.setdefault((ek, m_bnum.group(1).lstrip("0") or "0"), []).append(cat)
            if ek and not ek.startswith("singleton_") and "_sn_" not in ek and rec_num not in {"", "s.n.", "s.n", "sn"} and sp_s:
                ek_taxa.setdefault(ek, set()).add(sp_s)
                ek_rows.setdefault(ek, []).append(r)

        def _check_poly(job: Tuple[str, float, float, str, str]) -> Optional[str]:
            c_j, la_j, lo_j, co_j, st_j = job
            bad_p, reason_p = evaluate_polygon_admin_mismatch(la_j, lo_j, county=co_j, state_prov=st_j, us_spatial_graph=us_sg)
            return f"{c_j} ({reason_p})" if bad_p else None

        poly_w = min(resolve_max_workers(default=16, cap=16), len(poly_jobs)) if len(poly_jobs) >= 16 else 1
        if poly_w > 1:
            with ThreadPoolExecutor(max_workers=poly_w) as p_pool:
                poly_mismatch = [m for m in p_pool.map(_check_poly, poly_jobs) if m is not None]
        else:
            poly_mismatch = [m for job in poly_jobs if (m := _check_poly(job)) is not None]

        dup_sha = [f"{sha[:12]}:{','.join(cs)}" for sha, cs in sha_buckets.items() if len(cs) > 1]
        dup_phys_bc = [f"{ek}:{','.join(cs)}" for (ek, _), cs in ek_num_buckets.items() if len(cs) > 1]

        unflagged_ek_conf: List[str] = []
        for ek, tset in ek_taxa.items():
            if len(tset) >= 2:
                grp = ek_rows[ek]
                if not any(bool(gr["exsiccatae_taxonomic_conflict"]) for gr in grp):
                    unflagged_ek_conf.append(ek)

        env_oob: List[str] = []
        tbls = {str(x[0]) for x in conn.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        if "environmental_cache" in tbls:
            for er in conn.execute("SELECT lat_lon_key, latitude, longitude FROM environmental_cache;").fetchall():
                elat, elon = er["latitude"], er["longitude"]
                if elat is None or elon is None or (abs(float(elat)) < 0.01 and abs(float(elon)) < 0.01) or float(elat) < 14.0 or float(elon) > -45.0:
                    env_oob.append(str(er["lat_lon_key"]))

        violations: Dict[str, int] = {
            "sqlite_integrity_failed": 0 if integ_ok else 1,
            "foreign_key_orphans": len(fk_rows),
            "zombie_vouchers_columns": len(zombie_cols),
            "missing_vouchers_columns": len(missing_cols),
            "bare_numeric_catalog_ids": len(bare_num),
            "duplicate_scan_sha256": len(dup_sha),
            "duplicate_physical_barcodes": len(dup_phys_bc),
            "missing_webp_scans": len(missing_webp),
            "non_person_identified_by": len(bad_ident),
            "symbiota_batch_author_stamps": len(bad_author_stamp),
            "missing_doy_with_full_ymd": len(missing_doy),
            "null_island_or_oob_coords": len(oob_coords) + len(env_oob),
            "unquarantined_polygon_mismatches": len(poly_mismatch),
            "unflagged_exsiccatae_conflicts": len(unflagged_ek_conf),
        }
        samples: Dict[str, List[str]] = {
            "foreign_key_orphans": [str(tuple(x)) for x in fk_rows[:5]],
            "zombie_vouchers_columns": zombie_cols[:10],
            "missing_vouchers_columns": missing_cols[:10],
            "bare_numeric_catalog_ids": bare_num[:10],
            "duplicate_scan_sha256": dup_sha[:10],
            "duplicate_physical_barcodes": dup_phys_bc[:10],
            "missing_webp_scans": missing_webp[:10],
            "non_person_identified_by": bad_ident[:10],
            "symbiota_batch_author_stamps": bad_author_stamp[:10],
            "missing_doy_with_full_ymd": missing_doy[:10],
            "null_island_or_oob_coords": (oob_coords + env_oob)[:10],
            "unquarantined_polygon_mismatches": poly_mismatch[:10],
            "unflagged_exsiccatae_conflicts": unflagged_ek_conf[:10],
        }
        n_runs = conn.execute("SELECT COUNT(*) FROM pipeline_runs;").fetchone()[0] if "pipeline_runs" in tbls else 0
        n_leaves = conn.execute("SELECT COUNT(*) FROM extracted_leaves;").fetchone()[0] if "extracted_leaves" in tbls else 0
        return {
            "passed": all(v == 0 for v in violations.values()),
            "violations": violations,
            "samples": {k: v for k, v in samples.items() if v},
            "summary": {
                "total_vouchers": len(v_rows),
                "extracted_leaves": int(n_leaves),
                "pipeline_runs": int(n_runs),
            },
        }
    finally:
        conn.close()


__all__ = ("audit_sqlite_database_integrity",)
