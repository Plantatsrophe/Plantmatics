"""
Helper functions for merging bare-numeric vs. prefixed `catalogNumber` rows,
hashing and deduplicating `.webp` scans, and indexing SERNEC DwC-A histories.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, List, Tuple

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.harvest.curation.step01_catalog_dedup_utils import (
    canonicalize_voucher_catalog_number, compute_file_sha256,
    normalize_huh_harvard_barcode, select_canonical_duplicate_winner,
)
from plantmatics.harvest.spatial.step01_coord_consensus_utils import _append_audit_flag
from plantmatics.harvest.authority.step01_determiner_surnames import _INVALID_INSTITUTION_CODES
from plantmatics.harvest.intake.step01_sernec_dwca_intake import (
    _build_identification_history_maps,
    _clean_val,
    _read_dwca_member,
    discover_sernec_dwca_bundles,
)

TIER_B_CAT_TABLES: Tuple[str, ...] = (
    "run_active_cohort", "leaf_efa_harmonics", "otu_morphometrics",
    "spatial_rf_predictions", "curation_triage",
)


def merge_or_rename_catalog_id(
    conn: sqlite3.Connection,
    old_cat: str,
    new_cat: str,
    raw_dir: Path,
    winner_exists: bool,
    remap_pairs: List[Tuple[str, str]],
) -> None:
    """Atomically rename `old_cat -> new_cat` or merge `old_cat` into an existing `new_cat` row."""
    if old_cat == new_cat:
        return
    old_webp = raw_dir / f"{old_cat}.webp"
    new_webp = raw_dir / f"{new_cat}.webp"
    if old_webp.is_file() and not new_webp.is_file():
        old_webp.rename(new_webp)
    elif old_webp.is_file() and new_webp.is_file():
        old_webp.unlink()
    remap_pairs.append((old_cat, new_cat))

    if not winner_exists:
        conn.execute(
            "UPDATE vouchers SET catalogNumber = ?, image_path = ? WHERE catalogNumber = ?;",
            (new_cat, f"data/raw_vouchers/{new_cat}.webp", old_cat),
        )
        conn.execute("UPDATE plant_individuals SET catalogNumber = ? WHERE catalogNumber = ?;", (new_cat, old_cat))
        conn.execute(
            "UPDATE extracted_leaves SET catalogNumber = ?, shape_id = CASE "
            "WHEN shape_id LIKE (? || '%') THEN (? || SUBSTR(shape_id, LENGTH(?) + 1)) ELSE shape_id END "
            "WHERE catalogNumber = ?;",
            (new_cat, old_cat, new_cat, old_cat, old_cat),
        )
        conn.execute("UPDATE voucher_reproductive_phenology SET catalogNumber = ? WHERE catalogNumber = ?;", (new_cat, old_cat))
        return

    w_leaves = conn.execute("SELECT COUNT(*) FROM extracted_leaves WHERE catalogNumber = ?;", (new_cat,)).fetchone()[0]
    l_leaves = conn.execute("SELECT COUNT(*) FROM extracted_leaves WHERE catalogNumber = ?;", (old_cat,)).fetchone()[0]
    if w_leaves == 0 and l_leaves > 0:
        conn.execute("DELETE FROM extracted_leaves WHERE catalogNumber = ?;", (new_cat,))
        conn.execute("DELETE FROM voucher_reproductive_phenology WHERE catalogNumber = ?;", (new_cat,))
        conn.execute("DELETE FROM plant_individuals WHERE catalogNumber = ?;", (new_cat,))
        conn.execute("UPDATE plant_individuals SET catalogNumber = ? WHERE catalogNumber = ?;", (new_cat, old_cat))
        conn.execute(
            "UPDATE extracted_leaves SET catalogNumber = ?, shape_id = CASE "
            "WHEN shape_id LIKE (? || '%') THEN (? || SUBSTR(shape_id, LENGTH(?) + 1)) ELSE shape_id END "
            "WHERE catalogNumber = ?;",
            (new_cat, old_cat, new_cat, old_cat, old_cat),
        )
        conn.execute("UPDATE voucher_reproductive_phenology SET catalogNumber = ? WHERE catalogNumber = ?;", (new_cat, old_cat))
        conn.execute(
            "UPDATE vouchers SET pixels_per_mm = COALESCE(pixels_per_mm, (SELECT pixels_per_mm FROM vouchers WHERE catalogNumber = ?)), "
            "is_calibrated_mm = COALESCE(is_calibrated_mm, (SELECT is_calibrated_mm FROM vouchers WHERE catalogNumber = ?)), "
            "qc_status = CASE WHEN qc_status = 'PASS' THEN 'PASS' ELSE (SELECT qc_status FROM vouchers WHERE catalogNumber = ?) END "
            "WHERE catalogNumber = ?;",
            (old_cat, old_cat, old_cat, new_cat),
        )
    else:
        conn.execute("DELETE FROM extracted_leaves WHERE catalogNumber = ?;", (old_cat,))
        conn.execute("DELETE FROM voucher_reproductive_phenology WHERE catalogNumber = ?;", (old_cat,))
        conn.execute("DELETE FROM plant_individuals WHERE catalogNumber = ?;", (old_cat,))

    for col in ("recordedBy", "recordNumber", "identifiedBy", "locality", "county", "stateProvince", "eventDate", "exsiccatae_key", "type_status"):
        conn.execute(
            f"UPDATE vouchers SET {col} = COALESCE(NULLIF(TRIM({col}), ''), (SELECT {col} FROM vouchers WHERE catalogNumber = ?)) "
            f"WHERE catalogNumber = ?;",
            (old_cat, new_cat),
        )
    conn.execute("DELETE FROM vouchers WHERE catalogNumber = ?;", (old_cat,))


def run_catalog_and_scan_deduplication(
    conn: sqlite3.Connection, ws_root: Path, raw_dir: Path
) -> Dict[str, int]:
    """Canonicalize bare-numeric catalogNumbers, delete imageless ghosts, hash `.webp` scans, and dedup identical scans."""
    if conn.in_transaction:
        conn.commit()
    conn.execute("PRAGMA foreign_keys = OFF;")
    existing_cats = {str(r[0]) for r in conn.execute("SELECT catalogNumber FROM vouchers;").fetchall()}
    remap_pairs: List[Tuple[str, str]] = []
    n_merged_bare = 0
    n_renamed_bare = 0
    for r in conn.execute("SELECT catalogNumber, institutionCode FROM vouchers;").fetchall():
        cat = str(r["catalogNumber"] or "").strip()
        inst = str(r["institutionCode"] or "").strip()
        if not cat or re.search(r"[A-Za-z]", cat) or inst.upper() in _INVALID_INSTITUTION_CODES:
            continue
        target_cat = canonicalize_voucher_catalog_number(cat, inst)
        if target_cat == cat:
            continue
        win_exists = target_cat in existing_cats
        merge_or_rename_catalog_id(conn, cat, target_cat, raw_dir, winner_exists=win_exists, remap_pairs=remap_pairs)
        existing_cats.discard(cat)
        existing_cats.add(target_cat)
        if win_exists:
            n_merged_bare += 1
        else:
            n_renamed_bare += 1
    conn.commit()

    leaf_counts = {
        str(r[0]): int(r[1])
        for r in conn.execute("SELECT catalogNumber, COUNT(*) FROM extracted_leaves GROUP BY catalogNumber;").fetchall()
    }
    ghost_cats: List[str] = []
    webp_paths_by_cat: Dict[str, Path] = {}
    for r in conn.execute("SELECT catalogNumber, image_path FROM vouchers;").fetchall():
        cat = str(r["catalogNumber"]).strip()
        p1 = ws_root / str(r["image_path"] or f"data/raw_vouchers/{cat}.webp")
        p2 = raw_dir / f"{cat}.webp"
        real_p = p2 if p2.is_file() else (p1 if p1.is_file() else None)
        if real_p is None:
            if leaf_counts.get(cat, 0) == 0:
                ghost_cats.append(cat)
        else:
            webp_paths_by_cat[cat] = real_p

    if ghost_cats:
        conn.execute("CREATE TEMP TABLE IF NOT EXISTS _ghost_cats (cat TEXT PRIMARY KEY);")
        conn.execute("DELETE FROM _ghost_cats;")
        conn.executemany("INSERT OR IGNORE INTO _ghost_cats VALUES (?);", [(g,) for g in ghost_cats])
        conn.execute("DELETE FROM plant_individuals WHERE catalogNumber IN (SELECT cat FROM _ghost_cats);")
        for tb in (*TIER_B_CAT_TABLES, "voucher_historical_concepts"):
            conn.execute(f"DELETE FROM {tb} WHERE catalogNumber IN (SELECT cat FROM _ghost_cats);")
        conn.execute("DELETE FROM vouchers WHERE catalogNumber IN (SELECT cat FROM _ghost_cats);")
        conn.execute("DROP TABLE _ghost_cats;")
    conn.commit()

    cats_to_hash = sorted(webp_paths_by_cat.keys())
    with ThreadPoolExecutor(max_workers=max(1, min(resolve_max_workers(default=16, cap=32), len(cats_to_hash)))) as pool:
        digests = list(pool.map(lambda c: (c, compute_file_sha256(webp_paths_by_cat[c])), cats_to_hash))
    sha_map = {c: h for c, h in digests if h}
    conn.executemany(
        "UPDATE vouchers SET image_sha256 = ?, image_path = ? WHERE catalogNumber = ?;",
        [(h, f"data/raw_vouchers/{c}.webp", c) for c, h in sha_map.items() if (raw_dir / f"{c}.webp").is_file()],
    )
    for c, h in sha_map.items():
        if not (raw_dir / f"{c}.webp").is_file():
            conn.execute("UPDATE vouchers SET image_sha256 = ? WHERE catalogNumber = ?;", (h, c))
    conn.commit()

    by_sha: Dict[str, List[Dict[str, Any]]] = {}
    for r in conn.execute("SELECT * FROM vouchers;").fetchall():
        rd = dict(r)
        sh = str(rd.get("image_sha256") or "").strip()
        if sh:
            by_sha.setdefault(sh, []).append(rd)
    has_webp_bool = {c: True for c in webp_paths_by_cat}
    n_sha_dedup = 0
    for grp in by_sha.values():
        if len(grp) < 2:
            continue
        win, losers = select_canonical_duplicate_winner(grp, leaf_counts=leaf_counts, has_webp_on_disk=has_webp_bool)
        win_cat = str(win["catalogNumber"])
        for los in losers:
            merge_or_rename_catalog_id(conn, str(los["catalogNumber"]), win_cat, raw_dir, winner_exists=True, remap_pairs=remap_pairs)
            n_sha_dedup += 1
        conn.execute(
            "UPDATE vouchers SET curation_audit_flags = ? WHERE catalogNumber = ?;",
            (_append_audit_flag(win.get("curation_audit_flags"), "dedup_identical_scan_sha256"), win_cat),
        )
    by_ek_num: Dict[Tuple[str, str], List[Dict[str, Any]]] = {}
    for r in conn.execute("SELECT * FROM vouchers;").fetchall():
        rd = dict(r)
        ek = str(rd.get("exsiccatae_key") or "").strip()
        m_num = re.search(r"(\d{4,})$", str(rd.get("catalogNumber") or "").strip())
        if ek and not ek.startswith("singleton_") and "_sn_" not in ek and m_num:
            by_ek_num.setdefault((ek, m_num.group(1).lstrip("0") or "0"), []).append(rd)
        if (huh_k := normalize_huh_harvard_barcode(rd.get("catalogNumber"), rd.get("institutionCode"))):
            by_ek_num.setdefault(("HUH_BARCODE", huh_k), []).append(rd)
    for grp in by_ek_num.values():
        live_grp = [g for g in grp if conn.execute("SELECT 1 FROM vouchers WHERE catalogNumber = ?;", (str(g["catalogNumber"]),)).fetchone()]
        if len(live_grp) < 2:
            continue
        win, losers = select_canonical_duplicate_winner(live_grp, leaf_counts=leaf_counts, has_webp_on_disk=has_webp_bool)
        win_cat = str(win["catalogNumber"])
        for los in losers:
            merge_or_rename_catalog_id(conn, str(los["catalogNumber"]), win_cat, raw_dir, winner_exists=True, remap_pairs=remap_pairs)
            n_sha_dedup += 1
    if remap_pairs:
        conn.execute("CREATE TEMP TABLE IF NOT EXISTS _cat_remap (old_cat TEXT PRIMARY KEY, new_cat TEXT NOT NULL);")
        conn.execute("DELETE FROM _cat_remap;")
        conn.executemany("INSERT OR REPLACE INTO _cat_remap VALUES (?, ?);", remap_pairs)
        for opt_tbl in ("genomic_samples", "cytological_records", "environmental_cache", "genetic_lineage_assignments"):
            conn.execute(
                f"UPDATE {opt_tbl} SET catalogNumber = (SELECT new_cat FROM _cat_remap WHERE old_cat = {opt_tbl}.catalogNumber) "
                f"WHERE catalogNumber IN (SELECT old_cat FROM _cat_remap);"
            )
        for tb in (*TIER_B_CAT_TABLES, "voucher_historical_concepts"):
            conn.execute(
                f"UPDATE OR IGNORE {tb} SET catalogNumber = (SELECT new_cat FROM _cat_remap WHERE old_cat = {tb}.catalogNumber) "
                f"WHERE catalogNumber IN (SELECT old_cat FROM _cat_remap);"
            )
            conn.execute(f"DELETE FROM {tb} WHERE catalogNumber IN (SELECT old_cat FROM _cat_remap);")
        conn.execute("DROP TABLE _cat_remap;")
    for tb in (*TIER_B_CAT_TABLES, "voucher_historical_concepts"):
        conn.execute(f"DELETE FROM {tb} WHERE catalogNumber NOT IN (SELECT catalogNumber FROM vouchers);")
    if conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='leaf_partial_vestiture';").fetchone():
        conn.execute("DELETE FROM leaf_partial_vestiture WHERE NOT EXISTS (SELECT 1 FROM plant_individuals p WHERE p.catalogNumber = leaf_partial_vestiture.catalogNumber AND p.plant_individual_id = leaf_partial_vestiture.plant_individual_id);")
    conn.commit()
    conn.execute("PRAGMA foreign_keys = ON;")
    return {
        "bare_numeric_merged": n_merged_bare,
        "bare_numeric_renamed": n_renamed_bare,
        "imageless_ghost_rows_deleted": len(ghost_cats),
        "identical_scans_deduped": n_sha_dedup,
    }


def load_sernec_index(workspace_root: Path) -> Dict[str, Dict[str, Any]]:
    """Index local SERNEC DwC-A `occurrences.csv` + `identifications.csv` by upper-case catalogNumber."""
    out: Dict[str, Dict[str, Any]] = {}
    occ_cols = ("id", "institutionCode", "catalogNumber", "scientificName", "identifiedBy", "dateIdentified", "recordedBy")
    id_cols = ("coreid", "id", "identifiedBy", "scientificName", "dateIdentified", "identificationRemarks")
    for bpath in discover_sernec_dwca_bundles(workspace_root):
        occ_df = _read_dwca_member(bpath, ("occurrences.csv", "occurrence.txt"), usecols=occ_cols)
        ident_df = _read_dwca_member(bpath, ("identifications.csv", "identification.txt"), usecols=id_cols)
        hist_map, ident_rows_map = _build_identification_history_maps(ident_df)
        for _, row in occ_df.iterrows():
            cat = _clean_val(row.get("catalogNumber"))
            if not cat:
                continue
            inst, cid = _clean_val(row.get("institutionCode")), _clean_val(row.get("id"))
            entry = {
                "cid": cid, "inst": inst, "scientificName": _clean_val(row.get("scientificName")),
                "identifiedBy": _clean_val(row.get("identifiedBy")),
                "dateIdentified": _clean_val(row.get("dateIdentified")),
                "recordedBy": _clean_val(row.get("recordedBy")),
                "history": hist_map.get(cid, ""), "ident_rows": ident_rows_map.get(cid, []),
            }
            out[cat.upper()] = entry
            out[canonicalize_voucher_catalog_number(cat, inst).upper()] = entry
    return out


__all__ = (
    "TIER_B_CAT_TABLES", "merge_or_rename_catalog_id",
    "run_catalog_and_scan_deduplication", "load_sernec_index",
)
