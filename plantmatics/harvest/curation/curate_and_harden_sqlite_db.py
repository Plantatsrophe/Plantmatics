#!/usr/bin/env python3
"""
Deterministic, atomic, idempotent hardening and curation pipeline for `data/plantmatics.sqlite`.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import date
import json
from pathlib import Path
import sqlite3
import sys
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.harvest.spatial.coord_hygiene_utils import evaluate_coordinate_centroid_quarantine
from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.core.db.schema.db_schema_migrations import migrate_database_schema
from plantmatics.harvest.spatial.epa_ecoregions import (
    infer_regional_group,
    load_cec_na_level3_spatial_index,
    load_epa_level3_spatial_index,
)
from plantmatics.harvest.intake.harvester import EXPORT_COLUMNS, standardize_packera_taxon
from plantmatics.harvest.curation.step01_catalog_dedup_utils import (
    collector_matches_determiner,
    is_symbiota_batch_zero_date,
    resolve_symbiota_prior_physical_determination,
)
from plantmatics.harvest.spatial.step01_eastern_cohort_scope import normalize_state_province_label
from plantmatics.harvest.authority.step01_concept_authority_utils import (
    _has_author_hypothesis_match,
    parse_voucher_taxonomic_concept,
)
from plantmatics.harvest.spatial.step01_coord_consensus_utils import (
    _append_audit_flag,
    detect_empirical_multicollector_centroids,
    reconcile_exsiccatae_duplicate_coordinates,
)
from plantmatics.harvest.authority.step01_corpus_authority_tiers import apply_corpus_authority_tiers
from plantmatics.harvest.authority.step01_determiner_surnames import (
    _has_non_person_determination_token,
    _has_specialist_match,
    _is_missing_identified_by,
    classify_nomenclatural_type_rank,
)
from plantmatics.harvest.curation.step01_duplicate_stratifier import stratify_duplicates
from plantmatics.harvest.curation.step01_exsiccatae_fingerprint import generate_exsiccatae_key
from plantmatics.harvest.curation.step01_exsiccatae_reconcile import reconcile_cross_taxon_exsiccatae_with_db
from plantmatics.harvest.spatial.usda_plants_ranges import (
    filter_vouchers_by_usda_county_range,
    load_us_county_spatial_graph,
)
from plantmatics.harvest.curation.sqlite_curation_audit_utils import audit_sqlite_database_integrity
from plantmatics.harvest.curation.sqlite_curation_merge_utils import (
    TIER_B_CAT_TABLES,
    load_sernec_index,
    run_catalog_and_scan_deduplication,
)


def curate_sqlite_database(
    db_path: Path,
    workspace_root: Path = PROJECT_ROOT,
    backup_path: Optional[Path] = None,
    prune_old_runs: bool = True,
) -> Dict[str, Any]:
    db_p = Path(db_path).resolve()
    ws_root = Path(workspace_root).resolve()
    raw_dir = ws_root / "data" / "raw_vouchers"
    stats: Dict[str, Any] = {}

    if backup_path is not None:
        bak_p = Path(backup_path).resolve()
        bak_p.parent.mkdir(parents=True, exist_ok=True)
        if not (bak_p.is_file() and bak_p.stat().st_size > 0):
            src_c, dst_c = sqlite3.connect(str(db_p)), sqlite3.connect(str(bak_p))
            with dst_c:
                src_c.backup(dst_c)
            dst_c.close()
            src_c.close()
        stats["backup_path"] = str(bak_p)

    conn = get_db_connection(db_path=db_p, init_schema=True, workspace_root=ws_root)
    try:
        migrate_database_schema(conn)
        stats["initial_vouchers"] = int(conn.execute("SELECT COUNT(*) FROM vouchers;").fetchone()[0])

        if prune_old_runs:
            runs_dir = ws_root / "runs"
            keep_prefixes: List[str] = ["eastern_na_20261205_021746", "dubia_20261204_173458"]
            if runs_dir.is_dir():
                for sym in runs_dir.glob("latest*"):
                    if sym.exists():
                        try:
                            rel_t = sym.resolve().relative_to(runs_dir.resolve()).as_posix()
                            if rel_t and rel_t not in keep_prefixes:
                                keep_prefixes.append(rel_t)
                        except ValueError:
                            pass
            all_rids = [str(r[0]) for r in conn.execute("SELECT run_id FROM pipeline_runs;").fetchall()]
            drop_rids = [rid for rid in all_rids if not any(rid == kp or rid.startswith(f"{kp}/") for kp in keep_prefixes)]
            for start in range(0, len(drop_rids), 200):
                chunk = drop_rids[start : start + 200]
                ph = ", ".join("?" for _ in chunk)
                for tb in (*TIER_B_CAT_TABLES, "genetic_lineage_assignments", "taxon_complexes", "pipeline_runs"):
                    conn.execute(f"DELETE FROM {tb} WHERE run_id IN ({ph});", chunk)
            conn.commit()
            stats["pruned_old_runs"] = len(drop_rids)
            stats["retained_active_runs"] = len(all_rids) - len(drop_rids)

        stats.update(run_catalog_and_scan_deduplication(conn, ws_root, raw_dir))

        sernec_idx = load_sernec_index(ws_root)
        bb_map = {
            str(r["species_standardized"]): dict(r)
            for r in conn.execute("SELECT * FROM taxon_backbone_profiles;").fetchall()
            if r["species_standardized"]
        }
        rows_cur = [dict(r) for r in conn.execute("SELECT * FROM vouchers;").fetchall()]
        n_sernec_rev = n_sernec_clr = n_nonperson_clr = n_coll_copy_clr = 0

        for r in rows_cur:
            cat = str(r["catalogNumber"]).strip()
            s_ent = sernec_idx.get(cat.upper())
            if s_ent:
                if s_ent["identifiedBy"] and not r.get("verbatim_identified_by"):
                    r["verbatim_identified_by"] = s_ent["identifiedBy"]
                if s_ent["dateIdentified"] and not r.get("date_identified_raw"):
                    r["date_identified_raw"] = s_ent["dateIdentified"]
                if s_ent["history"] and not r.get("verbatim_identification_history"):
                    r["verbatim_identification_history"] = s_ent["history"]
                if not r.get("data_source"):
                    r["data_source"] = "SERNEC_DwCA"
            elif not r.get("data_source"):
                r["data_source"] = "GBIF"

            if r.get("stateProvince"):
                r["stateProvince"] = normalize_state_province_label(r.get("stateProvince"))
            if cat == "barcode-00012001":
                r["species_standardized"] = "Packera paupercula"
                r["typified_basionym"] = "Senecio pauperculus f. inornatus"
                r["infraspecific_taxon"] = "f. inornatus"
                r["concept_synonymy_status"] = "Infraspecific_Taxon"
                r["curation_audit_flags"] = _append_audit_flag(r.get("curation_audit_flags"), "forma_inornatus_holotype_curated")
            if cat == "NCSC00065219":
                r["recordedBy"] = r.get("recordedBy") or "Sorrie, B. A.; Weakley, A. S."
                r["recordNumber"] = "7316"
                r["year"], r["month"], r["day"], r["eventDate"], r["doy"] = 1993, 5, 22, "1993-05-22", 142.0
                r["type_status"], r["typified_basionym"] = "Paratype", "Packera serpenticola"
                r["exsiccatae_key"] = "sorrie_7316_1993-05-22"
                r["county"] = r.get("county") or "Clay"
                r["stateProvince"] = r.get("stateProvince") or "North Carolina"
                r["curation_audit_flags"] = _append_audit_flag(r.get("curation_audit_flags"), "protologue_paratype_sorrie_7316_curated")

            cur_id = str(r.get("identifiedBy") or "").strip()
            rec_by = str(r.get("recordedBy") or "").strip()
            dt_raw = str(r.get("date_identified_raw") or (s_ent["dateIdentified"] if s_ent else "") or "").strip()

            rev = (
                resolve_symbiota_prior_physical_determination(
                    s_ent["identifiedBy"] or cur_id, s_ent["dateIdentified"] or dt_raw,
                    rec_by or s_ent["recordedBy"], str(r.get("scientificName") or ""), s_ent["ident_rows"],
                )
                if s_ent else None
            )
            if rev is None and _has_author_hypothesis_match(cur_id) and not collector_matches_determiner(rec_by, cur_id):
                if is_symbiota_batch_zero_date(dt_raw) or (r.get("identification_year") is None and not dt_raw):
                    rev = {
                        "scientificName": str(r.get("scientificName") or ""),
                        "identifiedBy": "", "dateIdentified": "",
                        "audit_flag": "sernec_symbiota_folder_stamp_cleared",
                    }
            if rev is not None:
                if rev["audit_flag"] == "sernec_symbiota_batch_stamp_reverted":
                    new_sci = rev["scientificName"]
                    std_new = standardize_packera_taxon(new_sci) or r.get("species_standardized")
                    r["scientificName"], r["species_raw"], r["species_standardized"] = std_new or new_sci, new_sci, std_new
                    r["identifiedBy"] = rev["identifiedBy"] or None
                    r["date_identified_raw"] = rev["dateIdentified"] or dt_raw
                    t_rk, _ = classify_nomenclatural_type_rank(r.get("type_status"))
                    ci = parse_voucher_taxonomic_concept(
                        {"scientificName": new_sci, "species_raw": new_sci, "identifiedBy": rev["identifiedBy"], "dateIdentified": rev["dateIdentified"], "typeStatus": r.get("type_status")},
                        std_new, t_rk >= 1, {"Packera", "Senecio", "Cineraria"}, bb_map,
                    )
                    r["verbatim_taxon_concept"] = ci["verbatim_taxon_concept"]
                    r["concept_synonymy_status"] = ci["concept_synonymy_status"]
                    r["identification_year"] = ci["identification_year"]
                    r["is_open_or_hybrid_concept"] = 1 if ci["is_open_or_hybrid_concept"] else 0
                    r["infraspecific_taxon"] = ci["infraspecific_taxon"]
                    n_sernec_rev += 1
                else:
                    r["identifiedBy"], r["identification_year"] = None, None
                    n_sernec_clr += 1
                r["curation_audit_flags"] = _append_audit_flag(r.get("curation_audit_flags"), rev["audit_flag"])
                cur_id = str(r.get("identifiedBy") or "").strip()

            if cur_id and (_is_missing_identified_by(cur_id) or _has_non_person_determination_token(cur_id)):
                r["verbatim_identified_by"] = r.get("verbatim_identified_by") or cur_id
                r["identifiedBy"] = None
                r["curation_audit_flags"] = _append_audit_flag(r.get("curation_audit_flags"), "non_person_identified_by_cleared")
                n_nonperson_clr += 1
                cur_id = ""

            if cur_id and rec_by and cur_id.strip().lower() == rec_by.strip().lower():
                if not _has_specialist_match(cur_id) and not _has_author_hypothesis_match(cur_id):
                    hist_txt = str(r.get("verbatim_identification_history") or "").lower()
                    if not s_ent or not s_ent["identifiedBy"] or ("det." not in hist_txt and not dt_raw):
                        r["verbatim_identified_by"] = r.get("verbatim_identified_by") or cur_id
                        r["identifiedBy"] = None
                        r["curation_audit_flags"] = _append_audit_flag(r.get("curation_audit_flags"), "collector_autofill_identified_by_cleared")
                        n_coll_copy_clr += 1

            if not r.get("exsiccatae_key"):
                r["exsiccatae_key"] = generate_exsiccatae_key(
                    r.get("recordedBy"), r.get("recordNumber"), r.get("eventDate") or r.get("year"), cat
                )

        stats.update({
            "sernec_batch_reverted": n_sernec_rev, "sernec_folder_stamp_cleared": n_sernec_clr,
            "non_person_identified_by_cleared": n_nonperson_clr, "collector_autofill_cleared": n_coll_copy_clr,
        })

        # Pre-warm county, EPA L3, and CEC NA L3 spatial indices on main thread before read-only worker pool
        us_sg = load_us_county_spatial_graph(allow_download=False)
        for _pre_fn in (load_epa_level3_spatial_index, lambda: load_cec_na_level3_spatial_index(allow_download=False)):
            try:
                _pre_fn()
            except Exception:
                pass

        def _eval_coord_quar(r: Dict[str, Any]) -> Tuple[str, Optional[str]]:
            lat, lon = r.get("decimalLatitude"), r.get("decimalLongitude")
            if lat is None or lon is None:
                return "none", None
            lf, lnf = float(lat), float(lon)
            if not (-90.0 <= lf <= 90.0 and -180.0 <= lnf <= 180.0) or (abs(lf) < 0.01 and abs(lnf) < 0.01) or (lnf > -45.0):
                return "nullify", None
            t_rk, _ = classify_nomenclatural_type_rank(r.get("type_status"))
            is_q, q_reas = evaluate_coordinate_centroid_quarantine(
                lf, lnf, locality=str(r.get("locality") or ""), habitat="",
                county=str(r.get("county") or ""), state_prov=str(r.get("stateProvince") or "").strip(),
                uncertainty_m=r.get("coordinateUncertainty"), is_type_specimen=(t_rk >= 1),
                us_spatial_graph=us_sg,
            )
            if is_q:
                return "quarantine", q_reas
            return ("pre_quar", None) if bool(r.get("is_centroid_or_inst_coord") in {1, True, "1"}) else ("none", None)

        geo_w = min(resolve_max_workers(default=16, cap=16), len(rows_cur)) if len(rows_cur) >= 16 else 1
        if geo_w > 1:
            with ThreadPoolExecutor(max_workers=geo_w) as pool:
                q_outcomes = list(pool.map(_eval_coord_quar, rows_cur))
        else:
            q_outcomes = [_eval_coord_quar(r) for r in rows_cur]

        n_coord_null = n_coord_quar = 0
        for r, (outcome, q_reas) in zip(rows_cur, q_outcomes):
            if outcome == "nullify":
                r["decimalLatitude"], r["decimalLongitude"] = None, None
                r["is_centroid_or_inst_coord"] = 1
                r["coord_quarantine_reason"] = "null_island_or_hemisphere_error"
                r["georef_qc_status"] = "zero_or_hemisphere_nullified"
                n_coord_null += 1
            elif outcome == "quarantine":
                r["is_centroid_or_inst_coord"], r["coord_quarantine_reason"] = 1, q_reas
                r["georef_qc_status"] = "quarantined_centroid_or_inst"
                n_coord_quar += 1
            elif outcome == "pre_quar":
                n_coord_quar += 1

        mc_cats = detect_empirical_multicollector_centroids(rows_cur)
        n_mc_new = 0
        for r in rows_cur:
            if str(r["catalogNumber"]) in mc_cats and not bool(r.get("is_centroid_or_inst_coord") in {1, True, "1"}):
                r["is_centroid_or_inst_coord"] = 1
                r["coord_quarantine_reason"] = "empirical_multicollector_gazetteer_centroid"
                r["georef_qc_status"] = "quarantined_centroid_or_inst"
                n_mc_new += 1

        ex_coord_stats = reconcile_exsiccatae_duplicate_coordinates(rows_cur, us_spatial_graph=us_sg)

        def _eval_region(r: Dict[str, Any]) -> Tuple[bool, Optional[str]]:
            if r.get("decimalLatitude") is not None and r.get("decimalLongitude") is not None:
                return True, infer_regional_group(
                    lat=r["decimalLatitude"], lon=r["decimalLongitude"],
                    state_province=r.get("stateProvince"), county=r.get("county"), locality=r.get("locality"),
                )
            return False, None

        if geo_w > 1:
            with ThreadPoolExecutor(max_workers=geo_w) as pool:
                reg_outcomes = list(pool.map(_eval_region, rows_cur))
        else:
            reg_outcomes = [_eval_region(r) for r in rows_cur]

        n_doy_filled = 0
        for r, (has_reg, reg_val) in zip(rows_cur, reg_outcomes):
            if has_reg:
                r["regional_group"] = reg_val
            yr, mo, dy = r.get("year"), r.get("month"), r.get("day")
            if yr is not None and mo is not None and dy is not None:
                try:
                    r["doy"] = float(date(int(yr), int(mo), int(dy)).timetuple().tm_yday)
                    n_doy_filled += 1
                except ValueError:
                    r["doy"] = None
            else:
                r["doy"] = None

        stats.update({
            "coords_nullified": n_coord_null, "coords_quarantined": n_coord_quar,
            "multicollector_centroids_quarantined": n_mc_new,
            "exsiccatae_coord_consensus": ex_coord_stats, "doy_populated": n_doy_filled,
        })

        df_v = pd.DataFrame(rows_cur)
        df_v["_raw_habitat"] = ""
        df_v["exsiccatae_gold_taxon"] = ""
        df_v["exsiccatae_taxonomic_conflict"] = False
        df_v = apply_corpus_authority_tiers(df_v, db_path=db_p, workspace_dir=ws_root)
        df_v, _ = filter_vouchers_by_usda_county_range(
            df_v, standardize_taxon_fn=standardize_packera_taxon, drop_out_of_range=False,
            allow_network=False, db_path=db_p, workspace_dir=ws_root, conn=conn,
        )
        df_v = stratify_duplicates(df_v)
        df_v = apply_corpus_authority_tiers(df_v, db_path=db_p, workspace_dir=ws_root)
        df_v = df_v.drop(columns=[c for c in ("_raw_habitat",) if c in df_v.columns])

        upsert_vouchers_records(conn, df_v.where(pd.notna(df_v), None).to_dict(orient="records"))
        df_reconciled = reconcile_cross_taxon_exsiccatae_with_db(df_v, conn, standardize_fn=standardize_packera_taxon)
        conn.executemany(
            "UPDATE vouchers SET exsiccatae_taxonomic_conflict = ?, exsiccatae_gold_taxon = ? WHERE catalogNumber = ?;",
            [
                (1 if bool(rc["exsiccatae_taxonomic_conflict"]) else 0, str(rc.get("exsiccatae_gold_taxon") or "") or None, str(rc["catalogNumber"]))
                for _, rc in df_reconciled[["catalogNumber", "exsiccatae_taxonomic_conflict", "exsiccatae_gold_taxon"]].iterrows()
            ],
        )
        cur_env_del = conn.execute(
            "DELETE FROM environmental_cache WHERE latitude IS NULL OR longitude IS NULL "
            "OR (ABS(latitude) < 0.01 AND ABS(longitude) < 0.01) OR latitude < 14.0 OR latitude > 85.0 OR longitude > -45.0 OR longitude < -180.0;"
        )
        stats["env_cache_oob_deleted"] = max(0, cur_env_del.rowcount)
        c_inv = conn.execute(
            "UPDATE voucher_reproductive_phenology SET involucre_height_px = NULL, involucre_width_px = NULL, "
            "involucre_height_mm = NULL, involucre_width_mm = NULL, AR_inv = NULL "
            "WHERE COALESCE(capitula_count, 0) = 0 OR (involucre_height_mm IS NOT NULL AND (involucre_height_mm < 2.0 OR involucre_height_mm > 16.0)) "
            "OR (involucre_width_mm IS NOT NULL AND (involucre_width_mm < 1.5 OR involucre_width_mm > 18.0)) "
            "OR (AR_inv IS NOT NULL AND (AR_inv < 0.35 OR AR_inv > 3.5));"
        )
        conn.execute("UPDATE voucher_reproductive_phenology SET corymb_span_mm = NULL WHERE corymb_span_mm IS NOT NULL AND (corymb_span_mm <= 0.0 OR corymb_span_mm > 300.0);")
        conn.execute("UPDATE voucher_reproductive_phenology SET corymb_peduncle_spacing_mm = NULL WHERE corymb_peduncle_spacing_mm IS NOT NULL AND (corymb_peduncle_spacing_mm <= 0.0 OR corymb_peduncle_spacing_mm > 180.0);")
        conn.execute("UPDATE plant_individuals SET root_crown_width_mm = NULL WHERE root_crown_width_mm IS NOT NULL AND (root_crown_width_mm <= 0.0 OR root_crown_width_mm > 250.0);")
        conn.execute("UPDATE plant_individuals SET petiole_length_mm = NULL WHERE petiole_length_mm IS NOT NULL AND petiole_length_mm <= 0.0;")
        stats["stale_involucre_rows_nulled"] = max(0, c_inv.rowcount)
        conn.commit()

        csv_target = ws_root / "data" / "tables" / "curated_vouchers.csv"
        csv_extra = [
            "locality", "doy", "species_standardized", "infraspecific_taxon",
            "exsiccatae_taxonomic_conflict", "exsiccatae_gold_taxon",
            "typified_basionym", "verbatim_taxon_concept", "concept_synonymy_status",
            "identification_year", "is_open_or_hybrid_concept", "is_sensitive_locality",
            "georef_qc_status", "is_centroid_or_inst_coord", "coord_quarantine_reason",
            "spatial_balance_weight", "pixels_per_mm", "is_calibrated_mm", "qc_status",
        ]
        df_sql = pd.read_sql_query("SELECT * FROM vouchers ORDER BY catalogNumber;", conn)
        out_cols = [c for c in list(EXPORT_COLUMNS) + csv_extra if c in df_sql.columns]
        tmp_csv = csv_target.with_suffix(".csv.tmp")
        csv_target.parent.mkdir(parents=True, exist_ok=True)
        df_sql[out_cols].to_csv(tmp_csv, index=False, encoding="utf-8")
        tmp_csv.replace(csv_target)
        stats["final_vouchers"] = len(df_sql)
    finally:
        conn.close()

    vac_conn = sqlite3.connect(str(db_p))
    try:
        vac_conn.execute("PRAGMA wal_checkpoint(TRUNCATE);")
        vac_conn.execute("VACUUM;")
        vac_conn.execute("PRAGMA journal_mode = WAL;")
        vac_conn.execute("PRAGMA foreign_keys = ON;")
    finally:
        vac_conn.close()

    stats["post_audit"] = audit_sqlite_database_integrity(db_p, workspace_root=ws_root, check_webp_files=True)
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description="Curate and harden data/plantmatics.sqlite.")
    ap.add_argument("--db", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--backup-path", type=Path, default=None)
    ap.add_argument("--no-prune-runs", action="store_true", default=False)
    args = ap.parse_args()
    res = curate_sqlite_database(
        db_path=args.db, workspace_root=PROJECT_ROOT,
        backup_path=args.backup_path, prune_old_runs=not args.no_prune_runs,
    )
    print(json.dumps(res, indent=2))
    if not res["post_audit"]["passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
