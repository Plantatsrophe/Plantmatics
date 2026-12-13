"""
Canonical Tier-A `vouchers` and Tier-B `curation_triage` SQLite table rebuild utilities.
"""

from __future__ import annotations

import sqlite3
from typing import Set, Tuple

from scripts.core.db_schema_migration_specs import PLANTMATICS_SCHEMA_USER_VERSION

_CANONICAL_VOUCHERS_COLS: Tuple[str, ...] = (
    "catalogNumber", "institutionCode", "scientificName", "species_raw",
    "recordedBy", "recordNumber", "identifiedBy", "determiner_tier",
    "type_status", "county", "stateProvince", "locality",
    "decimalLatitude", "decimalLongitude", "coordinateUncertainty",
    "year", "month", "day", "eventDate", "doy",
    "regional_group", "image_path", "exsiccatae_key", "is_primary_duplicate",
    "duplicate_count", "exsiccatae_taxonomic_conflict", "exsiccatae_gold_taxon",
    "usda_symbol", "usda_county_status", "infraspecific_taxon",
    "georef_qc_status", "is_centroid_or_inst_coord", "coord_quarantine_reason",
    "typified_basionym", "verbatim_taxon_concept", "concept_synonymy_status",
    "identification_year", "is_open_or_hybrid_concept", "is_sensitive_locality",
    "spatial_balance_weight", "novel_entity_id", "species_standardized",
    "pixels_per_mm", "is_calibrated_mm", "qc_status", "failure_reason",
    "failure_details", "verbatim_identified_by", "date_identified_raw",
    "verbatim_identification_history", "data_source", "gbif_key",
    "image_sha256", "curation_audit_flags",
)

_CANONICAL_CURATION_TRIAGE_COLS: Tuple[str, ...] = (
    "run_id", "catalogNumber", "plant_individual_id",
    "w_morph_kappa", "w_edaphic_kappa", "w_pheno_kappa", "w_geno_kappa",
    "n_available_modalities", "probabilistic_consensus_conflict",
    "probabilistic_consensus_score", "hopkins_adjusted_doy",
    "delta_doy_resid", "taxonomic_status_call", "recommended_determination",
    "taxonomic_treatment_broad", "taxonomic_treatment_subtype",
    "synthesis_triage_priority", "synthesis_triage_action",
    "synthesis_rationale", "cryptic_cluster_cohesion_pass",
    "cryptic_non_clinal_pass", "resurrection_basionym",
    "hybrid_zone_cohesion_pass", "hybrid_parent_1", "hybrid_parent_2",
    "is_completed_voucher", "genomic_propagation_tier",
    "tier0_calibrated_taxon", "tier0_calibrated_prob",
    "tier0_abstention_flag", "deme_mahal_d2", "cluster_propagated_gdi",
    "cytology_linkage_tier", "voucher_sporophytic_2n",
    "voucher_ploidy_level", "taxon_reported_cytotypes",
    "is_multi_cytotype_taxon", "cytotype_reproductive_barrier_pass",
    "hydro_edaphic_niche_regime", "wetland_fidelity_concordance",
    "basionym_synonymy_type", "w_morph_simplex", "w_edaphic_simplex",
    "w_pheno_simplex", "w_geno_simplex", "geno_deme_weight_scale",
    "portal_metadata_lag_flag", "portal_lag_trigger_gate",
    "is_marginal_range_extension", "novel_entity_id",
    "bf_prior_free_vs_given", "p_prior_free_given", "congener_core_capture",
)

_VOUCHERS_TMP_CREATE_SQL: str = """
CREATE TABLE _vouchers_v20261127 (
    catalogNumber TEXT PRIMARY KEY,
    institutionCode TEXT, scientificName TEXT, species_raw TEXT,
    recordedBy TEXT, recordNumber TEXT, identifiedBy TEXT, determiner_tier TEXT,
    type_status TEXT, county TEXT, stateProvince TEXT, locality TEXT,
    decimalLatitude REAL, decimalLongitude REAL, coordinateUncertainty REAL,
    year INTEGER, month INTEGER, day INTEGER, eventDate TEXT, doy REAL,
    regional_group TEXT, image_path TEXT, exsiccatae_key TEXT,
    is_primary_duplicate INTEGER, duplicate_count INTEGER,
    exsiccatae_taxonomic_conflict INTEGER DEFAULT 0, exsiccatae_gold_taxon TEXT,
    usda_symbol TEXT, usda_county_status TEXT, infraspecific_taxon TEXT,
    georef_qc_status TEXT, is_centroid_or_inst_coord INTEGER DEFAULT 0,
    coord_quarantine_reason TEXT, typified_basionym TEXT,
    verbatim_taxon_concept TEXT, concept_synonymy_status TEXT,
    identification_year INTEGER, is_open_or_hybrid_concept INTEGER DEFAULT 0,
    is_sensitive_locality INTEGER DEFAULT 0, spatial_balance_weight REAL,
    novel_entity_id TEXT, species_standardized TEXT,
    pixels_per_mm REAL, is_calibrated_mm INTEGER,
    qc_status TEXT DEFAULT 'PENDING' CHECK(qc_status IN ('PASS', 'FAILED_QC', 'PENDING')),
    failure_reason TEXT, failure_details TEXT,
    verbatim_identified_by TEXT, date_identified_raw TEXT,
    verbatim_identification_history TEXT, data_source TEXT, gbif_key TEXT,
    image_sha256 TEXT, curation_audit_flags TEXT,
    CHECK(decimalLatitude IS NULL OR (decimalLatitude BETWEEN -90.0 AND 90.0 AND (decimalLongitude IS NULL OR NOT (ABS(decimalLatitude) < 0.01 AND ABS(decimalLongitude) < 0.01)))),
    CHECK(decimalLongitude IS NULL OR (decimalLongitude BETWEEN -180.0 AND 180.0)),
    CHECK(doy IS NULL OR (doy BETWEEN 1.0 AND 366.0)),
    CHECK(is_calibrated_mm IS NULL OR is_calibrated_mm = 0 OR pixels_per_mm > 0.0)
);
"""


def _vouchers_needs_canonical_rebuild(conn: sqlite3.Connection) -> bool:
    cols_now = {str(r[1]) for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()}
    if not cols_now:
        return False
    ddl_row = conn.execute(
        "SELECT sql FROM sqlite_master WHERE type = 'table' AND name = 'vouchers';"
    ).fetchone()
    ddl_sql = str(ddl_row[0] or "").upper() if ddl_row else ""
    uv_row = conn.execute("PRAGMA user_version;").fetchone()
    cur_uv = int(uv_row[0]) if (uv_row and uv_row[0] is not None) else 0
    if cur_uv > PLANTMATICS_SCHEMA_USER_VERSION:
        return (not set(_CANONICAL_VOUCHERS_COLS).issubset(cols_now)) or ("ABS(DECIMALLATITUDE) < 0.01" not in ddl_sql)
    return cols_now != set(_CANONICAL_VOUCHERS_COLS) or "ABS(DECIMALLATITUDE) < 0.01" not in ddl_sql


def _prune_tier_a_fk_orphans(conn: sqlite3.Connection, existing_tables: Set[str]) -> None:
    if "plant_individuals" in existing_tables and "vouchers" in existing_tables:
        conn.execute(
            "DELETE FROM plant_individuals WHERE catalogNumber NOT IN (SELECT catalogNumber FROM vouchers);"
        )
    for child_tbl in ("extracted_leaves", "voucher_reproductive_phenology"):
        if child_tbl in existing_tables and "plant_individuals" in existing_tables:
            conn.execute(
                f"DELETE FROM {child_tbl} WHERE NOT EXISTS ("
                f"SELECT 1 FROM plant_individuals pi WHERE pi.catalogNumber = {child_tbl}.catalogNumber "
                f"AND pi.plant_individual_id = {child_tbl}.plant_individual_id);"
            )


def _rebuild_vouchers_table_if_needed(
    conn: sqlite3.Connection,
    existing_tables: Set[str],
    caller_in_tx: bool = False,
) -> None:
    if "vouchers" not in existing_tables or not _vouchers_needs_canonical_rebuild(conn):
        return
    fk_row = conn.execute("PRAGMA foreign_keys;").fetchone()
    fk_is_on = bool(fk_row and int(fk_row[0]) == 1)
    toggled_fk = False
    if fk_is_on:
        if conn.in_transaction and not caller_in_tx:
            conn.commit()
        if not conn.in_transaction:
            conn.execute("PRAGMA foreign_keys = OFF;")
            toggled_fk = True
        else:
            return
    try:
        cols_now = {str(r[1]) for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()}
        shared_cols = [c for c in _CANONICAL_VOUCHERS_COLS if c in cols_now]
        for idx_name in (
            "idx_vouchers_species_std", "idx_vouchers_qc_status", "idx_vouchers_det_tier",
            "idx_vouchers_exsiccatae_key", "idx_vouchers_image_sha256",
        ):
            conn.execute(f"DROP INDEX IF EXISTS {idx_name};")
        conn.execute("DROP TABLE IF EXISTS _vouchers_v20261127;")
        conn.execute(_VOUCHERS_TMP_CREATE_SQL)
        if shared_cols:
            has_lat = "decimalLatitude" in cols_now
            has_lon = "decimalLongitude" in cols_now
            has_ppm = "pixels_per_mm" in cols_now
            exprs = []
            for c in shared_cols:
                if c == "decimalLatitude" and has_lon:
                    exprs.append(
                        "CASE WHEN decimalLatitude BETWEEN -90.0 AND 90.0 AND (decimalLongitude IS NULL OR "
                        "(decimalLongitude BETWEEN -180.0 AND 180.0 AND NOT (ABS(decimalLatitude) < 0.01 AND ABS(decimalLongitude) < 0.01))) "
                        "THEN decimalLatitude ELSE NULL END AS decimalLatitude"
                    )
                elif c == "decimalLatitude":
                    exprs.append("CASE WHEN decimalLatitude BETWEEN -90.0 AND 90.0 THEN decimalLatitude ELSE NULL END AS decimalLatitude")
                elif c == "decimalLongitude" and has_lat:
                    exprs.append(
                        "CASE WHEN decimalLongitude BETWEEN -180.0 AND 180.0 AND (decimalLatitude IS NULL OR "
                        "(decimalLatitude BETWEEN -90.0 AND 90.0 AND NOT (ABS(decimalLatitude) < 0.01 AND ABS(decimalLongitude) < 0.01))) "
                        "THEN decimalLongitude ELSE NULL END AS decimalLongitude"
                    )
                elif c == "decimalLongitude":
                    exprs.append("CASE WHEN decimalLongitude BETWEEN -180.0 AND 180.0 THEN decimalLongitude ELSE NULL END AS decimalLongitude")
                elif c == "doy":
                    exprs.append("CASE WHEN doy BETWEEN 1.0 AND 366.0 THEN doy ELSE NULL END AS doy")
                elif c == "is_calibrated_mm" and has_ppm:
                    exprs.append(
                        "CASE WHEN is_calibrated_mm IS NOT NULL AND is_calibrated_mm != 0 AND "
                        "(pixels_per_mm IS NULL OR pixels_per_mm <= 0.0) THEN 0 ELSE is_calibrated_mm END AS is_calibrated_mm"
                    )
                elif c == "is_calibrated_mm":
                    exprs.append("0 AS is_calibrated_mm")
                elif c == "qc_status":
                    exprs.append("CASE WHEN qc_status IN ('PASS', 'FAILED_QC', 'PENDING') THEN qc_status ELSE 'PENDING' END AS qc_status")
                else:
                    exprs.append(c)
            cols_csv = ", ".join(shared_cols)
            sel_csv = ", ".join(exprs)
            conn.execute(
                f"INSERT OR REPLACE INTO _vouchers_v20261127 ({cols_csv}) "
                f"SELECT {sel_csv} FROM vouchers WHERE catalogNumber IS NOT NULL AND TRIM(catalogNumber) != '';"
            )
        conn.execute("DROP TABLE vouchers;")
        conn.execute("ALTER TABLE _vouchers_v20261127 RENAME TO vouchers;")
        conn.execute("CREATE INDEX IF NOT EXISTS idx_vouchers_species_std ON vouchers(species_standardized);")
        conn.execute("CREATE INDEX IF NOT EXISTS idx_vouchers_qc_status ON vouchers(qc_status);")
        conn.execute("CREATE INDEX IF NOT EXISTS idx_vouchers_det_tier ON vouchers(determiner_tier);")
        conn.execute("CREATE INDEX IF NOT EXISTS idx_vouchers_exsiccatae_key ON vouchers(exsiccatae_key);")
        conn.execute("CREATE INDEX IF NOT EXISTS idx_vouchers_image_sha256 ON vouchers(image_sha256);")
        _prune_tier_a_fk_orphans(conn, existing_tables)
    finally:
        if toggled_fk:
            if conn.in_transaction:
                conn.commit()
            conn.execute("PRAGMA foreign_keys = ON;")


def _rebuild_curation_triage_if_needed(
    conn: sqlite3.Connection,
    existing_tables: Set[str],
    ct_migration_specs: Tuple[Tuple[str, str], ...],
) -> None:
    if "curation_triage" not in existing_tables:
        return
    ct_cols_now = {str(r[1]) for r in conn.execute("PRAGMA table_info(curation_triage);").fetchall()}
    for _ct_col, _ct_type in ct_migration_specs:
        if ct_cols_now and _ct_col not in ct_cols_now:
            conn.execute(f"ALTER TABLE curation_triage ADD COLUMN {_ct_col} {_ct_type};")
            ct_cols_now.add(_ct_col)
    cur_uv_row = conn.execute("PRAGMA user_version;").fetchone()
    cur_uv = int(cur_uv_row[0]) if (cur_uv_row and cur_uv_row[0] is not None) else 0
    if not ct_cols_now or (
        ct_cols_now == set(_CANONICAL_CURATION_TRIAGE_COLS) and cur_uv >= PLANTMATICS_SCHEMA_USER_VERSION
    ):
        return
    ct_pre_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(curation_triage);").fetchall()}
    shared_ct = [c for c in _CANONICAL_CURATION_TRIAGE_COLS if c in ct_pre_cols]
    conn.executescript(
        """
        DROP TABLE IF EXISTS _curation_triage_v20261127;
        CREATE TABLE _curation_triage_v20261127 (
            run_id TEXT NOT NULL, catalogNumber TEXT NOT NULL,
            plant_individual_id INTEGER NOT NULL DEFAULT 0,
            w_morph_kappa REAL, w_edaphic_kappa REAL, w_pheno_kappa REAL, w_geno_kappa REAL,
            n_available_modalities INTEGER, probabilistic_consensus_conflict REAL,
            probabilistic_consensus_score REAL, hopkins_adjusted_doy REAL,
            delta_doy_resid REAL, taxonomic_status_call TEXT, recommended_determination TEXT,
            taxonomic_treatment_broad TEXT, taxonomic_treatment_subtype TEXT,
            synthesis_triage_priority TEXT, synthesis_triage_action TEXT,
            synthesis_rationale TEXT, cryptic_cluster_cohesion_pass INTEGER,
            cryptic_non_clinal_pass INTEGER, resurrection_basionym TEXT,
            hybrid_zone_cohesion_pass INTEGER, hybrid_parent_1 TEXT, hybrid_parent_2 TEXT,
            is_completed_voucher INTEGER, genomic_propagation_tier TEXT,
            tier0_calibrated_taxon TEXT, tier0_calibrated_prob REAL,
            tier0_abstention_flag INTEGER, deme_mahal_d2 REAL, cluster_propagated_gdi REAL,
            cytology_linkage_tier TEXT, voucher_sporophytic_2n INTEGER,
            voucher_ploidy_level INTEGER, taxon_reported_cytotypes TEXT,
            is_multi_cytotype_taxon INTEGER, cytotype_reproductive_barrier_pass INTEGER,
            hydro_edaphic_niche_regime TEXT, wetland_fidelity_concordance REAL,
            basionym_synonymy_type TEXT, w_morph_simplex REAL, w_edaphic_simplex REAL,
            w_pheno_simplex REAL, w_geno_simplex REAL, geno_deme_weight_scale REAL,
            portal_metadata_lag_flag INTEGER, portal_lag_trigger_gate TEXT,
            is_marginal_range_extension INTEGER, novel_entity_id TEXT,
            bf_prior_free_vs_given REAL, p_prior_free_given REAL,
            congener_core_capture INTEGER DEFAULT 0,
            PRIMARY KEY (run_id, catalogNumber, plant_individual_id),
            FOREIGN KEY (run_id) REFERENCES pipeline_runs(run_id) ON DELETE CASCADE
        );
        """
    )
    if shared_ct:
        cols_csv = ", ".join(shared_ct)
        conn.execute(
            f"INSERT OR REPLACE INTO _curation_triage_v20261127 ({cols_csv}) SELECT {cols_csv} FROM curation_triage;"
        )
    conn.executescript(
        """
        DROP TABLE curation_triage;
        ALTER TABLE _curation_triage_v20261127 RENAME TO curation_triage;
        CREATE INDEX IF NOT EXISTS idx_curation_triage_subtype_cat ON curation_triage(taxonomic_treatment_subtype, catalogNumber);
        """
    )


__all__ = (
    "_CANONICAL_VOUCHERS_COLS", "_CANONICAL_CURATION_TRIAGE_COLS",
    "_vouchers_needs_canonical_rebuild", "_prune_tier_a_fk_orphans",
    "_rebuild_vouchers_table_if_needed", "_rebuild_curation_triage_if_needed",
)
