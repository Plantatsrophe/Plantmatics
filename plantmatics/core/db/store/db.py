"""
===============================================================================
Module: db.py
Project: Packera Species Delimitation & Morphometrics Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
    Public facade for the central transactional SQLite (WAL mode) + lazy DuckDB
    Two-Tier Storage relational layer (`data/plantmatics.sqlite`, with automatic
    migration from legacy `data/packera_pipeline.sqlite`). Relies strictly on
    Python's standard library at import time for `.venv_LM3` ABI compatibility.
===============================================================================
"""

from __future__ import annotations

from plantmatics.core.db.store.db_cohort_and_env_cache import (
    _normalize_semicolon_list_str, normalize_run_id_token, populate_run_active_cohort,
    query_environmental_bbox, query_misidentified_vouchers_from_db,
    upsert_environmental_cache_records,
)
from plantmatics.core.db.store.db_cohort_consolidation import (
    build_run_scoped_master_view_sql_py,
    consolidate_false_multi_plant_splits_db,
    fetch_run_scoped_master_view_rows,
)
from plantmatics.core.db.store.db_column_constants import (
    DEFAULT_SQLITE_REL_PATH, DWC_VOUCHER_COLUMNS, ENVIRONMENTAL_BOOL_COLS,
    ENVIRONMENTAL_CACHE_COLUMNS, ENVIRONMENTAL_TEXT_COLS, HARMONIC_COLS,
    LEGACY_SQLITE_REL_PATH, PC_COLS, PROJECT_ROOT, SYM_HARMONIC_COLS,
    WC_BIO_COLUMNS, _MIGRATED_LEGACY_SQLITE_PATHS, _is_missing, _to_bool_int,
    _to_float, _to_int, _to_str, format_lat_lon_key, logger,
)
from plantmatics.core.db.store.db_conn_pragmas import (
    _apply_sqlite_pragmas, _ensure_dynamic_table_migrated,
    _migrate_legacy_sqlite_file, _migrate_legacy_sqlite_if_needed,
    get_db_connection, get_duckdb_connection, get_table_columns,
    is_canonical_or_explicit_db_context, resolve_db_path, upsert_rows_generic,
)
from plantmatics.core.db.store.db_csv_ingest_sync import ingest_existing_csvs_to_db
from plantmatics.core.db.store.db_genomics_cytology_persist import (
    persist_genetic_lineage_assignments, upsert_cytological_records,
    upsert_genomic_samples, upsert_natureserve_subnational_ranges,
    upsert_taxon_backbone_profiles, upsert_taxon_cytology_summary,
)
from plantmatics.core.db.store.db_historical_concepts import (
    HISTORICAL_CONCEPTS_COLUMNS, VOUCHER_HISTORICAL_CONCEPTS_COLUMNS,
    ensure_historical_concept_tables, load_historical_concepts_for_species,
    replace_voucher_historical_concepts, upsert_historical_infraspecific_concepts,
)
from plantmatics.core.db.store.db_morph_and_rf_persist import (
    _LEAF_EFA_BOOL_COLS, _LEAF_EFA_FLOAT_COLS, _LEAF_EFA_INT_COLS,
    _LEAF_EFA_STR_COLS, _OTU_MORPH_BOOL_COLS, _OTU_MORPH_FLOAT_COLS,
    _OTU_MORPH_INT_COLS, _OTU_MORPH_STR_COLS, _SRF_BOOL_COLS, _SRF_FLOAT_COLS,
    _SRF_INT_COLS, _SRF_LIST_STR_COLS, _SRF_STR_COLS, persist_leaf_efa_harmonics,
    persist_otu_morphometrics, persist_spatial_rf_predictions,
)
from plantmatics.core.db.store.db_purge_maintenance import (
    purge_pipeline_caches, purge_runs_only, purge_segments_and_runs, resolve_pipeline_cache_root,
)
from plantmatics.core.db.store.db_run_tables_ingest import (
    _read_csv_dicts, ingest_existing_run_tables_into_db,
)
from plantmatics.core.db.schema.db_schema import (
    CURATORIAL_ACTIONS_LEDGER_COLUMNS, MASTER_VIEW_DDL, MICRO_ORGAN_IMAGES_COLUMNS,
    PLANTMATICS_SCHEMA_USER_VERSION,
    PLANTMATICS_V1_SCHEMA_USER_VERSION, SCHEMA_DDL, V2_CURATION_AND_MICRO_DDL,
    _CANONICAL_EXTRACTED_LEAVES_COLS, _CANONICAL_PLANT_INDIVIDUALS_COLS,
    _CANONICAL_VOUCHER_REPRO_COLS, _CANONICAL_VOUCHERS_COLS, _DYNAMIC_TABLE_MIGRATION_SPECS,
    _MASTER_VIEW_REQUIRED_TABLES, _VOUCHERS_MIGRATION_COLUMNS,
    _build_master_view_ddl, _build_schema_ddl, _migrate_dynamic_schema_columns,
    _migrate_vouchers_schema_columns, _rebuild_tier_a_step02_tables_if_needed,
    _rebuild_vouchers_table_if_needed, _table_needs_canonical_rebuild,
    _tier_a_step02_needs_rebuild, _vouchers_needs_canonical_rebuild,
    append_curatorial_action, ensure_v2_curation_and_micro_schema,
    fetch_curatorial_actions, init_db_schema, migrate_database_schema,
    upsert_micro_organ_images,
)
from plantmatics.core.db.schema.db_v2_bauplan_bench_schema import (
    BAUPLAN_PROFILES_COLUMNS, CUSTOM_ORGAN_MODELS_COLUMNS, TABULAR_ORGAN_MEASUREMENTS_COLUMNS,
    V2_BAUPLAN_AND_BENCH_DDL, ensure_v2_bauplan_and_bench_schema, fetch_tabular_organ_measurements,
    sync_bauplan_profiles_to_sqlite, upsert_custom_organ_model, upsert_tabular_organ_measurements,
)
from plantmatics.core.db.store.db_step02_contours_tx import (
    _resolve_contour_file, read_contour_csv_xy,
    record_voucher_segmentation_transaction,
)
from plantmatics.core.db.store.db_step02_loader import (
    _PidAwareDict, ensure_pipeline_run, load_step02_records_from_db,
)
from plantmatics.core.db.store.db_vouchers_synonyms import (
    _CSV_BOOL_VOUCHER_COLUMNS, _format_voucher_csv_value,
    _infer_species_standardized_fallback, get_completed_qc_vouchers,
    load_taxon_synonyms, reconcile_curated_vouchers_csv_with_db,
    upsert_taxon_synonyms, upsert_vouchers_records,
)

__all__ = (
    "logger", "PROJECT_ROOT", "DEFAULT_SQLITE_REL_PATH", "LEGACY_SQLITE_REL_PATH",
    "_MIGRATED_LEGACY_SQLITE_PATHS", "DWC_VOUCHER_COLUMNS", "_is_missing", "_to_str", "_to_float",
    "_to_int", "_to_bool_int", "format_lat_lon_key", "_migrate_legacy_sqlite_file",
    "_migrate_legacy_sqlite_if_needed", "resolve_db_path", "is_canonical_or_explicit_db_context",
    "_apply_sqlite_pragmas", "get_db_connection", "get_duckdb_connection", "get_table_columns",
    "upsert_rows_generic", "_ensure_dynamic_table_migrated", "upsert_taxon_synonyms",
    "load_taxon_synonyms", "_infer_species_standardized_fallback", "upsert_vouchers_records",
    "_CSV_BOOL_VOUCHER_COLUMNS", "_format_voucher_csv_value",
    "reconcile_curated_vouchers_csv_with_db", "get_completed_qc_vouchers", "read_contour_csv_xy",
    "_resolve_contour_file", "record_voucher_segmentation_transaction", "_PidAwareDict",
    "load_step02_records_from_db", "ensure_pipeline_run", "consolidate_false_multi_plant_splits_db",
    "build_run_scoped_master_view_sql_py", "fetch_run_scoped_master_view_rows",
    "populate_run_active_cohort", "normalize_run_id_token", "query_misidentified_vouchers_from_db",
    "_normalize_semicolon_list_str", "upsert_environmental_cache_records",
    "query_environmental_bbox", "_LEAF_EFA_BOOL_COLS", "_LEAF_EFA_INT_COLS", "_LEAF_EFA_STR_COLS",
    "_LEAF_EFA_FLOAT_COLS", "persist_leaf_efa_harmonics", "_OTU_MORPH_BOOL_COLS",
    "_OTU_MORPH_INT_COLS", "_OTU_MORPH_STR_COLS", "_OTU_MORPH_FLOAT_COLS",
    "persist_otu_morphometrics", "_SRF_BOOL_COLS", "_SRF_INT_COLS", "_SRF_STR_COLS",
    "_SRF_LIST_STR_COLS", "_SRF_FLOAT_COLS", "persist_spatial_rf_predictions", "_read_csv_dicts",
    "ingest_existing_run_tables_into_db", "upsert_genomic_samples", "upsert_cytological_records",
    "upsert_taxon_cytology_summary", "upsert_taxon_backbone_profiles",
    "upsert_natureserve_subnational_ranges", "persist_genetic_lineage_assignments",
    "ingest_existing_csvs_to_db", "resolve_pipeline_cache_root", "purge_pipeline_caches",
    "purge_segments_and_runs", "purge_runs_only", "HARMONIC_COLS",
    "SYM_HARMONIC_COLS", "PC_COLS", "WC_BIO_COLUMNS", "ENVIRONMENTAL_CACHE_COLUMNS",
    "ENVIRONMENTAL_TEXT_COLS", "ENVIRONMENTAL_BOOL_COLS", "_build_master_view_ddl",
    "_build_schema_ddl", "MASTER_VIEW_DDL", "SCHEMA_DDL", "_VOUCHERS_MIGRATION_COLUMNS",
    "_DYNAMIC_TABLE_MIGRATION_SPECS", "_MASTER_VIEW_REQUIRED_TABLES",
    "_migrate_vouchers_schema_columns", "PLANTMATICS_V1_SCHEMA_USER_VERSION",
    "PLANTMATICS_SCHEMA_USER_VERSION",
    "_CANONICAL_PLANT_INDIVIDUALS_COLS", "_CANONICAL_EXTRACTED_LEAVES_COLS",
    "_CANONICAL_VOUCHER_REPRO_COLS", "_table_needs_canonical_rebuild",
    "_tier_a_step02_needs_rebuild", "_rebuild_tier_a_step02_tables_if_needed",
    "_migrate_dynamic_schema_columns", "migrate_database_schema", "init_db_schema",
    "HISTORICAL_CONCEPTS_COLUMNS", "VOUCHER_HISTORICAL_CONCEPTS_COLUMNS",
    "ensure_historical_concept_tables", "upsert_historical_infraspecific_concepts",
    "replace_voucher_historical_concepts", "load_historical_concepts_for_species",
    "MICRO_ORGAN_IMAGES_COLUMNS", "CURATORIAL_ACTIONS_LEDGER_COLUMNS",
    "V2_CURATION_AND_MICRO_DDL", "ensure_v2_curation_and_micro_schema",
    "upsert_micro_organ_images", "append_curatorial_action", "fetch_curatorial_actions",
    "BAUPLAN_PROFILES_COLUMNS", "TABULAR_ORGAN_MEASUREMENTS_COLUMNS",
    "CUSTOM_ORGAN_MODELS_COLUMNS", "V2_BAUPLAN_AND_BENCH_DDL",
    "ensure_v2_bauplan_and_bench_schema", "sync_bauplan_profiles_to_sqlite",
    "upsert_tabular_organ_measurements", "fetch_tabular_organ_measurements",
    "upsert_custom_organ_model",
)
