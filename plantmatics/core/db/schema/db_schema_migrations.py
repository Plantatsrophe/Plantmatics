"""
Idempotent SQLite schema initialization, column upgrades, and master view refresh helpers.
"""

from __future__ import annotations

import sqlite3
from typing import Set

from plantmatics.core.db.store.db_historical_concepts import ensure_historical_concept_tables
from plantmatics.core.db.schema.db_v2_curation_micro_schema import ensure_v2_curation_and_micro_schema
from plantmatics.core.db.schema.db_schema_ddl_tier_b import SCHEMA_DDL
from plantmatics.core.db.schema.db_schema_master_view_b import MASTER_VIEW_DDL
from plantmatics.core.db.schema.db_schema_migration_specs import (
    PLANTMATICS_SCHEMA_USER_VERSION,
    _DYNAMIC_TABLE_MIGRATION_SPECS,
    _MASTER_VIEW_REQUIRED_TABLES,
    _VOUCHERS_MIGRATION_COLUMNS,
)
from plantmatics.core.db.schema.db_schema_step02_rebuild import (
    _rebuild_tier_a_step02_tables_if_needed,
    _tier_a_step02_needs_rebuild,
)
from plantmatics.core.db.schema.db_schema_vouchers_rebuild import (
    _rebuild_curation_triage_if_needed,
    _rebuild_vouchers_table_if_needed,
    _vouchers_needs_canonical_rebuild,
)

def _migrate_vouchers_schema_columns(conn: sqlite3.Connection) -> None:
    """Idempotently add optional exsiccatae conflict audit columns to existing `vouchers` tables."""
    existing_cols = {
        str(r[1]) for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()
    }
    if not existing_cols:
        return
    for col_name, col_ddl in _VOUCHERS_MIGRATION_COLUMNS:
        if col_name not in existing_cols:
            conn.execute(f"ALTER TABLE vouchers ADD COLUMN {col_name} {col_ddl};")
            existing_cols.add(col_name)

def _migrate_dynamic_schema_columns(
    conn: sqlite3.Connection,
    recreate_view: bool = True,
) -> None:
    """
    Idempotently upgrade existing SQLite databases in-place:
      1. Inspects `PRAGMA table_info(...)` on `leaf_efa_harmonics`, `otu_morphometrics`,
         `spatial_rf_predictions`, and `environmental_cache`.
      2. Issues `ALTER TABLE ... ADD COLUMN ...` for any missing dynamic harmonic (`A1..D24`),
         PCA (`PC1..PC15`), adaptive EFD metadata (`efd_harmonic_opt`,
         `efd_k95_pcs`, `selected_morph_features`), dissection scalars, 19-variable WorldClim
         (`bio1..bio19`), `climatic_z_score`, or `primary_*_predictors` columns.
      3. Optionally drops and recreates `v_integrative_triage_master` whenever all base tables exist.
    """
    caller_in_tx = conn.in_transaction
    existing_tables: Set[str] = {
        str(r[0])
        for r in conn.execute(
            "SELECT name FROM sqlite_master WHERE type = 'table';"
        ).fetchall()
    }
    if not existing_tables:
        return

    conn.execute("DROP VIEW IF EXISTS v_integrative_triage_master;")
    if "vouchers" in existing_tables:
        _migrate_vouchers_schema_columns(conn)
    _rebuild_vouchers_table_if_needed(conn, existing_tables, caller_in_tx=caller_in_tx)

    for table_name, col_specs in _DYNAMIC_TABLE_MIGRATION_SPECS.items():
        if table_name not in existing_tables:
            continue
        existing_cols = {
            str(r[1]) for r in conn.execute(f"PRAGMA table_info({table_name});").fetchall()
        }
        if not existing_cols:
            continue
        for col_name, col_ddl in col_specs:
            if col_name not in existing_cols:
                conn.execute(f"ALTER TABLE {table_name} ADD COLUMN {col_name} {col_ddl};")
                existing_cols.add(col_name)



    if conn.in_transaction and not caller_in_tx:
        conn.commit()
    _rebuild_tier_a_step02_tables_if_needed(conn, existing_tables)

    if (
        "genomic_samples" not in existing_tables
        or "genetic_lineage_assignments" not in existing_tables
        or "cytological_records" not in existing_tables
        or "taxon_cytology_summary" not in existing_tables
        or "taxon_backbone_profiles" not in existing_tables
        or "natureserve_subnational_ranges" not in existing_tables
        or "historical_infraspecific_concepts" not in existing_tables
        or "voucher_historical_concepts" not in existing_tables
    ):
        conn.executescript(SCHEMA_DDL)
        # Ensure master view stays dropped until subsequent table rebuilds finish.
        conn.execute("DROP VIEW IF EXISTS v_integrative_triage_master;")
        existing_tables.update(
            {
                "genomic_samples",
                "genetic_lineage_assignments",
                "cytological_records",
                "taxon_cytology_summary",
                "taxon_backbone_profiles",
                "natureserve_subnational_ranges",
                "historical_infraspecific_concepts",
                "voucher_historical_concepts",
            }
        )

    _rebuild_curation_triage_if_needed(
        conn, existing_tables, _DYNAMIC_TABLE_MIGRATION_SPECS["curation_triage"]
    )

    if recreate_view and set(_MASTER_VIEW_REQUIRED_TABLES).issubset(existing_tables):
        conn.executescript(MASTER_VIEW_DDL)

def migrate_database_schema(conn: sqlite3.Connection) -> None:
    """Idempotently migrate existing SQLite schemas to PLANTMATICS_SCHEMA_USER_VERSION and refresh the master view."""
    _migrate_vouchers_schema_columns(conn)
    _migrate_dynamic_schema_columns(conn, recreate_view=False)
    conn.executescript(SCHEMA_DDL)
    ensure_v2_curation_and_micro_schema(conn)
    conn.execute(f"PRAGMA user_version = {PLANTMATICS_SCHEMA_USER_VERSION};")
    conn.execute("PRAGMA foreign_keys = ON;")
    conn.commit()

def init_db_schema(conn: sqlite3.Connection) -> None:
    """Create or idempotently migrate all Tier A and Tier B tables, indexes, triggers, R*Tree, and master view."""
    cur_ver_row = conn.execute("PRAGMA user_version;").fetchone()
    cur_ver = int(cur_ver_row[0]) if (cur_ver_row and cur_ver_row[0] is not None) else 0
    if cur_ver == PLANTMATICS_SCHEMA_USER_VERSION:
        existing_objs = {
            str(r[0])
            for r in conn.execute(
                "SELECT name FROM sqlite_master WHERE type IN ('table', 'view');"
            ).fetchall()
        }
        required_objs = set(_MASTER_VIEW_REQUIRED_TABLES) | {
            "taxon_synonyms",
            "usda_county_ranges",
            "extracted_leaves",
            "cytological_records",
            "taxon_cytology_summary",
            "taxon_backbone_profiles",
            "natureserve_subnational_ranges",
            "pipeline_runs",
            "leaf_efa_harmonics",
            "taxon_complexes",
            "micro_organ_images",
            "curatorial_actions_ledger",
            "v_taxon_synonyms",
            "v_subnational_taxon_ranges",
            "v_integrative_triage_master",
        }
        if required_objs.issubset(existing_objs):
            v_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(vouchers);").fetchall()}
            if (
                "usda_symbol" not in v_cols
                or "usda_county_status" not in v_cols
                or "is_centroid_or_inst_coord" not in v_cols
                or "coord_quarantine_reason" not in v_cols
                or "typified_basionym" not in v_cols
                or "verbatim_taxon_concept" not in v_cols
                or "concept_synonymy_status" not in v_cols
                or "identification_year" not in v_cols
                or "is_open_or_hybrid_concept" not in v_cols
                or "is_sensitive_locality" not in v_cols
                or "novel_entity_id" not in v_cols
                or "curation_audit_flags" not in v_cols
                or "image_sha256" not in v_cols
            ):
                _migrate_vouchers_schema_columns(conn)
            el_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(extracted_leaves);").fetchall()}
            leh_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(leaf_efa_harmonics);").fetchall()}
            om_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(otu_morphometrics);").fetchall()}
            ec_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(environmental_cache);").fetchall()}
            srf_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(spatial_rf_predictions);").fetchall()}
            gs_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(genomic_samples);").fetchall()}
            gla_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(genetic_lineage_assignments);").fetchall()}
            ct_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(curation_triage);").fetchall()}
            rac_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(run_active_cohort);").fetchall()}
            try:
                mv_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(v_integrative_triage_master);").fetchall()}
            except sqlite3.OperationalError:
                mv_cols = set()
            req_mv_cols = {"is_passive", "scale_source", "ontogeny_s_min", "ontogeny_s_span", "ontogeny_blup_r2", "ontogeny_efa_slope_pc1", "ontogeny_ect_slope_pc1", "ontogeny_solidity_slope", "ontogeny_ar_slope", "ontogeny_mid_curvature", "AR_inv_std", "log1p_capitulum_count", "corymb_head_count_est", "radiate_head_fraction", "blade_cie_l_norm", "blade_cie_l_sheet_delta", "blade_cie_a_delta", "blade_cie_b_delta", "basal_cordate_index", "blade_cie_l_q85_sheet_delta", "abaxial_leaf_fraction", "nearest_type_basionym", "reproductive_trait_status", "ecoregion_can1", "ecoregion_can2", "hybrid_zone_cohesion_pass", "hybrid_parent_1", "hybrid_parent_2", "cda_oof_posterior_prob", "self_morph_mahal_d2", "open_set_df", "cryptic_non_clinal_pass", "resurrection_basionym", "w_geno_kappa", "geno_predicted_taxon", "geno_linkage_tier", "is_geno_admixed", "coalescent_gdi", "hybrid_generation_class", "cytonuclear_discordant", "public_plastome_match", "public_its_match", "waxy_lineage_match", "public_backbone_clade", "public_phytop_ils_index", "public_phytop_ih_index", "genomic_propagation_tier", "cluster_propagated_gdi", "cytology_linkage_tier", "voucher_sporophytic_2n", "voucher_ploidy_level", "taxon_reported_cytotypes", "is_multi_cytotype_taxon", "cytotype_reproductive_barrier_pass", "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "soil_carbonate_c_pct", "is_nwi_wetland", "nwi_wetland_system", "nwi_wetland_dist_m", "hydro_edaphic_niche_regime", "wetland_fidelity_concordance", "basionym_synonymy_type", "w_morph_simplex", "w_edaphic_simplex", "w_pheno_simplex", "w_geno_simplex", "geno_deme_weight_scale", "portal_metadata_lag_flag", "portal_lag_trigger_gate", "is_marginal_range_extension", "backbone_basionym_name", "protologue_url", "natureserve_global_rank", "nwpl_indicator_code", "nwpl_wetland_score", "is_centroid_or_inst_coord", "coord_quarantine_reason", "typified_basionym", "verbatim_taxon_concept", "concept_synonymy_status", "identification_year", "is_open_or_hybrid_concept", "is_sensitive_locality", "env_mahal_d2", "env_mcd_outlier_flag", "ssurgo_lithic_series_pct", "ecotype_regime", "lithic_outcrop_index", "summer_moisture_deficit_idx", "maritime_continentality_idx", "hopkins_adjusted_doy", "hopkins_adjusted_doy_resid", "anthesis_dominance_weight", "allochronic_bimodality_delta_bic", "nearest_type_niche_basionym", "nearest_type_basionym_edaphic_z", "cauline_cie_l_q85_sheet_delta", "basal_to_cauline_wool_delta", "habitat_text_class", "niche_bc_5d", "niche_sorensen_hv", "ECT_PC8", "hgb_predicted_taxon", "student_t_gmm_k", "root_spread_ar", "phyllary_tip_melanism_l", "novel_entity_id", "conformal_prediction_set", "is_reassigned_inbound", "original_portal_taxon", "self_morph_neff", "bf_prior_free_vs_given", "p_prior_free_given", "congener_core_capture", "outcrop_ler_10km", "dtb_abs_cm_250m", "stream_a_bio_lineage", "stream_b_ecotype_regime", "ecotype_biological_gate_status", "morph_stream_b_selected_vars", "morph_stream_b_msr_boot_p", "geno_stream_a_gdi", "geno_stream_b_contig_oof_gdi", "geno_stream_b_ibd_p", "geno_contig_split_ari"}
            if (
                "leaf_zone" not in el_cols
                or "area_mm2" not in el_cols
                or "ect_path" not in el_cols
                or "mask_is_upright" not in el_cols
                or "petiole_width_px" not in el_cols
                or "petiole_width_mm" not in el_cols
                or "efa_qc_pass" not in el_cols
                or "enclosed_void_frac" not in el_cols
                or "bilateral_lobe_symmetry" not in el_cols
                or "bbox_x1" not in el_cols
                or "basal_cordate_index" not in el_cols
                or "blade_cie_l_q85_sheet_delta" not in el_cols
                or "is_abaxial_pressed_leaf" not in el_cols
                or "ect_qc_pass" not in el_cols
                or "vest_gabor_aniso" not in el_cols
                or _tier_a_step02_needs_rebuild(conn)
                or _vouchers_needs_canonical_rebuild(conn)
                or "scale_source" not in leh_cols
                or "ECT_PC8" not in leh_cols
                or "bbox_x1" not in leh_cols
                or "lamina_trace_length_mm" not in leh_cols
                or "basal_cordate_index" not in leh_cols
                or "blade_cie_l_q85_sheet_delta" not in leh_cols
                or "is_abaxial_pressed_leaf" not in leh_cols
                or "cauline_leaf_count" not in om_cols
                or "ECT_PC1" not in om_cols
                or "ECT_PC8" not in om_cols
                or "hgb_predicted_taxon" not in om_cols
                or "student_t_gmm_k" not in om_cols
                or "conformal_prediction_set" not in om_cols
                or "blade_width_mm" not in om_cols
                or "scale_source" not in om_cols
                or "is_promoted_bronze" not in om_cols
                or "within_rosette_efa_dispersion" not in om_cols
                or "basal_cordate_index" not in om_cols
                or "blade_cie_l_q85_sheet_delta" not in om_cols
                or "abaxial_leaf_fraction" not in om_cols
                or "ontogeny_mid_curvature" not in om_cols or "rosette_span_mm" not in om_cols or "total_basal_leaf_length_mm" not in om_cols
                or "ssurgo_lithic_series_pct" not in ec_cols
                or "topo_tri_500m" not in ec_cols
                or "topo_elev_range_500m" not in ec_cols
                or "climate_source" not in ec_cols
                or "outcrop_ler_10km" not in ec_cols
                or "dtb_abs_cm_250m" not in ec_cols
                or "macrostrat_lith_class" not in ec_cols
                or "epa_l4_code" not in ec_cols
                or "env_mahal_d2" not in srf_cols
                or "env_mcd_outlier_flag" not in srf_cols
                or "ecotype_regime" not in srf_cols
                or "lithic_outcrop_index" not in srf_cols
                or "summer_moisture_deficit_idx" not in srf_cols
                or "maritime_continentality_idx" not in srf_cols
                or "hopkins_adjusted_doy" not in srf_cols
                or "hopkins_adjusted_doy_resid" not in srf_cols
                or "anthesis_dominance_weight" not in srf_cols
                or "allochronic_bimodality_delta_bic" not in srf_cols
                or "nearest_type_niche_basionym" not in srf_cols
                or "nearest_type_basionym_edaphic_z" not in srf_cols
                or "habitat_text_class" not in srf_cols
                or "niche_bc_5d" not in srf_cols
                or "niche_sorensen_hv" not in srf_cols
                or "stream_a_bio_lineage" not in srf_cols
                or "stream_b_ecotype_regime" not in srf_cols
                or "ecotype_biological_gate_status" not in srf_cols
                or "exsiccatae_key" not in gs_cols
                or "genbank_accession" not in gs_cols
                or "coordinateUncertainty" not in gs_cols
                or "is_centroid_or_inst_coord" not in gs_cols
                or "coord_quarantine_reason" not in gs_cols
                or "typified_basionym" not in gs_cols
                or "concept_synonymy_status" not in gs_cols
                or "is_open_or_hybrid_concept" not in gs_cols
                or "w_morph_simplex" not in ct_cols
                or "w_edaphic_simplex" not in ct_cols
                or "w_pheno_simplex" not in ct_cols
                or "w_geno_simplex" not in ct_cols
                or "geno_deme_weight_scale" not in ct_cols
                or "portal_metadata_lag_flag" not in ct_cols
                or "portal_lag_trigger_gate" not in ct_cols
                or "is_marginal_range_extension" not in ct_cols
                or "novel_entity_id" not in ct_cols
                or "bf_prior_free_vs_given" not in ct_cols
                or "is_reassigned_inbound" not in rac_cols
                or "self_morph_neff" not in om_cols
                or "bf_prior_free_vs_given" not in om_cols
                or "morph_stream_b_selected_vars" not in om_cols
                or "morph_stream_b_msr_boot_p" not in om_cols
                or "geno_stream_a_gdi" not in gla_cols
                or "geno_stream_b_contig_oof_gdi" not in gla_cols
                or "geno_stream_b_ibd_p" not in gla_cols
                or "geno_contig_split_ari" not in gla_cols
                or not req_mv_cols.issubset(mv_cols)
            ):
                _migrate_dynamic_schema_columns(conn, recreate_view=True)
            hic_cols = (
                {str(r[1]) for r in conn.execute("PRAGMA table_info(historical_infraspecific_concepts);").fetchall()}
                if "historical_infraspecific_concepts" in existing_objs
                else set()
            )
            if (
                "historical_infraspecific_concepts" not in existing_objs
                or "voucher_historical_concepts" not in existing_objs
                or "current_taxonomic_status" not in hic_cols
            ):
                ensure_historical_concept_tables(conn)
            ts_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(taxon_synonyms);").fetchall()}
            if "canonical_taxon" not in ts_cols:
                ensure_v2_curation_and_micro_schema(conn)
            has_om_idx = conn.execute(
                "SELECT 1 FROM sqlite_master WHERE type = 'index' AND name = 'idx_otu_morphometrics_run_species';"
            ).fetchone()
            if has_om_idx is None:
                conn.execute(
                    "CREATE INDEX IF NOT EXISTS idx_otu_morphometrics_run_species ON otu_morphometrics(run_id, species_standardized);"
                )
            conn.execute("PRAGMA foreign_keys = ON;")
            return

    migrate_database_schema(conn)

__all__ = (
    "_migrate_vouchers_schema_columns", "_migrate_dynamic_schema_columns",
    "migrate_database_schema", "init_db_schema",
)
