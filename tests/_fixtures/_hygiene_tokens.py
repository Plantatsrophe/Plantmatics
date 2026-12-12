"""Retired legacy framework and pruned helper token blocklists consumed by `_hygiene_specs.py`."""

from __future__ import annotations

from typing import Tuple

FORBIDDEN_LEGACY_LM2_TOKENS: Tuple[str, ...] = (
    "LeafMachine2", "leafmachine2", ".venv_LM2", "setup_leafmachine2", "configure_leafmachine2",
    "lm2_data_loader", "lm2_inference_engines", "lm2_geometry_utils", "finetune_lm2_pcd",
    "PointRendInferenceEngine", "LM2Stage1Detector", "detectron2",
)

FORBIDDEN_OBSOLETE_SAM2_AND_PRUNED_HELPER_TOKENS: Tuple[str, ...] = (
    # SAM-2 & tuning tokens
    "sam2", "SAM2", "annotate_with_sam2", "sam2_annotator_utils", "SAM2BoundaryRefiner",
    "SAM2PromptBundle", "refine_mask_with_sam2", "tune_geometry_parameters", "run_calibrate_geometry",
    # Pruned helper tokens
    "detect_ruler_scale_hough", "trim_petiole_tail", "_sample_cross_sectional_widths",
    "_disambiguate_base_apex_endpoints", "homologize_contour_starting_point",
    "_align_and_normalize_contour", "align_contour_basal_apical", "is_non_lamina_petiole_ribbon",
    "extract_protologue_authors", "dissected_frond", "rescued_fronds", "step02_dissected_frond_rescue", "_frond_", "DISSECTED_FROND_ECT_ONLY",
    # Pre-LeafMachine3 legacy Python QC, mask-bridging & Tier-2 reflection tokens
    "leaf_gatekeeper", "LeafRoutingResult", "TIER_1_DIRECT", "TIER_2_REFLECTED",
    "Tier_1_Direct", "Tier_2_Reflected", "Tier_1_Pure", "Tier_2_Fallback",
    "tier1_intact", "tier2_reflected", "assigned_tier", "tier_assignment",
    "ucs_score", "min_ucs", "min_solidity", "enable_geometric_qc",
    "is_botanical_dissection", "compute_geometric_metrics", "compute_classical_shape_descriptors",
    "_prepare_lamina_mask", "extract_tier1_pristine", "compute_sheet_adaptive_min_blade_area_cm2",
    "FoldDetectionConfig", "DissectionConfig", "n_tier1_leaves", "n_tier2_leaves",
    "is_folded", "reflection_applied", "render_tier1_vs_tier2_2d_pdf",
    "tier_symmetry_validation", "tier1_vs_tier2_density_overlay", "find_lamina_midrib_endpoints",
    # Purged Steps 1-4 twin columns & circular helpers (Zero-Trust Variable Overhaul)
    "determiner_raw", "pheno_sin", "pheno_cos", "calculate_circular_phenology",
    "capitulum_aspect_ratio", "blade_length_to_width_ratio", "blade_area_cm2",
    "x_norm", "y_norm", "Sym_PC", "is_promoted_anchor", "heteroblasty_index",
    "whiten_intraspecific_deme_plasticity", "compute_cluster_spatial_segregation_p",
    "residualize_within_deme_phenophase_plasticity", ".augment_foliar_architecture_features",
    ".compute_soft_geo_range_log_prior",
    # Purged Step 6 twin columns, obsolete vision hooks, and misnumbered step07/08 helpers
    "w_vision_kappa", "dinov2_predicted_taxon", "vision_conflict_flag", "final_curation_triage",
    "morphometrics_misidentification_flags", "probabilistic_anomaly_score", "composite_conflict_score",
    "integrative_consensus_prob", "n_active_modalities", "render_step07_synthesis_plate_pdf",
    "render_step08_complex_discovery_pdf", "load_step08_merged_inputs",
    "fig07_multimodal_discordance_summary", "fig07b_taxonomic_treatment_summary",
    # Retired Step 06 synthesis / Step 06b / Step 08 helper names and complex-table twin columns
    "06_triage_dashboard_synthesis", "step06b", "Step 06b", "fig06a_integrative_taxonomic_synthesis",
    "fig06b_taxon_complex_delimitation_network", "fig06c_", "ingest_genetic_data",
    "07_discover_taxon_complexes", "render_step07_complex_discovery_pdf",
    ".discover_step08_eco_cols", ".discover_step08_dynamic_morph_cols",
    "resolve_step08_morph_features", "resolve_step08_eco_predictors",
    ".parse_step08_semicolon", ".sort_step08_pcs", "n_Pure_Gold_Silver",
    "leiden_community", "ward_silhouette_cluster", "top_neighbor_1", "top_neighbor_2",
    "kappa_morph_weight", "kappa_eco_weight", "fig_empirical_taxon_complex_network",
    "vision_xai_audit", "dinov2_feature_cache", "cda_biplot_pdf",
    "generate_cda_biplot_pdf", "render_allometry_diagnostic_pdf", "render_cda_biplot_4panel_pdf",
    # Retired Step 02 mask-mutating & custom ONNX wrapper tokens
    "_subtract_interior_mounting_paper_pockets", "_build_native_lm3_crop_masks",
    "harmonize_upright_mask_sinus_bridges", "open_hairline_sinus_bridges_and_measure_voids",
    "bridge_already_opened", "compute_eroded_blade_cie_l_metrics", "bridge_dissected_rachis_components",
    "LM3LeafSegmenterEngine", "LM3PoseLandmarkEngine", "execute_wave_engine",
    "_reduce_crop_predictions_native_lm3",
    # Retired Step 03 dead & duplicated helper tokens
    "summarize_otu_dissection_metrics", "strip_deprecated_step03_cli_args",
    "compute_polygon_solidity",
    # Retired Step 04 dead & duplicated helper tokens
    "generate_allometry_diagnostic_plot", "run_gmm_k1_vs_k2_bootstrap_lrt",
    "generate_cda_biplot_png", ".project_shared_topology_rows_step04",
    # Retired Step 05 pedology, hardpan, & discontinuous composite tokens
    "resdept_all_cm_p", "dom_comp <- tab_res", "100.0 * pmax(0.0, 1.0 - bd_v",
    "0.65 * az_flag", "0.50 * wet_u", ".norm_suf",
    # Retired Step 07 post-selection helper tokens
    ".circular_watson_williams_or_perm_p",
    # Retired Step 02-07 backfills, wrappers, DINOv2/CV tokens, & B1-B4 shims
    "refresh_step02_native_lm3_clean", "rescore_step02_capitula_counts", "LM3SpecimenSegmenter",
    "LM3PlantDetector", "lm3_inference_engines", "step02_pipe_wave_runner",
    "METHOD_LLR_HYST_KEEPBLOBS", "is_high_dpi", "dinov2", "DINOv2", "crown_fallback_px",
    "backfill_conservative_quality_gate", "backfill_lm3_petiole_and_height",
    "quarantine_non_herbarium_vouchers", "step02_lm3_backfill", "_pairwise_site_divergence_blocks",
    "compute_area_mm2", "load_precomputed_plant_labels", "compute_work_scale",
    "_draw_solidity_vs_ar_zone_panel", "extract_calibrated_interior_cutout",
    "has_public_or_organellar_payload", ".check_homotypic_gw", ".place_organellar_loci",
    ".copy_focal_taxon_artifact", "format_cda_loading_labels", "resolve_pcd_weights",
    "build_four_stage_commands", "render_cda_biplot_4panel_png", "resample_normalized_contour",
    "crop_leaf_bbox_with_padding", "reproject_crop_mask_to_sheet", "_ORIG_REPEL_MEDOID",
    "resolve_sdm_target_groups_with_ecotypes", "_write_tree_derived_supermatrix",
    # Retired Step 07 obsolete 75%-rule & Patten-Unitt tokens (Statistical Modernization)
    "patten_unitt", "passes_75_rule",
    # LeafMachine2 tokens
    *FORBIDDEN_LEGACY_LM2_TOKENS,
)
