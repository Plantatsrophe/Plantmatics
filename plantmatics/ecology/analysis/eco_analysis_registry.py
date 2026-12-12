"""Declarative 20-module ecological analysis catalog, 6 presets, and strict spatial applicability gate."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Tuple

ECOLOGICAL_ANALYSIS_GROUPS: Tuple[Dict[str, str], ...] = (
    {"id": "hygiene_predictors", "title": "1. Coordinate Hygiene, Rhizosphere & Collinearity"},
    {"id": "niche_edaphic", "title": "2. Niche Overlap, Hypervolumes & Edaphic Chemistry"},
    {"id": "classification_ecotypes", "title": "3. Spatial Classification, Ecotypes & Disjunction"},
    {"id": "sdm_scenarios", "title": "4. Species Distribution Models & Climate Scenarios"},
    {"id": "phenology_biotic", "title": "5. All-Biome Phenology & Biotic / Community Niche"},
    {"id": "conservation_synthesis", "title": "6. IUCN Range Geometry & Step 07 Handoff"},
)


@dataclass(frozen=True)
class EcologicalAnalysisSpec:
    """Metadata, spatial/sample preconditions, and parameter schema for one selectable Step 05 module."""

    analysis_id: str
    group_id: str
    title: str
    description: str
    required_any_capabilities: Tuple[str, ...] = ()
    required_all_capabilities: Tuple[str, ...] = ()
    min_occurrences: int = 3
    min_taxa: int = 1
    prerequisites: Tuple[str, ...] = ()
    runtime_tier: str = "fast"
    default_params: Dict[str, Any] = field(default_factory=dict)
    param_schema: Tuple[Dict[str, Any], ...] = ()
    inapplicable_hint: str = ""

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        for k in ("required_any_capabilities", "required_all_capabilities", "prerequisites", "param_schema"):
            d[k] = list(d[k])
        return d


ECOLOGICAL_ANALYSIS_CATALOG: Tuple[EcologicalAnalysisSpec, ...] = (
    # Group 1: Coordinate Hygiene, Extraction & Collinearity
    EcologicalAnalysisSpec(
        "coord_hygiene_and_thinning", "hygiene_predictors",
        "Coordinate Quarantine, Spatial Thinning & Accessible Area (M)",
        "Quarantines political centroids, institution pins, and high-uncertainty points, applies spatial thinning, and builds Accessible Area M.",
        required_all_capabilities=("georef_occurrences",),
        min_occurrences=3,
        default_params={"max_uncertainty_m": 5000, "spatial_thin_km": 5.0, "m_buffer_km": 150.0},
        param_schema=(
            {"key": "max_uncertainty_m", "label": "Max Coord Uncertainty (m)", "type": "number", "min": 500, "max": 50000, "step": 500},
            {"key": "spatial_thin_km", "label": "Spatial Thinning (km)", "type": "number", "min": 0, "max": 50, "step": 1},
            {"key": "m_buffer_km", "label": "Accessible Area M Buffer (km)", "type": "number", "min": 25, "max": 500, "step": 25},
        ),
        inapplicable_hint="Requires at least 3 clean georeferenced occurrences.",
    ),
    EcologicalAnalysisSpec(
        "bauplan_rhizosphere_extract", "hygiene_predictors",
        "Multi-Depth Rhizosphere, Terrain & Custom Layer Extraction",
        "Integrates SoilGrids horizons to Bauplan root depth (0-15 to 0-200 cm), derives terrain metrics, and extracts custom rasters/vectors.",
        required_all_capabilities=("georef_occurrences",),
        required_any_capabilities=("spatial_rasters", "vector_layers", "global_layers"),
        min_occurrences=3,
        prerequisites=("coord_hygiene_and_thinning",),
        runtime_tier="moderate",
        default_params={"root_depth_cm": "auto", "uncertainty_disk_avg": True},
        param_schema=(
            {"key": "root_depth_cm", "label": "Rhizosphere Depth", "type": "select", "options": ["auto", "0-15cm", "0-30cm", "0-60cm", "0-200cm"]},
            {"key": "uncertainty_disk_avg", "label": "Uncertainty-Disk Extraction", "type": "boolean"},
        ),
        inapplicable_hint="Requires georeferenced points plus global or custom spatial layers.",
    ),
    EcologicalAnalysisSpec(
        "collinearity_and_vif_screen", "hygiene_predictors",
        "Collinearity (|r|) & VIF Predictor Screening",
        "Prunes collinear predictors above |r| or VIF ceilings and drops zero-variance or point-mass artifacts.",
        required_any_capabilities=("extracted_predictors", "in_situ_env"),
        min_occurrences=4,
        default_params={"max_abs_r": 0.70, "max_vif": 5.0},
        param_schema=(
            {"key": "max_abs_r", "label": "Max Pairwise |r|", "type": "number", "min": 0.50, "max": 0.95, "step": 0.05},
            {"key": "max_vif", "label": "Max VIF", "type": "number", "min": 2.0, "max": 15.0, "step": 1.0},
        ),
        inapplicable_hint="Requires extracted spatial predictors or in-situ environmental measurements.",
    ),
    # Group 2: Niche Overlap, Hypervolumes & Edaphic Chemistry
    EcologicalAnalysisSpec(
        "niche_pca_env_ordination", "niche_edaphic",
        "PCA-env / FAMD Niche Ordination & Breadth (Levins B2)",
        "Builds mixed continuous + categorical ecological niche axes and scores taxon niche breadth.",
        required_all_capabilities=("env_matrix",),
        min_occurrences=4,
        default_params={"n_axes": 3},
        param_schema=({"key": "n_axes", "label": "Ordination Axes", "type": "number", "min": 2, "max": 5, "step": 1},),
        inapplicable_hint="Requires >= 4 samples with environmental predictors or field measurements.",
    ),
    EcologicalAnalysisSpec(
        "schoener_d_nunes_pearson", "niche_edaphic",
        "Schoener's D, Warren's I & Nunes-Pearson Background Null",
        "Tests pairwise niche divergence against spatially explicit background availability inside Accessible Area M.",
        required_all_capabilities=("env_matrix", "georef_occurrences"),
        min_occurrences=6, min_taxa=2,
        prerequisites=("niche_pca_env_ordination",),
        runtime_tier="moderate",
        default_params={"n_permutations": 199},
        param_schema=({"key": "n_permutations", "label": "Null Permutations", "type": "number", "min": 49, "max": 999, "step": 50},),
        inapplicable_hint="Requires >= 2 named taxa across >= 6 georeferenced localities.",
    ),
    EcologicalAnalysisSpec(
        "nd_hypervolume_overlap", "niche_edaphic",
        "Multi-Dimensional KDE Hypervolume Overlap",
        "Quantifies n-dimensional environmental hypervolume overlap (Sorensen/Jaccard/Bhattacharyya) with permutation nulls.",
        required_all_capabilities=("env_matrix",),
        min_occurrences=10, min_taxa=2,
        prerequisites=("niche_pca_env_ordination",),
        runtime_tier="moderate",
        default_params={"n_axes": 3},
        param_schema=({"key": "n_axes", "label": "Hypervolume Dimensions", "type": "number", "min": 2, "max": 5, "step": 1},),
        inapplicable_hint="Requires >= 2 taxa with at least 10 total environmental observations.",
    ),
    EcologicalAnalysisSpec(
        "edaphic_substrate_contingency", "niche_edaphic",
        "Bedrock, Wetland & In-Situ Lab Soil Chemistry PERMANOVA",
        "Tests bedrock/substrate specialization (Fisher/Chi-sq) and lab soil pH / Ca:Mg serpentine divergence (PERMANOVA & Wilcoxon).",
        required_any_capabilities=("categorical_substrate", "lab_soil_chemistry"),
        min_occurrences=4, min_taxa=2,
        default_params={"n_perms": 199, "flag_serpentine_ca_mg": True},
        param_schema=(
            {"key": "n_perms", "label": "PERMANOVA Permutations", "type": "number", "min": 49, "max": 999, "step": 50},
            {"key": "flag_serpentine_ca_mg", "label": "Flag Ca:Mg < 1 Serpentine", "type": "boolean"},
        ),
        inapplicable_hint="Requires >= 2 taxa with bedrock/wetland layers or an in-situ lab soil chemistry CSV.",
    ),
    # Group 3: Spatial Classification, Ecotypes & Disjunction
    EcologicalAnalysisSpec(
        "spatial_rf_block_cv", "classification_ecotypes",
        "Spatially Blocked OOF Random Forest & MEM Importance",
        "Trains spatially block-cross-validated Random Forests with Moran's Eigenvector Map decoupling for unbiased ecological assignment.",
        required_all_capabilities=("env_matrix", "georef_occurrences"),
        min_occurrences=10, min_taxa=2,
        prerequisites=("collinearity_and_vif_screen",),
        runtime_tier="moderate",
        default_params={"n_trees": 500, "mem_decoupling": True},
        param_schema=(
            {"key": "n_trees", "label": "Forest Trees", "type": "number", "min": 100, "max": 1000, "step": 100},
            {"key": "mem_decoupling", "label": "MEM Spatial Decoupling", "type": "boolean"},
        ),
        inapplicable_hint="Requires >= 2 taxa across >= 10 georeferenced observations with predictors.",
    ),
    EcologicalAnalysisSpec(
        "potts_mrf_ecotype_discovery", "classification_ecotypes",
        "Potts-MRF Spatial Ecotype Discovery (K = 1..Kmax)",
        "Fits Precision-Weighted Student-t Potts Markov Random Field mixtures to detect intraspecific edaphic/climatic ecotypes.",
        required_all_capabilities=("env_matrix", "georef_occurrences"),
        min_occurrences=12,
        prerequisites=("niche_pca_env_ordination",),
        runtime_tier="moderate",
        default_params={"k_max": 4},
        param_schema=({"key": "k_max", "label": "Max Ecotypes (Kmax)", "type": "number", "min": 2, "max": 6, "step": 1},),
        inapplicable_hint="Requires >= 12 georeferenced observations with environmental predictors.",
    ),
    EcologicalAnalysisSpec(
        "allopatry_barrier_mst_audit", "classification_ecotypes",
        "Scale-Free Allopatry Barrier Test & MST Disjunction",
        "Distinguishes sympatry, parapatry, and true geographic disjunction using Minimum Spanning Tree barrier ratios.",
        required_all_capabilities=("georef_occurrences",),
        min_occurrences=6, min_taxa=2,
        default_params={"sympatry_buffer_km": 25.0},
        param_schema=({"key": "sympatry_buffer_km", "label": "Contact Zone Buffer (km)", "type": "number", "min": 5, "max": 100, "step": 5},),
        inapplicable_hint="Requires >= 2 taxa across >= 6 georeferenced localities.",
    ),
    EcologicalAnalysisSpec(
        "type_locality_niche_control", "classification_ecotypes",
        "Type-Locality Ecological Anchor Control",
        "Anchors each species' ecological envelope to verified type localities to flag ecologically misplaced vouchers.",
        required_all_capabilities=("env_matrix", "type_specimens"),
        min_occurrences=4,
        prerequisites=("niche_pca_env_ordination",),
        default_params={"outlier_alpha": 0.05},
        param_schema=({"key": "outlier_alpha", "label": "Outlier Tail Alpha", "type": "number", "min": 0.01, "max": 0.15, "step": 0.01},),
        inapplicable_hint="Requires at least 1 georeferenced nomenclatural type specimen.",
    ),
    # Group 4: SDMs & Climate-Shift Projections
    EcologicalAnalysisSpec(
        "ensemble_sdm_boyce", "sdm_scenarios",
        "Terrestrial-Masked Ensemble SDM (MaxEnt + Spatial RF + Boyce)",
        "Fits terrestrial-masked ensemble Species Distribution Models calibrated with Continuous Boyce Index (CBI), TSS, and AUC-PR.",
        required_all_capabilities=("georef_occurrences", "spatial_rasters", "sdm_sample_floor_met"),
        min_occurrences=10,
        prerequisites=("coord_hygiene_and_thinning", "collinearity_and_vif_screen"),
        runtime_tier="heavy",
        default_params={"include_maxent": True, "include_rf": True, "cv_folds": 5},
        param_schema=(
            {"key": "include_maxent", "label": "Include MaxEnt", "type": "boolean"},
            {"key": "include_rf", "label": "Include Spatial RF", "type": "boolean"},
            {"key": "cv_folds", "label": "Spatial CV Folds", "type": "number", "min": 3, "max": 10, "step": 1},
        ),
        inapplicable_hint="Requires >= 10 spatially unique localities per taxon and active spatial raster layers.",
    ),
    EcologicalAnalysisSpec(
        "sdm_response_and_mess", "sdm_scenarios",
        "Partial Response Curves & MESS Extrapolation Map",
        "Generates marginal suitability response curves and Multivariate Environmental Similarity Surface (MESS) clamping alerts.",
        required_all_capabilities=("georef_occurrences", "spatial_rasters", "sdm_sample_floor_met"),
        min_occurrences=10,
        prerequisites=("ensemble_sdm_boyce",),
        runtime_tier="moderate",
        default_params={"top_n_curves": 6},
        param_schema=({"key": "top_n_curves", "label": "Top Predictor Curves", "type": "number", "min": 2, "max": 12, "step": 1},),
        inapplicable_hint="Requires Ensemble SDM eligibility (>= 10 unique localities per taxon).",
    ),
    EcologicalAnalysisSpec(
        "climate_shift_paleo_proj", "sdm_scenarios",
        "Future Climate (CMIP6) & Paleo (LGM) Range-Shift Projection",
        "Projects calibrated SDMs onto future SSP2-4.5 / SSP5-8.5 or Last Glacial Maximum scenarios to measure range shift and refugia.",
        required_all_capabilities=("georef_occurrences", "spatial_rasters", "sdm_sample_floor_met", "scenario_rasters"),
        min_occurrences=10,
        prerequisites=("ensemble_sdm_boyce",),
        runtime_tier="heavy",
        default_params={"dispersal_mode": "contiguous"},
        param_schema=({"key": "dispersal_mode", "label": "Dispersal Assumption", "type": "select", "options": ["unlimited", "contiguous", "none"]},),
        inapplicable_hint="Requires >= 10 unique localities/taxon AND an enabled CMIP6/LGM scenario preset or custom scenario raster.",
    ),
    # Group 5: All-Biome Phenology & Biotic / Community Niche
    EcologicalAnalysisSpec(
        "circular_phenology_all_biome", "phenology_biotic",
        "All-Biome Circular Phenology (Solar Declination & Bimodal EM)",
        "Models reproductive seasonality across temperate Hopkins gradients, Austral Dec-Feb floras, Mediterranean pulses, and bimodal tropics.",
        required_all_capabilities=("phenology_dates",),
        min_occurrences=8,
        default_params={"biome_regime": "auto"},
        param_schema=({"key": "biome_regime", "label": "Biome Phenology Regime", "type": "select", "options": ["auto", "north_temperate", "south_temperate_austral", "mediterranean_winter_wet", "tropical_bimodal_monsoon"]},),
        inapplicable_hint="Requires at least 8 records with collection/flowering dates (DOY).",
    ),
    EcologicalAnalysisSpec(
        "allochronic_isolation_overlap", "phenology_biotic",
        "Allochronic Flowering Overlap (Delta-4) & Phase Isolation",
        "Computes Ridout-Linkie circular overlap coefficients (Delta-4) and Watson-Wheeler phase tests for prezygotic temporal isolation.",
        required_all_capabilities=("phenology_dates",),
        min_occurrences=10, min_taxa=2,
        prerequisites=("circular_phenology_all_biome",),
        default_params={"bootstrap_reps": 200},
        param_schema=({"key": "bootstrap_reps", "label": "Bootstrap Replicates", "type": "number", "min": 50, "max": 500, "step": 50},),
        inapplicable_hint="Requires >= 2 taxa with at least 10 dated phenology observations.",
    ),
    EcologicalAnalysisSpec(
        "community_biotic_indval", "phenology_biotic",
        "Associate-Species Community NMDS, PERMANOVA & IndVal",
        "Ordinates associate-species vegetation plots or pollinator guild matrices to quantify biotic niche partitioning and indicator taxa.",
        required_any_capabilities=("community_matrix", "pollinator_table"),
        min_occurrences=4,
        default_params={"dissimilarity": "bray", "n_perms": 199},
        param_schema=(
            {"key": "dissimilarity", "label": "Dissimilarity Index", "type": "select", "options": ["bray", "jaccard"]},
            {"key": "n_perms", "label": "PERMANOVA Permutations", "type": "number", "min": 49, "max": 999, "step": 50},
        ),
        inapplicable_hint="Requires an uploaded associate-species community plot CSV or pollinator guild table.",
    ),
    # Group 6: IUCN Range Geometry & Step 07 Handoff
    EcologicalAnalysisSpec(
        "iucn_eoo_aoo_metrics", "conservation_synthesis",
        "IUCN Range Geometry (EOO, 2x2 km AOO & Criterion B Preview)",
        "Computes exact metric Equal-Area EOO (convex hull + alpha-hull) and 2x2 km grid AOO with Criterion B threat labels for Publication Studio.",
        required_all_capabilities=("georef_occurrences",),
        min_occurrences=3,
        default_params={"aoo_grid_km": 2.0, "sync_publication_studio": True},
        param_schema=(
            {"key": "aoo_grid_km", "label": "AOO Grid Cell (km)", "type": "number", "min": 1, "max": 10, "step": 1},
            {"key": "sync_publication_studio", "label": "Sync to Publication Studio IUCN", "type": "boolean"},
        ),
        inapplicable_hint="Requires at least 3 clean georeferenced occurrences.",
    ),
    EcologicalAnalysisSpec(
        "ibe_partial_rda_mantel", "conservation_synthesis",
        "Isolation-by-Environment (Partial RDA & Mantel IBD vs. IBE)",
        "Partitions trait or genetic divergence into environmental selection (IBE) vs. geographic distance (IBD).",
        required_all_capabilities=("env_matrix", "georef_occurrences"),
        min_occurrences=8,
        prerequisites=("niche_pca_env_ordination",),
        runtime_tier="moderate",
        default_params={"n_permutations": 499},
        param_schema=({"key": "n_permutations", "label": "Mantel / RDA Permutations", "type": "number", "min": 99, "max": 1999, "step": 100},),
        inapplicable_hint="Requires >= 8 georeferenced observations with environmental predictors.",
    ),
    EcologicalAnalysisSpec(
        "step07_ecology_export_plates", "conservation_synthesis",
        "Step 07 SQLite Handoff & Dynamic Selected-Only 300-DPI Plates",
        "Persists ecological verdicts, phenology anomalies, and IUCN metrics to SQLite 20261127 and renders selected-only 300-DPI PNG plates.",
        required_any_capabilities=("georef_occurrences", "in_situ_env", "phenology_dates", "community_matrix"),
        min_occurrences=1,
        inapplicable_hint="Requires at least one parsed ecological or occurrence input.",
    ),
)

_SPEC_BY_ID: Dict[str, EcologicalAnalysisSpec] = {s.analysis_id: s for s in ECOLOGICAL_ANALYSIS_CATALOG}

ECOLOGICAL_ANALYSIS_PRESETS: Tuple[Dict[str, Any], ...] = (
    {
        "preset_id": "auto_recommended",
        "title": "Auto-Recommended",
        "subtitle": "Enables all scientifically valid core ecological analyses plus IUCN EOO/AOO.",
        "analysis_ids": [s.analysis_id for s in ECOLOGICAL_ANALYSIS_CATALOG],
    },
    {
        "preset_id": "fast_point_niche",
        "title": "Fast Point-Niche",
        "subtitle": "Rapid hygiene, PCA-env, Schoener D, Spatial RF, phenology, and IUCN EOO/AOO (< 1 min, skips SDM grids).",
        "analysis_ids": [
            "coord_hygiene_and_thinning", "bauplan_rhizosphere_extract", "collinearity_and_vif_screen",
            "niche_pca_env_ordination", "schoener_d_nunes_pearson", "spatial_rf_block_cv",
            "type_locality_niche_control", "circular_phenology_all_biome", "iucn_eoo_aoo_metrics",
            "step07_ecology_export_plates",
        ],
    },
    {
        "preset_id": "full_niche_sdm",
        "title": "Full Niche & SDM",
        "subtitle": "Adds n-D Hypervolumes, Ensemble MaxEnt + Spatial RF SDMs, Boyce, MESS, and Allopatry MST.",
        "analysis_ids": [
            "coord_hygiene_and_thinning", "bauplan_rhizosphere_extract", "collinearity_and_vif_screen",
            "niche_pca_env_ordination", "schoener_d_nunes_pearson", "nd_hypervolume_overlap",
            "spatial_rf_block_cv", "allopatry_barrier_mst_audit", "ensemble_sdm_boyce",
            "sdm_response_and_mess", "iucn_eoo_aoo_metrics", "step07_ecology_export_plates",
        ],
    },
    {
        "preset_id": "edaphic_microhabitat",
        "title": "Edaphic & Field Lab",
        "subtitle": "Multi-depth soils, Bedrock/Wetland contingency, Lab Soil PERMANOVA, Potts-MRF, and Community IndVal.",
        "analysis_ids": [
            "coord_hygiene_and_thinning", "bauplan_rhizosphere_extract", "collinearity_and_vif_screen",
            "niche_pca_env_ordination", "edaphic_substrate_contingency", "potts_mrf_ecotype_discovery",
            "community_biotic_indval", "ibe_partial_rda_mantel", "step07_ecology_export_plates",
        ],
    },
    {
        "preset_id": "all_biome_phenology",
        "title": "All-Biome Phenology",
        "subtitle": "Solar-declination circular phenology, bimodal tropical EM, allochronic Delta-4 overlap, and pollinators.",
        "analysis_ids": [
            "coord_hygiene_and_thinning", "circular_phenology_all_biome", "allochronic_isolation_overlap",
            "community_biotic_indval", "step07_ecology_export_plates",
        ],
    },
    {
        "preset_id": "conservation_iucn",
        "title": "Conservation & Climate",
        "subtitle": "Coordinate quarantine, IUCN EOO/AOO Criterion B, Ensemble SDM, MESS, and Future CMIP6 / Paleo LGM shifts.",
        "analysis_ids": [
            "coord_hygiene_and_thinning", "bauplan_rhizosphere_extract", "collinearity_and_vif_screen",
            "ensemble_sdm_boyce", "sdm_response_and_mess", "climate_shift_paleo_proj",
            "iucn_eoo_aoo_metrics", "step07_ecology_export_plates",
        ],
    },
)


def get_eco_analysis_spec(analysis_id: str) -> Optional[EcologicalAnalysisSpec]:
    return _SPEC_BY_ID.get(str(analysis_id).strip())


def evaluate_ecology_compatibility(profile: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """Evaluate strict spatial/sample applicability and plain-English lock reasons for all 20 modules."""
    caps = set(profile.get("capabilities") or [])
    n_clean = int(profile.get("n_clean_georef") or 0)
    n_tot = max(n_clean, int(profile.get("n_lab_soil_rows") or 0), int(profile.get("n_community_plots") or 0), int(profile.get("n_with_dates") or 0))
    n_taxa = int(profile.get("n_taxa") or 0)
    min_uniq = int(profile.get("min_unique_per_taxon") or 0)
    zero_ov = list(profile.get("zero_overlap_layers") or [])

    results: List[Dict[str, Any]] = []
    for spec in ECOLOGICAL_ANALYSIS_CATALOG:
        reasons: List[str] = []
        if spec.required_all_capabilities:
            miss = [c for c in spec.required_all_capabilities if c not in caps]
            if miss:
                if "sdm_sample_floor_met" in miss:
                    reasons.append(f"Requires >= 10 spatially unique localities per taxon for SDM fitting (minimum taxon has {min_uniq}).")
                else:
                    reasons.append(spec.inapplicable_hint or f"Missing required ecological data: {', '.join(miss)}.")
        if spec.required_any_capabilities and not any(c in caps for c in spec.required_any_capabilities):
            reasons.append(spec.inapplicable_hint or f"Requires one of: {', '.join(spec.required_any_capabilities)}.")
        eff_n = n_clean if "georef_occurrences" in spec.required_all_capabilities else n_tot
        if eff_n < spec.min_occurrences:
            reasons.append(f"Requires at least {spec.min_occurrences} valid observations (found {eff_n}).")
        if n_taxa < spec.min_taxa:
            reasons.append(f"Single-taxon study detected: pairwise tests require at least {spec.min_taxa} named taxa.")

        applicable = len(reasons) == 0
        caution = ""
        if applicable and zero_ov and spec.group_id in ("hygiene_predictors", "sdm_scenarios"):
            caution = f"Excluded {len(zero_ov)} custom raster(s) with 0% cohort overlap: {', '.join(zero_ov)}."

        item = spec.to_dict()
        item.update({
            "applicable": applicable,
            "recommended": applicable,
            "locked_reason": reasons[0] if reasons else "",
            "caution_note": caution,
        })
        results.append(item)
    return results
