"""Declarative 22-module vision & morphometrics catalog, 6 presets, and strict scale/data lock gate."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Tuple

MORPH_ANALYSIS_GROUPS: Tuple[Dict[str, str], ...] = (
    {"id": "vision_scale_qc", "title": "1. Vision, Scale Calibration & Organ QC"},
    {"id": "shape_homology", "title": "2. Shape Representation, Procrustes GPA & Symmetry"},
    {"id": "allometry_hygiene", "title": "3. Allometry, Heteroblasty & Batch Hygiene"},
    {"id": "ordination_fusion", "title": "4. Ordination, Mixed FAMD/Gower & Multi-Block MFA"},
    {"id": "discovery_modularity", "title": "5. Unsupervised GMM, OOF CDA, Disparity & Key Traits"},
    {"id": "types_synthesis", "title": "6. Type Anchors, PERMANOVA & Step 07 Handoff"},
)


@dataclass(frozen=True)
class MorphAnalysisSpec:
    """Metadata, scale/sample/Bauplan preconditions, and parameter schema for one Step 02-04 module."""

    analysis_id: str
    group_id: str
    title: str
    description: str
    required_any_capabilities: Tuple[str, ...] = ()
    required_all_capabilities: Tuple[str, ...] = ()
    min_specimens: int = 3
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


MORPH_ANALYSIS_CATALOG: Tuple[MorphAnalysisSpec, ...] = (
    # Group 1: Vision, Scale Calibration & Organ QC
    MorphAnalysisSpec(
        "lm3_bauplan_segmentation", "vision_scale_qc",
        "Herbarium Sheet Segmentation (LeafMachine3 + Bauplan Routing)",
        "Segments sheets using ONNX LeafMachine3 while honoring active Bauplan cut-branch, leaflet, and sidecar routing.",
        required_all_capabilities=("vision_sheets",),
        min_specimens=1, runtime_tier="heavy",
        default_params={"score_threshold": 0.40, "respect_bauplan_sidecars": True},
        param_schema=(
            {"key": "score_threshold", "label": "Detection Confidence", "type": "number", "min": 0.20, "max": 0.85, "step": 0.05},
            {"key": "respect_bauplan_sidecars", "label": "Honour Bauplan Sidecar Routing", "type": "boolean"},
        ),
        inapplicable_hint="Requires raw herbarium sheet images (Zero-Vision mode skips sheet segmentation automatically).",
    ),
    MorphAnalysisSpec(
        "scale_calibration_firewall", "vision_scale_qc",
        "Physical Scale & Caliper Calibration Firewall (mm)",
        "Audits ruler, 2-click caliper, .tps SCALE=, and metric CSV headers so uncalibrated pixels never contaminate physical size.",
        required_any_capabilities=("vision_sheets", "micro_organ_images", "outlines", "landmarks_2d_3d", "continuous_traits"),
        min_specimens=1,
        default_params={"strict_lock_uncalibrated": True},
        param_schema=({"key": "strict_lock_uncalibrated", "label": "Lock Size/Allometry if Uncalibrated", "type": "boolean"},),
        inapplicable_hint="Requires at least one image, outline, landmark, or continuous measurement source.",
    ),
    MorphAnalysisSpec(
        "micro_organ_scope_extract", "vision_scale_qc",
        "Dissecting-Scope Micro-Organ Extraction (Seeds, Perigynia, Sori)",
        "Extracts calibrated contours, aspect ratios, beak taper, and surface texture from dissecting-scope or macro organ photos.",
        required_all_capabilities=("micro_organ_images",),
        min_specimens=1, runtime_tier="moderate",
        default_params={"organ_target": "auto"},
        param_schema=({"key": "organ_target", "label": "Target Micro-Organ", "type": "select", "options": ["auto", "perigynium", "sorus", "seed", "cone_scale", "areole", "labellum", "achene"]},),
        inapplicable_hint="Requires uploaded dissecting-scope or macro micro-organ photos.",
    ),
    MorphAnalysisSpec(
        "repro_pheno_vestiture_score", "vision_scale_qc",
        "Multi-Clade Reproductive Phenophase & Vestiture Scoring",
        "Scores reproductive organs across 5 vascular clades (capitula, flowers, spikelets, fern sori, cones) and trichome texture.",
        required_any_capabilities=("vision_sheets", "micro_organ_images"),
        min_specimens=1, runtime_tier="moderate",
        default_params={"modality": "auto"},
        param_schema=({"key": "modality", "label": "Reproductive Modality", "type": "select", "options": ["auto", "capitulum_asteraceae", "angiosperm_flower_fruit", "graminoid_spikelet", "fern_sori_sporangia", "gymnosperm_cone"]},),
        inapplicable_hint="Requires herbarium sheets or reproductive micro-organ imagery.",
    ),
    # Group 2: Shape Representation, Procrustes GPA & Symmetry
    MorphAnalysisSpec(
        "closed_efa_harmonics", "shape_homology",
        "Closed-Outline Elliptic Fourier Analysis (EFA)",
        "Extracts dynamic harmonic power-calibrated Fourier descriptors respecting Bilateral, Asymmetric, or Radial symmetry modes.",
        required_all_capabilities=("outlines", "efa_eligible"),
        min_specimens=3,
        default_params={"harmonics": 12, "symmetry_mode": "auto"},
        param_schema=(
            {"key": "harmonics", "label": "Fourier Harmonics", "type": "number", "min": 6, "max": 24, "step": 2},
            {"key": "symmetry_mode", "label": "Symmetry Mode", "type": "select", "options": ["auto", "bilateral_symmetrized", "preserve_asymmetry", "radial_rotational"]},
        ),
        inapplicable_hint="Requires 2D outlines/masks and a Bauplan where closed-outline EFA is structurally valid.",
    ),
    MorphAnalysisSpec(
        "topological_ect_shape", "shape_homology",
        "Euler Characteristic Transform (ECT) Topological Shape",
        "Quantifies complex dissected fronds, compound leaves, grass blades, and spiny stems invariant to closed-contour breaks.",
        required_all_capabilities=("ect_eligible",),
        min_specimens=3, runtime_tier="moderate",
        default_params={"n_directions": 32},
        param_schema=({"key": "n_directions", "label": "ECT Directions", "type": "number", "min": 16, "max": 64, "step": 8},),
        inapplicable_hint="Requires 2D outlines, masks, or segmented images with ECT enabled.",
    ),
    MorphAnalysisSpec(
        "procrustes_gpa_landmarks", "shape_homology",
        "2D/3D Generalized Procrustes Analysis (GPA) & Consensus Shape",
        "Aligns .tps, .nts, or CSV landmarks via Kabsch SVD translation/scaling/rotation into Procrustes tangent coordinates.",
        required_all_capabilities=("landmarks_2d_3d",),
        min_specimens=3,
        default_params={"include_centroid_size": True},
        param_schema=({"key": "include_centroid_size", "label": "Export Log Centroid Size", "type": "boolean"},),
        inapplicable_hint="Requires an uploaded 2D or 3D landmark file (.tps, .nts, or landmark CSV) with >= 3 landmarks.",
    ),
    MorphAnalysisSpec(
        "asymmetry_decomposition_audit", "shape_homology",
        "Directional vs. Fluctuating Organ Asymmetry Audit",
        "Separates taxonomic directional asymmetry (oblique Begonia/Ulmus blades, curved fruits) from developmental noise.",
        required_any_capabilities=("outlines", "landmarks_2d_3d"),
        min_specimens=6,
        default_params={"decompose_da_fa": True},
        param_schema=({"key": "decompose_da_fa", "label": "Test Directional vs Fluctuating", "type": "boolean"},),
        inapplicable_hint="Requires >= 6 specimens with 2D outlines or geometric landmarks.",
    ),
    # Group 3: Allometry, Heteroblasty & Batch Hygiene
    MorphAnalysisSpec(
        "multivariate_allometry_rrpp", "allometry_hygiene",
        "Multivariate Size-Shape Allometry & Slope Homogeneity (RRPP)",
        "Tests Klingenberg size-shape allometry and within-taxon residualization strictly on physically mm-calibrated specimens.",
        required_all_capabilities=("calibrated_mm_scale", "any_morph_matrix"),
        min_specimens=6, runtime_tier="moderate",
        prerequisites=("scale_calibration_firewall",),
        default_params={"correct_mode": "auto", "r2_threshold": 0.10},
        param_schema=(
            {"key": "correct_mode", "label": "Allometry Residualization", "type": "select", "options": ["auto", "always", "never"]},
            {"key": "r2_threshold", "label": "Min R2 Trigger", "type": "number", "min": 0.05, "max": 0.30, "step": 0.05},
        ),
        inapplicable_hint="Scale Calibration Firewall: requires >= 6 specimens with verified mm scale calibration.",
    ),
    MorphAnalysisSpec(
        "heteroblasty_zone_partition", "allometry_hygiene",
        "Within-Individual Heteroblasty & Organ-Zone Isolation",
        "Prevents pooling across distinct developmental zones (basal/cauline, fertile/sterile fronds, floating/submerged leaves).",
        required_all_capabilities=("multi_zone_heteroblasty",),
        min_specimens=4,
        default_params={"isolate_primary_zone": True},
        param_schema=({"key": "isolate_primary_zone", "label": "Isolate Primary Homology Zone", "type": "boolean"},),
        inapplicable_hint="Requires >= 2 distinct organ zones detected across specimens.",
    ),
    MorphAnalysisSpec(
        "institutional_batch_audit", "allometry_hygiene",
        "Institutional Herbarium & Imaging Batch-Effect Quarantine",
        "Tests and quarantines traits driven by herbarium mounting or camera batch effects across >= 2 institutions.",
        required_all_capabilities=("multi_institution", "any_morph_matrix"),
        min_specimens=6,
        default_params={"max_batch_r2": 0.25},
        param_schema=({"key": "max_batch_r2", "label": "Quarantine R2 Ceiling", "type": "number", "min": 0.10, "max": 0.50, "step": 0.05},),
        inapplicable_hint="Requires specimens spanning at least 2 distinct institution codes / herbaria.",
    ),
    MorphAnalysisSpec(
        "mcd_damage_outlier_screen", "allometry_hygiene",
        "Taphonomic Damage, Fold & Robust MCD Outlier Screening",
        "Flags torn, folded, or extreme multivariate outlier specimens while protecting nomenclatural type specimens.",
        required_all_capabilities=("any_morph_matrix",),
        min_specimens=6,
        default_params={"mahal_q": 0.95},
        param_schema=({"key": "mahal_q", "label": "Mahalanobis Tail Quantile", "type": "number", "min": 0.85, "max": 0.99, "step": 0.01},),
        inapplicable_hint="Requires at least 6 specimens with morphometric descriptors.",
    ),
    # Group 4: Ordination, Mixed FAMD/Gower & Multi-Block MFA
    MorphAnalysisSpec(
        "weighted_morphospace_pca", "ordination_fusion",
        "Authority-Weighted Continuous Morphospace PCA",
        "Projects scaled continuous traits, EFA harmonics, ECT, or Procrustes coordinates into an authority-weighted morphospace.",
        required_any_capabilities=("outlines", "landmarks_2d_3d", "continuous_traits", "micro_organ_images"),
        min_specimens=4,
        default_params={"num_pcs": 5},
        param_schema=({"key": "num_pcs", "label": "Retained PCs", "type": "number", "min": 2, "max": 12, "step": 1},),
        inapplicable_hint="Requires >= 4 specimens with continuous traits, outlines, landmarks, or micro-organs.",
    ),
    MorphAnalysisSpec(
        "mixed_famd_gower", "ordination_fusion",
        "Mixed Continuous + Discrete/Meristic FAMD & Gower PCoA",
        "Fuses continuous measurements with binary, meristic, and multistate qualitative flora characters via Gower distance.",
        required_all_capabilities=("discrete_traits",),
        min_specimens=4,
        default_params={"num_axes": 4},
        param_schema=({"key": "num_axes", "label": "Gower / FAMD Axes", "type": "number", "min": 2, "max": 8, "step": 1},),
        inapplicable_hint="Requires an uploaded discrete, meristic, or categorical botanical character table or NEXUS matrix.",
    ),
    MorphAnalysisSpec(
        "multiblock_escofier_mfa", "ordination_fusion",
        "Escofier-Pages Multi-Block MFA (Equal 1/sigma_1 Inertia)",
        "Integrates >= 2 active trait blocks (Outline, ECT, Landmarks, Size, Micro-Organ, Bench, Discrete) without high-dim dominance.",
        required_all_capabilities=("multi_block_mfa",),
        min_specimens=4,
        default_params={"num_axes": 6},
        param_schema=({"key": "num_axes", "label": "MFA Axes", "type": "number", "min": 2, "max": 10, "step": 1},),
        inapplicable_hint="Requires at least 2 active morphometric trait blocks.",
    ),
    # Group 5: Unsupervised Discovery, Classification, Disparity & Key Traits
    MorphAnalysisSpec(
        "unsupervised_gmm_icl_lrt", "discovery_modularity",
        "Unsupervised Model-Based GMM (mclust BIC, ICL & Student-t)",
        "Discovers natural morphological clusters blindly without taxon labels using ICL entropy gating and ridgeline merging.",
        required_all_capabilities=("any_morph_matrix",),
        min_specimens=8, runtime_tier="moderate",
        default_params={"max_k": 6},
        param_schema=({"key": "max_k", "label": "Max Clusters (Kmax)", "type": "number", "min": 2, "max": 10, "step": 1},),
        inapplicable_hint="Requires at least 8 specimens with morphometric descriptors.",
    ),
    MorphAnalysisSpec(
        "supervised_oof_cda_osr", "discovery_modularity",
        "Out-of-Fold Shrinkage CDA & Conformal Open-Set Recognition",
        "Computes unbiased leave-one-out / deme-blocked taxon posteriors, MisID flags, and conformal novelty p-values.",
        required_all_capabilities=("any_morph_matrix",),
        min_specimens=8, min_taxa=2, runtime_tier="moderate",
        default_params={"shrinkage_lambda": 0.25},
        param_schema=({"key": "shrinkage_lambda", "label": "Covariance Shrinkage", "type": "number", "min": 0.05, "max": 0.80, "step": 0.05},),
        inapplicable_hint="Requires >= 2 named taxa across >= 8 specimens.",
    ),
    MorphAnalysisSpec(
        "disparity_and_modularity_rv", "discovery_modularity",
        "Taxon Morphospace Disparity & Organ Modularity (Escoufier RV)",
        "Quantifies per-taxon morphospace volume (sum of variances) and tests vegetative vs. reproductive integration via RV.",
        required_all_capabilities=("multi_block_mfa",),
        min_specimens=6,
        default_params={"n_perms": 199},
        param_schema=({"key": "n_perms", "label": "RV Permutations", "type": "number", "min": 49, "max": 999, "step": 50},),
        inapplicable_hint="Requires at least 2 active trait blocks across >= 6 specimens.",
    ),
    MorphAnalysisSpec(
        "diagnostic_character_ranking", "discovery_modularity",
        "Diagnostic Character Power & Dichotomous Key Trait Ranking",
        "Ranks continuous (Kruskal-Wallis eps^2) and discrete (Cramer's V) characters by separation power for Publication Studio keys.",
        required_all_capabilities=("any_morph_matrix",),
        min_specimens=6, min_taxa=2,
        default_params={"sync_publication_keys": True, "top_n_traits": 15},
        param_schema=(
            {"key": "sync_publication_keys", "label": "Feed Publication Studio Keys", "type": "boolean"},
            {"key": "top_n_traits", "label": "Top Ranked Characters", "type": "number", "min": 5, "max": 40, "step": 5},
        ),
        inapplicable_hint="Requires >= 2 named taxa across >= 6 specimens.",
    ),
    # Group 6: Type Controls, PERMANOVA & Step 07 Handoff
    MorphAnalysisSpec(
        "type_specimen_morph_anchor", "types_synthesis",
        "Nomenclatural Type-Specimen Morphospace Anchoring",
        "Computes exact Mahalanobis distances from verified holotypes/lectotypes/isotypes to flag non-typical morphotypes.",
        required_all_capabilities=("type_specimens", "any_morph_matrix"),
        min_specimens=4,
        default_params={"core_quantile": 0.90},
        param_schema=({"key": "core_quantile", "label": "Sensu Stricto Core Quantile", "type": "number", "min": 0.75, "max": 0.99, "step": 0.05},),
        inapplicable_hint="Requires at least 1 specimen marked with a nomenclatural type status.",
    ),
    MorphAnalysisSpec(
        "pairwise_permanova_rrpp", "types_synthesis",
        "Pairwise Multivariate PERMANOVA & Effect Sizes (RRPP)",
        "Tests pairwise morphological separation across all named taxa with Benjamini-Hochberg adjusted p-values and R2.",
        required_all_capabilities=("any_morph_matrix",),
        min_specimens=6, min_taxa=2,
        default_params={"n_perms": 199},
        param_schema=({"key": "n_perms", "label": "PERMANOVA Permutations", "type": "number", "min": 49, "max": 999, "step": 50},),
        inapplicable_hint="Requires >= 2 named taxa across >= 6 specimens.",
    ),
    MorphAnalysisSpec(
        "step07_morph_export_plates", "types_synthesis",
        "Step 07 SQLite Handoff & Dynamic Selected-Only 300-DPI Plates",
        "Exports morphometric flags, ranked key traits, and renders selected-only 300-DPI PNG plates with zero blank tiles.",
        required_all_capabilities=("any_morph_matrix",),
        min_specimens=1,
        inapplicable_hint="Requires at least one parsed morphological input.",
    ),
)

_SPEC_BY_ID: Dict[str, MorphAnalysisSpec] = {s.analysis_id: s for s in MORPH_ANALYSIS_CATALOG}

MORPH_ANALYSIS_PRESETS: Tuple[Dict[str, Any], ...] = (
    {
        "preset_id": "auto_recommended",
        "title": "Auto-Recommended",
        "subtitle": "Enables every scientifically valid vision and morphometric analysis for your loaded inputs and Bauplan.",
        "analysis_ids": [s.analysis_id for s in MORPH_ANALYSIS_CATALOG],
    },
    {
        "preset_id": "zero_vision_tabular_landmarks",
        "title": "Zero-Vision (Calipers / Landmarks)",
        "subtitle": "Skips sheet segmentation; runs Procrustes GPA, Mixed FAMD/Gower, MFA, GMM, CDA, and Key Character Ranking.",
        "analysis_ids": [
            "scale_calibration_firewall", "procrustes_gpa_landmarks", "multivariate_allometry_rrpp",
            "weighted_morphospace_pca", "mixed_famd_gower", "multiblock_escofier_mfa",
            "unsupervised_gmm_icl_lrt", "supervised_oof_cda_osr", "disparity_and_modularity_rv",
            "diagnostic_character_ranking", "type_specimen_morph_anchor", "pairwise_permanova_rrpp",
            "step07_morph_export_plates",
        ],
    },
    {
        "preset_id": "fast_misid_triage",
        "title": "Fast MisID Triage",
        "subtitle": "Rapid scale audit, PCA / FAMD, OOF CDA MisID flags, type anchors, and key characters (< 1 min).",
        "analysis_ids": [
            "scale_calibration_firewall", "weighted_morphospace_pca", "mixed_famd_gower",
            "supervised_oof_cda_osr", "diagnostic_character_ranking", "type_specimen_morph_anchor",
            "step07_morph_export_plates",
        ],
    },
    {
        "preset_id": "full_bauplan_revision",
        "title": "Full Bauplan Revision",
        "subtitle": "Full shape (EFA/ECT/GPA), allometry, heteroblasty, multi-block MFA, GMM/ICL, CDA, disparity, and PERMANOVA.",
        "analysis_ids": [
            "scale_calibration_firewall", "closed_efa_harmonics", "topological_ect_shape",
            "procrustes_gpa_landmarks", "asymmetry_decomposition_audit", "multivariate_allometry_rrpp",
            "heteroblasty_zone_partition", "institutional_batch_audit", "mcd_damage_outlier_screen",
            "weighted_morphospace_pca", "mixed_famd_gower", "multiblock_escofier_mfa",
            "unsupervised_gmm_icl_lrt", "supervised_oof_cda_osr", "disparity_and_modularity_rv",
            "diagnostic_character_ranking", "type_specimen_morph_anchor", "pairwise_permanova_rrpp",
            "step07_morph_export_plates",
        ],
    },
    {
        "preset_id": "landmark_geometric_morph",
        "title": "Landmark Geometric Morphometrics",
        "subtitle": "2D/3D Procrustes GPA, centroid-size allometry, asymmetry audit, disparity, CDA, and PERMANOVA.",
        "analysis_ids": [
            "scale_calibration_firewall", "procrustes_gpa_landmarks", "asymmetry_decomposition_audit",
            "multivariate_allometry_rrpp", "weighted_morphospace_pca", "supervised_oof_cda_osr",
            "disparity_and_modularity_rv", "pairwise_permanova_rrpp", "step07_morph_export_plates",
        ],
    },
    {
        "preset_id": "micro_organ_and_keys",
        "title": "Micro-Organs & Floristic Keys",
        "subtitle": "Dissecting-scope micro-organs, mixed continuous + discrete FAMD, and top diagnostic characters for keys.",
        "analysis_ids": [
            "scale_calibration_firewall", "micro_organ_scope_extract", "mixed_famd_gower",
            "multiblock_escofier_mfa", "diagnostic_character_ranking", "pairwise_permanova_rrpp",
            "step07_morph_export_plates",
        ],
    },
)


def get_morph_analysis_spec(analysis_id: str) -> Optional[MorphAnalysisSpec]:
    return _SPEC_BY_ID.get(str(analysis_id).strip())


def evaluate_morph_compatibility(profile: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """Evaluate strict Bauplan, scale-firewall, and data locks across all 22 morphometric modules."""
    caps = set(profile.get("capabilities") or [])
    n_spec = int(profile.get("n_specimens") or 0)
    n_taxa = int(profile.get("n_taxa") or 0)
    n_cal = int(profile.get("n_calibrated_mm") or 0)
    bp_name = str(profile.get("bauplan_display_name") or profile.get("bauplan_id") or "")

    results: List[Dict[str, Any]] = []
    for spec in MORPH_ANALYSIS_CATALOG:
        reasons: List[str] = []
        if spec.required_all_capabilities:
            miss = [c for c in spec.required_all_capabilities if c not in caps]
            if miss:
                if "calibrated_mm_scale" in miss:
                    reasons.append(f"Scale Calibration Firewall: requires >= 6 mm-calibrated specimens (found {n_cal}/{n_spec}).")
                elif "efa_eligible" in miss and "outlines" in caps:
                    reasons.append(f"Closed-outline EFA disabled under active Bauplan '{bp_name}' (use ECT, Landmarks, or enable EFA override).")
                else:
                    reasons.append(spec.inapplicable_hint or f"Missing required morphometric input: {', '.join(miss)}.")
        if spec.required_any_capabilities and not any(c in caps for c in spec.required_any_capabilities):
            reasons.append(spec.inapplicable_hint or f"Requires one of: {', '.join(spec.required_any_capabilities)}.")
        if n_spec < spec.min_specimens:
            reasons.append(f"Requires at least {spec.min_specimens} specimens (found {n_spec}).")
        if n_taxa < spec.min_taxa:
            reasons.append(f"Single-taxon dataset: supervised and pairwise analyses require >= {spec.min_taxa} named taxa.")

        applicable = len(reasons) == 0
        item = spec.to_dict()
        item.update({
            "applicable": applicable,
            "recommended": applicable,
            "locked_reason": reasons[0] if reasons else "",
            "caution_note": "",
        })
        results.append(item)
    return results
