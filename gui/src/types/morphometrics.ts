export interface MorphFileInfo {
  path: string;
  filename: string;
  format_id: string;
  family: string;
  mfa_block: string;
  size_bytes: number;
  estimated_records: number;
  is_calibrated_hint: boolean;
  summary: string;
}

export interface MorphSpecimenAuditRecord {
  specimen_id: string;
  catalogNumber: string;
  species_standardized: string;
  institutionCode: string;
  organ_zone: string;
  type_status: string;
  pixels_per_mm: number | null;
  is_calibrated_mm: boolean;
  scale_source: string;
}

export interface MorphDatasetProfile {
  files: MorphFileInfo[];
  bauplan_id: string;
  bauplan_display_name: string;
  major_clade: string;
  symmetry_mode: "bilateral_symmetrized" | "preserve_asymmetry" | "radial_rotational";
  primary_organ_zone: string;
  organ_zone_schema: string[];
  isolate_organ_zones: boolean;
  allow_cut_branch_sheets: boolean;
  treat_leaflet_as_leaf_whole: boolean;
  use_closed_efa_primary: boolean;
  use_ect_primary: boolean;
  strict_scale_firewall: boolean;
  active_mfa_blocks: string[];
  available_mfa_blocks: string[];
  n_specimens: number;
  n_taxa: number;
  min_specimens_per_taxon: number;
  n_calibrated_mm: number;
  n_uncalibrated: number;
  calibration_pct: number;
  n_vision_sheets: number;
  n_micro_organ_images: number;
  n_outlines: number;
  n_landmark_specimens: number;
  n_landmarks_per_specimen: number;
  landmark_dim: number;
  n_continuous_traits: number;
  n_discrete_traits: number;
  n_institutions: number;
  n_type_specimens: number;
  detected_organ_zones: string[];
  zero_vision_mode: boolean;
  capabilities: string[];
  warnings: string[];
}

export interface MorphAnalysisCompatItem {
  analysis_id: string;
  group_id: string;
  title: string;
  description: string;
  runtime_tier: string;
  prerequisites: string[];
  default_params: Record<string, unknown>;
  param_schema: Array<{ key: string; label: string; type: string; min?: number; max?: number; step?: number; options?: string[] }>;
  applicable: boolean;
  recommended: boolean;
  locked_reason: string;
  caution_note: string;
}

export interface MorphAnalysisPlan {
  preset_id: string;
  selected_analyses: string[];
  n_selected: number;
  n_applicable: number;
  n_total: number;
  auto_added_prerequisites: string[];
  rejected_analyses: Array<{ analysis_id: string; reason: string }>;
  parameters: Record<string, Record<string, unknown>>;
  cautions: string[];
  step07_morph_tier: string;
  step07_morph_tier_label: string;
  step07_full_weight_eligible: boolean;
  estimated_runtime_min: number;
  compute_preset: string;
  compute_workers: number;
  compatibility?: MorphAnalysisCompatItem[];
}

export interface DiagnosticKeyPreviewItem {
  character_name: string;
  character_type: "continuous" | "discrete";
  separation_score: number;
  summary: string;
}

export interface MorphSessionResponse {
  paths: string[];
  target_genus: string;
  target_family: string;
  file_block_overrides: Record<string, string>;
  profile: MorphDatasetProfile;
  specimens: MorphSpecimenAuditRecord[];
  routing_config: Record<string, unknown>;
  diagnostic_key_preview: DiagnosticKeyPreviewItem[];
  plan: MorphAnalysisPlan;
  plan_path: string;
}

export interface MorphCatalogResponse {
  groups: Array<{ id: string; title: string }>;
  presets: Array<{ preset_id: string; title: string; subtitle: string; analysis_ids: string[] }>;
  bauplans: Array<{
    bauplan_id: string;
    display_name: string;
    major_clade: string;
    exemplar_genera: string[];
    vision_routing: Record<string, unknown>;
    default_mfa_blocks: string[];
  }>;
  symmetry_modes: string[];
  active_session: MorphSessionResponse | null;
}
