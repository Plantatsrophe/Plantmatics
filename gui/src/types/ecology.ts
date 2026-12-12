export interface EcologicalFileInfo {
  path: string;
  filename: string;
  format_id: string;
  family: string;
  domain: string;
  var_type: string;
  size_bytes: number;
  summary: string;
  crs?: string;
  bbox?: number[] | null;
}

export interface EcologicalLayerInfo {
  path: string;
  filename: string;
  format_id: string;
  family: string;
  domain: string;
  var_type: string;
  crs: string;
  bbox: number[] | null;
  resolution_m: number | null;
  n_bands: number;
  overlap_pct: number | null;
}

export interface EcologicalOccurrenceRecord {
  record_id: string;
  catalogNumber: string;
  species_standardized: string;
  decimalLatitude: number | null;
  decimalLongitude: number | null;
  coordinateUncertaintyInMeters: number | null;
  eventDate: string;
  doy: number | null;
  type_status: string;
  quarantined: boolean;
  quarantine_reason: string;
  user_override: "auto" | "keep" | "exclude";
}

export interface EcologicalDatasetProfile {
  files: EcologicalFileInfo[];
  n_occurrences_total: number;
  n_clean_georef: number;
  n_quarantined: number;
  n_ungeoreferenced: number;
  n_taxa: number;
  min_unique_per_taxon: number;
  n_with_dates: number;
  n_type_specimens: number;
  cohort_bbox: number[] | null;
  hemisphere_biome: string;
  bauplan_root_depth_regime: string;
  root_depth_cm: string;
  enabled_global_domains: string[];
  enabled_scenarios: string[];
  recommended_regional_packs: Array<{ pack_id: string; title: string; region: string }>;
  custom_layers: EcologicalLayerInfo[];
  zero_overlap_layers: string[];
  n_lab_soil_rows: number;
  n_microclimate_rows: number;
  n_community_plots: number;
  n_community_associates: number;
  n_pollinator_rows: number;
  capabilities: string[];
  hygiene_settings: {
    max_uncertainty_m: number;
    spatial_thin_km: number;
    accessible_m_method: string;
    accessible_m_buffer_km: number;
    max_abs_r: number;
    max_vif: number;
    auto_quarantine: boolean;
    root_depth_override: string;
  };
  hygiene_stats: Record<string, number>;
  warnings: string[];
}

export interface EcologicalAnalysisCompatItem {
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

export interface EcologyAnalysisPlan {
  preset_id: string;
  selected_analyses: string[];
  n_selected: number;
  n_applicable: number;
  n_total: number;
  auto_added_prerequisites: string[];
  rejected_analyses: Array<{ analysis_id: string; reason: string }>;
  parameters: Record<string, Record<string, unknown>>;
  cautions: string[];
  step07_eco_tier: string;
  step07_eco_tier_label: string;
  step07_full_weight_eligible: boolean;
  estimated_runtime_min: number;
  compute_preset: string;
  compute_workers: number;
  compatibility?: EcologicalAnalysisCompatItem[];
}

export interface IucnRangePreviewItem {
  taxon: string;
  n_clean: number;
  eoo_km2: number | null;
  aoo_km2: number;
  preliminary_category: "CR" | "EN" | "VU" | "NT" | "LC" | "DD";
  recommend_redaction: boolean;
}

export interface EcologySessionResponse {
  paths: string[];
  target_genus: string;
  bauplan_id: string;
  point_overrides: Record<string, string>;
  layer_var_type_overrides: Record<string, string>;
  profile: EcologicalDatasetProfile;
  occurrences: EcologicalOccurrenceRecord[];
  iucn_preview: IucnRangePreviewItem[];
  plan: EcologyAnalysisPlan;
  plan_path: string;
}

export interface EcologyCatalogResponse {
  groups: Array<{ id: string; title: string }>;
  presets: Array<{ preset_id: string; title: string; subtitle: string; analysis_ids: string[] }>;
  global_domains: Array<{ domain_id: string; title: string; default_enabled: boolean; var_type: string }>;
  scenario_presets: Array<{ scenario_id: string; title: string; domain: string; epoch: string; ssp: string }>;
  active_session: EcologySessionResponse | null;
}
