export type ThemeMode = "dark-hybrid" | "dark-full" | "light-archival";
export type LocaleCode = "en" | "es" | "pt" | "fr" | "zh";
export type WorkspaceId =
  | "welcome_hub"
  | "composer"
  | "voucher_harvester"
  | "specimen_bench_3col"
  | "morphometrics_studio"
  | "ecology_studio"
  | "genomics_studio"
  | "triage_maps"
  | "publication_studio"
  | "sidecar_studio";

export type SettingsTabId = "appearance" | "project" | "connections" | "analysis" | "curator" | "compute" | "updates";

export interface CuratorProfile {
  curatorName: string;
  curatorOrcid: string;
  vaultPassphrase: string;
}

export interface DownloadAsset {
  asset_id: string;
  title: string;
  category: string;
  description?: string;
  total_mb: number;
  downloaded_mb: number;
  pct: number;
  speed_mbps: number;
  status: "available" | "downloading" | "verifying" | "paused" | "installed";
  sha256_verified: boolean;
  core_required?: boolean;
}

export interface InstallStatusResponse {
  default_profile: "full" | "custom" | "core";
  app_flavor?: "core" | "offline";
  airgapped_mode?: boolean;
  setup_completed: boolean;
  all_installed: boolean;
  installed_count: number;
  total_count: number;
  active_downloads: number;
  downloaded_mb: number;
  total_mb: number;
  overall_pct: number;
  hardware_provider: string;
  hardware_label: string;
  assets: DownloadAsset[];
}

export interface AppUpdateStatus {
  current_version: string;
  latest_version: string;
  platform: string;
  app_flavor: "core" | "offline";
  airgapped_mode: boolean;
  state: "idle" | "checking" | "up_to_date" | "update_available" | "downloading" | "verifying" | "ready_to_restart" | "error" | "airgapped";
  update_available: boolean;
  channel: "stable" | "beta";
  auto_check: boolean;
  auto_download: boolean;
  feed_url: string;
  effective_feed_url: string;
  skipped_version: string;
  last_checked_utc: string;
  release_notes: string;
  pub_date: string;
  download_url: string;
  expected_sha256: string;
  download_pct: number;
  downloaded_mb: number;
  total_mb: number;
  speed_mbps: number;
  sha256_verified: boolean;
  staged_installer_path: string;
  pending_restart: boolean;
  error_message: string;
}

export interface PipelineProgressState {
  active: boolean;
  paused?: boolean;
  jobId: string;
  pct: number;
  stageLabel: string;
  completed: boolean;
  steps: Array<{ id: string; label: string; status: "pending" | "running" | "done" }>;
}

export type ComputePresetId = "eco" | "balanced" | "max_performance" | "custom";
export type OnnxProviderPref = "auto" | "cuda" | "coreml" | "directml" | "rocm" | "cpu";

export interface HardwareSnapshot {
  os_name: string;
  arch: string;
  cpu_model: string;
  physical_cores: number;
  logical_cores: number;
  effective_cpu_quota: number;
  is_cgroup_constrained: boolean;
  total_ram_gib: number;
  available_ram_gib: number;
  cgroup_ram_limit_gib: number | null;
  available_onnx_providers: string[];
  primary_provider: string;
  gpu_name: string;
  gpu_vendor: string;
  gpu_vram_gib: number;
  is_unified_memory: boolean;
  storage_path: string;
  storage_free_gib: number;
  storage_total_gib: number;
  low_storage_warning: boolean;
  on_battery: boolean | null;
  power_source_label: string;
  hardware_tier: string;
  hardware_tier_label: string;
  hardware_summary_label: string;
}

export interface ComputeUserSettings {
  preset: ComputePresetId;
  cpu_workers: number | null;
  onnx_provider: OnnxProviderPref;
  gpu_batch_size: number | null;
  auto_oom_backoff: boolean;
  max_ram_gb: number | null;
  warm_r_workers: number | null;
  outer_stage_jobs: number | null;
  species_jobs: number | null;
  background_priority: boolean;
  throttle_on_battery: boolean;
  data_root_dir: string;
}

export interface ResolvedComputePlan {
  requested_preset: ComputePresetId;
  effective_preset: ComputePresetId;
  battery_throttled: boolean;
  cpu_workers: number;
  recommended_cpu_workers: number;
  r_parallel_workers: number;
  r_parallel_backend: string;
  windows_psock_capped: boolean;
  onnx_provider: string;
  gpu_batch_size: number;
  auto_oom_backoff: boolean;
  lm3_internal_workers: number;
  max_ram_gb: number;
  parceler_min_free_ram_gib: number;
  parceler_max_inflight: number;
  parceler_sql_flush_size: number;
  warm_r_enabled: boolean;
  warm_r_max_workers: number;
  warm_r_max_rss_gb: number;
  outer_stage_jobs: number;
  species_jobs: number;
  low_ram_streaming_mode: boolean;
  background_priority: boolean;
  data_root_dir: string;
}

export interface ComputeHardwareResponse {
  hardware: HardwareSnapshot;
  settings: ComputeUserSettings;
  resolved_plan: ResolvedComputePlan;
}

export interface ComputeEstimateResponse {
  n_vouchers: number;
  estimated_minutes: number;
  estimated_ram_gb: number;
  estimated_disk_gb: number;
  effective_preset: ComputePresetId;
  cpu_workers: number;
  onnx_provider: string;
  severity: "ok" | "advisory" | "warning";
  advisory: string;
  suggested_action: "none" | "switch_to_eco" | "remote_hpc" | "change_storage";
}

export interface ComputeBenchmarkResponse {
  efa_fft_ms: number;
  sqlite_wal_ms: number;
  estimated_sheets_per_min: number;
  score_label: string;
  hardware_tier: string;
  primary_provider: string;
}

export interface LiveResourceTelemetry {
  cpu_load_pct: number;
  ram_used_gib: number;
  ram_total_gib: number;
  ram_available_gib: number;
  ram_used_pct: number;
  active_workers: number;
  storage_free_gib: number;
  on_battery: boolean | null;
  power_source_label: string;
  timestamp_s: number;
}

export interface BauplanProfile {
  bauplan_id: string;
  display_name: string;
  major_clade: string;
  exemplar_genera: string[];
  exemplar_families: string[];
  repro_phenophase_modality: string;
  micro_organ_targets: string[];
  default_bait_kits: string[];
  default_evolutionary_mode: string;
  default_mfa_blocks: string[];
  vision_routing: {
    allow_cut_branch_sheets: boolean;
    require_basal_rosette: boolean;
    treat_leaflet_as_leaf_whole: boolean;
    organ_zone_schema: string[];
  };
  rhizosphere_depth_profile: {
    regime: string;
    depth_min_cm: number;
    depth_max_cm: number;
    soilgrids_horizons: string[];
  };
}

export interface GoalRecipe {
  recipe_id: string;
  title: string;
  subtitle: string;
  modalities: string[];
  default_start_step: number;
  recommended_workspace: string;
  formal_species_split_eligible: boolean;
}

export interface ComposerPlanResponse {
  active_modalities: string[];
  active_steps: number[];
  parallel_branches: number[][];
  independent_evidence_count: number;
  formal_species_split_eligible: boolean;
  guardrail_policy: string;
  exploratory_custom_threshold: boolean;
  custom_threshold_overrides: Record<string, unknown>;
  resolved_bauplan: BauplanProfile;
  resolved_evolutionary_mode: string;
}

export interface EvidencePill {
  stream: "Morph" | "Niche" | "Pheno" | "DNA" | "Type";
  status: "pass" | "conflict" | "caution" | "info" | "neutral";
  color: string;
  metric_label: string;
  metric_value: string;
  cutoff: string;
  explanation: string;
  target_plate: string;
}

export interface MicroOrganImage {
  organ: string;
  magnification: string;
  image_uri: string;
}

export interface SandboxVoucher {
  catalogNumber: string;
  plant_individual_id: number;
  institutionCode: string;
  species_standardized: string;
  recommended_taxon: string;
  triage_status: string;
  determiner_tier: string;
  is_type_specimen: boolean;
  recordedBy: string;
  recordNumber: string;
  eventDate: string;
  countryCode: string;
  stateProvince: string;
  county: string;
  locality: string;
  decimalLatitude: number;
  decimalLongitude: number;
  datasetKey?: string;
  PC1: number;
  PC2: number;
  blade_length_cm: number;
  blade_width_cm: number;
  lobe_depth_ratio: number;
  vest_density: number;
  capitula_count: number;
  pixels_per_mm: number;
  sheet_image_uri: string;
  micro_images: MicroOrganImage[];
  pills: EvidencePill[];
  pill_states: Record<string, string>;
}

export interface CoachMarkStep {
  step: number;
  workspace: WorkspaceId;
  target: string;
  title: string;
  body: string;
}

export interface TutorialSummary {
  tutorial_id: string;
  title: string;
  subtitle: string;
  target_genus: string;
  bauplan_id: string;
  evolutionary_mode: string;
  estimated_minutes: number;
  cover_image_uri: string;
  n_vouchers: number;
  n_steps: number;
}

export interface TutorialCohort extends TutorialSummary {
  vouchers: SandboxVoucher[];
  coach_marks: CoachMarkStep[];
}

export interface FourGateItem {
  gate: string;
  metric: string;
  value: number;
  nrmse?: number;
  threshold: string;
  passed: boolean;
  explanation: string;
}

export interface SidecarAuditResult {
  trait_name: string;
  bauplan_id: string;
  organ_target: string;
  n_samples: number;
  passed_all_gates: boolean;
  verdict: "APPROVED_FOR_PMPLUGIN" | "REJECTED_FAILED_AUDIT";
  gates: FourGateItem[];
  scorecard_signature: string;
}

export interface CommunityPlugin {
  plugin_id: string;
  name: string;
  bauplan_id: string;
  target_clade: string;
  organ_targets: string[];
  version: string;
  author: string;
  author_orcid: string;
  repository: string;
  size_mb: number;
  four_gate_verified: boolean;
  gate_scores: { icc: number; mean_iou: number; oof_r: number; scale_drift_pct: number };
}

export interface AuthorityRosterEntry {
  surname: string;
  display_name: string;
  orcid: string | null;
  tier: string;
  prior_weight: number;
  ipni_protologue_count: number;
  corpus_determinations: number;
  source_reason: string;
}

export interface DetectedGeneticFileInfo {
  path: string;
  filename: string;
  format_id: string;
  family: string;
  compartment: string;
  is_compressed: boolean;
  is_aligned: boolean | null;
  estimated_samples: number;
  estimated_loci: number;
  has_read_depths: boolean;
  has_invariant_sites: boolean;
  size_bytes: number;
  summary: string;
}

export interface GeneticDatasetProfile {
  files: DetectedGeneticFileInfo[];
  n_samples: number;
  n_taxa: number;
  n_loci: number;
  n_alignments: number;
  n_trees: number;
  compartments: string[];
  marker_types: string[];
  capabilities: string[];
  has_outgroup: boolean;
  has_read_depths: boolean;
  has_invariant_sites: boolean;
  has_unaligned_sequences: boolean;
  has_georef: boolean;
  n_georef_samples: number;
  has_polyploids: boolean;
  n_linked_vouchers: number;
  raw_reads?: { n_raw_files: number; total_size_gb: number; hpc_advisory: boolean; hpc_advisory_message: string };
  warnings: string[];
}

export interface GeneticSampleRecord {
  genetic_sample_id: string;
  species_standardized: string;
  catalogNumber: string;
  voucher_match_method: string;
  voucher_match_confidence: string;
  role_in_run: "ingroup" | "outgroup" | "putative_novel" | "putative_hybrid" | "replicate" | "exclude";
  ploidy_level: number | null;
  decimalLatitude: number | null;
  decimalLongitude: number | null;
  replicate_pair_id: string;
  compartments: string;
  is_putative_novel_or_hybrid_query: number;
  genbank_accession: string;
}

export interface GeneticAnalysisCompatItem {
  analysis_id: string;
  group_id: string;
  title: string;
  description: string;
  runtime_tier: string;
  optional_binary: string;
  prerequisites: string[];
  default_params: Record<string, unknown>;
  param_schema: Array<{ key: string; label: string; type: string; min?: number; max?: number; step?: number; options?: string[] }>;
  applicable: boolean;
  recommended: boolean;
  locked_reason: string;
  caution_note: string;
  binary_available: boolean;
  engine_mode: string;
}

export interface GenomicsAnalysisPlan {
  preset_id: string;
  selected_analyses: string[];
  n_selected: number;
  n_applicable: number;
  n_total: number;
  auto_added_prerequisites: string[];
  rejected_analyses: Array<{ analysis_id: string; reason: string }>;
  parameters: Record<string, Record<string, unknown>>;
  cautions: string[];
  ascertainment_caveat: boolean;
  step07_genomic_tier: string;
  step07_genomic_tier_label: string;
  step07_full_weight_eligible: boolean;
  estimated_runtime_min: number;
  compute_preset: string;
  compute_workers: number;
  compatibility?: GeneticAnalysisCompatItem[];
}

export interface GenomicsSessionResponse {
  paths: string[];
  target_genus: string;
  compartment_overrides: Record<string, string>;
  sample_overrides: Array<Record<string, unknown>>;
  profile: GeneticDatasetProfile;
  samples: GeneticSampleRecord[];
  plan: GenomicsAnalysisPlan;
  plan_path: string;
}

export interface GenomicsCatalogResponse {
  groups: Array<{ id: string; title: string }>;
  presets: Array<{ preset_id: string; title: string; subtitle: string; analysis_ids: string[] }>;
  bundled_bio_toolchain: string[];
  toolchain: Record<string, { available: boolean; path: string }>;
  active_session: GenomicsSessionResponse | null;
}

export * from "./ecology";
export * from "./harvester";
export * from "./morphometrics";
