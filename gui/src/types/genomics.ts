/** Universal Genomics Studio types re-exported by `types/plantmatics.ts`. */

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
