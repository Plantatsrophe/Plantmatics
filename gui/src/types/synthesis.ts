export interface MapProjectionSpec {
  region_code: string;
  crs_epsg: number | null;
  proj4: string;
  crs_label: string;
  center_lon: number;
  center_lat: number;
  bbox_lonlat: [number, number, number, number];
}

export interface EvolutionaryModeSpec {
  mode_id: string;
  label: string;
  description: string;
  gdi_distinct_threshold: number;
  fst_distinct_threshold: number;
  q12_hybrid_threshold: number;
  tolerate_syngameon_introgression: boolean;
  elevate_stabilized_allopolyploid: boolean;
  cap_single_locus_barcode: boolean;
}

export interface JournalSizePreset {
  preset_id: string;
  label: string;
  width_in: number;
  height_in: number;
  base_font_pt: number;
  dpi: number;
}

export interface BasePaletteSpec {
  palette_id: string;
  label: string;
  colors: string[];
}

export interface SynthesisScenarioPreset {
  scenario_id: string;
  label: string;
  description: string;
}

export interface Step07EvidenceManifest {
  schema: string;
  generated_at: string;
  target_genus: string;
  bauplan_id: string;
  bauplan_display_name: string;
  primary_organ_label: string;
  bauplan_checklist: { organ: string; morph_todo: string; pheno_todo: string };
  evolutionary_mode: string;
  evolutionary_mode_spec: EvolutionaryModeSpec;
  active_streams: string[];
  n_active_streams: number;
  primary_morph_source: string;
  primary_eco_source: string;
  molecular_tier: string;
  scale_calibrated_mm: boolean;
  single_locus_cap_active: boolean;
  has_diagnostic_key_ranking: boolean;
  has_phenology: boolean;
  has_cytology: boolean;
  has_georeferenced_points: boolean;
  n_georeferenced_points: number;
  map_projection: MapProjectionSpec;
  gbif_download_doi: string;
}

export interface AdaptiveFigureSlot {
  slot_id: string;
  panel_kind: string;
  title: string;
  data_source: string;
  note: string;
  available: boolean;
}

export interface AdaptiveFigurePlan {
  slots: AdaptiveFigureSlot[];
  n_panels: number;
  grid_layout: { rows: number; cols: number; code: string };
  zero_empty_panels: boolean;
  journal_preset: JournalSizePreset;
  palette_id: string;
  taxon_palette: Record<string, string>;
  map_projection: MapProjectionSpec;
  active_streams: string[];
}

export interface CaptionMethodsBundle {
  figure_caption: string;
  methods_snippet: string;
  panel_letters: string[];
}

export interface DiagnosticCharacterItem {
  character: string;
  importance: number;
  type: string;
}

export interface AdaptiveNovelEntityCard {
  novel_entity_id: string;
  target_genus: string;
  target_parent_or_sister: string;
  n_vouchers: number;
  decimalLatitude: number;
  decimalLongitude: number;
  stream_morphology: string;
  stream_ecology: string;
  stream_phenology: string;
  stream_phylogenomics: string;
  stream_cytology: string;
  n_divergent_streams: number;
  n_evaluable_streams: number;
  consensus_fraction: string;
  recommended_rank: string;
  recommended_label: string;
  evolutionary_mode: string;
  scale_calibrated_mm: boolean;
  single_locus_capped: boolean;
  coalescent_gdi: number | null;
  pairwise_fst: number | null;
  barcode_gap_k2p: number | null;
  follow_up_checklist: string[];
}

export interface SynthesisManifestResponse {
  manifest: Step07EvidenceManifest;
  evolutionary_modes: EvolutionaryModeSpec[];
  journal_presets: JournalSizePreset[];
  base_palettes: BasePaletteSpec[];
  scenarios: SynthesisScenarioPreset[];
}

export interface SynthesisEvaluateResponse {
  manifest: Step07EvidenceManifest;
  entities: AdaptiveNovelEntityCard[];
  diagnostic_characters: DiagnosticCharacterItem[];
  figure_plan: AdaptiveFigurePlan;
  caption_bundle: CaptionMethodsBundle;
}

export interface FigurePlanResponse {
  manifest: Step07EvidenceManifest;
  figure_plan: AdaptiveFigurePlan;
  caption_bundle: CaptionMethodsBundle;
}

export interface RenderAdaptiveResponse {
  format: string;
  dpi: number;
  width_in: number;
  height_in: number;
  output_path: string;
  size_bytes: number;
  rendered_via: string;
  zero_pdf_enforced: boolean;
  caption_bundle: CaptionMethodsBundle;
}

export interface ExportPlotDataResponse {
  bundle_path: string;
  files: string[];
  n_files: number;
  size_bytes: number;
}
