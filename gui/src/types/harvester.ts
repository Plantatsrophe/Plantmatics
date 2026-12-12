export interface CredentialStatusDto {
  service_id: string;
  configured: boolean;
  storage_source: string;
  masked_preview: string;
  username_hint: string;
  verified: boolean;
  verified_at: string | null;
  last_error: string;
}

export interface HarvesterPortalDef {
  portal_id: string;
  name: string;
  tier: "keyless" | "optional_key";
  category: string;
  regions: string[];
  base_url: string;
  description: string;
  unlock_summary: string;
  requires_api_key: boolean;
  credential_service_id: string | null;
  credential_fields: string[];
  signup_url: string;
  setup_steps: string[];
  default_enabled_global: boolean;
  supports_iiif: boolean;
  ready: boolean;
  credential_status: CredentialStatusDto;
}

export interface CustomPortalEntry {
  portal_id: string;
  name: string;
  portal_type: "symbiota" | "biocache" | "ipt_dwca" | "iiif_collection" | "custom_rest";
  base_url: string;
  region_hint: string;
  requires_token: boolean;
  enabled: boolean;
  created_at: string;
}

export interface SubPortalPreset {
  id: string;
  name: string;
  base_url: string;
  region: string;
}

export interface HarvesterCatalogResponse {
  portals: HarvesterPortalDef[];
  symbiota_presets: SubPortalPreset[];
  living_atlas_presets: SubPortalPreset[];
  custom_portals: CustomPortalEntry[];
  active_session: HarvestSessionSummary | null;
}

export interface SmartRouteResponse {
  matched_regions: string[];
  selected_portals: string[];
  custom_portal_ids: string[];
  recommended_symbiota_portals: string[];
  recommended_optional_keys: Array<{ portal_id: string; name: string; reason: string }>;
  target_genus: string;
}

export interface HarvestEstimateResponse {
  portals: Record<string, { count: number | null; status: string }>;
  estimated_total_records: number;
  queried_taxa: string[];
}

export interface PortalHarvestSummary {
  portal_id: string;
  portal_label: string;
  fetched_count: number;
  total_available: number;
  needs_api_key: boolean;
  error: string;
  download_doi: string;
  download_key: string;
  elapsed_s: number;
}

export interface HarvestedVoucherPreview {
  catalogNumber: string;
  institutionCode: string;
  scientificName: string;
  countryCode?: string;
  stateProvince?: string;
  typeStatus?: string;
  tdwg_range_status?: string;
  georef_qc_status?: string;
  harvest_sources_json?: string;
  image_preview?: string;
  _image_url?: string;
}

export interface HarvestSessionSummary {
  target_genus: string;
  queried_taxa: string[];
  selected_portals: string[];
  recommended_optional_keys: Array<{ portal_id: string; name: string; reason: string }>;
  portal_summaries: PortalHarvestSummary[];
  dedup_stats: {
    input_records: number;
    merged_by_pid: number;
    merged_by_catalog: number;
    exsiccatae_groups: number;
    unique_vouchers: number;
  };
  gbif_download_doi: string;
  jstor_bridge_summary: { requested: number; resolved_open_sheets: number; unresolved_refs: string[] } | null;
  n_backbone_profiles: number;
  elapsed_s: number;
  n_unique_vouchers: number;
  sample_records: HarvestedVoucherPreview[];
}
