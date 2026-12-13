export interface TypeDesignationRecord {
  designation_id: number;
  concept_id: string;
  target_taxon_label: string;
  working_taxon_name?: string | null;
  proposed_authorship?: string | null;
  source_stage: string;
  parent_species?: string | null;
  is_published_name: boolean;
  effectively_published: boolean;
  type_status: string;
  is_primary_type: boolean;
  catalogNumber: string;
  plant_individual_id: number;
  institutionCode: string;
  interprets_type_catalog?: string | null;
  curator_name: string;
  curator_orcid?: string | null;
  rationale?: string | null;
  active: boolean;
  designated_at_utc: string;
  display_taxon_label: string;
  type_status_badge: string;
}

export interface TypificationConcept {
  concept_id: string;
  source_stage: string;
  target_taxon_label: string;
  formal_or_provisional_name: string;
  display_taxon_label: string;
  parent_species: string;
  taxonomic_verdict: string;
  is_published_name: boolean;
  working_taxon_name: string;
  proposed_authorship: string;
  effectively_published: boolean;
  anchor_catalog_numbers: string[];
  existing_type_catalog_numbers: string[];
  iucn_preliminary_category: string;
  natureserve_g_rank_est: string;
  requires_locality_redaction: boolean;
  needs_type: boolean;
  primary_designation: TypeDesignationRecord | null;
  designations: TypeDesignationRecord[];
  allowed_type_statuses: string[];
}

export interface TypeDesignationsListResponse {
  followup_dir: string | null;
  n_concepts: number;
  n_untypified: number;
  concepts: TypificationConcept[];
  active_designations: TypeDesignationRecord[];
}

export interface DuplicateIsotypeCandidate {
  catalogNumber: string;
  institutionCode: string;
  plant_individual_id: number;
  recordedBy: string;
  recordNumber: string;
  eventDate: string;
}

export interface TypeCandidateVoucher {
  catalogNumber: string;
  institutionCode: string;
  species_standardized: string;
  recordedBy: string;
  recordNumber: string;
  eventDate: string;
  stateProvince: string;
  county: string;
  locality: string;
  decimalLatitude: number | null;
  decimalLongitude: number | null;
  is_concept_voucher: boolean;
  suitability_score: number;
  suitability_badges: string[];
  warnings: string[];
  is_multi_ramet: boolean;
  ramet_ids: number[];
  duplicate_isotypes: DuplicateIsotypeCandidate[];
}

export interface TypeCandidatesResponse {
  concept: TypificationConcept | null;
  n_candidates: number;
  candidates: TypeCandidateVoucher[];
}

export interface SecondaryTypeSelection {
  catalogNumber: string;
  institutionCode?: string;
  plant_individual_id?: number;
}

export interface SaveTypeDesignationPayload {
  concept_id: string;
  target_taxon_label?: string;
  source_stage?: string;
  parent_species?: string;
  is_published_name?: boolean;
  effectively_published?: boolean;
  working_taxon_name?: string;
  proposed_authorship?: string;
  type_status: string;
  catalogNumber: string;
  plant_individual_id?: number;
  ramet_confirmed?: boolean;
  institutionCode?: string;
  interprets_type_catalog?: string;
  isotypes?: SecondaryTypeSelection[];
  paratypes?: SecondaryTypeSelection[];
  curator_name: string;
  curator_orcid?: string;
  rationale?: string;
  demote_previous_primary_to_paratype?: boolean;
  followup_dir?: string;
  refresh_maps_async?: boolean;
}

export interface SaveTypeDesignationResponse {
  action_id: number;
  designation_ids: number[];
  concept_id: string;
  previous_primary: Record<string, unknown> | null;
  designations: TypeDesignationRecord[];
  recorded_at_utc: string;
  sync_refresh?: Record<string, unknown>;
  range_map_refresh_started: boolean;
}

export interface TypeModalRequest {
  conceptId?: string;
  preselectedCatalog?: string;
  fallbackLabel?: string;
  isPublishedName?: boolean;
  sourceStage?: string;
  parentSpecies?: string;
}
