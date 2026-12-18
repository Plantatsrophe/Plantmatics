import type {
  EcologySessionResponse,
  GenomicsSessionResponse,
  HarvestSessionSummary,
  LocaleCode,
  MorphSessionResponse,
  ThemeMode,
  WorkspaceId,
} from "./plantmatics";
import type { CaptionMethodsBundle } from "./synthesis";

export interface ResearcherProfile {
  user_id: string;
  username: string;
  display_name: string;
  curator_orcid: string;
  herbarium_header: string;
  theme: ThemeMode;
  locale: LocaleCode;
  last_active_study_id: string;
  created_at: string;
  last_login_at: string;
}

export interface PublicProfileCard {
  user_id: string;
  username: string;
  display_name: string;
  herbarium_header: string;
  last_login_at: string;
}

export interface AuthStatusResponse {
  has_users: boolean;
  authenticated: boolean;
  active_user: ResearcherProfile | null;
  profiles: PublicProfileCard[];
  legacy_studies_count: number;
}

export interface AuthSessionResponse {
  token: string;
  stay_signed_in: boolean;
  user: ResearcherProfile;
  migrated_studies?: number;
}

export interface ProjectStageOptions {
  eco_engine: "spatial_rf_maxent" | "fast_point_niche";
  bait_kit: "angiosperms353" | "goflag451" | "radseq_vcf";
  custom_geotiff: string;
}

export interface ProjectPublicationPrefs {
  key_style: string;
  dwc_portal: "symbiota" | "specify7" | "brahms";
  slip_batch: "all" | "verified" | "reassigned" | "types" | "first12";
}

export interface ProjectStateSnapshot {
  schema?: string;
  saved_at?: string;
  selected_recipe_id: string;
  modalities: string[];
  execution_mode: "live" | "dry_run";
  custom_alpha: string;
  bench_csv: string;
  analysis_tier: "preset" | "guided" | "expert";
  stage_options: ProjectStageOptions;
  authority_roster: Record<string, unknown> | null;
  harvester_session: HarvestSessionSummary | null;
  morph_session: MorphSessionResponse | null;
  ecology_session: EcologySessionResponse | null;
  genomics_session: GenomicsSessionResponse | null;
  active_workspace: WorkspaceId;
  selected_catalog: string;
  verified_catalogs: string[];
  taxon_color_overrides: Record<string, string>;
  plate_customizer: Record<string, unknown> | null;
  synced_caption_bundle: CaptionMethodsBundle | null;
  publication_prefs: ProjectPublicationPrefs;
}

export interface ExportPmprojResponse {
  pmproj_path: string;
  filename: string;
  study_name: string;
  file_count: number;
  archive_bytes: number;
  sha256: string;
  download_url: string;
}

export interface ImportPmprojResponse {
  study: Record<string, unknown>;
  voucher_count: number;
  vouchers: Array<Record<string, unknown>>;
  has_completed_run?: boolean;
  project_state: ProjectStateSnapshot;
  verified_files: number;
}
