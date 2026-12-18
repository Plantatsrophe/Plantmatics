import { buildApiResponseError, buildTransportError } from "../utils/errorCatalog";
import type { CustomPortalEntry, HarvestEstimateResponse, HarvesterCatalogResponse, HarvestSessionSummary, SmartRouteResponse } from "../types/harvester";
import type { ExportPlotDataResponse, FigurePlanResponse, FollowupAnnotationsResponse, RenderAdaptiveResponse, SynthesisEvaluateResponse, SynthesisManifestResponse } from "../types/synthesis";
import type {
  AppUpdateStatus, AuthorityBootstrapResponse, BauplanProfile, CommunityPlugin, ComposerPlanResponse,
  ComputeBenchmarkResponse, ComputeEstimateResponse, ComputeHardwareResponse, ComputeUserSettings,
  ComputeWaterfallResponse, DownloadAsset, EcologyAnalysisPlan, EcologyCatalogResponse, EcologySessionResponse,
  GenomicsAnalysisPlan, GenomicsCatalogResponse, GenomicsSessionResponse, GoalRecipe, InstallStatusResponse,
  LiveResourceTelemetry, MorphAnalysisPlan, MorphCatalogResponse, MorphSessionResponse, SidecarAuditResult,
  ThumbCacheStats, TutorialCohort, TutorialSummary,
} from "../types/plantmatics";

export interface BackendConnection {
  baseUrl: string;
  apiToken?: string;
  userToken?: string;
}

function defaultDesktopBaseUrl(): string {
  if (typeof window === "undefined") return "";
  const proto = window.location.protocol;
  const host = window.location.hostname;
  if (proto === "tauri:" || host === "tauri.localhost" || "__TAURI_INTERNALS__" in window) {
    return "http://127.0.0.1:8765";
  }
  return "";
}

export class PlantmaticsApiClient {
  private conn: BackendConnection;

  constructor(conn?: Partial<BackendConnection>) {
    this.conn = {
      baseUrl: (conn?.baseUrl ?? defaultDesktopBaseUrl()).replace(/\/$/, ""),
      apiToken: conn?.apiToken,
    };
  }

  async syncNativeBackendConfig(): Promise<void> {
    if (typeof window === "undefined") return;
    const tauri = (window as unknown as {
      __TAURI_INTERNALS__?: { invoke?: (cmd: string) => Promise<{ base_url?: string; api_token?: string | null }> };
    }).__TAURI_INTERNALS__;
    if (!tauri?.invoke) return;
    try {
      const cfg = await tauri.invoke("get_backend_config");
      if (cfg?.base_url) {
        this.setConnection({ ...this.conn, baseUrl: cfg.base_url, apiToken: cfg.api_token || undefined });
      }
    } catch {
      // keep default localhost backend URL
    }
  }

  setConnection(conn: BackendConnection): void {
    this.conn = {
      baseUrl: conn.baseUrl.replace(/\/$/, ""),
      apiToken: conn.apiToken,
      userToken: conn.userToken ?? this.conn.userToken,
    };
  }

  setUserToken(token?: string): void { this.conn = { ...this.conn, userToken: token ? token.trim() : undefined }; }
  getAuthHeaders(): Record<string, string> {
    const h: Record<string, string> = {};
    if (this.conn.apiToken) h.Authorization = `Bearer ${this.conn.apiToken}`;
    if (this.conn.userToken) h["X-Plantmatics-User-Token"] = this.conn.userToken;
    return h;
  }
  getAuthQueryString(prefix = "?"): string {
    const p = new URLSearchParams();
    if (this.conn.apiToken) p.set("token", this.conn.apiToken);
    if (this.conn.userToken) p.set("user_token", this.conn.userToken);
    const s = p.toString();
    return s ? `${prefix}${s}` : "";
  }

  getConnection(): BackendConnection {
    return { ...this.conn };
  }

  private async req<T>(path: string, init?: RequestInit): Promise<T> {
    const headers: Record<string, string> = {
      "Content-Type": "application/json",
      ...this.getAuthHeaders(),
      ...(init?.headers as Record<string, string> | undefined),
    };
    let resp: Response;
    try {
      resp = await fetch(`${this.conn.baseUrl}${path}`, { ...init, headers });
    } catch (err) {
      throw buildTransportError(err, path);
    }
    const data = (await resp.json().catch(() => ({}))) as Record<string, unknown>;
    if (!resp.ok) {
      throw buildApiResponseError(resp.status, path, data);
    }
    return data as T;
  }

  health(): Promise<{ status: string; version: string; auth_required: boolean; remote_ssh_attach_supported: boolean }> { return this.req("/api/v2/health"); }
  listBauplans(): Promise<{ bauplans: BauplanProfile[] }> { return this.req("/api/v2/bauplans"); }
  listRecipes(): Promise<{ recipes: GoalRecipe[] }> { return this.req("/api/v2/ui/recipes"); }
  listTutorials(): Promise<{ tutorials: TutorialSummary[] }> { return this.req("/api/v2/tutorials"); }
  getTutorial(id: string): Promise<TutorialCohort> { return this.req(`/api/v2/tutorials/${encodeURIComponent(id)}`); }

  launchTutorial(id: string): Promise<{ study: Record<string, unknown>; tutorial: TutorialCohort; vouchers: Array<Record<string, unknown>>; has_completed_run: boolean; vision_models_ready?: boolean }> {
    return this.req(`/api/v2/tutorials/${encodeURIComponent(id)}/launch`, { method: "POST", body: "{}" });
  }

  resetTutorial(id: string): Promise<{ study: Record<string, unknown>; tutorial: TutorialCohort; vouchers: Array<Record<string, unknown>>; has_completed_run: boolean; vision_models_ready?: boolean }> {
    return this.req(`/api/v2/tutorials/${encodeURIComponent(id)}/reset`, { method: "POST", body: "{}" });
  }

  seedTutorialDb(id: string): Promise<{ tutorial_id: string; seeded_vouchers: number }> {
    return this.req(`/api/v2/tutorials/${encodeURIComponent(id)}/seed-db`, { method: "POST", body: "{}" });
  }

  listDownloads(): Promise<{ assets: DownloadAsset[] }> {
    return this.req("/api/v2/downloads");
  }

  getInstallStatus(): Promise<InstallStatusResponse> {
    return this.req("/api/v2/install/status");
  }

  startInstallBatch(payload: { profile: "full" | "custom" | "core"; asset_ids?: string[]; include_gpu_runtime?: boolean }): Promise<InstallStatusResponse> {
    return this.req("/api/v2/install/start-batch", { method: "POST", body: JSON.stringify(payload) });
  }

  completeInstallWizard(): Promise<InstallStatusResponse> {
    return this.req("/api/v2/install/complete", { method: "POST", body: "{}" });
  }

  setAssetEnabled(assetId: string, enabled: boolean): Promise<InstallStatusResponse> {
    return this.req("/api/v2/install/toggle", { method: "POST", body: JSON.stringify({ asset_id: assetId, enabled }) });
  }

  getUpdateStatus(): Promise<AppUpdateStatus> {
    return this.req("/api/v2/updates/status");
  }

  checkForUpdates(feedUrl?: string): Promise<AppUpdateStatus> {
    return this.req("/api/v2/updates/check", {
      method: "POST",
      body: JSON.stringify(feedUrl ? { feed_url: feedUrl } : {}),
    });
  }

  saveUpdatePreferences(payload: {
    channel?: "stable" | "beta";
    auto_check?: boolean;
    auto_download?: boolean;
    feed_url?: string;
    skipped_version?: string;
  }): Promise<AppUpdateStatus> {
    return this.req("/api/v2/updates/preferences", {
      method: "POST",
      body: JSON.stringify(payload),
    });
  }

  downloadAppUpdate(): Promise<AppUpdateStatus> {
    return this.req("/api/v2/updates/download", { method: "POST", body: "{}" });
  }

  applyStagedUpdate(): Promise<AppUpdateStatus> {
    return this.req("/api/v2/updates/apply", { method: "POST", body: "{}" });
  }

  installNativeShellUpdate(targetVersion?: string): Promise<AppUpdateStatus> {
    return this.req("/api/v2/updates/install-native-shell", {
      method: "POST",
      body: JSON.stringify(targetVersion ? { target_version: targetVersion } : {}),
    });
  }

  startDownload(payload: { asset_id: string; title?: string; category?: string; total_mb?: number }): Promise<DownloadAsset> {
    return this.req("/api/v2/downloads/start", { method: "POST", body: JSON.stringify(payload) });
  }

  pauseDownload(assetId: string): Promise<DownloadAsset> {
    return this.req(`/api/v2/downloads/${encodeURIComponent(assetId)}/pause`, { method: "POST", body: "{}" });
  }

  planComposer(payload: Record<string, unknown>): Promise<ComposerPlanResponse> {
    return this.req("/api/v2/composer/plan", { method: "POST", body: JSON.stringify(payload) });
  }

  submitJob(payload: Record<string, unknown>): Promise<{ job_id: string; status: string }> {
    return this.req("/api/v2/jobs", { method: "POST", body: JSON.stringify(payload) });
  }

  cancelJob(jobId: string): Promise<{ job_id: string; status: string }> {
    return this.req(`/api/v2/jobs/${encodeURIComponent(jobId)}/cancel`, { method: "POST", body: "{}" });
  }

  pauseJob(jobId: string): Promise<{ job_id: string; status: string }> {
    return this.req(`/api/v2/jobs/${encodeURIComponent(jobId)}/pause`, { method: "POST", body: "{}" });
  }

  resumeJob(jobId: string): Promise<{ job_id: string; status: string }> {
    return this.req(`/api/v2/jobs/${encodeURIComponent(jobId)}/resume`, { method: "POST", body: "{}" });
  }

  getComputeHardware(refresh = false): Promise<ComputeHardwareResponse> {
    return this.req(`/api/v2/compute/hardware${refresh ? "?refresh=true" : ""}`);
  }

  updateComputeSettings(payload: ComputeUserSettings): Promise<ComputeHardwareResponse> {
    return this.req("/api/v2/compute/settings", { method: "PUT", body: JSON.stringify(payload) });
  }

  estimateCompute(payload: { n_vouchers: number; modalities?: string[]; preset_override?: string }): Promise<ComputeEstimateResponse> {
    return this.req("/api/v2/compute/estimate", { method: "POST", body: JSON.stringify(payload) });
  }

  runComputeBenchmark(): Promise<ComputeBenchmarkResponse> {
    return this.req("/api/v2/compute/benchmark", { method: "POST", body: "{}" });
  }

  getComputeTelemetry(): Promise<LiveResourceTelemetry> {
    return this.req("/api/v2/compute/telemetry");
  }

  listProjects(): Promise<{ studies_root: string; projects: Array<Record<string, unknown>> }> {
    return this.req("/api/v2/projects");
  }

  createProject(payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return this.req("/api/v2/projects/create", { method: "POST", body: JSON.stringify(payload) });
  }

  updateProjectScope(studyId: string, payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return this.req(`/api/v2/projects/${encodeURIComponent(studyId)}/scope`, { method: "PATCH", body: JSON.stringify(payload) });
  }

  activateProject(studyId: string): Promise<{ study: Record<string, unknown>; voucher_count: number; vouchers: Array<Record<string, unknown>>; has_completed_run?: boolean; evidence_manifest?: Record<string, unknown> | null; project_state?: Record<string, unknown> | null }> {
    return this.req(`/api/v2/projects/${encodeURIComponent(studyId)}/activate`, { method: "POST", body: "{}" });
  }

  deactivateProject(): Promise<{ active_study: null; mode: string }> {
    return this.req("/api/v2/projects/deactivate", { method: "POST", body: "{}" });
  }

  getProjectVouchers(studyId: string): Promise<{ study: Record<string, unknown>; voucher_count: number; vouchers: Array<Record<string, unknown>>; evidence_manifest?: Record<string, unknown> | null }> {
    return this.req(`/api/v2/projects/${encodeURIComponent(studyId)}/vouchers`);
  }

  revealPath(path: string): Promise<{ path: string; revealed: boolean }> {
    return this.req("/api/v2/projects/reveal", { method: "POST", body: JSON.stringify({ path }) });
  }

  recordCuratorialAction(payload: Record<string, unknown>): Promise<{ action_id: number; mutated_rows: number }> {
    return this.req("/api/v2/curation/action", { method: "POST", body: JSON.stringify(payload) });
  }

  getCuratorialHistory(catalogNumber?: string): Promise<{ n_actions: number; actions: Array<Record<string, unknown>> }> {
    const qs = catalogNumber ? `?catalogNumber=${encodeURIComponent(catalogNumber)}` : "";
    return this.req(`/api/v2/curation/history${qs}`);
  }

  exportDwc(payload: { target_portal: "symbiota" | "specify7" | "brahms"; output_csv_path: string; catalog_numbers?: string[] }): Promise<Record<string, unknown>> {
    return this.req("/api/v2/curation/export-dwc", { method: "POST", body: JSON.stringify(payload) });
  }

  exportAnnotationSlips(payload: { entries: Array<Record<string, unknown>>; output_png_path?: string; output_pdf_path?: string; herbarium_header?: string }): Promise<Record<string, unknown>> {
    return this.req("/api/v2/curation/annotation-slips", { method: "POST", body: JSON.stringify(payload) });
  }

  exportKeysAndProtologue(payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return this.req("/api/v2/publication/keys-and-protologue", { method: "POST", body: JSON.stringify(payload) });
  }

  exportMethodsAndIucn(payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return this.req("/api/v2/publication/methods-and-iucn", { method: "POST", body: JSON.stringify(payload) });
  }

  buildRocrate(payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return this.req("/api/v2/publication/rocrate", { method: "POST", body: JSON.stringify(payload) });
  }

  inspectRocrate(bundlePath: string): Promise<Record<string, unknown>> {
    return this.req("/api/v2/reader/inspect", { method: "POST", body: JSON.stringify({ bundle_path: bundlePath }) });
  }

  getFollowupAnnotations(followupDir?: string): Promise<FollowupAnnotationsResponse> {
    const qs = followupDir ? `?followup_dir=${encodeURIComponent(followupDir)}` : "";
    return this.req(`/api/v2/curation/followup-annotations${qs}`);
  }

  listPluginHub(): Promise<{ plugins: CommunityPlugin[] }> {
    return this.req("/api/v2/plugins/hub");
  }

  runSidecarAudit(payload: Record<string, unknown>): Promise<SidecarAuditResult> {
    return this.req("/api/v2/sidecar/audit", { method: "POST", body: JSON.stringify(payload) });
  }

  buildPmplugin(payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return this.req("/api/v2/plugins/build", { method: "POST", body: JSON.stringify(payload) });
  }

  bootstrapAuthority(payload: Record<string, unknown>): Promise<AuthorityBootstrapResponse> {
    return this.req("/api/v2/authority/bootstrap", { method: "POST", body: JSON.stringify(payload) });
  }

  getGenomicsCatalog(): Promise<GenomicsCatalogResponse> {
    return this.req("/api/v2/genomics/analyses");
  }

  inspectGenomicsInputs(payload: Record<string, unknown>): Promise<GenomicsSessionResponse> {
    return this.req("/api/v2/genomics/inspect", { method: "POST", body: JSON.stringify(payload) });
  }

  syncGenomicsStudy(targetGenus: string): Promise<GenomicsSessionResponse> {
    return this.req("/api/v2/genomics/sync-active-study", { method: "POST", body: JSON.stringify({ target_genus: targetGenus }) });
  }

  updateGenomicsSampleMap(payload: Record<string, unknown>): Promise<GenomicsSessionResponse> {
    return this.req("/api/v2/genomics/sample-map", { method: "POST", body: JSON.stringify(payload) });
  }

  saveGenomicsPlan(payload: Record<string, unknown>): Promise<{ plan: GenomicsAnalysisPlan; plan_path: string }> {
    return this.req("/api/v2/genomics/plan", { method: "POST", body: JSON.stringify(payload) });
  }

  configureGenomicsCytology(payload: Record<string, unknown>): Promise<{
    inference: { base_x: number | null; holocentric: boolean; source: string; dysploid_series_detected: boolean };
    n_records: number;
    n_taxa: number;
    persisted_db_rows: number;
  }> {
    return this.req("/api/v2/genomics/cytology", { method: "POST", body: JSON.stringify(payload) });
  }

  getEcologyCatalog(): Promise<EcologyCatalogResponse> {
    return this.req("/api/v2/ecology/analyses");
  }

  inspectEcologyInputs(payload: Record<string, unknown>): Promise<EcologySessionResponse> {
    return this.req("/api/v2/ecology/inspect", { method: "POST", body: JSON.stringify(payload) });
  }

  syncEcologyStudy(targetGenus: string): Promise<EcologySessionResponse> {
    return this.req("/api/v2/ecology/sync-active-study", { method: "POST", body: JSON.stringify({ target_genus: targetGenus }) });
  }

  updateEcologyHygiene(payload: Record<string, unknown>): Promise<EcologySessionResponse> {
    return this.req("/api/v2/ecology/hygiene", { method: "POST", body: JSON.stringify(payload) });
  }

  saveEcologyPlan(payload: Record<string, unknown>): Promise<{ plan: EcologyAnalysisPlan; plan_path: string }> {
    return this.req("/api/v2/ecology/plan", { method: "POST", body: JSON.stringify(payload) });
  }

  getMorphCatalog(): Promise<MorphCatalogResponse> {
    return this.req("/api/v2/morphometrics/analyses");
  }

  inspectMorphInputs(payload: Record<string, unknown>): Promise<MorphSessionResponse> {
    return this.req("/api/v2/morphometrics/inspect", { method: "POST", body: JSON.stringify(payload) });
  }

  syncMorphStudy(targetGenus: string, bauplanId = "auto"): Promise<MorphSessionResponse> {
    return this.req("/api/v2/morphometrics/sync-active-study", { method: "POST", body: JSON.stringify({ target_genus: targetGenus, bauplan_id: bauplanId }) });
  }

  updateMorphConfig(payload: Record<string, unknown>): Promise<MorphSessionResponse> {
    return this.req("/api/v2/morphometrics/config", { method: "POST", body: JSON.stringify(payload) });
  }

  saveMorphPlan(payload: Record<string, unknown>): Promise<{ plan: MorphAnalysisPlan; plan_path: string }> {
    return this.req("/api/v2/morphometrics/plan", { method: "POST", body: JSON.stringify(payload) });
  }

  getHarvesterPortals(): Promise<HarvesterCatalogResponse> {
    return this.req("/api/v2/harvester/portals");
  }

  routeHarvesterPortals(payload: Record<string, unknown>): Promise<SmartRouteResponse> {
    return this.req("/api/v2/harvester/route", { method: "POST", body: JSON.stringify(payload) });
  }

  saveHarvesterCredential(serviceId: string, payload: Record<string, unknown>): Promise<{ saved: boolean; status: Record<string, unknown> }> {
    return this.req(`/api/v2/harvester/credentials/${encodeURIComponent(serviceId)}`, { method: "PUT", body: JSON.stringify(payload) });
  }

  deleteHarvesterCredential(serviceId: string): Promise<{ deleted: boolean }> {
    return this.req(`/api/v2/harvester/credentials/${encodeURIComponent(serviceId)}`, { method: "DELETE" });
  }

  testHarvesterCredential(serviceId: string, offlineFormatCheck = false): Promise<{ ok: boolean; service_id: string; message: string }> {
    return this.req(`/api/v2/harvester/credentials/${encodeURIComponent(serviceId)}/test`, {
      method: "POST",
      body: JSON.stringify({ offline_format_check: offlineFormatCheck }),
    });
  }

  saveCustomPortal(payload: Record<string, unknown>): Promise<{ saved: boolean; portal: CustomPortalEntry; custom_portals: CustomPortalEntry[] }> {
    return this.req("/api/v2/harvester/custom-portals", { method: "POST", body: JSON.stringify(payload) });
  }

  deleteCustomPortal(portalId: string): Promise<{ deleted: boolean; custom_portals: CustomPortalEntry[] }> {
    return this.req(`/api/v2/harvester/custom-portals/${encodeURIComponent(portalId)}`, { method: "DELETE" });
  }

  estimateHarvest(payload: Record<string, unknown>): Promise<HarvestEstimateResponse> {
    return this.req("/api/v2/harvester/estimate", { method: "POST", body: JSON.stringify(payload) });
  }

  runGlobalHarvest(payload: Record<string, unknown>): Promise<HarvestSessionSummary> {
    return this.req("/api/v2/harvester/run", { method: "POST", body: JSON.stringify(payload) });
  }

  syncHarvesterStudy(payload: Record<string, unknown>): Promise<HarvestSessionSummary> {
    return this.req("/api/v2/harvester/sync-active-study", { method: "POST", body: JSON.stringify(payload) });
  }

  importHarvesterDropin(payload: Record<string, unknown>): Promise<{ imported_count: number; jstor_parsed: Array<{ ref: string; parsed: string[] | null }> }> {
    return this.req("/api/v2/harvester/import-dropin", { method: "POST", body: JSON.stringify(payload) });
  }

  getSynthesisManifest(params?: {
    target_genus?: string;
    bauplan_id?: string;
    evolutionary_mode?: string;
  }): Promise<SynthesisManifestResponse> {
    const qs = new URLSearchParams();
    if (params?.target_genus) qs.set("target_genus", params.target_genus);
    if (params?.bauplan_id) qs.set("bauplan_id", params.bauplan_id);
    if (params?.evolutionary_mode) qs.set("evolutionary_mode", params.evolutionary_mode);
    const suffix = qs.toString() ? `?${qs.toString()}` : "";
    return this.req(`/api/v2/synthesis/manifest${suffix}`);
  }

  evaluateSynthesis(payload: Record<string, unknown>): Promise<SynthesisEvaluateResponse> {
    return this.req("/api/v2/synthesis/evaluate", { method: "POST", body: JSON.stringify(payload) });
  }

  planAdaptiveFigures(payload: Record<string, unknown>): Promise<FigurePlanResponse> {
    return this.req("/api/v2/figures/plan", { method: "POST", body: JSON.stringify(payload) });
  }

  renderAdaptivePlate(payload: Record<string, unknown>): Promise<RenderAdaptiveResponse> {
    return this.req("/api/v2/figures/render-adaptive", { method: "POST", body: JSON.stringify(payload) });
  }

  exportPlotDataBundle(payload: Record<string, unknown>): Promise<ExportPlotDataResponse> {
    return this.req("/api/v2/figures/export-data", { method: "POST", body: JSON.stringify(payload) });
  }

  prewarmCompute(stageKey = "step03"): Promise<{ status: string; stage_key?: string; reason?: string }> {
    return this.req(`/api/v2/compute/prewarm?stage_key=${encodeURIComponent(stageKey)}`, { method: "POST", body: "{}" });
  }

  getComputeWaterfall(): Promise<ComputeWaterfallResponse> {
    return this.req("/api/v2/compute/waterfall");
  }

  getThumbCacheStats(): Promise<ThumbCacheStats> {
    return this.req("/api/v2/compute/thumb-cache");
  }

  clearThumbCache(): Promise<{ removed_files: number; freed_mb: number }> {
    return this.req("/api/v2/compute/thumb-cache", { method: "DELETE" });
  }

  openJobWebSocket(jobId: string, onEvent: (ev: Record<string, unknown>) => void): WebSocket {
    const loc = typeof window !== "undefined" ? window.location : null;
    const wsBase = this.conn.baseUrl
      ? this.conn.baseUrl.replace(/^http/, "ws")
      : `${loc?.protocol === "https:" ? "wss:" : "ws:"}//${loc?.host || "127.0.0.1:8765"}`;
    const qs = this.getAuthQueryString("?");
    const ws = new WebSocket(`${wsBase}/ws/v2/jobs/${encodeURIComponent(jobId)}${qs}`);
    ws.onmessage = (msg) => {
      try {
        onEvent(JSON.parse(String(msg.data)) as Record<string, unknown>);
      } catch {
        // swallow raw lines silently; no terminal displayed in GUI
      }
    };
    return ws;
  }
}

export const apiClient = new PlantmaticsApiClient();
