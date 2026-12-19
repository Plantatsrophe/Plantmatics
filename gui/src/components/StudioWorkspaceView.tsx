import { Suspense } from "react";
import { apiClient } from "../api/client";
import type { ToastKind } from "./ActionFeedbackPopup";
import { StudioErrorBoundary } from "./StudioErrorBoundary";
import { lazyWithChunkRetry } from "../utils/lazyChunk";
import type { StudySummary } from "../hooks/useSessionPersistence";
import type { StudyScopePayload } from "../utils/projectScope";
import type {
  CommunityPlugin,
  CuratorProfile,
  DownloadAsset,
  EcologySessionResponse,
  GenomicsSessionResponse,
  GoalRecipe,
  HarvestSessionSummary,
  InstallStatusResponse,
  LocaleCode,
  MorphSessionResponse,
  PipelineProgressState,
  SandboxVoucher,
  SettingsTabId,
  TutorialSummary,
  TypeModalRequest,
  WorkspaceId,
} from "../types/plantmatics";
import type { CaptionMethodsBundle } from "../types/synthesis";
import { WelcomeHub } from "../workspaces/WelcomeHub";

const AnalysisComposer = lazyWithChunkRetry(() => import("../workspaces/AnalysisComposer").then((m) => ({ default: m.AnalysisComposer })));
const EcologyStudioWorkspace = lazyWithChunkRetry(() => import("../workspaces/EcologyStudioWorkspace").then((m) => ({ default: m.EcologyStudioWorkspace })));
const GenomicsStudioWorkspace = lazyWithChunkRetry(() => import("../workspaces/GenomicsStudioWorkspace").then((m) => ({ default: m.GenomicsStudioWorkspace })));
const MorphometricsStudioWorkspace = lazyWithChunkRetry(() => import("../workspaces/MorphometricsStudioWorkspace").then((m) => ({ default: m.MorphometricsStudioWorkspace })));
const PublicationStudio = lazyWithChunkRetry(() => import("../workspaces/PublicationStudio").then((m) => ({ default: m.PublicationStudio })));
const SidecarPluginStudio = lazyWithChunkRetry(() => import("../workspaces/SidecarPluginStudio").then((m) => ({ default: m.SidecarPluginStudio })));
const SpecimenBench = lazyWithChunkRetry(() => import("../workspaces/SpecimenBench").then((m) => ({ default: m.SpecimenBench })));
const TriageMapsWorkspace = lazyWithChunkRetry(() => import("../workspaces/TriageMapsWorkspace").then((m) => ({ default: m.TriageMapsWorkspace })));
const VoucherHarvesterWorkspace = lazyWithChunkRetry(() => import("../workspaces/VoucherHarvesterWorkspace").then((m) => ({ default: m.VoucherHarvesterWorkspace })));

export interface StudioWorkspaceViewProps {
  workspace: WorkspaceId;
  locale: LocaleCode;
  activeStudy: StudySummary | null;
  isLiveStudy: boolean;
  isSandboxStudy: boolean;
  activeTaxonRankMode: "genus" | "family";
  activeGenus: string;
  activeGenera: string[];
  activeFamily: string | null;
  activeSpecies: string[];
  activeAutoRecruitNeighbors: boolean;
  activeGeographicScope: string;
  activeCountries: string[];
  activeStatesProvinces: string[];
  activeTdwgRegions: string[];
  activeBbox: number[] | null;
  activeBauplanId: string;
  activeEvoMode: string;
  curator: CuratorProfile;
  autoAdvance: boolean;
  tutorials: TutorialSummary[];
  recipes: GoalRecipe[];
  completedTutorials: string[];
  recentStudies: StudySummary[];
  installStatus: InstallStatusResponse | null;
  downloads: DownloadAsset[];
  hubPlugins: CommunityPlugin[];
  modalities: string[];
  customAlpha: string;
  benchCsv: string;
  computeRev: number;
  typeDesigRev: number;
  vouchers: SandboxVoucher[];
  misidCount: number;
  selectedCatalog: string;
  verifiedCatalogs: string[];
  taxonColorOverrides: Record<string, string>;
  syncedCaptionBundle: CaptionMethodsBundle | null;
  harvesterSession: HarvestSessionSummary | null;
  morphSession: MorphSessionResponse | null;
  ecologySession: EcologySessionResponse | null;
  genomicsSession: GenomicsSessionResponse | null;
  pipelineProgress: PipelineProgressState;
  setWorkspace: (ws: WorkspaceId) => void;
  setModalities: (m: string[]) => void;
  setBenchCsv: (v: string) => void;
  setSelectedCatalog: (c: string) => void;
  setTaxonColorOverrides: (v: Record<string, string>) => void;
  setSyncedCaptionBundle: (b: CaptionMethodsBundle | null) => void;
  setHarvesterSession: (s: HarvestSessionSummary | null) => void;
  setMorphSession: (s: MorphSessionResponse | null) => void;
  setEcologySession: (s: EcologySessionResponse | null) => void;
  setGenomicsSession: (s: GenomicsSessionResponse | null) => void;
  setTypeModalReq: (req: TypeModalRequest | null) => void;
  onChangeActiveBauplan: (bid: string) => void;
  onToggleAutoAdvance: () => void;
  onOpenNewStudy: () => void;
  onOpenInstallWizard: () => void;
  onOpenDownloads: () => void;
  onOpenHistory: () => void;
  onOpenSettingsAt: (tab: SettingsTabId) => void;
  onSelectStudy: (study: StudySummary) => void;
  onRevealFolder: (dir: string) => void;
  onRenameStudy: (studyId: string, newName: string) => Promise<void>;
  onDuplicateStudy: (studyId: string) => Promise<void>;
  onDeleteStudy: (studyId: string) => Promise<void>;
  onExportPmproj: (studyId: string, studyName: string) => Promise<void>;
  onImportPmproj: (file?: File) => Promise<unknown>;
  onImportRocrate: (file?: File) => Promise<void>;
  onStartTutorial: (tutorialId: string) => Promise<void>;
  onUpdateProjectScope: (scope: StudyScopePayload, bauplanId?: string, evoMode?: string) => Promise<void>;
  onHydrateLiveStudy: (studyId: string) => Promise<unknown>;
  onRefreshProjects: () => Promise<void>;
  onMarkRunCompleted: () => void;
  onLaunchJob: (overrides?: Record<string, unknown>, dryRun?: boolean) => Promise<void>;
  onCancelJob: () => Promise<void>;
  onPrintSlip: (voucher: SandboxVoucher) => Promise<void>;
  onCuratorialAction: (payload: { catalogNumber: string; action_type: string; previous_value?: unknown; new_value: unknown; rationale: string }) => Promise<void>;
  onDownloadAsset: (asset: { asset_id: string; title?: string; category?: string; total_mb?: number }) => Promise<void>;
  showToast: (msg: string, undoableOrKind?: boolean | ToastKind) => void;
}

export function StudioWorkspaceView(p: StudioWorkspaceViewProps) {
  return (
    <main className="workspace-body" role="main">
      <StudioErrorBoundary key={p.workspace} compact>
        <Suspense fallback={<div className="panel-card muted" style={{ maxWidth: 420, margin: "40px auto", textAlign: "center", fontSize: 13 }}>Loading workspace...</div>}>
        {p.workspace === "welcome_hub" && (
          <WelcomeHub
            locale={p.locale} tutorials={p.tutorials} recipes={p.recipes} completedTutorials={p.completedTutorials}
            recentStudies={p.recentStudies} activeStudyId={p.activeStudy?.study_id} installStatus={p.installStatus}
            onOpenNewStudy={p.onOpenNewStudy} onSelectStudy={p.onSelectStudy}
            onRevealStudyFolder={p.onRevealFolder} onRenameStudy={p.onRenameStudy}
            onDuplicateStudy={p.onDuplicateStudy} onDeleteStudy={p.onDeleteStudy}
            onExportPmproj={p.onExportPmproj} onImportPmproj={p.onImportPmproj} onImportRocrate={p.onImportRocrate}
            onStartTutorial={p.onStartTutorial}
            onSelectRecipe={(rec) => {
              p.setModalities(rec.modalities);
              p.setWorkspace("composer");
              p.showToast(p.isLiveStudy ? `Applied workflow recipe: ${rec.title}` : `Applied recipe "${rec.title}" (Sandbox Mode — create or open a Live Study to run on your vouchers).`, "info");
            }}
            onOpenInstallWizard={p.onOpenInstallWizard} onOpenDownloads={p.onOpenDownloads}
            onOpenSettings={() => p.onOpenSettingsAt("project")}
          />
        )}

        {p.workspace === "composer" && (
          <AnalysisComposer
            locale={p.locale} recipes={p.recipes} activeGenus={p.activeGenus} activeGenera={p.activeGenera} activeFamily={p.activeFamily}
            activeSpecies={p.activeSpecies} activeGeographicScope={p.activeGeographicScope} activeCountries={p.activeCountries}
            activeStatesProvinces={p.activeStatesProvinces} activeTdwgRegions={p.activeTdwgRegions}
            activeBauplanId={p.activeBauplanId} activeEvoMode={p.activeEvoMode} modalities={p.modalities}
            customAlpha={p.customAlpha} benchCsv={p.benchCsv} voucherCount={p.vouchers.length} misidCount={p.misidCount}
            isLiveStudy={p.isLiveStudy} isSandboxStudy={p.isSandboxStudy} computeRevision={p.computeRev}
            acceleratorBadge={p.installStatus?.gpu_runtime?.accelerator_badge} gpuAccelerated={Boolean(p.installStatus?.gpu_runtime?.gpu_enabled)}
            harvesterSummary={p.harvesterSession ? { portalsCount: p.harvesterSession.selected_portals.length, uniqueVouchers: p.harvesterSession.n_unique_vouchers, doi: p.harvesterSession.gbif_download_doi } : null}
            morphSummary={p.morphSession ? { filesCount: p.morphSession.profile.files.length, selectedCount: p.morphSession.plan.n_selected, totalCount: p.morphSession.plan.n_total, tierLabel: p.morphSession.plan.step07_morph_tier_label } : null}
            ecologySummary={p.ecologySession ? { filesCount: p.ecologySession.profile.files.length, selectedCount: p.ecologySession.plan.n_selected, totalCount: p.ecologySession.plan.n_total, tierLabel: p.ecologySession.plan.step07_eco_tier_label } : null}
            genomicsSummary={p.genomicsSession ? { filesCount: p.genomicsSession.profile.files.length, selectedCount: p.genomicsSession.plan.n_selected, totalCount: p.genomicsSession.plan.n_total, tierLabel: p.genomicsSession.plan.step07_genomic_tier_label } : null}
            pipelineProgress={p.pipelineProgress} onChangeModalities={p.setModalities} onChangeBenchCsv={p.setBenchCsv}
            onLaunchJob={p.onLaunchJob} onCancelJob={p.onCancelJob} onNavigateWorkspace={p.setWorkspace}
            onOpenAnalysisSettings={() => p.onOpenSettingsAt("analysis")} onOpenComputeSettings={() => p.onOpenSettingsAt("compute")} onToast={p.showToast}
          />
        )}

        {p.workspace === "voucher_harvester" && (
          <VoucherHarvesterWorkspace
            locale={p.locale} activeStudyId={p.activeStudy?.study_id} activeTaxonRankMode={p.activeTaxonRankMode}
            activeGenus={p.activeGenus} activeGenera={p.activeGenera} activeFamily={p.activeFamily} activeSpecies={p.activeSpecies}
            activeGeographicScope={p.activeGeographicScope} activeCountries={p.activeCountries} activeStatesProvinces={p.activeStatesProvinces}
            activeTdwgRegions={p.activeTdwgRegions} activeBbox={p.activeBbox} activeBauplanId={p.activeBauplanId}
            onUpdateStudyScope={(sc) => p.onUpdateProjectScope(sc)}
            onSessionChange={(s) => { p.setHarvesterSession(s); if (p.isLiveStudy && p.activeStudy?.study_id && s) { void p.onHydrateLiveStudy(p.activeStudy.study_id); void p.onRefreshProjects(); } }}
            onNavigateWorkspace={p.setWorkspace} onOpenPortalSettings={() => p.onOpenSettingsAt("connections")} onToast={p.showToast}
          />
        )}

        {p.workspace === "specimen_bench_3col" && (
          <SpecimenBench
            vouchers={p.vouchers} activeGenus={p.activeGenus} activeBauplanId={p.activeBauplanId} curator={p.curator}
            selectedCatalog={p.selectedCatalog} verifiedCatalogs={p.verifiedCatalogs} autoAdvance={p.autoAdvance}
            locale={p.locale} isLiveStudy={p.isLiveStudy || p.isSandboxStudy} activeStudyId={p.activeStudy?.study_id} activeStudyName={p.activeStudy?.name}
            onOpenHarvester={() => p.setWorkspace("voucher_harvester")} onOpenComposer={() => p.setWorkspace("composer")}
            onOpenWelcome={() => p.setWorkspace("welcome_hub")} onOpenInstallWizard={p.onOpenInstallWizard}
            onSelectCatalog={p.setSelectedCatalog} onToggleAutoAdvance={p.onToggleAutoAdvance} onOpenHistory={p.onOpenHistory}
            onPrintSlip={p.onPrintSlip} onCuratorialAction={p.onCuratorialAction} onJumpToPlot={() => p.setWorkspace("triage_maps")}
            onOpenCuratorSettings={() => p.onOpenSettingsAt("curator")} onOpenTypeModal={p.setTypeModalReq} onToast={p.showToast}
          />
        )}

        {p.workspace === "morphometrics_studio" && (
          <MorphometricsStudioWorkspace
            locale={p.locale} activeGenus={p.activeGenus} activeBauplanId={p.activeBauplanId}
            onSessionChange={p.setMorphSession} onChangeActiveBauplan={p.onChangeActiveBauplan}
            onNavigateWorkspace={p.setWorkspace} onToast={p.showToast}
          />
        )}

        {p.workspace === "ecology_studio" && (
          <EcologyStudioWorkspace locale={p.locale} activeGenus={p.activeGenus} activeBauplanId={p.activeBauplanId} onSessionChange={p.setEcologySession} onNavigateWorkspace={p.setWorkspace} onToast={p.showToast} />
        )}

        {p.workspace === "genomics_studio" && (
          <GenomicsStudioWorkspace locale={p.locale} activeGenus={p.activeGenus} onSessionChange={p.setGenomicsSession} onNavigateWorkspace={p.setWorkspace} onToast={p.showToast} />
        )}

        {p.workspace === "triage_maps" && (
          <TriageMapsWorkspace
            vouchers={p.vouchers} selectedCatalog={p.selectedCatalog} locale={p.locale} activeGenus={p.activeGenus}
            activeBauplanId={p.activeBauplanId} activeEvoMode={p.activeEvoMode} studyExportsDir={p.activeStudy?.exports_dir}
            taxonColorOverrides={p.taxonColorOverrides} onChangeTaxonColorOverrides={p.setTaxonColorOverrides}
            onSyncCaptionBundle={p.setSyncedCaptionBundle} onSelectCatalog={p.setSelectedCatalog} typeDesigRev={p.typeDesigRev} onOpenTypeModal={p.setTypeModalReq}
            onInspectVoucher={(cat) => { p.setSelectedCatalog(cat); p.setWorkspace("specimen_bench_3col"); }} onToast={p.showToast}
          />
        )}

        {p.workspace === "publication_studio" && (
          <PublicationStudio
            vouchers={p.vouchers} verifiedCatalogs={p.verifiedCatalogs} curator={p.curator} activeGenus={p.activeGenus}
            activeBauplanId={p.activeBauplanId} activeEvoMode={p.activeEvoMode} activeModalities={p.modalities}
            studyExportsDir={p.activeStudy?.exports_dir} syncedCaptionBundle={p.syncedCaptionBundle} locale={p.locale} typeDesigRev={p.typeDesigRev} onOpenTypeModal={p.setTypeModalReq}
            onRevealExports={p.onRevealFolder} onOpenVaultSettings={() => p.onOpenSettingsAt("curator")} onToast={p.showToast}
          />
        )}

        {p.workspace === "sidecar_studio" && (
          <SidecarPluginStudio
            locale={p.locale} activeBauplanId={p.activeBauplanId} curator={p.curator} sampleVoucher={p.vouchers[0] || null}
            vouchers={p.vouchers} hubPlugins={p.hubPlugins} downloads={p.downloads} studyExportsDir={p.activeStudy?.exports_dir}
            onDownloadPluginPack={async (pl) => {
              await p.onDownloadAsset({ asset_id: pl.plugin_id, title: pl.name, category: "Community .pmplugin Pack", total_mb: pl.size_mb });
              if (p.activeBauplanId === "auto" || !p.isLiveStudy) {
                p.onChangeActiveBauplan(pl.bauplan_id);
              } else if (pl.bauplan_id !== p.activeBauplanId) {
                p.showToast(`Installed "${pl.name}". Your active study bauplan (${p.activeBauplanId}) was preserved.`, "info");
              }
            }}
            onToast={p.showToast}
          />
        )}
      </Suspense>
      </StudioErrorBoundary>
    </main>
  );
}

export function syncMorphAfterRun(genus: string, bauplanId: string, onSynced: (s: MorphSessionResponse) => void) {
  void apiClient.syncMorphStudy(genus, bauplanId).then(onSynced).catch(() => undefined);
}
