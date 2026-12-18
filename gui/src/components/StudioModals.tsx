import type { Dispatch, SetStateAction } from "react";
import { apiClient } from "../api/client";
import type { PersistedSession, StudySummary } from "../hooks/useSessionPersistence";
import type { ResearcherProfile } from "../types/authAndProjectState";
import type {
  AppUpdateStatus,
  BauplanProfile,
  DownloadAsset,
  InstallStatusResponse,
  PipelineProgressState,
  SandboxVoucher,
  SettingsTabId,
  TypeModalRequest,
} from "../types/plantmatics";
import type { ProjectScopeDraft, StudyScopePayload } from "../utils/projectScope";
import { CommandPalette, type PaletteCommand } from "./CommandPalette";
import { type AuditHistoryEntry, CurationHistoryDrawer } from "./CurationHistoryDrawer";
import { DownloadsCenterModal } from "./DownloadsCenterModal";
import { InstallWizardModal } from "./InstallWizardModal";
import { type CreateStudyPayload, NewStudyModal } from "./NewStudyModal";
import { SettingsModal } from "./SettingsModal";
import { type HelpModalTabId, ShortcutsModal } from "./ShortcutsModal";
import { TypeDesignationModal } from "./TypeDesignationModal";
import type { StructuredErrorInfo } from "../utils/errorCatalog";

interface StudioModalsProps {
  open: {
    settings: boolean;
    settingsTab: SettingsTabId;
    newStudy: boolean;
    history: boolean;
    shortcuts: boolean;
    helpTab?: HelpModalTabId;
    downloads: boolean;
    wizard: boolean;
    palette: boolean;
  };
  typeModalRequest?: TypeModalRequest | null;
  onCloseTypeModal?: () => void;
  onTypeDesignationSaved?: () => void;
  onInspectVoucher?: (cat: string) => void;
  session: PersistedSession;
  setSession: Dispatch<SetStateAction<PersistedSession>>;
  activeUser?: ResearcherProfile | null;
  onUpdateUserProfile?: (patch: { display_name?: string; curator_orcid?: string; herbarium_header?: string; theme?: string; locale?: string }) => Promise<void>;
  onAccountDeleted?: () => Promise<void>;
  bauplans: BauplanProfile[];
  vouchers?: SandboxVoucher[];
  modalities: string[];
  activeWorkspace?: string;
  sessionErrors?: StructuredErrorInfo[];
  bugPrefillError?: StructuredErrorInfo | null;
  onClearSessionErrors?: () => void;
  customAlpha: string;
  benchCsv: string;
  updateStatus: AppUpdateStatus | null;
  installStatus: InstallStatusResponse | null;
  downloads: DownloadAsset[];
  pipelineProgress: PipelineProgressState;
  auditEntries: AuditHistoryEntry[];
  canUndo: boolean;
  paletteCommands: PaletteCommand[];
  close: (k: "settings" | "newStudy" | "history" | "shortcuts" | "downloads" | "wizard" | "palette") => void;
  onOpenWizard: () => void;
  onChangeCustomAlpha: (v: string) => void;
  onChangeBenchCsv: (v: string) => void;
  onUpdateStatusChange: (s: AppUpdateStatus) => void;
  onConnectionTested: (ok: boolean) => void;
  onCreateStudy: (payload: CreateStudyPayload) => Promise<StudySummary>;
  onUpdateProjectScope: (scope: StudyScopePayload, bauplanId?: string, evoMode?: string) => Promise<void>;
  onUndoLast: () => void;
  onStartDownload: (payload: { asset_id: string; title: string; category: string; total_mb: number }) => Promise<void>;
  onPauseDownload: (assetId: string) => Promise<void>;
  onToggleAssetEnabled?: (assetId: string, enabled: boolean) => Promise<void>;
  onPauseJob?: () => Promise<void>;
  onResumeJob?: () => Promise<void>;
  onComputeSaved?: () => void;
  onStartInstallBatch: (profile: "full" | "core" | "custom", assetIds?: string[], includeGpuRuntime?: boolean) => Promise<void>;
  onPauseAllDownloads?: () => Promise<void>;
  onFinishInstallWizard: () => Promise<void>;
  onToast: (msg: string, kind?: "success" | "error" | "info") => void;
}

export function StudioModals(p: StudioModalsProps) {
  const { session, setSession } = p;
  const activeScopeDraft: ProjectScopeDraft = {
    taxonRankMode: session.activeTaxonRankMode || "genus",
    targetHigherTaxon:
      session.activeTaxonRankMode === "family"
        ? session.activeFamily || session.activeGenus
        : (session.activeGenera?.length ? session.activeGenera.join(", ") : session.activeGenus),
    targetSpeciesText: (session.activeSpecies || []).join(", "),
    autoRecruitNeighbors: Boolean(session.activeAutoRecruitNeighbors),
    geographicScope: session.activeGeographicScope || "global",
    countriesText: (session.activeCountries || []).join(", "),
    statesProvincesText: (session.activeStatesProvinces || []).join(", "),
    tdwgRegionsText: (session.activeTdwgRegions || []).join(", "),
    bboxText: session.activeBbox?.length === 4 ? session.activeBbox.join(", ") : "",
  };
  return (
    <>
      <SettingsModal
        open={p.open.settings}
        initialTab={p.open.settingsTab}
        theme={session.theme}
        locale={session.locale}
        bauplans={p.bauplans}
        vouchers={p.vouchers}
        activeGenus={session.activeGenus}
        activeScope={activeScopeDraft}
        activeBauplanId={session.activeBauplanId}
        activeEvoMode={session.activeEvoMode}
        modalities={p.modalities}
        curator={session.curator}
        activeUser={p.activeUser}
        customAlpha={p.customAlpha}
        benchCsv={p.benchCsv}
        updateStatus={p.updateStatus}
        onClose={() => p.close("settings")}
        onChangeTheme={(theme) => { setSession((s) => ({ ...s, theme })); void p.onUpdateUserProfile?.({ theme }); }}
        onChangeLocale={(locale) => { setSession((s) => ({ ...s, locale })); void p.onUpdateUserProfile?.({ locale }); }}
        onChangeProjectScope={p.onUpdateProjectScope}
        onChangeCurator={(curator) => {
          setSession((s) => ({ ...s, curator }));
          void p.onUpdateUserProfile?.({ display_name: curator.curatorName, curator_orcid: curator.curatorOrcid, herbarium_header: curator.herbariumHeader || "" });
        }}
        onAccountDeleted={p.onAccountDeleted}
        onChangeCustomAlpha={p.onChangeCustomAlpha}
        onChangeBenchCsv={p.onChangeBenchCsv}
        onUpdateStatusChange={p.onUpdateStatusChange}
        onTestLeakageGuardrail={async () => {
          try {
            await apiClient.planComposer({
              modalities: p.modalities,
              target_genus: session.activeGenus,
              bauplan_id: session.activeBauplanId,
              custom_overrides: { disable_oof_cv: true },
            });
            return "Unexpectedly accepted";
          } catch (err) {
            return err instanceof Error ? err.message : String(err);
          }
        }}
        onOpenInstallWizard={p.onOpenWizard}
        onConnectionTested={p.onConnectionTested}
        onComputeSaved={p.onComputeSaved}
        onToast={p.onToast}
      />
      <NewStudyModal
        open={p.open.newStudy}
        bauplans={p.bauplans}
        curator={session.curator}
        onChangeCurator={(c) => setSession((s) => ({ ...s, curator: c }))}
        onCreateStudy={p.onCreateStudy}
        onClose={() => p.close("newStudy")}
      />
      <CurationHistoryDrawer
        open={p.open.history}
        entries={p.auditEntries}
        canUndo={p.canUndo}
        onUndoLast={p.onUndoLast}
        onClose={() => p.close("history")}
      />
      <ShortcutsModal
        open={p.open.shortcuts}
        initialTab={p.open.helpTab || "shortcuts"}
        prefillError={p.bugPrefillError}
        sessionErrors={p.sessionErrors}
        studyScope={{
          "Active Genus": session.activeGenus,
          "Bauplan Profile": session.activeBauplanId,
          "Evolutionary Mode": session.activeEvoMode,
          "Workspace": p.activeWorkspace || "studio",
          "Active Modalities": p.modalities.join(", "),
        }}
        onClearSessionErrors={p.onClearSessionErrors}
        onToast={p.onToast}
        onClose={() => p.close("shortcuts")}
      />
      <DownloadsCenterModal
        open={p.open.downloads}
        assets={p.downloads}
        pipelineProgress={p.pipelineProgress}
        onStartDownload={p.onStartDownload}
        onPauseDownload={p.onPauseDownload}
        onToggleAssetEnabled={p.onToggleAssetEnabled}
        onPauseJob={p.onPauseJob}
        onResumeJob={p.onResumeJob}
        onOpenInstallWizard={p.onOpenWizard}
        onClose={() => p.close("downloads")}
      />
      <InstallWizardModal
        open={p.open.wizard}
        status={p.installStatus}
        curator={session.curator}
        onChangeCurator={(curator) => setSession((s) => ({ ...s, curator }))}
        onStartBatch={p.onStartInstallBatch}
        onPauseAll={p.onPauseAllDownloads}
        onFinishWizard={p.onFinishInstallWizard}
        onClose={() => p.close("wizard")}
      />
      <CommandPalette open={p.open.palette} commands={p.paletteCommands} onClose={() => p.close("palette")} />
      <TypeDesignationModal
        open={Boolean(p.typeModalRequest)}
        request={p.typeModalRequest || null}
        curator={session.curator}
        onClose={() => p.onCloseTypeModal?.()}
        onSaved={() => p.onTypeDesignationSaved?.()}
        onInspectVoucher={p.onInspectVoucher}
        onToast={p.onToast}
      />
    </>
  );
}
