import type { Dispatch, SetStateAction } from "react";
import { apiClient } from "../api/client";
import type { ByoTableDraft } from "../api/studyIntakeHpcApi";
import type { PersistedSession, StudySummary } from "../hooks/useSessionPersistence";
import type {
  AppUpdateStatus,
  BauplanProfile,
  DownloadAsset,
  InstallStatusResponse,
  PipelineProgressState,
  SandboxVoucher,
  SettingsTabId,
} from "../types/plantmatics";
import { CommandPalette, type PaletteCommand } from "./CommandPalette";
import { type AuditHistoryEntry, CurationHistoryDrawer } from "./CurationHistoryDrawer";
import { DownloadsCenterModal } from "./DownloadsCenterModal";
import { InstallWizardModal } from "./InstallWizardModal";
import { NewStudyModal } from "./NewStudyModal";
import { SettingsModal } from "./SettingsModal";
import { type HelpModalTabId, ShortcutsModal } from "./ShortcutsModal";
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
  session: PersistedSession;
  setSession: Dispatch<SetStateAction<PersistedSession>>;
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
  onCreateStudy: (payload: {
    name: string;
    target_genus: string;
    bauplan_id: string;
    evolutionary_mode: string;
    intake_mode: "online" | "local" | "hybrid";
    local_scan_paths: string[];
    byo_table?: ByoTableDraft | null;
  }) => Promise<StudySummary>;
  onUndoLast: () => void;
  onStartDownload: (payload: { asset_id: string; title: string; category: string; total_mb: number }) => Promise<void>;
  onPauseDownload: (assetId: string) => Promise<void>;
  onPauseJob?: () => Promise<void>;
  onResumeJob?: () => Promise<void>;
  onComputeSaved?: () => void;
  onStartInstallBatch: (profile: "full" | "core" | "custom", assetIds?: string[]) => Promise<void>;
  onFinishInstallWizard: () => Promise<void>;
  onToast: (msg: string) => void;
}

export function StudioModals(p: StudioModalsProps) {
  const { session, setSession } = p;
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
        activeBauplanId={session.activeBauplanId}
        activeEvoMode={session.activeEvoMode}
        modalities={p.modalities}
        curator={session.curator}
        customAlpha={p.customAlpha}
        benchCsv={p.benchCsv}
        updateStatus={p.updateStatus}
        onClose={() => p.close("settings")}
        onChangeTheme={(theme) => setSession((s) => ({ ...s, theme }))}
        onChangeLocale={(locale) => setSession((s) => ({ ...s, locale }))}
        onChangeProject={(activeGenus, activeBauplanId, activeEvoMode) =>
          setSession((s) => ({ ...s, activeGenus, activeBauplanId, activeEvoMode }))
        }
        onChangeCurator={(curator) => setSession((s) => ({ ...s, curator }))}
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
      <NewStudyModal open={p.open.newStudy} bauplans={p.bauplans} onCreateStudy={p.onCreateStudy} onClose={() => p.close("newStudy")} />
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
        onPauseJob={p.onPauseJob}
        onResumeJob={p.onResumeJob}
        onOpenInstallWizard={p.onOpenWizard}
        onClose={() => p.close("downloads")}
      />
      <InstallWizardModal
        open={p.open.wizard}
        status={p.installStatus}
        onStartBatch={p.onStartInstallBatch}
        onFinishWizard={p.onFinishInstallWizard}
        onClose={() => p.close("wizard")}
      />
      <CommandPalette open={p.open.palette} commands={p.paletteCommands} onClose={() => p.close("palette")} />
    </>
  );
}
