import { ArrowDownCircle, Compass, Cpu, DownloadCloud, Save, Search, Settings, Zap } from "lucide-react";
import type { StudySummary } from "../hooks/useSessionPersistence";
import { tr } from "../i18n/translations";
import type { ResearcherProfile } from "../types/authAndProjectState";
import type { AppUpdateStatus, DownloadAsset, LocaleCode, PipelineProgressState, WorkspaceId } from "../types/plantmatics";
import { formatShortcut } from "../utils/formatters";
import { StudySwitcherPopover } from "./StudySwitcherPopover";
import { UserProfileMenuPopover } from "./UserProfileMenuPopover";

interface TopCommandBarProps {
  workspace: WorkspaceId;
  locale: LocaleCode;
  activeGenus: string;
  activeBauplan: string;
  isLiveStudy?: boolean;
  isSandboxStudy?: boolean;
  sandboxTitle?: string;
  activeStudyId?: string;
  activeStudyName?: string;
  lastLiveStudy?: StudySummary | null;
  recentStudies?: StudySummary[];
  backendHealthy: boolean;
  acceleratorBadge?: string;
  gpuAccelerated?: boolean;
  updateAvailable: boolean;
  updateStatus?: AppUpdateStatus | null;
  downloads: DownloadAsset[];
  pipelineProgress: PipelineProgressState;
  activeUser?: ResearcherProfile | null;
  hasUsers?: boolean;
  savingProject?: boolean;
  lastSavedAt?: string;
  onSelectStudy?: (study: StudySummary) => void;
  onResetSandbox?: () => void;
  onExitSandbox?: () => void;
  onOpenNewStudy?: () => void;
  onSaveProject?: () => Promise<unknown>;
  onExportPmproj?: () => Promise<void>;
  onImportPmproj?: (file?: File) => Promise<unknown>;
  onImportRocrate?: (file?: File) => Promise<void>;
  onOpenAuthGate?: () => void;
  onLockSwitchUser?: () => Promise<void>;
  onOpenProfileSettings?: () => void;
  onStartScreenTour?: () => void;
  onOpenPalette: () => void;
  onOpenDownloads: () => void;
  onOpenSettings: () => void;
  onOpenComputeSettings?: () => void;
  onOpenUpdates?: () => void;
}

export function TopCommandBar(props: TopCommandBarProps) {
  const titleMap: Record<WorkspaceId, string> = {
    welcome_hub: tr(props.locale, "navWelcome"),
    composer: tr(props.locale, "navComposer"),
    voucher_harvester: tr(props.locale, "navHarvester"),
    specimen_bench_3col: tr(props.locale, "navBench"),
    morphometrics_studio: tr(props.locale, "navMorphometrics"),
    ecology_studio: tr(props.locale, "navEcology"),
    genomics_studio: tr(props.locale, "navGenomics"),
    triage_maps: tr(props.locale, "navTriage"),
    publication_studio: tr(props.locale, "navPublication"),
    sidecar_studio: tr(props.locale, "navSidecar"),
  };

  const activeDls = props.downloads.filter((d) => d.status === "downloading" || d.status === "verifying");
  const dlPct = activeDls.length
    ? Math.round(activeDls.reduce((acc, d) => acc + d.pct, 0) / activeDls.length)
    : props.pipelineProgress.active
      ? props.pipelineProgress.pct
      : null;

  return (
    <header className="top-bar" role="banner">
      <div className="top-bar-left" style={{ display: "flex", alignItems: "center", gap: 10, minWidth: 0, flexWrap: "wrap" }}>
        <span style={{ fontWeight: 650, fontSize: 14.5, letterSpacing: "-0.015em", whiteSpace: "nowrap" }}>
          {titleMap[props.workspace]}
        </span>
        <span className="chip" style={{ pointerEvents: "none" }}>
          <span
            style={{
              width: 7,
              height: 7,
              borderRadius: 99,
              background: props.backendHealthy ? "var(--stream-pass)" : "var(--stream-conflict)",
            }}
          />
          <span data-testid="backend-status-pill">
            {props.backendHealthy ? tr(props.locale, "statusReady") : tr(props.locale, "statusOffline")}
          </span>
        </span>
        {props.acceleratorBadge && (
          <button
            type="button"
            className="chip"
            data-testid="topbar-accelerator-pill"
            title="Open Vision Accelerator & Compute Settings"
            style={{
              cursor: "pointer",
              borderColor: props.gpuAccelerated ? "rgba(0,158,115,0.45)" : "var(--border-subtle)",
              color: props.gpuAccelerated ? "var(--stream-pass)" : "var(--text-secondary)",
            }}
            onClick={props.onOpenComputeSettings || props.onOpenSettings}
          >
            {props.gpuAccelerated ? <Zap size={12} /> : <Cpu size={12} />}
            <span>{props.acceleratorBadge}</span>
          </button>
        )}
        <StudySwitcherPopover
          isLiveStudy={Boolean(props.isLiveStudy)}
          isSandboxStudy={Boolean(props.isSandboxStudy)}
          sandboxTitle={props.sandboxTitle}
          activeStudyId={props.activeStudyId}
          activeStudyName={props.activeStudyName}
          activeGenus={props.activeGenus}
          lastLiveStudy={props.lastLiveStudy}
          recentStudies={props.recentStudies || []}
          onSelectStudy={props.onSelectStudy}
          onResetSandbox={props.onResetSandbox}
          onExitSandbox={props.onExitSandbox}
          onOpenNewStudy={props.onOpenNewStudy}
          onSaveProject={props.onSaveProject}
          onExportPmproj={props.onExportPmproj}
          onImportPmproj={props.onImportPmproj}
          onImportRocrate={props.onImportRocrate}
        />
        {props.isLiveStudy && props.onSaveProject && (
          <button
            type="button"
            className="btn"
            data-testid="topbar-save-project-btn"
            disabled={props.savingProject}
            title={props.lastSavedAt ? `Save Project (${formatShortcut("Mod+S")}) • Last saved ${props.lastSavedAt}` : `Save Project (${formatShortcut("Mod+S")})`}
            style={{ padding: "4px 9px", fontSize: 12 }}
            onClick={() => void props.onSaveProject?.()}
          >
            <Save size={13} /> {props.savingProject ? "Saving..." : "Save"}
          </button>
        )}
      </div>

      <button
        type="button"
        className="search-trigger"
        data-testid="open-command-palette-btn"
        onClick={props.onOpenPalette}
      >
        <span className="search-trigger-label">
          <Search size={14} aria-hidden="true" style={{ flexShrink: 0 }} />
          <span className="search-trigger-text">{tr(props.locale, "searchPlaceholder")}</span>
        </span>
        <span className="mono-num search-trigger-kbd" style={{ fontSize: 11, opacity: 0.75 }}>{formatShortcut("Mod+K")}</span>
      </button>

      <div className="top-bar-right" style={{ display: "flex", alignItems: "center", gap: 8, flexShrink: 0 }}>
        {(props.updateAvailable || props.updateStatus?.state === "ready_to_restart" || props.updateStatus?.shell_outdated) && (
          <button
            type="button"
            className="btn btn-primary"
            data-testid="update-available-pill"
            aria-label={
              props.updateStatus?.shell_outdated && !props.updateAvailable
                ? `Upgrade Plantmatics desktop shell to v${props.updateStatus.native_shell_update?.target_version || props.updateStatus.current_version}`
                : `Plantmatics update v${props.updateStatus?.latest_version || ""} available`
            }
            onClick={props.onOpenUpdates || props.onOpenSettings}
            style={{ padding: "5px 11px", gap: 6, fontSize: 12 }}
          >
            <ArrowDownCircle size={14} />
            {props.updateStatus?.pending_restart
              ? `Restart for v${props.updateStatus.latest_version}`
              : props.updateAvailable
                ? `Update v${props.updateStatus?.latest_version || ""}`
                : `Upgrade Shell v${props.updateStatus?.native_shell_update?.target_version || props.updateStatus?.current_version || ""}`}
          </button>
        )}
        {props.onStartScreenTour && (
          <button
            type="button"
            className="btn btn-ghost"
            data-testid="topbar-tour-screen-btn"
            aria-label="Tour This Screen"
            title="Launch interactive pop-up tour explaining every component on this screen"
            onClick={props.onStartScreenTour}
            style={{ padding: "5px 10px", gap: 6, fontSize: 12 }}
          >
            <Compass size={14} color="var(--accent-botanical)" />
            <span>Tour Screen</span>
          </button>
        )}
        <button
          type="button"
          className="btn"
          data-testid="open-downloads-btn"
          aria-label="Open Downloads and Activity Center"
          onClick={props.onOpenDownloads}
          style={{ padding: "6px 11px", gap: 8 }}
        >
          <DownloadCloud size={15} color={dlPct !== null ? "var(--accent-botanical)" : undefined} />
          {dlPct !== null ? (
            <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
              <span className="progress-track" style={{ width: 54, height: 6 }}>
                <span className="progress-fill active" style={{ display: "block", width: `${dlPct}%` }} />
              </span>
              <span className="mono-num" style={{ fontSize: 11.5 }}>{dlPct}%</span>
            </span>
          ) : (
            <span style={{ fontSize: 12.5 }}>{tr(props.locale, "activityLabel")}</span>
          )}
        </button>

        {props.onOpenAuthGate && props.onLockSwitchUser && (
          <UserProfileMenuPopover
            activeUser={props.activeUser || null}
            hasUsers={Boolean(props.hasUsers)}
            isLiveStudy={Boolean(props.isLiveStudy)}
            savingProject={props.savingProject}
            lastSavedAt={props.lastSavedAt}
            onSaveProject={props.onSaveProject}
            onExportPmproj={props.onExportPmproj}
            onOpenProfileSettings={props.onOpenProfileSettings || props.onOpenSettings}
            onOpenAuthGate={props.onOpenAuthGate}
            onLockSwitchUser={props.onLockSwitchUser}
          />
        )}
        <button
          type="button"
          className="icon-btn"
          data-testid="open-settings-btn"
          aria-label="Open Settings"
          title={props.updateAvailable ? "Settings (Update Available)" : "Settings"}
          style={{ position: "relative" }}
          onClick={props.onOpenSettings}
        >
          <Settings size={16} aria-hidden="true" />
          {props.updateAvailable && (
            <span
              data-testid="settings-update-dot"
              style={{
                position: "absolute",
                top: 5,
                right: 5,
                width: 7,
                height: 7,
                borderRadius: 99,
                background: "var(--accent-botanical)",
                boxShadow: "0 0 0 2px var(--bg-panel)",
              }}
            />
          )}
        </button>
      </div>
    </header>
  );
}
