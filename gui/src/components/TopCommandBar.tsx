import { ArrowDownCircle, DownloadCloud, Search, Settings } from "lucide-react";
import { tr } from "../i18n/translations";
import type { AppUpdateStatus, DownloadAsset, LocaleCode, PipelineProgressState, WorkspaceId } from "../types/plantmatics";

interface TopCommandBarProps {
  workspace: WorkspaceId;
  locale: LocaleCode;
  activeGenus: string;
  activeBauplan: string;
  isLiveStudy?: boolean;
  activeStudyName?: string;
  backendHealthy: boolean;
  updateAvailable: boolean;
  updateStatus?: AppUpdateStatus | null;
  downloads: DownloadAsset[];
  pipelineProgress: PipelineProgressState;
  onOpenPalette: () => void;
  onOpenDownloads: () => void;
  onOpenSettings: () => void;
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
      <div style={{ display: "flex", alignItems: "center", gap: 10, minWidth: 0 }}>
        <span style={{ fontWeight: 650, fontSize: 14.5, letterSpacing: "-0.015em" }}>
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
          <span data-testid="backend-status-pill">{props.backendHealthy ? "Ready" : "Offline"}</span>
        </span>
        <span
          className="chip"
          data-testid="study-mode-pill"
          style={{
            pointerEvents: "none",
            borderColor: props.isLiveStudy ? "rgba(0,158,115,0.45)" : "rgba(86,180,233,0.45)",
            color: props.isLiveStudy ? "var(--stream-pass)" : "var(--stream-info)",
          }}
        >
          {props.isLiveStudy ? `Live Study: ${props.activeStudyName || props.activeGenus}` : "Sandbox Tutorial Mode"}
        </span>
      </div>

      <button
        type="button"
        className="search-trigger"
        data-testid="open-command-palette-btn"
        onClick={props.onOpenPalette}
      >
        <span style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
          <Search size={14} aria-hidden="true" />
          Search workspaces, tutorials, tools...
        </span>
        <span className="mono-num" style={{ fontSize: 11, opacity: 0.75 }}>⌘K</span>
      </button>

      <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
        {(props.updateAvailable || props.updateStatus?.state === "ready_to_restart") && (
          <button
            type="button"
            className="btn btn-primary"
            data-testid="update-available-pill"
            aria-label={`Plantmatics update v${props.updateStatus?.latest_version || ""} available`}
            onClick={props.onOpenUpdates || props.onOpenSettings}
            style={{ padding: "5px 11px", gap: 6, fontSize: 12 }}
          >
            <ArrowDownCircle size={14} />
            {props.updateStatus?.pending_restart
              ? `Restart for v${props.updateStatus.latest_version}`
              : `Update v${props.updateStatus?.latest_version || ""}`}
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
            <span style={{ fontSize: 12.5 }}>Activity</span>
          )}
        </button>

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
