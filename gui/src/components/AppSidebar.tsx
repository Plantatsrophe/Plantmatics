import {
  BookOpen,
  CloudDownload,
  Cpu,
  Dna,
  DownloadCloud,
  Globe2,
  Keyboard,
  Layers,
  Map as MapIcon,
  Microscope,
  PanelLeftClose,
  PanelLeftOpen,
  Ruler,
  Settings,
  Sparkles,
} from "lucide-react";
import { tr } from "../i18n/translations";
import type { DownloadAsset, LocaleCode, WorkspaceId } from "../types/plantmatics";
import { formatBauplanLabel, formatShortcut } from "../utils/formatters";

interface AppSidebarProps {
  workspace: WorkspaceId;
  locale: LocaleCode;
  activeGenus: string;
  activeBauplan: string;
  activeStudyName?: string;
  misidCount: number;
  sessionErrorCount?: number;
  labReadiness?: { morph?: boolean; eco?: boolean; geno?: boolean; harvest?: boolean };
  downloads: DownloadAsset[];
  collapsed: boolean;
  onToggleCollapse: () => void;
  onSelectWorkspace: (ws: WorkspaceId) => void;
  onOpenDownloads: () => void;
  onOpenSettings: () => void;
  onOpenShortcuts: () => void;
}

export function AppSidebar(props: AppSidebarProps) {
  const activeDls = props.downloads.filter((d) => d.status === "downloading" || d.status === "verifying");
  const avgPct = activeDls.length
    ? Math.round(activeDls.reduce((acc, d) => acc + d.pct, 0) / activeDls.length)
    : 0;

  const sections: Array<{
    heading: string;
    items: Array<{ id: WorkspaceId; label: string; icon: typeof Sparkles; badge?: number; ready?: boolean }>;
  }> = [
    {
      heading: tr(props.locale, "secOverview"),
      items: [{ id: "welcome_hub", label: tr(props.locale, "navWelcome"), icon: Sparkles }],
    },
    {
      heading: tr(props.locale, "secIntake"),
      items: [
        { id: "voucher_harvester", label: tr(props.locale, "navHarvester"), icon: CloudDownload, ready: props.labReadiness?.harvest },
        { id: "specimen_bench_3col", label: tr(props.locale, "navBench"), icon: Microscope, badge: props.misidCount },
      ],
    },
    {
      heading: tr(props.locale, "secLabs"),
      items: [
        { id: "morphometrics_studio", label: tr(props.locale, "navMorphometrics"), icon: Ruler, ready: props.labReadiness?.morph },
        { id: "ecology_studio", label: tr(props.locale, "navEcology"), icon: Globe2, ready: props.labReadiness?.eco },
        { id: "genomics_studio", label: tr(props.locale, "navGenomics"), icon: Dna, ready: props.labReadiness?.geno },
      ],
    },
    {
      heading: tr(props.locale, "secRunDelimit"),
      items: [
        { id: "composer", label: tr(props.locale, "navComposer"), icon: Layers },
        { id: "triage_maps", label: tr(props.locale, "navTriage"), icon: MapIcon },
      ],
    },
    {
      heading: tr(props.locale, "secPublishExtend"),
      items: [
        { id: "publication_studio", label: tr(props.locale, "navPublication"), icon: BookOpen },
        { id: "sidecar_studio", label: tr(props.locale, "navSidecar"), icon: Cpu },
      ],
    },
  ];

  return (
    <aside className="app-sidebar" aria-label="Workspace Presets">
      <div className="sidebar-brand" style={{ justifyContent: props.collapsed ? "center" : "space-between", width: "100%" }}>
        <div style={{ display: "flex", alignItems: "center", gap: 10, minWidth: 0 }}>
          <div className="brand-mark" title={props.collapsed ? `Plantmatics • ${props.activeGenus}` : undefined}>
            <img src="/plantmatics-logo.png" alt="Plantmatics" className="brand-mark-img" />
          </div>
          {!props.collapsed && (
            <div className="sidebar-brand-text" style={{ minWidth: 0 }}>
              <div style={{ fontWeight: 700, fontSize: 14.5, letterSpacing: "-0.02em" }}>Plantmatics</div>
              <div className="muted" style={{ fontSize: 11, whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis" }}>
                <span className="taxon-serif" data-testid="active-genus-badge">{props.activeGenus}</span> •{" "}
                {props.activeStudyName || formatBauplanLabel(props.activeBauplan)}
              </div>
            </div>
          )}
        </div>
        {!props.collapsed && (
          <button
            type="button"
            className="icon-btn sidebar-collapse-desktop"
            style={{ width: 26, height: 26, borderRadius: 7 }}
            data-testid="sidebar-collapse-btn"
            aria-label="Collapse sidebar"
            title={`Collapse Sidebar (${formatShortcut("Mod+B")})`}
            onClick={props.onToggleCollapse}
          >
            <PanelLeftClose size={14} />
          </button>
        )}
      </div>

      {props.collapsed && (
        <button
          type="button"
          className="icon-btn"
          style={{ width: 32, height: 32 }}
          data-testid="sidebar-collapse-btn"
          aria-label="Expand sidebar"
          title={`Expand Sidebar (${formatShortcut("Mod+B")})`}
          onClick={props.onToggleCollapse}
        >
          <PanelLeftOpen size={15} />
        </button>
      )}

      <nav style={{ display: "flex", flexDirection: "column", gap: 14, flex: 1, width: "100%" }} aria-label="Primary Navigation">
        {sections.map((sec) => (
          <div key={sec.heading}>
            {!props.collapsed && <div className="sidebar-section-label">{sec.heading}</div>}
            <div className="sidebar-nav">
              {sec.items.map((item) => {
                const Icon = item.icon;
                const active = props.workspace === item.id;
                return (
                  <button
                    key={item.id}
                    type="button"
                    data-testid={`nav-${item.id}`}
                    className={`sidebar-item ${active ? "active" : ""}`}
                    aria-current={active ? "page" : undefined}
                    title={props.collapsed ? item.label : undefined}
                    onClick={() => props.onSelectWorkspace(item.id)}
                  >
                    <Icon size={16} aria-hidden="true" />
                    {!props.collapsed && <span>{item.label}</span>}
                    {!props.collapsed && item.badge !== undefined && item.badge > 0 && (
                      <span
                        className="attention-badge mono-num"
                        data-testid="sidebar-misid-badge"
                        title={`${item.badge} specimen(s) flagged for review`}
                      >
                        {item.badge}
                      </span>
                    )}
                    {!props.collapsed && !item.badge && item.ready && (
                      <span
                        aria-label="Configured"
                        title="Data configured"
                        style={{ marginLeft: "auto", width: 7, height: 7, borderRadius: 99, background: "var(--stream-pass)" }}
                      />
                    )}
                  </button>
                );
              })}
            </div>
          </div>
        ))}
      </nav>

      <div className="sidebar-footer" style={{ width: "100%" }}>
        <button
          type="button"
          className="sidebar-item"
          data-testid="sidebar-downloads-btn"
          title={props.collapsed ? "Downloads & Activity" : undefined}
          onClick={props.onOpenDownloads}
        >
          <DownloadCloud size={16} color={activeDls.length ? "var(--accent-botanical)" : undefined} />
          {!props.collapsed && (
            <div style={{ flex: 1, minWidth: 0 }}>
              <div style={{ display: "flex", justifyContent: "space-between", fontSize: 12.5 }}>
                <span>{tr(props.locale, "navDownloads")}</span>
                {activeDls.length > 0 && <span className="mono-num" style={{ color: "var(--accent-botanical)" }}>{avgPct}%</span>}
              </div>
              {activeDls.length > 0 && (
                <div className="progress-track" style={{ height: 4, marginTop: 4 }}>
                  <div className="progress-fill active" style={{ width: `${avgPct}%` }} />
                </div>
              )}
            </div>
          )}
        </button>

        <button
          type="button"
          className="sidebar-item"
          data-testid="sidebar-shortcuts-btn"
          title="Help, Error Codes & Bug Report (?)"
          onClick={props.onOpenShortcuts}
        >
          <Keyboard size={16} aria-hidden="true" />
          {!props.collapsed && <span>{tr(props.locale, "navHelpBugs")}</span>}
          {!props.collapsed && (props.sessionErrorCount || 0) > 0 && (
            <span className="attention-badge mono-num" title={`${props.sessionErrorCount} session error(s)`}>
              {props.sessionErrorCount}
            </span>
          )}
          {!props.collapsed && !(props.sessionErrorCount || 0) && <span className="kbd-pill" style={{ marginLeft: "auto" }}>?</span>}
        </button>

        <button
          type="button"
          className="sidebar-item"
          data-testid="sidebar-settings-btn"
          title={props.collapsed ? "Settings" : undefined}
          onClick={props.onOpenSettings}
        >
          <Settings size={16} aria-hidden="true" />
          {!props.collapsed && <span>{tr(props.locale, "navSettings")}</span>}
        </button>
      </div>
    </aside>
  );
}
