import {
  BookOpen,
  Compass,
  Cpu,
  Globe,
  Layers,
  Map as MapIcon,
  Microscope,
  Search,
  Sparkles,
  Sun,
  Terminal,
  Wand2,
} from "lucide-react";
import { tr } from "../i18n/translations";
import type { LocaleCode, ThemeMode, WorkspaceId } from "../types/plantmatics";

interface TopCommandBarProps {
  workspace: WorkspaceId;
  onSelectWorkspace: (ws: WorkspaceId) => void;
  theme: ThemeMode;
  onChangeTheme: (mode: ThemeMode) => void;
  locale: LocaleCode;
  onChangeLocale: (loc: LocaleCode) => void;
  activeGenus: string;
  activeBauplan: string;
  backendHealthy: boolean;
  showLogs: boolean;
  onToggleLogs: () => void;
  onOpenPalette: () => void;
}

export function TopCommandBar(props: TopCommandBarProps) {
  const tabs: Array<{ id: WorkspaceId; label: string; icon: typeof Sparkles }> = [
    { id: "welcome_hub", label: tr(props.locale, "navWelcome"), icon: Sparkles },
    { id: "project_wizard", label: tr(props.locale, "navWizard"), icon: Wand2 },
    { id: "composer", label: tr(props.locale, "navComposer"), icon: Layers },
    { id: "specimen_bench_3col", label: tr(props.locale, "navBench"), icon: Microscope },
    { id: "triage_maps", label: tr(props.locale, "navTriage"), icon: MapIcon },
    { id: "publication_studio", label: tr(props.locale, "navPublication"), icon: BookOpen },
    { id: "sidecar_studio", label: tr(props.locale, "navSidecar"), icon: Cpu },
  ];

  return (
    <header className="top-bar" role="banner">
      <div className="brand-cluster">
        <Compass size={18} color="var(--accent-botanical)" aria-hidden="true" />
        <span>{tr(props.locale, "appTitle")}</span>
        <span className="brand-badge taxon-serif" data-testid="active-genus-badge">
          {props.activeGenus}
        </span>
        <span className="muted mono-num" style={{ fontSize: 11 }}>
          {props.activeBauplan}
        </span>
      </div>

      <nav className="nav-tabs" aria-label="Workspace Presets">
        {tabs.map((tab) => {
          const Icon = tab.icon;
          const active = props.workspace === tab.id;
          return (
            <button
              key={tab.id}
              type="button"
              data-testid={`nav-${tab.id}`}
              className={`nav-tab ${active ? "active" : ""}`}
              aria-current={active ? "page" : undefined}
              onClick={() => props.onSelectWorkspace(tab.id)}
            >
              <Icon size={14} aria-hidden="true" />
              {tab.label}
            </button>
          );
        })}
      </nav>

      <div className="top-actions">
        <button
          type="button"
          className="btn"
          data-testid="open-command-palette-btn"
          title={tr(props.locale, "commandPalette")}
          onClick={props.onOpenPalette}
        >
          <Search size={13} aria-hidden="true" />
          <span className="mono-num">Ctrl+K</span>
        </button>

        <label aria-label="Language selector" style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
          <Globe size={13} color="var(--text-muted)" aria-hidden="true" />
          <select
            className="select-ctrl"
            data-testid="locale-selector"
            value={props.locale}
            onChange={(e) => props.onChangeLocale(e.target.value as LocaleCode)}
          >
            <option value="en">EN</option>
            <option value="es">ES</option>
            <option value="pt">PT</option>
            <option value="fr">FR</option>
          </select>
        </label>

        <label aria-label="Color theme mode" style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
          <Sun size={13} color="var(--text-muted)" aria-hidden="true" />
          <select
            className="select-ctrl"
            data-testid="theme-selector"
            value={props.theme}
            onChange={(e) => props.onChangeTheme(e.target.value as ThemeMode)}
          >
            <option value="dark-hybrid">{tr(props.locale, "themeDarkHybrid")}</option>
            <option value="dark-full">{tr(props.locale, "themeDarkFull")}</option>
            <option value="light-archival">{tr(props.locale, "themeLight")}</option>
          </select>
        </label>

        <button
          type="button"
          className={`btn ${props.showLogs ? "btn-primary" : ""}`}
          data-testid="toggle-logs-btn"
          aria-label="Toggle live pipeline log drawer"
          onClick={props.onToggleLogs}
        >
          <Terminal size={13} aria-hidden="true" />
        </button>

        <span
          className="mono-num"
          data-testid="backend-status-pill"
          style={{
            fontSize: 11,
            padding: "3px 7px",
            borderRadius: 999,
            background: props.backendHealthy ? "rgba(0,158,115,0.18)" : "rgba(213,94,0,0.2)",
            color: props.backendHealthy ? "var(--stream-pass)" : "var(--stream-conflict)",
          }}
        >
          {props.backendHealthy ? "API LIVE" : "OFFLINE"}
        </span>
      </div>
    </header>
  );
}
