import { useEffect, useState } from "react";
import {
  Cpu,
  Globe,
  Link2,
  Lock,
  PackagePlus,
  Palette,
  RefreshCw,
  ShieldAlert,
  ShieldCheck,
  Sliders,
  UserCheck,
  X,
} from "lucide-react";
import { apiClient } from "../api/client";
import { SettingsUpdatesTab } from "./SettingsUpdatesTab";
import type {
  AppUpdateStatus,
  AuthorityRosterEntry,
  BauplanProfile,
  CuratorProfile,
  LocaleCode,
  SettingsTabId,
  ThemeMode,
} from "../types/plantmatics";

interface SettingsModalProps {
  open: boolean;
  initialTab: SettingsTabId;
  theme: ThemeMode;
  locale: LocaleCode;
  bauplans: BauplanProfile[];
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  curator: CuratorProfile;
  customAlpha: string;
  benchCsv: string;
  updateStatus: AppUpdateStatus | null;
  onClose: () => void;
  onChangeTheme: (m: ThemeMode) => void;
  onChangeLocale: (l: LocaleCode) => void;
  onChangeProject: (genus: string, bauplanId: string, evoMode: string) => void;
  onChangeCurator: (c: CuratorProfile) => void;
  onChangeCustomAlpha: (val: string) => void;
  onChangeBenchCsv: (val: string) => void;
  onUpdateStatusChange: (next: AppUpdateStatus) => void;
  onTestLeakageGuardrail: () => Promise<string>;
  onOpenInstallWizard: () => void;
  onConnectionTested: (ok: boolean) => void;
  onToast: (msg: string) => void;
}

const EVO_MODES = [
  { id: "auto", label: "Auto (Resolve from Bauplan & Ploidy)" },
  { id: "bifurcating_sexual_msc", label: "Bifurcating Sexual MSC" },
  { id: "allopolyploid_subgenome_reticulation", label: "Allopolyploid Subgenome Reticulation" },
  { id: "apomictic_clonal_microspecies", label: "Apomictic / Agamospermous Microspecies" },
  { id: "homoploid_syngameon", label: "Homoploid Syngameon (Quercus / Salix)" },
];

export function SettingsModal(props: SettingsModalProps) {
  const [tab, setTab] = useState<SettingsTabId>(props.initialTab);
  const [genus, setGenus] = useState(props.activeGenus);
  const [bauplanId, setBauplanId] = useState(props.activeBauplanId);
  const [evoMode, setEvoMode] = useState(props.activeEvoMode);
  const [ipniText, setIpniText] = useState("Trock, Barkley, Weakley");
  const [roster, setRoster] = useState<AuthorityRosterEntry[]>([]);
  const [analysisTier, setAnalysisTier] = useState<"preset" | "guided" | "expert">("preset");
  const [leakageNotice, setLeakageNotice] = useState("");
  const [sshUrl, setSshUrl] = useState(apiClient.getConnection().baseUrl || "");
  const [sshToken, setSshToken] = useState(apiClient.getConnection().apiToken || "");
  const [connStatus, setConnStatus] = useState("");

  useEffect(() => {
    if (props.open) {
      setTab(props.initialTab);
    }
  }, [props.open, props.initialTab]);

  if (!props.open) return null;

  async function runBootstrap() {
    const res = await apiClient.bootstrapAuthority({
      target_genus: genus,
      active_investigator: props.curator.curatorName,
      active_investigator_orcid: props.curator.curatorOrcid,
      ipni_authors: ipniText.split(",").map((s) => s.trim()).filter(Boolean),
      determiner_counts: { [props.curator.curatorName]: 18, "A. Weakley": 24, "D. Trock": 32 },
      offline: true,
    });
    setRoster(res.entries);
    props.onToast(`Bootstrapped ${res.entries.length} specialist tiers for ${res.target_genus}.`);
  }

  async function verifyConnection() {
    apiClient.setConnection({ baseUrl: sshUrl.trim(), apiToken: sshToken.trim() || undefined });
    try {
      const res = await apiClient.health();
      setConnStatus(`Connected cleanly (v${res.version})`);
      props.onConnectionTested(true);
      props.onToast("Verified compute backend connection.");
    } catch (err) {
      setConnStatus(err instanceof Error ? err.message : String(err));
      props.onConnectionTested(false);
    }
  }

  const tabs: Array<{ id: SettingsTabId; label: string; icon: typeof Palette; hasBadge?: boolean }> = [
    { id: "appearance", label: "Appearance & Language", icon: Palette },
    { id: "project", label: "Project & Authority", icon: UserCheck },
    { id: "analysis", label: "Analysis & Guardrails", icon: Sliders },
    { id: "curator", label: "Curator & Vault", icon: Lock },
    { id: "compute", label: "Compute & HPC", icon: Cpu },
    { id: "updates", label: "Updates", icon: RefreshCw, hasBadge: Boolean(props.updateStatus?.update_available) },
  ];

  return (
    <div
      className="modal-backdrop"
      role="dialog"
      aria-modal="true"
      aria-label="Plantmatics Settings"
      data-testid="settings-modal"
      onClick={props.onClose}
    >
      <div className="modal-card" onClick={(e) => e.stopPropagation()}>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", marginBottom: 16 }}>
          <div>
            <h2 style={{ margin: 0, fontSize: 17, fontWeight: 700, letterSpacing: "-0.015em" }}>Settings</h2>
            <div className="muted" style={{ fontSize: 12 }}>All appearance, clade, scientific guardrail, curator, and compute preferences</div>
          </div>
          <button type="button" className="icon-btn" data-testid="close-settings-btn" aria-label="Close Settings" onClick={props.onClose}>
            <X size={16} />
          </button>
        </div>

        <div className="settings-grid">
          <div style={{ display: "flex", flexDirection: "column", gap: 4, borderRight: "1px solid var(--border-subtle)", paddingRight: 12 }}>
            {tabs.map((t) => {
              const Icon = t.icon;
              return (
                <button
                  key={t.id}
                  type="button"
                  data-testid={`settings-tab-${t.id}`}
                  className={`sidebar-item ${tab === t.id ? "active" : ""}`}
                  onClick={() => setTab(t.id)}
                >
                  <Icon size={15} />
                  <span>{t.label}</span>
                  {t.hasBadge && (
                    <span
                      style={{
                        width: 7,
                        height: 7,
                        borderRadius: 99,
                        background: "var(--accent-botanical)",
                        marginLeft: "auto",
                      }}
                    />
                  )}
                </button>
              );
            })}
          </div>

          <div style={{ display: "flex", flexDirection: "column", gap: 14 }}>
            {tab === "appearance" && (
              <>
                <div>
                  <strong style={{ display: "block", marginBottom: 8 }}>Studio Surface Theme</strong>
                  <div className="grid-3" style={{ gap: 10 }}>
                    {[
                      { id: "dark-hybrid", title: "Dark + Paper Hybrid", desc: "Matte dark lightbox with warm #F7F4EE keys & protologues" },
                      { id: "dark-full", title: "Full Dark Studio", desc: "Uniform dark microscopy surfaces throughout" },
                      { id: "light-archival", title: "Light Archival", desc: "Bright daylight chrome with dark specimen lightbox" },
                    ].map((opt) => (
                      <button
                        key={opt.id}
                        type="button"
                        data-testid={`theme-card-${opt.id}`}
                        className="panel-card"
                        style={{
                          padding: 12,
                          textAlign: "left",
                          cursor: "pointer",
                          boxShadow: "none",
                          borderColor: props.theme === opt.id ? "var(--accent-botanical)" : "var(--border-subtle)",
                          background: props.theme === opt.id ? "var(--accent-soft)" : "var(--bg-canvas)",
                        }}
                        onClick={() => props.onChangeTheme(opt.id as ThemeMode)}
                      >
                        <div style={{ fontWeight: 600, fontSize: 13 }}>{opt.title}</div>
                        <div className="muted" style={{ fontSize: 11.5, marginTop: 4 }}>{opt.desc}</div>
                      </button>
                    ))}
                  </div>
                </div>

                <label style={{ display: "grid", gap: 6, maxWidth: 280 }}>
                  <span style={{ display: "inline-flex", alignItems: "center", gap: 6, fontWeight: 600 }}>
                    <Globe size={14} /> Interface Language
                  </span>
                  <select
                    className="select-ctrl"
                    data-testid="locale-selector"
                    value={props.locale}
                    onChange={(e) => props.onChangeLocale(e.target.value as LocaleCode)}
                  >
                    <option value="en">English (EN)</option>
                    <option value="es">Español (ES)</option>
                    <option value="pt">Português (PT)</option>
                    <option value="fr">Français (FR)</option>
                  </select>
                </label>
              </>
            )}

            {tab === "project" && (
              <>
                <div className="grid-2" style={{ gap: 10 }}>
                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted">Target Vascular Genus</span>
                    <input className="input-ctrl taxon-serif" data-testid="wizard-genus-input" value={genus} onChange={(e) => setGenus(e.target.value)} />
                  </label>
                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted">Bauplan Profile</span>
                    <select className="select-ctrl" value={bauplanId} onChange={(e) => setBauplanId(e.target.value)}>
                      <option value="auto">Auto-detect from Genus</option>
                      {props.bauplans.map((b) => (
                        <option key={b.bauplan_id} value={b.bauplan_id}>{b.display_name}</option>
                      ))}
                    </select>
                  </label>
                </div>

                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Evolutionary Delimitation Mode</span>
                  <select className="select-ctrl" value={evoMode} onChange={(e) => setEvoMode(e.target.value)}>
                    {EVO_MODES.map((m) => <option key={m.id} value={m.id}>{m.label}</option>)}
                  </select>
                </label>

                <div style={{ display: "flex", gap: 8 }}>
                  <input className="input-ctrl" style={{ flex: 1 }} value={ipniText} onChange={(e) => setIpniText(e.target.value)} placeholder="IPNI monographer surnames" />
                  <button type="button" className="btn" data-testid="wizard-bootstrap-btn" onClick={() => void runBootstrap()}>
                    <ShieldCheck size={14} /> Bootstrap Authorities
                  </button>
                  <button
                    type="button"
                    className="btn btn-primary"
                    onClick={() => {
                      props.onChangeProject(genus.trim() || "Packera", bauplanId, evoMode);
                      props.onToast(`Updated study scope to ${genus}.`);
                    }}
                  >
                    Apply Scope
                  </button>
                </div>

                {roster.length > 0 && (
                  <table className="data-table" data-testid="authority-roster-table">
                    <thead>
                      <tr><th>Specialist</th><th>Tier</th><th>Weight</th></tr>
                    </thead>
                    <tbody>
                      {roster.map((e) => (
                        <tr key={e.surname}>
                          <td>{e.display_name}</td>
                          <td>{e.tier}</td>
                          <td className="mono-num">{e.prior_weight.toFixed(2)}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                )}
              </>
            )}

            {tab === "analysis" && (
              <>
                <div style={{ display: "flex", gap: 6 }}>
                  {(["preset", "guided", "expert"] as const).map((tier) => (
                    <button
                      key={tier}
                      type="button"
                      data-testid={`drawer-tier-${tier}`}
                      className={`chip ${analysisTier === tier ? "active" : ""}`}
                      onClick={() => setAnalysisTier(tier)}
                    >
                      {tier.toUpperCase()}
                    </button>
                  ))}
                </div>

                {analysisTier === "preset" && (
                  <p className="muted" style={{ margin: 0 }}>
                    Monograph Defaults: Out-of-fold spatial block cross-validation, Nunes-Pearson ecological nulls, and bauplan-matched soil depth integration remain active.
                  </p>
                )}

                {analysisTier === "guided" && (
                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted">Optional Layer C Bench-Anatomy CSV</span>
                    <input className="input-ctrl" placeholder="Select or enter bench measurements CSV" value={props.benchCsv} onChange={(e) => props.onChangeBenchCsv(e.target.value)} />
                  </label>
                )}

                {analysisTier === "expert" && (
                  <div style={{ display: "grid", gap: 10 }}>
                    <label style={{ display: "grid", gap: 4 }}>
                      <span className="muted">Custom Alpha Threshold (stamps Exploratory Custom-Threshold badge)</span>
                      <input
                        className="input-ctrl mono-num"
                        data-testid="expert-alpha-input"
                        placeholder="Default 0.05 (e.g. 0.01)"
                        value={props.customAlpha}
                        onChange={(e) => props.onChangeCustomAlpha(e.target.value)}
                      />
                    </label>
                    <button
                      type="button"
                      className="btn btn-warn"
                      data-testid="test-leakage-guardrail-btn"
                      onClick={async () => setLeakageNotice(await props.onTestLeakageGuardrail())}
                    >
                      <ShieldAlert size={14} /> Test Anti-Leakage Lock (Attempt Disable OOF-CV)
                    </button>
                    {leakageNotice && (
                      <div className="guardrail-banner err" role="alert" data-testid="settings-guardrail-error" style={{ marginBottom: 0 }}>
                        {leakageNotice}
                      </div>
                    )}
                  </div>
                )}
              </>
            )}

            {tab === "curator" && (
              <div style={{ display: "grid", gap: 10 }}>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Curator Full Name (stamped onto determinations & annotation slips)</span>
                  <input
                    className="input-ctrl"
                    value={props.curator.curatorName}
                    onChange={(e) => props.onChangeCurator({ ...props.curator, curatorName: e.target.value })}
                  />
                </label>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Curator ORCID iD</span>
                  <input
                    className="input-ctrl mono-num"
                    value={props.curator.curatorOrcid}
                    onChange={(e) => props.onChangeCurator({ ...props.curator, curatorOrcid: e.target.value })}
                  />
                </label>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">IUCN Conservation Locality Vault Passphrase (AES-256-GCM)</span>
                  <input
                    className="input-ctrl"
                    type="password"
                    value={props.curator.vaultPassphrase}
                    onChange={(e) => props.onChangeCurator({ ...props.curator, vaultPassphrase: e.target.value })}
                  />
                </label>
              </div>
            )}

            {tab === "compute" && (
              <div style={{ display: "grid", gap: 10 }}>
                <div className="muted" style={{ fontSize: 12.5 }}>
                  Run locally on this workstation or attach seamlessly over a forwarded SSH tunnel to a university HPC cluster.
                </div>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Compute Engine URL (leave blank for built-in local engine)</span>
                  <input className="input-ctrl" placeholder="http://127.0.0.1:8765" value={sshUrl} onChange={(e) => setSshUrl(e.target.value)} />
                </label>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Session Bearer Token (optional for remote HPC)</span>
                  <input className="input-ctrl" type="password" value={sshToken} onChange={(e) => setSshToken(e.target.value)} />
                </label>
                <div style={{ display: "flex", alignItems: "center", gap: 10, flexWrap: "wrap" }}>
                  <button type="button" className="btn btn-primary" onClick={() => void verifyConnection()}>
                    <Link2 size={14} /> Verify Compute Connection
                  </button>
                  <button
                    type="button"
                    className="btn"
                    data-testid="settings-open-wizard-btn"
                    onClick={() => {
                      props.onClose();
                      props.onOpenInstallWizard();
                    }}
                  >
                    <PackagePlus size={14} /> Re-run Model & Data Pack Installer
                  </button>
                  {connStatus && <span className="muted">{connStatus}</span>}
                </div>
              </div>
            )}

            {tab === "updates" && (
              <SettingsUpdatesTab
                status={props.updateStatus}
                onStatusChange={props.onUpdateStatusChange}
                onToast={props.onToast}
              />
            )}
          </div>
        </div>
      </div>
    </div>
  );
}
