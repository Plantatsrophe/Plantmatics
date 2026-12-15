import { useEffect, useState } from "react";
import {
  Cpu,
  Globe,
  KeyRound,
  Lock,
  Palette,
  RefreshCw,
  ShieldAlert,
  ShieldCheck,
  Sliders,
  UserCheck,
  X,
} from "lucide-react";
import { apiClient } from "../api/client";
import {
  buildScopePayloadFromDraft,
  formatGeographicScopeBadge,
  formatTaxonScopeBadge,
  type ProjectScopeDraft,
  type StudyScopePayload,
} from "../utils/projectScope";
import { ModalShell } from "./ModalShell";
import { ProjectScopeFields } from "./ProjectScopeFields";
import { SettingsComputeTab } from "./SettingsComputeTab";
import { SettingsConnectionsTab } from "./SettingsConnectionsTab";
import { SettingsUpdatesTab } from "./SettingsUpdatesTab";
import type {
  AppUpdateStatus,
  AuthorityBootstrapResponse,
  AuthorityRosterEntry,
  BauplanProfile,
  CuratorProfile,
  LocaleCode,
  SandboxVoucher,
  SettingsTabId,
  ThemeMode,
} from "../types/plantmatics";

interface SettingsModalProps {
  open: boolean;
  initialTab: SettingsTabId;
  theme: ThemeMode;
  locale: LocaleCode;
  bauplans: BauplanProfile[];
  vouchers?: SandboxVoucher[];
  activeGenus: string;
  activeScope: ProjectScopeDraft;
  activeBauplanId: string;
  activeEvoMode: string;
  modalities?: string[];
  curator: CuratorProfile;
  customAlpha: string;
  benchCsv: string;
  updateStatus: AppUpdateStatus | null;
  onClose: () => void;
  onChangeTheme: (m: ThemeMode) => void;
  onChangeLocale: (l: LocaleCode) => void;
  onChangeProjectScope: (scope: StudyScopePayload, bauplanId: string, evoMode: string) => Promise<void> | void;
  onChangeCurator: (c: CuratorProfile) => void;
  onChangeCustomAlpha: (val: string) => void;
  onChangeBenchCsv: (val: string) => void;
  onUpdateStatusChange: (next: AppUpdateStatus) => void;
  onTestLeakageGuardrail: () => Promise<string>;
  onOpenInstallWizard: () => void;
  onConnectionTested: (ok: boolean) => void;
  onComputeSaved?: () => void;
  onToast: (msg: string, kind?: "success" | "error" | "info") => void;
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
  const [scopeDraft, setScopeDraft] = useState<ProjectScopeDraft>(props.activeScope);
  const [bauplanId, setBauplanId] = useState(props.activeBauplanId);
  const [evoMode, setEvoMode] = useState(props.activeEvoMode);
  const [ipniText, setIpniText] = useState("");
  const [offlineBootstrap, setOfflineBootstrap] = useState(false);
  const [bootstrapping, setBootstrapping] = useState(false);
  const [applyingScope, setApplyingScope] = useState(false);
  const [roster, setRoster] = useState<AuthorityRosterEntry[]>([]);
  const [bootstrapMeta, setBootstrapMeta] = useState<AuthorityBootstrapResponse | null>(null);
  const [analysisTier, setAnalysisTier] = useState<"preset" | "guided" | "expert">("preset");
  const [leakageNotice, setLeakageNotice] = useState("");

  const activeScopeKey = JSON.stringify(props.activeScope);

  useEffect(() => {
    if (props.open) {
      setTab(props.initialTab);
    }
  }, [props.open, props.initialTab]);

  useEffect(() => {
    if (props.open) {
      setScopeDraft(props.activeScope);
      setBauplanId(props.activeBauplanId);
      setEvoMode(props.activeEvoMode);
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [props.open, activeScopeKey, props.activeBauplanId, props.activeEvoMode]);

  const parsedScope = buildScopePayloadFromDraft(scopeDraft);
  const genus = parsedScope.target_genus;

  async function runBootstrap() {
    setBootstrapping(true);
    try {
      const counts: Record<string, number> = {};
      for (const v of props.vouchers || []) {
        const det = String((v as unknown as Record<string, unknown>).identifiedBy || "").trim();
        if (det && det.toLowerCase() !== "unknown") {
          counts[det] = (counts[det] || 0) + 1;
        }
      }
      const res = await apiClient.bootstrapAuthority({
        target_genus: genus.trim() || props.activeGenus,
        active_investigator: props.curator.curatorName,
        active_investigator_orcid: props.curator.curatorOrcid,
        ipni_authors: ipniText.split(",").map((s) => s.trim()).filter(Boolean),
        determiner_counts: counts,
        offline: offlineBootstrap,
        use_db_corpus: true,
      });
      setRoster(res.entries);
      setBootstrapMeta(res);
      const nGold = res.summary?.n_gold ?? res.entries.filter((e) => e.tier === "Tier_1_Gold").length;
      const nSilver = res.summary?.n_silver ?? res.entries.filter((e) => e.tier === "Tier_2_Silver").length;
      props.onToast(`Bootstrapped ${res.entries.length} specialists (${nGold} Gold, ${nSilver} Silver) for ${res.target_genus}.`);
    } catch (err) {
      props.onToast(`Authority bootstrap failed: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBootstrapping(false);
    }
  }

  async function applyScope() {
    const rawHigher = scopeDraft.targetHigherTaxon.trim();
    if (!rawHigher || !/^[A-Za-z][A-Za-z,\s.-]{1,120}$/.test(rawHigher)) {
      props.onToast("[PM-SCOPE-001] Enter a valid Latin genus or family name (letters only).");
      return;
    }
    setApplyingScope(true);
    try {
      const nextScope = buildScopePayloadFromDraft(scopeDraft);
      const plan = await apiClient.planComposer({
        target_genus: nextScope.target_genus,
        target_family: nextScope.target_family,
        bauplan_id: bauplanId,
        evolutionary_mode: evoMode,
        modalities: props.modalities,
      });
      await props.onChangeProjectScope(nextScope, bauplanId, evoMode);
      const txLbl = formatTaxonScopeBadge(nextScope.target_genus, nextScope.target_species, nextScope.target_family, nextScope.target_genera);
      const geoLbl = formatGeographicScopeBadge(nextScope.geographic_scope, nextScope.countries, nextScope.states_provinces, nextScope.tdwg_regions);
      props.onToast(
        `Applied study scope: ${txLbl} · ${geoLbl} (${plan.resolved_bauplan.display_name}, ${plan.resolved_evolutionary_mode.replace(/_/g, " ")}).`,
      );
    } catch (err) {
      props.onToast(`Failed to apply study scope: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setApplyingScope(false);
    }
  }

  const tabs: Array<{ id: SettingsTabId; label: string; icon: typeof Palette; hasBadge?: boolean }> = [
    { id: "appearance", label: "Appearance & Language", icon: Palette },
    { id: "project", label: "Project & Authority", icon: UserCheck },
    { id: "connections", label: "Portals & API Keys", icon: KeyRound },
    { id: "analysis", label: "Analysis & Guardrails", icon: Sliders },
    { id: "curator", label: "Curator & Vault", icon: Lock },
    { id: "compute", label: "Compute & HPC", icon: Cpu },
    { id: "updates", label: "Updates", icon: RefreshCw, hasBadge: Boolean(props.updateStatus?.update_available) },
  ];

  return (
    <ModalShell
      open={props.open}
      ariaLabel="Plantmatics Settings"
      testId="settings-modal"
      onClose={props.onClose}
    >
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
                    <option value="zh">中文 (ZH)</option>
                  </select>
                </label>
              </>
            )}

            {tab === "project" && (
              <>
                <ProjectScopeFields
                  value={scopeDraft}
                  onChange={setScopeDraft}
                  bauplanId={bauplanId}
                  onChangeBauplanId={setBauplanId}
                  bauplans={props.bauplans}
                  genusTestId="wizard-genus-input"
                />

                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Evolutionary Delimitation Mode</span>
                  <select className="select-ctrl" value={evoMode} onChange={(e) => setEvoMode(e.target.value)}>
                    {EVO_MODES.map((m) => <option key={m.id} value={m.id}>{m.label}</option>)}
                  </select>
                </label>

                <div style={{ display: "flex", gap: 8 }}>
                  <input className="input-ctrl" style={{ flex: 1 }} value={ipniText} onChange={(e) => setIpniText(e.target.value)} placeholder={`Optional extra IPNI authors for ${genus || "target genus"} (live IPNI + DB auto-queried)`} />
                  <button type="button" className="btn" data-testid="wizard-bootstrap-btn" disabled={bootstrapping} onClick={() => void runBootstrap()}>
                    <ShieldCheck size={14} /> {bootstrapping ? "Bootstrapping..." : "Bootstrap Authorities"}
                  </button>
                  <button
                    type="button"
                    className="btn btn-primary"
                    data-testid="wizard-apply-scope-btn"
                    disabled={applyingScope}
                    onClick={() => void applyScope()}
                  >
                    {applyingScope ? "Applying..." : "Apply Scope"}
                  </button>
                </div>

                <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 12, cursor: "pointer" }} className="muted">
                  <input type="checkbox" checked={offlineBootstrap} onChange={(e) => setOfflineBootstrap(e.target.checked)} />
                  <span>Offline only (skip live IPNI &amp; Bionomia lookups; use local SQLite corpus + backbone)</span>
                </label>

                {bootstrapMeta?.summary && (
                  <div className="muted" style={{ fontSize: 11.5 }} data-testid="authority-bootstrap-summary">
                    {bootstrapMeta.summary.n_gold} Gold · {bootstrapMeta.summary.n_silver} Silver · {bootstrapMeta.summary.n_author_hypothesis} Author Hypothesis ·{" "}
                    {bootstrapMeta.summary.corpus_vouchers_scanned.toLocaleString()} DB vouchers · {bootstrapMeta.summary.ipni_records_found} IPNI records ·{" "}
                    {bootstrapMeta.summary.bionomia_matched} Bionomia profiles
                  </div>
                )}

                {roster.length > 0 && (
                  <div style={{ maxHeight: 240, overflowY: "auto", border: "1px solid var(--border-subtle)", borderRadius: 6 }}>
                    <table className="data-table" data-testid="authority-roster-table">
                      <thead>
                        <tr><th>Specialist</th><th>Tier</th><th>Wt</th><th>IPNI</th><th>Dets</th><th>Herbaria</th><th>Source</th></tr>
                      </thead>
                      <tbody>
                        {roster.map((e) => (
                          <tr key={e.surname}>
                            <td>{e.display_name}</td>
                            <td>{e.tier}</td>
                            <td className="mono-num">{e.prior_weight.toFixed(2)}</td>
                            <td className="mono-num">{e.ipni_protologue_count}</td>
                            <td className="mono-num">{e.corpus_determinations}</td>
                            <td className="mono-num">{e.corpus_herbaria_count ?? 0}</td>
                            <td className="muted" style={{ fontSize: 11 }}>{e.source_reason.replace(/_/g, " ")}</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                )}
              </>
            )}

            {tab === "connections" && (
              <SettingsConnectionsTab onToast={props.onToast} />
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
                  <span className="muted">Curator ORCID iD (optional)</span>
                  <input
                    className="input-ctrl mono-num"
                    value={props.curator.curatorOrcid}
                    onChange={(e) => props.onChangeCurator({ ...props.curator, curatorOrcid: e.target.value })}
                  />
                </label>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Herbarium / Institution Slip Header (optional)</span>
                  <input
                    className="input-ctrl"
                    placeholder="e.g. UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP"
                    value={props.curator.herbariumHeader || ""}
                    onChange={(e) => props.onChangeCurator({ ...props.curator, herbariumHeader: e.target.value })}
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
              <SettingsComputeTab
                locale={props.locale}
                activeGenus={props.activeGenus}
                activeBauplanId={props.activeBauplanId}
                activeEvoMode={props.activeEvoMode}
                modalities={props.modalities}
                onClose={props.onClose}
                onOpenInstallWizard={props.onOpenInstallWizard}
                onConnectionTested={props.onConnectionTested}
                onComputeSaved={() => props.onComputeSaved?.()}
                onToast={props.onToast}
              />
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
      </ModalShell>
  );
}
