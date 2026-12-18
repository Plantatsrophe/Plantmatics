import { useEffect, useState } from "react";
import { AlertTriangle, CheckCircle2, Compass, FileSpreadsheet, FolderOpen, Globe2, Layers, SlidersHorizontal, Sparkles, UploadCloud } from "lucide-react";
import { apiClient } from "../api/client";
import { EcologyAnalysisPicker } from "../components/EcologyAnalysisPicker";
import { EcologyHygienePanel } from "../components/EcologyHygienePanel";
import { EcologyRasterMapPanel } from "../components/EcologyRasterMapPanel";
import { tr } from "../i18n/translations";
import type { EcologyCatalogResponse, EcologySessionResponse, LocaleCode, WorkspaceId } from "../types/plantmatics";
import { openNativePathDialog, streamBrowserFilesToPaths } from "../utils/nativeFiles";
import { useTutorialUiAction } from "../utils/tutorialEvents";

interface EcologyStudioWorkspaceProps {
  locale?: LocaleCode;
  activeGenus: string;
  activeBauplanId: string;
  onSessionChange: (session: EcologySessionResponse | null) => void;
  onNavigateWorkspace: (ws: WorkspaceId) => void;
  onToast: (msg: string) => void;
}

type EcologyTabId = "layers" | "hygiene" | "analyses";

export function EcologyStudioWorkspace(props: EcologyStudioWorkspaceProps) {
  const [tab, setTab] = useState<EcologyTabId>("layers");
  const [catalog, setCatalog] = useState<EcologyCatalogResponse | null>(null);
  const [session, setSession] = useState<EcologySessionResponse | null>(null);
  const [localPathInput, setLocalPathInput] = useState("");
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    apiClient
      .getEcologyCatalog()
      .then((res) => {
        setCatalog(res);
        if (res.active_session) {
          setSession(res.active_session);
          props.onSessionChange(res.active_session);
        }
      })
      .catch(() => undefined);
  }, []);

  function syncSession(next: EcologySessionResponse) {
    setSession(next);
    props.onSessionChange(next);
  }

  async function handleFileUpload(fileList: FileList | null) {
    if (!fileList || fileList.length === 0) return;
    setBusy(true);
    try {
      const uploadedPaths = await streamBrowserFilesToPaths(fileList, "ecology");
      const res = await apiClient.inspectEcologyInputs({
        paths: Array.from(new Set([...(session?.paths || []), ...uploadedPaths])),
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
        enabled_global_domains: session?.profile.enabled_global_domains,
        enabled_scenarios: session?.profile.enabled_scenarios || [],
      });
      syncSession(res);
      props.onToast(`Detected ${res.profile.files.length} ecological file(s) and ${res.profile.n_clean_georef} clean localities.`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not inspect ecological files.");
    } finally {
      setBusy(false);
    }
  }

  async function handleNativePick(directory = false) {
    const picked = await openNativePathDialog({ title: directory ? "Select Ecology Layer Folder" : "Select Ecological Layers / Tables", directory, multiple: !directory });
    if (!picked.length) return;
    setBusy(true);
    try {
      const res = await apiClient.inspectEcologyInputs({
        paths: Array.from(new Set([...(session?.paths || []), ...picked])),
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
      });
      syncSession(res);
      props.onToast(`Scanned ${res.profile.files.length} ecological source(s).`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not scan selected files.");
    } finally {
      setBusy(false);
    }
  }

  async function handleInspectLocalPath() {
    const cleaned = localPathInput.trim();
    if (!cleaned) return;
    setBusy(true);
    try {
      const paths = cleaned.split(",").map((p) => p.trim()).filter(Boolean);
      const res = await apiClient.inspectEcologyInputs({
        paths: [...(session?.paths || []), ...paths],
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
      });
      syncSession(res);
      setLocalPathInput("");
      props.onToast(`Scanned ${res.profile.files.length} ecological source(s).`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not scan ecological path.");
    } finally {
      setBusy(false);
    }
  }

  async function handleSyncActiveStudy() {
    setBusy(true);
    try {
      const res = await apiClient.syncEcologyStudy(props.activeGenus);
      syncSession(res);
      props.onToast(`Synced active study ecological layers (${res.profile.files.length} files, ${res.profile.n_clean_georef} clean localities).`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not sync active study ecological layers.");
    } finally {
      setBusy(false);
    }
  }

  async function toggleGlobalDomain(domainId: string) {
    if (!session) return;
    setBusy(true);
    try {
      const cur = session.profile.enabled_global_domains;
      const next = cur.includes(domainId) ? cur.filter((d) => d !== domainId) : [...cur, domainId];
      const res = await apiClient.updateEcologyHygiene({ ...session.profile.hygiene_settings, enabled_global_domains: next });
      syncSession(res);
      props.onToast(next.includes(domainId) ? `Enabled global domain: ${domainId}.` : `Disabled global domain: ${domainId}.`);
    } catch (err) {
      props.onToast(`Failed to update environmental domains: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function toggleScenario(scenarioId: string) {
    if (!session) return;
    setBusy(true);
    try {
      const cur = session.profile.enabled_scenarios;
      const next = cur.includes(scenarioId) ? cur.filter((s) => s !== scenarioId) : [...cur, scenarioId];
      const res = await apiClient.updateEcologyHygiene({ ...session.profile.hygiene_settings, enabled_scenarios: next });
      syncSession(res);
      props.onToast(next.includes(scenarioId) ? `Enabled climate scenario: ${scenarioId}.` : `Disabled scenario: ${scenarioId}.`);
    } catch (err) {
      props.onToast(`Failed to update climate scenario: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleLayerVarType(layerPath: string, varType: string) {
    if (!session) return;
    setBusy(true);
    try {
      const nextOv = { ...session.layer_var_type_overrides, [layerPath]: varType };
      const res = await apiClient.updateEcologyHygiene({ ...session.profile.hygiene_settings, layer_var_type_overrides: nextOv });
      syncSession(res);
      props.onToast(`Updated layer variable type to ${varType}.`);
    } catch (err) {
      props.onToast(`Failed to update layer variable type: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSaveHygiene(payload: Record<string, unknown>) {
    setBusy(true);
    try {
      const res = await apiClient.updateEcologyHygiene(payload);
      syncSession(res);
      props.onToast(`Updated coordinate hygiene (${res.profile.n_clean_georef} clean localities, ${res.plan.n_applicable} applicable analyses).`);
    } catch (err) {
      props.onToast(`Failed to save coordinate hygiene: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSelectPreset(presetId: string) {
    if (!session) return;
    setBusy(true);
    try {
      const res = await apiClient.saveEcologyPlan({ preset_id: presetId });
      syncSession({ ...session, plan: res.plan, plan_path: res.plan_path });
      props.onToast(`Applied ${presetId.replace(/_/g, " ")} preset (${res.plan.n_selected} analyses).`);
    } catch (err) {
      props.onToast(`Failed to apply ecological preset: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSaveSelection(selectedIds: string[], params: Record<string, Record<string, unknown>>) {
    if (!session) return;
    setBusy(true);
    try {
      const res = await apiClient.saveEcologyPlan({ preset_id: "custom", selected_analyses: selectedIds, param_overrides: params });
      syncSession({ ...session, plan: res.plan, plan_path: res.plan_path });
      props.onToast(`Saved ecological analysis plan (${res.plan.n_selected} analyses).`);
    } catch (err) {
      props.onToast(`Failed to save ecological analysis plan: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  useTutorialUiAction("ecology_studio", (a) => {
    if (a.ensure_sync && !session && !busy) {
      void handleSyncActiveStudy().then(() => { if (a.tab === "layers" || a.tab === "hygiene" || a.tab === "analyses") setTab(a.tab); });
      return;
    }
    if (a.tab === "layers" || ((a.tab === "hygiene" || a.tab === "analyses") && session)) setTab(a.tab);
  });

  const prof = session?.profile;
  const loc: LocaleCode = props.locale || "en";

  return (
    <div className="workspace-fluid" style={{ gap: 14 }} data-testid="ecology-studio-workspace">
      <div className="panel-card" style={{ padding: "14px 16px" }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 12, flexWrap: "wrap" }}>
          <div>
            <h1 style={{ margin: 0, fontSize: 18, display: "flex", alignItems: "center", gap: 8 }}>
              <Globe2 size={19} color="var(--accent-botanical)" /> {tr(loc, "ecoTitle")}
            </h1>
            <p className="muted" style={{ margin: "3px 0 0", fontSize: 12.5 }}>
              {tr(loc, "ecoSub")}
            </p>
          </div>
          <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
            {session && (
              <button type="button" className="btn btn-ghost" data-testid="ecology-clear-session-btn" disabled={busy} onClick={() => { setSession(null); props.onSessionChange(null); props.onToast("Cleared ecological layer session."); }}>
                Clear Layers
              </button>
            )}
            <button type="button" className="btn" data-testid="ecology-sync-study-btn" disabled={busy} onClick={() => void handleSyncActiveStudy()}>
              <Sparkles size={13} /> Sync from Active Study
            </button>
            <button type="button" className="btn btn-primary" onClick={() => props.onNavigateWorkspace("composer")}>
              <Layers size={13} /> {tr(loc, "returnToComposer")}
            </button>
          </div>
        </div>

        <div style={{ display: "flex", gap: 8, marginTop: 12, borderTop: "1px solid var(--border-subtle)", paddingTop: 10 }}>
          <button type="button" className={`btn ${tab === "layers" ? "btn-primary" : ""}`} data-testid="ecology-tab-layers" onClick={() => setTab("layers")}>
            <UploadCloud size={13} /> {tr(loc, "ecoTabLayers")} {prof ? `(${prof.files.length})` : ""}
          </button>
          <button type="button" className={`btn ${tab === "hygiene" ? "btn-primary" : ""}`} data-testid="ecology-tab-hygiene" disabled={!session} onClick={() => setTab("hygiene")}>
            <Compass size={13} /> {tr(loc, "ecoTabHygiene")} {prof ? `(${prof.n_clean_georef})` : ""}
          </button>
          <button type="button" className={`btn ${tab === "analyses" ? "btn-primary" : ""}`} data-testid="ecology-tab-analyses" disabled={!session} onClick={() => setTab("analyses")}>
            <SlidersHorizontal size={13} /> {tr(loc, "ecoTabAnalyses")} {session ? `(${session.plan.n_selected}/${session.plan.n_total})` : ""}
          </button>
        </div>
      </div>

      {tab === "layers" && (
        <div className="panel-card" style={{ display: "grid", gap: 14 }} data-testid="ecology-layers-pane">
          <div style={{ display: "grid", gridTemplateColumns: "1.2fr 1fr", gap: 12 }}>
            <label style={{ border: "1.5px dashed var(--border-subtle)", borderRadius: 12, padding: "18px 14px", textAlign: "center", cursor: "pointer", background: "var(--bg-canvas)", display: "grid", gap: 6, placeItems: "center" }}>
              <UploadCloud size={22} color="var(--accent-botanical)" />
              <strong style={{ fontSize: 13 }}>Drop or Select Ecological Layers & Field Tables</strong>
              <span className="muted" style={{ fontSize: 11.5 }}>GeoTIFF, NetCDF, ASC, GPKG, SHP, GeoJSON, GPX, KML, DwC-A, Soil Lab CSV, Community Plots, or Phenology Logs</span>
              <input type="file" multiple style={{ display: "none" }} data-testid="ecology-file-upload-input" onChange={(e) => void handleFileUpload(e.target.files)} />
            </label>

            <div style={{ border: "1px solid var(--border-subtle)", borderRadius: 12, padding: 14, display: "grid", gap: 8, background: "var(--bg-canvas)" }}>
              <strong style={{ fontSize: 13, display: "flex", alignItems: "center", gap: 6 }}><FolderOpen size={14} /> Or Scan Local GIS / Field Folder</strong>
              <span className="muted" style={{ fontSize: 11.5 }}>Point to a directory of custom rasters, shapefiles, or field lab CSVs, or enter comma-separated paths.</span>
              <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
                <input className="input-ctrl" style={{ flex: "1 1 180px" }} data-testid="ecology-local-path-input" placeholder="/path/to/gis_layers or soil_lab.csv" value={localPathInput} onChange={(e) => setLocalPathInput(e.target.value)} />
                <button type="button" className="btn" disabled={busy} onClick={() => void handleNativePick(false)}>Browse...</button>
                <button type="button" className="btn btn-primary" data-testid="ecology-scan-path-btn" disabled={busy || !localPathInput.trim()} onClick={() => void handleInspectLocalPath()}>
                  Inspect
                </button>
              </div>
            </div>
          </div>

          {catalog && (
            <div className="grid-2" style={{ gap: 12 }}>
              <div className="panel-card" style={{ padding: 11, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 7 }}>
                <strong style={{ fontSize: 12.2 }}>Global Built-In Environmental Domains</strong>
                <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
                  {catalog.global_domains.map((dom) => {
                    const active = prof ? prof.enabled_global_domains.includes(dom.domain_id) : dom.default_enabled;
                    return (
                      <button
                        key={dom.domain_id}
                        type="button"
                        className={`chip ${active ? "active" : ""}`}
                        data-testid={`eco-domain-toggle-${dom.domain_id}`}
                        disabled={!session || busy}
                        onClick={() => void toggleGlobalDomain(dom.domain_id)}
                      >
                        {active && <CheckCircle2 size={11} color="var(--stream-pass)" />} {dom.title}
                      </button>
                    );
                  })}
                </div>
              </div>

              <div className="panel-card" style={{ padding: 11, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 7 }}>
                <strong style={{ fontSize: 12.2 }}>Optional Climate Scenarios (CMIP6 Future & LGM Paleo)</strong>
                <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
                  {catalog.scenario_presets.map((sc) => {
                    const active = Boolean(prof?.enabled_scenarios.includes(sc.scenario_id));
                    return (
                      <button
                        key={sc.scenario_id}
                        type="button"
                        className={`chip ${active ? "active" : ""}`}
                        data-testid={`eco-scenario-toggle-${sc.scenario_id}`}
                        disabled={!session || busy}
                        onClick={() => void toggleScenario(sc.scenario_id)}
                      >
                        {active && <CheckCircle2 size={11} color="var(--stream-pass)" />} {sc.ssp} ({sc.epoch})
                      </button>
                    );
                  })}
                </div>
              </div>
            </div>
          )}

          {prof && (
            <>
              {prof.warnings.length > 0 && (
                <div className="guardrail-banner warn" style={{ marginBottom: 0 }}>
                  <AlertTriangle size={14} />
                  <div style={{ fontSize: 12 }}>{prof.warnings.map((w, i) => <div key={i}>{w}</div>)}</div>
                </div>
              )}

              <div style={{ display: "flex", gap: 6, flexWrap: "wrap", alignItems: "center" }} data-testid="ecology-capability-pills">
                <span className="badge-pill" style={{ background: "rgba(63,163,122,0.16)", color: "var(--accent-botanical)" }}>
                  {prof.n_clean_georef} Clean Localities · {prof.n_taxa} Taxa · Min {prof.min_unique_per_taxon}/taxon
                </span>
                {prof.n_quarantined > 0 && <span className="badge-pill" style={{ color: "var(--stream-caution)" }}>{prof.n_quarantined} Quarantined</span>}
                {prof.n_lab_soil_rows > 0 && <span className="badge-pill">{prof.n_lab_soil_rows} Lab Soil Samples</span>}
                {prof.n_community_plots > 0 && <span className="badge-pill">{prof.n_community_plots} Community Plots ({prof.n_community_associates} assoc.)</span>}
                {prof.n_pollinator_rows > 0 && <span className="badge-pill">{prof.n_pollinator_rows} Pollinator Records</span>}
                {prof.n_with_dates > 0 && <span className="badge-pill">{prof.n_with_dates} Phenology Dates</span>}
                {prof.recommended_regional_packs.map((rp) => (
                  <span key={rp.pack_id} className="badge-pill">Pack: {rp.title}</span>
                ))}
              </div>

              <div className="grid-2" style={{ gap: 8 }} data-testid="ecology-detected-files">
                {prof.files.map((f) => {
                  const lyr = prof.custom_layers.find((l) => l.path === f.path);
                  return (
                    <div key={f.path} style={{ padding: "9px 11px", borderRadius: 9, border: "1px solid var(--border-subtle)", display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
                      <div style={{ minWidth: 0 }}>
                        <div style={{ fontWeight: 600, fontSize: 12.2, display: "flex", alignItems: "center", gap: 6 }}>
                          <FileSpreadsheet size={13} color="var(--accent-botanical)" />
                          <span style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>{f.filename}</span>
                        </div>
                        <div className="muted" style={{ fontSize: 11 }}>
                          {f.format_id} · {f.summary}
                          {lyr && lyr.overlap_pct !== null && (
                            <span style={{ marginLeft: 6, color: lyr.overlap_pct > 0 ? "var(--stream-pass)" : "var(--stream-conflict)", fontWeight: 600 }}>
                              ({lyr.overlap_pct}% overlap)
                            </span>
                          )}
                        </div>
                      </div>
                      {lyr && (
                        <select
                          className="select-ctrl"
                          style={{ padding: "3px 7px", fontSize: 11 }}
                          value={session?.layer_var_type_overrides[f.path] || lyr.var_type}
                          onChange={(e) => void handleLayerVarType(f.path, e.target.value)}
                        >
                          <option value="continuous">Continuous</option>
                          <option value="categorical">Categorical</option>
                        </select>
                      )}
                    </div>
                  );
                })}
              </div>
            </>
          )}

          <EcologyRasterMapPanel session={session} activeGenus={props.activeGenus} onToast={props.onToast} />
        </div>
      )}

      {tab === "hygiene" && session && (
        <div className="panel-card">
          <EcologyHygienePanel
            profile={session.profile}
            occurrences={session.occurrences}
            pointOverrides={session.point_overrides}
            busy={busy}
            onSaveHygiene={handleSaveHygiene}
          />
        </div>
      )}

      {tab === "analyses" && session && catalog && (
        <div className="panel-card">
          <EcologyAnalysisPicker
            groups={catalog.groups}
            presets={catalog.presets}
            plan={session.plan}
            iucnPreview={session.iucn_preview}
            busy={busy}
            onSelectPreset={handleSelectPreset}
            onSaveSelection={handleSaveSelection}
            onRunSelected={() => props.onNavigateWorkspace("composer")}
          />
        </div>
      )}
    </div>
  );
}
