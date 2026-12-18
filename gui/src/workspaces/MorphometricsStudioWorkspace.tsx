import { useEffect, useState } from "react";
import { AlertTriangle, FileSpreadsheet, FolderOpen, Layers, Ruler, Sliders, SlidersHorizontal, Sparkles, UploadCloud } from "lucide-react";
import { apiClient } from "../api/client";
import { MorphAnalysisPicker } from "../components/MorphAnalysisPicker";
import { MorphBauplanConfigPanel } from "../components/MorphBauplanConfigPanel";
import { tr } from "../i18n/translations";
import type { LocaleCode, MorphCatalogResponse, MorphSessionResponse, WorkspaceId } from "../types/plantmatics";
import { openNativePathDialog, streamBrowserFilesToPaths } from "../utils/nativeFiles";
import { useTutorialUiAction } from "../utils/tutorialEvents";

interface MorphometricsStudioWorkspaceProps {
  locale?: LocaleCode;
  activeGenus: string;
  activeBauplanId: string;
  onSessionChange: (session: MorphSessionResponse | null) => void;
  onChangeActiveBauplan: (bauplanId: string) => void;
  onNavigateWorkspace: (ws: WorkspaceId) => void;
  onToast: (msg: string) => void;
}

type MorphTabId = "intake" | "bauplan" | "analyses";
const MFA_BLOCK_OPTS = ["Outline", "ECT", "Landmarks", "Micro_Organ", "Bench_Anatomy", "Discrete_Traits", "Vision_Sheet"];

export function MorphometricsStudioWorkspace(props: MorphometricsStudioWorkspaceProps) {
  const [tab, setTab] = useState<MorphTabId>("intake");
  const [catalog, setCatalog] = useState<MorphCatalogResponse | null>(null);
  const [session, setSession] = useState<MorphSessionResponse | null>(null);
  const [localPathInput, setLocalPathInput] = useState("");
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    apiClient
      .getMorphCatalog()
      .then((res) => {
        setCatalog(res);
        if (res.active_session) {
          setSession(res.active_session);
          props.onSessionChange(res.active_session);
        }
      })
      .catch(() => undefined);
  }, []);

  function syncSession(next: MorphSessionResponse) {
    setSession(next);
    props.onSessionChange(next);
    if (next.profile.bauplan_id) props.onChangeActiveBauplan(next.profile.bauplan_id);
  }

  async function handleFileUpload(fileList: FileList | null) {
    if (!fileList || fileList.length === 0) return;
    setBusy(true);
    try {
      const uploadedPaths = await streamBrowserFilesToPaths(fileList, "morph");
      const res = await apiClient.inspectMorphInputs({
        paths: Array.from(new Set([...(session?.paths || []), ...uploadedPaths])),
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
      });
      syncSession(res);
      props.onToast(`Detected ${res.profile.files.length} morphometric file(s) across ${res.profile.n_specimens} specimens.`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not inspect morphometric files.");
    } finally {
      setBusy(false);
    }
  }

  async function handleNativePick(directory = false) {
    const picked = await openNativePathDialog({ title: directory ? "Select Morphometrics Folder" : "Select Morphometrics Files", directory, multiple: !directory });
    if (!picked.length) return;
    setBusy(true);
    try {
      const res = await apiClient.inspectMorphInputs({
        paths: Array.from(new Set([...(session?.paths || []), ...picked])),
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
      });
      syncSession(res);
      props.onToast(`Scanned ${res.profile.files.length} morphometric input(s).`);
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
      const res = await apiClient.inspectMorphInputs({
        paths: [...(session?.paths || []), ...paths],
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
      });
      syncSession(res);
      setLocalPathInput("");
      props.onToast(`Scanned ${res.profile.files.length} morphometric input(s).`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not scan morphometric path.");
    } finally {
      setBusy(false);
    }
  }

  async function handleSyncActiveStudy() {
    setBusy(true);
    try {
      const res = await apiClient.syncMorphStudy(props.activeGenus, props.activeBauplanId);
      syncSession(res);
      props.onToast(`Synced active study morphometrics (${res.profile.n_specimens} specimens, ${res.profile.n_outlines} outlines, ${res.profile.n_continuous_traits}+${res.profile.n_discrete_traits} traits).`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not sync active study morphometrics.");
    } finally {
      setBusy(false);
    }
  }

  async function handleFileBlockChange(filePath: string, blockName: string) {
    if (!session) return;
    setBusy(true);
    try {
      const nextOv = { ...session.file_block_overrides, [filePath]: blockName };
      const res = await apiClient.updateMorphConfig({
        bauplan_id: session.profile.bauplan_id,
        symmetry_mode: session.profile.symmetry_mode,
        primary_organ_zone: session.profile.primary_organ_zone,
        isolate_organ_zones: session.profile.isolate_organ_zones,
        strict_scale_firewall: session.profile.strict_scale_firewall,
        file_block_overrides: nextOv,
      });
      syncSession(res);
      props.onToast(`Updated MFA trait block to ${blockName}.`);
    } catch (err) {
      props.onToast(`Failed to update MFA trait block: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSaveConfig(payload: Record<string, unknown>) {
    setBusy(true);
    try {
      const res = await apiClient.updateMorphConfig(payload);
      syncSession(res);
      props.onToast(`Applied ${res.profile.bauplan_display_name} (${res.plan.n_applicable} applicable analyses).`);
    } catch (err) {
      props.onToast(`Failed to save morphometrics configuration: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSelectPreset(presetId: string) {
    if (!session) return;
    setBusy(true);
    try {
      const res = await apiClient.saveMorphPlan({ preset_id: presetId });
      syncSession({ ...session, plan: res.plan, plan_path: res.plan_path });
      props.onToast(`Applied ${presetId.replace(/_/g, " ")} preset (${res.plan.n_selected} analyses).`);
    } catch (err) {
      props.onToast(`Failed to apply morphometrics preset: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSaveSelection(selectedIds: string[], params: Record<string, Record<string, unknown>>) {
    if (!session) return;
    setBusy(true);
    try {
      const res = await apiClient.saveMorphPlan({ preset_id: "custom", selected_analyses: selectedIds, param_overrides: params });
      syncSession({ ...session, plan: res.plan, plan_path: res.plan_path });
      props.onToast(`Saved morphometrics analysis plan (${res.plan.n_selected} analyses).`);
    } catch (err) {
      props.onToast(`Failed to save morphometrics analysis plan: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  useTutorialUiAction("morphometrics_studio", (a) => {
    if (a.ensure_sync && !session && !busy) {
      void handleSyncActiveStudy().then(() => { if (a.tab === "intake" || a.tab === "bauplan" || a.tab === "analyses") setTab(a.tab); });
      return;
    }
    if (a.tab === "intake" || ((a.tab === "bauplan" || a.tab === "analyses") && session)) setTab(a.tab);
  });

  const prof = session?.profile;
  const loc: LocaleCode = props.locale || "en";

  return (
    <div className="workspace-fluid" style={{ gap: 14 }} data-testid="morphometrics-studio-workspace">
      <div className="panel-card" style={{ padding: "14px 16px" }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 12, flexWrap: "wrap" }}>
          <div>
            <h1 style={{ margin: 0, fontSize: 18, display: "flex", alignItems: "center", gap: 8 }}>
              <Ruler size={19} color="var(--accent-botanical)" /> {tr(loc, "morphTitle")}
            </h1>
            <p className="muted" style={{ margin: "3px 0 0", fontSize: 12.5 }}>
              {tr(loc, "morphSub")}
            </p>
          </div>
          <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
            {session && (
              <button type="button" className="btn btn-ghost" data-testid="morph-clear-session-btn" disabled={busy} onClick={() => { setSession(null); props.onSessionChange(null); props.onToast("Cleared morphometrics session."); }}>
                Clear Files
              </button>
            )}
            <button type="button" className="btn" data-testid="morph-sync-study-btn" disabled={busy} onClick={() => void handleSyncActiveStudy()}>
              <Sparkles size={13} /> Sync from Active Study
            </button>
            <button type="button" className="btn btn-primary" onClick={() => props.onNavigateWorkspace("composer")}>
              <Layers size={13} /> {tr(loc, "returnToComposer")}
            </button>
          </div>
        </div>

        <div style={{ display: "flex", gap: 8, marginTop: 12, borderTop: "1px solid var(--border-subtle)", paddingTop: 10 }}>
          <button type="button" className={`btn ${tab === "intake" ? "btn-primary" : ""}`} data-testid="morph-tab-intake" onClick={() => setTab("intake")}>
            <UploadCloud size={13} /> {tr(loc, "morphTabIntake")} {prof ? `(${prof.files.length})` : ""}
          </button>
          <button type="button" className={`btn ${tab === "bauplan" ? "btn-primary" : ""}`} data-testid="morph-tab-bauplan" disabled={!session} onClick={() => setTab("bauplan")}>
            <Sliders size={13} /> {tr(loc, "morphTabBauplan")} {prof ? `(${prof.active_mfa_blocks.length} blocks)` : ""}
          </button>
          <button type="button" className={`btn ${tab === "analyses" ? "btn-primary" : ""}`} data-testid="morph-tab-analyses" disabled={!session} onClick={() => setTab("analyses")}>
            <SlidersHorizontal size={13} /> {tr(loc, "morphTabAnalyses")} {session ? `(${session.plan.n_selected}/${session.plan.n_total})` : ""}
          </button>
        </div>
      </div>

      {tab === "intake" && (
        <div className="panel-card" style={{ display: "grid", gap: 14 }} data-testid="morph-intake-pane">
          <div className="form-grid-auto-wide" style={{ gap: 12, alignItems: "stretch" }}>
            <label style={{ border: "1.5px dashed var(--border-subtle)", borderRadius: 12, padding: "18px 14px", textAlign: "center", cursor: "pointer", background: "var(--bg-canvas)", display: "grid", gap: 6, placeItems: "center" }}>
              <UploadCloud size={22} color="var(--accent-botanical)" />
              <strong style={{ fontSize: 13 }}>Drop or Select Any Morphometric / Visual Files</strong>
              <span className="muted" style={{ fontSize: 11.5 }}>Herbarium Sheets, Micro-Organ Photos, Masks, Outlines, .tps / .nts Landmarks, Caliper CSVs, or NEXUS Matrices</span>
              <input type="file" multiple style={{ display: "none" }} data-testid="morph-file-upload-input" onChange={(e) => void handleFileUpload(e.target.files)} />
            </label>

            <div style={{ border: "1px solid var(--border-subtle)", borderRadius: 12, padding: 14, display: "grid", gap: 8, background: "var(--bg-canvas)" }}>
              <strong style={{ fontSize: 13, display: "flex", alignItems: "center", gap: 6 }}><FolderOpen size={14} /> Or Scan Local Specimen / Landmark Folder</strong>
              <span className="muted" style={{ fontSize: 11.5 }}>Supports Zero-Vision workflows (calipers, ImageJ, tpsDig2, flora matrices) with zero GPU requirement.</span>
              <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
                <input className="input-ctrl" style={{ flex: "1 1 180px" }} data-testid="morph-local-path-input" placeholder="/path/to/landmarks.tps or traits.csv" value={localPathInput} onChange={(e) => setLocalPathInput(e.target.value)} />
                <button type="button" className="btn" disabled={busy} onClick={() => void handleNativePick(false)}>Browse...</button>
                <button type="button" className="btn btn-primary" data-testid="morph-scan-path-btn" disabled={busy || !localPathInput.trim()} onClick={() => void handleInspectLocalPath()}>
                  Inspect
                </button>
              </div>
            </div>
          </div>

          {prof && (
            <>
              {prof.warnings.length > 0 && (
                <div className="guardrail-banner warn" style={{ marginBottom: 0 }}>
                  <AlertTriangle size={14} />
                  <div style={{ fontSize: 12 }}>{prof.warnings.map((w, i) => <div key={i}>{w}</div>)}</div>
                </div>
              )}

              <div style={{ display: "flex", gap: 6, flexWrap: "wrap", alignItems: "center" }} data-testid="morph-capability-pills">
                <span className="badge-pill" style={{ background: "rgba(63,163,122,0.16)", color: "var(--accent-botanical)" }}>
                  {prof.n_specimens} Specimens · {prof.n_taxa} Taxa · {prof.bauplan_display_name}
                </span>
                <span className="badge-pill" style={{ color: prof.calibration_pct >= 80 ? "var(--stream-pass)" : "var(--stream-caution)" }}>
                  Scale Firewall: {prof.calibration_pct}% mm Calibrated
                </span>
                {prof.zero_vision_mode && <span className="badge-pill">Zero-Vision Mode Ready</span>}
                {prof.n_landmark_specimens > 0 && <span className="badge-pill">{prof.n_landmark_specimens} Landmarks ({prof.n_landmarks_per_specimen} pts, {prof.landmark_dim}D)</span>}
                {prof.n_outlines > 0 && <span className="badge-pill">{prof.n_outlines} Outlines</span>}
                {prof.n_continuous_traits > 0 && <span className="badge-pill">{prof.n_continuous_traits} Continuous Traits</span>}
                {prof.n_discrete_traits > 0 && <span className="badge-pill">{prof.n_discrete_traits} Discrete / Meristic</span>}
                {prof.n_type_specimens > 0 && <span className="badge-pill">{prof.n_type_specimens} Type Anchors</span>}
              </div>

              <div className="grid-2" style={{ gap: 8 }} data-testid="morph-detected-files">
                {prof.files.map((f) => (
                  <div key={f.path} style={{ padding: "9px 11px", borderRadius: 9, border: "1px solid var(--border-subtle)", display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
                    <div style={{ minWidth: 0 }}>
                      <div style={{ fontWeight: 600, fontSize: 12.2, display: "flex", alignItems: "center", gap: 6 }}>
                        <FileSpreadsheet size={13} color="var(--accent-botanical)" />
                        <span style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>{f.filename}</span>
                      </div>
                      <div className="muted" style={{ fontSize: 11 }}>{f.format_id} · {f.summary}</div>
                    </div>
                    <select className="select-ctrl" style={{ padding: "3px 7px", fontSize: 11 }} value={session?.file_block_overrides[f.path] || f.mfa_block} onChange={(e) => void handleFileBlockChange(f.path, e.target.value)}>
                      {MFA_BLOCK_OPTS.map((b) => <option key={b} value={b}>{b}</option>)}
                    </select>
                  </div>
                ))}
              </div>
            </>
          )}
        </div>
      )}

      {tab === "bauplan" && session && catalog && (
        <div className="panel-card">
          <MorphBauplanConfigPanel
            bauplans={catalog.bauplans}
            profile={session.profile}
            specimens={session.specimens}
            busy={busy}
            onSaveConfig={handleSaveConfig}
          />
        </div>
      )}

      {tab === "analyses" && session && catalog && (
        <div className="panel-card">
          <MorphAnalysisPicker
            groups={catalog.groups}
            presets={catalog.presets}
            plan={session.plan}
            keyCharacters={session.diagnostic_key_preview}
            busy={busy}
            onSelectPreset={handleSelectPreset}
            onSaveSelection={handleSaveSelection}
            onRunSelected={() => props.onNavigateWorkspace("composer")}
            onOpenPublicationKeys={() => props.onNavigateWorkspace("publication_studio")}
          />
        </div>
      )}
    </div>
  );
}
