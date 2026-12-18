import { useEffect, useState } from "react";
import { AlertTriangle, CheckCircle2, Dna, FileSpreadsheet, FolderOpen, Layers, SlidersHorizontal, Sparkles, UploadCloud, Users } from "lucide-react";
import { apiClient } from "../api/client";
import { GenomicsAnalysisPicker } from "../components/GenomicsAnalysisPicker";
import { GenomicsSampleMapTable } from "../components/GenomicsSampleMapTable";
import { tr } from "../i18n/translations";
import type { GeneticSampleRecord, GenomicsCatalogResponse, GenomicsSessionResponse, LocaleCode, WorkspaceId } from "../types/plantmatics";
import { openNativePathDialog, streamBrowserFilesToPaths } from "../utils/nativeFiles";
import { useTutorialUiAction } from "../utils/tutorialEvents";

interface GenomicsStudioWorkspaceProps {
  locale?: LocaleCode;
  activeGenus: string;
  onSessionChange: (session: GenomicsSessionResponse | null) => void;
  onNavigateWorkspace: (ws: WorkspaceId) => void;
  onToast: (msg: string) => void;
}

type GenomicsTabId = "intake" | "samples" | "analyses";
const COMPARTMENT_OPTS = ["nuclear", "plastid", "mitochondrial", "nrDNA_ITS", "cytology"];

export function GenomicsStudioWorkspace(props: GenomicsStudioWorkspaceProps) {
  const [tab, setTab] = useState<GenomicsTabId>("intake");
  const [catalog, setCatalog] = useState<GenomicsCatalogResponse | null>(null);
  const [session, setSession] = useState<GenomicsSessionResponse | null>(null);
  const [localPathInput, setLocalPathInput] = useState("");
  const [busy, setBusy] = useState(false);
  const [baseXInput, setBaseXInput] = useState("");
  const [holoMode, setHoloMode] = useState<"auto" | "on" | "off">("auto");
  const [cytoSummary, setCytoSummary] = useState<{ base_x: number | null; holocentric: boolean; source: string; n_records: number } | null>(null);

  useEffect(() => {
    apiClient
      .getGenomicsCatalog()
      .then((res) => {
        setCatalog(res);
        if (res.active_session) {
          setSession(res.active_session);
          props.onSessionChange(res.active_session);
        }
      })
      .catch(() => undefined);
  }, []);

  function syncSession(next: GenomicsSessionResponse) {
    setSession(next);
    props.onSessionChange(next);
  }

  async function handleFileUpload(fileList: FileList | null) {
    if (!fileList || fileList.length === 0) return;
    setBusy(true);
    try {
      const uploadedPaths = await streamBrowserFilesToPaths(fileList, "genomics");
      const res = await apiClient.inspectGenomicsInputs({
        paths: Array.from(new Set([...(session?.paths || []), ...uploadedPaths])),
        target_genus: props.activeGenus,
      });
      syncSession(res);
      props.onToast(`Detected ${res.profile.files.length} genetic file(s) across ${res.profile.n_samples} samples.`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not inspect uploaded genetic files.");
    } finally {
      setBusy(false);
    }
  }

  async function handleNativePick(directory = false) {
    const picked = await openNativePathDialog({ title: directory ? "Select Genomics Folder" : "Select VCF / FASTA / Tree Files", directory, multiple: !directory });
    if (!picked.length) return;
    setBusy(true);
    try {
      const res = await apiClient.inspectGenomicsInputs({
        paths: Array.from(new Set([...(session?.paths || []), ...picked])),
        target_genus: props.activeGenus,
      });
      syncSession(res);
      props.onToast(`Scanned ${res.profile.files.length} genetic file(s) across ${res.profile.n_samples} samples.`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not inspect selected genetic files.");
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
      const res = await apiClient.inspectGenomicsInputs({
        paths: [...(session?.paths || []), ...paths],
        target_genus: props.activeGenus,
      });
      syncSession(res);
      setLocalPathInput("");
      props.onToast(`Scanned ${res.profile.files.length} genetic file(s) across ${res.profile.n_samples} samples.`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not inspect genetic path.");
    } finally {
      setBusy(false);
    }
  }

  async function handleSyncActiveStudy() {
    setBusy(true);
    try {
      const res = await apiClient.syncGenomicsStudy(props.activeGenus);
      syncSession(res);
      props.onToast(`Synced active study genomics & cytology (${res.profile.files.length} real files, ${res.profile.n_samples} samples).`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not sync active study genomics files.");
    } finally {
      setBusy(false);
    }
  }

  async function handleCompartmentChange(filePath: string, compartment: string) {
    if (!session) return;
    setBusy(true);
    try {
      const nextOv = { ...session.compartment_overrides, [filePath]: compartment };
      const res = await apiClient.updateGenomicsSampleMap({
        sample_overrides: session.sample_overrides,
        compartment_overrides: nextOv,
      });
      syncSession(res);
      props.onToast(`Updated compartment to ${compartment}.`);
    } catch (err) {
      props.onToast(`Failed to update compartment: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSaveSampleMap(rows: GeneticSampleRecord[]) {
    setBusy(true);
    try {
      const res = await apiClient.updateGenomicsSampleMap({
        sample_overrides: rows,
        selected_analyses: session?.plan.selected_analyses,
      });
      syncSession(res);
      props.onToast(`Updated Sample Map (${res.profile.n_samples} active samples, ${res.plan.n_applicable} applicable analyses).`);
    } catch (err) {
      props.onToast(`Failed to update Sample Map: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSelectPreset(presetId: string) {
    if (!session) return;
    setBusy(true);
    try {
      const res = await apiClient.saveGenomicsPlan({ preset_id: presetId });
      syncSession({ ...session, plan: res.plan, plan_path: res.plan_path });
      props.onToast(`Applied ${presetId.replace("_", " ")} preset (${res.plan.n_selected} analyses).`);
    } catch (err) {
      props.onToast(`Failed to apply genomics preset: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSaveSelection(selectedIds: string[], params: Record<string, Record<string, unknown>>) {
    if (!session) return;
    setBusy(true);
    try {
      const res = await apiClient.saveGenomicsPlan({
        preset_id: "custom",
        selected_analyses: selectedIds,
        param_overrides: params,
      });
      syncSession({ ...session, plan: res.plan, plan_path: res.plan_path });
      props.onToast(`Saved genomics analysis plan (${res.plan.n_selected} analyses).`);
    } catch (err) {
      props.onToast(`Failed to save genomics analysis plan: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function applyCytologySettings(csvText?: string) {
    setBusy(true);
    try {
      const res = await apiClient.configureGenomicsCytology({
        target_genus: props.activeGenus,
        explicit_base_x: baseXInput.trim() ? Number(baseXInput.trim()) : null,
        holocentric: holoMode === "auto" ? null : holoMode === "on",
        cytology_csv_text: csvText || undefined,
      });
      setCytoSummary({ ...res.inference, n_records: res.n_records });
      props.onToast(
        res.inference.holocentric
          ? `Holocentric dysploid bypass active (${res.n_records} BYO records).`
          : `Cytology base x=${res.inference.base_x ?? "auto"} (${res.n_records} BYO records).`,
      );
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not save cytology configuration.");
    } finally {
      setBusy(false);
    }
  }

  useTutorialUiAction("genomics_studio", (a) => {
    if (a.ensure_sync && !session && !busy) {
      void handleSyncActiveStudy().then(() => { if (a.tab === "intake" || a.tab === "samples" || a.tab === "analyses") setTab(a.tab); });
      return;
    }
    if (a.tab === "intake" || ((a.tab === "samples" || a.tab === "analyses") && session)) setTab(a.tab);
  });

  const prof = session?.profile;
  const loc: LocaleCode = props.locale || "en";

  return (
    <div className="workspace-fluid" style={{ gap: 14 }} data-testid="genomics-studio-workspace">
      <div className="panel-card" style={{ padding: "14px 16px" }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 12, flexWrap: "wrap" }}>
          <div>
            <h1 style={{ margin: 0, fontSize: 18, display: "flex", alignItems: "center", gap: 8 }}>
              <Dna size={19} color="var(--accent-botanical)" /> {tr(loc, "genoTitle")}
            </h1>
            <p className="muted" style={{ margin: "3px 0 0", fontSize: 12.5 }}>
              {tr(loc, "genoSub")}
            </p>
          </div>
          <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
            {session && (
              <button type="button" className="btn btn-ghost" data-testid="genomics-clear-session-btn" disabled={busy} onClick={() => { setSession(null); props.onSessionChange(null); props.onToast("Cleared genomics intake session."); }}>
                Clear Files
              </button>
            )}
            <button type="button" className="btn" data-testid="genomics-sync-study-btn" disabled={busy} onClick={() => void handleSyncActiveStudy()}>
              <Sparkles size={13} /> Sync from Active Study
            </button>
            <button type="button" className="btn btn-primary" onClick={() => props.onNavigateWorkspace("composer")}>
              <Layers size={13} /> {tr(loc, "returnToComposer")}
            </button>
          </div>
        </div>

        <div style={{ display: "flex", gap: 8, marginTop: 12, borderTop: "1px solid var(--border-subtle)", paddingTop: 10 }}>
          <button type="button" className={`btn ${tab === "intake" ? "btn-primary" : ""}`} data-testid="genomics-tab-intake" onClick={() => setTab("intake")}>
            <UploadCloud size={13} /> {tr(loc, "genoTabIntake")} {prof ? `(${prof.files.length})` : ""}
          </button>
          <button type="button" className={`btn ${tab === "samples" ? "btn-primary" : ""}`} data-testid="genomics-tab-samples" disabled={!session} onClick={() => setTab("samples")}>
            <Users size={13} /> {tr(loc, "genoTabSamples")} {prof ? `(${prof.n_samples})` : ""}
          </button>
          <button type="button" className={`btn ${tab === "analyses" ? "btn-primary" : ""}`} data-testid="genomics-tab-analyses" disabled={!session} onClick={() => setTab("analyses")}>
            <SlidersHorizontal size={13} /> {tr(loc, "genoTabAnalyses")} {session ? `(${session.plan.n_selected}/${session.plan.n_total})` : ""}
          </button>
        </div>
      </div>

      {tab === "intake" && (
        <div className="panel-card" style={{ display: "grid", gap: 14 }} data-testid="genomics-intake-pane">
          <div style={{ display: "grid", gridTemplateColumns: "1.2fr 1fr", gap: 12 }}>
            <label
              style={{
                border: "1.5px dashed var(--border-subtle)",
                borderRadius: 12,
                padding: "18px 14px",
                textAlign: "center",
                cursor: "pointer",
                background: "var(--bg-canvas)",
                display: "grid",
                gap: 6,
                placeItems: "center",
              }}
            >
              <UploadCloud size={22} color="var(--accent-botanical)" />
              <strong style={{ fontSize: 13 }}>Drop or Select Genetic Files (Multiple Supported)</strong>
              <span className="muted" style={{ fontSize: 11.5 }}>
                VCF, PLINK, STRUCTURE, GenePop, DArTseq, FASTA, PHYLIP, NEXUS, GenBank, .ab1, Newick, SSR, AFLP, .Q, or Cytology CSV
              </span>
              <input
                type="file"
                multiple
                style={{ display: "none" }}
                data-testid="genomics-file-upload-input"
                onChange={(e) => void handleFileUpload(e.target.files)}
              />
            </label>

            <div style={{ border: "1px solid var(--border-subtle)", borderRadius: 12, padding: 14, display: "grid", gap: 8, background: "var(--bg-canvas)" }}>
              <strong style={{ fontSize: 13, display: "flex", alignItems: "center", gap: 6 }}>
                <FolderOpen size={14} /> Or Scan Local Folder / Multi-Locus Directory
              </strong>
              <span className="muted" style={{ fontSize: 11.5 }}>
                Point to a Hyb-Seq gene folder (`Angiosperms353` / `GoFlag 451`), RADseq directory, or comma-separated file paths.
              </span>
              <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
                <input
                  className="input-ctrl"
                  style={{ flex: "1 1 180px" }}
                  data-testid="genomics-local-path-input"
                  placeholder="/path/to/genomics_folder or file.vcf.gz"
                  value={localPathInput}
                  onChange={(e) => setLocalPathInput(e.target.value)}
                />
                <button type="button" className="btn" disabled={busy} onClick={() => void handleNativePick(false)}>Browse...</button>
                <button type="button" className="btn btn-primary" data-testid="genomics-scan-path-btn" disabled={busy || !localPathInput.trim()} onClick={() => void handleInspectLocalPath()}>
                  Inspect
                </button>
              </div>
            </div>
          </div>

          <div style={{ border: "1px solid var(--border-subtle)", borderRadius: 10, padding: "10px 12px", background: "var(--bg-canvas)", display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10, flexWrap: "wrap" }} data-testid="genomics-cytology-card">
            <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
              <strong style={{ fontSize: 12.5 }}>Dynamic Cytology & Ploidy ({props.activeGenus}):</strong>
              <input className="input-ctrl" style={{ width: 92, padding: "4px 8px", fontSize: 11.5 }} data-testid="genomics-base-x-input" type="number" min={2} max={200} placeholder="Base x (auto)" value={baseXInput} onChange={(e) => setBaseXInput(e.target.value)} />
              <select className="select-ctrl" style={{ padding: "4px 7px", fontSize: 11.5 }} data-testid="genomics-holocentric-select" value={holoMode} onChange={(e) => setHoloMode(e.target.value as "auto" | "on" | "off")}>
                <option value="auto">Holocentric: Auto (Cyperaceae/Juncaceae)</option>
                <option value="on">Holocentric: Force Bypass</option>
                <option value="off">Holocentric: Off</option>
              </select>
              <button type="button" className="btn" style={{ padding: "4px 9px", fontSize: 11.5 }} data-testid="genomics-apply-cytology-btn" disabled={busy} onClick={() => void applyCytologySettings()}>Apply</button>
              <label className="btn" style={{ padding: "4px 9px", fontSize: 11.5, cursor: "pointer" }}>
                Import BYO Cytology CSV
                <input type="file" accept=".csv,.tsv,.txt" style={{ display: "none" }} data-testid="genomics-byo-cytology-input" onChange={async (e) => { const f = e.target.files?.[0]; if (f) await applyCytologySettings(await f.text()); }} />
              </label>
            </div>
            {cytoSummary && (
              <span className="badge-pill" data-testid="genomics-cytology-status">
                {cytoSummary.holocentric ? "Holocentric Dysploid Bypass" : `Base x=${cytoSummary.base_x ?? "auto"}`} · {cytoSummary.n_records} rows
              </span>
            )}
          </div>

          {prof && (
            <>
              {prof.raw_reads?.hpc_advisory && (
                <div className="guardrail-banner warn" data-testid="genomics-hpc-advisory" style={{ marginBottom: 0 }}>
                  <AlertTriangle size={15} />
                  <span>{prof.raw_reads.hpc_advisory_message}</span>
                </div>
              )}

              <div style={{ display: "flex", gap: 6, flexWrap: "wrap", alignItems: "center" }} data-testid="genomics-capability-pills">
                <span className="badge-pill" style={{ background: "rgba(63,163,122,0.16)", color: "var(--accent-botanical)" }}>
                  {prof.n_samples} Samples · {prof.n_taxa} Taxa · {prof.n_loci} Loci
                </span>
                {prof.compartments.map((c) => <span key={c} className="badge-pill">Compartment: {c}</span>)}
                {prof.has_read_depths && <span className="badge-pill">Allele Read Depths (AD)</span>}
                {prof.has_invariant_sites && <span className="badge-pill">Invariant Sites</span>}
                {prof.has_polyploids && <span className="badge-pill">Polyploids Detected</span>}
                {prof.has_outgroup && <span className="badge-pill">Outgroup Assigned</span>}
                {prof.has_georef && <span className="badge-pill">{prof.n_georef_samples} Georeferenced</span>}
              </div>

              <div className="grid-2" style={{ gap: 8 }} data-testid="genomics-detected-files">
                {prof.files.map((f) => (
                  <div key={f.path} style={{ padding: "9px 11px", borderRadius: 9, border: "1px solid var(--border-subtle)", display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
                    <div style={{ minWidth: 0 }}>
                      <div style={{ fontWeight: 600, fontSize: 12.2, display: "flex", alignItems: "center", gap: 6 }}>
                        <FileSpreadsheet size={13} color="var(--accent-botanical)" />
                        <span style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>{f.filename}</span>
                      </div>
                      <div className="muted" style={{ fontSize: 11 }}>{f.format_id} · {f.summary}</div>
                    </div>
                    <select
                      className="select-ctrl"
                      style={{ padding: "3px 7px", fontSize: 11.5 }}
                      value={session?.compartment_overrides[f.path] || f.compartment}
                      onChange={(e) => void handleCompartmentChange(f.path, e.target.value)}
                    >
                      {COMPARTMENT_OPTS.map((c) => <option key={c} value={c}>{c}</option>)}
                    </select>
                  </div>
                ))}
              </div>
            </>
          )}

          {catalog && (
            <div style={{ borderTop: "1px solid var(--border-subtle)", paddingTop: 10, display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Bundled Native Bioinformatics Toolchain ({catalog.bundled_bio_toolchain.length} tools):</span>
              <div style={{ display: "flex", gap: 5, flexWrap: "wrap" }}>
                {catalog.bundled_bio_toolchain.map((bn) => {
                  const ok = Boolean(catalog.toolchain[bn]?.available);
                  return (
                    <span key={bn} className="badge-pill mono-num" style={{ fontSize: 10.5, opacity: ok ? 1 : 0.65 }}>
                      {ok && <CheckCircle2 size={10} color="var(--stream-pass)" />} {bn}
                    </span>
                  );
                })}
              </div>
            </div>
          )}
        </div>
      )}

      {tab === "samples" && session && (
        <div className="panel-card">
          <GenomicsSampleMapTable samples={session.samples} busy={busy} onSaveSampleMap={handleSaveSampleMap} />
        </div>
      )}

      {tab === "analyses" && session && catalog && (
        <div className="panel-card">
          <GenomicsAnalysisPicker
            groups={catalog.groups}
            presets={catalog.presets}
            plan={session.plan}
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
