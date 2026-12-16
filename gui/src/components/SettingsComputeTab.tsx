import { useEffect, useRef, useState } from "react";
import { Battery, ChevronDown, ChevronUp, Cpu, Gauge, HardDrive, Link2, PackagePlus, RefreshCw, Server, Zap } from "lucide-react";
import { apiClient } from "../api/client";
import type { ComputeBenchmarkResponse, ComputeHardwareResponse, ComputePresetId, ComputeUserSettings, LocaleCode, OnnxProviderPref } from "../types/plantmatics";
import { SettingsGpuAccelCard } from "./SettingsGpuAccelCard";
import { SettingsHpcExportCard } from "./SettingsHpcExportCard";
import { SettingsPerfWaterfallCard } from "./SettingsPerfWaterfallCard";

interface SettingsComputeTabProps {
  locale?: LocaleCode;
  activeGenus?: string;
  activeBauplanId?: string;
  activeEvoMode?: string;
  modalities?: string[];
  onClose?: () => void;
  onOpenInstallWizard: () => void;
  onConnectionTested: (ok: boolean) => void;
  onComputeSaved: () => void;
  onToast: (msg: string) => void;
}

const PRESET_CARDS: Array<{ id: ComputePresetId; title: string; subtitle: string }> = [
  { id: "eco", title: "Eco / Quiet", subtitle: "50% cores, quiet thermals, low RAM" },
  { id: "balanced", title: "Balanced", subtitle: "Recommended auto-tuned default" },
  { id: "max_performance", title: "Max Speed", subtitle: "Full cores, parallel stages, max batch" },
  { id: "custom", title: "Custom", subtitle: "Fine-tune workers, VRAM, & cache" },
];

export function SettingsComputeTab(props: SettingsComputeTabProps) {
  const [info, setInfo] = useState<ComputeHardwareResponse | null>(null);
  const [draft, setDraft] = useState<ComputeUserSettings | null>(null);
  const [loading, setLoading] = useState(false);
  const [saving, setSaving] = useState(false);
  const [benchBusy, setBenchBusy] = useState(false);
  const [bench, setBench] = useState<ComputeBenchmarkResponse | null>(null);
  const [showAdvanced, setShowAdvanced] = useState(false);
  const [showHpc, setShowHpc] = useState(false);
  const [sshUrl, setSshUrl] = useState(apiClient.getConnection().baseUrl || "");
  const [sshToken, setSshToken] = useState(apiClient.getConnection().apiToken || "");
  const [connStatus, setConnStatus] = useState("");
  const saveSeqRef = useRef(0);

  function updateLocalDraft(next: ComputeUserSettings) {
    saveSeqRef.current += 1;
    setSaving(false);
    setDraft(next);
  }

  async function loadHardware(refresh = false) {
    setLoading(true);
    const seq = ++saveSeqRef.current;
    try {
      const res = await apiClient.getComputeHardware(refresh);
      if (seq === saveSeqRef.current) {
        setInfo(res);
        setDraft(res.settings);
      }
      if (refresh) props.onToast(`Detected ${res.hardware.hardware_summary_label}.`);
    } catch (err) {
      if (refresh) props.onToast(`Failed to detect hardware: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setLoading(false);
    }
  }

  useEffect(() => {
    void loadHardware(false);
  }, []);

  async function saveDraft(next: ComputeUserSettings, msg?: string) {
    const seq = ++saveSeqRef.current;
    setDraft(next);
    setSaving(true);
    try {
      const res = await apiClient.updateComputeSettings(next);
      if (seq === saveSeqRef.current) {
        setInfo(res);
        setDraft(res.settings);
        props.onComputeSaved();
        props.onToast(msg || "Saved compute settings.");
      }
    } catch (err) {
      if (seq === saveSeqRef.current) {
        props.onToast(err instanceof Error ? err.message : "Could not save compute settings.");
      }
    } finally {
      if (seq === saveSeqRef.current) setSaving(false);
    }
  }

  function applyPreset(preset: ComputePresetId) {
    if (!draft) return;
    if (preset === "custom") {
      setShowAdvanced(true);
      void saveDraft({ ...draft, preset: "custom" }, "Switched to Custom hardware profile.");
      return;
    }
    const clean: ComputeUserSettings = {
      ...draft,
      preset,
      cpu_workers: null,
      gpu_batch_size: null,
      max_ram_gb: null,
      warm_r_workers: null,
      outer_stage_jobs: null,
      species_jobs: null,
    };
    void saveDraft(clean, `Applied ${preset.replace("_", " ")} hardware profile.`);
  }

  async function handleBenchmark() {
    setBenchBusy(true);
    try {
      const res = await apiClient.runComputeBenchmark();
      setBench(res);
      props.onToast(`Benchmark complete: ~${res.estimated_sheets_per_min} sheets/min (${res.score_label}).`);
    } catch {
      props.onToast("Quick benchmark unavailable while backend is offline.");
    } finally {
      setBenchBusy(false);
    }
  }

  async function verifyConnection() {
    apiClient.setConnection({ baseUrl: sshUrl.trim(), apiToken: sshToken.trim() || undefined });
    try {
      const res = await apiClient.health();
      setConnStatus(`Connected cleanly (v${res.version})`);
      props.onConnectionTested(true);
      props.onToast("Verified compute backend connection.");
      void loadHardware(true);
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setConnStatus(em);
      props.onConnectionTested(false);
      props.onToast(`Backend connection failed: ${em}`);
    }
  }

  const hw = info?.hardware;
  const plan = info?.resolved_plan;
  const quotaMax = Math.max(1, hw?.effective_cpu_quota || 8);
  const sliderWorkers = draft?.cpu_workers ?? plan?.cpu_workers ?? 1;

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 12 }} data-testid="compute-settings-panel">
      <div
        className="panel-card"
        data-testid="compute-hardware-card"
        style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 10 }}
      >
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <div>
            <strong style={{ fontSize: 13 }}>Detected Machine Capabilities</strong>
            <div className="muted" style={{ fontSize: 11.5 }}>
              {hw ? `${hw.hardware_tier_label} • ${hw.os_name} (${hw.arch})` : "Inspecting local hardware..."}
            </div>
          </div>
          <div style={{ display: "flex", gap: 6 }}>
            <button type="button" className="btn" style={{ padding: "4px 9px", fontSize: 11.5 }} data-testid="compute-redetect-btn" disabled={loading} onClick={() => void loadHardware(true)}>
              <RefreshCw size={12} /> {loading ? "Detecting..." : "Re-detect"}
            </button>
            <button type="button" className="btn" style={{ padding: "4px 9px", fontSize: 11.5 }} data-testid="compute-benchmark-btn" disabled={benchBusy} onClick={() => void handleBenchmark()}>
              <Gauge size={12} /> {benchBusy ? "Testing..." : "Quick Benchmark"}
            </button>
          </div>
        </div>

        {hw && (
          <div className="grid-2" style={{ gap: 8 }}>
            <div style={{ padding: "8px 10px", borderRadius: 8, border: "1px solid var(--border-subtle)" }}>
              <div className="muted" style={{ fontSize: 10.5, display: "flex", alignItems: "center", gap: 5 }}>
                <Cpu size={11} /> PROCESSOR {hw.is_cgroup_constrained && "• QUOTA"}
              </div>
              <div className="mono-num" style={{ fontWeight: 650, fontSize: 12.5, marginTop: 2 }}>
                {hw.physical_cores} Cores / {hw.effective_cpu_quota} Threads
              </div>
              <div className="muted" style={{ fontSize: 11, whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis" }}>
                {hw.cpu_model}
              </div>
            </div>

            <div style={{ padding: "8px 10px", borderRadius: 8, border: "1px solid var(--border-subtle)" }}>
              <div className="muted" style={{ fontSize: 10.5, display: "flex", alignItems: "center", gap: 5 }}>
                <Zap size={11} /> ACCELERATOR
              </div>
              <div style={{ fontWeight: 650, fontSize: 12.5, marginTop: 2, whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis" }}>
                {hw.gpu_name}
              </div>
              <div className="muted mono-num" style={{ fontSize: 11 }}>
                {hw.gpu_vram_gib > 0 ? `${hw.gpu_vram_gib.toFixed(1)} GB ${hw.is_unified_memory ? "Unified" : "VRAM"}` : "CPU Execution"} • {plan?.onnx_provider.replace("ExecutionProvider", "")}
              </div>
            </div>

            <div style={{ padding: "8px 10px", borderRadius: 8, border: "1px solid var(--border-subtle)" }}>
              <div className="muted" style={{ fontSize: 10.5 }}>MEMORY (RAM)</div>
              <div className="mono-num" style={{ fontWeight: 650, fontSize: 12.5, marginTop: 2 }}>
                {hw.available_ram_gib.toFixed(1)} GB Free / {hw.total_ram_gib.toFixed(0)} GB Total
              </div>
              <div className="progress-track" style={{ height: 4, marginTop: 4 }}>
                <div
                  className="progress-fill"
                  style={{ width: `${Math.min(100, Math.round(((hw.total_ram_gib - hw.available_ram_gib) / Math.max(1, hw.total_ram_gib)) * 100))}%` }}
                />
              </div>
            </div>

            <div style={{ padding: "8px 10px", borderRadius: 8, border: "1px solid var(--border-subtle)" }}>
              <div className="muted" style={{ fontSize: 10.5, display: "flex", alignItems: "center", gap: 5 }}>
                <HardDrive size={11} /> STORAGE & POWER
              </div>
              <div className="mono-num" style={{ fontWeight: 650, fontSize: 12.5, marginTop: 2 }}>
                {hw.storage_free_gib.toFixed(0)} GB Free • <Battery size={11} style={{ verticalAlign: "middle" }} /> {hw.power_source_label}
              </div>
              <div className="muted" style={{ fontSize: 11 }}>
                {hw.low_storage_warning ? "Low disk space: consider an external SSD" : "Healthy cache headroom"}
              </div>
            </div>
          </div>
        )}

        {bench && (
          <div className="guardrail-banner ok" data-testid="compute-benchmark-result" style={{ marginBottom: 0, padding: "7px 10px", fontSize: 12 }}>
            <span>
              <strong>{bench.score_label}:</strong> Est. <span className="mono-num">{bench.estimated_sheets_per_min}</span> sheets/min
              {" "}• EFA <span className="mono-num">{bench.efa_fft_ms} ms</span> • SQLite <span className="mono-num">{bench.sqlite_wal_ms} ms</span>
            </span>
          </div>
        )}
      </div>

      {draft && plan && (
        <>
          <div>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 6 }}>
              <strong style={{ fontSize: 13 }}>Performance Profile</strong>
              <span className="muted mono-num" style={{ fontSize: 11.5 }} data-testid="compute-resolved-summary">
                Active: {plan.cpu_workers} threads • Batch {plan.gpu_batch_size} • {plan.warm_r_enabled ? `${plan.warm_r_max_workers} Warm-R` : "Low-RAM Cold-R"}
              </span>
            </div>
            <div className="grid-2" style={{ gap: 8 }}>
              {PRESET_CARDS.map((card) => {
                const selected = draft.preset === card.id;
                return (
                  <button
                    key={card.id}
                    type="button"
                    data-testid={`compute-preset-${card.id}`}
                    className="panel-card"
                    style={{
                      padding: "9px 11px",
                      textAlign: "left",
                      cursor: "pointer",
                      boxShadow: "none",
                      borderColor: selected ? "var(--accent-botanical)" : "var(--border-subtle)",
                      background: selected ? "var(--accent-soft)" : "var(--bg-canvas)",
                    }}
                    onClick={() => applyPreset(card.id)}
                  >
                    <div style={{ fontWeight: 650, fontSize: 12.5 }}>{card.title}</div>
                    <div className="muted" style={{ fontSize: 11, marginTop: 2 }}>{card.subtitle}</div>
                  </button>
                );
              })}
            </div>
          </div>

          <div className="form-grid-auto-wide" style={{ gap: 10 }}>
            <label style={{ display: "grid", gap: 4 }}>
              <span style={{ display: "flex", justifyContent: "space-between", fontSize: 12 }}>
                <span className="muted">CPU Worker Threads</span>
                <strong className="mono-num" data-testid="compute-threads-value">
                  {sliderWorkers} / {quotaMax} (Rec: {plan.recommended_cpu_workers})
                </strong>
              </span>
              <input
                type="range"
                min={1}
                max={quotaMax}
                value={sliderWorkers}
                data-testid="compute-threads-slider"
                onChange={(e) => {
                  const val = Number(e.target.value);
                  updateLocalDraft({ ...draft, preset: "custom", cpu_workers: val });
                }}
                onMouseUp={() => void saveDraft({ ...draft, preset: "custom", cpu_workers: sliderWorkers })}
                onKeyUp={() => void saveDraft({ ...draft, preset: "custom", cpu_workers: sliderWorkers })}
              />
              {plan.windows_psock_capped && (
                <span className="muted" style={{ fontSize: 10.5 }}>
                  Windows R workers auto-capped to {plan.r_parallel_workers} to prevent RAM duplication.
                </span>
              )}
            </label>

            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 12 }}>Vision Accelerator</span>
              <select
                className="select-ctrl"
                data-testid="compute-provider-select"
                value={draft.onnx_provider}
                onChange={(e) => {
                  const next = { ...draft, onnx_provider: e.target.value as OnnxProviderPref };
                  void saveDraft(next, `Updated vision accelerator to ${e.target.value.toUpperCase()}.`);
                }}
              >
                <option value="auto">Auto (Best Available GPU or CPU)</option>
                <option value="cuda">NVIDIA CUDA GPU</option>
                <option value="coreml">Apple Core ML / Silicon</option>
                <option value="directml">Windows DirectML GPU</option>
                <option value="rocm">AMD ROCm GPU</option>
                <option value="cpu">CPU Only (Safe Compatibility Mode)</option>
              </select>
            </label>
          </div>

          <div style={{ display: "flex", gap: 12, flexWrap: "wrap", fontSize: 12 }}>
            <label style={{ display: "inline-flex", alignItems: "center", gap: 6, cursor: "pointer" }}>
              <input type="checkbox" checked={draft.auto_oom_backoff} onChange={(e) => void saveDraft({ ...draft, auto_oom_backoff: e.target.checked })} />
              Auto GPU OOM backoff & CPU fallback
            </label>
            <label style={{ display: "inline-flex", alignItems: "center", gap: 6, cursor: "pointer" }}>
              <input type="checkbox" checked={draft.throttle_on_battery} onChange={(e) => void saveDraft({ ...draft, throttle_on_battery: e.target.checked })} />
              Throttle to Eco on battery
            </label>
            <label style={{ display: "inline-flex", alignItems: "center", gap: 6, cursor: "pointer" }}>
              <input type="checkbox" checked={draft.background_priority} onChange={(e) => void saveDraft({ ...draft, background_priority: e.target.checked })} />
              Background low-priority execution
            </label>
          </div>

          <div style={{ borderTop: "1px solid var(--border-subtle)", paddingTop: 8 }}>
            <button
              type="button"
              className="btn btn-ghost"
              data-testid="compute-advanced-toggle"
              style={{ width: "100%", justifyContent: "space-between", padding: "6px 8px" }}
              onClick={() => setShowAdvanced((v) => !v)}
            >
              <span style={{ fontWeight: 600, fontSize: 12.5 }}>Advanced Hardware Tuning & Storage Drive</span>
              {showAdvanced ? <ChevronUp size={14} /> : <ChevronDown size={14} />}
            </button>

            {showAdvanced && (
              <div style={{ display: "grid", gap: 10, paddingTop: 10 }} data-testid="compute-advanced-drawer">
                <div className="form-grid-auto" style={{ gap: 8 }}>
                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted" style={{ fontSize: 11.5 }}>Vision Batch Size</span>
                    <select
                      className="select-ctrl"
                      data-testid="compute-batch-select"
                      value={draft.gpu_batch_size ?? ""}
                      onChange={(e) => updateLocalDraft({ ...draft, preset: "custom", gpu_batch_size: e.target.value ? Number(e.target.value) : null })}
                    >
                      <option value="">Auto ({plan.gpu_batch_size})</option>
                      {[1, 2, 4, 8, 16, 32, 64].map((b) => <option key={b} value={b}>{b}</option>)}
                    </select>
                  </label>

                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted" style={{ fontSize: 11.5 }}>Warm-R Worker Pool</span>
                    <select
                      className="select-ctrl"
                      data-testid="compute-warmr-select"
                      value={draft.warm_r_workers ?? ""}
                      onChange={(e) => updateLocalDraft({ ...draft, preset: "custom", warm_r_workers: e.target.value === "" ? null : Number(e.target.value) })}
                    >
                      <option value="">Auto ({plan.warm_r_max_workers})</option>
                      <option value="0">Off (Low-RAM Cold-R)</option>
                      {[1, 2, 4, 6].map((w) => <option key={w} value={w}>{w} workers</option>)}
                    </select>
                  </label>

                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted" style={{ fontSize: 11.5 }}>Parallel Stages / Species</span>
                    <select
                      className="select-ctrl"
                      data-testid="compute-stages-select"
                      value={draft.outer_stage_jobs ?? ""}
                      onChange={(e) => updateLocalDraft({ ...draft, preset: "custom", outer_stage_jobs: e.target.value ? Number(e.target.value) : null })}
                    >
                      <option value="">Auto ({plan.outer_stage_jobs} stage / {plan.species_jobs} sp.)</option>
                      <option value="1">1 (Sequential Low-RAM)</option>
                      <option value="2">2 Concurrent Streams</option>
                      <option value="3">3 Full Parallel DAG</option>
                    </select>
                  </label>
                </div>

                <div className="form-grid-auto-wide" style={{ gap: 8 }}>
                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted" style={{ fontSize: 11.5 }}>Max RAM Ceiling (GB)</span>
                    <input
                      className="input-ctrl mono-num"
                      type="number"
                      min={4}
                      max={Math.max(8, Math.round((hw?.total_ram_gib || 64) * 0.9))}
                      placeholder={`Auto (${plan.max_ram_gb} GB)`}
                      value={draft.max_ram_gb ?? ""}
                      onChange={(e) => updateLocalDraft({ ...draft, preset: "custom", max_ram_gb: e.target.value ? Number(e.target.value) : null })}
                    />
                  </label>

                  <label style={{ display: "grid", gap: 4 }}>
                    <span className="muted" style={{ fontSize: 11.5 }}>Data & Cache Folder (External SSD Optional)</span>
                    <input
                      className="input-ctrl"
                      data-testid="compute-storage-input"
                      placeholder="Default workspace data/ directory"
                      value={draft.data_root_dir}
                      onChange={(e) => updateLocalDraft({ ...draft, data_root_dir: e.target.value })}
                    />
                  </label>
                </div>

                <div style={{ display: "flex", justifyContent: "flex-end" }}>
                  <button
                    type="button"
                    className="btn btn-primary"
                    data-testid="compute-save-btn"
                    disabled={saving}
                    onClick={() => void saveDraft(draft, "Saved custom compute & parallelization settings.")}
                  >
                    {saving ? "Saving..." : "Apply Hardware Settings"}
                  </button>
                </div>
              </div>
            )}
          </div>
        </>
      )}

      <SettingsGpuAccelCard onStatusChanged={() => void loadHardware(true)} onToast={props.onToast} />
      {draft && <SettingsPerfWaterfallCard draft={draft} onSaveDraft={saveDraft} onToast={props.onToast} />}
      <SettingsHpcExportCard locale={props.locale} activeGenus={props.activeGenus} activeBauplanId={props.activeBauplanId} activeEvoMode={props.activeEvoMode} modalities={props.modalities} onToast={props.onToast} />

      <div style={{ borderTop: "1px solid var(--border-subtle)", paddingTop: 8, display: "grid", gap: 8 }}>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 8, flexWrap: "wrap" }}>
          <button
            type="button"
            className="btn btn-ghost"
            data-testid="compute-hpc-toggle"
            style={{ padding: "6px 8px" }}
            onClick={() => setShowHpc((v) => !v)}
          >
            <Server size={13} /> Remote HPC Cluster (SSH Tunnel)
            {showHpc ? <ChevronUp size={14} /> : <ChevronDown size={14} />}
          </button>
          <button
            type="button"
            className="btn"
            data-testid="settings-open-wizard-btn"
            onClick={() => { props.onClose?.(); props.onOpenInstallWizard(); }}
          >
            <PackagePlus size={14} /> Re-run Model & Data Pack Installer
          </button>
        </div>

        {showHpc && (
          <div style={{ display: "grid", gap: 8, paddingTop: 4 }}>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Compute Engine URL (blank for local engine)</span>
              <input className="input-ctrl" placeholder="http://127.0.0.1:8765" value={sshUrl} onChange={(e) => setSshUrl(e.target.value)} />
            </label>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Session Bearer Token (optional for remote HPC)</span>
              <input className="input-ctrl" type="password" value={sshToken} onChange={(e) => setSshToken(e.target.value)} />
            </label>
            <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
              <button type="button" className="btn btn-primary" onClick={() => void verifyConnection()}>
                <Link2 size={14} /> Verify Compute Connection
              </button>
              {connStatus && <span className="muted" style={{ fontSize: 12 }}>{connStatus}</span>}
            </div>
          </div>
        )}
      </div>
    </div>
  );
}
