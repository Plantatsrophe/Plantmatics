import { useEffect, useMemo, useState } from "react";
import { CheckCircle2, Cpu, Download, PackageCheck, Pause, ShieldCheck, Sparkles, X, Zap } from "lucide-react";
import type { CuratorProfile, DownloadAsset, InstallStatusResponse } from "../types/plantmatics";
import { validateOrcid } from "../utils/orcid";
import { ModalShell } from "./ModalShell";

interface InstallWizardModalProps {
  open: boolean;
  status: InstallStatusResponse | null;
  curator?: CuratorProfile;
  onChangeCurator?: (next: CuratorProfile) => void;
  onStartBatch: (profile: "full" | "custom" | "core", assetIds?: string[], includeGpuRuntime?: boolean) => Promise<void>;
  onPauseAll?: () => Promise<void>;
  onFinishWizard: () => Promise<void>;
  onClose: () => void;
}

export function InstallWizardModal(props: InstallWizardModalProps) {
  const [profile, setProfile] = useState<"full" | "custom" | "core">("full");
  const [phase, setPhase] = useState<"choose" | "installing" | "done">("choose");
  const [selectedIds, setSelectedIds] = useState<string[]>([]);
  const [selectionInit, setSelectionInit] = useState(false);
  const [includeGpuRuntime, setIncludeGpuRuntime] = useState(true);

  const assets: DownloadAsset[] = props.status?.assets || [];

  useEffect(() => {
    if (assets.length > 0 && !selectionInit) {
      setSelectedIds(assets.map((a) => a.asset_id));
      setSelectionInit(true);
    }
  }, [assets, selectionInit]);

  useEffect(() => {
    if (!props.open) return;
    if (props.status && props.status.active_downloads > 0) {
      setPhase("installing");
    } else {
      setPhase("choose");
    }
  }, [props.open]);

  useEffect(() => {
    if (props.open && props.status && props.status.active_downloads > 0 && phase === "choose") {
      setPhase("installing");
    }
  }, [props.open, props.status?.active_downloads, phase]);

  const activeTargetIds = useMemo(() => {
    if (profile === "full") return assets.map((a) => a.asset_id);
    if (profile === "core") return assets.filter((a) => a.core_required).map((a) => a.asset_id);
    return selectedIds;
  }, [assets, profile, selectedIds]);

  const targetAssets = useMemo(
    () => assets.filter((a) => activeTargetIds.includes(a.asset_id)),
    [assets, activeTargetIds],
  );

  const targetTotalMb = useMemo(
    () => targetAssets.reduce((sum, a) => sum + a.total_mb, 0),
    [targetAssets],
  );
  const targetDoneMb = useMemo(
    () => targetAssets.reduce((sum, a) => sum + a.downloaded_mb, 0),
    [targetAssets],
  );
  const targetPct = targetTotalMb > 0 ? Math.min(100, Math.round((targetDoneMb / targetTotalMb) * 100)) : 100;
  const allTargetsInstalled = targetAssets.length > 0 && targetAssets.every((a) => a.status === "installed");
  const failedTargets = useMemo(
    () => targetAssets.filter((a) => a.status !== "installed" && Boolean(a.error_message)),
    [targetAssets],
  );
  const stillDownloading =
    (props.status?.active_downloads || 0) > 0 ||
    targetAssets.some((a) => a.status === "downloading" || a.status === "verifying");

  useEffect(() => {
    if (phase === "installing" && allTargetsInstalled) {
      setPhase("done");
    }
  }, [phase, allTargetsInstalled]);

  if (!props.open || !props.status) return null;

  function toggleCustomAsset(id: string) {
    setSelectedIds((prev) => (prev.includes(id) ? prev.filter((x) => x !== id) : [...prev, id]));
  }

  async function beginInstall() {
    setPhase("installing");
    const wantGpu = Boolean(props.status?.gpu_runtime?.needs_provisioning && !props.status?.gpu_runtime?.airgapped && includeGpuRuntime);
    await props.onStartBatch(profile, profile === "custom" ? selectedIds : undefined, wantGpu);
  }

  async function finishAndEnter() {
    await props.onFinishWizard();
    setPhase("choose");
    props.onClose();
  }

  const categories = Array.from(new Set(assets.map((a) => a.category)));
  const stepIdx = phase === "choose" ? 0 : phase === "installing" ? 1 : 2;

  return (
    <ModalShell
      open={props.open && Boolean(props.status)}
      ariaLabel="Plantmatics Vision Model and Data Pack Install Wizard"
      testId="install-wizard-modal"
      width="min(760px, 94vw)"
      closeOnBackdrop={false}
      onClose={props.onClose}
    >
        <div style={{ display: "flex", alignItems: "flex-start", justifyContent: "space-between", gap: 12, marginBottom: 16 }}>
          <div style={{ display: "flex", alignItems: "flex-start", gap: 12 }}>
            <div className="brand-mark" style={{ width: 42, height: 42, borderRadius: 11, flexShrink: 0, marginTop: 2 }}>
              <img src="/plantmatics-logo.png" alt="Plantmatics" className="brand-mark-img" />
            </div>
            <div>
              <div className="stepper-dots" style={{ marginBottom: 6 }}>
                {[0, 1, 2].map((i) => (
                  <span key={i} className={`stepper-dot ${i < stepIdx ? "done" : i === stepIdx ? "current" : ""}`} />
                ))}
              </div>
              <h2 style={{ margin: 0, fontSize: 20, fontWeight: 750, letterSpacing: "-0.02em" }}>
                Plantmatics Setup & Model Installer
              </h2>
              <div className="muted" style={{ fontSize: 12.5, marginTop: 3 }}>
                Download verified ONNX vision models across all 12 vascular bauplans, sidecars, and global reference packs.
              </div>
            </div>
          </div>

          <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <span className="chip" data-testid="wizard-hardware-pill">
              <Cpu size={12} color="var(--accent-botanical)" /> {props.status.hardware_label}
            </span>
            <button
              type="button"
              className="icon-btn"
              data-testid="wizard-close-btn"
              aria-label="Close install wizard"
              onClick={props.onClose}
            >
              <X size={16} />
            </button>
          </div>
        </div>

        {phase === "choose" && (
          <div style={{ display: "flex", flexDirection: "column", gap: 14 }}>
            <div className="grid-3" style={{ gap: 12 }}>
              {[
                {
                  id: "full" as const,
                  badge: "Default • Recommended",
                  title: "Full Complete Install",
                  desc: `All ${assets.length} ONNX vision models, bauplan sidecars, taxonomic backbones, and global data packs.`,
                  size: `${props.status.total_mb.toFixed(0)} MB`,
                },
                {
                  id: "custom" as const,
                  badge: "Selective",
                  title: "Custom Packages",
                  desc: "Choose individual vision checkpoints, clade sidecars, or environmental data packs.",
                  size: `${targetTotalMb.toFixed(0)} MB`,
                },
                {
                  id: "core" as const,
                  badge: "Minimal",
                  title: "Core Vision Only",
                  desc: "Install only the 3 core herbarium sheet segmentation & ruler calibration models.",
                  size: `${assets.filter((a) => a.core_required).reduce((s, a) => s + a.total_mb, 0).toFixed(0)} MB`,
                },
              ].map((card) => {
                const active = profile === card.id;
                return (
                  <button
                    key={card.id}
                    type="button"
                    data-testid={`install-profile-${card.id}`}
                    aria-pressed={active}
                    className="panel-card"
                    style={{
                      textAlign: "left",
                      cursor: "pointer",
                      boxShadow: "none",
                      color: "var(--text-primary)",
                      padding: 14,
                      borderColor: active ? "var(--accent-botanical)" : "var(--border-subtle)",
                      background: active ? "var(--accent-soft)" : "var(--bg-canvas)",
                      display: "flex",
                      flexDirection: "column",
                      gap: 6,
                    }}
                    onClick={() => setProfile(card.id)}
                  >
                    <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6 }}>
                      <span className="chip active" style={{ fontSize: 10.5 }}>{card.badge}</span>
                      <span className="mono-num muted" style={{ fontSize: 11.5 }}>{card.size}</span>
                    </div>
                    <strong style={{ fontSize: 14, marginTop: 2 }}>{card.title}</strong>
                    <span className="muted" style={{ fontSize: 12 }}>{card.desc}</span>
                  </button>
                );
              })}
            </div>

            {props.curator && props.onChangeCurator && (
              <div className="panel-card" data-testid="wizard-curator-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: "10px 14px", display: "grid", gap: 8 }}>
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
                  <strong style={{ fontSize: 12.5 }}>Researcher / Curator Identity (Optional)</strong>
                  <span className="muted" style={{ fontSize: 11 }}>Stamped on annotation slips &amp; Darwin Core write-backs (can skip or edit later)</span>
                </div>
                <div className="grid-2" style={{ gap: 8 }}>
                  <input
                    className="input-ctrl"
                    data-testid="wizard-curator-name-input"
                    placeholder="Your Full Name (optional)"
                    value={props.curator.curatorName}
                    onChange={(e) => props.onChangeCurator?.({ ...props.curator!, curatorName: e.target.value })}
                  />
                  <input
                    className="input-ctrl mono-num"
                    data-testid="wizard-curator-orcid-input"
                    placeholder="ORCID iD: 0000-0000-0000-000X (optional)"
                    value={props.curator.curatorOrcid}
                    onChange={(e) => props.onChangeCurator?.({ ...props.curator!, curatorOrcid: e.target.value })}
                  />
                </div>
                {props.curator.curatorOrcid.trim() && !validateOrcid(props.curator.curatorOrcid).valid && (
                  <div style={{ fontSize: 11, color: "var(--stream-conflict)" }}>
                    {validateOrcid(props.curator.curatorOrcid).message}
                  </div>
                )}
              </div>
            )}

            {props.status.gpu_runtime && (
              <div
                className="panel-card"
                data-testid="wizard-gpu-banner"
                style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: "10px 14px", display: "flex", alignItems: "center", justifyContent: "space-between", gap: 12, flexWrap: "wrap" }}
              >
                <div style={{ minWidth: 0 }}>
                  <div style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 12.5, fontWeight: 650 }}>
                    <Zap size={14} color="var(--accent-botanical)" />
                    Vision Accelerator: {props.status.gpu_runtime.accelerator_badge || props.status.hardware_label}
                  </div>
                  <div className="muted" style={{ fontSize: 11.5, marginTop: 2 }}>
                    {props.status.gpu_runtime.detected_gpu} — {props.status.gpu_runtime.message}
                  </div>
                </div>
                {props.status.gpu_runtime.needs_provisioning && !props.status.gpu_runtime.airgapped ? (
                  <label style={{ display: "inline-flex", alignItems: "center", gap: 7, fontSize: 12, cursor: "pointer", flexShrink: 0 }}>
                    <input
                      type="checkbox"
                      data-testid="wizard-gpu-provision-checkbox"
                      checked={includeGpuRuntime}
                      onChange={(e) => setIncludeGpuRuntime(e.target.checked)}
                    />
                    Auto-install {props.status.gpu_runtime.recommended_package}
                  </label>
                ) : props.status.gpu_runtime.gpu_enabled ? (
                  <span className="status-badge pass">✓ Auto GPU Ready</span>
                ) : (
                  <span className="status-badge info">Auto CPU Fallback</span>
                )}
              </div>
            )}

            <div
              className="panel-card"
              style={{ background: "var(--bg-canvas)", boxShadow: "none", maxHeight: 260, overflowY: "auto", padding: 14 }}
            >
              {categories.map((cat) => (
                <div key={cat} style={{ marginBottom: 12 }}>
                  <div className="sidebar-section-label" style={{ paddingLeft: 0, marginBottom: 6 }}>{cat}</div>
                  <div style={{ display: "flex", flexDirection: "column", gap: 7 }}>
                    {assets.filter((a) => a.category === cat).map((a) => {
                      const checked = activeTargetIds.includes(a.asset_id);
                      const disabled = profile !== "custom";
                      return (
                        <div
                          key={a.asset_id}
                          style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 12, padding: "4px 2px" }}
                        >
                          <div style={{ minWidth: 0 }}>
                            <div style={{ fontWeight: 600, fontSize: 12.5, display: "flex", alignItems: "center", gap: 6, flexWrap: "wrap" }}>
                              <span>{a.title}</span>
                              {a.license && <span className="chip" style={{ fontSize: 10, padding: "1px 6px" }}>{a.license}</span>}
                            </div>
                            <div className="muted" style={{ fontSize: 11.5 }}>{a.description}</div>
                          </div>
                          <div style={{ display: "flex", alignItems: "center", gap: 10, flexShrink: 0 }}>
                            <span className="mono-num muted" style={{ fontSize: 11.5 }}>{a.total_mb.toFixed(1)} MB</span>
                            {a.status === "installed" ? (
                              <span className="status-badge pass">✓ Installed</span>
                            ) : (
                              <button
                                type="button"
                                role="switch"
                                aria-checked={checked}
                                aria-label={`Include ${a.title}`}
                                disabled={disabled}
                                className="mac-switch"
                                data-testid={`wizard-toggle-${a.asset_id}`}
                                onClick={() => toggleCustomAsset(a.asset_id)}
                              >
                                <span className="mac-switch-knob" />
                              </button>
                            )}
                          </div>
                        </div>
                      );
                    })}
                  </div>
                </div>
              ))}
            </div>

            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10, marginTop: 4 }}>
              <button
                type="button"
                className="btn btn-ghost"
                data-testid="wizard-skip-btn"
                onClick={() => void finishAndEnter()}
              >
                Skip for Now
              </button>
              <button
                type="button"
                className="btn btn-primary"
                data-testid="wizard-install-all-btn"
                disabled={activeTargetIds.length === 0}
                onClick={() => void beginInstall()}
              >
                <Download size={15} />
                {profile === "full"
                  ? `Install Everything (${targetTotalMb.toFixed(0)} MB)`
                  : `Install ${activeTargetIds.length} Selected Packages (${targetTotalMb.toFixed(0)} MB)`}
              </button>
            </div>
          </div>
        )}

        {phase === "installing" && (
          <div style={{ display: "flex", flexDirection: "column", gap: 14 }} data-testid="wizard-installing-pane">
            <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none" }}>
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 8 }}>
                <strong>Downloading & Verifying Packages ({targetAssets.filter((a) => a.status === "installed").length} of {targetAssets.length})</strong>
                <span className="mono-num" data-testid="wizard-master-pct" style={{ fontWeight: 700, color: "var(--accent-botanical)" }}>
                  {targetPct}%
                </span>
              </div>
              <div className="progress-track" style={{ height: 10, marginBottom: 6 }}>
                <div className="progress-fill active" style={{ width: `${targetPct}%` }} />
              </div>
              <div className="muted mono-num" style={{ fontSize: 12 }}>
                {targetDoneMb.toFixed(1)} MB of {targetTotalMb.toFixed(1)} MB • SHA-256 cryptographic verification active
              </div>
            </div>

            <div style={{ display: "flex", flexDirection: "column", gap: 8, maxHeight: 280, overflowY: "auto" }}>
              {targetAssets.map((a) => (
                <div key={a.asset_id} className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12 }}>
                  <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 6 }}>
                    <span style={{ fontWeight: 600, fontSize: 12.5 }}>{a.title}</span>
                    <span
                      className="mono-num"
                      style={{
                        fontSize: 11.5,
                        color:
                          a.status === "installed"
                            ? "var(--stream-pass)"
                            : a.error_message
                              ? "#FF6B57"
                              : "var(--text-muted)",
                      }}
                    >
                      {a.status === "installed"
                        ? "✓ Verified"
                        : a.status === "verifying"
                          ? "Verifying SHA-256..."
                          : a.status === "downloading"
                            ? `${Math.round(a.pct)}% • ${a.speed_mbps.toFixed(1)} MB/s`
                            : a.error_message
                              ? "Failed"
                              : a.status === "paused"
                                ? "Paused"
                                : "Queued"}
                    </span>
                  </div>
                  <div className="progress-track" style={{ height: 6 }}>
                    <div
                      className={`progress-fill ${a.status === "downloading" || a.status === "verifying" ? "active" : ""}`}
                      style={{ width: `${a.pct}%` }}
                    />
                  </div>
                  {a.error_message && a.status !== "installed" && (
                    <div style={{ marginTop: 6, fontSize: 11, color: "#FF6B57", wordBreak: "break-word" }}>
                      {a.error_message}
                    </div>
                  )}
                </div>
              ))}
            </div>

            {!stillDownloading && failedTargets.length > 0 && (
              <div
                className="panel-card"
                data-testid="wizard-failed-banner"
                style={{ background: "rgba(255, 107, 87, 0.1)", borderColor: "#FF6B57", boxShadow: "none", padding: 12, fontSize: 12 }}
              >
                <strong style={{ color: "#FF6B57" }}>
                  {failedTargets.length} package{failedTargets.length === 1 ? "" : "s"} could not be downloaded.
                </strong>{" "}
                Check your connection or retry the failed packages below.
              </div>
            )}

            <div style={{ display: "flex", justifyContent: "flex-end", gap: 8, flexWrap: "wrap" }}>
              {stillDownloading && props.onPauseAll && (
                <button
                  type="button"
                  className="btn"
                  data-testid="wizard-pause-all-btn"
                  onClick={() => void props.onPauseAll?.()}
                >
                  <Pause size={14} /> Pause Downloads
                </button>
              )}
              {!stillDownloading && failedTargets.length > 0 && (
                <button
                  type="button"
                  className="btn btn-primary"
                  data-testid="wizard-retry-failed-btn"
                  onClick={() => void props.onStartBatch("custom", failedTargets.map((a) => a.asset_id))}
                >
                  <Download size={14} /> Retry Failed ({failedTargets.length})
                </button>
              )}
              <button type="button" className="btn btn-ghost" onClick={props.onClose}>
                {!stillDownloading && failedTargets.length > 0 ? "Continue Anyway" : "Continue in Background"}
              </button>
            </div>
          </div>
        )}

        {phase === "done" && (
          <div
            data-testid="wizard-complete-pane"
            style={{ display: "flex", flexDirection: "column", alignItems: "center", textAlign: "center", gap: 12, padding: "24px 12px" }}
          >
            <div className="brand-mark" style={{ width: 54, height: 54, borderRadius: 16 }}>
              <PackageCheck size={28} color="var(--stream-pass)" />
            </div>
            <h3 style={{ margin: 0, fontSize: 20, fontWeight: 700 }}>All Vision Models & Data Packs Installed</h3>
            <p className="muted" style={{ margin: 0, maxWidth: 480 }}>
              {targetAssets.length} packages ({targetTotalMb.toFixed(1)} MB) verified via SHA-256 and configured for {props.status.hardware_label}.
            </p>
            <div style={{ display: "flex", gap: 8, marginTop: 4 }}>
              <span className="status-badge pass"><ShieldCheck size={13} /> SHA-256 Verified</span>
              <span className="status-badge info"><Sparkles size={13} /> Offline Ready</span>
            </div>
            <button
              type="button"
              className="btn btn-primary"
              data-testid="wizard-finish-enter-btn"
              style={{ marginTop: 10, padding: "10px 22px" }}
              onClick={() => void finishAndEnter()}
            >
              <CheckCircle2 size={15} /> Start Using Plantmatics
            </button>
          </div>
        )}
    </ModalShell>
  );
}
