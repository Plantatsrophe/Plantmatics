import { useEffect, useState } from "react";
import { CheckCircle2, Cpu, Download, PackagePlus, Pause, Play, ShieldCheck, X } from "lucide-react";
import { apiClient } from "../api/client";
import type { DownloadAsset, LiveResourceTelemetry, PipelineProgressState } from "../types/plantmatics";
import { ModalShell } from "./ModalShell";

interface DownloadsCenterModalProps {
  open: boolean;
  assets: DownloadAsset[];
  pipelineProgress: PipelineProgressState;
  onStartDownload: (asset: DownloadAsset) => Promise<void>;
  onPauseDownload: (assetId: string) => Promise<void>;
  onToggleAssetEnabled?: (assetId: string, enabled: boolean) => Promise<void>;
  onPauseJob?: () => Promise<void>;
  onResumeJob?: () => Promise<void>;
  onOpenInstallWizard: () => void;
  onClose: () => void;
}

export function DownloadsCenterModal(props: DownloadsCenterModalProps) {
  const [telemetry, setTelemetry] = useState<LiveResourceTelemetry | null>(null);

  useEffect(() => {
    if (!props.open) return;
    let mounted = true;
    const poll = () => {
      apiClient.getComputeTelemetry().then((t) => { if (mounted) setTelemetry(t); }).catch(() => undefined);
    };
    poll();
    const id = window.setInterval(poll, 2500);
    return () => {
      mounted = false;
      window.clearInterval(id);
    };
  }, [props.open]);
  return (
    <ModalShell
      open={props.open}
      ariaLabel="Downloads and Background Activity"
      testId="downloads-modal"
      width="min(680px, 92vw)"
      onClose={props.onClose}
    >
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", marginBottom: 16 }}>
          <div>
            <h2 style={{ margin: 0, fontSize: 17, fontWeight: 700, letterSpacing: "-0.015em" }}>
              Downloads & Background Activity
            </h2>
            <div className="muted" style={{ fontSize: 12 }}>
              Resumable SHA-256 verified ONNX checkpoints, regional data packs, and analysis progress
            </div>
          </div>
          <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <button
              type="button"
              className="btn"
              data-testid="downloads-open-wizard-btn"
              onClick={() => {
                props.onClose();
                props.onOpenInstallWizard();
              }}
            >
              <PackagePlus size={14} /> Install Wizard
            </button>
            <button type="button" className="icon-btn" data-testid="close-downloads-btn" aria-label="Close Downloads" onClick={props.onClose}>
              <X size={16} />
            </button>
          </div>
        </div>

        {telemetry && (
          <div
            className="panel-card"
            data-testid="activity-telemetry-meter"
            style={{ background: "var(--bg-canvas)", boxShadow: "none", marginBottom: 12, padding: "10px 14px", display: "grid", gap: 6 }}
          >
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", fontSize: 12 }}>
              <span style={{ display: "inline-flex", alignItems: "center", gap: 6, fontWeight: 600 }}>
                <Cpu size={13} color="var(--accent-botanical)" /> Live Machine Resources
              </span>
              <span className="mono-num muted">
                CPU {telemetry.cpu_load_pct.toFixed(0)}% • RAM {telemetry.ram_used_gib.toFixed(1)}/{telemetry.ram_total_gib.toFixed(0)} GB • {telemetry.power_source_label}
              </span>
            </div>
            <div className="progress-track" style={{ height: 5 }}>
              <div className="progress-fill" style={{ width: `${telemetry.ram_used_pct}%` }} />
            </div>
          </div>
        )}

        {(props.pipelineProgress.active || props.pipelineProgress.completed) && (
          <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", marginBottom: 14 }}>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 6, gap: 8 }}>
              <strong>Analysis Pipeline Progress</strong>
              <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
                {props.pipelineProgress.active && !props.pipelineProgress.paused && props.onPauseJob && (
                  <button type="button" className="btn" style={{ padding: "3px 9px", fontSize: 11.5 }} data-testid="activity-pause-job-btn" onClick={() => void props.onPauseJob?.()}>
                    <Pause size={12} /> Pause
                  </button>
                )}
                {props.pipelineProgress.active && props.pipelineProgress.paused && props.onResumeJob && (
                  <button type="button" className="btn btn-primary" style={{ padding: "3px 9px", fontSize: 11.5 }} data-testid="activity-resume-job-btn" onClick={() => void props.onResumeJob?.()}>
                    <Play size={12} /> Resume
                  </button>
                )}
                <span className="mono-num" style={{ color: "var(--accent-botanical)", fontWeight: 600 }}>
                  {props.pipelineProgress.pct}%
                </span>
              </div>
            </div>
            <div className="progress-track" style={{ marginBottom: 6 }}>
              <div
                className={`progress-fill ${props.pipelineProgress.active ? "active" : ""}`}
                style={{ width: `${props.pipelineProgress.pct}%` }}
              />
            </div>
            <div className="muted" style={{ fontSize: 12 }}>{props.pipelineProgress.stageLabel}</div>
          </div>
        )}

        <div style={{ display: "flex", flexDirection: "column", gap: 10 }}>
          {props.assets.map((asset) => {
            const isBusy = asset.status === "downloading" || asset.status === "verifying";
            return (
              <div
                key={asset.asset_id}
                className="panel-card"
                data-testid={`download-row-${asset.asset_id}`}
                style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 14 }}
              >
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10, marginBottom: 8 }}>
                  <div>
                    <div style={{ fontWeight: 600, fontSize: 13.5, display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
                      <span>{asset.title}</span>
                      {asset.license && <span className="chip" style={{ fontSize: 10, padding: "1px 6px" }}>{asset.license}</span>}
                    </div>
                    <div className="muted" style={{ fontSize: 11.5 }}>
                      {asset.category} •{" "}
                      <span className="mono-num">
                        {asset.downloaded_mb.toFixed(1)} / {asset.total_mb.toFixed(1)} MB
                      </span>
                      {asset.status === "downloading" && asset.speed_mbps > 0 && (
                        <span className="mono-num"> • {asset.speed_mbps.toFixed(1)} MB/s</span>
                      )}
                    </div>
                  </div>

                  {asset.status === "installed" ? (
                    <div style={{ display: "flex", alignItems: "center", gap: 10 }}>
                      <span className="chip active" data-testid={`download-installed-${asset.asset_id}`}>
                        <ShieldCheck size={13} color="var(--stream-pass)" /> Installed
                      </span>
                      {props.onToggleAssetEnabled && (
                        <div style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                          <span className="muted" style={{ fontSize: 11 }}>
                            {asset.enabled === false ? "Off" : "Active"}
                          </span>
                          <button
                            type="button"
                            role="switch"
                            aria-checked={asset.enabled !== false}
                            aria-label={`Use ${asset.title} during analysis`}
                            className="mac-switch"
                            data-testid={`model-enable-toggle-${asset.asset_id}`}
                            onClick={() => void props.onToggleAssetEnabled?.(asset.asset_id, asset.enabled === false)}
                          >
                            <span className="mac-switch-knob" />
                          </button>
                        </div>
                      )}
                    </div>
                  ) : asset.status === "downloading" ? (
                    <button type="button" className="btn" onClick={() => void props.onPauseDownload(asset.asset_id)}>
                      <Pause size={13} /> Pause
                    </button>
                  ) : asset.status === "verifying" ? (
                    <span className="chip">
                      <CheckCircle2 size={13} /> Verifying SHA-256...
                    </span>
                  ) : (
                    <button
                      type="button"
                      className="btn btn-primary"
                      data-testid={`download-start-${asset.asset_id}`}
                      onClick={() => void props.onStartDownload(asset)}
                    >
                      {asset.status === "paused" ? <Play size={13} /> : <Download size={13} />}
                      {asset.status === "paused" ? (asset.error_message ? "Retry" : "Resume") : "Download"}
                    </button>
                  )}
                </div>

                <div style={{ display: "flex", alignItems: "center", gap: 10 }}>
                  <div className="progress-track" style={{ flex: 1 }}>
                    <div
                      className={`progress-fill ${isBusy ? "active" : ""}`}
                      data-testid={`download-bar-${asset.asset_id}`}
                      style={{ width: `${asset.pct}%` }}
                    />
                  </div>
                  <span className="mono-num muted" style={{ fontSize: 11.5, minWidth: 38, textAlign: "right" }}>
                    {Math.round(asset.pct)}%
                  </span>
                </div>
                {asset.error_message && asset.status !== "installed" && (
                  <div
                    data-testid={`download-error-${asset.asset_id}`}
                    style={{ marginTop: 6, fontSize: 11.5, color: "#FF6B57", wordBreak: "break-word" }}
                  >
                    {asset.error_message}
                  </div>
                )}
              </div>
            );
          })}
        </div>
    </ModalShell>
  );
}
