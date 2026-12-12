import { CheckCircle2, Download, PackagePlus, Pause, Play, ShieldCheck, X } from "lucide-react";
import type { DownloadAsset, PipelineProgressState } from "../types/plantmatics";

interface DownloadsCenterModalProps {
  open: boolean;
  assets: DownloadAsset[];
  pipelineProgress: PipelineProgressState;
  onStartDownload: (asset: DownloadAsset) => Promise<void>;
  onPauseDownload: (assetId: string) => Promise<void>;
  onOpenInstallWizard: () => void;
  onClose: () => void;
}

export function DownloadsCenterModal(props: DownloadsCenterModalProps) {
  if (!props.open) return null;

  return (
    <div
      className="modal-backdrop"
      role="dialog"
      aria-modal="true"
      aria-label="Downloads and Background Activity"
      data-testid="downloads-modal"
      onClick={props.onClose}
    >
      <div className="modal-card" style={{ width: "min(680px, 92vw)" }} onClick={(e) => e.stopPropagation()}>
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

        {(props.pipelineProgress.active || props.pipelineProgress.completed) && (
          <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", marginBottom: 14 }}>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 6 }}>
              <strong>Analysis Pipeline Progress</strong>
              <span className="mono-num" style={{ color: "var(--accent-botanical)", fontWeight: 600 }}>
                {props.pipelineProgress.pct}%
              </span>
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
                    <div style={{ fontWeight: 600, fontSize: 13.5 }}>{asset.title}</div>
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
                    <span className="chip active" data-testid={`download-installed-${asset.asset_id}`}>
                      <ShieldCheck size={13} color="var(--stream-pass)" /> Installed
                    </span>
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
                      {asset.status === "paused" ? "Resume" : "Download"}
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
              </div>
            );
          })}
        </div>
      </div>
    </div>
  );
}
