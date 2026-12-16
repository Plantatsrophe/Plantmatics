import { useEffect, useState } from "react";
import { CheckCircle2, Cpu, ShieldAlert, Zap } from "lucide-react";
import { studioRuntimeApi } from "../api/studioRuntimeApi";
import type { GpuRuntimeStatus } from "../types/plantmatics";

export type { GpuRuntimeStatus };

interface SettingsGpuAccelCardProps {
  onStatusChanged?: () => void;
  onToast?: (msg: string) => void;
}

export function SettingsGpuAccelCard(props: SettingsGpuAccelCardProps) {
  const [status, setStatus] = useState<GpuRuntimeStatus | null>(null);
  const [busy, setBusy] = useState(false);

  async function refreshStatus() {
    try {
      setStatus(await studioRuntimeApi.getGpuRuntime());
    } catch {
      // backend offline
    }
  }

  useEffect(() => {
    void refreshStatus();
  }, []);

  useEffect(() => {
    if (!status || (status.job_state !== "installing" && status.job_state !== "verifying")) return;
    const tid = window.setInterval(() => void refreshStatus(), 1200);
    return () => window.clearInterval(tid);
  }, [status?.job_state]);

  async function handleEnable(backend = "auto") {
    setBusy(true);
    try {
      const data = await studioRuntimeApi.enableGpuRuntime(backend);
      setStatus(data);
      props.onStatusChanged?.();
      props.onToast?.(data.message);
    } catch (err) {
      props.onToast?.(err instanceof Error ? err.message : "Failed to enable GPU acceleration.");
    } finally {
      setBusy(false);
    }
  }

  async function handleDisable() {
    setBusy(true);
    try {
      const data = await studioRuntimeApi.disableGpuRuntime();
      setStatus(data);
      props.onStatusChanged?.();
      props.onToast?.(data.message);
    } finally {
      setBusy(false);
    }
  }

  const working = busy || status?.job_state === "installing" || status?.job_state === "verifying";
  const active = Boolean(status?.gpu_enabled || (status?.job_state === "active" && status?.configured_provider !== "cpu"));
  const canUpgradeCuda = Boolean(active && status?.needs_provisioning && !status?.airgapped);

  return (
    <div
      className="panel-card"
      data-testid="settings-gpu-accel-card"
      style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 8 }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
        <div style={{ minWidth: 0 }}>
          <strong style={{ fontSize: 13, display: "inline-flex", alignItems: "center", gap: 6 }}>
            <Zap size={14} color="var(--accent-botanical)" /> Vision GPU Acceleration (Auto GPU-First)
          </strong>
          <div className="muted" data-testid="gpu-accel-detected-label" style={{ fontSize: 11.5 }}>
            {status ? `${status.detected_gpu} • Package: ${status.recommended_package}` : "Probing CUDA / DirectML / CoreML / ROCm support..."}
          </div>
        </div>
        <div style={{ display: "inline-flex", gap: 6, alignItems: "center", flexWrap: "wrap" }}>
          {active ? (
            <>
              <span className="status-badge pass" data-testid="gpu-accel-active-badge">
                <CheckCircle2 size={11} /> {status?.accelerator_badge || `Auto • GPU (${status?.recommended_backend.toUpperCase()})`}
              </span>
              {canUpgradeCuda && (
                <button
                  type="button"
                  className="btn btn-primary"
                  data-testid="gpu-accel-upgrade-btn"
                  disabled={working}
                  style={{ padding: "4px 9px", fontSize: 11.5 }}
                  onClick={() => void handleEnable("auto")}
                >
                  <Zap size={12} /> Install {status?.recommended_backend.toUpperCase()} Runtime
                </button>
              )}
              {!status?.built_in_automatic && (
                <button
                  type="button"
                  className="btn"
                  data-testid="gpu-accel-disable-btn"
                  disabled={working}
                  style={{ padding: "4px 9px", fontSize: 11.5 }}
                  onClick={() => void handleDisable()}
                >
                  <Cpu size={12} /> Force CPU Only
                </button>
              )}
            </>
          ) : (
            <button
              type="button"
              className="btn btn-primary"
              data-testid="gpu-accel-enable-btn"
              disabled={working || !status || (!status.can_enable && !status.built_in_automatic) || (status.airgapped && Boolean(status.needs_provisioning))}
              style={{ padding: "4px 10px", fontSize: 11.5 }}
              onClick={() => void handleEnable("auto")}
            >
              <Zap size={12} /> {working ? "Installing GPU Runtime..." : status?.configured_provider === "cpu" ? "Restore Auto (GPU)" : "Enable Auto GPU"}
            </button>
          )}
        </div>
      </div>

      {status && (status.job_state === "installing" || status.job_state === "verifying") && (
        <div style={{ display: "grid", gap: 4 }}>
          <div style={{ height: 6, borderRadius: 999, background: "var(--border-subtle)", overflow: "hidden" }}>
            <div style={{ width: `${Math.max(8, status.progress_pct)}%`, height: "100%", background: "var(--accent-botanical)", transition: "width 240ms ease" }} />
          </div>
          <span className="muted" style={{ fontSize: 11 }}>{status.message}</span>
        </div>
      )}

      {status && status.job_state !== "installing" && status.job_state !== "verifying" && (
        <div className="muted" data-testid="gpu-accel-status-msg" style={{ fontSize: 11.5, display: "flex", alignItems: "center", gap: 6 }}>
          {status.last_error && <ShieldAlert size={13} color="var(--stream-caution)" />}
          <span>{status.airgapped && status.needs_provisioning ? "Air-gapped mode active: GPU wheel downloads disabled; existing runtime remains active." : status.message}</span>
        </div>
      )}
    </div>
  );
}
