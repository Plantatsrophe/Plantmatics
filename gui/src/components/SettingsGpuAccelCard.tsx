import { useEffect, useState } from "react";
import { CheckCircle2, Cpu, ShieldAlert, Zap } from "lucide-react";
import { apiClient } from "../api/client";

export interface GpuRuntimeStatus {
  os: string;
  arch: string;
  detected_gpu: string;
  recommended_backend: string;
  recommended_package: string;
  built_in_automatic: boolean;
  can_enable: boolean;
  gpu_provider_active: boolean;
  active_providers: string[];
  airgapped: boolean;
  gpu_enabled: boolean;
  configured_provider: string;
  job_state: "idle" | "installing" | "verifying" | "active" | "cpu_fallback" | "error";
  progress_pct: number;
  message: string;
  last_error: string;
  target_package: string;
  restart_required: boolean;
}

interface SettingsGpuAccelCardProps {
  onStatusChanged?: () => void;
  onToast?: (msg: string) => void;
}

function buildHeaders(json = true): Record<string, string> {
  const { apiToken } = apiClient.getConnection();
  const h: Record<string, string> = {};
  if (json) h["Content-Type"] = "application/json";
  if (apiToken) h.Authorization = `Bearer ${apiToken}`;
  return h;
}

function apiUrl(path: string): string {
  return `${apiClient.getConnection().baseUrl}${path}`;
}

export function SettingsGpuAccelCard(props: SettingsGpuAccelCardProps) {
  const [status, setStatus] = useState<GpuRuntimeStatus | null>(null);
  const [busy, setBusy] = useState(false);

  async function refreshStatus() {
    try {
      const res = await fetch(apiUrl("/api/v2/compute/gpu-runtime"), { headers: buildHeaders(false) });
      if (res.ok) setStatus((await res.json()) as GpuRuntimeStatus);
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

  async function handleEnable() {
    setBusy(true);
    try {
      const res = await fetch(apiUrl("/api/v2/compute/gpu-runtime/enable"), {
        method: "POST",
        headers: buildHeaders(true),
      });
      const data = await res.json();
      if (!res.ok) throw new Error(data.detail || "Could not enable GPU acceleration.");
      setStatus(data as GpuRuntimeStatus);
      props.onStatusChanged?.();
      props.onToast?.((data as GpuRuntimeStatus).message);
    } catch (err) {
      props.onToast?.(err instanceof Error ? err.message : "Failed to enable GPU acceleration.");
    } finally {
      setBusy(false);
    }
  }

  async function handleDisable() {
    setBusy(true);
    try {
      const res = await fetch(apiUrl("/api/v2/compute/gpu-runtime/disable"), {
        method: "POST",
        headers: buildHeaders(true),
      });
      if (res.ok) {
        const data = (await res.json()) as GpuRuntimeStatus;
        setStatus(data);
        props.onStatusChanged?.();
        props.onToast?.(data.message);
      }
    } finally {
      setBusy(false);
    }
  }

  const working = busy || status?.job_state === "installing" || status?.job_state === "verifying";
  const active = Boolean(status?.gpu_enabled || status?.job_state === "active");

  return (
    <div
      className="panel-card"
      data-testid="settings-gpu-accel-card"
      style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 8 }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
        <div>
          <strong style={{ fontSize: 13, display: "inline-flex", alignItems: "center", gap: 6 }}>
            <Zap size={14} color="var(--accent-botanical)" /> Optional GPU Acceleration (ONNX Runtime)
          </strong>
          <div className="muted" data-testid="gpu-accel-detected-label" style={{ fontSize: 11.5 }}>
            {status ? `${status.detected_gpu} • Package: ${status.recommended_package}` : "Probing CUDA / DirectML / CoreML support..."}
          </div>
        </div>
        <div style={{ display: "inline-flex", gap: 6, alignItems: "center" }}>
          {active ? (
            <>
              <span className="badge-pill" data-testid="gpu-accel-active-badge" style={{ background: "rgba(63,163,122,0.16)", color: "var(--accent-botanical)" }}>
                <CheckCircle2 size={11} /> GPU Active ({status?.recommended_backend.toUpperCase()})
              </span>
              {!status?.built_in_automatic && (
                <button
                  type="button"
                  className="btn"
                  data-testid="gpu-accel-disable-btn"
                  disabled={working}
                  style={{ padding: "4px 9px", fontSize: 11.5 }}
                  onClick={() => void handleDisable()}
                >
                  <Cpu size={12} /> Revert to CPU
                </button>
              )}
            </>
          ) : (
            <button
              type="button"
              className="btn btn-primary"
              data-testid="gpu-accel-enable-btn"
              disabled={working || !status || (!status.can_enable && !status.built_in_automatic) || status.airgapped}
              style={{ padding: "4px 10px", fontSize: 11.5 }}
              onClick={() => void handleEnable()}
            >
              <Zap size={12} /> {working ? "Installing GPU Runtime..." : "Enable GPU Acceleration"}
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
          <span>{status.airgapped && !status.built_in_automatic ? "Air-gapped mode active: GPU wheel downloads disabled; CPU runtime remains active." : status.message}</span>
        </div>
      )}
    </div>
  );
}
