import { ArrowDownCircle, ExternalLink, ShieldCheck } from "lucide-react";
import { apiClient } from "../api/client";
import type { AppUpdateStatus } from "../types/plantmatics";
import { isTauriDesktop, openExternalUrl } from "../utils/nativeFiles";

interface NativeShellUpdateCardProps {
  status: AppUpdateStatus;
  onStatusChange: (next: AppUpdateStatus) => void;
  onToast: (msg: string, kind?: "success" | "error" | "info") => void;
}

export function NativeShellUpdateCard({ status: st, onStatusChange, onToast }: NativeShellUpdateCardProps) {
  const nsu = st.native_shell_update;
  const activeStates = new Set(["downloading", "verifying", "installing", "relaunching"]);
  const isWorking = Boolean(nsu && activeStates.has(nsu.state));
  const hasFeedback = Boolean(nsu && (nsu.state === "error" || nsu.state === "cancelled" || nsu.state === "installed"));
  const handledByPrimaryUpdate = Boolean(st.update_available && st.native_shell_supported && !st.airgapped_mode && !isWorking && !hasFeedback);
  const shouldShow = Boolean(!handledByPrimaryUpdate && (st.shell_outdated || isWorking || hasFeedback || (isTauriDesktop() && !st.shell_version)));
  if (!shouldShow) return null;

  const targetVer = nsu?.target_version || st.current_version;
  const canOneClick = Boolean(st.native_shell_supported && !st.airgapped_mode);

  async function handleOneClickShellUpgrade() {
    if (isWorking) return;
    try {
      const next = await apiClient.installNativeShellUpdate(targetVer);
      onStatusChange(next);
      onToast(
        `Downloading SHA-256 verified desktop package for v${targetVer}. Ubuntu/Linux will prompt for your password when ready to install.`,
        "info",
      );
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      onToast(`Desktop shell upgrade could not start: ${em}`, "error");
    }
  }

  return (
    <div
      className="panel-card"
      data-testid="updates-shell-outdated-banner"
      style={{
        marginTop: 10,
        padding: "11px 13px",
        background: "rgba(86, 180, 233, 0.08)",
        borderColor: "rgba(86, 180, 233, 0.38)",
        boxShadow: "none",
        display: "flex",
        flexDirection: "column",
        gap: 9,
      }}
    >
      <div style={{ display: "flex", alignItems: "flex-start", justifyContent: "space-between", gap: 10, flexWrap: "wrap" }}>
        <div style={{ fontSize: 12, lineHeight: 1.48, flex: "1 1 260px" }}>
          <strong>Desktop Shell Update (v{targetVer})</strong>{" "}
          <span className="muted">
            {st.shell_version
              ? `Installed desktop shell is v${st.shell_version} (this release requires v${st.min_shell_version || st.current_version}+).`
              : `Your installed desktop binary is older than v${st.min_shell_version || st.current_version}.`}{" "}
            Upgrading updates native desktop shell and runtime support in one step.
          </span>
        </div>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          {canOneClick && (
            <button
              type="button"
              className="btn btn-primary"
              data-testid="updates-install-shell-btn"
              disabled={isWorking}
              onClick={() => void handleOneClickShellUpgrade()}
            >
              <ArrowDownCircle size={13} />
              {nsu?.state === "installing"
                ? "Waiting for Password Prompt..."
                : nsu?.state === "relaunching"
                  ? "Relaunching Studio..."
                  : isWorking
                    ? `Downloading (${Math.round(nsu?.pct || 0)}%)...`
                    : `Upgrade Desktop Shell (v${targetVer})`}
            </button>
          )}
          <button
            type="button"
            className="btn btn-ghost"
            data-testid="updates-download-shell-btn"
            onClick={() => void openExternalUrl(st.native_release_url || "https://github.com/Plantatsrophe/Plantmatics/releases")}
          >
            <ExternalLink size={13} /> {canOneClick ? "Manual Download" : "Download Desktop Package"}
          </button>
        </div>
      </div>

      {nsu && (isWorking || nsu.state === "installed") && (
        <div>
          <div style={{ display: "flex", justifyContent: "space-between", fontSize: 11.5, marginBottom: 4, gap: 8 }}>
            <span className="muted">
              {nsu.message || `Downloading ${nsu.asset_name}...`}
              {nsu.state === "downloading" && nsu.total_mb > 0
                ? ` (${nsu.downloaded_mb.toFixed(1)} / ${nsu.total_mb.toFixed(1)} MB)`
                : ""}
            </span>
            <span className="mono-num" style={{ fontWeight: 600 }}>{Math.round(nsu.pct)}%</span>
          </div>
          <div className="progress-track" data-testid="updates-shell-progress">
            <div className={`progress-fill ${isWorking ? "active" : ""}`} style={{ width: `${Math.max(3, Math.round(nsu.pct))}%` }} />
          </div>
        </div>
      )}

      {nsu && (nsu.state === "error" || nsu.state === "cancelled") && nsu.error_message && (
        <div
          className={nsu.state === "cancelled" ? "muted" : "guardrail-banner err"}
          role="alert"
          data-testid="updates-shell-error"
          style={{ marginTop: 0, marginBottom: 0, fontSize: 12 }}
        >
          {nsu.error_message}
        </div>
      )}

      {nsu?.sha256_verified && (
        <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
          <span className="chip">
            <ShieldCheck size={12} color="var(--stream-pass)" /> SHA-256 Verified ({nsu.asset_name})
          </span>
        </div>
      )}
    </div>
  );
}
