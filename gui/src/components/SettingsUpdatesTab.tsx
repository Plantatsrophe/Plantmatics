import { useEffect, useState } from "react";
import { ArrowDownCircle, CheckCircle2, ExternalLink, RefreshCw, RotateCcw, ShieldCheck, Sparkles } from "lucide-react";
import { apiClient } from "../api/client";
import type { AppUpdateStatus } from "../types/plantmatics";
import { isTauriDesktop, openExternalUrl, restartDesktopApp } from "../utils/nativeFiles";

interface SettingsUpdatesTabProps {
  status: AppUpdateStatus | null;
  onStatusChange: (next: AppUpdateStatus) => void;
  onToast: (msg: string, kind?: "success" | "error" | "info") => void;
}

export function SettingsUpdatesTab(props: SettingsUpdatesTabProps) {
  const [checking, setChecking] = useState(false);
  const [restarting, setRestarting] = useState(false);
  const [nativeDownloading, setNativeDownloading] = useState(false);
  const [nativeProg, setNativeProg] = useState<{ downloaded: number; total: number } | null>(null);
  const [feedDraft, setFeedDraft] = useState(props.status?.feed_url || "");
  const [feedErr, setFeedErr] = useState("");

  useEffect(() => {
    setFeedDraft(props.status?.feed_url || "");
  }, [props.status?.feed_url]);

  const isDownloading =
    nativeDownloading || props.status?.state === "downloading" || props.status?.state === "verifying";

  useEffect(() => {
    if (!isDownloading) return;
    const id = window.setInterval(() => {
      if (nativeDownloading) {
        const t = (window as unknown as {
          __TAURI_INTERNALS__?: {
            invoke?: (c: string) => Promise<{ active?: boolean; downloaded?: number; total?: number }>;
          };
        }).__TAURI_INTERNALS__;
        if (t?.invoke) {
          void t
            .invoke("get_native_update_progress")
            .then((p) => {
              if (p && typeof p.downloaded === "number") {
                setNativeProg({ downloaded: p.downloaded, total: Number(p.total || 0) });
              }
            })
            .catch(() => undefined);
        }
      }
      void apiClient.getUpdateStatus().then(props.onStatusChange).catch(() => undefined);
    }, 450);
    return () => window.clearInterval(id);
  }, [isDownloading, nativeDownloading, props.onStatusChange]);

  async function handleCheckNow() {
    setChecking(true);
    setFeedErr("");
    try {
      const next = await apiClient.checkForUpdates();
      props.onStatusChange(next);
      if (next.update_available) {
        props.onToast(`Update v${next.latest_version} is available.`);
      } else if (next.state === "up_to_date") {
        props.onToast("Plantmatics is up to date.");
      } else if (next.state === "airgapped") {
        props.onToast("Update check skipped: air-gapped offline build.");
      } else if (next.state === "error") {
        props.onToast(`Update check failed: ${next.error_message || "could not reach update feed."}`);
      }
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setFeedErr(em);
      props.onToast(`Update check failed: ${em}`);
    } finally {
      setChecking(false);
    }
  }

  async function handlePrefPatch(patch: {
    channel?: "stable" | "beta";
    auto_check?: boolean;
    auto_download?: boolean;
    feed_url?: string;
    skipped_version?: string;
  }) {
    setFeedErr("");
    try {
      const next = await apiClient.saveUpdatePreferences(patch);
      props.onStatusChange(next);
      props.onToast("Saved update preferences.");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setFeedErr(em);
      props.onToast(`Failed to save update preferences: ${em}`);
    }
  }

  async function handleDownload() {
    if (nativeDownloading || isDownloading) return;
    setFeedErr("");
    setNativeDownloading(true);
    setNativeProg({ downloaded: 0, total: 0 });
    try {
      const t = (window as unknown as { __TAURI_INTERNALS__?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }).__TAURI_INTERNALS__;
      if (t?.invoke) {
        props.onToast(`Preparing Plantmatics v${props.status?.latest_version || ""} update download...`, "info");
        const nativeRes = await t
          .invoke("check_and_install_native_update", { channel: props.status?.channel || "stable" })
          .catch(() => "FALLBACK_TARBALL");
        if (nativeRes === "IN_PROGRESS") {
          props.onToast("An update download is already in progress.", "info");
          return;
        }
        if (typeof nativeRes === "string" && nativeRes.startsWith("INSTALLED:")) {
          props.onToast("Verified native binary update installed; restarting Plantmatics Studio...", "success");
          return;
        }
      }
      const next = await apiClient.downloadAppUpdate();
      props.onStatusChange(next);
      props.onToast(`Downloading Plantmatics v${next.latest_version} (UI + Backend)...`, "info");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setFeedErr(em);
      props.onToast(`Update download failed: ${em}`);
    } finally {
      setNativeDownloading(false);
      setNativeProg(null);
    }
  }

  async function handleRestartApp() {
    if (restarting) return;
    setRestarting(true);
    setFeedErr("");
    if (isTauriDesktop()) {
      try {
        props.onToast("Restarting Plantmatics Studio to activate the verified update...", "info");
        await restartDesktopApp();
        return;
      } catch (err) {
        const em = err instanceof Error ? err.message : String(err);
        setRestarting(false);
        const isLegacyAcl = em.toLowerCase().includes("not allowed by acl");
        const msg = isLegacyAcl
          ? "Update verified and staged! Close and reopen Plantmatics once to activate it, then install the updated desktop package below so future updates restart automatically."
          : `Could not auto-restart (${em}). Close and reopen Plantmatics to complete the update.`;
        setFeedErr(msg);
        props.onToast(msg, "info");
        return;
      }
    }
    setRestarting(false);
    props.onToast("Verified update staged. Please restart Plantmatics to activate it.", "info");
  }

  async function handleApply() {
    if (restarting) return;
    setFeedErr("");
    try {
      const next = await apiClient.applyStagedUpdate();
      props.onStatusChange(next);
      if (isTauriDesktop()) {
        await handleRestartApp();
      } else {
        props.onToast(`Verified v${next.latest_version} staged for restart.`);
      }
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setFeedErr(em);
      props.onToast(`Failed to stage update: ${em}`);
    }
  }

  const st = props.status;
  if (!st) {
    return <div className="muted">Loading application update status...</div>;
  }

  const badgeTone =
    st.state === "ready_to_restart" || st.state === "up_to_date"
      ? "pass"
      : st.state === "update_available" || st.state === "downloading"
        ? "info"
        : st.state === "error"
          ? "conflict"
          : "caution";

  const badgeLabel =
    st.state === "up_to_date"
      ? "Up to Date"
      : st.state === "update_available"
        ? `Update Available: v${st.latest_version}`
        : st.state === "downloading"
          ? `Downloading v${st.latest_version}...`
          : st.state === "ready_to_restart"
            ? st.pending_restart
              ? "Ready on Restart"
              : "Verified & Ready"
            : st.state === "airgapped"
              ? "Air-Gapped Offline"
              : st.state === "error"
                ? "Check Error"
                : "Ready to Check";

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14 }} data-testid="settings-updates-pane">
      <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 14 }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "flex-start", gap: 10, flexWrap: "wrap" }}>
          <div>
            <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
              <strong style={{ fontSize: 15 }} data-testid="updates-current-version">
                Plantmatics Studio v{st.current_version}
              </strong>
              <span className={`status-badge ${badgeTone}`} data-testid="updates-status-badge">
                {badgeLabel}
              </span>
            </div>
            <div className="muted" style={{ fontSize: 12, marginTop: 4 }}>
              Flavor: {st.app_flavor === "offline" ? "Air-Gapped Offline" : "Fast Core"} • Platform: {st.platform}
              {st.shell_version ? ` • Shell: v${st.shell_version}` : ""}
              {st.last_checked_utc ? ` • Checked ${st.last_checked_utc.replace("T", " ").replace("Z", " UTC")}` : ""}
            </div>
          </div>

          <button
            type="button"
            className="btn btn-primary"
            data-testid="updates-check-btn"
            disabled={checking || isDownloading || restarting}
            onClick={() => void handleCheckNow()}
          >
            <RefreshCw size={14} />
            {checking ? "Checking..." : "Check for Updates"}
          </button>
        </div>

        {(st.shell_outdated || (isTauriDesktop() && !st.shell_version)) && (
          <div
            className="panel-card"
            data-testid="updates-shell-outdated-banner"
            style={{
              marginTop: 10,
              padding: "10px 12px",
              background: "rgba(86, 180, 233, 0.08)",
              borderColor: "rgba(86, 180, 233, 0.35)",
              boxShadow: "none",
              display: "flex",
              alignItems: "center",
              justifyContent: "space-between",
              gap: 10,
              flexWrap: "wrap",
            }}
          >
            <div style={{ fontSize: 12, lineHeight: 1.45, flex: "1 1 260px" }}>
              <strong>Desktop Shell Update Recommended</strong>{" "}
              <span className="muted">
                {st.shell_version
                  ? `Installed desktop shell is v${st.shell_version} while the active app runtime is v${st.current_version}.`
                  : `Your installed desktop package is an older binary shell than v${st.current_version}.`}{" "}
                Install the latest system package (.deb / .rpm / installer) once to activate native portrait full-screen and one-click auto-restart fixes.
              </span>
            </div>
            <button
              type="button"
              className="btn"
              data-testid="updates-download-shell-btn"
              onClick={() => void openExternalUrl(st.native_release_url || "https://github.com/Plantatsrophe/Plantmatics/releases")}
            >
              <ExternalLink size={13} /> Download Desktop Package
            </button>
          </div>
        )}

        {(st.error_message || feedErr) && (
          <div className="guardrail-banner err" role="alert" data-testid="updates-error-banner" style={{ marginTop: 10, marginBottom: 0 }}>
            {feedErr || st.error_message}
          </div>
        )}
      </div>

      {(st.update_available || st.state === "downloading" || st.state === "ready_to_restart") && (
        <div
          className="panel-card"
          data-testid="updates-available-card"
          style={{
            background: "var(--accent-soft)",
            borderColor: "var(--accent-botanical)",
            boxShadow: "none",
            padding: 14,
            display: "flex",
            flexDirection: "column",
            gap: 10,
          }}
        >
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
            <strong style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 14 }}>
              <Sparkles size={15} color="var(--accent-botanical)" />
              Plantmatics v{st.latest_version} Available
            </strong>
            {st.pub_date && <span className="mono-num muted" style={{ fontSize: 11.5 }}>{st.pub_date.slice(0, 10)}</span>}
          </div>

          {st.release_notes && (
            <div style={{ fontSize: 12.5, lineHeight: 1.5 }} data-testid="updates-release-notes">
              {st.release_notes}
            </div>
          )}

          {(nativeDownloading || st.state === "downloading" || st.state === "ready_to_restart") && (() => {
            const useNative = nativeDownloading && st.state !== "downloading" && st.state !== "ready_to_restart";
            const dlMb = useNative ? (nativeProg?.downloaded || 0) / (1024 * 1024) : st.downloaded_mb;
            const totMb = useNative ? (nativeProg?.total || 0) / (1024 * 1024) : st.total_mb;
            const pctVal = useNative
              ? (totMb > 0 ? Math.min(99, Math.round((dlMb / totMb) * 100)) : 5)
              : Math.round(st.download_pct);
            return (
              <div>
                <div style={{ display: "flex", justifyContent: "space-between", fontSize: 11.5, marginBottom: 5 }}>
                  <span className="muted">
                    {st.state === "ready_to_restart"
                      ? "SHA-256 Cryptographic Verification Passed"
                      : useNative
                        ? totMb > 0
                          ? `Downloading signed native installer (${dlMb.toFixed(1)} / ${totMb.toFixed(1)} MB)`
                          : "Contacting update server & verifying release package..."
                        : `Downloading verified update package (${dlMb.toFixed(2)} / ${totMb.toFixed(2)} MB)`}
                  </span>
                  <span className="mono-num" style={{ fontWeight: 600 }}>
                    {useNative && totMb <= 0 ? "..." : `${pctVal}%`}
                  </span>
                </div>
                <div className="progress-track" data-testid="updates-download-progress">
                  <div className={`progress-fill ${isDownloading ? "active" : ""}`} style={{ width: `${pctVal}%` }} />
                </div>
              </div>
            );
          })()}

          <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
            {st.state === "update_available" && (
              <>
                <button
                  type="button"
                  className="btn btn-primary"
                  data-testid="updates-download-btn"
                  disabled={nativeDownloading || isDownloading}
                  onClick={() => void handleDownload()}
                >
                  <ArrowDownCircle size={14} /> {nativeDownloading ? "Downloading Update..." : "Download Update"}
                </button>
                <button
                  type="button"
                  className="btn btn-ghost"
                  data-testid="updates-skip-btn"
                  onClick={() => void handlePrefPatch({ skipped_version: st.latest_version })}
                >
                  Skip This Version
                </button>
              </>
            )}

            {st.state === "ready_to_restart" && !st.pending_restart && (
              <button
                type="button"
                className="btn btn-primary"
                data-testid="updates-apply-btn"
                disabled={restarting}
                onClick={() => void handleApply()}
              >
                <RotateCcw size={14} /> {restarting ? "Restarting Plantmatics Studio..." : "Restart & Install Update"}
              </button>
            )}

            {st.pending_restart && (
              <>
                <span className="status-badge pass" data-testid="updates-pending-restart-banner">
                  <CheckCircle2 size={13} /> Verified v{st.latest_version} staged (UI + Backend) and ready on next restart
                </span>
                <button
                  type="button"
                  className="btn btn-primary"
                  data-testid="updates-restart-now-btn"
                  disabled={restarting}
                  onClick={() => void handleRestartApp()}
                >
                  <RotateCcw size={14} /> {restarting ? "Restarting..." : "Restart Now"}
                </button>
              </>
            )}

            {st.sha256_verified && (
              <span className="chip">
                <ShieldCheck size={12} color="var(--stream-pass)" /> SHA-256 Verified
              </span>
            )}
          </div>
        </div>
      )}

      <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 14, display: "flex", flexDirection: "column", gap: 12 }}>
        <div>
          <div style={{ fontWeight: 600, fontSize: 13, marginBottom: 6 }}>Release Channel</div>
          <div style={{ display: "flex", gap: 8 }}>
            {(["stable", "beta"] as const).map((ch) => (
              <button
                key={ch}
                type="button"
                data-testid={`updates-channel-${ch}`}
                className={`chip ${st.channel === ch ? "active" : ""}`}
                onClick={() => void handlePrefPatch({ channel: ch })}
              >
                {ch === "stable" ? "Stable (Recommended)" : "Beta / Early Access"}
              </button>
            ))}
          </div>
        </div>

        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10 }}>
          <div>
            <div style={{ fontWeight: 600, fontSize: 12.5 }}>Check for updates automatically</div>
            <div className="muted" style={{ fontSize: 11.5 }}>Checks signed release feeds quietly on app launch (disabled when air-gapped)</div>
          </div>
          <button
            type="button"
            role="switch"
            aria-checked={st.auto_check}
            aria-label="Check for updates automatically"
            className="mac-switch"
            data-testid="updates-toggle-autocheck"
            onClick={() => void handlePrefPatch({ auto_check: !st.auto_check })}
          >
            <span className="mac-switch-knob" />
          </button>
        </div>

        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10 }}>
          <div>
            <div style={{ fontWeight: 600, fontSize: 12.5 }}>Download verified updates in background</div>
            <div className="muted" style={{ fontSize: 11.5 }}>Stages SHA-256 verified updates automatically so restart is instant</div>
          </div>
          <button
            type="button"
            role="switch"
            aria-checked={st.auto_download}
            aria-label="Download verified updates in background"
            className="mac-switch"
            data-testid="updates-toggle-autodownload"
            onClick={() => void handlePrefPatch({ auto_download: !st.auto_download })}
          >
            <span className="mac-switch-knob" />
          </button>
        </div>

        <label style={{ display: "grid", gap: 5 }}>
          <span className="muted" style={{ fontSize: 12 }}>Custom Update Feed URL (Optional Lab / Institutional Mirror)</span>
          <div style={{ display: "flex", gap: 8 }}>
            <input
              className="input-ctrl"
              style={{ flex: 1 }}
              data-testid="updates-feed-url-input"
              placeholder={st.effective_feed_url}
              value={feedDraft}
              onChange={(e) => setFeedDraft(e.target.value)}
            />
            <button
              type="button"
              className="btn"
              data-testid="updates-save-feed-btn"
              onClick={() => void handlePrefPatch({ feed_url: feedDraft.trim() })}
            >
              Save Feed
            </button>
          </div>
        </label>
      </div>
    </div>
  );
}
