import { useEffect, useState } from "react";
import { AlertTriangle, Copy, RefreshCw } from "lucide-react";

interface StartupSplashOverlayProps {
  backendHealthy: boolean;
  onRetry: () => void;
}

interface NativeBackendConfig {
  startup_phase?: string;
  startup_error?: string | null;
  embedded_runtime?: boolean;
}

export function StartupSplashOverlay(props: StartupSplashOverlayProps) {
  const [visible, setVisible] = useState(false);
  const [phase, setPhase] = useState("Starting local scientific compute engine...");
  const [errorMsg, setErrorMsg] = useState<string | null>(null);
  const [copied, setCopied] = useState(false);

  useEffect(() => {
    if (props.backendHealthy) {
      setVisible(false);
      setErrorMsg(null);
      return;
    }
    const win = window as unknown as {
      __TAURI_INTERNALS__?: {
        invoke?: (cmd: string) => Promise<NativeBackendConfig>;
      };
    };
    const isTauri = Boolean(win.__TAURI_INTERNALS__?.invoke);
    const delayTimer = window.setTimeout(() => setVisible(true), isTauri ? 180 : 1200);

    let active = true;
    const pollNative = async () => {
      if (!active || !win.__TAURI_INTERNALS__?.invoke) return;
      try {
        const cfg = await win.__TAURI_INTERNALS__.invoke("get_backend_config");
        if (!active || !cfg) return;
        if (cfg.startup_phase && cfg.startup_phase !== "ready") {
          setPhase(cfg.startup_phase);
          setVisible(true);
        }
        if (cfg.startup_error) {
          setErrorMsg(cfg.startup_error);
          setVisible(true);
        }
      } catch {
        // ignore outside Tauri
      }
    };

    void pollNative();
    const interval = window.setInterval(() => void pollNative(), 450);
    return () => {
      active = false;
      window.clearTimeout(delayTimer);
      window.clearInterval(interval);
    };
  }, [props.backendHealthy]);

  if (props.backendHealthy || !visible) return null;

  async function copyDiag() {
    const payload = `Plantmatics Startup Phase: ${phase}\nError: ${errorMsg || "Backend health timeout"}`;
    try {
      await navigator.clipboard.writeText(payload);
      setCopied(true);
      window.setTimeout(() => setCopied(false), 2000);
    } catch {
      // clipboard blocked
    }
  }

  return (
    <div className="modal-backdrop" role="dialog" aria-modal="true" aria-label="Plantmatics Engine Startup" data-testid="startup-splash-overlay" style={{ zIndex: 999 }}>
      <div className="modal-card" style={{ width: "min(500px, 92vw)", textAlign: "center", padding: 24, display: "grid", gap: 14 }}>
        <div style={{ display: "flex", justifyContent: "center" }}>
          <div className="brand-mark" style={{ width: 52, height: 52, borderRadius: 14 }}>
            <img src="/plantmatics-logo.png" alt="Plantmatics" className="brand-mark-img" />
          </div>
        </div>
        <div>
          <h2 style={{ margin: 0, fontSize: 19, fontWeight: 750 }}>Plantmatics Studio</h2>
          <p className="muted" style={{ margin: "6px 0 0", fontSize: 12.5 }} data-testid="startup-phase-text">
            {errorMsg ? "Embedded scientific runtime could not start." : phase}
          </p>
        </div>

        {!errorMsg ? (
          <div style={{ display: "grid", gap: 6 }}>
            <div className="progress-track" style={{ height: 8 }}>
              <div className="progress-fill active" style={{ width: "68%" }} />
            </div>
            <div className="muted" style={{ fontSize: 11.5 }}>
              First-launch unpacking of Python 3.12, R 4.5, and GDAL may take 30–90 seconds once per version.
            </div>
          </div>
        ) : (
          <div style={{ textAlign: "left", display: "grid", gap: 8 }}>
            <div className="guardrail-banner err" style={{ marginBottom: 0, fontSize: 12 }}>
              <AlertTriangle size={15} />
              <span style={{ wordBreak: "break-word" }}>{errorMsg}</span>
            </div>
            <div style={{ display: "flex", justifyContent: "flex-end", gap: 8 }}>
              <button type="button" className="btn" onClick={() => void copyDiag()}>
                <Copy size={13} /> {copied ? "Copied!" : "Copy Diagnostics"}
              </button>
              <button type="button" className="btn btn-primary" onClick={props.onRetry}>
                <RefreshCw size={13} /> Retry Connection
              </button>
            </div>
          </div>
        )}
      </div>
    </div>
  );
}
