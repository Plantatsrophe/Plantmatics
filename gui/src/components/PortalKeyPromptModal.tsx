import { useState } from "react";
import { CheckCircle2, ClipboardPaste, ExternalLink, Eye, EyeOff, KeyRound, ShieldCheck, X } from "lucide-react";
import { apiClient } from "../api/client";
import type { HarvesterPortalDef } from "../types/harvester";
import { ModalShell } from "./ModalShell";

interface PortalKeyPromptModalProps {
  portal: HarvesterPortalDef | null;
  onClose: () => void;
  onSaved: (portalId: string) => void;
  onSkip: (portalId: string) => void;
  onToast: (msg: string) => void;
}

export function PortalKeyPromptModal(props: PortalKeyPromptModalProps) {
  const [apiKey, setApiKey] = useState("");
  const [username, setUsername] = useState("");
  const [password, setPassword] = useState("");
  const [email, setEmail] = useState("");
  const [showSecret, setShowSecret] = useState(false);
  const [busy, setBusy] = useState(false);
  const [feedback, setFeedback] = useState<{ ok: boolean; msg: string } | null>(null);

  if (!props.portal) return null;
  const portal = props.portal;
  const serviceId = portal.credential_service_id || portal.portal_id;
  const isGbifAcct = serviceId === "gbif_downloads";

  async function handlePaste() {
    try {
      const txt = await navigator.clipboard.readText();
      if (txt.trim()) setApiKey(txt.trim());
    } catch {
      props.onToast("Paste your key directly into the field.");
    }
  }

  async function handleSaveAndTest() {
    setBusy(true);
    setFeedback(null);
    try {
      const payload = isGbifAcct
        ? { username: username.trim(), password: password.trim(), email: email.trim() }
        : portal.credential_fields.includes("token")
          ? { token: apiKey.trim() }
          : { api_key: apiKey.trim() };
      await apiClient.saveHarvesterCredential(serviceId, payload);
      const testRes = await apiClient.testHarvesterCredential(serviceId, true);
      setFeedback({ ok: testRes.ok, msg: testRes.message });
      if (testRes.ok) {
        props.onToast(`Saved and verified ${portal.name} key in your encrypted local vault.`);
        setApiKey("");
        setPassword("");
        props.onSaved(portal.portal_id);
      }
    } catch (err) {
      const em = err instanceof Error ? err.message : "Could not save credential.";
      setFeedback({ ok: false, msg: em });
      props.onToast(`Failed to save credential: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  return (
    <ModalShell
      open={Boolean(props.portal)}
      ariaLabel={`Configure ${portal.name} API Key`}
      testId="portal-key-prompt-modal"
      width="min(560px, 94vw)"
      onClose={props.onClose}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "flex-start", marginBottom: 12 }}>
        <div style={{ display: "flex", gap: 10, alignItems: "center" }}>
          <div style={{ width: 34, height: 34, borderRadius: 10, background: "var(--accent-soft)", display: "grid", placeItems: "center" }}>
            <KeyRound size={17} color="var(--accent-botanical)" />
          </div>
          <div>
            <h2 style={{ margin: 0, fontSize: 16.5, fontWeight: 700 }}>{portal.name}</h2>
            <div className="muted" style={{ fontSize: 12 }}>Free optional personal credential • Encrypted locally on this computer</div>
          </div>
        </div>
        <button type="button" className="icon-btn" aria-label="Close key prompt" onClick={props.onClose}>
          <X size={16} />
        </button>
      </div>

      <div className="panel-card" style={{ padding: 12, boxShadow: "none", background: "var(--bg-canvas)", marginBottom: 12 }}>
        <div style={{ fontSize: 12.5, fontWeight: 600, marginBottom: 6 }}>What this optional connection unlocks</div>
        <div className="muted" style={{ fontSize: 12 }}>{portal.unlock_summary}</div>
      </div>

      <div style={{ marginBottom: 14 }}>
        <div style={{ fontSize: 12.5, fontWeight: 650, marginBottom: 8 }}>3-Step Setup (Free for Researchers)</div>
        <ol style={{ margin: 0, paddingLeft: 18, display: "grid", gap: 5, fontSize: 12.5 }}>
          {portal.setup_steps.map((step, i) => (
            <li key={i} className="muted" style={{ color: "var(--text-primary)" }}>{step}</li>
          ))}
        </ol>
        {portal.signup_url && (
          <a
            href={portal.signup_url}
            target="_blank"
            rel="noreferrer"
            className="btn"
            data-testid="prompt-get-free-key-link"
            style={{ marginTop: 10, display: "inline-flex", textDecoration: "none", fontSize: 12 }}
          >
            <ExternalLink size={13} /> Open Official Key Registration Page
          </a>
        )}
      </div>

      {isGbifAcct ? (
        <div style={{ display: "grid", gap: 9, marginBottom: 12 }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11.5 }}>GBIF Username (not email)</span>
            <input className="input-ctrl" data-testid="prompt-gbif-user" value={username} onChange={(e) => setUsername(e.target.value)} placeholder="e.g. botanist_ncu" />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11.5 }}>GBIF Password</span>
            <input className="input-ctrl" data-testid="prompt-gbif-pwd" type={showSecret ? "text" : "password"} value={password} onChange={(e) => setPassword(e.target.value)} placeholder="Standard GBIF.org password" />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11.5 }}>Notification Email (optional)</span>
            <input className="input-ctrl" value={email} onChange={(e) => setEmail(e.target.value)} placeholder="you@herbarium.org" />
          </label>
        </div>
      ) : (
        <label style={{ display: "grid", gap: 5, marginBottom: 12 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Paste Your {portal.name} API Key</span>
          <div style={{ display: "flex", gap: 6 }}>
            <input
              className="input-ctrl mono-num"
              style={{ flex: 1 }}
              data-testid="prompt-apikey-input"
              type={showSecret ? "text" : "password"}
              value={apiKey}
              onChange={(e) => setApiKey(e.target.value)}
              placeholder="Paste personal API key here..."
            />
            <button type="button" className="icon-btn" title={showSecret ? "Hide key" : "Show key"} onClick={() => setShowSecret((s) => !s)}>
              {showSecret ? <EyeOff size={14} /> : <Eye size={14} />}
            </button>
            <button type="button" className="btn" style={{ padding: "6px 10px", fontSize: 12 }} onClick={() => void handlePaste()}>
              <ClipboardPaste size={13} /> Paste
            </button>
          </div>
        </label>
      )}

      {feedback && (
        <div
          className={`guardrail-banner ${feedback.ok ? "ok" : "err"}`}
          data-testid="prompt-key-feedback"
          style={{ marginBottom: 12, fontSize: 12 }}
        >
          {feedback.ok && <CheckCircle2 size={14} />}
          <span>{feedback.msg}</span>
        </div>
      )}

      <div style={{ display: "flex", justifyContent: "space-between", gap: 8, flexWrap: "wrap", alignItems: "center" }}>
        <button
          type="button"
          className="btn btn-ghost"
          data-testid="prompt-skip-portal-btn"
          onClick={() => props.onSkip(portal.portal_id)}
        >
          Skip & Continue Without {portal.name.split(" ")[0]}
        </button>
        <button
          type="button"
          className="btn btn-primary"
          data-testid="prompt-save-test-key-btn"
          disabled={busy || (isGbifAcct ? !username.trim() || !password.trim() : !apiKey.trim())}
          onClick={() => void handleSaveAndTest()}
        >
          <ShieldCheck size={14} /> {busy ? "Saving & Verifying..." : "Save & Test Key"}
        </button>
      </div>
    </ModalShell>
  );
}
