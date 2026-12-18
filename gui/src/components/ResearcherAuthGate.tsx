import { useEffect, useState } from "react";
import { Lock, ShieldCheck, UserPlus, Users, X } from "lucide-react";
import type { AuthStatusResponse } from "../types/authAndProjectState";

interface ResearcherAuthGateProps {
  open: boolean;
  authStatus: AuthStatusResponse | null;
  mustAuthenticate: boolean;
  onLogin: (payload: { username: string; password: string; stay_signed_in: boolean }) => Promise<unknown>;
  onRegister: (payload: {
    username: string;
    password: string;
    display_name: string;
    curator_orcid: string;
    herbarium_header: string;
    stay_signed_in: boolean;
    migrate_existing_studies: boolean;
  }) => Promise<unknown>;
  onSkipFirstRun: () => void;
  onClose?: () => void;
}

export function ResearcherAuthGate(props: ResearcherAuthGateProps) {
  const { open, authStatus, mustAuthenticate } = props;
  const hasUsers = Boolean(authStatus?.has_users);
  const [mode, setMode] = useState<"login" | "register">(hasUsers ? "login" : "register");
  const [username, setUsername] = useState("");
  const [displayName, setDisplayName] = useState("");
  const [orcid, setOrcid] = useState("");
  const [herbarium, setHerbarium] = useState("");
  const [password, setPassword] = useState("");
  const [confirmPassword, setConfirmPassword] = useState("");
  const [staySignedIn, setStaySignedIn] = useState(false);
  const [migrateLegacy, setMigrateLegacy] = useState(true);
  const [busy, setBusy] = useState(false);
  const [errorMsg, setErrorMsg] = useState("");

  useEffect(() => {
    if (!open || !authStatus) return;
    setMode(authStatus.has_users ? "login" : "register");
    setErrorMsg("");
    setPassword("");
    setConfirmPassword("");
    if (authStatus.has_users && authStatus.profiles.length > 0 && !username) {
      setUsername(authStatus.profiles[0].username);
    }
  }, [open, authStatus?.has_users, authStatus?.profiles.length]);

  if (!open || !authStatus) return null;

  async function handleSubmit(e: React.FormEvent) {
    e.preventDefault();
    setErrorMsg("");
    if (mode === "login") {
      if (!username.trim() || !password) {
        setErrorMsg("Enter your username and password.");
        return;
      }
      setBusy(true);
      try {
        await props.onLogin({ username: username.trim(), password, stay_signed_in: staySignedIn });
        setPassword("");
      } catch (err) {
        setErrorMsg(err instanceof Error ? err.message : String(err));
      } finally {
        setBusy(false);
      }
      return;
    }

    if (!username.trim() || password.length < 4) {
      setErrorMsg("Username and a password of at least 4 characters are required.");
      return;
    }
    if (password !== confirmPassword) {
      setErrorMsg("Passwords do not match.");
      return;
    }
    setBusy(true);
    try {
      await props.onRegister({
        username: username.trim(),
        password,
        display_name: displayName.trim() || username.trim(),
        curator_orcid: orcid.trim(),
        herbarium_header: herbarium.trim(),
        stay_signed_in: staySignedIn,
        migrate_existing_studies: migrateLegacy,
      });
      setPassword("");
      setConfirmPassword("");
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  }

  return (
    <div
      className="modal-backdrop"
      role="dialog"
      aria-modal="true"
      aria-label="Researcher Sign In"
      data-testid="researcher-auth-gate"
      style={{ zIndex: 960 }}
    >
      <div className="modal-card" style={{ width: "min(480px, 94vw)", padding: 24, display: "grid", gap: 16 }}>
        <div style={{ display: "flex", alignItems: "flex-start", justifyContent: "space-between", gap: 12 }}>
          <div style={{ display: "flex", alignItems: "center", gap: 12 }}>
            <div className="brand-mark" style={{ width: 42, height: 42, borderRadius: 11, flexShrink: 0 }}>
              <img src="/plantmatics-logo.png" alt="Plantmatics" className="brand-mark-img" />
            </div>
            <div>
              <h2 style={{ margin: 0, fontSize: 18, fontWeight: 750, letterSpacing: "-0.02em" }}>
                {mode === "login" ? "Researcher Sign In" : "Create Researcher Profile"}
              </h2>
              <div className="muted" style={{ fontSize: 12, marginTop: 2 }}>
                {mode === "login"
                  ? "Local offline profiles keep each researcher's studies, runs, and API keys isolated."
                  : "100% offline local profile. Heavy vision models remain shared across this workstation."}
              </div>
            </div>
          </div>
          {!mustAuthenticate && props.onClose && (
            <button type="button" className="icon-btn" aria-label="Close Sign In" onClick={props.onClose}>
              <X size={15} />
            </button>
          )}
        </div>

        {hasUsers && (
          <div className="segmented-control">
            <button
              type="button"
              data-testid="auth-mode-login-btn"
              className={`segmented-btn ${mode === "login" ? "active" : ""}`}
              onClick={() => { setMode("login"); setErrorMsg(""); }}
            >
              <Users size={13} style={{ marginRight: 5, verticalAlign: -2 }} /> Sign In ({authStatus.profiles.length})
            </button>
            <button
              type="button"
              data-testid="auth-mode-register-btn"
              className={`segmented-btn ${mode === "register" ? "active" : ""}`}
              onClick={() => { setMode("register"); setUsername(""); setPassword(""); setErrorMsg(""); }}
            >
              <UserPlus size={13} style={{ marginRight: 5, verticalAlign: -2 }} /> New Researcher
            </button>
          </div>
        )}

        <form onSubmit={(e) => void handleSubmit(e)} style={{ display: "grid", gap: 11 }}>
          {mode === "login" && authStatus.profiles.length > 0 && (
            <div style={{ display: "grid", gap: 6 }}>
              <span className="muted" style={{ fontSize: 11.5, fontWeight: 600 }}>Select Researcher Profile</span>
              <div style={{ display: "grid", gap: 6, maxHeight: 150, overflowY: "auto" }}>
                {authStatus.profiles.map((prof) => {
                  const selected = username.trim().toLowerCase() === prof.username.toLowerCase();
                  return (
                    <button
                      key={prof.user_id}
                      type="button"
                      data-testid={`auth-profile-card-${prof.username}`}
                      className={`palette-row ${selected ? "selected" : ""}`}
                      style={{
                        border: `1px solid ${selected ? "var(--accent-botanical)" : "var(--border-subtle)"}`,
                        background: selected ? "var(--accent-soft)" : "var(--bg-canvas)",
                      }}
                      onClick={() => { setUsername(prof.username); setErrorMsg(""); }}
                    >
                      <span style={{ display: "grid", gap: 1 }}>
                        <strong style={{ fontSize: 13 }}>{prof.display_name}</strong>
                        <span className="muted" style={{ fontSize: 11.5 }}>
                          @{prof.username}{prof.herbarium_header ? ` • ${prof.herbarium_header}` : ""}
                        </span>
                      </span>
                      {selected && <ShieldCheck size={14} color="var(--accent-botanical)" />}
                    </button>
                  );
                })}
              </div>
            </div>
          )}

          {mode === "register" && (
            <>
              <div className="form-grid-auto">
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted" style={{ fontSize: 12 }}>Username *</span>
                  <input
                    className="input-ctrl"
                    data-testid="auth-username-input"
                    placeholder="e.g. bfuller"
                    value={username}
                    onChange={(e) => setUsername(e.target.value)}
                    autoComplete="username"
                  />
                </label>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted" style={{ fontSize: 12 }}>Display Name</span>
                  <input
                    className="input-ctrl"
                    data-testid="auth-displayname-input"
                    placeholder="e.g. Dr. Jane Botanist"
                    value={displayName}
                    onChange={(e) => setDisplayName(e.target.value)}
                  />
                </label>
              </div>
              <div className="form-grid-auto">
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted" style={{ fontSize: 12 }}>ORCID iD (optional)</span>
                  <input
                    className="input-ctrl mono-num"
                    placeholder="0000-0000-0000-000X"
                    value={orcid}
                    onChange={(e) => setOrcid(e.target.value)}
                  />
                </label>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted" style={{ fontSize: 12 }}>Herbarium / Lab (optional)</span>
                  <input
                    className="input-ctrl"
                    placeholder="e.g. NCU Herbarium"
                    value={herbarium}
                    onChange={(e) => setHerbarium(e.target.value)}
                  />
                </label>
              </div>
            </>
          )}

          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>Password *</span>
            <input
              type="password"
              className="input-ctrl"
              data-testid="auth-password-input"
              placeholder={mode === "login" ? "Enter your password" : "Choose a local password (min. 4 chars)"}
              value={password}
              onChange={(e) => setPassword(e.target.value)}
              autoComplete={mode === "login" ? "current-password" : "new-password"}
            />
          </label>

          {mode === "register" && (
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 12 }}>Confirm Password *</span>
              <input
                type="password"
                className="input-ctrl"
                data-testid="auth-confirm-password-input"
                placeholder="Re-enter password"
                value={confirmPassword}
                onChange={(e) => setConfirmPassword(e.target.value)}
                autoComplete="new-password"
              />
            </label>
          )}

          {mode === "register" && !hasUsers && authStatus.legacy_studies_count > 0 && (
            <label style={{ display: "inline-flex", alignItems: "center", gap: 8, fontSize: 12, cursor: "pointer" }}>
              <input
                type="checkbox"
                data-testid="auth-migrate-legacy-checkbox"
                checked={migrateLegacy}
                onChange={(e) => setMigrateLegacy(e.target.checked)}
              />
              <span>
                Import {authStatus.legacy_studies_count} existing study(ies) on this computer into my profile
              </span>
            </label>
          )}

          <label style={{ display: "inline-flex", alignItems: "center", gap: 8, fontSize: 12, cursor: "pointer" }} className="muted">
            <input
              type="checkbox"
              data-testid="auth-stay-signed-in-checkbox"
              checked={staySignedIn}
              onChange={(e) => setStaySignedIn(e.target.checked)}
            />
            <span>Stay signed in on this device (leave unchecked on shared lab workstations)</span>
          </label>

          {errorMsg && (
            <div className="guardrail-banner err" role="alert" data-testid="auth-error-banner" style={{ margin: 0, fontSize: 12 }}>
              {errorMsg}
            </div>
          )}

          <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 8, marginTop: 4, flexWrap: "wrap" }}>
            {!hasUsers ? (
              <button
                type="button"
                className="btn btn-ghost"
                data-testid="auth-skip-single-user-btn"
                style={{ fontSize: 12 }}
                onClick={props.onSkipFirstRun}
              >
                Skip for now (single-user)
              </button>
            ) : (
              <span className="muted" style={{ fontSize: 11.5 }}>
                <Lock size={11} style={{ verticalAlign: -1, marginRight: 4 }} />
                Offline scrypt local auth
              </span>
            )}
            <button
              type="submit"
              className="btn btn-primary"
              data-testid="auth-submit-btn"
              disabled={busy}
            >
              {busy ? "Signing In..." : mode === "login" ? "Sign In" : "Create Profile & Sign In"}
            </button>
          </div>
        </form>
      </div>
    </div>
  );
}
