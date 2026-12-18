import { useEffect, useState } from "react";
import { CheckCircle2, KeyRound, Lock, ShieldAlert, Trash2 } from "lucide-react";
import { authAndPmprojApi } from "../api/authAndPmprojApi";
import { studioRuntimeApi } from "../api/studioRuntimeApi";
import type { ResearcherProfile } from "../types/authAndProjectState";
import type { CuratorProfile } from "../types/plantmatics";
import { validateOrcid } from "../utils/orcid";

interface SettingsCuratorTabProps {
  curator: CuratorProfile;
  activeUser?: ResearcherProfile | null;
  onChangeCurator: (next: CuratorProfile) => void;
  onAccountDeleted?: () => Promise<void>;
  onToast: (msg: string, kind?: "success" | "error" | "info") => void;
}

export function SettingsCuratorTab(props: SettingsCuratorTabProps) {
  const [vaultDraft, setVaultDraft] = useState("");
  const [vaultStatus, setVaultStatus] = useState<{ configured: boolean; storage_source: string; masked_preview: string } | null>(null);
  const [busy, setBusy] = useState(false);
  const [curPw, setCurPw] = useState("");
  const [newPw, setNewPw] = useState("");
  const [delPw, setDelPw] = useState("");
  const [confirmDel, setConfirmDel] = useState(false);

  const orcidCheck = validateOrcid(props.curator.curatorOrcid);

  async function refreshVaultStatus() {
    try {
      setVaultStatus(await studioRuntimeApi.getVaultPassphraseStatus());
    } catch {
      // backend offline
    }
  }

  useEffect(() => {
    void refreshVaultStatus();
  }, []);

  async function handleSavePassphrase() {
    const clean = vaultDraft.trim();
    if (clean.length < 8) {
      props.onToast("IUCN vault passphrase must be at least 8 characters.", "error");
      return;
    }
    setBusy(true);
    try {
      const next = await studioRuntimeApi.saveVaultPassphrase(clean);
      setVaultStatus(next);
      setVaultDraft("");
      props.onChangeCurator({ ...props.curator, vaultPassphrase: "" });
      props.onToast(`Saved IUCN locality vault passphrase in ${next.storage_source.replace(/_/g, " ")}.`, "success");
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not save vault passphrase.", "error");
    } finally {
      setBusy(false);
    }
  }

  async function handleClearPassphrase() {
    setBusy(true);
    try {
      const next = await studioRuntimeApi.deleteVaultPassphrase();
      setVaultStatus(next);
      props.onChangeCurator({ ...props.curator, vaultPassphrase: "" });
      props.onToast("Removed IUCN locality vault passphrase from OS Credential Vault.", "info");
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not clear vault passphrase.", "error");
    } finally {
      setBusy(false);
    }
  }

  return (
    <div style={{ display: "grid", gap: 12 }} data-testid="settings-curator-pane">
      <label style={{ display: "grid", gap: 4 }}>
        <span className="muted">Curator Full Name (stamped onto determinations &amp; annotation slips)</span>
        <input
          className="input-ctrl"
          data-testid="settings-curator-name-input"
          placeholder="Enter your name (e.g. Dr. Jane Botanist)"
          value={props.curator.curatorName}
          onChange={(e) => props.onChangeCurator({ ...props.curator, curatorName: e.target.value })}
        />
      </label>

      <label style={{ display: "grid", gap: 4 }}>
        <span className="muted" style={{ display: "flex", justifyContent: "space-between", gap: 8 }}>
          <span>Curator ORCID iD (optional)</span>
          {!orcidCheck.empty && (
            <span
              data-testid="settings-orcid-validation"
              style={{
                fontSize: 11,
                display: "inline-flex",
                alignItems: "center",
                gap: 4,
                color: orcidCheck.valid ? "var(--stream-pass)" : "var(--stream-conflict)",
              }}
            >
              {orcidCheck.valid ? <CheckCircle2 size={11} /> : <ShieldAlert size={11} />}
              {orcidCheck.message}
            </span>
          )}
        </span>
        <input
          className="input-ctrl mono-num"
          data-testid="settings-curator-orcid-input"
          placeholder="0000-0000-0000-000X (optional)"
          value={props.curator.curatorOrcid}
          onChange={(e) => props.onChangeCurator({ ...props.curator, curatorOrcid: e.target.value })}
          onBlur={() => {
            if (!orcidCheck.empty && orcidCheck.valid && orcidCheck.formatted !== props.curator.curatorOrcid) {
              props.onChangeCurator({ ...props.curator, curatorOrcid: orcidCheck.formatted });
            }
          }}
        />
      </label>

      <label style={{ display: "grid", gap: 4 }}>
        <span className="muted">Herbarium / Institution Slip Header (optional)</span>
        <input
          className="input-ctrl"
          placeholder="e.g. UNIVERSITY HERBARIUM (CODE) | ANNOTATION SLIP"
          value={props.curator.herbariumHeader || ""}
          onChange={(e) => props.onChangeCurator({ ...props.curator, herbariumHeader: e.target.value })}
        />
      </label>

      <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 8 }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <strong style={{ fontSize: 12.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
            <Lock size={13} color="var(--accent-botanical)" /> IUCN Conservation Locality Vault Passphrase (AES-256-GCM)
          </strong>
          {vaultStatus?.configured ? (
            <span className="status-badge pass" data-testid="vault-passphrase-status">
              Stored in {vaultStatus.storage_source.replace(/_/g, " ")} ({vaultStatus.masked_preview})
            </span>
          ) : (
            <span className="status-badge info" data-testid="vault-passphrase-status">
              Not stored (prompted per export)
            </span>
          )}
        </div>
        <div className="muted" style={{ fontSize: 11.5 }}>
          Stored exclusively in your encrypted OS Keychain / AES-256-GCM local vault — never written to browser storage.
        </div>
        <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
          <input
            className="input-ctrl"
            type="password"
            style={{ flex: "1 1 200px" }}
            data-testid="settings-vault-passphrase-input"
            placeholder={vaultStatus?.configured ? "Enter new passphrase to rotate..." : "Enter passphrase (min. 8 characters)"}
            value={vaultDraft}
            onChange={(e) => setVaultDraft(e.target.value)}
          />
          <button type="button" className="btn btn-primary" data-testid="settings-save-vault-btn" disabled={busy || vaultDraft.trim().length < 8} onClick={() => void handleSavePassphrase()}>
            <Lock size={13} /> Save in Vault
          </button>
          {vaultStatus?.configured && (
            <button type="button" className="btn" data-testid="settings-clear-vault-btn" disabled={busy} onClick={() => void handleClearPassphrase()}>
              <Trash2 size={13} /> Clear
            </button>
          )}
        </div>
      </div>

      {props.activeUser && (
        <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 10 }} data-testid="settings-account-security-card">
          <strong style={{ fontSize: 12.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
            <KeyRound size={13} color="var(--accent-botanical)" /> Researcher Account (@{props.activeUser.username})
          </strong>
          <div className="form-grid-auto">
            <input
              type="password"
              className="input-ctrl"
              data-testid="account-current-pw-input"
              placeholder="Current password"
              value={curPw}
              onChange={(e) => setCurPw(e.target.value)}
            />
            <input
              type="password"
              className="input-ctrl"
              data-testid="account-new-pw-input"
              placeholder="New password (min. 4 chars)"
              value={newPw}
              onChange={(e) => setNewPw(e.target.value)}
            />
            <button
              type="button"
              className="btn btn-primary"
              data-testid="account-change-pw-btn"
              disabled={busy || !curPw || newPw.length < 4}
              onClick={async () => {
                setBusy(true);
                try {
                  await authAndPmprojApi.changePassword({ current_password: curPw, new_password: newPw });
                  setCurPw("");
                  setNewPw("");
                  props.onToast("Updated researcher account password.", "success");
                } catch (err) {
                  props.onToast(err instanceof Error ? err.message : String(err), "error");
                } finally {
                  setBusy(false);
                }
              }}
            >
              Change Password
            </button>
          </div>
          {!confirmDel ? (
            <div>
              <button type="button" className="btn btn-ghost" style={{ fontSize: 11.5 }} data-testid="account-delete-open-btn" onClick={() => setConfirmDel(true)}>
                <Trash2 size={12} /> Delete My Local Profile…
              </button>
            </div>
          ) : (
            <div style={{ display: "flex", gap: 8, flexWrap: "wrap", alignItems: "center", padding: "8px 10px", borderRadius: 8, background: "rgba(213,94,0,0.1)", border: "1px solid rgba(213,94,0,0.35)" }}>
              <input
                type="password"
                className="input-ctrl"
                style={{ flex: "1 1 160px" }}
                data-testid="account-delete-pw-input"
                placeholder="Confirm password to delete profile & studies"
                value={delPw}
                onChange={(e) => setDelPw(e.target.value)}
              />
              <button type="button" className="btn btn-ghost" style={{ fontSize: 11.5 }} onClick={() => { setConfirmDel(false); setDelPw(""); }}>
                Cancel
              </button>
              <button
                type="button"
                className="btn btn-warn"
                style={{ fontSize: 11.5 }}
                data-testid="account-delete-confirm-btn"
                disabled={busy || !delPw}
                onClick={async () => {
                  setBusy(true);
                  try {
                    await authAndPmprojApi.deleteAccount({ current_password: delPw });
                    setDelPw("");
                    setConfirmDel(false);
                    props.onToast("Deleted local researcher profile.", "info");
                    await props.onAccountDeleted?.();
                  } catch (err) {
                    props.onToast(err instanceof Error ? err.message : String(err), "error");
                  } finally {
                    setBusy(false);
                  }
                }}
              >
                Delete Profile
              </button>
            </div>
          )}
        </div>
      )}
    </div>
  );
}
