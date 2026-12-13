import { useCallback, useEffect, useState } from "react";
import { CheckCircle2, ExternalLink, Globe2, KeyRound, Plus, ShieldCheck, Trash2 } from "lucide-react";
import { apiClient } from "../api/client";
import type { CustomPortalEntry, HarvesterPortalDef } from "../types/harvester";

interface SettingsConnectionsTabProps {
  onToast: (msg: string) => void;
}

export function SettingsConnectionsTab(props: SettingsConnectionsTabProps) {
  const [portals, setPortals] = useState<HarvesterPortalDef[]>([]);
  const [customPortals, setCustomPortals] = useState<CustomPortalEntry[]>([]);
  const [draftKeys, setDraftKeys] = useState<Record<string, string>>({});
  const [gbifUser, setGbifUser] = useState("");
  const [gbifPwd, setGbifPwd] = useState("");
  const [gbifEmail, setGbifEmail] = useState("");
  const [busyId, setBusyId] = useState("");

  const [cpName, setCpName] = useState("");
  const [cpType, setCpType] = useState<CustomPortalEntry["portal_type"]>("symbiota");
  const [cpUrl, setCpUrl] = useState("");
  const [cpRegion, setCpRegion] = useState("global");

  const reload = useCallback(async () => {
    try {
      const res = await apiClient.getHarvesterPortals();
      setPortals(res.portals);
      setCustomPortals(res.custom_portals);
    } catch {
      // ignore if backend offline
    }
  }, []);

  useEffect(() => {
    void reload();
  }, [reload]);

  const keyless = portals.filter((p) => !p.requires_api_key);
  const optionalKeyed = portals.filter((p) => p.requires_api_key);

  async function saveAndVerify(p: HarvesterPortalDef) {
    const sid = p.credential_service_id || p.portal_id;
    setBusyId(sid);
    try {
      const body =
        sid === "gbif_downloads"
          ? { username: gbifUser.trim(), password: gbifPwd.trim(), email: gbifEmail.trim() }
          : p.credential_fields.includes("token")
            ? { token: (draftKeys[sid] || "").trim() }
            : { api_key: (draftKeys[sid] || "").trim() };
      await apiClient.saveHarvesterCredential(sid, body);
      const testRes = await apiClient.testHarvesterCredential(sid, true);
      setDraftKeys((prev) => ({ ...prev, [sid]: "" }));
      if (sid === "gbif_downloads") setGbifPwd("");
      await reload();
      props.onToast(testRes.ok ? `${p.name}: ${testRes.message}` : testRes.message);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Failed to save key.");
    } finally {
      setBusyId("");
    }
  }

  async function removeKey(p: HarvesterPortalDef) {
    const sid = p.credential_service_id || p.portal_id;
    try {
      await apiClient.deleteHarvesterCredential(sid);
      await reload();
      props.onToast(`Removed stored credential for ${p.name}.`);
    } catch (err) {
      props.onToast(`Failed to remove credential: ${err instanceof Error ? err.message : String(err)}`);
    }
  }

  async function addCustomPortal() {
    if (!cpName.trim() || !cpUrl.trim()) {
      props.onToast("Failed to save custom portal: enter both a portal name and base URL.");
      return;
    }
    try {
      const res = await apiClient.saveCustomPortal({
        name: cpName.trim(),
        portal_type: cpType,
        base_url: cpUrl.trim(),
        region_hint: cpRegion,
      });
      setCustomPortals(res.custom_portals);
      setCpName("");
      setCpUrl("");
      props.onToast(`Saved custom herbarium portal "${res.portal.name}" across all studies.`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Invalid portal URL.");
    }
  }

  async function deleteCustom(pid: string) {
    try {
      const res = await apiClient.deleteCustomPortal(pid);
      setCustomPortals(res.custom_portals);
      props.onToast("Removed custom herbarium portal.");
    } catch (err) {
      props.onToast(`Failed to remove custom portal: ${err instanceof Error ? err.message : String(err)}`);
    }
  }

  return (
    <div style={{ display: "grid", gap: 14, maxHeight: "62vh", overflowY: "auto", paddingRight: 4 }} data-testid="settings-connections-panel">
      <div>
        <div style={{ fontWeight: 650, fontSize: 13, marginBottom: 6, display: "flex", alignItems: "center", gap: 6 }}>
          <Globe2 size={14} color="var(--accent-botanical)" /> Ready Out of the Box (0 API Keys Required)
        </div>
        <div style={{ display: "flex", flexWrap: "wrap", gap: 6 }}>
          {keyless.map((p) => (
            <span key={p.portal_id} className="chip active" title={p.description}>
              <CheckCircle2 size={11} /> {p.name}
            </span>
          ))}
        </div>
      </div>

      <div style={{ display: "grid", gap: 9 }}>
        <div style={{ fontWeight: 650, fontSize: 13, display: "flex", alignItems: "center", gap: 6 }}>
          <KeyRound size={14} color="var(--accent-botanical)" /> Optional Free API Keys & Accounts (Encrypted Local Vault)
        </div>
        {optionalKeyed.map((p) => {
          const sid = p.credential_service_id || p.portal_id;
          const st = p.credential_status;
          const isGbif = sid === "gbif_downloads";
          return (
            <div key={p.portal_id} className="panel-card" data-testid={`vault-card-${sid}`} style={{ padding: 11, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 7 }}>
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
                <div>
                  <strong style={{ fontSize: 12.5 }}>{p.name}</strong>
                  <div className="muted" style={{ fontSize: 11.5 }}>{p.unlock_summary}</div>
                </div>
                <div style={{ display: "flex", gap: 6, alignItems: "center" }}>
                  <span className={`chip ${st.configured ? "active" : ""}`} data-testid={`vault-status-${sid}`}>
                    {st.configured ? `Connected (${st.masked_preview || st.username_hint})` : "Optional (Not Set)"}
                  </span>
                  {p.signup_url && (
                    <a href={p.signup_url} target="_blank" rel="noreferrer" className="btn btn-ghost" style={{ padding: "3px 7px", fontSize: 11, textDecoration: "none" }}>
                      <ExternalLink size={11} /> Get Free Key
                    </a>
                  )}
                </div>
              </div>

              {isGbif ? (
                <div style={{ display: "grid", gridTemplateColumns: "1fr 1fr 1fr auto", gap: 6 }}>
                  <input className="input-ctrl" style={{ fontSize: 11.5 }} placeholder="GBIF username" value={gbifUser} onChange={(e) => setGbifUser(e.target.value)} />
                  <input className="input-ctrl" style={{ fontSize: 11.5 }} type="password" placeholder="GBIF password" value={gbifPwd} onChange={(e) => setGbifPwd(e.target.value)} />
                  <input className="input-ctrl" style={{ fontSize: 11.5 }} placeholder="Email (optional)" value={gbifEmail} onChange={(e) => setGbifEmail(e.target.value)} />
                  <button type="button" className="btn btn-primary" style={{ fontSize: 11.5, padding: "5px 10px" }} disabled={busyId === sid || !gbifUser.trim() || !gbifPwd.trim()} onClick={() => void saveAndVerify(p)}>
                    <ShieldCheck size={12} /> Save
                  </button>
                </div>
              ) : (
                <div style={{ display: "flex", gap: 6 }}>
                  <input
                    className="input-ctrl mono-num"
                    style={{ flex: 1, fontSize: 11.5 }}
                    data-testid={`vault-input-${sid}`}
                    type="password"
                    placeholder={`Paste free ${p.name.split(" ")[0]} key...`}
                    value={draftKeys[sid] || ""}
                    onChange={(e) => setDraftKeys((prev) => ({ ...prev, [sid]: e.target.value }))}
                  />
                  <button
                    type="button"
                    className="btn btn-primary"
                    data-testid={`vault-save-${sid}`}
                    style={{ fontSize: 11.5, padding: "5px 10px" }}
                    disabled={busyId === sid || !(draftKeys[sid] || "").trim()}
                    onClick={() => void saveAndVerify(p)}
                  >
                    <ShieldCheck size={12} /> {busyId === sid ? "Checking..." : "Save & Test"}
                  </button>
                  {st.configured && (
                    <button type="button" className="btn btn-ghost" data-testid={`vault-remove-${sid}`} style={{ fontSize: 11.5, padding: "5px 8px" }} onClick={() => void removeKey(p)}>
                      <Trash2 size={12} />
                    </button>
                  )}
                </div>
              )}
            </div>
          );
        })}
      </div>

      <div style={{ display: "grid", gap: 8 }}>
        <div style={{ fontWeight: 650, fontSize: 13 }}>Saved Custom Herbarium Endpoints (Reusable Across Studies)</div>
        <div style={{ display: "grid", gridTemplateColumns: "1fr 125px 1.4fr auto", gap: 6 }}>
          <input className="input-ctrl" style={{ fontSize: 11.5 }} data-testid="custom-portal-name" placeholder="Portal Name (e.g. Regional Flora)" value={cpName} onChange={(e) => setCpName(e.target.value)} />
          <select className="select-ctrl" style={{ fontSize: 11.5 }} value={cpType} onChange={(e) => setCpType(e.target.value as CustomPortalEntry["portal_type"])}>
            <option value="symbiota">Symbiota v2</option>
            <option value="biocache">Living Atlas</option>
            <option value="iiif_collection">IIIF Collection</option>
            <option value="ipt_dwca">IPT DwC-A</option>
          </select>
          <input className="input-ctrl" style={{ fontSize: 11.5 }} data-testid="custom-portal-url" placeholder="https://portal.example.org/portal" value={cpUrl} onChange={(e) => setCpUrl(e.target.value)} />
          <button type="button" className="btn" data-testid="custom-portal-add-btn" style={{ fontSize: 11.5 }} onClick={() => void addCustomPortal()}>
            <Plus size={13} /> Add
          </button>
        </div>
        <div style={{ display: "flex", gap: 6, alignItems: "center", fontSize: 11.5 }}>
          <span className="muted">Region tag:</span>
          <select className="select-ctrl" style={{ width: 150, fontSize: 11.5, padding: "3px 6px" }} value={cpRegion} onChange={(e) => setCpRegion(e.target.value)}>
            <option value="global">Global</option>
            <option value="north_america">North America</option>
            <option value="south_america">South America</option>
            <option value="europe">Europe</option>
            <option value="africa">Africa</option>
            <option value="asia">Asia / Malesia</option>
            <option value="oceania">Oceania</option>
          </select>
        </div>
        {customPortals.length > 0 && (
          <div style={{ display: "grid", gap: 5 }}>
            {customPortals.map((cp) => (
              <div key={cp.portal_id} className="panel-card" data-testid={`custom-portal-row-${cp.portal_id}`} style={{ padding: "7px 10px", boxShadow: "none", display: "flex", justifyContent: "space-between", alignItems: "center", fontSize: 12 }}>
                <span><strong>{cp.name}</strong> <span className="chip">{cp.portal_type}</span> <span className="muted">{cp.base_url}</span></span>
                <button type="button" className="icon-btn" aria-label={`Delete ${cp.name}`} onClick={() => void deleteCustom(cp.portal_id)}>
                  <Trash2 size={13} />
                </button>
              </div>
            ))}
          </div>
        )}
      </div>
    </div>
  );
}
