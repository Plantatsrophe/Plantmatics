import { CheckCircle2, Globe2, KeyRound, Link2, Save, Sparkles, UploadCloud } from "lucide-react";
import type { CustomPortalEntry, HarvesterPortalDef, SubPortalPreset } from "../types/harvester";
import { GEOGRAPHIC_SCOPE_GROUPS } from "../utils/projectScope";

interface HarvesterPortalMatrixProps {
  targetTaxon: string;
  geographicScope: string;
  portals: HarvesterPortalDef[];
  customPortals: CustomPortalEntry[];
  symbiotaPresets: SubPortalPreset[];
  livingAtlasPresets: SubPortalPreset[];
  selectedPortals: string[];
  selectedSymbiota: string[];
  selectedAtlases: string[];
  recommendedOptionalKeys: Array<{ portal_id: string; name: string; reason: string }>;
  iiifUrlDraft: string;
  jstorRefDraft: string;
  scopeDiffersFromStudy?: boolean;
  onSyncScopeToStudy?: () => void;
  onChangeTargetTaxon: (v: string) => void;
  onChangeGeographicScope: (scope: string) => void;
  onSmartAutoRoute: () => void;
  onTogglePortal: (portal: HarvesterPortalDef) => void;
  onToggleSymbiota: (id: string) => void;
  onToggleAtlas: (id: string) => void;
  onChangeIiifDraft: (v: string) => void;
  onChangeJstorDraft: (v: string) => void;
  onImportDropin: () => void;
  onOpenKeyPrompt: (portal: HarvesterPortalDef) => void;
}

export function HarvesterPortalMatrix(props: HarvesterPortalMatrixProps) {
  const keyless = props.portals.filter((p) => !p.requires_api_key && p.portal_id !== "universal_dropin");
  const keyed = props.portals.filter((p) => p.requires_api_key);

  return (
    <div style={{ display: "grid", gap: 14 }}>
      <div className="panel-card" style={{ boxShadow: "none", display: "grid", gap: 10 }}>
        <div style={{ display: "grid", gridTemplateColumns: "1.3fr 1fr auto", gap: 10, alignItems: "end" }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>
              Target Genus, Focal Species, or List <strong style={{ color: "var(--text-primary)" }}>(separate multiple names with commas)</strong>
            </span>
            <input
              className="input-ctrl taxon-serif"
              data-testid="harvester-taxon-input"
              value={props.targetTaxon}
              onChange={(e) => props.onChangeTargetTaxon(e.target.value)}
              placeholder="e.g. Eucalyptus globulus, Eucalyptus regnans or Packera"
            />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>Study Region (Filter &amp; Smart Portal Routing)</span>
            <select
              className="select-ctrl"
              data-testid="harvester-region-select"
              value={props.geographicScope}
              onChange={(e) => props.onChangeGeographicScope(e.target.value)}
            >
              {GEOGRAPHIC_SCOPE_GROUPS.map((grp) => (
                <optgroup key={grp.groupId} label={grp.groupLabel}>
                  {grp.options.map((o) => (
                    <option key={o.id} value={o.id}>{o.label}</option>
                  ))}
                </optgroup>
              ))}
            </select>
          </label>
          <div style={{ display: "flex", gap: 6 }}>
            <button type="button" className="btn" data-testid="harvester-smart-route-btn" onClick={props.onSmartAutoRoute}>
              <Sparkles size={14} /> Smart Auto-Route
            </button>
            {props.scopeDiffersFromStudy && props.onSyncScopeToStudy && (
              <button
                type="button"
                className="btn btn-primary"
                data-testid="harvester-sync-study-scope-btn"
                onClick={props.onSyncScopeToStudy}
              >
                <Save size={13} /> Update Study Scope
              </button>
            )}
          </div>
        </div>

        {props.recommendedOptionalKeys.length > 0 && (
          <div className="guardrail-banner" style={{ marginBottom: 0, fontSize: 12, justifyContent: "space-between", flexWrap: "wrap" }}>
            <span>
              <strong>Regional Coverage Tip:</strong> {props.recommendedOptionalKeys.map((r) => `${r.name} (${r.reason})`).join(" ")}
            </span>
          </div>
        )}
      </div>

      <div style={{ display: "grid", gap: 8 }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
          <strong style={{ fontSize: 13.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
            <Globe2 size={15} color="var(--accent-botanical)" /> Tier 1: Keyless Global & Regional Herbaria (Ready Immediately)
          </strong>
          <span className="muted mono-num" style={{ fontSize: 11.5 }}>{props.selectedPortals.length} active</span>
        </div>
        <div className="grid-2" style={{ gap: 10 }}>
          {keyless.map((p) => {
            const active = props.selectedPortals.includes(p.portal_id);
            return (
              <button
                key={p.portal_id}
                type="button"
                data-testid={`portal-toggle-${p.portal_id}`}
                className="panel-card"
                onClick={() => props.onTogglePortal(p)}
                style={{
                  textAlign: "left",
                  cursor: "pointer",
                  boxShadow: "none",
                  padding: 12,
                  borderColor: active ? "var(--accent-botanical)" : "var(--border-subtle)",
                  background: active ? "var(--accent-soft)" : "var(--bg-canvas)",
                }}
              >
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6 }}>
                  <strong style={{ fontSize: 13 }}>{p.name}</strong>
                  <span className={`chip ${active ? "active" : ""}`}>
                    {active ? <><CheckCircle2 size={11} /> Active</> : "No Key Needed"}
                  </span>
                </div>
                <div className="muted" style={{ fontSize: 11.5, marginTop: 4 }}>{p.description}</div>
              </button>
            );
          })}
        </div>

        {props.selectedPortals.includes("symbiota") && (
          <div className="panel-card" style={{ padding: 10, boxShadow: "none", background: "var(--bg-canvas)" }}>
            <div className="muted" style={{ fontSize: 11.5, marginBottom: 6 }}>Active Symbiota Regional Networks (Keyless):</div>
            <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
              {props.symbiotaPresets.map((sp) => (
                <button
                  key={sp.id}
                  type="button"
                  className={`chip ${props.selectedSymbiota.includes(sp.id) ? "active" : ""}`}
                  onClick={() => props.onToggleSymbiota(sp.id)}
                >
                  {sp.name}
                </button>
              ))}
            </div>
          </div>
        )}

        {props.selectedPortals.includes("avh_ala") && (
          <div className="panel-card" style={{ padding: 10, boxShadow: "none", background: "var(--bg-canvas)" }}>
            <div className="muted" style={{ fontSize: 11.5, marginBottom: 6 }}>Active Living Atlases Biocache Portals (Keyless):</div>
            <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
              {props.livingAtlasPresets.map((la) => (
                <button
                  key={la.id}
                  type="button"
                  className={`chip ${props.selectedAtlases.includes(la.id) ? "active" : ""}`}
                  onClick={() => props.onToggleAtlas(la.id)}
                >
                  {la.name}
                </button>
              ))}
            </div>
          </div>
        )}
      </div>

      <div style={{ display: "grid", gap: 8 }}>
        <strong style={{ fontSize: 13.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
          <KeyRound size={15} color="var(--accent-botanical)" /> Tier 2: Optional Free-Key Portals (Click to Connect or Skip)
        </strong>
        <div className="grid-2" style={{ gap: 10 }}>
          {keyed.map((p) => {
            const active = props.selectedPortals.includes(p.portal_id);
            const ready = p.ready;
            return (
              <div
                key={p.portal_id}
                className="panel-card"
                data-testid={`portal-card-${p.portal_id}`}
                style={{
                  boxShadow: "none",
                  padding: 12,
                  borderColor: active ? "var(--accent-botanical)" : "var(--border-subtle)",
                  background: active ? "var(--accent-soft)" : "var(--bg-canvas)",
                  display: "grid",
                  gap: 6,
                }}
              >
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6 }}>
                  <strong style={{ fontSize: 13 }}>{p.name}</strong>
                  <button
                    type="button"
                    className={`chip ${active ? "active" : ""}`}
                    data-testid={`portal-toggle-${p.portal_id}`}
                    onClick={() => (ready ? props.onTogglePortal(p) : props.onOpenKeyPrompt(p))}
                  >
                    {ready ? (active ? "Active" : "Enable") : "Add Free Key"}
                  </button>
                </div>
                <div className="muted" style={{ fontSize: 11.5 }}>{p.unlock_summary}</div>
              </div>
            );
          })}
        </div>
      </div>

      {props.customPortals.length > 0 && (
        <div className="panel-card" style={{ padding: 10, boxShadow: "none", background: "var(--bg-canvas)" }}>
          <div style={{ fontSize: 12, fontWeight: 600, marginBottom: 6 }}>Saved Custom Herbarium Endpoints</div>
          <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
            {props.customPortals.map((cp) => (
              <span key={cp.portal_id} className="chip active">{cp.name} ({cp.portal_type})</span>
            ))}
          </div>
        </div>
      )}

      <div className="panel-card" style={{ padding: 12, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 8 }}>
        <div style={{ fontWeight: 650, fontSize: 12.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
          <UploadCloud size={14} color="var(--accent-botanical)" /> Universal Drop-In: IIIF Manifest v2/v3 or JSTOR Open Partner Bridge
        </div>
        <div style={{ display: "grid", gridTemplateColumns: "1fr 1fr auto", gap: 8 }}>
          <input
            className="input-ctrl"
            style={{ fontSize: 12 }}
            data-testid="harvester-iiif-input"
            placeholder="Paste IIIF manifest.json URL (Kew, MNHN, JACQ, RBGE...)"
            value={props.iiifUrlDraft}
            onChange={(e) => props.onChangeIiifDraft(e.target.value)}
          />
          <input
            className="input-ctrl"
            style={{ fontSize: 12 }}
            data-testid="harvester-jstor-input"
            placeholder="JSTOR DOI e.g. 10.5555/al.ap.specimen.k000841299"
            value={props.jstorRefDraft}
            onChange={(e) => props.onChangeJstorDraft(e.target.value)}
          />
          <button type="button" className="btn" data-testid="harvester-dropin-btn" onClick={props.onImportDropin}>
            <Link2 size={13} /> Resolve
          </button>
        </div>
      </div>
    </div>
  );
}
