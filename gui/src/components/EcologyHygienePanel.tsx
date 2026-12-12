import { useState } from "react";
import { AlertTriangle, CheckCircle2, Compass, Layers, Save, ShieldAlert } from "lucide-react";
import type { EcologicalDatasetProfile, EcologicalOccurrenceRecord } from "../types/plantmatics";

interface EcologyHygienePanelProps {
  profile: EcologicalDatasetProfile;
  occurrences: EcologicalOccurrenceRecord[];
  pointOverrides: Record<string, string>;
  busy: boolean;
  onSaveHygiene: (payload: Record<string, unknown>) => Promise<void>;
}

const ROOT_DEPTH_OPTS = ["auto", "0-15cm", "0-30cm", "0-60cm", "0-200cm"];
const ACCESSIBLE_M_OPTS = [
  { id: "buffered_hull", label: "Buffered Convex Hull (Barve M)" },
  { id: "ecoregion_clip", label: "Occupied Ecoregion Clip" },
  { id: "custom_polygon", label: "Custom Uploaded Polygon" },
  { id: "global_extent", label: "Global Cohort Bounding Box" },
];

export function EcologyHygienePanel(props: EcologyHygienePanelProps) {
  const hs = props.profile.hygiene_settings;
  const [maxUnc, setMaxUnc] = useState<number>(hs.max_uncertainty_m);
  const [thinKm, setThinKm] = useState<number>(hs.spatial_thin_km);
  const [mMethod, setMMethod] = useState<string>(hs.accessible_m_method);
  const [mBufKm, setMBufKm] = useState<number>(hs.accessible_m_buffer_km);
  const [maxR, setMaxR] = useState<number>(hs.max_abs_r);
  const [maxVif, setMaxVif] = useState<number>(hs.max_vif);
  const [autoQuar, setAutoQuar] = useState<boolean>(hs.auto_quarantine);
  const [rootDepth, setRootDepth] = useState<string>(hs.root_depth_override);
  const [ptOv, setPtOv] = useState<Record<string, string>>({ ...props.pointOverrides });

  function applySettings(nextOv: Record<string, string> = ptOv) {
    void props.onSaveHygiene({
      max_uncertainty_m: maxUnc,
      spatial_thin_km: thinKm,
      accessible_m_method: mMethod,
      accessible_m_buffer_km: mBufKm,
      max_abs_r: maxR,
      max_vif: maxVif,
      auto_quarantine: autoQuar,
      root_depth_override: rootDepth,
      point_overrides: nextOv,
    });
  }

  function handlePointOverride(recId: string, state: "auto" | "keep" | "exclude") {
    const next = { ...ptOv };
    if (state === "auto") delete next[recId];
    else next[recId] = state;
    setPtOv(next);
  }

  const flagged = props.occurrences.filter((o) => o.quarantined || o.user_override !== "auto");
  const visibleRows = props.occurrences.slice(0, 60);

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14 }} data-testid="ecology-hygiene-panel">
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10, flexWrap: "wrap" }}>
        <div>
          <strong style={{ fontSize: 13.5, display: "flex", alignItems: "center", gap: 6 }}>
            <Compass size={15} color="var(--accent-botanical)" /> Coordinate Hygiene, Accessible Area (M) & Rhizosphere Depth
          </strong>
          <div className="muted" style={{ fontSize: 11.5, marginTop: 2 }}>
            Clean: <span className="mono-num">{props.profile.n_clean_georef}</span> · Quarantined: <span className="mono-num">{props.profile.n_quarantined}</span> ·
            Min unique localities/taxon: <span className="mono-num">{props.profile.min_unique_per_taxon}</span> · Active root horizon: <strong>{props.profile.root_depth_cm}</strong>
          </div>
        </div>
        <button type="button" className="btn btn-primary" data-testid="ecology-save-hygiene-btn" disabled={props.busy} onClick={() => applySettings()}>
          <Save size={13} /> Apply & Recalculate Compatibility
        </button>
      </div>

      <div className="grid-2" style={{ gap: 12 }}>
        <div className="panel-card" style={{ padding: 12, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 9 }}>
          <strong style={{ fontSize: 12.2 }}>Spatial Quarantine & Thinning</strong>
          <label style={{ display: "flex", justifyContent: "space-between", alignItems: "center", fontSize: 12 }}>
            <span>Auto-quarantine political centroids, institutions & high-uncertainty pins</span>
            <input type="checkbox" data-testid="eco-auto-quarantine-toggle" checked={autoQuar} onChange={(e) => setAutoQuar(e.target.checked)} />
          </label>
          <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
            <span className="muted">Max Coordinate Uncertainty: <strong className="mono-num">{maxUnc} m</strong></span>
            <input type="range" min={500} max={25000} step={500} data-testid="eco-uncertainty-slider" value={maxUnc} onChange={(e) => setMaxUnc(Number(e.target.value))} />
          </label>
          <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
            <span className="muted">Spatial Thinning Distance: <strong className="mono-num">{thinKm} km</strong></span>
            <input type="range" min={0} max={50} step={1} data-testid="eco-thinning-slider" value={thinKm} onChange={(e) => setThinKm(Number(e.target.value))} />
          </label>
          <div style={{ display: "grid", gridTemplateColumns: "1fr 1fr", gap: 8 }}>
            <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
              <span className="muted">Max Pairwise |r|</span>
              <input className="input-ctrl mono-num" type="number" min={0.5} max={0.95} step={0.05} value={maxR} onChange={(e) => setMaxR(Number(e.target.value))} />
            </label>
            <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
              <span className="muted">Max VIF Ceiling</span>
              <input className="input-ctrl mono-num" type="number" min={2} max={15} step={1} value={maxVif} onChange={(e) => setMaxVif(Number(e.target.value))} />
            </label>
          </div>
        </div>

        <div className="panel-card" style={{ padding: 12, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 9 }}>
          <strong style={{ fontSize: 12.2, display: "flex", alignItems: "center", gap: 6 }}>
            <Layers size={13} /> Accessible Area (M) & Bauplan Rhizosphere
          </strong>
          <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
            <span className="muted">Accessible Area (M) Strategy</span>
            <select className="select-ctrl" data-testid="eco-accessible-m-select" value={mMethod} onChange={(e) => setMMethod(e.target.value)}>
              {ACCESSIBLE_M_OPTS.map((opt) => <option key={opt.id} value={opt.id}>{opt.label}</option>)}
            </select>
          </label>
          <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
            <span className="muted">Accessible Area (M) Buffer Radius: <strong className="mono-num">{mBufKm} km</strong></span>
            <input type="range" min={25} max={500} step={25} value={mBufKm} onChange={(e) => setMBufKm(Number(e.target.value))} />
          </label>
          <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
            <span className="muted">SoilGrids Rhizosphere Root Depth ({props.profile.bauplan_root_depth_regime})</span>
            <select className="select-ctrl" data-testid="eco-root-depth-select" value={rootDepth} onChange={(e) => setRootDepth(e.target.value)}>
              {ROOT_DEPTH_OPTS.map((d) => <option key={d} value={d}>{d === "auto" ? `Auto (${props.profile.root_depth_cm})` : d}</option>)}
            </select>
          </label>
          <div className="muted" style={{ fontSize: 11 }}>
            Detected Phenology Biome: <strong>{props.profile.hemisphere_biome.replace(/_/g, " ")}</strong>
          </div>
        </div>
      </div>

      {flagged.length > 0 && (
        <div className="guardrail-banner warn" data-testid="eco-quarantine-summary" style={{ marginBottom: 0 }}>
          <ShieldAlert size={14} />
          <span style={{ fontSize: 12 }}>
            {flagged.length} occurrence record(s) flagged or manually overridden. Inspect below to keep verified azonal localities or exclude suspicious coordinates.
          </span>
        </div>
      )}

      <div style={{ overflowX: "auto", maxHeight: 310, border: "1px solid var(--border-subtle)", borderRadius: 9 }}>
        <table className="data-table" style={{ width: "100%", fontSize: 11.5 }} data-testid="eco-occurrences-table">
          <thead>
            <tr>
              <th>Catalog / ID</th>
              <th>Taxon</th>
              <th>Lat, Lon</th>
              <th>Uncert. (m)</th>
              <th>Date</th>
              <th>Status</th>
              <th>Override</th>
            </tr>
          </thead>
          <tbody>
            {visibleRows.map((o) => {
              const ovVal = (ptOv[o.record_id] || o.user_override || "auto") as "auto" | "keep" | "exclude";
              return (
                <tr key={o.record_id} style={{ opacity: o.quarantined ? 0.72 : 1 }}>
                  <td className="mono-num">{o.catalogNumber || o.record_id}</td>
                  <td className="taxon-serif">{o.species_standardized || "Unknown"}</td>
                  <td className="mono-num">
                    {o.decimalLatitude !== null && o.decimalLongitude !== null
                      ? `${o.decimalLatitude.toFixed(3)}, ${o.decimalLongitude.toFixed(3)}`
                      : "Ungeoreferenced"}
                  </td>
                  <td className="mono-num">{o.coordinateUncertaintyInMeters ?? "-"}</td>
                  <td className="mono-num">{o.eventDate || "-"}</td>
                  <td>
                    {o.quarantined ? (
                      <span style={{ color: "var(--stream-caution)", display: "inline-flex", alignItems: "center", gap: 4 }}>
                        <AlertTriangle size={11} /> {o.quarantine_reason || "quarantined"}
                      </span>
                    ) : (
                      <span style={{ color: "var(--stream-pass)", display: "inline-flex", alignItems: "center", gap: 4 }}>
                        <CheckCircle2 size={11} /> Clean{o.type_status ? ` (${o.type_status})` : ""}
                      </span>
                    )}
                  </td>
                  <td>
                    <select
                      className="select-ctrl"
                      data-testid={`eco-point-override-${o.record_id}`}
                      style={{ padding: "2px 6px", fontSize: 11 }}
                      value={ovVal}
                      onChange={(e) => handlePointOverride(o.record_id, e.target.value as "auto" | "keep" | "exclude")}
                    >
                      <option value="auto">Auto</option>
                      <option value="keep">Force Keep</option>
                      <option value="exclude">Exclude</option>
                    </select>
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
    </div>
  );
}
