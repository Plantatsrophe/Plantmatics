import { useState } from "react";
import { CheckCircle2, Layers, Save, ShieldAlert, Sliders } from "lucide-react";
import type { MorphCatalogResponse, MorphDatasetProfile, MorphSpecimenAuditRecord } from "../types/plantmatics";

interface MorphBauplanConfigPanelProps {
  bauplans: MorphCatalogResponse["bauplans"];
  profile: MorphDatasetProfile;
  specimens: MorphSpecimenAuditRecord[];
  busy: boolean;
  onSaveConfig: (payload: Record<string, unknown>) => Promise<void>;
}

const SYM_LABELS: Record<string, string> = {
  bilateral_symmetrized: "Bilateral Symmetrized (Zero B/C Harmonics)",
  preserve_asymmetry: "Preserve Natural Asymmetry (Oblique / Curved Organs)",
  radial_rotational: "Radial / Rotational Invariant (Corollas / Cross-Sections)",
};

export function MorphBauplanConfigPanel(props: MorphBauplanConfigPanelProps) {
  const p = props.profile;
  const [bauplanId, setBauplanId] = useState(p.bauplan_id);
  const [symMode, setSymMode] = useState<string>(p.symmetry_mode);
  const [primaryZone, setPrimaryZone] = useState(p.primary_organ_zone);
  const [isolateZones, setIsolateZones] = useState(p.isolate_organ_zones);
  const [allowCut, setAllowCut] = useState(p.allow_cut_branch_sheets);
  const [leafletWhole, setLeafletWhole] = useState(p.treat_leaflet_as_leaf_whole);
  const [closedEfa, setClosedEfa] = useState(p.use_closed_efa_primary);
  const [ectPrim, setEctPrim] = useState(p.use_ect_primary);
  const [strictScale, setStrictScale] = useState(p.strict_scale_firewall);
  const [activeBlocks, setActiveBlocks] = useState<string[]>(p.active_mfa_blocks);

  function selectHabit(bid: string) {
    setBauplanId(bid);
    const bp = props.bauplans.find((b) => b.bauplan_id === bid);
    if (bp) {
      const vr = bp.vision_routing || {};
      setSymMode(String(vr.symmetry_mode || "bilateral_symmetrized"));
      const zones = Array.isArray(vr.organ_zone_schema) ? (vr.organ_zone_schema as string[]) : [];
      setPrimaryZone(String(vr.primary_organ_zone || zones[0] || "basal"));
      setAllowCut(Boolean(vr.allow_cut_branch_sheets));
      setLeafletWhole(Boolean(vr.treat_leaflet_as_leaf_whole));
      setClosedEfa(vr.use_closed_efa_primary !== false);
      setEctPrim(vr.use_ect_primary !== false);
    }
  }

  function toggleBlock(blk: string) {
    setActiveBlocks((prev) => (prev.includes(blk) ? (prev.length > 1 ? prev.filter((b) => b !== blk) : prev) : [...prev, blk]));
  }

  function applyChanges() {
    void props.onSaveConfig({
      bauplan_id: bauplanId,
      symmetry_mode: symMode,
      primary_organ_zone: primaryZone,
      isolate_organ_zones: isolateZones,
      allow_cut_branch_sheets: allowCut,
      treat_leaflet_as_leaf_whole: leafletWhole,
      use_closed_efa_primary: closedEfa,
      use_ect_primary: ectPrim,
      strict_scale_firewall: strictScale,
      active_mfa_blocks: activeBlocks,
    });
  }

  const selBp = props.bauplans.find((b) => b.bauplan_id === bauplanId);
  const zoneOpts = Array.from(
    new Set([
      ...((selBp?.vision_routing?.organ_zone_schema as string[] | undefined) || []),
      ...p.detected_organ_zones,
      primaryZone,
    ].filter(Boolean)),
  );

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14 }} data-testid="morph-bauplan-panel">
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10, flexWrap: "wrap" }}>
        <div>
          <strong style={{ fontSize: 13.5, display: "flex", alignItems: "center", gap: 6 }}>
            <Sliders size={15} color="var(--accent-botanical)" /> Vascular-Plant Growth Habit (12 Bauplans), Homology & MFA Blocks
          </strong>
          <div className="muted" style={{ fontSize: 11.5, marginTop: 2 }}>
            Active Habit: <strong>{p.bauplan_display_name}</strong> · Scale Calibrated: <span className="mono-num">{p.n_calibrated_mm}/{p.n_specimens} ({p.calibration_pct}%)</span>
          </div>
        </div>
        <button type="button" className="btn btn-primary" data-testid="morph-save-config-btn" disabled={props.busy} onClick={applyChanges}>
          <Save size={13} /> Apply Habit & Recalculate Locks
        </button>
      </div>

      <div>
        <div className="muted" style={{ fontSize: 11.5, marginBottom: 6 }}>Select Canonical Vascular-Plant Growth Habit ({props.bauplans.length} Bauplans):</div>
        <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fill, minmax(210px, 1fr))", gap: 7 }} data-testid="morph-bauplan-grid">
          {props.bauplans.map((bp) => {
            const active = bp.bauplan_id === bauplanId;
            return (
              <button
                key={bp.bauplan_id}
                type="button"
                data-testid={`morph-bauplan-${bp.bauplan_id}`}
                onClick={() => selectHabit(bp.bauplan_id)}
                style={{
                  textAlign: "left",
                  padding: "8px 10px",
                  borderRadius: 9,
                  cursor: "pointer",
                  border: `1px solid ${active ? "var(--accent-botanical)" : "var(--border-subtle)"}`,
                  background: active ? "rgba(63,163,122,0.12)" : "var(--bg-canvas)",
                  color: "var(--text-primary)",
                }}
              >
                <div style={{ fontWeight: 650, fontSize: 11.8, display: "flex", justifyContent: "space-between", gap: 4 }}>
                  <span>{bp.display_name}</span>
                  {active && <CheckCircle2 size={12} color="var(--stream-pass)" />}
                </div>
                <div className="muted taxon-serif" style={{ fontSize: 10.5, marginTop: 2 }}>
                  {bp.exemplar_genera.slice(0, 4).join(", ")}
                </div>
              </button>
            );
          })}
        </div>
      </div>

      <div className="grid-2" style={{ gap: 12 }}>
        <div className="panel-card" style={{ padding: 12, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 8 }}>
          <strong style={{ fontSize: 12.2 }}>Custom Symmetry, Heteroblasty & Organ Routing</strong>
          <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
            <span className="muted">Shape Symmetry Mode</span>
            <select className="select-ctrl" data-testid="morph-symmetry-select" value={symMode} onChange={(e) => setSymMode(e.target.value)}>
              {Object.entries(SYM_LABELS).map(([k, lbl]) => <option key={k} value={k}>{lbl}</option>)}
            </select>
          </label>
          <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
            <span className="muted">Primary Homologous Organ Zone</span>
            <select className="select-ctrl" data-testid="morph-primary-zone-select" value={primaryZone} onChange={(e) => setPrimaryZone(e.target.value)}>
              {zoneOpts.map((z) => <option key={z} value={z}>{z}</option>)}
            </select>
          </label>
          <label style={{ display: "flex", justifyContent: "space-between", fontSize: 11.8 }}>
            <span>Isolate heteroblastic organ zones (never pool floating/submerged or fertile/sterile)</span>
            <input type="checkbox" checked={isolateZones} onChange={(e) => setIsolateZones(e.target.checked)} />
          </label>
          <label style={{ display: "flex", justifyContent: "space-between", fontSize: 11.8 }}>
            <span>Allow cut-branch / clipped sheets (woody trees, vines, ferns, succulents)</span>
            <input type="checkbox" checked={allowCut} onChange={(e) => setAllowCut(e.target.checked)} />
          </label>
          <label style={{ display: "flex", justifyContent: "space-between", fontSize: 11.8 }}>
            <span>Treat terminal/lateral leaflets or pinnae as primary shape units</span>
            <input type="checkbox" checked={leafletWhole} onChange={(e) => setLeafletWhole(e.target.checked)} />
          </label>
          <label style={{ display: "flex", justifyContent: "space-between", fontSize: 11.8 }}>
            <span>Enable Closed-Outline EFA primary representation</span>
            <input type="checkbox" data-testid="morph-efa-toggle" checked={closedEfa} onChange={(e) => setClosedEfa(e.target.checked)} />
          </label>
        </div>

        <div className="panel-card" style={{ padding: 12, boxShadow: "none", background: "var(--bg-canvas)", display: "grid", gap: 9 }}>
          <strong style={{ fontSize: 12.2, display: "flex", alignItems: "center", gap: 6 }}>
            <Layers size={13} /> Escofier-Pages MFA Blocks & Scale Firewall
          </strong>
          <div className="muted" style={{ fontSize: 11.2 }}>
            Each active block receives equal unit-inertia (1/sigma_1) weight so high-dimensional outlines or landmarks never overwhelm bench anatomy or discrete characters:
          </div>
          <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }} data-testid="morph-mfa-blocks">
            {p.available_mfa_blocks.map((blk) => {
              const on = activeBlocks.includes(blk);
              return (
                <button key={blk} type="button" className={`chip ${on ? "active" : ""}`} data-testid={`morph-mfa-block-${blk}`} onClick={() => toggleBlock(blk)}>
                  {on && <CheckCircle2 size={11} color="var(--stream-pass)" />} {blk}
                </button>
              );
            })}
          </div>
          <label style={{ display: "flex", justifyContent: "space-between", alignItems: "center", fontSize: 11.8, borderTop: "1px solid var(--border-subtle)", paddingTop: 8 }}>
            <span>Strict Scale Calibration Firewall (lock size & allometry if uncalibrated)</span>
            <input type="checkbox" data-testid="morph-scale-firewall-toggle" checked={strictScale} onChange={(e) => setStrictScale(e.target.checked)} />
          </label>
          <div className="muted" style={{ fontSize: 11 }}>
            Detected Organ Zones: <strong>{p.detected_organ_zones.join(", ") || "None"}</strong> · Institutions: <strong>{p.n_institutions}</strong>
          </div>
        </div>
      </div>

      {p.n_uncalibrated > 0 && (
        <div className="guardrail-banner warn" style={{ marginBottom: 0 }}>
          <ShieldAlert size={14} />
          <span style={{ fontSize: 12 }}>
            {p.n_uncalibrated} specimen(s) lack verified physical mm calibration. Scale-free shape remains unlocked; calibrate via 2-Click Caliper or .tps SCALE= to unlock size-shape allometry.
          </span>
        </div>
      )}

      <div style={{ overflowX: "auto", maxHeight: 240, border: "1px solid var(--border-subtle)", borderRadius: 9 }}>
        <table className="data-table" style={{ width: "100%", fontSize: 11.5 }} data-testid="morph-specimens-table">
          <thead>
            <tr><th>Catalog / ID</th><th>Taxon</th><th>Institution</th><th>Organ Zone</th><th>Type</th><th>Scale Status</th></tr>
          </thead>
          <tbody>
            {props.specimens.slice(0, 50).map((s) => (
              <tr key={s.specimen_id}>
                <td className="mono-num">{s.catalogNumber}</td>
                <td className="taxon-serif">{s.species_standardized || "Unknown"}</td>
                <td>{s.institutionCode || "-"}</td>
                <td>{s.organ_zone || "-"}</td>
                <td>{s.type_status || "-"}</td>
                <td>
                  {s.is_calibrated_mm ? (
                    <span style={{ color: "var(--stream-pass)" }}>Calibrated ({s.scale_source})</span>
                  ) : (
                    <span style={{ color: "var(--stream-caution)" }}>Uncalibrated (Shape-Only)</span>
                  )}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
}
