import { Database, Plus, Sparkles } from "lucide-react";
import type { BauplanStarterPreset, VisionTemplatesResponse } from "../api/visionTrainingApi";

interface VisionTrainingStep1FormProps {
  catalog: VisionTemplatesResponse | null;
  templateId: string;
  traitName: string;
  organTarget: string;
  classLabelsText: string;
  unit: string;
  landmarksText: string;
  ordinalAnchors: Array<{ level: number; label: string; description: string }>;
  previewSlug: string;
  busy: boolean;
  onSelectTemplate: (id: string) => void;
  onApplyPreset: (p: BauplanStarterPreset) => void;
  onChangeTraitName: (v: string) => void;
  onChangeOrganTarget: (v: string) => void;
  onChangeClassLabels: (v: string) => void;
  onChangeUnit: (v: string) => void;
  onChangeLandmarks: (v: string) => void;
  onChangeOrdinalAnchors: React.Dispatch<React.SetStateAction<Array<{ level: number; label: string; description: string }>>>;
  onCreateSession: () => void;
}

export function VisionTrainingStep1Form(props: VisionTrainingStep1FormProps) {
  return (
    <div style={{ display: "grid", gap: 12 }}>
      {props.catalog?.bauplan_starter_presets && props.catalog.bauplan_starter_presets.length > 0 && (
        <div style={{ display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
          <span className="muted" style={{ fontSize: 11.5 }}><Sparkles size={12} /> Editable Bauplan Starter Chips:</span>
          {props.catalog.bauplan_starter_presets.map((p) => (
            <button key={p.preset_id} type="button" className="chip" data-testid={`vtrain-preset-${p.preset_id}`} onClick={() => props.onApplyPreset(p)}>
              {p.chip_label}
            </button>
          ))}
        </div>
      )}

      <div className="form-grid-auto-wide" style={{ gap: 8, alignItems: "stretch" }}>
        {(props.catalog?.templates || []).map((t) => (
          <button
            key={t.template_id}
            type="button"
            className="panel-card"
            data-testid={`vtrain-template-${t.template_id}`}
            onClick={() => props.onSelectTemplate(t.template_id)}
            style={{
              textAlign: "left", padding: 11, boxShadow: "none", cursor: "pointer",
              background: props.templateId === t.template_id ? "rgba(0,158,115,0.12)" : "var(--bg-canvas)",
              borderColor: props.templateId === t.template_id ? "var(--accent-botanical)" : "var(--border-subtle)",
            }}
          >
            <div style={{ fontWeight: 700, fontSize: 12.5 }}>{t.short_label}</div>
            <div className="muted" style={{ fontSize: 11, marginTop: 3 }}>{t.description}</div>
          </button>
        ))}
      </div>

      <div className="form-grid-auto-wide" style={{ gap: 10 }}>
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Custom Trait Name (propagates to DB, MFA &amp; Keys)</span>
          <input className="input-ctrl" data-testid="vtrain-trait-name-input" value={props.traitName} onChange={(e) => props.onChangeTraitName(e.target.value)} placeholder="e.g., Indusium Shape or Perigynium Beak Length" />
        </label>
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Target Bauplan Organ</span>
          <input className="input-ctrl" data-testid="vtrain-organ-target-input" value={props.organTarget} onChange={(e) => props.onChangeOrganTarget(e.target.value)} placeholder="e.g., sorus, cupule, perigynium" />
        </label>
      </div>

      {(props.templateId === "discrete_classifier" || props.templateId === "organ_detection_mask") && (
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Custom Class Labels (comma-separated)</span>
          <input className="input-ctrl" data-testid="vtrain-class-labels-input" value={props.classLabelsText} onChange={(e) => props.onChangeClassLabels(e.target.value)} />
        </label>
      )}
      {props.templateId === "continuous_regressor" && (
        <label style={{ display: "grid", gap: 4, maxWidth: 220 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Physical Measurement Unit</span>
          <input className="input-ctrl" data-testid="vtrain-unit-input" value={props.unit} onChange={(e) => props.onChangeUnit(e.target.value)} placeholder="mm, cm, count, ratio" />
        </label>
      )}
      {props.templateId === "keypoint_landmarker" && (
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Ordered Homologous Landmark Names LM1..LMk (comma-separated)</span>
          <input className="input-ctrl" data-testid="vtrain-landmarks-input" value={props.landmarksText} onChange={(e) => props.onChangeLandmarks(e.target.value)} />
        </label>
      )}
      {props.templateId === "coral_ordinal" && (
        <div style={{ display: "grid", gap: 6 }}>
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
            <span className="muted" style={{ fontSize: 11.5 }}>Custom CORAL Ordinal Levels (0 to {props.ordinalAnchors.length - 1})</span>
            <button
              type="button"
              className="btn"
              style={{ padding: "2px 8px", fontSize: 11 }}
              onClick={() => props.onChangeOrdinalAnchors((p) => [...p, { level: p.length, label: `Level ${p.length}`, description: "Anchor description" }])}
            >
              <Plus size={11} /> Add Level
            </button>
          </div>
          <div className="form-grid-auto" style={{ gap: 6 }}>
            {props.ordinalAnchors.map((anc, i) => (
              <div key={i} style={{ display: "flex", gap: 6, alignItems: "center", background: "var(--bg-canvas)", padding: 6, borderRadius: 7 }}>
                <span className="mono-num" style={{ fontWeight: 700, fontSize: 11 }}>{i}</span>
                <input
                  className="input-ctrl"
                  style={{ flex: 1, padding: "3px 6px", fontSize: 11.5 }}
                  value={anc.label}
                  onChange={(e) => props.onChangeOrdinalAnchors((p) => p.map((r, j) => (j === i ? { ...r, label: e.target.value } : r)))}
                />
              </div>
            ))}
          </div>
        </div>
      )}

      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 10, paddingTop: 4 }}>
        <span className="mono-num muted" style={{ fontSize: 11.5 }} data-testid="vtrain-slug-preview">
          <Database size={12} /> SQLite / MFA / Key Column: <strong>{props.previewSlug}</strong>
        </span>
        <button type="button" className="btn btn-primary" data-testid="vtrain-create-session-btn" disabled={props.busy || !props.traitName.trim()} onClick={props.onCreateSession}>
          Create Trait Training Session &amp; Begin Labeling
        </button>
      </div>
    </div>
  );
}
