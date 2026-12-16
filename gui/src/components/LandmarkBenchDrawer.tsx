import { useState } from "react";
import { ClipboardList, Crosshair, Plus, Save, Trash2, Undo2, X } from "lucide-react";

export interface PlacedLandmark {
  index: number;
  name: string;
  x: number;
  y: number;
}

export interface BenchTraitEntry {
  id: string;
  name: string;
  kind: "numeric" | "discrete";
  value: string;
  unit: string;
  organ: string;
}

interface LandmarkBenchDrawerProps {
  catalogNumber: string;
  pixelsPerMm: number;
  bauplanId: string;
  defaultLandmarkNames: string[];
  activeTab: "landmarks" | "bench";
  landmarks: PlacedLandmark[];
  onChangeTab: (t: "landmarks" | "bench") => void;
  onRenameLandmark: (index: number, name: string) => void;
  onUndoLandmark: () => void;
  onClearLandmarks: () => void;
  onSaveLandmarks: () => Promise<void>;
  onSaveBenchTraits: (entries: BenchTraitEntry[]) => Promise<void>;
  onClose: () => void;
}

export function LandmarkBenchDrawer(props: LandmarkBenchDrawerProps) {
  const [entries, setEntries] = useState<BenchTraitEntry[]>([
    { id: "bt_1", name: "Ocular Micrometer Length", kind: "numeric", value: "", unit: "mm", organ: "primary_organ" },
    { id: "bt_2", name: "Diagnostic Character State", kind: "discrete", value: "", unit: "state", organ: "primary_organ" },
  ]);
  const [newTraitName, setNewTraitName] = useState("");
  const [newTraitKind, setNewTraitKind] = useState<"numeric" | "discrete">("numeric");
  const [newTraitUnit, setNewTraitUnit] = useState("mm");
  const [saving, setSaving] = useState(false);
  const [statusMsg, setStatusMsg] = useState("");

  function addRow() {
    const nm = newTraitName.trim();
    if (!nm) return;
    setEntries((prev) => [
      ...prev,
      {
        id: `bt_${Date.now()}`,
        name: nm,
        kind: newTraitKind,
        value: "",
        unit: newTraitKind === "numeric" ? newTraitUnit.trim() || "mm" : "state",
        organ: "bench_organ",
      },
    ]);
    setNewTraitName("");
  }

  async function handleSaveLms() {
    if (props.landmarks.length === 0) return;
    setSaving(true);
    setStatusMsg("");
    try {
      await props.onSaveLandmarks();
      setStatusMsg(`Saved ${props.landmarks.length} homologous 2D landmarks (.tps + Study DB).`);
    } finally {
      setSaving(false);
    }
  }

  async function handleSaveBench() {
    const filled = entries.filter((e) => e.name.trim() && e.value.trim());
    if (filled.length === 0) return;
    setSaving(true);
    setStatusMsg("");
    try {
      await props.onSaveBenchTraits(filled);
      setStatusMsg(`Saved ${filled.length} manual bench trait(s) for ${props.catalogNumber}.`);
    } finally {
      setSaving(false);
    }
  }

  const nextLmLabel = props.defaultLandmarkNames[props.landmarks.length] || `Landmark #${props.landmarks.length + 1}`;

  return (
    <div
      data-testid="landmark-bench-drawer"
      style={{
        background: "#12161B",
        borderTop: "1px solid rgba(216,169,91,0.35)",
        padding: "10px 14px",
        display: "flex",
        flexDirection: "column",
        gap: 9,
        maxHeight: 230,
        overflowY: "auto",
      }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
        <div style={{ display: "flex", gap: 6 }}>
          <button
            type="button"
            className={`chip ${props.activeTab === "landmarks" ? "active" : ""}`}
            data-testid="drawer-tab-landmarks"
            onClick={() => props.onChangeTab("landmarks")}
          >
            <Crosshair size={11} /> 2D Landmarks ({props.landmarks.length})
          </button>
          <button
            type="button"
            className={`chip ${props.activeTab === "bench" ? "active" : ""}`}
            data-testid="drawer-tab-bench"
            onClick={() => props.onChangeTab("bench")}
          >
            <ClipboardList size={11} /> Manual Bench Traits
          </button>
        </div>
        <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
          {statusMsg && (
            <span data-testid="drawer-save-status" style={{ fontSize: 11, color: "var(--stream-pass)" }}>
              {statusMsg}
            </span>
          )}
          <button type="button" className="icon-btn" style={{ width: 24, height: 24 }} aria-label="Close drawer" onClick={props.onClose}>
            <X size={12} />
          </button>
        </div>
      </div>

      {props.activeTab === "landmarks" ? (
        <div style={{ display: "flex", flexDirection: "column", gap: 8 }}>
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8 }}>
            <span className="muted" style={{ fontSize: 11.5 }}>
              Click directly on the herbarium sheet to place <strong style={{ color: "#F7E3B8" }}>LM{props.landmarks.length + 1}: {nextLmLabel}</strong>.
            </span>
            <div style={{ display: "flex", gap: 6 }}>
              <button type="button" className="btn" style={{ padding: "3px 8px", fontSize: 11 }} disabled={props.landmarks.length === 0} onClick={props.onUndoLandmark}>
                <Undo2 size={11} /> Undo
              </button>
              <button type="button" className="btn" style={{ padding: "3px 8px", fontSize: 11 }} disabled={props.landmarks.length === 0} onClick={props.onClearLandmarks}>
                <Trash2 size={11} /> Clear
              </button>
              <button
                type="button"
                className="btn btn-primary"
                data-testid="save-landmarks-btn"
                style={{ padding: "3px 10px", fontSize: 11 }}
                disabled={saving || props.landmarks.length === 0}
                onClick={() => void handleSaveLms()}
              >
                <Save size={11} /> Save Landmarks (.tps + DB)
              </button>
            </div>
          </div>

          {props.landmarks.length > 0 && (
            <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fit, minmax(min(100%, 210px), 1fr))", gap: 6 }}>
              {props.landmarks.map((lm) => {
                const mmX = props.pixelsPerMm > 0 ? (lm.x / props.pixelsPerMm).toFixed(1) : "--";
                const mmY = props.pixelsPerMm > 0 ? (lm.y / props.pixelsPerMm).toFixed(1) : "--";
                return (
                  <div
                    key={lm.index}
                    data-testid={`landmark-row-${lm.index}`}
                    style={{ display: "flex", alignItems: "center", gap: 6, background: "#1A2027", padding: "4px 7px", borderRadius: 6 }}
                  >
                    <span className="mono-num" style={{ color: "#D8A95B", fontWeight: 700, fontSize: 11 }}>LM{lm.index}</span>
                    <input
                      className="input-ctrl"
                      style={{ flex: 1, padding: "2px 6px", fontSize: 11, minWidth: 70 }}
                      value={lm.name}
                      onChange={(e) => props.onRenameLandmark(lm.index, e.target.value)}
                    />
                    <span className="mono-num muted" style={{ fontSize: 10 }}>
                      {mmX},{mmY}mm
                    </span>
                  </div>
                );
              })}
            </div>
          )}
        </div>
      ) : (
        <div style={{ display: "flex", flexDirection: "column", gap: 8 }}>
          <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fit, minmax(min(100%, 260px), 1fr))", gap: 6 }}>
            {entries.map((ent, idx) => (
              <div key={ent.id} style={{ display: "flex", alignItems: "center", gap: 6, background: "#1A2027", padding: "5px 8px", borderRadius: 6, minWidth: 0 }}>
                <input
                  className="input-ctrl"
                  data-testid={`bench-trait-name-${idx}`}
                  style={{ flex: "1 1 110px", minWidth: 0, padding: "3px 6px", fontSize: 11 }}
                  value={ent.name}
                  placeholder="Trait name"
                  onChange={(e) => setEntries((p) => p.map((r) => (r.id === ent.id ? { ...r, name: e.target.value } : r)))}
                />
                <input
                  className="input-ctrl"
                  data-testid={`bench-trait-val-${idx}`}
                  style={{ flex: "1 1 80px", minWidth: 0, padding: "3px 6px", fontSize: 11 }}
                  placeholder={ent.kind === "numeric" ? "e.g. 4.2" : "e.g. reniform"}
                  value={ent.value}
                  onChange={(e) => setEntries((p) => p.map((r) => (r.id === ent.id ? { ...r, value: e.target.value } : r)))}
                />
                <span className="mono-num muted" style={{ fontSize: 10.5 }}>{ent.unit}</span>
                <button
                  type="button"
                  className="icon-btn"
                  style={{ width: 22, height: 22 }}
                  aria-label="Remove trait row"
                  onClick={() => setEntries((p) => p.filter((r) => r.id !== ent.id))}
                >
                  <Trash2 size={11} />
                </button>
              </div>
            ))}
          </div>

          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 6 }}>
            <div style={{ display: "flex", alignItems: "center", gap: 6, flexWrap: "wrap" }}>
              <input
                className="input-ctrl"
                data-testid="bench-new-trait-name"
                style={{ width: 155, padding: "3px 7px", fontSize: 11 }}
                placeholder="Add custom trait name..."
                value={newTraitName}
                onChange={(e) => setNewTraitName(e.target.value)}
              />
              <select className="select-ctrl" style={{ padding: "3px 6px", fontSize: 11 }} value={newTraitKind} onChange={(e) => setNewTraitKind(e.target.value as "numeric" | "discrete")}>
                <option value="numeric">Numeric</option>
                <option value="discrete">Discrete State</option>
              </select>
              {newTraitKind === "numeric" && (
                <input className="input-ctrl" style={{ width: 52, padding: "3px 6px", fontSize: 11 }} value={newTraitUnit} onChange={(e) => setNewTraitUnit(e.target.value)} />
              )}
              <button type="button" className="btn" data-testid="bench-add-trait-btn" style={{ padding: "3px 8px", fontSize: 11 }} onClick={addRow}>
                <Plus size={11} /> Add
              </button>
            </div>
            <button
              type="button"
              className="btn btn-primary"
              data-testid="save-bench-traits-btn"
              style={{ padding: "4px 10px", fontSize: 11 }}
              disabled={saving}
              onClick={() => void handleSaveBench()}
            >
              <Save size={11} /> Save Bench Traits
            </button>
          </div>
        </div>
      )}
    </div>
  );
}
