import { useState } from "react";
import { ArrowLeft, ArrowRight, CheckCircle2, CloudDownload, FolderPlus, Layers, UploadCloud, X } from "lucide-react";
import type { ByoTableDraft } from "../api/studyIntakeHpcApi";
import type { StudySummary } from "../hooks/useSessionPersistence";
import type { BauplanProfile } from "../types/plantmatics";
import { ByoTableMapperPanel } from "./ByoTableMapperPanel";
import { ModalShell } from "./ModalShell";

interface NewStudyModalProps {
  open: boolean;
  bauplans: BauplanProfile[];
  onCreateStudy: (payload: {
    name: string;
    target_genus: string;
    bauplan_id: string;
    evolutionary_mode: string;
    intake_mode: "online" | "local" | "hybrid";
    local_scan_paths: string[];
    byo_table?: ByoTableDraft | null;
  }) => Promise<StudySummary>;
  onClose: () => void;
}

export function NewStudyModal(props: NewStudyModalProps) {
  const [step, setStep] = useState<0 | 1 | 2>(0);
  const [name, setName] = useState("Eastern NA Taxonomic Revision");
  const [genus, setGenus] = useState("Quercus");
  const [bauplanId, setBauplanId] = useState("auto");
  const [evoMode, setEvoMode] = useState("auto");
  const [intakeMode, setIntakeMode] = useState<"online" | "local" | "hybrid">("hybrid");
  const [droppedFiles, setDroppedFiles] = useState<string[]>([]);
  const [byoTable, setByoTable] = useState<ByoTableDraft | null>(null);
  const [dragOver, setDragOver] = useState(false);
  const [busy, setBusy] = useState(false);

  async function handleFinish() {
    setBusy(true);
    try {
      await props.onCreateStudy({
        name: name.trim() || `${genus} Study`,
        target_genus: genus.trim() || "Packera",
        bauplan_id: bauplanId,
        evolutionary_mode: evoMode,
        intake_mode: intakeMode,
        local_scan_paths: droppedFiles,
        byo_table: byoTable,
      });
      setStep(0);
      setDroppedFiles([]);
      setByoTable(null);
      props.onClose();
    } catch {
      // Error popup is shown by parent onCreateStudy handler; keep modal open for correction
    } finally {
      setBusy(false);
    }
  }

  return (
    <ModalShell
      open={props.open}
      ariaLabel="Create New Plantmatics Study"
      testId="new-study-modal"
      width="min(680px, 94vw)"
      onClose={props.onClose}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "flex-start", marginBottom: 14 }}>
        <div>
          <div className="stepper-dots">
            {[0, 1, 2].map((i) => (
              <span key={i} className={`stepper-dot ${i < step ? "done" : i === step ? "current" : ""}`} />
            ))}
          </div>
          <h2 style={{ margin: "4px 0 0", fontSize: 18, fontWeight: 700 }}>New Vascular Plant Study</h2>
          <div className="muted" style={{ fontSize: 12 }}>
            Step {step + 1} of 3 • Configure taxonomic scope, specimen intake, and isolated study workspace
          </div>
        </div>
        <button type="button" className="icon-btn" aria-label="Close New Study" onClick={props.onClose}>
          <X size={16} />
        </button>
      </div>

      {step === 0 && (
        <div style={{ display: "grid", gap: 12 }}>
          <label style={{ display: "grid", gap: 5 }}>
            <span className="muted" style={{ fontSize: 12 }}>Study Title</span>
            <input
              className="input-ctrl"
              data-testid="new-study-name-input"
              value={name}
              onChange={(e) => setName(e.target.value)}
            />
          </label>
          <div className="grid-2" style={{ gap: 10 }}>
            <label style={{ display: "grid", gap: 5 }}>
              <span className="muted" style={{ fontSize: 12 }}>Target Vascular Genus</span>
              <input
                className="input-ctrl taxon-serif"
                data-testid="new-study-genus-input"
                value={genus}
                onChange={(e) => setGenus(e.target.value)}
                placeholder="e.g. Packera, Quercus, Carex, Asplenium"
              />
            </label>
            <label style={{ display: "grid", gap: 5 }}>
              <span className="muted" style={{ fontSize: 12 }}>Morphological Bauplan</span>
              <select className="select-ctrl" value={bauplanId} onChange={(e) => setBauplanId(e.target.value)}>
                <option value="auto">Auto-detect from Genus (Recommended)</option>
                {props.bauplans.map((b) => (
                  <option key={b.bauplan_id} value={b.bauplan_id}>{b.display_name}</option>
                ))}
              </select>
            </label>
          </div>
          <label style={{ display: "grid", gap: 5 }}>
            <span className="muted" style={{ fontSize: 12 }}>Evolutionary Delimitation Engine</span>
            <select className="select-ctrl" value={evoMode} onChange={(e) => setEvoMode(e.target.value)}>
              <option value="auto">Auto (Resolve from Clade & Ploidy)</option>
              <option value="bifurcating_sexual_msc">Bifurcating Sexual MSC</option>
              <option value="allopolyploid_subgenome_reticulation">Allopolyploid Subgenome Reticulation</option>
              <option value="apomictic_clonal_microspecies">Apomictic Clonal Microspecies</option>
              <option value="homoploid_syngameon">Homoploid Syngameon (Quercus / Salix)</option>
            </select>
          </label>
        </div>
      )}

      {step === 1 && (
        <div style={{ display: "grid", gap: 12 }}>
          <div className="grid-3" style={{ gap: 10 }}>
            {[
              { id: "hybrid" as const, icon: Layers, title: "Hybrid Intake", desc: "Combine online portal vouchers with local herbarium scans." },
              { id: "online" as const, icon: CloudDownload, title: "Online Portals", desc: "Harvest digitized vouchers from 9 keyless global herbaria plus optional portals." },
              { id: "local" as const, icon: UploadCloud, title: "Local Scans Only", desc: "Use local TIFF/JPEG/PNG/WebP scans and spreadsheets offline." },
            ].map((opt) => {
              const Icon = opt.icon;
              const active = intakeMode === opt.id;
              return (
                <button
                  key={opt.id}
                  type="button"
                  data-testid={`intake-mode-${opt.id}`}
                  className="panel-card"
                  style={{
                    textAlign: "left",
                    cursor: "pointer",
                    boxShadow: "none",
                    padding: 12,
                    borderColor: active ? "var(--accent-botanical)" : "var(--border-subtle)",
                    background: active ? "var(--accent-soft)" : "var(--bg-canvas)",
                  }}
                  onClick={() => setIntakeMode(opt.id)}
                >
                  <Icon size={16} color={active ? "var(--accent-botanical)" : "var(--text-muted)"} />
                  <div style={{ fontWeight: 650, fontSize: 13, marginTop: 6 }}>{opt.title}</div>
                  <div className="muted" style={{ fontSize: 11.5, marginTop: 3 }}>{opt.desc}</div>
                </button>
              );
            })}
          </div>

          {intakeMode !== "online" && (
            <>
              <ByoTableMapperPanel value={byoTable} onChange={setByoTable} />
              <label
                className={`dropzone-box ${dragOver ? "dragover" : ""}`}
                data-testid="local-scan-dropzone"
                onDragOver={(e) => { e.preventDefault(); setDragOver(true); }}
                onDragLeave={() => setDragOver(false)}
                onDrop={(e) => {
                  e.preventDefault();
                  setDragOver(false);
                  const names = Array.from(e.dataTransfer.files).map((f) => f.name);
                  if (names.length) setDroppedFiles((prev) => Array.from(new Set([...prev, ...names])));
                }}
              >
                <UploadCloud size={20} color="var(--accent-botanical)" />
                <div style={{ fontWeight: 600, fontSize: 12.5, marginTop: 4 }}>
                  Or Drop Herbarium Scan Images (TIFF, JPEG, PNG, WebP)
                </div>
                <div className="muted" style={{ fontSize: 11, marginTop: 2 }}>
                  Strictly vouchered intake only • Click to browse local files
                </div>
                <input
                  type="file"
                  multiple
                  accept=".tif,.tiff,.jpg,.jpeg,.png,.webp"
                  style={{ display: "none" }}
                  onChange={(e) => {
                    const names = Array.from(e.target.files || []).map((f) => f.name);
                    if (names.length) setDroppedFiles((prev) => Array.from(new Set([...prev, ...names])));
                  }}
                />
                {droppedFiles.length > 0 && (
                  <div style={{ marginTop: 8, display: "flex", gap: 6, flexWrap: "wrap", justifyContent: "center" }}>
                    {droppedFiles.slice(0, 6).map((f) => (
                      <span key={f} className="chip active">{f}</span>
                    ))}
                    {droppedFiles.length > 6 && <span className="chip">+{droppedFiles.length - 6} more</span>}
                  </div>
                )}
              </label>
            </>
          )}
        </div>
      )}

      {step === 2 && (
        <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", display: "grid", gap: 8 }}>
          <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <FolderPlus size={18} color="var(--accent-botanical)" />
            <strong style={{ fontSize: 14.5 }}>{name}</strong>
          </div>
          <div className="muted" style={{ fontSize: 12.5 }}>
            Genus: <span className="taxon-serif" style={{ color: "var(--text-primary)" }}>{genus}</span> • Bauplan: {bauplanId} • Intake: {intakeMode}
            {byoTable ? ` • Mapped Spreadsheet: ${byoTable.filename} (${byoTable.n_rows} rows)` : ""}
          </div>
          <div className="muted" style={{ fontSize: 12 }}>
            Creates an isolated study workspace with its own SQLite WAL database, <code>scans/</code> intake directory, and <code>exports/</code> publication folder.
          </div>
        </div>
      )}

      <div style={{ display: "flex", justifyContent: "space-between", marginTop: 16 }}>
        <button
          type="button"
          className="btn btn-ghost"
          disabled={step === 0}
          onClick={() => setStep((s) => (s > 0 ? ((s - 1) as 0 | 1 | 2) : 0))}
        >
          <ArrowLeft size={14} /> Back
        </button>
        {step < 2 ? (
          <button
            type="button"
            className="btn btn-primary"
            data-testid="new-study-next-btn"
            onClick={() => setStep((s) => ((s + 1) as 0 | 1 | 2))}
          >
            Continue <ArrowRight size={14} />
          </button>
        ) : (
          <button
            type="button"
            className="btn btn-primary"
            data-testid="new-study-create-btn"
            disabled={busy}
            onClick={() => void handleFinish()}
          >
            <CheckCircle2 size={14} /> {busy ? "Creating Study..." : "Create Study & Open Composer"}
          </button>
        )}
      </div>
    </ModalShell>
  );
}
