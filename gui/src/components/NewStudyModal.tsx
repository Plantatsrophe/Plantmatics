import { useEffect, useState } from "react";
import { ArrowLeft, ArrowRight, CheckCircle2, CloudDownload, FolderPlus, Layers, UploadCloud, X } from "lucide-react";
import type { ByoTableDraft } from "../api/studyIntakeHpcApi";
import type { StudySummary } from "../hooks/useSessionPersistence";
import type { BauplanProfile, CuratorProfile } from "../types/plantmatics";
import {
  buildScopePayloadFromDraft,
  formatGeographicScopeBadge,
  formatTaxonScopeBadge,
  suggestStudyTitle,
  type ProjectScopeDraft,
  type StudyScopePayload,
} from "../utils/projectScope";
import { ByoTableMapperPanel } from "./ByoTableMapperPanel";
import { ModalShell } from "./ModalShell";
import { ProjectScopeFields } from "./ProjectScopeFields";

export interface CreateStudyPayload extends StudyScopePayload {
  name: string;
  bauplan_id: string;
  evolutionary_mode: string;
  intake_mode: "online" | "local" | "hybrid";
  local_scan_paths: string[];
  determiner_name: string;
  determiner_orcid: string;
  herbarium_header: string;
  byo_table?: ByoTableDraft | null;
}

interface NewStudyModalProps {
  open: boolean;
  bauplans: BauplanProfile[];
  curator: CuratorProfile;
  onChangeCurator?: (next: CuratorProfile) => void;
  onCreateStudy: (payload: CreateStudyPayload) => Promise<StudySummary>;
  onClose: () => void;
}

const DEFAULT_SCOPE_DRAFT: ProjectScopeDraft = {
  taxonRankMode: "genus",
  targetHigherTaxon: "Quercus",
  targetSpeciesText: "",
  autoRecruitNeighbors: false,
  geographicScope: "global",
  countriesText: "",
  statesProvincesText: "",
  tdwgRegionsText: "",
  bboxText: "",
};

export function NewStudyModal(props: NewStudyModalProps) {
  const [step, setStep] = useState<0 | 1 | 2>(0);
  const [scopeDraft, setScopeDraft] = useState<ProjectScopeDraft>(DEFAULT_SCOPE_DRAFT);
  const [name, setName] = useState(() => suggestStudyTitle(DEFAULT_SCOPE_DRAFT));
  const [titleManuallyEdited, setTitleManuallyEdited] = useState(false);
  const [bauplanId, setBauplanId] = useState("auto");
  const [evoMode, setEvoMode] = useState("auto");
  const [intakeMode, setIntakeMode] = useState<"online" | "local" | "hybrid">("hybrid");
  const [determinerName, setDeterminerName] = useState(() => props.curator.curatorName || "");
  const [determinerOrcid, setDeterminerOrcid] = useState(() => props.curator.curatorOrcid || "");
  const [herbariumHeader, setHerbariumHeader] = useState(() => props.curator.herbariumHeader || "");
  const [droppedFiles, setDroppedFiles] = useState<string[]>([]);
  const [byoTable, setByoTable] = useState<ByoTableDraft | null>(null);
  const [dragOver, setDragOver] = useState(false);
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    if (props.open) {
      setDeterminerName(props.curator.curatorName || "");
      setDeterminerOrcid(props.curator.curatorOrcid || "");
      setHerbariumHeader(props.curator.herbariumHeader || "");
    }
  }, [props.open, props.curator.curatorName, props.curator.curatorOrcid, props.curator.herbariumHeader]);

  function handleScopeChange(nextDraft: ProjectScopeDraft) {
    setScopeDraft(nextDraft);
    if (!titleManuallyEdited) {
      setName(suggestStudyTitle(nextDraft));
    }
  }

  const resolvedScope = buildScopePayloadFromDraft(scopeDraft);
  const geoLabel = formatGeographicScopeBadge(
    resolvedScope.geographic_scope,
    resolvedScope.countries,
    resolvedScope.states_provinces,
    resolvedScope.tdwg_regions,
  );
  const taxonLabel = formatTaxonScopeBadge(
    resolvedScope.target_genus,
    resolvedScope.target_species,
    resolvedScope.target_family,
    resolvedScope.target_genera,
  );

  async function handleFinish() {
    setBusy(true);
    try {
      const cleanDet = determinerName.trim();
      const cleanOrcid = determinerOrcid.trim();
      const cleanHdr = herbariumHeader.trim();
      if (cleanDet && props.onChangeCurator) {
        props.onChangeCurator({
          ...props.curator,
          curatorName: cleanDet,
          curatorOrcid: cleanOrcid,
          herbariumHeader: cleanHdr,
        });
      }
      await props.onCreateStudy({
        ...resolvedScope,
        name: name.trim() || suggestStudyTitle(scopeDraft),
        bauplan_id: bauplanId,
        evolutionary_mode: evoMode,
        intake_mode: intakeMode,
        local_scan_paths: droppedFiles,
        determiner_name: cleanDet,
        determiner_orcid: cleanOrcid,
        herbarium_header: cleanHdr,
        byo_table: byoTable,
      });
      setStep(0);
      setScopeDraft(DEFAULT_SCOPE_DRAFT);
      setName(suggestStudyTitle(DEFAULT_SCOPE_DRAFT));
      setTitleManuallyEdited(false);
      setDroppedFiles([]);
      setByoTable(null);
      props.onClose();
    } catch {
      // Error popup is shown by parent onCreateStudy handler; keep modal open for correction
    } finally {
      setBusy(false);
    }
  }

  const landingLabel = intakeMode === "online" ? "Create Study & Open Harvester" : "Create Study & Open Composer";

  return (
    <ModalShell
      open={props.open}
      ariaLabel="Create New Plantmatics Study"
      testId="new-study-modal"
      width="min(760px, 95vw)"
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
            Step {step + 1} of 3 • Configure taxonomic and geographic scope, specimen intake, and isolated study workspace
          </div>
        </div>
        <button type="button" className="icon-btn" aria-label="Close New Study" onClick={props.onClose}>
          <X size={16} />
        </button>
      </div>

      {step === 0 && (
        <div style={{ display: "grid", gap: 12 }}>
          <label style={{ display: "grid", gap: 5 }}>
            <span className="muted" style={{ fontSize: 12 }}>
              Study Title {!titleManuallyEdited && <span>(auto-suggested from taxon &amp; region)</span>}
            </span>
            <input
              className="input-ctrl"
              data-testid="new-study-name-input"
              value={name}
              onChange={(e) => {
                setTitleManuallyEdited(Boolean(e.target.value.trim()));
                setName(e.target.value);
              }}
            />
          </label>

          <ProjectScopeFields
            value={scopeDraft}
            onChange={handleScopeChange}
            bauplanId={bauplanId}
            onChangeBauplanId={setBauplanId}
            bauplans={props.bauplans}
            genusTestId="new-study-genus-input"
          />

          <label style={{ display: "grid", gap: 5 }}>
            <span className="muted" style={{ fontSize: 12 }}>Evolutionary Delimitation Engine</span>
            <select className="select-ctrl" value={evoMode} onChange={(e) => setEvoMode(e.target.value)}>
              <option value="auto">Auto (Resolve from Clade &amp; Ploidy)</option>
              <option value="bifurcating_sexual_msc">Bifurcating Sexual MSC</option>
              <option value="allopolyploid_subgenome_reticulation">Allopolyploid Subgenome Reticulation</option>
              <option value="apomictic_clonal_microspecies">Apomictic Clonal Microspecies</option>
              <option value="homoploid_syngameon">Homoploid Syngameon (Quercus / Salix)</option>
            </select>
          </label>

          <div
            className="panel-card"
            style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 10, display: "grid", gap: 8 }}
          >
            <div style={{ fontSize: 12, fontWeight: 650 }}>Lead Researcher / Determiner Identity</div>
            <div style={{ display: "grid", gridTemplateColumns: "1.35fr 1fr", gap: 8 }}>
              <label style={{ display: "grid", gap: 4 }}>
                <span className="muted" style={{ fontSize: 11.5 }}>Determiner Full Name *</span>
                <input
                  className="input-ctrl"
                  data-testid="new-study-determiner-input"
                  placeholder="e.g. J. Brandon Fuller"
                  value={determinerName}
                  onChange={(e) => setDeterminerName(e.target.value)}
                />
              </label>
              <label style={{ display: "grid", gap: 4 }}>
                <span className="muted" style={{ fontSize: 11.5 }}>ORCID iD (optional)</span>
                <input
                  className="input-ctrl mono-num"
                  data-testid="new-study-orcid-input"
                  placeholder="0000-0000-0000-0000"
                  value={determinerOrcid}
                  onChange={(e) => setDeterminerOrcid(e.target.value)}
                />
              </label>
            </div>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Herbarium / Institution Slip Header (optional)</span>
              <input
                className="input-ctrl"
                data-testid="new-study-header-input"
                placeholder="e.g. UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP"
                value={herbariumHeader}
                onChange={(e) => setHerbariumHeader(e.target.value)}
              />
            </label>
            {!determinerName.trim() && (
              <div className="muted" style={{ fontSize: 11, color: "var(--status-warn)" }}>
                Enter the lead researcher or determiner name to stamp onto herbarium annotation slips and Darwin Core exports.
              </div>
            )}
          </div>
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
        <div
          className="panel-card"
          data-testid="new-study-review-card"
          style={{ background: "var(--bg-canvas)", boxShadow: "none", display: "grid", gap: 8 }}
        >
          <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <FolderPlus size={18} color="var(--accent-botanical)" />
            <strong style={{ fontSize: 14.5 }}>{name || suggestStudyTitle(scopeDraft)}</strong>
          </div>
          <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
            <span className="chip active taxon-serif">{taxonLabel}</span>
            <span className="chip active">{geoLabel}</span>
            <span className="chip">Bauplan: {bauplanId}</span>
            <span className="chip">Intake: {intakeMode}</span>
            {determinerName.trim() && <span className="chip">Det.: {determinerName.trim()}</span>}
            {resolvedScope.auto_recruit_neighbors && <span className="chip">Auto-recruit confusion neighbors</span>}
          </div>
          {herbariumHeader.trim() && (
            <div className="muted" style={{ fontSize: 12 }}>
              Slip Header: <span style={{ color: "var(--text-primary)" }}>{herbariumHeader.trim()}</span>
            </div>
          )}
          {resolvedScope.target_species.length > 0 && (
            <div className="muted" style={{ fontSize: 12 }}>
              Target species:{" "}
              <span className="taxon-serif" style={{ color: "var(--text-primary)" }}>
                {resolvedScope.target_species.join(", ")}
              </span>
            </div>
          )}
          {byoTable && (
            <div className="muted" style={{ fontSize: 12 }}>
              Mapped Spreadsheet: {byoTable.filename} ({byoTable.n_rows} rows{byoTable.filter_to_study_scope ? ", filtered to scope on import" : ", out-of-scope rows flagged non-destructively"})
            </div>
          )}
          <div className="muted" style={{ fontSize: 12 }}>
            Creates an isolated study workspace with its own SQLite WAL database, pre-routed <code>harvester_plan.json</code>, <code>scans/</code> directory, and <code>exports/</code> folder.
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
            disabled={step === 0 && !determinerName.trim()}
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
            <CheckCircle2 size={14} /> {busy ? "Creating Study..." : landingLabel}
          </button>
        )}
      </div>
    </ModalShell>
  );
}
