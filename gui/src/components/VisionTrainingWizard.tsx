import { useEffect, useState } from "react";
import { AlertTriangle, BookOpen, Database, Plus, ShieldAlert, Sparkles } from "lucide-react";
import {
  visionTrainingApi,
  type BauplanStarterPreset,
  type TrainingSessionSnapshot,
  type VisionTemplatesResponse,
} from "../api/visionTrainingApi";
import type { CuratorProfile, SandboxVoucher } from "../types/plantmatics";
import { VisionTrainingEvalSteps } from "./VisionTrainingEvalSteps";

interface VisionTrainingWizardProps {
  activeBauplanId: string;
  curator: CuratorProfile;
  vouchers: SandboxVoucher[];
  studyExportsDir?: string;
  externalStep?: number;
  onOpenTutorial: () => void;
  onToast: (msg: string) => void;
}

const HARD_NEGATIVE_KINDS = [
  { id: "barcode", label: "Barcode" },
  { id: "herbarium_stamp", label: "Herbarium Stamp" },
  { id: "color_card", label: "Color Card" },
  { id: "mounting_tape", label: "Mounting Tape" },
];

export function VisionTrainingWizard(props: VisionTrainingWizardProps) {
  const [step, setStep] = useState<number>(1);
  const [catalog, setCatalog] = useState<VisionTemplatesResponse | null>(null);
  const [templateId, setTemplateId] = useState("coral_ordinal");
  const [traitName, setTraitName] = useState("Abaxial Pubescence");
  const [organTarget, setOrganTarget] = useState("basal_leaf_lamina");
  const [classLabelsText, setClassLabelsText] = useState("reniform, peltate, linear, absent");
  const [unit, setUnit] = useState("mm");
  const [landmarksText, setLandmarksText] = useState("Apex, Sinus Base, Petiole Attachment, Left Lobe Tip");
  const [ordinalAnchors, setOrdinalAnchors] = useState([
    { level: 0, label: "Glabrous", description: "No visible trichomes" },
    { level: 1, label: "Sparse", description: "Scattered hairs on veins" },
    { level: 2, label: "Moderate", description: "Even floccose layer" },
    { level: 3, label: "Dense Tomentose", description: "Matted wool obscuring epidermis" },
  ]);

  const [session, setSession] = useState<TrainingSessionSnapshot | null>(null);
  const [activeCat, setActiveCat] = useState("");
  const [scoreInput, setScoreInput] = useState("2");
  const [leaveOneHerbOut, setLeaveOneHerbOut] = useState(false);
  const [onnxPathInput, setOnnxPathInput] = useState("");
  const [busy, setBusy] = useState(false);
  const [statusMsg, setStatusMsg] = useState("");

  useEffect(() => {
    void visionTrainingApi.getTemplates(props.activeBauplanId).then(setCatalog).catch(() => null);
  }, [props.activeBauplanId]);

  useEffect(() => {
    if (props.externalStep && props.externalStep >= 1 && props.externalStep <= 5) setStep(props.externalStep);
  }, [props.externalStep]);

  const previewSlug = `custom_${traitName.trim().toLowerCase().replace(/[^a-z0-9]+/g, "_").replace(/^_|_$/g, "") || "botanical_trait"}`;
  const activeVoucher =
    props.vouchers.find((v) => v.catalogNumber === activeCat) || props.vouchers[0] || null;

  function applyStarterPreset(p: BauplanStarterPreset) {
    setTemplateId(p.template_id);
    setTraitName(p.trait_name);
    setOrganTarget(p.organ_target);
    if (p.class_labels?.length) setClassLabelsText(p.class_labels.join(", "));
    if (p.ordinal_anchors?.length) setOrdinalAnchors(p.ordinal_anchors);
    if (p.unit) setUnit(p.unit);
    if (p.landmark_names?.length) setLandmarksText(p.landmark_names.join(", "));
  }

  async function handleCreateSession() {
    setBusy(true);
    setStatusMsg("");
    try {
      const snap = await visionTrainingApi.createSession({
        template_id: templateId,
        trait_name: traitName,
        organ_target: organTarget,
        bauplan_id: props.activeBauplanId,
        class_labels: classLabelsText.split(",").map((s) => s.trim()).filter(Boolean),
        ordinal_anchors: ordinalAnchors,
        unit,
        landmark_names: landmarksText.split(",").map((s) => s.trim()).filter(Boolean),
        candidate_vouchers: props.vouchers.map((v) => ({
          catalogNumber: v.catalogNumber,
          species_standardized: v.species_standardized,
          institutionCode: v.institutionCode,
          pixels_per_mm: v.pixels_per_mm,
        })),
      });
      setSession(snap);
      setActiveCat(snap.active_learning_queue[0]?.catalogNumber || props.vouchers[0]?.catalogNumber || "VOUCHER_01");
      setStep(2);
      props.onToast(`Training session initialized for "${snap.trait_schema.trait_name}" (${snap.trait_schema.column_slug}).`);
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setStatusMsg(em);
      props.onToast(`Training init failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSeedStarter() {
    if (!session) return;
    setBusy(true);
    try {
      const snap = await visionTrainingApi.seedStarterBatch(session.session_id);
      setSession(snap);
      props.onToast(`Loaded ${snap.label_balance.n_total} multi-herbarium starter annotations.`);
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setStatusMsg(em);
      props.onToast(`Starter seed failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleAddAnnotation(hardNegKind?: string) {
    if (!session) return;
    setBusy(true);
    const cat = activeVoucher?.catalogNumber || activeCat || `SHEET_${session.annotations.length + 1}`;
    const schema = session.trait_schema;
    try {
      const payload: Record<string, unknown> = {
        catalogNumber: cat,
        species: activeVoucher?.species_standardized || "Study Taxon",
        institutionCode: activeVoucher?.institutionCode || "LOCAL",
        recordedBy: activeVoucher?.recordedBy || "Curator",
        recordNumber: activeVoucher?.recordNumber || String(100 + session.annotations.length),
        pixels_per_mm: activeVoucher?.pixels_per_mm || 11.8,
        is_hard_negative: Boolean(hardNegKind),
        hard_negative_kind: hardNegKind || null,
      };
      if (hardNegKind) {
        payload.label = `hard_negative:${hardNegKind}`;
        payload.value = -1;
      } else if (schema.template_id === "coral_ordinal") {
        const sc = Math.max(0, Math.min(schema.ordinal_anchors.length - 1, Number(scoreInput) || 0));
        payload.ordinal_score = sc;
        payload.value = sc;
        payload.label = schema.ordinal_anchors[sc]?.label || `Level ${sc}`;
      } else if (schema.template_id === "discrete_classifier") {
        payload.label = scoreInput || schema.class_labels[0] || "state_a";
      } else if (schema.template_id === "continuous_regressor") {
        const fv = Number(scoreInput) || 3.5;
        payload.value = fv;
        payload.label = `${fv} ${schema.unit}`;
      } else if (schema.template_id === "keypoint_landmarker") {
        payload.keypoints = schema.landmark_names.map((nm, j) => ({ name: nm, x: 25 + j * 14, y: 28 + j * 12 }));
        payload.value = 50;
        payload.label = `${schema.landmark_names.length} landmarks`;
      } else {
        payload.boxes = [{ x: 30, y: 26, w: 22, h: 20, label: schema.class_labels[0] || schema.organ_target }];
        payload.value = 1;
        payload.label = `1x ${schema.class_labels[0] || schema.organ_target}`;
      }
      const snap = await visionTrainingApi.upsertAnnotation(session.session_id, payload);
      setSession(snap);
      if (snap.active_learning_queue[0]) setActiveCat(snap.active_learning_queue[0].catalogNumber);
      props.onToast(hardNegKind ? `Tagged ${hardNegKind} hard negative on ${cat}.` : `Saved label for ${cat}.`);
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setStatusMsg(em);
      props.onToast(`Failed to save label: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleRunTrain() {
    if (!session) return;
    setBusy(true);
    setStatusMsg("");
    try {
      const res = await visionTrainingApi.runTier1Training(session.session_id, {
        leave_one_herbarium_out: leaveOneHerbOut,
        n_splits: 5,
        author_name: props.curator.curatorName,
        author_orcid: props.curator.curatorOrcid,
      });
      setSession(res.session);
      setStep(4);
      props.onToast(
        res.training_result.scorecard.passed_all_gates
          ? "Tier 1 model passed all 4 held-out Validity Gates!"
          : "Training finished; inspect flagged gates and errors below.",
      );
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setStatusMsg(em);
      props.onToast(`Tier 1 training failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleExportTier2() {
    if (!session) return;
    setBusy(true);
    try {
      const outDir = props.studyExportsDir ? `${props.studyExportsDir}/tier2_${session.trait_schema.column_slug}` : undefined;
      const res = await visionTrainingApi.exportTier2(session.session_id, { output_dir: outDir, include_slurm_script: true });
      setStatusMsg(`Tier 2 YOLO/COCO dataset + GPU/SLURM scripts exported to ${String(res.export_dir)}`);
      props.onToast("Exported stratified YOLO/COCO training bundle + SLURM script.");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setStatusMsg(em);
      props.onToast(`Tier 2 export failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleImportOnnx() {
    if (!session || !onnxPathInput.trim()) {
      props.onToast("Failed to attach checkpoint: enter a path to an .onnx model file first.");
      return;
    }
    setBusy(true);
    try {
      const res = await visionTrainingApi.importOnnx(session.session_id, onnxPathInput.trim());
      setStatusMsg(`Imported verified .onnx checkpoint (${String(res.original_filename)}).`);
      props.onToast("External .onnx checkpoint attached to training session.");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setStatusMsg(em);
      props.onToast(`ONNX attach failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handlePackageAndActivate() {
    if (!session) return;
    setBusy(true);
    try {
      const studyDir = props.studyExportsDir ? props.studyExportsDir.replace(/\/exports\/?$/, "") : undefined;
      const res = await visionTrainingApi.packageAndActivate(session.session_id, {
        author_name: props.curator.curatorName,
        author_orcid: props.curator.curatorOrcid,
        study_dir: studyDir,
      });
      setStatusMsg(`Activated in Study Step 02 & exported signed .pmplugin (${String(res.plugin_id)}).`);
      props.onToast("Custom trait model activated in Study and packaged as signed .pmplugin!");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setStatusMsg(em);
      props.onToast(`Plugin activation failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  return (
    <div className="panel-card" data-testid="vision-training-wizard" style={{ display: "flex", flexDirection: "column", gap: 14 }}>
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 10 }}>
        <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
          {["1. Trait & Schema", "2. Guided Labeling", "3. Train (Tier 1 / 2)", "4. Error Inspector & 4-Gate", "5. Activate & .pmplugin"].map((lbl, idx) => {
            const sNum = idx + 1;
            const disabled = sNum > 1 && !session;
            return (
              <button
                key={lbl}
                type="button"
                className={`chip ${step === sNum ? "active" : ""}`}
                data-testid={`vtrain-step-tab-${sNum}`}
                disabled={disabled}
                onClick={() => setStep(sNum)}
              >
                {lbl}
              </button>
            );
          })}
        </div>
        <button type="button" className="btn" data-testid="vtrain-open-tutorial-btn" onClick={props.onOpenTutorial}>
          <BookOpen size={13} /> Training Tutorial
        </button>
      </div>

      {statusMsg && (
        <div data-testid="vtrain-status-banner" style={{ fontSize: 12, padding: "8px 11px", borderRadius: 8, background: "var(--bg-canvas)", border: "1px solid var(--border-subtle)" }}>
          {statusMsg}
        </div>
      )}

      {step === 1 && (
        <div style={{ display: "grid", gap: 12 }}>
          {catalog?.bauplan_starter_presets && catalog.bauplan_starter_presets.length > 0 && (
            <div style={{ display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
              <span className="muted" style={{ fontSize: 11.5 }}><Sparkles size={12} /> Editable Bauplan Starter Chips:</span>
              {catalog.bauplan_starter_presets.map((p) => (
                <button key={p.preset_id} type="button" className="chip" data-testid={`vtrain-preset-${p.preset_id}`} onClick={() => applyStarterPreset(p)}>
                  {p.chip_label}
                </button>
              ))}
            </div>
          )}

          <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fit, minmax(210px, 1fr))", gap: 8 }}>
            {(catalog?.templates || []).map((t) => (
              <button
                key={t.template_id}
                type="button"
                className="panel-card"
                data-testid={`vtrain-template-${t.template_id}`}
                onClick={() => setTemplateId(t.template_id)}
                style={{
                  textAlign: "left", padding: 11, boxShadow: "none", cursor: "pointer",
                  background: templateId === t.template_id ? "rgba(0,158,115,0.12)" : "var(--bg-canvas)",
                  borderColor: templateId === t.template_id ? "var(--accent-botanical)" : "var(--border-subtle)",
                }}
              >
                <div style={{ fontWeight: 700, fontSize: 12.5 }}>{t.short_label}</div>
                <div className="muted" style={{ fontSize: 11, marginTop: 3 }}>{t.description}</div>
              </button>
            ))}
          </div>

          <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fit, minmax(240px, 1fr))", gap: 10 }}>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Custom Trait Name (propagates to DB, MFA & Keys)</span>
              <input className="input-ctrl" data-testid="vtrain-trait-name-input" value={traitName} onChange={(e) => setTraitName(e.target.value)} placeholder="e.g., Indusium Shape or Perigynium Beak Length" />
            </label>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Target Bauplan Organ</span>
              <input className="input-ctrl" data-testid="vtrain-organ-target-input" value={organTarget} onChange={(e) => setOrganTarget(e.target.value)} placeholder="e.g., sorus, cupule, perigynium" />
            </label>
          </div>

          {(templateId === "discrete_classifier" || templateId === "organ_detection_mask") && (
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Custom Class Labels (comma-separated)</span>
              <input className="input-ctrl" data-testid="vtrain-class-labels-input" value={classLabelsText} onChange={(e) => setClassLabelsText(e.target.value)} />
            </label>
          )}
          {templateId === "continuous_regressor" && (
            <label style={{ display: "grid", gap: 4, maxWidth: 220 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Physical Measurement Unit</span>
              <input className="input-ctrl" data-testid="vtrain-unit-input" value={unit} onChange={(e) => setUnit(e.target.value)} placeholder="mm, cm, count, ratio" />
            </label>
          )}
          {templateId === "keypoint_landmarker" && (
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11.5 }}>Ordered Homologous Landmark Names LM1..LMk (comma-separated)</span>
              <input className="input-ctrl" data-testid="vtrain-landmarks-input" value={landmarksText} onChange={(e) => setLandmarksText(e.target.value)} />
            </label>
          )}
          {templateId === "coral_ordinal" && (
            <div style={{ display: "grid", gap: 6 }}>
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
                <span className="muted" style={{ fontSize: 11.5 }}>Custom CORAL Ordinal Levels (0 to {ordinalAnchors.length - 1})</span>
                <button
                  type="button"
                  className="btn"
                  style={{ padding: "2px 8px", fontSize: 11 }}
                  onClick={() => setOrdinalAnchors((p) => [...p, { level: p.length, label: `Level ${p.length}`, description: "Anchor description" }])}
                >
                  <Plus size={11} /> Add Level
                </button>
              </div>
              <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fit, minmax(220px, 1fr))", gap: 6 }}>
                {ordinalAnchors.map((anc, i) => (
                  <div key={i} style={{ display: "flex", gap: 6, alignItems: "center", background: "var(--bg-canvas)", padding: 6, borderRadius: 7 }}>
                    <span className="mono-num" style={{ fontWeight: 700, fontSize: 11 }}>{i}</span>
                    <input
                      className="input-ctrl"
                      style={{ flex: 1, padding: "3px 6px", fontSize: 11.5 }}
                      value={anc.label}
                      onChange={(e) => setOrdinalAnchors((p) => p.map((r, j) => (j === i ? { ...r, label: e.target.value } : r)))}
                    />
                  </div>
                ))}
              </div>
            </div>
          )}

          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 10, paddingTop: 4 }}>
            <span className="mono-num muted" style={{ fontSize: 11.5 }} data-testid="vtrain-slug-preview">
              <Database size={12} /> SQLite / MFA / Key Column: <strong>{previewSlug}</strong>
            </span>
            <button type="button" className="btn btn-primary" data-testid="vtrain-create-session-btn" disabled={busy || !traitName.trim()} onClick={() => void handleCreateSession()}>
              Create Trait Training Session & Begin Labeling
            </button>
          </div>
        </div>
      )}

      {step === 2 && session && (
        <div style={{ display: "grid", gap: 12 }}>
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8 }}>
            <div style={{ display: "flex", gap: 8, flexWrap: "wrap", alignItems: "center" }}>
              <span className="chip active" data-testid="vtrain-label-count">Labeled: {session.label_balance.n_total}</span>
              <span className="chip">Taxa: {session.label_balance.n_taxa}</span>
              <span className="chip">Herbaria: {session.label_balance.n_herbaria}</span>
              <span className="chip">Hard Negatives: {session.label_balance.n_hard_negatives}</span>
            </div>
            <div style={{ display: "flex", gap: 8 }}>
              <button type="button" className="btn" data-testid="vtrain-seed-starter-btn" disabled={busy} onClick={() => void handleSeedStarter()}>
                <Sparkles size={13} /> Load Starter Batch (16 Multi-Herbarium Sheets)
              </button>
              <button type="button" className="btn btn-primary" data-testid="vtrain-goto-train-btn" disabled={!session.label_balance.ready_to_train} onClick={() => setStep(3)}>
                Proceed to Training
              </button>
            </div>
          </div>

          <div className="progress-track">
            <div className="progress-fill" style={{ width: `${session.label_balance.readiness_pct}%` }} />
          </div>

          {session.label_balance.warnings.length > 0 && (
            <div style={{ fontSize: 11.5, color: "var(--stream-caution)", display: "flex", gap: 6, alignItems: "center" }}>
              <AlertTriangle size={13} /> {session.label_balance.warnings[0]}
            </div>
          )}

          <div className="grid-golden">
            <div style={{ display: "grid", gap: 8 }}>
              <div style={{ fontSize: 12, fontWeight: 650 }}>Active Sheet: {activeVoucher?.catalogNumber || activeCat} ({activeVoucher?.species_standardized || "Custom Study"})</div>
              {activeVoucher && (
                <div style={{ height: 190, background: "var(--bg-lightbox)", borderRadius: 10, display: "flex", justifyContent: "center", overflow: "hidden" }}>
                  <img src={activeVoucher.sheet_image_uri} alt={activeVoucher.catalogNumber} style={{ height: "100%", objectFit: "contain" }} />
                </div>
              )}
              <div style={{ display: "flex", gap: 6, flexWrap: "wrap", alignItems: "center" }}>
                <input
                  className="input-ctrl"
                  data-testid="vtrain-quick-score-input"
                  style={{ width: 150, fontSize: 12 }}
                  value={scoreInput}
                  onChange={(e) => setScoreInput(e.target.value)}
                  placeholder="Label / score / value"
                />
                <button type="button" className="btn btn-primary" data-testid="vtrain-save-label-btn" disabled={busy} onClick={() => void handleAddAnnotation()}>
                  Save Label
                </button>
                {HARD_NEGATIVE_KINDS.map((hn) => (
                  <button key={hn.id} type="button" className="chip" data-testid={`vtrain-hardneg-${hn.id}`} disabled={busy} onClick={() => void handleAddAnnotation(hn.id)}>
                    <ShieldAlert size={11} /> {hn.label}
                  </button>
                ))}
              </div>
            </div>

            <div style={{ display: "grid", gap: 6, alignContent: "start" }}>
              <div style={{ fontSize: 12, fontWeight: 650 }}>Active Learning: Next Best Sheet Queue</div>
              {session.active_learning_queue.slice(0, 5).map((q) => (
                <button
                  key={q.catalogNumber}
                  type="button"
                  className="panel-card"
                  data-testid={`vtrain-queue-${q.catalogNumber}`}
                  onClick={() => setActiveCat(q.catalogNumber)}
                  style={{ textAlign: "left", padding: "7px 10px", boxShadow: "none", cursor: "pointer", background: "var(--bg-canvas)" }}
                >
                  <div style={{ fontSize: 11.5, fontWeight: 650 }}>{q.catalogNumber} • {q.species_standardized} ({q.institutionCode})</div>
                  <div className="muted" style={{ fontSize: 10.5 }}>{q.reason}</div>
                </button>
              ))}
              {session.active_learning_queue.length === 0 && (
                <div className="muted" style={{ fontSize: 11.5 }}>All loaded candidate sheets labeled! Ready for grouped CV training.</div>
              )}
            </div>
          </div>
        </div>
      )}

      {step >= 3 && session && (
        <VisionTrainingEvalSteps
          step={step}
          session={session}
          leaveOneHerbOut={leaveOneHerbOut}
          onnxPathInput={onnxPathInput}
          busy={busy}
          onChangeLoho={setLeaveOneHerbOut}
          onChangeOnnxPath={setOnnxPathInput}
          onRunTrain={() => void handleRunTrain()}
          onExportTier2={() => void handleExportTier2()}
          onImportOnnx={() => void handleImportOnnx()}
          onGoToStep={setStep}
          onPackageAndActivate={() => void handlePackageAndActivate()}
        />
      )}
    </div>
  );
}
