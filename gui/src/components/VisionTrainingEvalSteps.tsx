import { CheckCircle2, Cpu, Download, Lock, Package, Play, RefreshCw, Upload, XCircle } from "lucide-react";
import type { TrainingSessionSnapshot } from "../api/visionTrainingApi";

interface VisionTrainingEvalStepsProps {
  step: number;
  session: TrainingSessionSnapshot;
  leaveOneHerbOut: boolean;
  onnxPathInput: string;
  busy: boolean;
  onChangeLoho: (v: boolean) => void;
  onChangeOnnxPath: (v: string) => void;
  onRunTrain: () => void;
  onExportTier2: () => void;
  onImportOnnx: () => void;
  onGoToStep: (s: number) => void;
  onPackageAndActivate: () => void;
}

export function VisionTrainingEvalSteps(props: VisionTrainingEvalStepsProps) {
  const { session, step, busy } = props;
  const lastTrain = session.last_training;
  const passedAll = Boolean(lastTrain?.scorecard?.passed_all_gates);

  if (step === 3) {
    return (
      <div style={{ display: "grid", gap: 12 }}>
        <label style={{ display: "inline-flex", alignItems: "center", gap: 8, fontSize: 12.5 }}>
          <input
            type="checkbox"
            data-testid="vtrain-loho-checkbox"
            checked={props.leaveOneHerbOut}
            onChange={(e) => props.onChangeLoho(e.target.checked)}
          />
          Enable Leave-One-Herbarium-Out Cross-Validation (tests cross-scanner generalization across institutions)
        </label>
        <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fit, minmax(280px, 1fr))", gap: 12 }}>
          <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", display: "grid", gap: 8 }}>
            <strong style={{ fontSize: 13 }}><Cpu size={14} /> Tier 1: Native CPU Instant Training</strong>
            <span className="muted" style={{ fontSize: 11.5 }}>
              Fits a DPI-normalized regularized botanical model with taxon inverse-frequency balancing and voucher/exsiccatae-grouped folds right on your laptop.
            </span>
            <button type="button" className="btn btn-primary" data-testid="vtrain-run-tier1-btn" disabled={busy} onClick={props.onRunTrain}>
              <Play size={13} /> Train Tier 1 Model & Run 4-Gate Firewall
            </button>
          </div>
          <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", display: "grid", gap: 8 }}>
            <strong style={{ fontSize: 13 }}><Download size={14} /> Tier 2: Heavy GPU / HPC Export & .onnx Drop-In</strong>
            <span className="muted" style={{ fontSize: 11.5 }}>
              Export a leakage-proof YOLO26x/COCO dataset plus GPU & SLURM scripts, or attach an externally trained .onnx checkpoint.
            </span>
            <button type="button" className="btn" data-testid="vtrain-export-tier2-btn" disabled={busy} onClick={props.onExportTier2}>
              <Download size={13} /> Export YOLO/COCO + SLURM Bundle
            </button>
            <div style={{ display: "flex", gap: 6 }}>
              <input
                className="input-ctrl"
                style={{ flex: 1, fontSize: 11.5 }}
                placeholder="/path/to/trained_sidecar.onnx"
                value={props.onnxPathInput}
                onChange={(e) => props.onChangeOnnxPath(e.target.value)}
              />
              <button type="button" className="btn" disabled={busy || !props.onnxPathInput.trim()} onClick={props.onImportOnnx}>
                <Upload size={12} /> Import .onnx
              </button>
            </div>
          </div>
        </div>
      </div>
    );
  }

  if (step === 4 && lastTrain) {
    return (
      <div style={{ display: "grid", gap: 12 }}>
        <div
          className={`guardrail-banner ${passedAll ? "ok" : "err"}`}
          data-testid="vtrain-four-gate-verdict"
          style={{ flexDirection: "column", alignItems: "stretch", marginBottom: 0 }}
        >
          <strong style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
            {passedAll ? <CheckCircle2 size={16} color="var(--stream-pass)" /> : <XCircle size={16} color="var(--stream-conflict)" />}
            {lastTrain.scorecard.verdict} • {lastTrain.split_strategy} ({lastTrain.n_folds} folds)
          </strong>
          <div style={{ display: "grid", gap: 5, marginTop: 8 }}>
            {lastTrain.scorecard.gates.map((g) => (
              <div key={g.gate} style={{ fontSize: 12, display: "flex", justifyContent: "space-between", gap: 8 }}>
                <span><strong>{g.passed ? "PASS" : "FAIL"}</strong> • {g.gate}</span>
                <span className="mono-num">{g.metric}: {g.value} ({g.threshold})</span>
              </div>
            ))}
          </div>
        </div>

        <div style={{ display: "grid", gap: 6 }}>
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
            <strong style={{ fontSize: 12.5 }}>Visual Error Inspector (Hardest Held-Out Vouchers)</strong>
            <div style={{ display: "flex", gap: 6 }}>
              <button type="button" className="btn" style={{ padding: "4px 9px", fontSize: 11.5 }} onClick={props.onRunTrain}>
                <RefreshCw size={12} /> Re-Train
              </button>
              <button type="button" className="btn btn-primary" data-testid="vtrain-goto-activate-btn" style={{ padding: "4px 10px", fontSize: 11.5 }} onClick={() => props.onGoToStep(5)}>
                Review Model Card & Activate
              </button>
            </div>
          </div>
          <div style={{ display: "grid", gridTemplateColumns: "repeat(auto-fit, minmax(220px, 1fr))", gap: 6 }}>
            {lastTrain.worst_errors.slice(0, 4).map((err) => (
              <div key={err.annotation_id} data-testid={`vtrain-error-${err.catalogNumber}`} style={{ padding: "7px 9px", borderRadius: 8, background: "var(--bg-canvas)", border: "1px solid var(--border-subtle)", fontSize: 11.5 }}>
                <div style={{ fontWeight: 650 }}>{err.catalogNumber} ({err.institutionCode})</div>
                <div className="muted">{err.species}</div>
                <div className="mono-num">Truth: {err.ground_truth} • Pred: {err.predicted}</div>
              </div>
            ))}
          </div>
        </div>
      </div>
    );
  }

  if (step === 5 && lastTrain) {
    return (
      <div style={{ display: "grid", gap: 12 }}>
        <div className="panel-card" data-testid="vtrain-model-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", display: "grid", gap: 6, fontSize: 12 }}>
          <strong style={{ fontSize: 13.5 }}>Botanical Model Card • {session.trait_schema.trait_name}</strong>
          <div>Column Slug: <span className="mono-num">{session.trait_schema.column_slug}</span> • Organ: {session.trait_schema.organ_target} • Bauplan: {session.trait_schema.bauplan_id}</div>
          <div>CV Split: {String(lastTrain.botanical_model_card.cv_strategy)} • Anti-Leakage Verified: Yes</div>
          <div>Herbaria Covered: {((lastTrain.botanical_model_card.herbaria_covered as string[]) || []).join(", ")}</div>
          <div>Downstream Propagation: Step 02 SQLite → Step 03/04 MFA → Step 07 Synthesis → Phase D Key ({session.trait_schema.downstream_propagation.phase_d_key_trait_type})</div>
        </div>
        <div style={{ display: "flex", alignItems: "center", gap: 10 }}>
          <button
            type="button"
            className="btn btn-primary"
            data-testid="vtrain-package-activate-btn"
            disabled={!passedAll || busy}
            onClick={props.onPackageAndActivate}
          >
            {passedAll ? <Package size={14} /> : <Lock size={14} />}
            Activate in Active Study & Export Signed .pmplugin
          </button>
          {!passedAll && <span className="muted" style={{ fontSize: 11.5 }}>Locked until all 4 held-out Validity Gates pass.</span>}
        </div>
      </div>
    );
  }

  return null;
}
