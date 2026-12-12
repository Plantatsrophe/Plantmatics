import { useEffect, useState } from "react";
import { AlertTriangle, ArrowRight, CheckCircle2, Cpu, Lock, Play, Settings, ShieldAlert, Square, X } from "lucide-react";
import { apiClient } from "../api/client";
import { GlossaryTip } from "../components/GlossaryTip";
import { tr } from "../i18n/translations";
import type {
  ComposerPlanResponse,
  ComputeEstimateResponse,
  GoalRecipe,
  LocaleCode,
  PipelineProgressState,
  WorkspaceId,
} from "../types/plantmatics";
import { formatBauplanLabel, formatEvoModeLabel } from "../utils/formatters";

interface AnalysisComposerProps {
  locale: LocaleCode;
  recipes: GoalRecipe[];
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  modalities: string[];
  customAlpha: string;
  benchCsv: string;
  voucherCount: number;
  misidCount: number;
  computeRevision?: number;
  harvesterSummary?: { portalsCount: number; uniqueVouchers: number; doi?: string } | null;
  morphSummary?: { filesCount: number; selectedCount: number; totalCount: number; tierLabel: string } | null;
  ecologySummary?: { filesCount: number; selectedCount: number; totalCount: number; tierLabel: string } | null;
  genomicsSummary?: { filesCount: number; selectedCount: number; totalCount: number; tierLabel: string } | null;
  pipelineProgress: PipelineProgressState;
  onChangeModalities: (mods: string[]) => void;
  onChangeBenchCsv: (val: string) => void;
  onLaunchJob: (overrides?: Record<string, unknown>) => Promise<void>;
  onCancelJob: () => Promise<void>;
  onNavigateWorkspace: (ws: WorkspaceId) => void;
  onOpenAnalysisSettings: () => void;
  onOpenComputeSettings?: () => void;
}

interface StageSpec {
  id: string;
  step: string;
  title: string;
  desc: string;
}

const STAGE_MAP: Record<string, StageSpec> = {
  harvest: { id: "harvest", step: "01", title: "Global Voucher Harvest", desc: "GBIF, iDigBio, AVH, Symbiota, Naturalis, DiSSCo, JACQ & local sheets" },
  vision: { id: "vision", step: "02", title: "Sheet & Micro Vision", desc: "LeafMachine3 ONNX + dissecting-scope micro organs" },
  morphometrics: { id: "morphometrics", step: "03-04", title: "Morphometrics & MFA", desc: "EFA + ECT + Bench MFA + OOF CDA" },
  ecology: { id: "ecology", step: "05", title: "Rhizosphere & Phenology", desc: "Global COGs, 0 to 200 cm soils, & circular phenology" },
  genomics: { id: "genomics", step: "06", title: "Phylogenomics & Ploidy", desc: "Angiosperms353 / GoFlag 451 / RAD + 4 evo models" },
  synthesis: { id: "synthesis", step: "07", title: "Integrative Synthesis", desc: "Dynamic triage, multi-style keys, IUCN, & RO-Crate" },
};

export function AnalysisComposer(props: AnalysisComposerProps) {
  const [plan, setPlan] = useState<ComposerPlanResponse | null>(null);
  const [guardrailErr, setGuardrailErr] = useState("");
  const [openStageId, setOpenStageId] = useState<string>("");
  const [ecoEngine, setEcoEngine] = useState<"spatial_rf_maxent" | "fast_point_niche">("spatial_rf_maxent");
  const [baitKit, setBaitKit] = useState<"angiosperms353" | "goflag451" | "radseq_vcf">("angiosperms353");
  const [customGeoTiff, setCustomGeoTiff] = useState<string>("");
  const [elapsedSec, setElapsedSec] = useState<number>(0);
  const [estimate, setEstimate] = useState<ComputeEstimateResponse | null>(null);

  useEffect(() => {
    let active = true;
    apiClient
      .estimateCompute({ n_vouchers: Math.max(15, props.voucherCount || 15), modalities: props.modalities })
      .then((res) => { if (active) setEstimate(res); })
      .catch(() => undefined);
    return () => { active = false; };
  }, [props.voucherCount, props.modalities.join(","), props.computeRevision]);

  async function switchToEcoMode() {
    try {
      const cur = await apiClient.getComputeHardware(false);
      await apiClient.updateComputeSettings({ ...cur.settings, preset: "eco", cpu_workers: null, gpu_batch_size: null, max_ram_gb: null, warm_r_workers: null, outer_stage_jobs: null, species_jobs: null });
      const nextEst = await apiClient.estimateCompute({ n_vouchers: Math.max(15, props.voucherCount || 15), modalities: props.modalities });
      setEstimate(nextEst);
    } catch {
      // ignore if offline
    }
  }

  useEffect(() => {
    if (!props.pipelineProgress.active) return;
    setElapsedSec(0);
    const id = window.setInterval(() => setElapsedSec((s) => s + 1), 1000);
    return () => window.clearInterval(id);
  }, [props.pipelineProgress.active, props.pipelineProgress.jobId]);

  useEffect(() => {
    let active = true;
    setGuardrailErr("");
    const ov = props.customAlpha ? { alpha_threshold: Number(props.customAlpha) } : undefined;
    apiClient
      .planComposer({
        modalities: props.modalities,
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
        evolutionary_mode: props.activeEvoMode,
        custom_overrides: ov,
      })
      .then((res) => {
        if (active) setPlan(res);
      })
      .catch((err) => {
        if (active) setGuardrailErr(err instanceof Error ? err.message : String(err));
      });
    return () => {
      active = false;
    };
  }, [props.modalities.join(","), props.activeGenus, props.activeBauplanId, props.activeEvoMode, props.customAlpha]);

  function toggleStage(id: string) {
    const exists = props.modalities.includes(id);
    const next = exists ? props.modalities.filter((m) => m !== id) : [...props.modalities, id];
    if (next.length === 0) return;
    props.onChangeModalities(next);
  }

  function renderStagePopover(stageId: string) {
    if (openStageId !== stageId) return null;
    return (
      <div className="stage-popover" data-testid={`stage-popover-${stageId}`}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
          <strong style={{ fontSize: 11.5 }}>{STAGE_MAP[stageId]?.title} Options</strong>
          <button type="button" className="icon-btn" style={{ width: 20, height: 20 }} aria-label="Close stage options" onClick={() => setOpenStageId("")}>
            <X size={11} />
          </button>
        </div>

        {stageId === "morphometrics" && (
          <div style={{ display: "grid", gap: 6 }}>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11 }}>Layer C Bench-Anatomy CSV</span>
              <input className="input-ctrl" style={{ padding: "4px 8px", fontSize: 11.5 }} data-testid="stage-bench-csv-input" placeholder="Attach optional bench traits CSV..." value={props.benchCsv} onChange={(e) => props.onChangeBenchCsv(e.target.value)} />
            </label>
            <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-morph-btn" onClick={() => props.onNavigateWorkspace("morphometrics_studio")}>
              Open Morphometrics Studio (12 Habits & 22 Analyses)
            </button>
          </div>
        )}

        {stageId === "ecology" && (
          <div style={{ display: "grid", gap: 6 }}>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11 }}>Niche Modeling Engine</span>
              <select className="select-ctrl" style={{ padding: "4px 7px", fontSize: 11.5 }} value={ecoEngine} onChange={(e) => setEcoEngine(e.target.value as typeof ecoEngine)}>
                <option value="spatial_rf_maxent">Spatial RF + Continuous SDM Projection</option>
                <option value="fast_point_niche">Fast Point-Niche (Skip Continuous SDM Grid)</option>
              </select>
            </label>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11 }}>Custom Local GeoTIFF Layer</span>
              <input className="input-ctrl" style={{ padding: "4px 8px", fontSize: 11.5 }} placeholder="Optional custom raster (.tif)" value={customGeoTiff} onChange={(e) => setCustomGeoTiff(e.target.value)} />
            </label>
            <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-ecology-btn" onClick={() => props.onNavigateWorkspace("ecology_studio")}>
              Open Ecology Studio (Import Layers & Pick 20 Analyses)
            </button>
          </div>
        )}

        {stageId === "genomics" && (
          <div style={{ display: "grid", gap: 6 }}>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted" style={{ fontSize: 11 }}>Molecular Intake Kit</span>
              <select className="select-ctrl" style={{ padding: "4px 7px", fontSize: 11.5 }} value={baitKit} onChange={(e) => setBaitKit(e.target.value as typeof baitKit)}>
                <option value="angiosperms353">Angiosperms353 (Kew Tree of Life)</option>
                <option value="goflag451">GoFlag 451 (Ferns / Gymnosperms)</option>
                <option value="radseq_vcf">RADseq / nextRAD VCF + polyRAD</option>
              </select>
            </label>
            <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-genomics-btn" onClick={() => props.onNavigateWorkspace("genomics_studio")}>
              Open Genomics Studio (Import & Pick 21 Analyses)
            </button>
          </div>
        )}

        {stageId === "harvest" && (
          <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-harvester-btn" onClick={() => props.onNavigateWorkspace("voucher_harvester")}>
            Open Global Voucher Harvester (Portals, IIIF & API Keys)
          </button>
        )}

        {(stageId === "vision" || stageId === "synthesis") && (
          <div className="muted" style={{ fontSize: 11.5 }}>
            Configured automatically from your active Bauplan ({formatBauplanLabel(props.activeBauplanId)}). Use global Settings for authority rosters or custom thresholds.
          </div>
        )}

        <button type="button" className="btn btn-ghost" style={{ padding: "4px 8px", fontSize: 11 }} onClick={props.onOpenAnalysisSettings}>
          <Settings size={11} /> Open Global Analysis Guardrails
        </button>
      </div>
    );
  }

  function renderStageCard(st: StageSpec, compact = false) {
    const active = props.modalities.includes(st.id);
    const isLastRemaining = active && props.modalities.length === 1;
    return (
      <div
        key={st.id}
        className="panel-card"
        data-testid={`stage-card-${st.id}`}
        style={{
          padding: compact ? "11px 13px" : "14px",
          background: active ? "var(--bg-elevated)" : "var(--bg-canvas)",
          borderColor: active ? "rgba(56,178,126,0.45)" : "var(--border-subtle)",
          opacity: active ? 1 : 0.56,
          boxShadow: "none",
          display: "flex",
          flexDirection: "column",
          gap: 6,
        }}
      >
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6 }}>
          <span className="muted" style={{ fontSize: 10.5, fontWeight: 700, letterSpacing: "0.06em" }}>
            STAGE {st.step}
          </span>
          <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
            <button
              type="button"
              className="icon-btn"
              data-testid={`stage-gear-${st.id}`}
              style={{ width: 24, height: 24, borderRadius: 6 }}
              aria-label={`Configure ${st.title}`}
              aria-expanded={openStageId === st.id}
              onClick={() => setOpenStageId((cur) => (cur === st.id ? "" : st.id))}
            >
              <Settings size={12} />
            </button>
            <button
              type="button"
              role="switch"
              aria-checked={active}
              aria-label={`Toggle ${st.title}`}
              title={isLastRemaining ? "At least one pipeline stage must remain enabled" : `Toggle ${st.title}`}
              disabled={isLastRemaining}
              className="mac-switch"
              data-testid={`toggle-stage-${st.id}`}
              onClick={() => toggleStage(st.id)}
            >
              <span className="mac-switch-knob" />
            </button>
          </div>
        </div>
        <div style={{ fontWeight: 650, fontSize: 13.5 }}>{st.title}</div>
        <div className="muted" style={{ fontSize: 11.5 }}>{st.desc}</div>
        {st.id === "harvest" && (
          <button type="button" className="btn btn-ghost" data-testid="composer-harvester-summary-pill" style={{ padding: "3px 7px", fontSize: 11, justifySelf: "start", color: "var(--accent-botanical)" }} onClick={() => props.onNavigateWorkspace("voucher_harvester")}>
            {props.harvesterSummary ? `${props.harvesterSummary.portalsCount} portals · ${props.harvesterSummary.uniqueVouchers} unique vouchers` : "Select global portals, IIIF & keys ->"}
          </button>
        )}
        {st.id === "morphometrics" && (
          <button type="button" className="btn btn-ghost" data-testid="composer-morph-summary-pill" style={{ padding: "3px 7px", fontSize: 11, justifySelf: "start", color: "var(--accent-botanical)" }} onClick={() => props.onNavigateWorkspace("morphometrics_studio")}>
            {props.morphSummary ? `${props.morphSummary.filesCount} sources · ${props.morphSummary.selectedCount}/${props.morphSummary.totalCount} analyses` : "Configure habit, landmarks & pick analyses ->"}
          </button>
        )}
        {st.id === "ecology" && (
          <button type="button" className="btn btn-ghost" data-testid="composer-ecology-summary-pill" style={{ padding: "3px 7px", fontSize: 11, justifySelf: "start", color: "var(--accent-botanical)" }} onClick={() => props.onNavigateWorkspace("ecology_studio")}>
            {props.ecologySummary ? `${props.ecologySummary.filesCount} layers · ${props.ecologySummary.selectedCount}/${props.ecologySummary.totalCount} analyses` : "Configure layers & pick analyses ->"}
          </button>
        )}
        {st.id === "genomics" && (
          <button type="button" className="btn btn-ghost" data-testid="composer-genomics-summary-pill" style={{ padding: "3px 7px", fontSize: 11, justifySelf: "start", color: "var(--accent-botanical)" }} onClick={() => props.onNavigateWorkspace("genomics_studio")}>
            {props.genomicsSummary ? `${props.genomicsSummary.filesCount} files · ${props.genomicsSummary.selectedCount}/${props.genomicsSummary.totalCount} analyses` : "Configure files & pick analyses ->"}
          </button>
        )}
        {renderStagePopover(st.id)}
      </div>
    );
  }

  const parallelAny = ["morphometrics", "ecology", "genomics"].some((m) => props.modalities.includes(m));
  const fmtElapsed = `${String(Math.floor(elapsedSec / 60)).padStart(2, "0")}:${String(elapsedSec % 60).padStart(2, "0")}`;

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 16, maxWidth: 1380, margin: "0 auto" }}>
      <div className="kpi-strip">
        <div className="kpi-tile">
          <div className="muted" style={{ fontSize: 11, fontWeight: 600, textTransform: "uppercase" }}>Active Genus</div>
          <div className="taxon-serif" style={{ fontSize: 18, fontWeight: 650, marginTop: 2 }}>{props.activeGenus}</div>
        </div>
        <div className="kpi-tile">
          <div className="muted" style={{ fontSize: 11, fontWeight: 600, textTransform: "uppercase" }}>Architecture</div>
          <div style={{ fontSize: 14, fontWeight: 650, marginTop: 4 }}>{formatBauplanLabel(props.activeBauplanId)}</div>
        </div>
        <div className="kpi-tile">
          <div className="muted" style={{ fontSize: 11, fontWeight: 600, textTransform: "uppercase" }}>Evolutionary Engine</div>
          <div style={{ fontSize: 14, fontWeight: 650, marginTop: 4 }}>{formatEvoModeLabel(plan?.resolved_evolutionary_mode || props.activeEvoMode)}</div>
        </div>
        <div className="kpi-tile">
          <div className="muted" style={{ fontSize: 11, fontWeight: 600, textTransform: "uppercase" }}>Cohort Status</div>
          <div style={{ fontSize: 14, fontWeight: 650, marginTop: 4 }} className="mono-num">
            {props.voucherCount} Sheets • {props.misidCount} MisID Flagged
          </div>
        </div>
      </div>

      <section className="panel-card">
        <div className="panel-title" style={{ flexWrap: "wrap" }}>
          <div>
            <span>{tr(props.locale, "composerTitle")}</span>
            <div className="muted" style={{ fontSize: 12, fontWeight: 400 }}>
              Click any stage gear for model selection and custom file layers, or toggle streams on and off.
            </div>
          </div>

          <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <button type="button" className="btn btn-ghost" data-testid="composer-settings-btn" onClick={props.onOpenAnalysisSettings}>
              <Settings size={14} /> Guardrails
            </button>
            {props.pipelineProgress.active && (
              <button type="button" className="btn btn-warn" data-testid="cancel-dag-job-btn" onClick={() => void props.onCancelJob()}>
                <Square size={13} /> {tr(props.locale, "cancelRun")}
              </button>
            )}
            <button
              type="button" className="btn btn-primary" data-testid="launch-dag-job-btn" disabled={props.pipelineProgress.active}
              onClick={() => {
                const ov: Record<string, unknown> = { ecology_engine: ecoEngine, bait_kit: baitKit };
                if (props.customAlpha) ov.alpha_threshold = Number(props.customAlpha);
                if (customGeoTiff.trim()) ov.custom_geotiff = customGeoTiff.trim();
                void props.onLaunchJob(ov);
              }}
            >
              <Play size={14} /> {props.pipelineProgress.active ? `Running (${fmtElapsed})...` : tr(props.locale, "runJob")}
            </button>
          </div>
        </div>

        <div style={{ display: "flex", gap: 6, flexWrap: "wrap", marginBottom: 14 }}>
          {props.recipes.map((r) => (
            <button
              key={r.recipe_id}
              type="button"
              className="chip"
              data-testid={`composer-recipe-${r.recipe_id}`}
              onClick={() => props.onChangeModalities(r.modalities)}
            >
              {r.title}
            </button>
          ))}
        </div>

        {guardrailErr && (
          <div className="guardrail-banner err" role="alert" data-testid="composer-guardrail-error">
            <span style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
              <ShieldAlert size={16} color="var(--stream-conflict)" />
              <strong>Guardrail Active:</strong> {guardrailErr}
            </span>
          </div>
        )}

        {plan && !guardrailErr && (
          <div
            className={`guardrail-banner ${plan.formal_species_split_eligible && !plan.exploratory_custom_threshold ? "ok" : "warn"}`}
            data-testid="composer-guardrail-banner"
          >
            <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
              {plan.formal_species_split_eligible ? (
                <CheckCircle2 size={16} color="var(--stream-pass)" />
              ) : (
                <AlertTriangle size={16} color="var(--stream-caution)" />
              )}
              <strong>
                {plan.formal_species_split_eligible
                  ? "Formal Species-Split Eligible (Multi-Stream Corroboration Active)"
                  : "Partial-Modality Scope: MisID Triage & Keys Enabled; Formal Species Split Blocked"}
              </strong>
              <GlossaryTip termKey="oof_cda" />
              {!plan.formal_species_split_eligible && (
                <span className="constraint-note">
                  <Lock size={12} /> Enable at least 2 independent evidence streams to unlock species splits
                </span>
              )}
              {plan.exploratory_custom_threshold && (
                <span
                  className="chip"
                  data-testid="exploratory-threshold-badge"
                  style={{ borderColor: "var(--stream-caution)", color: "var(--stream-caution)" }}
                >
                  Exploratory Custom-Threshold
                </span>
              )}
            </div>
            <span className="mono-num muted" style={{ fontSize: 12 }}>
              {plan.independent_evidence_count} active streams
            </span>
          </div>
        )}

        {estimate && (
          <div
            data-testid="composer-compute-estimate"
            className={estimate.severity === "ok" ? "panel-card" : "guardrail-banner warn"}
            style={
              estimate.severity === "ok"
                ? { padding: "8px 12px", marginBottom: 12, background: "var(--bg-canvas)", boxShadow: "none", display: "flex", alignItems: "center", justifyContent: "space-between", gap: 10, flexWrap: "wrap", fontSize: 12 }
                : { marginBottom: 12, fontSize: 12 }
            }
          >
            <span style={{ display: "inline-flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
              <Cpu size={14} color={estimate.severity === "ok" ? "var(--accent-botanical)" : "var(--stream-caution)"} />
              <strong style={{ textTransform: "capitalize" }}>{estimate.effective_preset.replace("_", " ")} Profile</strong>
              <span className="mono-num muted">
                • {estimate.cpu_workers} threads • Est. ~{estimate.estimated_minutes} min • ~{estimate.estimated_ram_gb} GB RAM ({estimate.onnx_provider.replace("ExecutionProvider", "")})
              </span>
              {estimate.advisory && <span style={{ marginLeft: 4 }}>{estimate.advisory}</span>}
            </span>
            <div style={{ display: "flex", gap: 6 }}>
              {estimate.suggested_action === "switch_to_eco" && (
                <button type="button" className="btn" style={{ padding: "3px 9px", fontSize: 11.5 }} data-testid="composer-switch-eco-btn" onClick={() => void switchToEcoMode()}>
                  Switch to Eco
                </button>
              )}
              {props.onOpenComputeSettings && (
                <button type="button" className="btn btn-ghost" style={{ padding: "3px 8px", fontSize: 11.5 }} data-testid="composer-compute-settings-btn" onClick={props.onOpenComputeSettings}>
                  <Settings size={12} /> Hardware
                </button>
              )}
            </div>
          </div>
        )}

        {(props.pipelineProgress.active || props.pipelineProgress.completed) && (
          <div
            className="panel-card"
            data-testid="pipeline-progress-card"
            style={{ background: "var(--bg-canvas)", boxShadow: "none", marginBottom: 16 }}
          >
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 8, gap: 8, flexWrap: "wrap" }}>
              <strong style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
                {props.pipelineProgress.completed && <CheckCircle2 size={16} color="var(--stream-pass)" />}
                {props.pipelineProgress.stageLabel}
              </strong>
              <span className="mono-num" data-testid="pipeline-progress-pct" style={{ fontWeight: 700, color: "var(--accent-botanical)" }}>
                {props.pipelineProgress.pct}%
              </span>
            </div>
            <div className="progress-track" style={{ height: 8, marginBottom: 10 }}>
              <div
                className={`progress-fill ${props.pipelineProgress.active ? "active" : ""}`}
                style={{ width: `${props.pipelineProgress.pct}%` }}
              />
            </div>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8 }}>
              <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
                {props.pipelineProgress.steps.map((s) => (
                  <span key={s.id} className={`chip ${s.status === "done" || s.status === "running" ? "active" : ""}`}>
                    {s.status === "done" ? "✓ " : s.status === "running" ? "• " : ""}
                    {s.label}
                  </span>
                ))}
              </div>
              {props.pipelineProgress.completed && (
                <button
                  type="button"
                  className="btn btn-primary"
                  data-testid="composer-inspect-results-btn"
                  style={{ padding: "5px 12px", fontSize: 12 }}
                  onClick={() => props.onNavigateWorkspace("triage_maps")}
                >
                  {tr(props.locale, "inspectResults")} <ArrowRight size={13} />
                </button>
              )}
            </div>
          </div>
        )}

        <div data-testid="composer-flow" className="pipeline-flow-rail">
          {renderStageCard(STAGE_MAP.harvest)}
          <div className={`flow-connector ${props.modalities.includes("harvest") && props.modalities.includes("vision") ? "active" : ""}`} />
          {renderStageCard(STAGE_MAP.vision)}
          <div className={`flow-connector ${props.modalities.includes("vision") && parallelAny ? "active" : ""}`} />
          <div className="parallel-lane-box" data-testid="composer-parallel-lane">
            <span className="muted" style={{ fontSize: 10.5, fontWeight: 700, letterSpacing: "0.07em", textTransform: "uppercase" }}>
              Parallel Independent Evidence Streams
            </span>
            {renderStageCard(STAGE_MAP.morphometrics, true)}
            {renderStageCard(STAGE_MAP.ecology, true)}
            {renderStageCard(STAGE_MAP.genomics, true)}
          </div>
          <div className={`flow-connector ${parallelAny && props.modalities.includes("synthesis") ? "active" : ""}`} />
          {renderStageCard(STAGE_MAP.synthesis)}
        </div>
      </section>
    </div>
  );
}
