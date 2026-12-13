import { useEffect, useState } from "react";
import { AlertTriangle, ArrowRight, CheckCircle2, Cpu, Lock, Play, Settings, ShieldAlert, Square } from "lucide-react";
import { apiClient } from "../api/client";
import { ComposerStagePopover } from "../components/ComposerStagePopover";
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
import { formatGeographicScopeBadge, formatTaxonScopeBadge } from "../utils/projectScope";

interface AnalysisComposerProps {
  locale: LocaleCode;
  recipes: GoalRecipe[];
  activeGenus: string;
  activeGenera?: string[];
  activeFamily?: string | null;
  activeSpecies?: string[];
  activeGeographicScope?: string;
  activeCountries?: string[];
  activeStatesProvinces?: string[];
  activeTdwgRegions?: string[];
  activeBauplanId: string;
  activeEvoMode: string;
  modalities: string[];
  customAlpha: string;
  benchCsv: string;
  voucherCount: number;
  misidCount: number;
  isLiveStudy?: boolean;
  computeRevision?: number;
  harvesterSummary?: { portalsCount: number; uniqueVouchers: number; doi?: string } | null;
  morphSummary?: { filesCount: number; selectedCount: number; totalCount: number; tierLabel: string } | null;
  ecologySummary?: { filesCount: number; selectedCount: number; totalCount: number; tierLabel: string } | null;
  genomicsSummary?: { filesCount: number; selectedCount: number; totalCount: number; tierLabel: string } | null;
  pipelineProgress: PipelineProgressState;
  onChangeModalities: (mods: string[]) => void;
  onChangeBenchCsv: (val: string) => void;
  onLaunchJob: (overrides?: Record<string, unknown>, dryRun?: boolean) => Promise<void>;
  onCancelJob: () => Promise<void>;
  onNavigateWorkspace: (ws: WorkspaceId) => void;
  onOpenAnalysisSettings: () => void;
  onOpenComputeSettings?: () => void;
  onToast?: (msg: string) => void;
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
  const [executionMode, setExecutionMode] = useState<"live" | "dry_run">(
    props.isLiveStudy && props.voucherCount > 0 ? "live" : "dry_run",
  );
  const [userPickedMode, setUserPickedMode] = useState(false);

  useEffect(() => {
    if (!userPickedMode) {
      setExecutionMode(props.isLiveStudy && props.voucherCount > 0 ? "live" : "dry_run");
    }
  }, [props.isLiveStudy, props.voucherCount, userPickedMode]);

  useEffect(() => {
    apiClient.prewarmCompute("step03").catch(() => undefined);
  }, []);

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
      props.onToast?.("Switched compute hardware preset to Eco Mode.");
    } catch (err) {
      props.onToast?.(`Failed to switch to Eco Mode: ${err instanceof Error ? err.message : String(err)}`);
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
      <ComposerStagePopover
        stageId={stageId}
        stageTitle={STAGE_MAP[stageId]?.title || stageId}
        activeBauplanId={props.activeBauplanId}
        benchCsv={props.benchCsv}
        ecoEngine={ecoEngine}
        baitKit={baitKit}
        customGeoTiff={customGeoTiff}
        onChangeBenchCsv={props.onChangeBenchCsv}
        onChangeEcoEngine={setEcoEngine}
        onChangeBaitKit={setBaitKit}
        onChangeCustomGeoTiff={setCustomGeoTiff}
        onNavigateWorkspace={props.onNavigateWorkspace}
        onOpenAnalysisSettings={props.onOpenAnalysisSettings}
        onClose={() => setOpenStageId("")}
      />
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
        <div className="kpi-tile" data-testid="composer-taxon-scope-kpi">
          <div className="muted" style={{ fontSize: 11, fontWeight: 600, textTransform: "uppercase" }}>Taxonomic Scope</div>
          <div className="taxon-serif" style={{ fontSize: 16, fontWeight: 650, marginTop: 2 }}>
            {formatTaxonScopeBadge(props.activeGenus, props.activeSpecies, props.activeFamily, props.activeGenera)}
          </div>
          {props.activeSpecies && props.activeSpecies.length > 1 && (
            <div className="muted taxon-serif" style={{ fontSize: 11, marginTop: 2, overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
              {props.activeSpecies.join(", ")}
            </div>
          )}
        </div>
        <div className="kpi-tile" data-testid="composer-geo-scope-kpi">
          <div className="muted" style={{ fontSize: 11, fontWeight: 600, textTransform: "uppercase" }}>Geographic Scope</div>
          <div style={{ fontSize: 14, fontWeight: 650, marginTop: 4 }}>
            {formatGeographicScopeBadge(props.activeGeographicScope, props.activeCountries, props.activeStatesProvinces, props.activeTdwgRegions)}
          </div>
        </div>
        <div className="kpi-tile">
          <div className="muted" style={{ fontSize: 11, fontWeight: 600, textTransform: "uppercase" }}>Architecture &amp; Engine</div>
          <div style={{ fontSize: 13.5, fontWeight: 650, marginTop: 4 }}>{formatBauplanLabel(props.activeBauplanId)}</div>
          <div className="muted" style={{ fontSize: 11, marginTop: 2 }}>{formatEvoModeLabel(plan?.resolved_evolutionary_mode || props.activeEvoMode)}</div>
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

          <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
            <div className="segmented-tabs" role="group" aria-label="Execution Mode" data-testid="execution-mode-toggle">
              <button
                type="button"
                className={`seg-btn ${executionMode === "live" ? "active" : ""}`}
                data-testid="execution-mode-live"
                aria-pressed={executionMode === "live"}
                onClick={() => { setUserPickedMode(true); setExecutionMode("live"); }}
              >
                Run Full Analysis
              </button>
              <button
                type="button"
                className={`seg-btn ${executionMode === "dry_run" ? "active" : ""}`}
                data-testid="execution-mode-dryrun"
                aria-pressed={executionMode === "dry_run"}
                onClick={() => { setUserPickedMode(true); setExecutionMode("dry_run"); }}
              >
                Validate Plan (Dry Run)
              </button>
            </div>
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
                void props.onLaunchJob(ov, executionMode === "dry_run");
              }}
            >
              <Play size={14} /> {props.pipelineProgress.active ? `Running (${fmtElapsed})...` : executionMode === "dry_run" ? "Validate Plan" : tr(props.locale, "runJob")}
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
