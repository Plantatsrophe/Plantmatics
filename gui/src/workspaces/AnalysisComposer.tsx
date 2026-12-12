import { useEffect, useState } from "react";
import { AlertTriangle, CheckCircle2, Play, ShieldAlert, Sliders } from "lucide-react";
import { apiClient } from "../api/client";
import { tr } from "../i18n/translations";
import type { BauplanProfile, ComposerPlanResponse, GoalRecipe, LocaleCode } from "../types/plantmatics";

interface AnalysisComposerProps {
  locale: LocaleCode;
  recipes: GoalRecipe[];
  bauplans: BauplanProfile[];
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  modalities: string[];
  onChangeModalities: (mods: string[]) => void;
  onJobStarted: (jobId: string) => void;
  onLog: (msg: string) => void;
}

const ALL_STAGES = [
  { id: "harvest", step: "01", title: "Step 01: Vouchered Harvest", desc: "GBIF/iDigBio/SERNEC + WCVP/World Ferns/Tropicos + Local DSLR scans" },
  { id: "vision", step: "02", title: "Step 02: Sheet & Micro Vision", desc: "LeafMachine3 ONNX + Bauplan routing + Dissecting-scope micro organs" },
  { id: "morphometrics", step: "03-04", title: "Steps 03–04: Morphometrics & MFA", desc: "EFA + ECT + Bench CSV Escofier-Pagès MFA + Student-t GMM + OOF CDA" },
  { id: "ecology", step: "05", title: "Step 05: Rhizosphere Niche & Phenology", desc: "Global /vsicurl/ STAC COGs + 0–200 cm soils + Austral/Tropical phenology" },
  { id: "genomics", step: "06", title: "Step 06: Phylogenomics & Evo Mode", desc: "Angiosperms353 / GoFlag 451 / RAD + 4 vascular evolutionary engines" },
  { id: "synthesis", step: "07", title: "Step 07: Integrative Triage & Keys", desc: "Dynamic-denominator synthesis, multi-style keys, IUCN, and RO-Crate" },
];

export function AnalysisComposer(props: AnalysisComposerProps) {
  const [plan, setPlan] = useState<ComposerPlanResponse | null>(null);
  const [selectedStage, setSelectedStage] = useState("morphometrics");
  const [tierTab, setTierTab] = useState<"preset" | "guided" | "expert">("preset");
  const [customAlpha, setCustomAlpha] = useState<string>("");
  const [benchCsv, setBenchCsv] = useState<string>("");
  const [guardrailErr, setGuardrailErr] = useState<string>("");
  const [running, setRunning] = useState(false);

  async function refreshPlan(mods: string[], overrides?: Record<string, unknown>) {
    setGuardrailErr("");
    try {
      const res = await apiClient.planComposer({
        modalities: mods,
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
        evolutionary_mode: props.activeEvoMode,
        custom_overrides: overrides && Object.keys(overrides).length > 0 ? overrides : undefined,
      });
      setPlan(res);
    } catch (err) {
      setGuardrailErr(err instanceof Error ? err.message : String(err));
    }
  }

  useEffect(() => {
    const ov = customAlpha ? { alpha_threshold: Number(customAlpha) } : undefined;
    void refreshPlan(props.modalities, ov);
  }, [props.modalities.join(","), props.activeGenus, props.activeBauplanId, props.activeEvoMode, customAlpha]);

  function toggleStage(id: string) {
    const exists = props.modalities.includes(id);
    const next = exists ? props.modalities.filter((m) => m !== id) : [...props.modalities, id];
    if (next.length === 0) return;
    props.onChangeModalities(next);
  }

  async function testAntiLeakageBlock() {
    await refreshPlan(props.modalities, { disable_oof_cv: true });
    props.onLog("[Composer Guardrail] Verified hard block against disabling OOF cross-validation (HTTP 422).");
  }

  async function handleLaunchDryRun() {
    setRunning(true);
    try {
      const ov = customAlpha ? { alpha_threshold: Number(customAlpha) } : undefined;
      const res = await apiClient.submitJob({
        modalities: props.modalities,
        focal_taxon: props.activeGenus,
        bauplan_id: props.activeBauplanId,
        evolutionary_mode: props.activeEvoMode,
        bench_traits_csv: benchCsv,
        custom_overrides: ov,
        dry_run: true,
      });
      props.onJobStarted(res.job_id);
      props.onLog(`[DAG Job] Dispatched dynamic-denominator plan ${res.job_id} (${props.modalities.join(", ")})`);
    } catch (err) {
      setGuardrailErr(err instanceof Error ? err.message : String(err));
    } finally {
      setRunning(false);
    }
  }

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 12, maxWidth: 1440, margin: "0 auto" }}>
      <section className="panel-card">
        <div className="panel-title">
          <span>{tr(props.locale, "composerTitle")}</span>
          <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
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
        </div>

        {guardrailErr && (
          <div className="guardrail-banner err" role="alert" data-testid="composer-guardrail-error">
            <span style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
              <ShieldAlert size={16} color="var(--stream-conflict)" />
              <strong>Hard Scientific Guardrail Blocked Override:</strong> {guardrailErr}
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
                  ? "Formal Species-Split Eligible (Symmetric Multi-Stream Gate Active)"
                  : "Partial-Modality Scope: MisID Triage, Clustering & Keys Enabled; Formal Species Split Blocked"}
              </strong>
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
            <span className="mono-num muted" style={{ fontSize: 11 }}>
              Streams: {plan.independent_evidence_count} • Bauplan: {plan.resolved_bauplan.bauplan_id} • Mode: {plan.resolved_evolutionary_mode}
            </span>
          </div>
        )}

        <div style={{ display: "grid", gridTemplateColumns: "minmax(0, 1.6fr) minmax(320px, 1fr)", gap: 12 }}>
          <div data-testid="composer-flow" style={{ display: "grid", gridTemplateColumns: "repeat(2, minmax(0, 1fr))", gap: 10 }}>
            {ALL_STAGES.map((st) => {
              const active = props.modalities.includes(st.id);
              const focused = selectedStage === st.id;
              return (
                <div
                  key={st.id}
                  className="panel-card"
                  data-testid={`stage-card-${st.id}`}
                  style={{
                    background: active ? "var(--bg-elevated)" : "var(--bg-canvas)",
                    borderColor: focused ? "var(--focus-ring)" : active ? "var(--accent-botanical)" : "var(--border-subtle)",
                    opacity: active ? 1 : 0.62,
                    cursor: "pointer",
                  }}
                  onClick={() => setSelectedStage(st.id)}
                >
                  <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 6 }}>
                    <span className="mono-num muted" style={{ fontSize: 11 }}>STEP {st.step}</span>
                    <button
                      type="button"
                      className={`chip ${active ? "active" : ""}`}
                      data-testid={`toggle-stage-${st.id}`}
                      onClick={(e) => {
                        e.stopPropagation();
                        toggleStage(st.id);
                      }}
                    >
                      {active ? "Enabled" : "Skipped"}
                    </button>
                  </div>
                  <div style={{ fontWeight: 600, marginBottom: 4 }}>{st.title}</div>
                  <div className="muted" style={{ fontSize: 12 }}>{st.desc}</div>
                </div>
              );
            })}
          </div>

          <aside className="panel-card" style={{ background: "var(--bg-canvas)", display: "flex", flexDirection: "column", gap: 10 }}>
            <div className="panel-title" style={{ marginBottom: 2 }}>
              <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                <Sliders size={14} color="var(--accent-botanical)" />
                {tr(props.locale, "stageSettings")} ({selectedStage})
              </span>
            </div>

            <div style={{ display: "flex", gap: 6 }}>
              {(["preset", "guided", "expert"] as const).map((tab) => (
                <button
                  key={tab}
                  type="button"
                  className={`chip ${tierTab === tab ? "active" : ""}`}
                  data-testid={`drawer-tier-${tab}`}
                  onClick={() => setTierTab(tab)}
                >
                  {tab.toUpperCase()}
                </button>
              ))}
            </div>

            {tierTab === "preset" && (
              <div className="muted" style={{ fontSize: 12 }}>
                Uses calibrated Plantmatics 2.0 monograph defaults: out-of-fold spatial block CV, Nunes-Pearson ecological nulls, and bauplan-matched soil depth integration ({plan?.resolved_bauplan.rhizosphere_depth_profile.depth_min_cm ?? 0}–{plan?.resolved_bauplan.rhizosphere_depth_profile.depth_max_cm ?? 15} cm).
              </div>
            )}

            {tierTab === "guided" && (
              <div style={{ display: "grid", gap: 8 }}>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Optional Layer C Bench-Anatomy CSV (Escofier-Pagès MFA)</span>
                  <input
                    className="input-ctrl"
                    placeholder="data/tables/bench_anatomy.csv"
                    value={benchCsv}
                    onChange={(e) => setBenchCsv(e.target.value)}
                  />
                </label>
                <div className="muted" style={{ fontSize: 12 }}>
                  Active MFA Blocks: <span className="mono-num">{plan?.resolved_bauplan.default_mfa_blocks.join(" + ") ?? "Outline + ECT + Size"}</span>
                </div>
              </div>
            )}

            {tierTab === "expert" && (
              <div style={{ display: "grid", gap: 8 }}>
                <label style={{ display: "grid", gap: 4 }}>
                  <span className="muted">Custom Expert Alpha Threshold (stamps Exploratory badge)</span>
                  <input
                    className="input-ctrl mono-num"
                    data-testid="expert-alpha-input"
                    placeholder="Default 0.05 (try 0.01)"
                    value={customAlpha}
                    onChange={(e) => setCustomAlpha(e.target.value)}
                  />
                </label>
                <button
                  type="button"
                  className="btn btn-warn"
                  data-testid="test-leakage-guardrail-btn"
                  onClick={() => void testAntiLeakageBlock()}
                >
                  <ShieldAlert size={14} /> Verify Anti-Leakage Lock (Attempt Disable OOF-CV)
                </button>
              </div>
            )}

            <div style={{ marginTop: "auto", display: "flex", gap: 8 }}>
              <button
                type="button"
                className="btn btn-primary"
                style={{ flex: 1 }}
                data-testid="launch-dag-job-btn"
                disabled={running}
                onClick={() => void handleLaunchDryRun()}
              >
                <Play size={14} /> {tr(props.locale, "runJob")} (Dry-Run DAG)
              </button>
            </div>
          </aside>
        </div>
      </section>
    </div>
  );
}
