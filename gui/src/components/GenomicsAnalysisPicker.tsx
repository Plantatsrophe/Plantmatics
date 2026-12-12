import { useState } from "react";
import { AlertTriangle, CheckCircle2, Lock, Play, Settings, ShieldCheck, Sparkles, X } from "lucide-react";
import type { GeneticAnalysisCompatItem, GenomicsAnalysisPlan, GenomicsCatalogResponse } from "../types/plantmatics";

interface GenomicsAnalysisPickerProps {
  groups: GenomicsCatalogResponse["groups"];
  presets: GenomicsCatalogResponse["presets"];
  plan: GenomicsAnalysisPlan;
  busy: boolean;
  onSelectPreset: (presetId: string) => Promise<void>;
  onSaveSelection: (selectedIds: string[], params: Record<string, Record<string, unknown>>) => Promise<void>;
  onRunSelected: () => void;
}

export function GenomicsAnalysisPicker(props: GenomicsAnalysisPickerProps) {
  const compat = props.plan.compatibility || [];
  const [selected, setSelected] = useState<string[]>(props.plan.selected_analyses);
  const [paramDraft, setParamDraft] = useState<Record<string, Record<string, unknown>>>(props.plan.parameters || {});
  const [openParamId, setOpenParamId] = useState<string>("");

  const planSig = `${props.plan.preset_id}:${props.plan.selected_analyses.join(",")}`;
  const [lastSig, setLastSig] = useState(planSig);
  if (planSig !== lastSig) {
    setLastSig(planSig);
    setSelected(props.plan.selected_analyses);
    setParamDraft(props.plan.parameters || {});
  }

  function toggleAnalysis(item: GeneticAnalysisCompatItem) {
    if (!item.applicable) return;
    const exists = selected.includes(item.analysis_id);
    const next = exists ? selected.filter((id) => id !== item.analysis_id) : [...selected, item.analysis_id];
    setSelected(next);
    void props.onSaveSelection(next, paramDraft);
  }

  function updateParam(aid: string, key: string, val: unknown) {
    const nextParams = { ...paramDraft, [aid]: { ...(paramDraft[aid] || {}), [key]: val } };
    setParamDraft(nextParams);
  }

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14 }} data-testid="genomics-analysis-picker">
      <div>
        <div className="muted" style={{ fontSize: 11.5, marginBottom: 6 }}>
          One-Click Analysis Presets (automatically filtered to your loaded files):
        </div>
        <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
          {props.presets.map((pr) => {
            const active = props.plan.preset_id === pr.preset_id;
            return (
              <button
                key={pr.preset_id}
                type="button"
                className={`btn ${active ? "btn-primary" : ""}`}
                data-testid={`genomics-preset-${pr.preset_id}`}
                disabled={props.busy}
                title={pr.subtitle}
                onClick={() => void props.onSelectPreset(pr.preset_id)}
              >
                {active && <Sparkles size={12} />} {pr.title}
              </button>
            );
          })}
        </div>
      </div>

      {props.plan.cautions.length > 0 && (
        <div className="guardrail-banner warn" data-testid="genomics-caution-banner" style={{ marginBottom: 0 }}>
          <AlertTriangle size={14} />
          <div style={{ fontSize: 12 }}>
            {props.plan.cautions.map((c, idx) => <div key={idx}>{c}</div>)}
          </div>
        </div>
      )}

      <div style={{ display: "grid", gap: 12 }}>
        {props.groups.map((grp) => {
          const items = compat.filter((c) => c.group_id === grp.id);
          if (items.length === 0) return null;
          const availItems = items.filter((c) => c.applicable);
          const lockedItems = items.filter((c) => !c.applicable);
          const ordered = [...availItems, ...lockedItems];
          const chosenN = availItems.filter((c) => selected.includes(c.analysis_id)).length;

          return (
            <div key={grp.id} className="panel-card" style={{ padding: 12, boxShadow: "none", background: "var(--bg-canvas)" }}>
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 8 }}>
                <strong style={{ fontSize: 13 }}>{grp.title}</strong>
                <span className="muted mono-num" style={{ fontSize: 11 }}>
                  {chosenN} / {availItems.length} applicable selected
                </span>
              </div>

              <div className="grid-2" style={{ gap: 8 }}>
                {ordered.map((item) => {
                  const isOn = item.applicable && selected.includes(item.analysis_id);
                  const curParams = { ...item.default_params, ...(paramDraft[item.analysis_id] || {}) };
                  return (
                    <div
                      key={item.analysis_id}
                      data-testid={`analysis-card-${item.analysis_id}`}
                      style={{
                        padding: "9px 11px",
                        borderRadius: 9,
                        border: `1px solid ${isOn ? "rgba(63,163,122,0.55)" : "var(--border-subtle)"}`,
                        background: isOn ? "rgba(63,163,122,0.08)" : "var(--bg-panel)",
                        opacity: item.applicable ? 1 : 0.54,
                        display: "flex",
                        flexDirection: "column",
                        gap: 5,
                      }}
                    >
                      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "flex-start", gap: 8 }}>
                        <div style={{ minWidth: 0 }}>
                          <div style={{ fontWeight: 600, fontSize: 12.2, display: "flex", alignItems: "center", gap: 6 }}>
                            {!item.applicable && <Lock size={11} color="var(--text-muted)" />}
                            <span>{item.title}</span>
                          </div>
                          <div className="muted" style={{ fontSize: 11, marginTop: 2 }}>{item.description}</div>
                        </div>

                        <div style={{ display: "flex", alignItems: "center", gap: 5, flexShrink: 0 }}>
                          {item.applicable && item.param_schema.length > 0 && (
                            <button
                              type="button"
                              className="icon-btn"
                              style={{ width: 22, height: 22 }}
                              data-testid={`analysis-gear-${item.analysis_id}`}
                              aria-label={`Configure ${item.title}`}
                              onClick={() => setOpenParamId((cur) => (cur === item.analysis_id ? "" : item.analysis_id))}
                            >
                              <Settings size={11} />
                            </button>
                          )}
                          <button
                            type="button"
                            role="switch"
                            aria-checked={isOn}
                            disabled={!item.applicable || props.busy}
                            className="mac-switch"
                            data-testid={`analysis-toggle-${item.analysis_id}`}
                            title={item.applicable ? item.title : item.locked_reason}
                            onClick={() => toggleAnalysis(item)}
                          >
                            <span className="mac-switch-knob" />
                          </button>
                        </div>
                      </div>

                      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6, flexWrap: "wrap", fontSize: 10.5 }}>
                        {item.applicable ? (
                          <span className="muted">{item.engine_mode} · {item.runtime_tier}</span>
                        ) : (
                          <span style={{ color: "var(--stream-caution)" }} data-testid={`analysis-lock-${item.analysis_id}`}>
                            Unavailable: {item.locked_reason}
                          </span>
                        )}
                        {item.applicable && item.caution_note && (
                          <span style={{ color: "var(--stream-caution)" }}>Ascertainment stamp</span>
                        )}
                      </div>

                      {openParamId === item.analysis_id && item.param_schema.length > 0 && (
                        <div style={{ borderTop: "1px solid var(--border-subtle)", paddingTop: 7, marginTop: 4, display: "grid", gap: 6 }} data-testid={`analysis-params-${item.analysis_id}`}>
                          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
                            <span className="muted" style={{ fontSize: 11, fontWeight: 600 }}>Module Parameters</span>
                            <button type="button" className="icon-btn" style={{ width: 18, height: 18 }} onClick={() => setOpenParamId("")}><X size={10} /></button>
                          </div>
                          {item.param_schema.map((ps) => (
                            <label key={ps.key} style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, fontSize: 11.5 }}>
                              <span className="muted">{ps.label}</span>
                              {ps.type === "boolean" ? (
                                <input
                                  type="checkbox"
                                  checked={Boolean(curParams[ps.key])}
                                  onChange={(e) => updateParam(item.analysis_id, ps.key, e.target.checked)}
                                />
                              ) : ps.type === "select" ? (
                                <select
                                  className="select-ctrl"
                                  style={{ padding: "2px 6px", fontSize: 11.5 }}
                                  value={String(curParams[ps.key] ?? "")}
                                  onChange={(e) => updateParam(item.analysis_id, ps.key, e.target.value)}
                                >
                                  {(ps.options || []).map((opt) => <option key={opt} value={opt}>{opt}</option>)}
                                </select>
                              ) : (
                                <input
                                  className="input-ctrl mono-num"
                                  type="number"
                                  min={ps.min}
                                  max={ps.max}
                                  step={ps.step}
                                  style={{ width: 84, padding: "2px 6px", fontSize: 11.5 }}
                                  value={String(curParams[ps.key] ?? "")}
                                  onChange={(e) => updateParam(item.analysis_id, ps.key, Number(e.target.value))}
                                />
                              )}
                            </label>
                          ))}
                          <button
                            type="button"
                            className="btn btn-primary"
                            style={{ padding: "4px 9px", fontSize: 11, justifySelf: "end" }}
                            onClick={() => {
                              setOpenParamId("");
                              void props.onSaveSelection(selected, paramDraft);
                            }}
                          >
                            Apply Parameters
                          </button>
                        </div>
                      )}
                    </div>
                  );
                })}
              </div>
            </div>
          );
        })}
      </div>

      <div
        className="panel-card"
        data-testid="genomics-step07-preview"
        style={{
          padding: "11px 14px",
          display: "flex",
          justifyContent: "space-between",
          alignItems: "center",
          gap: 12,
          flexWrap: "wrap",
          borderColor: props.plan.step07_full_weight_eligible ? "rgba(63,163,122,0.45)" : "var(--border-subtle)",
        }}
      >
        <div style={{ display: "flex", alignItems: "center", gap: 9 }}>
          {props.plan.step07_full_weight_eligible ? <ShieldCheck size={18} color="var(--stream-pass)" /> : <CheckCircle2 size={18} color="var(--stream-info)" />}
          <div>
            <div style={{ fontWeight: 650, fontSize: 12.5 }}>{props.plan.step07_genomic_tier_label}</div>
            <div className="muted mono-num" style={{ fontSize: 11.5 }}>
              {props.plan.n_selected} / {props.plan.n_total} analyses selected ({props.plan.n_applicable} applicable) · Est. ~{props.plan.estimated_runtime_min} min ({props.plan.compute_preset}, {props.plan.compute_workers} workers)
            </div>
          </div>
        </div>
        <button type="button" className="btn btn-primary" data-testid="genomics-run-composer-btn" onClick={props.onRunSelected}>
          <Play size={13} /> Use Plan in Composer
        </button>
      </div>
    </div>
  );
}
