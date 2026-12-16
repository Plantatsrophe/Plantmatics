import { ArrowRight, CheckCircle2, Clock } from "lucide-react";
import { tr } from "../i18n/translations";
import type { LocaleCode, PipelineProgressState } from "../types/plantmatics";

interface PipelineProgressCardProps {
  locale: LocaleCode;
  progress: PipelineProgressState;
  elapsedLabel: string;
  onInspectResults: () => void;
}

function formatPct(pct: number): string {
  const clamped = Math.max(0, Math.min(100, Number.isFinite(pct) ? pct : 0));
  if (clamped === 0 || clamped === 100 || Number.isInteger(clamped)) return `${Math.round(clamped)}%`;
  return `${clamped.toFixed(1)}%`;
}

export function PipelineProgressCard({ locale, progress, elapsedLabel, onInspectResults }: PipelineProgressCardProps) {
  if (!progress.active && !progress.completed) return null;

  const hasItems = typeof progress.itemsDone === "number" && typeof progress.itemsTotal === "number" && progress.itemsTotal > 0;
  const breakdown = progress.stageBreakdown && progress.stageBreakdown.length > 0 ? progress.stageBreakdown : null;

  return (
    <div
      className="panel-card"
      data-testid="pipeline-progress-card"
      style={{ background: "var(--bg-canvas)", boxShadow: "none", marginBottom: 16 }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 8, gap: 10, flexWrap: "wrap" }}>
        <strong style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
          {progress.completed && <CheckCircle2 size={16} color="var(--stream-pass)" />}
          <span>{progress.stageLabel || "Preparing pipeline..."}</span>
        </strong>
        <div style={{ display: "inline-flex", alignItems: "center", gap: 10, flexWrap: "wrap" }}>
          {hasItems && (
            <span className="chip mono-num" data-testid="pipeline-progress-items" style={{ fontSize: 11.5 }}>
              {progress.itemsDone?.toLocaleString()} / {progress.itemsTotal?.toLocaleString()} {progress.itemsUnit || "items"}
            </span>
          )}
          <span className="muted mono-num" data-testid="pipeline-progress-eta" style={{ fontSize: 12, display: "inline-flex", alignItems: "center", gap: 4 }}>
            <Clock size={12} />
            {progress.completed
              ? `Done in ${elapsedLabel}`
              : `${progress.etaLabel || "Calibrating ETA..."} · Elapsed ${elapsedLabel}`}
          </span>
          <span className="mono-num" data-testid="pipeline-progress-pct" style={{ fontWeight: 700, color: "var(--accent-botanical)" }}>
            {formatPct(progress.pct)}
          </span>
        </div>
      </div>

      <div className="progress-track" style={{ height: 8, marginBottom: 10 }}>
        <div
          className={`progress-fill ${progress.active ? "active" : ""}`}
          style={{ width: `${Math.max(0, Math.min(100, progress.pct))}%` }}
        />
      </div>

      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8 }}>
        <div style={{ display: "flex", gap: 7, flexWrap: "wrap" }}>
          {breakdown
            ? breakdown.map((st) => (
                <span
                  key={`${st.step}-${st.id}`}
                  className={`chip ${st.status === "done" || st.status === "cached" || st.status === "running" ? "active" : ""}`}
                  style={{ fontSize: 11.5 }}
                >
                  {st.status === "cached" ? "⚡ " : st.status === "done" ? "✓ " : st.status === "running" ? "• " : ""}
                  {st.label}
                  {st.status === "running" && st.pct > 0 ? ` (${st.pct}%)` : st.status === "cached" ? " (cached)" : ""}
                </span>
              ))
            : progress.steps.map((s) => (
                <span key={s.id} className={`chip ${s.status === "done" || s.status === "running" ? "active" : ""}`}>
                  {s.status === "done" ? "✓ " : s.status === "running" ? "• " : ""}
                  {s.label}
                </span>
              ))}
        </div>
        {progress.completed && (
          <button
            type="button"
            className="btn btn-primary"
            data-testid="composer-inspect-results-btn"
            style={{ padding: "5px 12px", fontSize: 12 }}
            onClick={onInspectResults}
          >
            {tr(locale, "inspectResults")} <ArrowRight size={13} />
          </button>
        )}
      </div>
    </div>
  );
}
