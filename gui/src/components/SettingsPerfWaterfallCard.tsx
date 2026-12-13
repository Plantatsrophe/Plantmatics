import { useEffect, useState } from "react";
import { Activity, Trash2 } from "lucide-react";
import { apiClient } from "../api/client";
import type { ComputeUserSettings, ComputeWaterfallResponse, ThumbCacheStats } from "../types/plantmatics";

interface SettingsPerfWaterfallCardProps {
  draft: ComputeUserSettings;
  onSaveDraft: (next: ComputeUserSettings, msg?: string) => Promise<void>;
  onToast: (msg: string) => void;
}

export function SettingsPerfWaterfallCard(props: SettingsPerfWaterfallCardProps) {
  const [waterfall, setWaterfall] = useState<ComputeWaterfallResponse | null>(null);
  const [cacheStats, setCacheStats] = useState<ThumbCacheStats | null>(null);
  const [clearing, setClearing] = useState(false);

  async function refreshTelemetry() {
    const [wf, tc] = await Promise.all([
      apiClient.getComputeWaterfall().catch(() => null),
      apiClient.getThumbCacheStats().catch(() => null),
    ]);
    if (wf) setWaterfall(wf);
    if (tc) setCacheStats(tc);
  }

  useEffect(() => {
    void refreshTelemetry();
  }, []);

  async function handleClearThumbs() {
    setClearing(true);
    try {
      const res = await apiClient.clearThumbCache();
      props.onToast(`Cleared ${res.removed_files} cached thumbnails (${res.freed_mb.toFixed(1)} MB freed).`);
      await refreshTelemetry();
    } catch {
      props.onToast("Thumbnail cache cleanup unavailable while backend is offline.");
    } finally {
      setClearing(false);
    }
  }

  const statMode = props.draft.stat_mode ?? "publication_exact";
  const fp16On = Boolean(props.draft.fp16_fast_gpu);
  const lazyCsvOn = props.draft.lazy_csv_exports ?? true;
  const thumbCapMb = props.draft.thumb_cache_max_mb ?? 500;
  const maxStageSec = Math.max(0.1, ...(waterfall?.stages || []).map((s) => s.elapsed_sec + s.saved_sec));

  return (
    <div
      className="panel-card"
      data-testid="compute-optimization-card"
      style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 10 }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
        <strong style={{ fontSize: 13, display: "inline-flex", alignItems: "center", gap: 6 }}>
          <Activity size={13} color="var(--accent-botanical)" /> Speed, Precision, and Cache Controls
        </strong>
        {cacheStats && (
          <span className="muted mono-num" style={{ fontSize: 11 }}>
            Thumbs: {cacheStats.size_mb.toFixed(1)} / {cacheStats.max_mb} MB ({cacheStats.files} files)
          </span>
        )}
      </div>

      <div className="grid-2" style={{ gap: 10 }}>
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Statistical Speed vs. Exactness</span>
          <select
            className="select-ctrl"
            data-testid="compute-stat-mode-select"
            value={statMode}
            onChange={(e) => {
              const mode = e.target.value as "publication_exact" | "exploratory_fast";
              void props.onSaveDraft(
                { ...props.draft, stat_mode: mode },
                mode === "publication_exact"
                  ? "Enabled Publication Exactness (full B = 999 permutations)."
                  : "Enabled Exploratory Fast mode (Besag-Clifford early stopping).",
              );
            }}
          >
            <option value="publication_exact">Publication Exactness (Full B = 999, Default)</option>
            <option value="exploratory_fast">Exploratory Fast (Adaptive Early Stopping)</option>
          </select>
        </label>

        <div style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Thumbnail LRU Cache Cap (MB)</span>
          <div style={{ display: "flex", gap: 6 }}>
            <input
              className="input-ctrl mono-num"
              data-testid="compute-thumb-cap-input"
              type="number"
              min={50}
              max={4096}
              style={{ flex: 1 }}
              value={thumbCapMb}
              onChange={(e) => {
                const cap = Math.max(50, Math.min(4096, Number(e.target.value) || 500));
                void props.onSaveDraft({ ...props.draft, thumb_cache_max_mb: cap });
              }}
            />
            <button
              type="button"
              className="btn"
              data-testid="compute-clear-thumbs-btn"
              style={{ padding: "5px 9px", fontSize: 11.5, whiteSpace: "nowrap" }}
              disabled={clearing}
              onClick={() => void handleClearThumbs()}
            >
              <Trash2 size={12} /> {clearing ? "Clearing..." : "Clear Cache"}
            </button>
          </div>
        </div>
      </div>

      <div style={{ display: "flex", gap: 14, flexWrap: "wrap", fontSize: 12 }}>
        <label style={{ display: "inline-flex", alignItems: "center", gap: 6, cursor: "pointer" }}>
          <input
            type="checkbox"
            data-testid="compute-fp16-toggle"
            checked={fp16On}
            onChange={(e) =>
              void props.onSaveDraft(
                { ...props.draft, fp16_fast_gpu: e.target.checked },
                e.target.checked ? "Enabled opt-in FP16 Fast GPU vision mode." : "Switched vision inference to strict FP32.",
              )
            }
          />
          FP16 Fast GPU vision sidecars (strict FP32 when off)
        </label>
        <label style={{ display: "inline-flex", alignItems: "center", gap: 6, cursor: "pointer" }}>
          <input
            type="checkbox"
            data-testid="compute-lazy-csv-toggle"
            checked={lazyCsvOn}
            onChange={(e) =>
              void props.onSaveDraft(
                { ...props.draft, lazy_csv_exports: e.target.checked },
                e.target.checked ? "Enabled SQLite-direct cross-stage handoffs." : "Enabled eager flat CSV staging.",
              )
            }
          />
          SQLite-direct stage handoffs (lazy CSV on export)
        </label>
      </div>

      {waterfall && waterfall.stages.length > 0 && (
        <div
          data-testid="compute-perf-waterfall"
          style={{ borderTop: "1px solid var(--border-subtle)", paddingTop: 8, display: "grid", gap: 6 }}
        >
          <div style={{ display: "flex", justifyContent: "space-between", fontSize: 11.5 }}>
            <span className="muted">Latest Run Waterfall ({waterfall.run_id})</span>
            <span className="mono-num">
              {waterfall.total_sec.toFixed(1)}s compute
              {waterfall.saved_sec > 0 ? ` • ${waterfall.saved_sec.toFixed(1)}s saved via cache` : ""}
            </span>
          </div>
          {waterfall.stages.map((st) => {
            const pctRun = Math.max(2, Math.round((st.elapsed_sec / maxStageSec) * 100));
            const pctSave = Math.round((st.saved_sec / maxStageSec) * 100);
            return (
              <div key={st.stage} style={{ display: "grid", gridTemplateColumns: "74px 1fr 78px", alignItems: "center", gap: 8, fontSize: 11 }}>
                <span className="mono-num muted">{st.stage}</span>
                <div className="progress-track" style={{ height: 7, display: "flex", overflow: "hidden" }}>
                  <div className="progress-fill" style={{ width: `${pctRun}%`, background: st.cache_hit ? "var(--stream-pass)" : "var(--accent-botanical)" }} />
                  {pctSave > 0 && <div style={{ width: `${pctSave}%`, background: "rgba(56, 178, 126, 0.25)" }} />}
                </div>
                <span className="mono-num" style={{ textAlign: "right" }}>
                  {st.cache_hit ? `hit (${st.elapsed_sec}s)` : `${st.elapsed_sec.toFixed(1)}s`}
                </span>
              </div>
            );
          })}
        </div>
      )}
    </div>
  );
}
