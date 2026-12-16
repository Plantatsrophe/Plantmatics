import { useCallback, useEffect, useRef, useState } from "react";
import { apiClient } from "../api/client";
import { studioRuntimeApi } from "../api/studioRuntimeApi";
import { registerClientError } from "../utils/errorCatalog";
import type { AuditHistoryEntry } from "../components/CurationHistoryDrawer";
import type { StudySummary } from "./useSessionPersistence";
import type { PipelineProgressState, SandboxVoucher } from "../types/plantmatics";

interface UndoRecord {
  catalogNumber: string;
  prevVoucher: SandboxVoucher;
  actionLabel: string;
  actionId?: number;
}

const INITIAL_PROGRESS: PipelineProgressState = {
  active: false,
  jobId: "",
  pct: 0,
  stageLabel: "",
  completed: false,
  steps: [],
};

export function usePipelineRunner(showToast: (msg: string, undoable?: boolean) => void) {
  const [pipelineProgress, setPipelineProgress] = useState<PipelineProgressState>(INITIAL_PROGRESS);
  const wsRef = useRef<WebSocket | null>(null);

  const launchJob = useCallback(
    async (args: {
      modalities: string[];
      activeGenus: string;
      activeFamily?: string | null;
      activeSpecies?: string[];
      autoRecruitNeighbors?: boolean;
      activeBauplanId: string;
      activeEvoMode: string;
      benchCsv: string;
      studyId?: string;
      geographicScope?: string;
      countries?: string[];
      statesProvinces?: string[];
      tdwgRegions?: string[];
      bbox?: number[] | null;
      dryRun?: boolean;
      overrides?: Record<string, unknown>;
      onCompleted?: () => void;
    }) => {
      wsRef.current?.close();
      const dryRun = Boolean(args.dryRun);
      const steps = args.modalities.map((m) => ({
        id: m,
        label: m.charAt(0).toUpperCase() + m.slice(1),
        status: "pending" as const,
      }));
      const focalTaxon = args.activeSpecies?.length === 1 ? args.activeSpecies[0] : args.activeGenus;
      let res: { job_id: string; status: string };
      try {
        res = await apiClient.submitJob({
          study_id: args.studyId || undefined,
          modalities: args.modalities,
          focal_taxon: focalTaxon,
          taxa: args.activeSpecies?.length ? args.activeSpecies : undefined,
          target_family: args.activeFamily || undefined,
          discover_complexes: Boolean(args.autoRecruitNeighbors && args.activeSpecies?.length === 1),
          geographic_scope: args.geographicScope || "auto",
          countries: args.countries?.length ? args.countries : undefined,
          states_provinces: args.statesProvinces?.length ? args.statesProvinces : undefined,
          tdwg_regions: args.tdwgRegions?.length ? args.tdwgRegions : undefined,
          bbox: args.bbox?.length === 4 ? args.bbox : undefined,
          bauplan_id: args.activeBauplanId,
          evolutionary_mode: args.activeEvoMode,
          bench_traits_csv: args.benchCsv,
          custom_overrides: args.overrides,
          dry_run: dryRun,
        });
      } catch (err) {
        showToast(`Failed to launch analysis job: ${err instanceof Error ? err.message : String(err)}`);
        return;
      }
      setPipelineProgress({
        active: true,
        jobId: res.job_id,
        pct: 0,
        stageLabel: dryRun
          ? `Validating ${args.modalities.length} pipeline stages (Dry Run)...`
          : `Initializing cohort preflight for ${args.activeGenus}...`,
        completed: false,
        elapsedSec: 0,
        etaSec: null,
        etaCalibrated: false,
        etaLabel: dryRun ? "Validating plan..." : "Calibrating ETA...",
        itemsDone: null,
        itemsTotal: null,
        itemsUnit: "",
        stageBreakdown: [],
        steps,
      });
      const stepToMod: Record<number, string> = { 1: "harvest", 2: "vision", 3: "morphometrics", 4: "morphometrics", 5: "ecology", 6: "genomics", 7: "synthesis" };
      const ws = apiClient.openJobWebSocket(res.job_id, (ev) => {
        if (ev.type === "progress" || ev.type === "stage" || ev.type === "status") {
          const rawPct = ev.pct ?? ev.progress_pct;
          const activeMod = typeof ev.step === "number" ? stepToMod[ev.step] : undefined;
          const breakdown = Array.isArray(ev.stage_breakdown)
            ? (ev.stage_breakdown as PipelineProgressState["stageBreakdown"])
            : undefined;
          setPipelineProgress((prev) => {
            const parsedPct = typeof rawPct === "number" && Number.isFinite(rawPct) ? Math.max(prev.pct, Math.min(99.9, rawPct)) : prev.pct;
            const activeIdx = activeMod ? prev.steps.findIndex((s) => s.id === activeMod) : -1;
            const nextSteps = breakdown && breakdown.length > 0
              ? prev.steps.map((s) => {
                  const matching = breakdown.filter((b) => b.id === s.id);
                  if (matching.length === 0) return s;
                  if (matching.every((b) => b.status === "done" || b.status === "cached")) return { ...s, status: "done" as const };
                  if (matching.some((b) => b.status === "running")) return { ...s, status: "running" as const };
                  return s;
                })
              : activeIdx >= 0
                ? prev.steps.map((s, i) => ({ ...s, status: i < activeIdx ? "done" as const : i === activeIdx ? "running" as const : "pending" as const }))
                : prev.steps;
            return {
              ...prev,
              pct: Number(parsedPct.toFixed(1)),
              stageLabel: ev.message ? String(ev.message) : prev.stageLabel,
              elapsedSec: typeof ev.elapsed_sec === "number" ? ev.elapsed_sec : prev.elapsedSec,
              etaSec: typeof ev.eta_sec === "number" ? ev.eta_sec : ev.eta_sec === null ? null : prev.etaSec,
              etaCalibrated: typeof ev.eta_calibrated === "boolean" ? ev.eta_calibrated : prev.etaCalibrated,
              etaLabel: typeof ev.eta_label === "string" ? ev.eta_label : prev.etaLabel,
              itemsDone: typeof ev.items_done === "number" ? ev.items_done : ev.items_done === null ? null : prev.itemsDone,
              itemsTotal: typeof ev.items_total === "number" ? ev.items_total : ev.items_total === null ? null : prev.itemsTotal,
              itemsUnit: typeof ev.items_unit === "string" ? ev.items_unit : prev.itemsUnit,
              stageBreakdown: breakdown ?? prev.stageBreakdown,
              steps: nextSteps,
            };
          });
        } else if (ev.type === "completed") {
          setPipelineProgress((prev) => ({
            ...prev,
            active: false,
            completed: true,
            pct: 100,
            etaSec: 0,
            etaCalibrated: true,
            etaLabel: "Completed",
            stageLabel: dryRun
              ? `Analysis plan validated cleanly (${prev.steps.length} stages verified)`
              : `Live analysis completed cleanly (${prev.steps.length} stages finished)`,
            stageBreakdown: prev.stageBreakdown?.map((b) => ({ ...b, pct: 100, status: b.status === "cached" ? "cached" : "done" })),
            steps: prev.steps.map((s) => ({ ...s, status: "done" })),
          }));
          showToast(dryRun ? "Analysis plan validated cleanly." : "Live analysis pipeline completed cleanly.");
          args.onCompleted?.();
          ws.close();
        } else if (ev.type === "failed" || ev.type === "cancelled") {
          const errText = String(ev.detail || ev.error || (ev.type === "cancelled" ? "Analysis cancelled." : "Analysis failed."));
          setPipelineProgress((prev) => ({
            ...prev,
            active: false,
            stageLabel: errText,
          }));
          if (ev.type === "failed") {
            const code = String(ev.error_code || "PM-SYS-500");
            registerClientError({
              code,
              reason: String(ev.reason || "Analysis Pipeline Failed"),
              detail: errText,
              remediation: ev.remediation ? String(ev.remediation) : undefined,
              technicalDetails: ev.technical_details ? String(ev.technical_details) : undefined,
            });
            showToast(`[${code}] ${errText}`);
          }
          ws.close();
        }
      });
      wsRef.current = ws;
    },
    [showToast],
  );

  const cancelActiveJob = useCallback(async () => {
    const jobId = pipelineProgress.jobId;
    if (!jobId) return;
    wsRef.current?.close();
    wsRef.current = null;
    try {
      await apiClient.cancelJob(jobId);
      setPipelineProgress((prev) => ({ ...prev, active: false, stageLabel: "Analysis run cancelled by user." }));
      showToast("Cancelled running analysis job.");
    } catch (err) {
      showToast(`Failed to cancel analysis job: ${err instanceof Error ? err.message : String(err)}`);
    }
  }, [pipelineProgress.jobId, showToast]);

  const pauseActiveJob = useCallback(async () => {
    const jobId = pipelineProgress.jobId;
    if (!jobId) return;
    try {
      await apiClient.pauseJob(jobId);
      setPipelineProgress((prev) => ({ ...prev, paused: true, stageLabel: "Paused cleanly at checkpoint." }));
      showToast("Paused analysis job at safe checkpoint.");
    } catch (err) {
      showToast(`Failed to pause analysis job: ${err instanceof Error ? err.message : String(err)}`);
    }
  }, [pipelineProgress.jobId, showToast]);

  const resumeActiveJob = useCallback(async () => {
    const jobId = pipelineProgress.jobId;
    if (!jobId) return;
    try {
      await apiClient.resumeJob(jobId);
      setPipelineProgress((prev) => ({ ...prev, paused: false, stageLabel: "Resuming analysis stages..." }));
      showToast("Resumed analysis job.");
    } catch (err) {
      showToast(`Failed to resume analysis job: ${err instanceof Error ? err.message : String(err)}`);
    }
  }, [pipelineProgress.jobId, showToast]);

  return { pipelineProgress, launchJob, cancelActiveJob, pauseActiveJob, resumeActiveJob };
}

export function useStudioUndoAndProjects(showToast: (msg: string, undoable?: boolean) => void) {
  const [recentStudies, setRecentStudies] = useState<StudySummary[]>([]);
  const [auditEntries, setAuditEntries] = useState<AuditHistoryEntry[]>([]);
  const [undoStack, setUndoStack] = useState<UndoRecord[]>([]);

  const refreshProjects = useCallback(async () => {
    try {
      const res = await apiClient.listProjects();
      setRecentStudies((res.projects || []) as unknown as StudySummary[]);
    } catch {
      // ignore if backend not ready
    }
  }, []);

  const refreshHistory = useCallback(async () => {
    try {
      const res = await apiClient.getCuratorialHistory();
      setAuditEntries((res.actions || []) as unknown as AuditHistoryEntry[]);
    } catch {
      // ignore
    }
  }, []);

  const pushUndoSnapshot = useCallback((voucher: SandboxVoucher, actionLabel: string, actionId?: number) => {
    setUndoStack((prev) =>
      [{ catalogNumber: voucher.catalogNumber, prevVoucher: { ...voucher }, actionLabel, actionId }, ...prev].slice(0, 20),
    );
  }, []);

  const popUndo = useCallback(
    async (
      setVouchers: React.Dispatch<React.SetStateAction<SandboxVoucher[]>>,
      curatorName: string,
      curatorOrcid: string,
    ) => {
      const top = undoStack[0];
      if (!top) return;
      setUndoStack((prev) => prev.slice(1));
      setVouchers((prev) => prev.map((v) => (v.catalogNumber === top.catalogNumber ? top.prevVoucher : v)));
      try {
        if (typeof top.actionId === "number" && top.actionId > 0) {
          await studioRuntimeApi.undoCuratorialAction(top.actionId);
        } else {
          await apiClient.recordCuratorialAction({
            catalogNumber: top.catalogNumber,
            action_type: "DETERMINATION_REASSIGN",
            new_value: { species_standardized: top.prevVoucher.species_standardized },
            curator_name: curatorName,
            curator_orcid: curatorOrcid,
            rationale: `Undo: reverted ${top.actionLabel}`,
          });
        }
        await refreshHistory();
        showToast(`Reverted ${top.actionLabel} on ${top.catalogNumber}.`);
      } catch (err) {
        showToast(`Failed to persist undo: ${err instanceof Error ? err.message : String(err)}`);
      }
    },
    [undoStack, refreshHistory, showToast],
  );

  return {
    recentStudies,
    setRecentStudies,
    refreshProjects,
    auditEntries,
    refreshHistory,
    undoStack,
    pushUndoSnapshot,
    popUndo,
  };
}

export function useStudioHotkeys(opts: {
  onTogglePalette: () => void;
  onToggleSidebar: () => void;
  onUndo: () => void;
  onToggleShortcuts: () => void;
}) {
  const { onTogglePalette, onToggleSidebar, onUndo, onToggleShortcuts } = opts;
  useEffect(() => {
    function onGlobalKey(e: KeyboardEvent) {
      const key = e.key.toLowerCase();
      const tag = (e.target as HTMLElement | null)?.tagName;
      const inField = tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT";
      if ((e.ctrlKey || e.metaKey) && key === "k") {
        e.preventDefault();
        onTogglePalette();
      } else if ((e.ctrlKey || e.metaKey) && key === "b") {
        e.preventDefault();
        onToggleSidebar();
      } else if ((e.ctrlKey || e.metaKey) && key === "z" && !inField) {
        e.preventDefault();
        onUndo();
      } else if (!inField && !e.ctrlKey && !e.metaKey && e.key === "?") {
        e.preventDefault();
        onToggleShortcuts();
      } else if (e.key === "F11") {
        e.preventDefault();
        const tauri = (window as unknown as {
          __TAURI_INTERNALS__?: { invoke?: (cmd: string) => Promise<unknown> };
        }).__TAURI_INTERNALS__;
        if (tauri?.invoke) {
          void tauri.invoke("toggle_window_fullscreen").catch(() => {});
        } else if (document.fullscreenElement) {
          void document.exitFullscreen?.().catch(() => {});
        } else {
          void document.documentElement.requestFullscreen?.().catch(() => {});
        }
      }
    }
    window.addEventListener("keydown", onGlobalKey);
    return () => window.removeEventListener("keydown", onGlobalKey);
  }, [onTogglePalette, onToggleSidebar, onUndo, onToggleShortcuts]);
}
