import { useCallback, useEffect, useRef, useState } from "react";
import { apiClient } from "../api/client";
import { registerClientError } from "../utils/errorCatalog";
import type { AuditHistoryEntry } from "../components/CurationHistoryDrawer";
import type { StudySummary } from "./useSessionPersistence";
import type { PipelineProgressState, SandboxVoucher } from "../types/plantmatics";

interface UndoRecord {
  catalogNumber: string;
  prevVoucher: SandboxVoucher;
  actionLabel: string;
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
        pct: 12,
        stageLabel: dryRun
          ? `Validating ${args.modalities.length} pipeline stages (Dry Run)...`
          : `Running ${args.modalities.length} live pipeline stages for ${args.activeGenus}...`,
        completed: false,
        steps: steps.map((s, idx) => ({ ...s, status: idx === 0 ? "running" : "pending" })),
      });
      const stepToMod: Record<number, string> = { 1: "harvest", 2: "vision", 3: "morphometrics", 4: "morphometrics", 5: "ecology", 6: "genomics", 7: "synthesis" };
      const ws = apiClient.openJobWebSocket(res.job_id, (ev) => {
        if (ev.type === "progress" || ev.type === "stage") {
          const pct = Math.min(95, Number(ev.pct ?? ev.progress_pct ?? 55));
          const activeMod = typeof ev.step === "number" ? stepToMod[ev.step] : undefined;
          setPipelineProgress((prev) => {
            const activeIdx = activeMod ? prev.steps.findIndex((s) => s.id === activeMod) : -1;
            const nextSteps = activeIdx >= 0
              ? prev.steps.map((s, i) => ({ ...s, status: i < activeIdx ? "done" as const : i === activeIdx ? "running" as const : "pending" as const }))
              : prev.steps;
            return {
              ...prev,
              pct,
              stageLabel: String(ev.message || "Running analysis stages..."),
              steps: nextSteps,
            };
          });
        } else if (ev.type === "completed") {
          setPipelineProgress((prev) => ({
            ...prev,
            active: false,
            completed: true,
            pct: 100,
            stageLabel: dryRun
              ? `Analysis plan validated cleanly (${prev.steps.length} stages verified)`
              : `Live analysis completed cleanly (${prev.steps.length} stages finished)`,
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

  const pushUndoSnapshot = useCallback((voucher: SandboxVoucher, actionLabel: string) => {
    setUndoStack((prev) =>
      [{ catalogNumber: voucher.catalogNumber, prevVoucher: { ...voucher }, actionLabel }, ...prev].slice(0, 20),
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
        await apiClient.recordCuratorialAction({
          catalogNumber: top.catalogNumber,
          action_type: "DETERMINATION_REASSIGN",
          new_value: { species_standardized: top.prevVoucher.species_standardized },
          curator_name: curatorName,
          curator_orcid: curatorOrcid,
          rationale: `Undo: reverted ${top.actionLabel}`,
        });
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
      }
    }
    window.addEventListener("keydown", onGlobalKey);
    return () => window.removeEventListener("keydown", onGlobalKey);
  }, [onTogglePalette, onToggleSidebar, onUndo, onToggleShortcuts]);
}
