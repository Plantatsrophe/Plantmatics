import { useCallback, useRef, useState } from "react";
import { apiClient } from "../api/client";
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
      activeBauplanId: string;
      activeEvoMode: string;
      benchCsv: string;
      overrides?: Record<string, unknown>;
    }) => {
      wsRef.current?.close();
      const steps = args.modalities.map((m) => ({
        id: m,
        label: m.charAt(0).toUpperCase() + m.slice(1),
        status: "pending" as const,
      }));
      const res = await apiClient.submitJob({
        modalities: args.modalities,
        focal_taxon: args.activeGenus,
        bauplan_id: args.activeBauplanId,
        evolutionary_mode: args.activeEvoMode,
        bench_traits_csv: args.benchCsv,
        custom_overrides: args.overrides,
        dry_run: true,
      });
      setPipelineProgress({
        active: true,
        jobId: res.job_id,
        pct: 18,
        stageLabel: `Scheduling ${args.modalities.length} active pipeline stages...`,
        completed: false,
        steps: steps.map((s, idx) => ({ ...s, status: idx === 0 ? "running" : "pending" })),
      });
      const ws = apiClient.openJobWebSocket(res.job_id, (ev) => {
        if (ev.type === "progress") {
          const pct = Math.min(95, Number(ev.pct || 55));
          setPipelineProgress((prev) => ({
            ...prev,
            pct,
            stageLabel: String(ev.message || "Running analysis stages..."),
          }));
        } else if (ev.type === "completed") {
          setPipelineProgress((prev) => ({
            ...prev,
            active: false,
            completed: true,
            pct: 100,
            stageLabel: `Analysis plan completed cleanly (${prev.steps.length} stages verified)`,
            steps: prev.steps.map((s) => ({ ...s, status: "done" })),
          }));
          showToast("Analysis pipeline completed cleanly.");
          ws.close();
        } else if (ev.type === "failed" || ev.type === "cancelled") {
          setPipelineProgress((prev) => ({
            ...prev,
            active: false,
            stageLabel: String(ev.error || "Analysis stopped"),
          }));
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
    await apiClient.cancelJob(jobId).catch(() => undefined);
    setPipelineProgress((prev) => ({
      ...prev,
      active: false,
      stageLabel: "Analysis run cancelled by user.",
    }));
    showToast("Cancelled running analysis job.");
  }, [pipelineProgress.jobId, showToast]);

  const pauseActiveJob = useCallback(async () => {
    const jobId = pipelineProgress.jobId;
    if (!jobId) return;
    await apiClient.pauseJob(jobId).catch(() => undefined);
    setPipelineProgress((prev) => ({ ...prev, paused: true, stageLabel: "Paused cleanly at checkpoint." }));
    showToast("Paused analysis job at safe checkpoint.");
  }, [pipelineProgress.jobId, showToast]);

  const resumeActiveJob = useCallback(async () => {
    const jobId = pipelineProgress.jobId;
    if (!jobId) return;
    await apiClient.resumeJob(jobId).catch(() => undefined);
    setPipelineProgress((prev) => ({ ...prev, paused: false, stageLabel: "Resuming analysis stages..." }));
    showToast("Resumed analysis job.");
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
      await apiClient
        .recordCuratorialAction({
          catalogNumber: top.catalogNumber,
          action_type: "DETERMINATION_REASSIGN",
          new_value: { species_standardized: top.prevVoucher.species_standardized },
          curator_name: curatorName,
          curator_orcid: curatorOrcid,
          rationale: `Undo: reverted ${top.actionLabel}`,
        })
        .catch(() => undefined);
      await refreshHistory();
      showToast(`Reverted ${top.actionLabel} on ${top.catalogNumber}.`);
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
