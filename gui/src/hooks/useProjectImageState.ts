import { useCallback, useEffect, useRef, useState } from "react";
import { authAndPmprojApi } from "../api/authAndPmprojApi";
import type { ToastKind } from "../components/ActionFeedbackPopup";
import type { ProjectStateSnapshot } from "../types/authAndProjectState";
import type {
  EcologySessionResponse,
  GenomicsSessionResponse,
  HarvestSessionSummary,
  MorphSessionResponse,
  SandboxVoucher,
  WorkspaceId,
} from "../types/plantmatics";
import type { CaptionMethodsBundle } from "../types/synthesis";
import {
  isTauriDesktop,
  openNativePathDialog,
  saveNativeFileDialog,
  streamBrowserFilesToPaths,
} from "../utils/nativeFiles";
import { applyStudyToSession, type PersistedSession, type StudySummary } from "./useSessionPersistence";

interface UseProjectImageStateArgs {
  activeStudy: StudySummary | null;
  isLiveStudy: boolean;
  workspace: WorkspaceId;
  modalities: string[];
  customAlpha: string;
  benchCsv: string;
  selectedCatalog: string;
  verifiedCatalogs: string[];
  taxonColorOverrides: Record<string, string>;
  syncedCaptionBundle: CaptionMethodsBundle | null;
  harvesterSession: HarvestSessionSummary | null;
  morphSession: MorphSessionResponse | null;
  ecologySession: EcologySessionResponse | null;
  genomicsSession: GenomicsSessionResponse | null;
  setWorkspace: (ws: WorkspaceId) => void;
  setModalities: (m: string[]) => void;
  setCustomAlpha: (v: string) => void;
  setBenchCsv: (v: string) => void;
  setSelectedCatalog: (c: string) => void;
  setVerifiedCatalogs: (v: string[]) => void;
  setTaxonColorOverrides: (v: Record<string, string>) => void;
  setSyncedCaptionBundle: (b: CaptionMethodsBundle | null) => void;
  setHarvesterSession: (s: HarvestSessionSummary | null) => void;
  setMorphSession: (s: MorphSessionResponse | null) => void;
  setEcologySession: (s: EcologySessionResponse | null) => void;
  setGenomicsSession: (s: GenomicsSessionResponse | null) => void;
  setSession: React.Dispatch<React.SetStateAction<PersistedSession>>;
  setVouchers: React.Dispatch<React.SetStateAction<SandboxVoucher[]>>;
  setHasCompletedRun: (v: boolean) => void;
  clearSandboxTutorial: () => void;
  refreshProjects: () => Promise<void>;
  showToast: (msg: string, kind?: ToastKind) => void;
}

const DEFAULT_MODALITIES = ["harvest", "vision", "morphometrics", "ecology", "genomics", "synthesis"];

export function useProjectImageState(args: UseProjectImageStateArgs) {
  const [saving, setSaving] = useState(false);
  const [lastSavedAt, setLastSavedAt] = useState("");
  const hydratingRef = useRef(false);
  const argsRef = useRef(args);
  argsRef.current = args;

  const buildSnapshot = useCallback((): Partial<ProjectStateSnapshot> => ({
    modalities: args.modalities,
    custom_alpha: args.customAlpha,
    bench_csv: args.benchCsv,
    active_workspace: args.workspace === "welcome_hub" ? "composer" : args.workspace,
    selected_catalog: args.selectedCatalog,
    verified_catalogs: args.verifiedCatalogs,
    taxon_color_overrides: args.taxonColorOverrides,
    synced_caption_bundle: args.syncedCaptionBundle,
    harvester_session: args.harvesterSession,
    morph_session: args.morphSession,
    ecology_session: args.ecologySession,
    genomics_session: args.genomicsSession,
  }), [
    args.modalities,
    args.customAlpha,
    args.benchCsv,
    args.workspace,
    args.selectedCatalog,
    args.verifiedCatalogs,
    args.taxonColorOverrides,
    args.syncedCaptionBundle,
    args.harvesterSession,
    args.morphSession,
    args.ecologySession,
    args.genomicsSession,
  ]);

  const applySnapshot = useCallback((snap?: Partial<ProjectStateSnapshot> | null, fallbackCatalog = "") => {
    hydratingRef.current = true;
    const cur = argsRef.current;
    try {
      if (!snap) {
        cur.setModalities(DEFAULT_MODALITIES);
        cur.setHarvesterSession(null);
        cur.setMorphSession(null);
        cur.setEcologySession(null);
        cur.setGenomicsSession(null);
        cur.setCustomAlpha("");
        cur.setBenchCsv("");
        cur.setTaxonColorOverrides({});
        cur.setSyncedCaptionBundle(null);
        cur.setVerifiedCatalogs([]);
        cur.setSelectedCatalog(fallbackCatalog);
        setLastSavedAt("");
        return;
      }
      if (Array.isArray(snap.modalities) && snap.modalities.length > 0) {
        cur.setModalities(snap.modalities);
      }
      cur.setCustomAlpha(typeof snap.custom_alpha === "string" ? snap.custom_alpha : "");
      cur.setBenchCsv(typeof snap.bench_csv === "string" ? snap.bench_csv : "");
      cur.setHarvesterSession(snap.harvester_session || null);
      cur.setMorphSession(snap.morph_session || null);
      cur.setEcologySession(snap.ecology_session || null);
      cur.setGenomicsSession(snap.genomics_session || null);
      cur.setTaxonColorOverrides(snap.taxon_color_overrides || {});
      cur.setSyncedCaptionBundle(snap.synced_caption_bundle || null);
      cur.setVerifiedCatalogs(Array.isArray(snap.verified_catalogs) ? snap.verified_catalogs : []);
      cur.setSelectedCatalog(snap.selected_catalog || fallbackCatalog);
      setLastSavedAt(snap.saved_at || "");
    } finally {
      window.setTimeout(() => {
        hydratingRef.current = false;
      }, 150);
    }
  }, []);

  const saveCurrentProject = useCallback(
    async (silent = false): Promise<string | null> => {
      if (!args.isLiveStudy || !args.activeStudy?.study_id) return null;
      setSaving(true);
      try {
        const res = await authAndPmprojApi.saveProjectState(args.activeStudy.study_id, buildSnapshot());
        setLastSavedAt(res.saved_at || "");
        if (!silent) {
          args.showToast(`Saved project "${args.activeStudy.name}" (all settings, labs & workflow).`, "success");
        }
        return res.saved_at || "";
      } catch (err) {
        if (!silent) {
          args.showToast(`Failed to save project: ${err instanceof Error ? err.message : String(err)}`, "error");
        }
        return null;
      } finally {
        setSaving(false);
      }
    },
    [args.isLiveStudy, args.activeStudy, buildSnapshot, args.showToast],
  );

  // Debounced auto-save whenever project-scoped settings or lab configs change
  const snapshotSig = JSON.stringify({
    sid: args.activeStudy?.study_id || "",
    m: args.modalities,
    a: args.customAlpha,
    b: args.benchCsv,
    c: args.taxonColorOverrides,
    hs: Boolean(args.harvesterSession),
    ms: args.morphSession?.plan?.selected_analyses || null,
    es: args.ecologySession?.plan?.selected_analyses || null,
    gs: args.genomicsSession?.plan?.selected_analyses || null,
    ws: args.workspace,
    sc: args.selectedCatalog,
    vc: args.verifiedCatalogs.length,
  });

  useEffect(() => {
    if (!args.isLiveStudy || !args.activeStudy?.study_id || hydratingRef.current) return;
    const id = window.setTimeout(() => {
      void saveCurrentProject(true);
    }, 900);
    return () => window.clearTimeout(id);
  }, [snapshotSig, args.isLiveStudy, args.activeStudy?.study_id]);

  const exportPmprojFile = useCallback(
    async (studyIdOverride?: string, studyNameOverride?: string) => {
      const sid = studyIdOverride || args.activeStudy?.study_id;
      const sname = studyNameOverride || args.activeStudy?.name || sid || "study";
      if (!sid) {
        args.showToast("Open or create a Live Study first to save a .pmproj file.", "info");
        return;
      }
      setSaving(true);
      try {
        const statePayload = sid === args.activeStudy?.study_id ? buildSnapshot() : undefined;
        let outPath: string | undefined;
        if (isTauriDesktop()) {
          const picked = await saveNativeFileDialog({
            title: "Save Plantmatics Project Image (.pmproj)",
            defaultPath: `${sname.replace(/[^a-zA-Z0-9._-]+/g, "_")}.pmproj`,
            filters: [{ name: "Plantmatics Project Image", extensions: ["pmproj"] }],
          });
          if (!picked) return;
          outPath = picked;
        }
        const res = await authAndPmprojApi.exportPmproj(sid, { output_path: outPath, state: statePayload });
        if (!isTauriDesktop()) {
          const a = document.createElement("a");
          a.href = authAndPmprojApi.getPmprojDownloadUrl(sid);
          a.download = res.filename;
          document.body.appendChild(a);
          a.click();
          a.remove();
        }
        args.showToast(
          `Saved project image "${res.filename}" (${res.file_count} verified files, ${(res.archive_bytes / (1024 * 1024)).toFixed(2)} MB).`,
          "success",
        );
      } catch (err) {
        args.showToast(`Failed to export .pmproj: ${err instanceof Error ? err.message : String(err)}`, "error");
      } finally {
        setSaving(false);
      }
    },
    [args.activeStudy, buildSnapshot, args.showToast],
  );

  const importPmprojFile = useCallback(
    async (file?: File): Promise<StudySummary | null> => {
      const cur = argsRef.current;
      try {
        let pmprojPath = "";
        if (file) {
          const uploaded = await streamBrowserFilesToPaths([file], "pmproj");
          pmprojPath = uploaded[0] || "";
        } else if (isTauriDesktop()) {
          const picked = await openNativePathDialog({
            title: "Open Plantmatics Project Image (.pmproj)",
            multiple: false,
            filters: [{ name: "Plantmatics Project Image", extensions: ["pmproj"] }],
          });
          pmprojPath = picked[0] || "";
        }
        if (!pmprojPath) return null;
        if (cur.isLiveStudy && cur.activeStudy?.study_id) {
          await saveCurrentProject(true);
        }
        const res = await authAndPmprojApi.importPmproj(pmprojPath, true);
        const study = res.study as unknown as StudySummary;
        const hydrated = (res.vouchers || []) as unknown as SandboxVoucher[];
        cur.clearSandboxTutorial();
        cur.setSession((prev) => applyStudyToSession(prev, study));
        cur.setVouchers(hydrated);
        if (typeof res.has_completed_run === "boolean") cur.setHasCompletedRun(res.has_completed_run);
        applySnapshot(res.project_state, hydrated[0]?.catalogNumber || "");
        await cur.refreshProjects();
        cur.setWorkspace(res.project_state?.active_workspace || "composer");
        cur.showToast(
          `Opened project image "${study.name}" (${res.verified_files} SHA-256 verified files). Ready to run.`,
          "success",
        );
        return study;
      } catch (err) {
        cur.showToast(`Failed to open .pmproj file: ${err instanceof Error ? err.message : String(err)}`, "error");
        return null;
      }
    },
    [applySnapshot, saveCurrentProject],
  );

  return {
    saving,
    lastSavedAt,
    buildSnapshot,
    applySnapshot,
    saveCurrentProject,
    exportPmprojFile,
    importPmprojFile,
  };
}
