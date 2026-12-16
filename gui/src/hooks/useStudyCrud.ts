import { useCallback } from "react";
import { apiClient } from "../api/client";
import { studioRuntimeApi } from "../api/studioRuntimeApi";
import type { PersistedSession, StudySummary } from "./useSessionPersistence";
import { applyStudyToSession } from "./useSessionPersistence";
import type { ToastKind } from "../components/ActionFeedbackPopup";
import type { CuratorProfile, SandboxVoucher } from "../types/plantmatics";
import { openNativePathDialog, streamBrowserFilesToPaths } from "../utils/nativeFiles";

interface UseStudyCrudArgs {
  activeStudy: StudySummary | null;
  curator: CuratorProfile;
  setSession: React.Dispatch<React.SetStateAction<PersistedSession>>;
  refreshProjects: () => Promise<void>;
  hydrateLiveStudy: (studyId: string) => Promise<unknown>;
  clearModalitySessions: () => void;
  setVouchers: React.Dispatch<React.SetStateAction<SandboxVoucher[]>>;
  showToast: (msg: string, kind?: ToastKind) => void;
}

export function useStudyCrud(args: UseStudyCrudArgs) {
  const { activeStudy, curator, setSession, refreshProjects, hydrateLiveStudy, clearModalitySessions, setVouchers, showToast } = args;
  const activeStudyId = activeStudy?.study_id;

  const renameStudy = useCallback(async (studyId: string, newName: string) => {
    try {
      const updated = (await studioRuntimeApi.renameProject(studyId, newName)) as unknown as StudySummary;
      await refreshProjects();
      if (activeStudyId === studyId) {
        setSession((p) => ({ ...p, activeStudy: updated, lastLiveStudy: updated }));
      }
      showToast(`Renamed study to "${updated.name}".`, "success");
    } catch (err) {
      showToast(`Failed to rename study: ${err instanceof Error ? err.message : String(err)}`, "error");
    }
  }, [activeStudyId, refreshProjects, setSession, showToast]);

  const duplicateStudy = useCallback(async (studyId: string) => {
    try {
      const dup = (await studioRuntimeApi.duplicateProject(studyId)) as unknown as StudySummary;
      await refreshProjects();
      showToast(`Duplicated study as "${dup.name}".`, "success");
    } catch (err) {
      showToast(`Failed to duplicate study: ${err instanceof Error ? err.message : String(err)}`, "error");
    }
  }, [refreshProjects, showToast]);

  const deleteStudy = useCallback(async (studyId: string) => {
    try {
      await studioRuntimeApi.deleteProject(studyId);
      await refreshProjects();
      if (activeStudyId === studyId) {
        clearModalitySessions();
        setVouchers([]);
        setSession((p) => ({
          ...p,
          activeStudy: null,
          lastLiveStudy: p.lastLiveStudy?.study_id === studyId ? null : p.lastLiveStudy,
        }));
      }
      showToast("Deleted study workspace.", "success");
    } catch (err) {
      showToast(`Failed to delete study: ${err instanceof Error ? err.message : String(err)}`, "error");
    }
  }, [activeStudyId, clearModalitySessions, refreshProjects, setSession, setVouchers, showToast]);

  const importRocrateFile = useCallback(async (fileOrPath?: File | string) => {
    try {
      let bundlePath = typeof fileOrPath === "string" ? fileOrPath : "";
      if (!bundlePath && fileOrPath instanceof File) {
        const paths = await streamBrowserFilesToPaths([fileOrPath], "rocrate");
        bundlePath = paths[0] || "";
      }
      if (!bundlePath) {
        const picked = await openNativePathDialog({
          title: "Import .plantmatics RO-Crate Archive",
          multiple: false,
          filters: [{ name: "Plantmatics RO-Crate", extensions: ["plantmatics", "zip"] }],
        });
        bundlePath = picked[0] || "";
      }
      if (!bundlePath) return null;
      const res = (await studioRuntimeApi.importRocrateProject(bundlePath)) as { study?: StudySummary; voucher_count?: number };
      const st = res.study;
      if (st) {
        clearModalitySessions();
        setSession((p) => applyStudyToSession(p, st));
        await hydrateLiveStudy(st.study_id);
        await refreshProjects();
        showToast(`Imported RO-Crate study "${st.name}" (${res.voucher_count ?? 0} vouchers, SHA-256 verified).`, "success");
        return st;
      }
      return null;
    } catch (err) {
      showToast(`Failed to import .plantmatics archive: ${err instanceof Error ? err.message : String(err)}`, "error");
      return null;
    }
  }, [clearModalitySessions, hydrateLiveStudy, refreshProjects, setSession, showToast]);

  const revealFolder = useCallback(async (targetPath: string) => {
    try {
      const res = await apiClient.revealPath(targetPath);
      showToast(`Exports folder ready: ${res.path}`, "success");
    } catch (err) {
      showToast(`Failed to open exports folder: ${err instanceof Error ? err.message : String(err)}`, "error");
    }
  }, [showToast]);

  const printSlip = useCallback(async (voucher: SandboxVoucher) => {
    try {
      const baseDir = activeStudy?.exports_dir || "";
      const res = await apiClient.exportAnnotationSlips({
        entries: [{ catalogNumber: voucher.catalogNumber, species_standardized: voucher.species_standardized, type_status_badge: voucher.designated_type_status || "", determiner: curator.curatorName, orcid: curator.curatorOrcid, institutionCode: voucher.institutionCode }],
        output_png_path: baseDir ? `${baseDir}/${voucher.catalogNumber}_annotation_slip.png` : `${voucher.catalogNumber}_annotation_slip.png`,
        ...(curator.herbariumHeader || activeStudy?.herbarium_header ? { herbarium_header: curator.herbariumHeader || activeStudy?.herbarium_header } : {}),
      });
      showToast(`Exported 300-DPI annotation slip (${String(res.png_path || baseDir)}).`, "success");
    } catch (err) {
      showToast(`Failed to export annotation slip: ${err instanceof Error ? err.message : String(err)}`, "error");
    }
  }, [activeStudy, curator, showToast]);

  return { renameStudy, duplicateStudy, deleteStudy, importRocrateFile, revealFolder, printSlip };
}
