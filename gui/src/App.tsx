import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { apiClient } from "./api/client";
import { studyIntakeHpcApi } from "./api/studyIntakeHpcApi";
import { ActionFeedbackPopup, inferToastKind, type ToastKind, type ToastNotice } from "./components/ActionFeedbackPopup";
import type { HelpModalTabId } from "./components/ShortcutsModal";
import { normalizeErrorToStructured, type StructuredErrorInfo } from "./utils/errorCatalog";
import { AppSidebar } from "./components/AppSidebar";
import { CoachMarkOverlay } from "./components/CoachMarkOverlay";
import { ResearcherAuthGate } from "./components/ResearcherAuthGate";
import { StudioModals } from "./components/StudioModals";
import { StudioWorkspaceView, syncMorphAfterRun } from "./components/StudioWorkspaceView";
import { StartupSplashOverlay } from "./components/StartupSplashOverlay";
import { TopCommandBar } from "./components/TopCommandBar";
import { useInstallManager } from "./hooks/useInstallManager";
import { useProjectImageState } from "./hooks/useProjectImageState";
import { useSandboxTutorial } from "./hooks/useSandboxTutorial";
import { useUserAuth } from "./hooks/useUserAuth";
import { type CreateStudyPayload } from "./components/NewStudyModal";
import { applyScopeToSession, applyStudyToSession, type StudySummary, useSessionPersistence } from "./hooks/useSessionPersistence";
import { useStudyCrud } from "./hooks/useStudyCrud";
import { usePipelineRunner, useStudioHotkeys, useStudioUndoAndProjects } from "./hooks/useStudioState";
import { applyLocalVoucherMutation, buildStudioPaletteCommands } from "./utils/commands";
import { syncTauriActiveWorkGuard, toggleDesktopFullscreen } from "./utils/nativeFiles";
import type { StudyScopePayload } from "./utils/projectScope";
import type { ProjectStateSnapshot } from "./types/authAndProjectState";
import type { BauplanProfile, CommunityPlugin, EcologySessionResponse, GenomicsSessionResponse, GoalRecipe, HarvestSessionSummary, MorphSessionResponse, SandboxVoucher, SettingsTabId, TutorialSummary, TypeModalRequest, WorkspaceId } from "./types/plantmatics";
import type { CaptionMethodsBundle } from "./types/synthesis";

export function App() {
  const [session, setSession] = useSessionPersistence();
  const {
    theme, locale, sidebarCollapsed, autoAdvance, activeGenus, activeBauplanId, activeEvoMode, curator, activeStudy, lastLiveStudy,
    activeTaxonRankMode, activeGenera, activeFamily, activeSpecies, activeAutoRecruitNeighbors,
    activeGeographicScope, activeCountries, activeStatesProvinces, activeTdwgRegions, activeBbox,
  } = session;

  const [workspace, setWorkspace] = useState<WorkspaceId>("welcome_hub");
  const [modals, setModals] = useState({ settings: false, settingsTab: "appearance" as SettingsTabId, newStudy: false, history: false, shortcuts: false, helpTab: "shortcuts" as HelpModalTabId, downloads: false, palette: false });
  const [toast, setToast] = useState<ToastNotice | null>(null);
  const [sessionErrors, setSessionErrors] = useState<StructuredErrorInfo[]>([]);
  const [bugPrefillError, setBugPrefillError] = useState<StructuredErrorInfo | null>(null);
  const [backendHealthy, setBackendHealthy] = useState(false);
  const [harvesterSession, setHarvesterSession] = useState<HarvestSessionSummary | null>(null);
  const [morphSession, setMorphSession] = useState<MorphSessionResponse | null>(null);
  const [ecologySession, setEcologySession] = useState<EcologySessionResponse | null>(null);
  const [genomicsSession, setGenomicsSession] = useState<GenomicsSessionResponse | null>(null);
  const [taxonColorOverrides, setTaxonColorOverrides] = useState<Record<string, string>>({});
  const [syncedCaptionBundle, setSyncedCaptionBundle] = useState<CaptionMethodsBundle | null>(null);

  const [bauplans, setBauplans] = useState<BauplanProfile[]>([]);
  const [recipes, setRecipes] = useState<GoalRecipe[]>([]);
  const [tutorials, setTutorials] = useState<TutorialSummary[]>([]);
  const [hubPlugins, setHubPlugins] = useState<CommunityPlugin[]>([]);
  const [modalities, setModalities] = useState<string[]>(["harvest", "vision", "morphometrics", "ecology", "genomics", "synthesis"]);
  const [customAlpha, setCustomAlpha] = useState("");
  const [benchCsv, setBenchCsv] = useState("");
  const [computeRev, setComputeRev] = useState(0);
  const [typeDesigRev, setTypeDesigRev] = useState(0);
  const [typeModalReq, setTypeModalReq] = useState<TypeModalRequest | null>(null);

  const [vouchers, setVouchers] = useState<SandboxVoucher[]>([]);
  const [selectedCatalog, setSelectedCatalog] = useState("");
  const [verifiedCatalogs, setVerifiedCatalogs] = useState<string[]>([]);

  const showToast = useCallback((msg: string, undoableOrKind: boolean | ToastKind = false) => {
    const undoable = typeof undoableOrKind === "boolean" ? undoableOrKind : false;
    const kind: ToastKind = typeof undoableOrKind === "string" ? undoableOrKind : inferToastKind(msg);
    if (kind === "error") {
      const errInfo = normalizeErrorToStructured(msg);
      setSessionErrors((prev) => [errInfo, ...prev].slice(0, 50));
      setToast({ msg: errInfo.detail, kind: "error", error: errInfo });
      return;
    }
    setToast({ msg, kind, undoable });
  }, []);
  const openHelpAt = useCallback((helpTab: HelpModalTabId = "shortcuts", prefill: StructuredErrorInfo | null = null) => {
    setBugPrefillError(prefill);
    setModals((m) => ({ ...m, shortcuts: true, helpTab }));
  }, []);
  const install = useInstallManager(showToast);
  const { refreshInstallStatus, startDownloadAsset } = install;
  const studio = useStudioUndoAndProjects(showToast);
  const { refreshProjects, refreshHistory, popUndo } = studio;
  const runner = usePipelineRunner(showToast);

  useEffect(() => {
    if (!toast || toast.kind === "error") return;
    const t = window.setTimeout(() => setToast(null), toast.undoable ? 5500 : 4500);
    return () => window.clearTimeout(t);
  }, [toast]);
  useEffect(() => {
    document.documentElement.setAttribute("data-theme", theme);
    const t = (window as unknown as { __TAURI_INTERNALS__?: { invoke?: (c: string, a?: Record<string, unknown>) => Promise<unknown> } }).__TAURI_INTERNALS__;
    void t?.invoke?.("set_window_theme", { theme }).catch(() => {});
  }, [theme]);
  useEffect(() => { document.documentElement.lang = locale; }, [locale]);
  useEffect(() => {
    const busyWork = runner.pipelineProgress.active || install.downloads.some((d) => d.status === "downloading" || d.status === "verifying");
    syncTauriActiveWorkGuard(busyWork);
  }, [runner.pipelineProgress.active, install.downloads]);
  const handleToggleFullscreen = useCallback(() => { void toggleDesktopFullscreen(); }, []);
  const handleUndoLast = useCallback(() => popUndo(setVouchers, curator.curatorName, curator.curatorOrcid), [popUndo, curator.curatorName, curator.curatorOrcid]);

  const clearModalitySessions = useCallback(() => {
    setHarvesterSession(null); setMorphSession(null); setEcologySession(null); setGenomicsSession(null);
  }, []);
  const sandbox = useSandboxTutorial({
    clearModalitySessions, setSession, setVouchers, setSelectedCatalog, setWorkspace,
    onOpenInstallWizard: () => install.setWizardOpen(true), showToast,
  });
  const isSandboxStudy = Boolean(activeStudy?.is_sandbox || (sandbox.activeTutorial && !sandbox.activeTutorial.is_screen_tour));
  const isLiveStudy = Boolean(activeStudy && !isSandboxStudy);
  const projectImg = useProjectImageState({
    activeStudy, isLiveStudy, workspace, modalities, customAlpha, benchCsv, selectedCatalog, verifiedCatalogs,
    taxonColorOverrides, syncedCaptionBundle, harvesterSession, morphSession, ecologySession, genomicsSession,
    setWorkspace, setModalities, setCustomAlpha, setBenchCsv, setSelectedCatalog, setVerifiedCatalogs,
    setTaxonColorOverrides, setSyncedCaptionBundle, setHarvesterSession, setMorphSession, setEcologySession,
    setGenomicsSession, setSession, setVouchers, setHasCompletedRun: sandbox.setHasCompletedRun,
    clearSandboxTutorial: () => sandbox.setActiveTutorial(null), refreshProjects, showToast,
  });

  useStudioHotkeys({
    onTogglePalette: useCallback(() => setModals((m) => ({ ...m, palette: !m.palette })), []),
    onToggleSidebar: useCallback(() => setSession((p) => ({ ...p, sidebarCollapsed: !p.sidebarCollapsed })), [setSession]),
    onUndo: useCallback(() => void handleUndoLast(), [handleUndoLast]),
    onSaveProject: useCallback(() => { void projectImg.saveCurrentProject(false); }, [projectImg.saveCurrentProject]),
    onToggleShortcuts: useCallback(() => setModals((m) => ({ ...m, shortcuts: !m.shortcuts })), []),
    onToggleFullscreen: handleToggleFullscreen,
  });

  const resetWorkspaceForUserSwitch = useCallback(() => {
    sandbox.setActiveTutorial(null);
    sandbox.setHasCompletedRun(false);
    clearModalitySessions();
    projectImg.applySnapshot(null, "");
    setVouchers([]);
    studio.setRecentStudies([]);
    setSession((p) => ({ ...p, activeStudy: null, lastLiveStudy: null }));
    setWorkspace("welcome_hub");
  }, [sandbox.setActiveTutorial, sandbox.setHasCompletedRun, clearModalitySessions, projectImg.applySnapshot, studio.setRecentStudies, setSession]);

  const userAuth = useUserAuth({
    setSession,
    onResetWorkspaceForSwitch: resetWorkspaceForUserSwitch,
    onAuthenticatedReady: async () => { await Promise.allSettled([refreshProjects(), refreshHistory(), refreshInstallStatus(false)]); },
    showToast,
  });

  const hydrateLiveStudy = useCallback(async (studyId: string) => {
    const res = await apiClient.activateProject(studyId);
    const hydrated = (res.vouchers || []) as unknown as SandboxVoucher[];
    setVouchers(hydrated);
    projectImg.applySnapshot((res.project_state as Partial<ProjectStateSnapshot> | null) || null, hydrated[0]?.catalogNumber || "");
    if (typeof res.has_completed_run === "boolean") sandbox.setHasCompletedRun(res.has_completed_run);
    return res;
  }, [projectImg.applySnapshot, sandbox.setHasCompletedRun]);
  const studyCrud = useStudyCrud({ activeStudy, curator, setSession, refreshProjects, hydrateLiveStudy, clearModalitySessions, setVouchers, showToast });

  const mountedRef = useRef(true);
  useEffect(() => { mountedRef.current = true; return () => { mountedRef.current = false; }; }, []);

  const hydrateFullStudio = useCallback(async (isCancelled?: () => boolean) => {
    const stale = () => Boolean(isCancelled?.()) || !mountedRef.current;
    await apiClient.syncNativeBackendConfig();
    await apiClient.health();
    if (stale()) return;
    const authSt = await userAuth.refreshAuthStatus().catch(() => null);
    if (stale()) return;
    const canReadUserScope = !authSt || !authSt.has_users || authSt.authenticated;
    const [bpRes, rcRes, tuRes, hbRes] = await Promise.allSettled([
      apiClient.listBauplans(), apiClient.listRecipes(), apiClient.listTutorials(), apiClient.listPluginHub(),
      refreshInstallStatus(true),
      ...(canReadUserScope ? [refreshProjects(), refreshHistory()] : []),
    ]);
    if (stale()) return;
    if (bpRes.status === "fulfilled") setBauplans(bpRes.value.bauplans || []);
    if (rcRes.status === "fulfilled") setRecipes(rcRes.value.recipes || []);
    if (tuRes.status === "fulfilled") setTutorials(tuRes.value.tutorials || []);
    if (hbRes.status === "fulfilled") setHubPlugins(hbRes.value.plugins || []);
    setBackendHealthy(true);
    if (canReadUserScope && activeStudy?.study_id && !activeStudy.is_sandbox) {
      try { await hydrateLiveStudy(activeStudy.study_id); } catch { if (!stale()) setSession((p) => ({ ...p, activeStudy: null })); }
    }
  }, [userAuth.refreshAuthStatus, refreshInstallStatus, refreshProjects, refreshHistory, hydrateLiveStudy]);

  useEffect(() => {
    if (backendHealthy) return;
    let attempts = 0;
    let timer = 0;
    let cancelled = false;
    const probe = () => {
      if (cancelled || !mountedRef.current) return;
      void hydrateFullStudio(() => cancelled).catch(() => {
        if (cancelled || !mountedRef.current) return;
        attempts += 1;
        timer = window.setTimeout(probe, attempts < 15 ? 800 : 2500);
      });
    };
    probe();
    return () => { cancelled = true; window.clearTimeout(timer); };
  }, [backendHealthy, hydrateFullStudio]);

  useEffect(() => {
    if (!backendHealthy || (tutorials.length > 0 && recipes.length > 0)) return;
    let cancelled = false;
    void Promise.allSettled([apiClient.listTutorials(), apiClient.listRecipes()]).then(([tuRes, rcRes]) => {
      if (cancelled || !mountedRef.current) return;
      if (tuRes.status === "fulfilled" && tuRes.value.tutorials?.length) setTutorials(tuRes.value.tutorials);
      if (rcRes.status === "fulfilled" && rcRes.value.recipes?.length) setRecipes(rcRes.value.recipes);
    });
    return () => { cancelled = true; };
  }, [backendHealthy, tutorials.length, recipes.length]);

  const openSettingsAt = useCallback((settingsTab: SettingsTabId) => {
    setModals((m) => (m.settings && m.settingsTab === settingsTab ? m : { ...m, settings: true, settingsTab }));
  }, []);
  const closeTutorialModals = useCallback(() => {
    setModals((m) => (m.settings ? { ...m, settings: false } : m));
  }, []);

  const { startTutorial, startScreenTour, navigateCoach } = sandbox;
  useEffect(() => {
    if (sandbox.activeTutorial?.is_screen_tour && sandbox.activeTutorial.coach_marks[0]?.workspace !== workspace) sandbox.setActiveTutorial(null);
  }, [workspace, sandbox.activeTutorial, sandbox.setActiveTutorial]);

  const handleCreateStudy = useCallback(
    async (payload: CreateStudyPayload): Promise<StudySummary> => {
      try {
        const { byo_table, ...createBody } = payload;
        const created = (await apiClient.createProject(createBody)) as unknown as StudySummary;
        if (byo_table) {
          await studyIntakeHpcApi.importVoucherTable(created.study_id, {
            filename: byo_table.filename, column_mapping: byo_table.column_mapping, content_text: byo_table.content_text, content_base64: byo_table.content_base64, file_path: byo_table.file_path, image_folder: byo_table.image_folder, filter_to_study_scope: byo_table.filter_to_study_scope, curator_name: payload.determiner_name || curator.curatorName, curator_orcid: payload.determiner_orcid || curator.curatorOrcid,
          });
        }
        sandbox.setActiveTutorial(null);
        setSession((p) => applyStudyToSession(p, created));
        await hydrateLiveStudy(created.study_id).catch(() => setVouchers([]));
        await refreshProjects();
        setWorkspace(payload.intake_mode === "online" ? "voucher_harvester" : "composer");
        showToast(`Created study "${created.name}" (${created.target_genus}).`, "success");
        return created;
      } catch (err) {
        showToast(`Failed to create study: ${err instanceof Error ? err.message : String(err)}`, "error");
        throw err;
      }
    },
    [setSession, hydrateLiveStudy, refreshProjects, showToast, curator],
  );

  const handleUpdateProjectScope = useCallback(
    async (scope: StudyScopePayload, bauplanId?: string, evoMode?: string) => {
      let updatedStudy: StudySummary | null = null;
      if (activeStudy?.study_id && !isSandboxStudy) {
        updatedStudy = (await apiClient.updateProjectScope(activeStudy.study_id, {
          ...scope,
          ...(bauplanId ? { bauplan_id: bauplanId } : {}),
          ...(evoMode ? { evolutionary_mode: evoMode } : {}),
        })) as unknown as StudySummary;
        await refreshProjects();
      }
      setSession((p) => applyScopeToSession(p, scope, bauplanId, evoMode, updatedStudy));
      if (updatedStudy) showToast(`Updated study scope for "${updatedStudy.name}".`, "success");
    },
    [activeStudy, sandbox.activeTutorial, refreshProjects, setSession, showToast],
  );

  const handleSelectStudy = useCallback(
    (study: StudySummary) => {
      void (async () => {
        if (isLiveStudy && activeStudy?.study_id && activeStudy.study_id !== study.study_id) {
          await projectImg.saveCurrentProject(true);
        }
        sandbox.setActiveTutorial(null);
        setSession((p) => applyStudyToSession(p, study));
        try {
          const res = await hydrateLiveStudy(study.study_id);
          const savedWs = (res.project_state as Partial<ProjectStateSnapshot> | null)?.active_workspace;
          setWorkspace(savedWs && savedWs !== "welcome_hub" ? savedWs : "composer");
          showToast(`Opened "${study.name}" (${res.voucher_count} vouchers — settings & workflow restored).`, "success");
        } catch (err) {
          setVouchers([]);
          setWorkspace("composer");
          showToast(`Opened study "${study.name}", but failed to load vouchers: ${err instanceof Error ? err.message : String(err)}`, "error");
        }
      })();
    },
    [isLiveStudy, activeStudy?.study_id, projectImg.saveCurrentProject, sandbox.setActiveTutorial, setSession, hydrateLiveStudy, showToast],
  );

  const handleCuratorialAction = useCallback(
    async (payload: { catalogNumber: string; action_type: string; previous_value?: unknown; new_value: unknown; rationale: string }) => {
      try {
        const prevVoucher = vouchers.find((v) => v.catalogNumber === payload.catalogNumber);
        const rec = await apiClient.recordCuratorialAction({ ...payload, curator_name: curator.curatorName || "Curator", curator_orcid: curator.curatorOrcid });
        const aid = typeof rec.action_id === "number" ? rec.action_id : undefined;
        if (prevVoucher) studio.pushUndoSnapshot(prevVoucher, payload.action_type.replace(/_/g, " ").toLowerCase(), aid);
        setVerifiedCatalogs((prev) => (prev.includes(payload.catalogNumber) ? prev : [...prev, payload.catalogNumber]));
        setVouchers((prev) => applyLocalVoucherMutation(prev, payload.catalogNumber, payload.action_type, payload.new_value));
        await refreshHistory();
        showToast(`Saved ${payload.action_type.replace(/_/g, " ").toLowerCase()} for ${payload.catalogNumber}.`, true);
      } catch (err) { showToast(`Failed to save curatorial action: ${err instanceof Error ? err.message : String(err)}`, "error"); }
    },
    [vouchers, studio, curator, refreshHistory, showToast],
  );

  const paletteCommands = useMemo(
    () =>
      buildStudioPaletteCommands({
        setWorkspace, openSettingsAt, startTutorial,
        startScreenTour: () => void startScreenTour(workspace),
        openDownloads: () => setModals((m) => ({ ...m, downloads: true })),
        openInstallWizard: () => install.setWizardOpen(true),
        openNewStudy: () => setModals((m) => ({ ...m, newStudy: true })),
        saveProject: isLiveStudy ? () => { void projectImg.saveCurrentProject(false); } : undefined,
        exportPmproj: isLiveStudy ? () => { void projectImg.exportPmprojFile(); } : undefined,
        importPmproj: () => { void projectImg.importPmprojFile(); },
        lockSwitchUser: () => { void userAuth.lockOrSwitchResearcher(async () => { await projectImg.saveCurrentProject(true); }); },
        openShortcuts: () => setModals((m) => ({ ...m, shortcuts: true })), openLegalNotices: () => openHelpAt("licenses"),
        openHistory: () => setModals((m) => ({ ...m, history: true })),
        toggleSidebar: () => setSession((p) => ({ ...p, sidebarCollapsed: !p.sidebarCollapsed })),
        undoLast: () => void handleUndoLast(),
      }),
    [openSettingsAt, openHelpAt, startTutorial, startScreenTour, workspace, install.setWizardOpen, setSession, handleUndoLast, isLiveStudy, projectImg.saveCurrentProject, projectImg.exportPmprojFile, projectImg.importPmprojFile, userAuth.lockOrSwitchResearcher],
  );

  const misidCount = useMemo(() => vouchers.filter((v) => v.triage_status === "Likely_Misidentification" || v.triage_status === "Suspected_Misidentification").length, [vouchers]);

  return (
    <div className={`app-frame ${sidebarCollapsed ? "sidebar-collapsed" : ""}`}>
      <AppSidebar
        workspace={workspace} locale={locale} activeGenus={activeGenus} activeBauplan={activeBauplanId}
        activeStudyName={activeStudy?.name} misidCount={misidCount} sessionErrorCount={sessionErrors.length}
        labReadiness={{ harvest: Boolean(harvesterSession), morph: Boolean(morphSession), eco: Boolean(ecologySession), geno: Boolean(genomicsSession) }}
        downloads={install.downloads} collapsed={sidebarCollapsed}
        onToggleCollapse={() => setSession((p) => ({ ...p, sidebarCollapsed: !p.sidebarCollapsed }))}
        onSelectWorkspace={setWorkspace} onOpenDownloads={() => setModals((m) => ({ ...m, downloads: true }))}
        onOpenSettings={() => openSettingsAt("appearance")} onOpenShortcuts={() => openHelpAt(sessionErrors.length > 0 ? "errors" : "shortcuts")}
      />

      <div className="app-main-col">
        <TopCommandBar
          workspace={workspace} locale={locale} activeGenus={activeGenus} activeBauplan={activeBauplanId}
          isLiveStudy={isLiveStudy} isSandboxStudy={isSandboxStudy} sandboxTitle={sandbox.activeTutorial?.title}
          activeStudyId={activeStudy?.study_id} activeStudyName={activeStudy?.name} lastLiveStudy={lastLiveStudy} recentStudies={studio.recentStudies}
          backendHealthy={backendHealthy} acceleratorBadge={install.installStatus?.gpu_runtime?.accelerator_badge} gpuAccelerated={Boolean(install.installStatus?.gpu_runtime?.gpu_enabled)}
          updateAvailable={Boolean(install.updateStatus?.update_available)} updateStatus={install.updateStatus} downloads={install.downloads}
          pipelineProgress={runner.pipelineProgress} activeUser={userAuth.activeUser} hasUsers={Boolean(userAuth.authStatus?.has_users)}
          savingProject={projectImg.saving} lastSavedAt={projectImg.lastSavedAt} onSelectStudy={handleSelectStudy}
          onResetSandbox={() => void sandbox.resetSandboxTutorial()} onExitSandbox={() => void sandbox.exitSandboxTutorial()}
          onOpenNewStudy={() => setModals((m) => ({ ...m, newStudy: true }))}
          onSaveProject={() => projectImg.saveCurrentProject(false)}
          onExportPmproj={() => projectImg.exportPmprojFile()}
          onImportPmproj={(f) => projectImg.importPmprojFile(f)}
          onImportRocrate={async (f) => { const st = await studyCrud.importRocrateFile(f); if (st) setWorkspace("specimen_bench_3col"); }}
          onOpenAuthGate={userAuth.openAuthGate}
          onLockSwitchUser={() => userAuth.lockOrSwitchResearcher(async () => { await projectImg.saveCurrentProject(true); })}
          onOpenProfileSettings={() => openSettingsAt("curator")}
          onStartScreenTour={() => void startScreenTour(workspace)}
          onOpenPalette={() => setModals((m) => ({ ...m, palette: true }))}
          onOpenDownloads={() => setModals((m) => ({ ...m, downloads: true }))} onOpenSettings={() => openSettingsAt("appearance")} onOpenComputeSettings={() => openSettingsAt("compute")} onOpenUpdates={() => openSettingsAt("updates")}
        />

        <CoachMarkOverlay
          tutorial={sandbox.activeTutorial} stepIndex={sandbox.coachIdx} completed={sandbox.tutorialCompleted}
          hasCompletedRun={sandbox.hasCompletedRun} locale={locale}
          liveSignals={{
            harvesterSession: Boolean(harvesterSession), morphSession: Boolean(morphSession),
            ecologySession: Boolean(ecologySession), genomicsSession: Boolean(genomicsSession),
            hasCompletedRun: sandbox.hasCompletedRun,
            hasCalibratedVoucher: vouchers.some((v) => Boolean(v.pixels_per_mm && v.pixels_per_mm > 0)),
            hasVerifiedVoucher: verifiedCatalogs.length > 0,
          }}
          onPrev={() => navigateCoach(sandbox.coachIdx - 1)} onNext={() => navigateCoach(sandbox.coachIdx + 1)}
          onJumpToStep={navigateCoach}
          onOpenSettingsTab={openSettingsAt}
          onCloseModals={closeTutorialModals}
          onFinish={() => {
            if (!sandbox.activeTutorial) return;
            sandbox.setTutorialCompleted(true);
            if (!sandbox.activeTutorial.is_screen_tour) {
              sandbox.setCompletedTutorials((p) => (p.includes(sandbox.activeTutorial!.tutorial_id) ? p : [...p, sandbox.activeTutorial!.tutorial_id]));
            }
          }}
          onDismiss={() => sandbox.setActiveTutorial(null)}
        />

        <StudioWorkspaceView
          workspace={workspace} locale={locale} activeStudy={activeStudy} isLiveStudy={isLiveStudy} isSandboxStudy={isSandboxStudy}
          activeTaxonRankMode={activeTaxonRankMode} activeGenus={activeGenus} activeGenera={activeGenera} activeFamily={activeFamily}
          activeSpecies={activeSpecies} activeAutoRecruitNeighbors={activeAutoRecruitNeighbors} activeGeographicScope={activeGeographicScope}
          activeCountries={activeCountries} activeStatesProvinces={activeStatesProvinces} activeTdwgRegions={activeTdwgRegions}
          activeBbox={activeBbox} activeBauplanId={activeBauplanId} activeEvoMode={activeEvoMode} curator={curator} autoAdvance={autoAdvance}
          tutorials={tutorials} recipes={recipes} completedTutorials={sandbox.completedTutorials} recentStudies={studio.recentStudies}
          installStatus={install.installStatus} downloads={install.downloads} hubPlugins={hubPlugins} modalities={modalities}
          customAlpha={customAlpha} benchCsv={benchCsv} computeRev={computeRev} typeDesigRev={typeDesigRev} vouchers={vouchers}
          misidCount={misidCount} selectedCatalog={selectedCatalog} verifiedCatalogs={verifiedCatalogs}
          taxonColorOverrides={taxonColorOverrides} syncedCaptionBundle={syncedCaptionBundle}
          harvesterSession={harvesterSession} morphSession={morphSession} ecologySession={ecologySession} genomicsSession={genomicsSession}
          pipelineProgress={runner.pipelineProgress} setWorkspace={setWorkspace} setModalities={setModalities} setBenchCsv={setBenchCsv}
          setSelectedCatalog={setSelectedCatalog} setTaxonColorOverrides={setTaxonColorOverrides} setSyncedCaptionBundle={setSyncedCaptionBundle}
          setHarvesterSession={setHarvesterSession} setMorphSession={setMorphSession} setEcologySession={setEcologySession}
          setGenomicsSession={setGenomicsSession} setTypeModalReq={setTypeModalReq}
          onChangeActiveBauplan={(bid) => setSession((p) => ({ ...p, activeBauplanId: bid }))}
          onToggleAutoAdvance={() => setSession((p) => ({ ...p, autoAdvance: !p.autoAdvance }))}
          onOpenNewStudy={() => setModals((m) => ({ ...m, newStudy: true }))}
          onOpenInstallWizard={() => install.setWizardOpen(true)}
          onOpenDownloads={() => setModals((m) => ({ ...m, downloads: true }))}
          onOpenHistory={() => setModals((m) => ({ ...m, history: true }))}
          onOpenSettingsAt={openSettingsAt} onSelectStudy={handleSelectStudy}
          onRevealFolder={(dir) => void studyCrud.revealFolder(dir)} onRenameStudy={studyCrud.renameStudy}
          onDuplicateStudy={studyCrud.duplicateStudy} onDeleteStudy={studyCrud.deleteStudy}
          onExportPmproj={(sid, name) => projectImg.exportPmprojFile(sid, name)}
          onImportPmproj={(f) => projectImg.importPmprojFile(f)}
          onImportRocrate={async (f) => { const st = await studyCrud.importRocrateFile(f); if (st) setWorkspace("specimen_bench_3col"); }}
          onStartTutorial={startTutorial} onUpdateProjectScope={handleUpdateProjectScope}
          onHydrateLiveStudy={hydrateLiveStudy} onRefreshProjects={refreshProjects}
          onMarkRunCompleted={sandbox.markRunCompleted}
          onLaunchJob={(overrides, dryRun) =>
            runner.launchJob({
              modalities, activeGenus, activeFamily, activeSpecies, autoRecruitNeighbors: activeAutoRecruitNeighbors,
              geographicScope: activeGeographicScope, countries: activeCountries, statesProvinces: activeStatesProvinces,
              tdwgRegions: activeTdwgRegions, bbox: activeBbox, activeBauplanId, activeEvoMode, benchCsv, overrides, dryRun,
              studyId: activeStudy?.study_id,
              onCompleted: () => {
                if (activeStudy?.study_id) {
                  void hydrateLiveStudy(activeStudy.study_id);
                  if (!dryRun) { syncMorphAfterRun(activeGenus, activeBauplanId, setMorphSession); sandbox.markRunCompleted(); }
                  void refreshProjects();
                }
              },
            })
          }
          onCancelJob={runner.cancelActiveJob} onPrintSlip={studyCrud.printSlip} onCuratorialAction={handleCuratorialAction}
          onDownloadAsset={startDownloadAsset} showToast={showToast}
        />
      </div>

      <StudioModals
        open={{ ...modals, wizard: install.wizardOpen && !userAuth.showAuthGate }} session={session} setSession={setSession}
        activeUser={userAuth.activeUser} onUpdateUserProfile={userAuth.updateActiveUserProfile}
        onAccountDeleted={async () => { setModals((m) => ({ ...m, settings: false })); await userAuth.handleAccountDeleted(); }}
        bauplans={bauplans} vouchers={vouchers}
        typeModalRequest={typeModalReq} onCloseTypeModal={() => setTypeModalReq(null)} onInspectVoucher={(cat) => { setSelectedCatalog(cat); setWorkspace("specimen_bench_3col"); }}
        onTypeDesignationSaved={() => { setTypeDesigRev((r) => r + 1); if (isLiveStudy && activeStudy?.study_id) void hydrateLiveStudy(activeStudy.study_id); void refreshHistory(); }}
        modalities={modalities} activeWorkspace={workspace} sessionErrors={sessionErrors} bugPrefillError={bugPrefillError}
        onClearSessionErrors={() => setSessionErrors([])} customAlpha={customAlpha} benchCsv={benchCsv} updateStatus={install.updateStatus}
        installStatus={install.installStatus} downloads={install.downloads} pipelineProgress={runner.pipelineProgress}
        auditEntries={studio.auditEntries} canUndo={studio.undoStack.length > 0} paletteCommands={paletteCommands}
        close={(k) => (k === "wizard" ? install.setWizardOpen(false) : setModals((m) => ({ ...m, [k]: false })))}
        onOpenWizard={() => install.setWizardOpen(true)} onChangeCustomAlpha={setCustomAlpha} onChangeBenchCsv={setBenchCsv}
        onUpdateStatusChange={install.setUpdateStatus} onConnectionTested={setBackendHealthy} onCreateStudy={handleCreateStudy} onUpdateProjectScope={handleUpdateProjectScope}
        onUndoLast={() => void handleUndoLast()} onStartDownload={startDownloadAsset} onPauseDownload={install.pauseDownloadAsset} onToggleAssetEnabled={install.toggleAssetEnabled}
        onPauseJob={runner.pauseActiveJob} onResumeJob={runner.resumeActiveJob} onComputeSaved={() => { setComputeRev((c) => c + 1); void refreshInstallStatus(false); }}
        onStartInstallBatch={install.startInstallBatch} onPauseAllDownloads={install.pauseAllDownloads} onFinishInstallWizard={install.finishInstallWizard} onToast={showToast}
      />
      <ResearcherAuthGate
        open={backendHealthy && userAuth.showAuthGate}
        authStatus={userAuth.authStatus}
        mustAuthenticate={userAuth.mustAuthenticate}
        onLogin={userAuth.loginResearcher}
        onRegister={userAuth.registerResearcher}
        onSkipFirstRun={userAuth.skipFirstRunProfile}
        onClose={userAuth.closeAuthGate}
      />
      <StartupSplashOverlay backendHealthy={backendHealthy} onRetry={() => void hydrateFullStudio().catch(() => setBackendHealthy(false))} />
      <ActionFeedbackPopup toast={toast} canUndo={studio.undoStack.length > 0} onUndo={() => void handleUndoLast()} onReportBug={(err) => openHelpAt("bug", err)} onDismiss={() => setToast(null)} />
    </div>
  );
}
