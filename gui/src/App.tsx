import { lazy, Suspense, useCallback, useEffect, useMemo, useState } from "react";
import { apiClient } from "./api/client";
import { studyIntakeHpcApi } from "./api/studyIntakeHpcApi";
import { ActionFeedbackPopup, inferToastKind, type ToastKind, type ToastNotice } from "./components/ActionFeedbackPopup";
import type { HelpModalTabId } from "./components/ShortcutsModal";
import { normalizeErrorToStructured, type StructuredErrorInfo } from "./utils/errorCatalog";
import { AppSidebar } from "./components/AppSidebar";
import { CoachMarkOverlay } from "./components/CoachMarkOverlay";
import { StudioModals } from "./components/StudioModals";
import { StartupSplashOverlay } from "./components/StartupSplashOverlay";
import { TopCommandBar } from "./components/TopCommandBar";
import { useInstallManager } from "./hooks/useInstallManager";
import { type CreateStudyPayload } from "./components/NewStudyModal";
import { applyScopeToSession, applyStudyToSession, type StudySummary, useSessionPersistence } from "./hooks/useSessionPersistence";
import { useStudyCrud } from "./hooks/useStudyCrud";
import { usePipelineRunner, useStudioHotkeys, useStudioUndoAndProjects } from "./hooks/useStudioState";
import { applyLocalVoucherMutation, buildStudioPaletteCommands } from "./utils/commands";
import { getDesktopWindowState, syncTauriActiveWorkGuard, toggleDesktopFullscreen } from "./utils/nativeFiles";
import type { StudyScopePayload } from "./utils/projectScope";
import type { BauplanProfile, CommunityPlugin, EcologySessionResponse, GenomicsSessionResponse, GoalRecipe, HarvestSessionSummary, MorphSessionResponse, SandboxVoucher, SettingsTabId, TutorialCohort, TutorialSummary, TypeModalRequest, WorkspaceId } from "./types/plantmatics";
import type { CaptionMethodsBundle } from "./types/synthesis";
import { WelcomeHub } from "./workspaces/WelcomeHub";

const AnalysisComposer = lazy(() => import("./workspaces/AnalysisComposer").then((m) => ({ default: m.AnalysisComposer })));
const EcologyStudioWorkspace = lazy(() => import("./workspaces/EcologyStudioWorkspace").then((m) => ({ default: m.EcologyStudioWorkspace })));
const GenomicsStudioWorkspace = lazy(() => import("./workspaces/GenomicsStudioWorkspace").then((m) => ({ default: m.GenomicsStudioWorkspace })));
const MorphometricsStudioWorkspace = lazy(() => import("./workspaces/MorphometricsStudioWorkspace").then((m) => ({ default: m.MorphometricsStudioWorkspace })));
const PublicationStudio = lazy(() => import("./workspaces/PublicationStudio").then((m) => ({ default: m.PublicationStudio })));
const SidecarPluginStudio = lazy(() => import("./workspaces/SidecarPluginStudio").then((m) => ({ default: m.SidecarPluginStudio })));
const SpecimenBench = lazy(() => import("./workspaces/SpecimenBench").then((m) => ({ default: m.SpecimenBench })));
const TriageMapsWorkspace = lazy(() => import("./workspaces/TriageMapsWorkspace").then((m) => ({ default: m.TriageMapsWorkspace })));
const VoucherHarvesterWorkspace = lazy(() => import("./workspaces/VoucherHarvesterWorkspace").then((m) => ({ default: m.VoucherHarvesterWorkspace })));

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
  const [isFullscreen, setIsFullscreen] = useState(false);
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
  const [activeTutorial, setActiveTutorial] = useState<TutorialCohort | null>(null);
  const [coachIdx, setCoachIdx] = useState(0);
  const [tutorialCompleted, setTutorialCompleted] = useState(false);
  const [completedTutorials, setCompletedTutorials] = useState<string[]>([]);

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
  const handleToggleFullscreen = useCallback(() => { void toggleDesktopFullscreen().then(setIsFullscreen); }, []);
  useEffect(() => {
    const syncFs = () => void getDesktopWindowState().then((s) => setIsFullscreen(s.is_fullscreen));
    syncFs();
    document.addEventListener("fullscreenchange", syncFs);
    window.addEventListener("resize", syncFs);
    return () => { document.removeEventListener("fullscreenchange", syncFs); window.removeEventListener("resize", syncFs); };
  }, []);
  const handleUndoLast = useCallback(() => popUndo(setVouchers, curator.curatorName, curator.curatorOrcid), [popUndo, curator.curatorName, curator.curatorOrcid]);

  useStudioHotkeys({
    onTogglePalette: useCallback(() => setModals((m) => ({ ...m, palette: !m.palette })), []),
    onToggleSidebar: useCallback(() => setSession((p) => ({ ...p, sidebarCollapsed: !p.sidebarCollapsed })), [setSession]),
    onUndo: useCallback(() => void handleUndoLast(), [handleUndoLast]),
    onToggleShortcuts: useCallback(() => setModals((m) => ({ ...m, shortcuts: !m.shortcuts })), []),
    onToggleFullscreen: handleToggleFullscreen,
  });

  const clearModalitySessions = useCallback(() => {
    setHarvesterSession(null); setMorphSession(null); setEcologySession(null); setGenomicsSession(null);
  }, []);
  const hydrateLiveStudy = useCallback(async (studyId: string) => {
    clearModalitySessions();
    const res = await apiClient.activateProject(studyId);
    const hydrated = (res.vouchers || []) as unknown as SandboxVoucher[];
    setVouchers(hydrated);
    setSelectedCatalog(hydrated[0]?.catalogNumber || "");
    return res;
  }, [clearModalitySessions]);
  const studyCrud = useStudyCrud({ activeStudy, curator, setSession, refreshProjects, hydrateLiveStudy, clearModalitySessions, setVouchers, showToast });

  const hydrateFullStudio = useCallback(async (isActive: () => boolean) => {
    await apiClient.syncNativeBackendConfig();
    await apiClient.health();
    if (!isActive()) return;
    setBackendHealthy(true);
    const [bp, rc, tu, hb, , defTut] = await Promise.all([
      apiClient.listBauplans(), apiClient.listRecipes(), apiClient.listTutorials(), apiClient.listPluginHub(),
      refreshInstallStatus(true), apiClient.getTutorial("packera_flatrock"), refreshProjects(), refreshHistory(),
    ]);
    if (!isActive()) return;
    setBauplans(bp.bauplans);
    setRecipes(rc.recipes);
    setTutorials(tu.tutorials);
    setHubPlugins(hb.plugins);
    if (activeStudy?.study_id) {
      try {
        await hydrateLiveStudy(activeStudy.study_id);
        return;
      } catch {
        setSession((p) => ({ ...p, activeStudy: null }));
      }
    }
    setVouchers(defTut.vouchers);
    setSelectedCatalog(defTut.vouchers[0]?.catalogNumber || "");
  }, [refreshInstallStatus, refreshProjects, refreshHistory, hydrateLiveStudy]);

  useEffect(() => {
    let mounted = true;
    void hydrateFullStudio(() => mounted).catch(() => {
      if (mounted) setBackendHealthy(false);
    });
    return () => { mounted = false; };
  }, [hydrateFullStudio]);

  useEffect(() => {
    if (backendHealthy) return;
    let attempts = 0;
    let timer = 0;
    let active = true;
    const probe = () => {
      if (!active) return;
      void hydrateFullStudio(() => active).catch(() => {
        if (!active) return;
        attempts += 1;
        timer = window.setTimeout(probe, attempts < 15 ? 800 : 2500);
      });
    };
    timer = window.setTimeout(probe, 600);
    return () => { active = false; window.clearTimeout(timer); };
  }, [backendHealthy, hydrateFullStudio]);

  const openSettingsAt = useCallback((settingsTab: SettingsTabId) => {
    setModals((m) => ({ ...m, settings: true, settingsTab }));
  }, []);

  const startTutorial = useCallback(
    async (tutorialId: string) => {
      try {
        clearModalitySessions();
        await apiClient.deactivateProject().catch(() => undefined);
        const cohort = await apiClient.getTutorial(tutorialId);
        await apiClient.seedTutorialDb(tutorialId).catch(() => undefined);
        setActiveTutorial(cohort); setCoachIdx(0); setTutorialCompleted(false);
        setSession((p) => ({
          ...p, activeStudy: null, lastLiveStudy: p.activeStudy || p.lastLiveStudy, activeTaxonRankMode: "genus", activeGenus: cohort.target_genus, activeGenera: [cohort.target_genus],
          activeFamily: null, activeSpecies: [], activeAutoRecruitNeighbors: false, activeGeographicScope: "global",
          activeCountries: [], activeStatesProvinces: [], activeTdwgRegions: [], activeBbox: null, activeBauplanId: cohort.bauplan_id, activeEvoMode: cohort.evolutionary_mode,
        }));
        setVouchers(cohort.vouchers); setSelectedCatalog(cohort.vouchers[0]?.catalogNumber || "");
        setWorkspace(cohort.coach_marks[0]?.workspace || "composer");
        showToast(`Loaded ${cohort.vouchers.length} real herbarium sheets for ${cohort.target_genus} (Sandbox Mode).`, "success");
      } catch (err) { showToast(`Failed to load tutorial: ${err instanceof Error ? err.message : String(err)}`, "error"); }
    },
    [clearModalitySessions, setSession, showToast],
  );

  const navigateCoach = useCallback(
    (nextIdx: number) => {
      if (!activeTutorial) return;
      const clamped = Math.max(0, Math.min(activeTutorial.coach_marks.length - 1, nextIdx));
      setCoachIdx(clamped);
      const step = activeTutorial.coach_marks[clamped];
      if (step) setWorkspace(step.workspace);
    },
    [activeTutorial],
  );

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
        setActiveTutorial(null);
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
      if (activeStudy?.study_id && !activeTutorial) {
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
    [activeStudy, activeTutorial, refreshProjects, setSession, showToast],
  );

  const handleSelectStudy = useCallback(
    (study: StudySummary) => {
      setActiveTutorial(null);
      setSession((p) => applyStudyToSession(p, study));
      void hydrateLiveStudy(study.study_id).then((res) => {
        showToast(`Opened live study "${study.name}" (${res.voucher_count} vouchers).`, "success");
      }).catch((err) => {
        setVouchers([]);
        showToast(`Opened study "${study.name}", but failed to load vouchers: ${err instanceof Error ? err.message : String(err)}`, "error");
      });
      setWorkspace("composer");
    },
    [setSession, hydrateLiveStudy, showToast],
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
        openDownloads: () => setModals((m) => ({ ...m, downloads: true })),
        openInstallWizard: () => install.setWizardOpen(true),
        openNewStudy: () => setModals((m) => ({ ...m, newStudy: true })),
        openShortcuts: () => setModals((m) => ({ ...m, shortcuts: true })),
        openHistory: () => setModals((m) => ({ ...m, history: true })),
        toggleSidebar: () => setSession((p) => ({ ...p, sidebarCollapsed: !p.sidebarCollapsed })),
        undoLast: () => void handleUndoLast(),
      }),
    [openSettingsAt, startTutorial, install.setWizardOpen, setSession, handleUndoLast],
  );

  const misidCount = useMemo(() => vouchers.filter((v) => v.triage_status === "Likely_Misidentification").length, [vouchers]);
  const isLiveStudy = Boolean(activeStudy && !activeTutorial);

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
          isLiveStudy={isLiveStudy} activeStudyId={activeStudy?.study_id} activeStudyName={activeStudy?.name} lastLiveStudy={lastLiveStudy} recentStudies={studio.recentStudies}
          backendHealthy={backendHealthy} acceleratorBadge={install.installStatus?.gpu_runtime?.accelerator_badge} gpuAccelerated={Boolean(install.installStatus?.gpu_runtime?.gpu_enabled)}
          updateAvailable={Boolean(install.updateStatus?.update_available)} updateStatus={install.updateStatus} downloads={install.downloads}
          pipelineProgress={runner.pipelineProgress} onSelectStudy={handleSelectStudy} onOpenNewStudy={() => setModals((m) => ({ ...m, newStudy: true }))}
          onImportRocrate={async (f) => { const st = await studyCrud.importRocrateFile(f); if (st) setWorkspace("specimen_bench_3col"); }}
          onOpenPalette={() => setModals((m) => ({ ...m, palette: true }))}
          onOpenDownloads={() => setModals((m) => ({ ...m, downloads: true }))} onOpenSettings={() => openSettingsAt("appearance")} onOpenComputeSettings={() => openSettingsAt("compute")} onOpenUpdates={() => openSettingsAt("updates")} isFullscreen={isFullscreen} onToggleFullscreen={handleToggleFullscreen}
        />

        <CoachMarkOverlay
          tutorial={activeTutorial} stepIndex={coachIdx} completed={tutorialCompleted} locale={locale}
          onPrev={() => navigateCoach(coachIdx - 1)} onNext={() => navigateCoach(coachIdx + 1)}
          onFinish={() => {
            if (!activeTutorial) return;
            setTutorialCompleted(true);
            setCompletedTutorials((p) => (p.includes(activeTutorial.tutorial_id) ? p : [...p, activeTutorial.tutorial_id]));
          }}
          onDismiss={() => setActiveTutorial(null)}
        />

        <main className="workspace-body" role="main">
          <Suspense fallback={<div className="panel-card muted" style={{ maxWidth: 420, margin: "40px auto", textAlign: "center", fontSize: 13 }}>Loading workspace...</div>}>
          {workspace === "welcome_hub" && (
            <WelcomeHub
              locale={locale} tutorials={tutorials} recipes={recipes} completedTutorials={completedTutorials}
              recentStudies={studio.recentStudies} activeStudyId={activeStudy?.study_id} installStatus={install.installStatus}
              onOpenNewStudy={() => setModals((m) => ({ ...m, newStudy: true }))} onSelectStudy={handleSelectStudy}
              onRevealStudyFolder={(dir) => void studyCrud.revealFolder(dir)} onRenameStudy={studyCrud.renameStudy}
              onDuplicateStudy={studyCrud.duplicateStudy} onDeleteStudy={studyCrud.deleteStudy}
              onImportRocrate={async (f) => { const st = await studyCrud.importRocrateFile(f); if (st) setWorkspace("specimen_bench_3col"); }}
              onStartTutorial={startTutorial}
              onSelectRecipe={(rec) => {
                setModalities(rec.modalities);
                setWorkspace("composer");
                showToast(isLiveStudy ? `Applied workflow recipe: ${rec.title}` : `Applied recipe "${rec.title}" (Sandbox Mode — create or open a Live Study to run on your vouchers).`, "info");
              }}
              onOpenInstallWizard={() => install.setWizardOpen(true)} onOpenDownloads={() => setModals((m) => ({ ...m, downloads: true }))}
              onOpenSettings={() => openSettingsAt("project")}
            />
          )}

          {workspace === "composer" && (
            <AnalysisComposer
              locale={locale} recipes={recipes} activeGenus={activeGenus} activeGenera={activeGenera} activeFamily={activeFamily}
              activeSpecies={activeSpecies} activeGeographicScope={activeGeographicScope} activeCountries={activeCountries}
              activeStatesProvinces={activeStatesProvinces} activeTdwgRegions={activeTdwgRegions}
              activeBauplanId={activeBauplanId} activeEvoMode={activeEvoMode} modalities={modalities}
              customAlpha={customAlpha} benchCsv={benchCsv} voucherCount={vouchers.length} misidCount={misidCount}
              isLiveStudy={isLiveStudy} computeRevision={computeRev}
              acceleratorBadge={install.installStatus?.gpu_runtime?.accelerator_badge} gpuAccelerated={Boolean(install.installStatus?.gpu_runtime?.gpu_enabled)}
              harvesterSummary={harvesterSession ? { portalsCount: harvesterSession.selected_portals.length, uniqueVouchers: harvesterSession.n_unique_vouchers, doi: harvesterSession.gbif_download_doi } : null}
              morphSummary={morphSession ? { filesCount: morphSession.profile.files.length, selectedCount: morphSession.plan.n_selected, totalCount: morphSession.plan.n_total, tierLabel: morphSession.plan.step07_morph_tier_label } : null}
              ecologySummary={ecologySession ? { filesCount: ecologySession.profile.files.length, selectedCount: ecologySession.plan.n_selected, totalCount: ecologySession.plan.n_total, tierLabel: ecologySession.plan.step07_eco_tier_label } : null}
              genomicsSummary={genomicsSession ? { filesCount: genomicsSession.profile.files.length, selectedCount: genomicsSession.plan.n_selected, totalCount: genomicsSession.plan.n_total, tierLabel: genomicsSession.plan.step07_genomic_tier_label } : null}
              pipelineProgress={runner.pipelineProgress} onChangeModalities={setModalities} onChangeBenchCsv={setBenchCsv}
              onLaunchJob={(overrides, dryRun) =>
                runner.launchJob({
                  modalities, activeGenus, activeFamily, activeSpecies, autoRecruitNeighbors: activeAutoRecruitNeighbors,
                  geographicScope: activeGeographicScope, countries: activeCountries, statesProvinces: activeStatesProvinces,
                  tdwgRegions: activeTdwgRegions, bbox: activeBbox, activeBauplanId, activeEvoMode, benchCsv, overrides, dryRun,
                  studyId: isLiveStudy ? activeStudy?.study_id : undefined,
                  onCompleted: () => { if (isLiveStudy && activeStudy?.study_id) { void hydrateLiveStudy(activeStudy.study_id); void refreshProjects(); } },
                })
              }
              onCancelJob={runner.cancelActiveJob} onNavigateWorkspace={setWorkspace}
              onOpenAnalysisSettings={() => openSettingsAt("analysis")} onOpenComputeSettings={() => openSettingsAt("compute")} onToast={showToast}
            />
          )}

          {workspace === "voucher_harvester" && (
            <VoucherHarvesterWorkspace
              locale={locale} activeStudyId={isLiveStudy ? activeStudy?.study_id : undefined} activeTaxonRankMode={activeTaxonRankMode}
              activeGenus={activeGenus} activeGenera={activeGenera} activeFamily={activeFamily} activeSpecies={activeSpecies}
              activeGeographicScope={activeGeographicScope} activeCountries={activeCountries} activeStatesProvinces={activeStatesProvinces}
              activeTdwgRegions={activeTdwgRegions} activeBbox={activeBbox} activeBauplanId={activeBauplanId}
              onUpdateStudyScope={(sc) => handleUpdateProjectScope(sc)}
              onSessionChange={(s) => { setHarvesterSession(s); if (isLiveStudy && activeStudy?.study_id && s) { void hydrateLiveStudy(activeStudy.study_id); void refreshProjects(); } }}
              onNavigateWorkspace={setWorkspace} onOpenPortalSettings={() => openSettingsAt("connections")} onToast={showToast}
            />
          )}

          {workspace === "specimen_bench_3col" && (
            <SpecimenBench vouchers={vouchers} activeGenus={activeGenus} activeBauplanId={activeBauplanId} curator={curator} selectedCatalog={selectedCatalog} verifiedCatalogs={verifiedCatalogs} autoAdvance={autoAdvance} locale={locale} isLiveStudy={isLiveStudy} activeStudyName={activeStudy?.name} onOpenHarvester={() => setWorkspace("voucher_harvester")} onOpenComposer={() => setWorkspace("composer")} onOpenWelcome={() => setWorkspace("welcome_hub")} onSelectCatalog={setSelectedCatalog} onToggleAutoAdvance={() => setSession((p) => ({ ...p, autoAdvance: !p.autoAdvance }))} onOpenHistory={() => setModals((m) => ({ ...m, history: true }))} onPrintSlip={studyCrud.printSlip} onCuratorialAction={handleCuratorialAction} onJumpToPlot={() => setWorkspace("triage_maps")} onOpenCuratorSettings={() => openSettingsAt("curator")} onOpenTypeModal={setTypeModalReq} />
          )}

          {workspace === "morphometrics_studio" && (
            <MorphometricsStudioWorkspace
              locale={locale} activeGenus={activeGenus} activeBauplanId={activeBauplanId}
              onSessionChange={setMorphSession}
              onChangeActiveBauplan={(bid) => setSession((p) => ({ ...p, activeBauplanId: bid }))}
              onNavigateWorkspace={setWorkspace} onToast={showToast}
            />
          )}

          {workspace === "ecology_studio" && (
            <EcologyStudioWorkspace locale={locale} activeGenus={activeGenus} activeBauplanId={activeBauplanId} onSessionChange={setEcologySession} onNavigateWorkspace={setWorkspace} onToast={showToast} />
          )}

          {workspace === "genomics_studio" && (
            <GenomicsStudioWorkspace locale={locale} activeGenus={activeGenus} onSessionChange={setGenomicsSession} onNavigateWorkspace={setWorkspace} onToast={showToast} />
          )}

          {workspace === "triage_maps" && (
            <TriageMapsWorkspace
              vouchers={vouchers} selectedCatalog={selectedCatalog} locale={locale} activeGenus={activeGenus}
              activeBauplanId={activeBauplanId} activeEvoMode={activeEvoMode} studyExportsDir={activeStudy?.exports_dir}
              taxonColorOverrides={taxonColorOverrides} onChangeTaxonColorOverrides={setTaxonColorOverrides}
              onSyncCaptionBundle={setSyncedCaptionBundle} onSelectCatalog={setSelectedCatalog} typeDesigRev={typeDesigRev} onOpenTypeModal={setTypeModalReq}
              onInspectVoucher={(cat) => { setSelectedCatalog(cat); setWorkspace("specimen_bench_3col"); }} onToast={showToast}
            />
          )}

          {workspace === "publication_studio" && (
            <PublicationStudio
              vouchers={vouchers} verifiedCatalogs={verifiedCatalogs} curator={curator} activeGenus={activeGenus}
              activeBauplanId={activeBauplanId} activeEvoMode={activeEvoMode} activeModalities={modalities}
              studyExportsDir={activeStudy?.exports_dir} syncedCaptionBundle={syncedCaptionBundle} locale={locale} typeDesigRev={typeDesigRev} onOpenTypeModal={setTypeModalReq}
              onRevealExports={(dir) => void studyCrud.revealFolder(dir)} onOpenVaultSettings={() => openSettingsAt("curator")} onToast={showToast}
            />
          )}

          {workspace === "sidecar_studio" && (
            <SidecarPluginStudio
              locale={locale} activeBauplanId={activeBauplanId} curator={curator} sampleVoucher={vouchers[0] || null}
              vouchers={vouchers} hubPlugins={hubPlugins} downloads={install.downloads} studyExportsDir={activeStudy?.exports_dir}
              onDownloadPluginPack={async (pl) => {
                await startDownloadAsset({ asset_id: pl.plugin_id, title: pl.name, category: "Community .pmplugin Pack", total_mb: pl.size_mb });
                if (activeBauplanId === "auto" || !isLiveStudy) {
                  setSession((p) => ({ ...p, activeBauplanId: pl.bauplan_id }));
                } else if (pl.bauplan_id !== activeBauplanId) {
                  showToast(`Installed "${pl.name}". Your active study bauplan (${activeBauplanId}) was preserved.`, "info");
                }
              }}
              onToast={showToast}
            />
          )}
          </Suspense>
        </main>
      </div>

      <StudioModals
        open={{ ...modals, wizard: install.wizardOpen }} session={session} setSession={setSession} bauplans={bauplans} vouchers={vouchers}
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
      <StartupSplashOverlay backendHealthy={backendHealthy} onRetry={() => void hydrateFullStudio(() => true).catch(() => setBackendHealthy(false))} />
      <ActionFeedbackPopup toast={toast} canUndo={studio.undoStack.length > 0} onUndo={() => void handleUndoLast()} onReportBug={(err) => openHelpAt("bug", err)} onDismiss={() => setToast(null)} />
    </div>
  );
}
