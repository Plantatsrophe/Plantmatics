import { useCallback, useEffect, useMemo, useState } from "react";
import { apiClient } from "./api/client";
import { CoachMarkOverlay } from "./components/CoachMarkOverlay";
import { CommandPalette, type PaletteCommand } from "./components/CommandPalette";
import { TopCommandBar } from "./components/TopCommandBar";
import type {
  BauplanProfile,
  CommunityPlugin,
  GoalRecipe,
  LocaleCode,
  SandboxVoucher,
  ThemeMode,
  TutorialCohort,
  TutorialSummary,
  WorkspaceId,
} from "./types/plantmatics";
import { AnalysisComposer } from "./workspaces/AnalysisComposer";
import { ProjectWizard } from "./workspaces/ProjectWizard";
import { PublicationStudio } from "./workspaces/PublicationStudio";
import { SidecarPluginStudio } from "./workspaces/SidecarPluginStudio";
import { SpecimenBench } from "./workspaces/SpecimenBench";
import { TriageMapsWorkspace } from "./workspaces/TriageMapsWorkspace";
import { WelcomeHub } from "./workspaces/WelcomeHub";

export function App() {
  const [workspace, setWorkspace] = useState<WorkspaceId>("welcome_hub");
  const [theme, setTheme] = useState<ThemeMode>("dark-hybrid");
  const [locale, setLocale] = useState<LocaleCode>("en");
  const [paletteOpen, setPaletteOpen] = useState(false);
  const [showLogs, setShowLogs] = useState(false);
  const [logs, setLogs] = useState<string[]>(["[Studio] Plantmatics 2.0 Dark-Room Microscopy Studio initialized."]);
  const [backendHealthy, setBackendHealthy] = useState(false);

  const [bauplans, setBauplans] = useState<BauplanProfile[]>([]);
  const [recipes, setRecipes] = useState<GoalRecipe[]>([]);
  const [tutorials, setTutorials] = useState<TutorialSummary[]>([]);
  const [hubPlugins, setHubPlugins] = useState<CommunityPlugin[]>([]);

  const [activeGenus, setActiveGenus] = useState("Packera");
  const [activeBauplanId, setActiveBauplanId] = useState("herb_rosette_cauline");
  const [activeEvoMode, setActiveEvoMode] = useState("bifurcating_sexual_msc");
  const [modalities, setModalities] = useState<string[]>([
    "harvest",
    "vision",
    "morphometrics",
    "ecology",
    "genomics",
    "synthesis",
  ]);

  const [vouchers, setVouchers] = useState<SandboxVoucher[]>([]);
  const [selectedCatalog, setSelectedCatalog] = useState<string>("");
  const [verifiedCatalogs, setVerifiedCatalogs] = useState<string[]>([]);
  const [activeTutorial, setActiveTutorial] = useState<TutorialCohort | null>(null);
  const [coachIdx, setCoachIdx] = useState(0);
  const [tutorialCompleted, setTutorialCompleted] = useState(false);
  const [completedTutorials, setCompletedTutorials] = useState<string[]>([]);

  const appendLog = useCallback((line: string) => {
    const ts = new Date().toISOString().slice(11, 19);
    setLogs((prev) => [...prev.slice(-120), `[${ts}] ${line}`]);
  }, []);

  useEffect(() => {
    document.documentElement.setAttribute("data-theme", theme);
  }, [theme]);

  useEffect(() => {
    function onGlobalKey(e: KeyboardEvent) {
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setPaletteOpen((v) => !v);
      }
    }
    window.addEventListener("keydown", onGlobalKey);
    return () => window.removeEventListener("keydown", onGlobalKey);
  }, []);

  useEffect(() => {
    let mounted = true;
    async function boot() {
      try {
        await apiClient.health();
        if (!mounted) return;
        setBackendHealthy(true);
        const [bp, rc, tu, hb, defTut] = await Promise.all([
          apiClient.listBauplans(),
          apiClient.listRecipes(),
          apiClient.listTutorials(),
          apiClient.listPluginHub(),
          apiClient.getTutorial("packera_flatrock"),
        ]);
        if (!mounted) return;
        setBauplans(bp.bauplans);
        setRecipes(rc.recipes);
        setTutorials(tu.tutorials);
        setHubPlugins(hb.plugins);
        setVouchers(defTut.vouchers);
        setSelectedCatalog(defTut.vouchers[0]?.catalogNumber || "");
        appendLog("[Boot] Connected to Plantmatics 2.0 FastAPI backend; loaded 8 Bauplans and 3 offline Sandbox Tutorials.");
      } catch (err) {
        if (!mounted) return;
        setBackendHealthy(false);
        appendLog(`[Boot] Backend offline: ${err instanceof Error ? err.message : String(err)}`);
      }
    }
    void boot();
    return () => {
      mounted = false;
    };
  }, [appendLog]);

  const startTutorial = useCallback(
    async (tutorialId: string) => {
      const cohort = await apiClient.getTutorial(tutorialId);
      await apiClient.seedTutorialDb(tutorialId).catch(() => undefined);
      setActiveTutorial(cohort);
      setCoachIdx(0);
      setTutorialCompleted(false);
      setActiveGenus(cohort.target_genus);
      setActiveBauplanId(cohort.bauplan_id);
      setActiveEvoMode(cohort.evolutionary_mode);
      setVouchers(cohort.vouchers);
      setSelectedCatalog(cohort.vouchers[0]?.catalogNumber || "");
      const firstWs = cohort.coach_marks[0]?.workspace || "composer";
      setWorkspace(firstWs);
      appendLog(`[Sandbox Tutorial] Launched offline tour '${cohort.title}' (${cohort.vouchers.length} vouchers).`);
    },
    [appendLog],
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

  const finishCoach = useCallback(() => {
    if (!activeTutorial) return;
    setTutorialCompleted(true);
    setCompletedTutorials((prev) => (prev.includes(activeTutorial.tutorial_id) ? prev : [...prev, activeTutorial.tutorial_id]));
    appendLog(`[Sandbox Tutorial] Completed '${activeTutorial.title}'.`);
  }, [activeTutorial, appendLog]);

  const handleCuratorialAction = useCallback(
    async (payload: {
      catalogNumber: string;
      action_type: string;
      curator_name: string;
      curator_orcid: string;
      new_value: unknown;
      rationale: string;
    }) => {
      await apiClient.recordCuratorialAction(payload);
      setVerifiedCatalogs((prev) => (prev.includes(payload.catalogNumber) ? prev : [...prev, payload.catalogNumber]));
      if (payload.action_type === "DETERMINATION_REASSIGN" && typeof payload.new_value === "object" && payload.new_value) {
        const nextTaxon = String((payload.new_value as { species_standardized?: string }).species_standardized || "");
        if (nextTaxon) {
          setVouchers((prev) =>
            prev.map((v) =>
              v.catalogNumber === payload.catalogNumber
                ? { ...v, species_standardized: nextTaxon, triage_status: "Curator_Reassigned" }
                : v,
            ),
          );
        }
      }
      if (payload.action_type === "CALIBRATE_SCALE_2CLICK" && typeof payload.new_value === "object" && payload.new_value) {
        const ppm = Number((payload.new_value as { pixels_per_mm?: number }).pixels_per_mm || 0);
        if (ppm > 0) {
          setVouchers((prev) =>
            prev.map((v) => (v.catalogNumber === payload.catalogNumber ? { ...v, pixels_per_mm: ppm } : v)),
          );
        }
      }
      appendLog(`[Curatorial Ledger] ${payload.action_type} on ${payload.catalogNumber} by ${payload.curator_name} (${payload.curator_orcid}).`);
    },
    [appendLog],
  );

  const handleJobStarted = useCallback(
    (jobId: string) => {
      setShowLogs(true);
      try {
        const ws = apiClient.openJobWebSocket(jobId, (ev) => {
          appendLog(`[WS Job ${jobId.slice(0, 8)}] ${String(ev.type || "event")}: ${JSON.stringify(ev)}`);
          if (ev.type === "completed" || ev.type === "failed") ws.close();
        });
      } catch (err) {
        appendLog(`[WS] Stream unavailable: ${err instanceof Error ? err.message : String(err)}`);
      }
    },
    [appendLog],
  );

  const paletteCommands: PaletteCommand[] = useMemo(
    () => [
      { id: "ws-welcome", group: "Workspace", label: "Open Welcome Hub", run: () => setWorkspace("welcome_hub") },
      { id: "ws-wizard", group: "Workspace", label: "Open Project & Authority Wizard", run: () => setWorkspace("project_wizard") },
      { id: "ws-composer", group: "Workspace", label: "Open Modular Analysis Composer", run: () => setWorkspace("composer") },
      { id: "ws-bench", group: "Workspace", label: "Open 3-Column Specimen Bench", run: () => setWorkspace("specimen_bench_3col") },
      { id: "ws-triage", group: "Workspace", label: "Open Triage & Linked Brushing Maps", run: () => setWorkspace("triage_maps") },
      { id: "ws-pub", group: "Workspace", label: "Open Publication & Reviewer Reader Studio", run: () => setWorkspace("publication_studio") },
      { id: "ws-sidecar", group: "Workspace", label: "Open Few-Shot Organ Sidecar Studio", run: () => setWorkspace("sidecar_studio") },
      { id: "theme-hybrid", group: "Theme", label: "Switch to Dark-Room + Warm Paper Hybrid", run: () => setTheme("dark-hybrid") },
      { id: "theme-light", group: "Theme", label: "Switch to Light Archival Mode", run: () => setTheme("light-archival") },
      { id: "tut-packera", group: "Tutorial", label: "Start Offline Packera Flatrock Tour (3 Min)", run: () => void startTutorial("packera_flatrock") },
      { id: "tut-quercus", group: "Tutorial", label: "Start Offline Quercus Syngameon Tour (3 Min)", run: () => void startTutorial("quercus_syngameon") },
      { id: "tut-asplenium", group: "Tutorial", label: "Start Offline Asplenium Polyploid Tour (3 Min)", run: () => void startTutorial("asplenium_polyploid") },
    ],
    [startTutorial],
  );

  return (
    <div className="studio-shell">
      <TopCommandBar
        workspace={workspace}
        onSelectWorkspace={setWorkspace}
        theme={theme}
        onChangeTheme={setTheme}
        locale={locale}
        onChangeLocale={setLocale}
        activeGenus={activeGenus}
        activeBauplan={activeBauplanId}
        backendHealthy={backendHealthy}
        showLogs={showLogs}
        onToggleLogs={() => setShowLogs((v) => !v)}
        onOpenPalette={() => setPaletteOpen(true)}
      />

      <CoachMarkOverlay
        tutorial={activeTutorial}
        stepIndex={coachIdx}
        completed={tutorialCompleted}
        locale={locale}
        onPrev={() => navigateCoach(coachIdx - 1)}
        onNext={() => navigateCoach(coachIdx + 1)}
        onFinish={finishCoach}
        onDismiss={() => setActiveTutorial(null)}
      />

      <main className="workspace-body" role="main">
        {workspace === "welcome_hub" && (
          <WelcomeHub
            locale={locale}
            tutorials={tutorials}
            recipes={recipes}
            completedTutorials={completedTutorials}
            onStartTutorial={startTutorial}
            onSelectRecipe={(rec) => {
              setModalities(rec.modalities);
              setWorkspace("composer");
              appendLog(`[Goal Recipe] Applied '${rec.title}' (${rec.modalities.join(", ")}).`);
            }}
            onLog={appendLog}
            onConnectionTested={setBackendHealthy}
          />
        )}

        {workspace === "project_wizard" && (
          <ProjectWizard
            bauplans={bauplans}
            activeGenus={activeGenus}
            activeBauplanId={activeBauplanId}
            activeEvoMode={activeEvoMode}
            onApplyProject={(g, bp, evo) => {
              setActiveGenus(g);
              setActiveBauplanId(bp);
              setActiveEvoMode(evo);
              setWorkspace("composer");
              appendLog(`[Project Wizard] Configured scope: ${g} | bauplan=${bp} | evo=${evo}.`);
            }}
            onLog={appendLog}
          />
        )}

        {workspace === "composer" && (
          <AnalysisComposer
            locale={locale}
            recipes={recipes}
            bauplans={bauplans}
            activeGenus={activeGenus}
            activeBauplanId={activeBauplanId}
            activeEvoMode={activeEvoMode}
            modalities={modalities}
            onChangeModalities={setModalities}
            onJobStarted={handleJobStarted}
            onLog={appendLog}
          />
        )}

        {workspace === "specimen_bench_3col" && (
          <SpecimenBench
            vouchers={vouchers}
            selectedCatalog={selectedCatalog}
            verifiedCatalogs={verifiedCatalogs}
            locale={locale}
            onSelectCatalog={setSelectedCatalog}
            onCuratorialAction={handleCuratorialAction}
            onJumpToPlot={() => setWorkspace("triage_maps")}
          />
        )}

        {workspace === "triage_maps" && (
          <TriageMapsWorkspace
            vouchers={vouchers}
            selectedCatalog={selectedCatalog}
            locale={locale}
            activeGenus={activeGenus}
            onSelectCatalog={setSelectedCatalog}
            onInspectVoucher={(cat) => {
              setSelectedCatalog(cat);
              setWorkspace("specimen_bench_3col");
            }}
          />
        )}

        {workspace === "publication_studio" && (
          <PublicationStudio
            vouchers={vouchers}
            verifiedCatalogs={verifiedCatalogs}
            activeGenus={activeGenus}
            activeBauplanId={activeBauplanId}
            activeEvoMode={activeEvoMode}
            activeModalities={modalities}
            locale={locale}
            onLog={appendLog}
          />
        )}

        {workspace === "sidecar_studio" && (
          <SidecarPluginStudio
            locale={locale}
            activeBauplanId={activeBauplanId}
            sampleVoucher={vouchers[0] || null}
            hubPlugins={hubPlugins}
            onInstallPluginBauplan={(pl) => {
              setActiveBauplanId(pl.bauplan_id);
              appendLog(`[Community .pmplugin Hub] Activated '${pl.name}' (${pl.bauplan_id}).`);
            }}
            onLog={appendLog}
          />
        )}
      </main>

      {showLogs && (
        <section className="log-drawer" aria-label="Live Pipeline Telemetry Log" data-testid="live-log-drawer">
          {logs.map((line, i) => (
            <div key={i}>{line}</div>
          ))}
        </section>
      )}

      <CommandPalette open={paletteOpen} commands={paletteCommands} onClose={() => setPaletteOpen(false)} />
    </div>
  );
}
