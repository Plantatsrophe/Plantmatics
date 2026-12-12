import { useCallback, useEffect, useMemo, useState } from "react";
import { CheckCircle2 } from "lucide-react";
import { apiClient } from "./api/client";
import { AppSidebar } from "./components/AppSidebar";
import { CoachMarkOverlay } from "./components/CoachMarkOverlay";
import { CommandPalette, type PaletteCommand } from "./components/CommandPalette";
import { DownloadsCenterModal } from "./components/DownloadsCenterModal";
import { SettingsModal } from "./components/SettingsModal";
import { TopCommandBar } from "./components/TopCommandBar";
import type {
  BauplanProfile,
  CommunityPlugin,
  CuratorProfile,
  DownloadAsset,
  GoalRecipe,
  LocaleCode,
  PipelineProgressState,
  SandboxVoucher,
  SettingsTabId,
  ThemeMode,
  TutorialCohort,
  TutorialSummary,
  WorkspaceId,
} from "./types/plantmatics";
import { AnalysisComposer } from "./workspaces/AnalysisComposer";
import { PublicationStudio } from "./workspaces/PublicationStudio";
import { SidecarPluginStudio } from "./workspaces/SidecarPluginStudio";
import { SpecimenBench } from "./workspaces/SpecimenBench";
import { TriageMapsWorkspace } from "./workspaces/TriageMapsWorkspace";
import { WelcomeHub } from "./workspaces/WelcomeHub";

const INITIAL_PROGRESS: PipelineProgressState = {
  active: false,
  jobId: "",
  pct: 0,
  stageLabel: "",
  completed: false,
  steps: [],
};

export function App() {
  const [workspace, setWorkspace] = useState<WorkspaceId>("welcome_hub");
  const [theme, setTheme] = useState<ThemeMode>("dark-hybrid");
  const [locale, setLocale] = useState<LocaleCode>("en");
  const [paletteOpen, setPaletteOpen] = useState(false);
  const [settingsOpen, setSettingsOpen] = useState(false);
  const [settingsTab, setSettingsTab] = useState<SettingsTabId>("appearance");
  const [downloadsOpen, setDownloadsOpen] = useState(false);
  const [toast, setToast] = useState<string>("");
  const [backendHealthy, setBackendHealthy] = useState(false);

  const [bauplans, setBauplans] = useState<BauplanProfile[]>([]);
  const [recipes, setRecipes] = useState<GoalRecipe[]>([]);
  const [tutorials, setTutorials] = useState<TutorialSummary[]>([]);
  const [hubPlugins, setHubPlugins] = useState<CommunityPlugin[]>([]);
  const [downloads, setDownloads] = useState<DownloadAsset[]>([]);
  const [pipelineProgress, setPipelineProgress] = useState<PipelineProgressState>(INITIAL_PROGRESS);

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
  const [customAlpha, setCustomAlpha] = useState("");
  const [benchCsv, setBenchCsv] = useState("");
  const [curator, setCurator] = useState<CuratorProfile>({
    curatorName: "Brandon Fuller",
    curatorOrcid: "0000-0002-1234-5678",
    vaultPassphrase: "HerbariumVault#2027",
  });

  const [vouchers, setVouchers] = useState<SandboxVoucher[]>([]);
  const [selectedCatalog, setSelectedCatalog] = useState("");
  const [verifiedCatalogs, setVerifiedCatalogs] = useState<string[]>([]);
  const [activeTutorial, setActiveTutorial] = useState<TutorialCohort | null>(null);
  const [coachIdx, setCoachIdx] = useState(0);
  const [tutorialCompleted, setTutorialCompleted] = useState(false);
  const [completedTutorials, setCompletedTutorials] = useState<string[]>([]);

  const showToast = useCallback((msg: string) => {
    setToast(msg);
  }, []);

  useEffect(() => {
    if (!toast) return;
    const t = window.setTimeout(() => setToast(""), 3600);
    return () => window.clearTimeout(t);
  }, [toast]);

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
        const [bp, rc, tu, hb, dl, defTut] = await Promise.all([
          apiClient.listBauplans(),
          apiClient.listRecipes(),
          apiClient.listTutorials(),
          apiClient.listPluginHub(),
          apiClient.listDownloads(),
          apiClient.getTutorial("packera_flatrock"),
        ]);
        if (!mounted) return;
        setBauplans(bp.bauplans);
        setRecipes(rc.recipes);
        setTutorials(tu.tutorials);
        setHubPlugins(hb.plugins);
        setDownloads(dl.assets);
        setVouchers(defTut.vouchers);
        setSelectedCatalog(defTut.vouchers[0]?.catalogNumber || "");
      } catch {
        if (mounted) setBackendHealthy(false);
      }
    }
    void boot();
    return () => {
      mounted = false;
    };
  }, []);

  const hasActiveDownload = downloads.some((d) => d.status === "downloading" || d.status === "verifying");
  useEffect(() => {
    if (!hasActiveDownload) return;
    const id = window.setInterval(async () => {
      try {
        const res = await apiClient.listDownloads();
        setDownloads(res.assets);
      } catch {
        // ignore transient poll hiccup
      }
    }, 180);
    return () => window.clearInterval(id);
  }, [hasActiveDownload]);

  const openSettingsAt = useCallback((tab: SettingsTabId) => {
    setSettingsTab(tab);
    setSettingsOpen(true);
  }, []);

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
      setWorkspace(cohort.coach_marks[0]?.workspace || "composer");
      showToast(`Loaded ${cohort.vouchers.length} real herbarium sheets for ${cohort.target_genus}.`);
    },
    [showToast],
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

  const handleLaunchJob = useCallback(
    async (overrides?: Record<string, unknown>) => {
      const steps = modalities.map((m) => ({
        id: m,
        label: m.charAt(0).toUpperCase() + m.slice(1),
        status: "pending" as const,
      }));
      const res = await apiClient.submitJob({
        modalities,
        focal_taxon: activeGenus,
        bauplan_id: activeBauplanId,
        evolutionary_mode: activeEvoMode,
        bench_traits_csv: benchCsv,
        custom_overrides: overrides,
        dry_run: true,
      });
      setPipelineProgress({
        active: true,
        jobId: res.job_id,
        pct: 18,
        stageLabel: `Scheduling ${modalities.length} active pipeline stages...`,
        completed: false,
        steps: steps.map((s, idx) => ({ ...s, status: idx === 0 ? "running" : "pending" })),
      });
      const ws = apiClient.openJobWebSocket(res.job_id, (ev) => {
        if (ev.type === "progress") {
          const pct = Math.min(95, Number(ev.pct || 55));
          setPipelineProgress((prev) => ({ ...prev, pct, stageLabel: String(ev.message || "Running analysis stages...") }));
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
        } else if (ev.type === "failed") {
          setPipelineProgress((prev) => ({ ...prev, active: false, stageLabel: String(ev.error || "Analysis failed") }));
          ws.close();
        }
      });
    },
    [modalities, activeGenus, activeBauplanId, activeEvoMode, benchCsv, showToast],
  );

  const handleCuratorialAction = useCallback(
    async (payload: { catalogNumber: string; action_type: string; new_value: unknown; rationale: string }) => {
      await apiClient.recordCuratorialAction({
        ...payload,
        curator_name: curator.curatorName,
        curator_orcid: curator.curatorOrcid,
      });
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
          setVouchers((prev) => prev.map((v) => (v.catalogNumber === payload.catalogNumber ? { ...v, pixels_per_mm: ppm } : v)));
        }
      }
      showToast(`Saved ${payload.action_type.replace(/_/g, " ").toLowerCase()} for ${payload.catalogNumber}.`);
    },
    [curator, showToast],
  );

  const startDownloadAsset = useCallback(
    async (asset: { asset_id: string; title?: string; category?: string; total_mb?: number }) => {
      await apiClient.startDownload(asset);
      const list = await apiClient.listDownloads();
      setDownloads(list.assets);
      showToast(`Downloading ${asset.title || asset.asset_id}...`);
    },
    [showToast],
  );

  const paletteCommands: PaletteCommand[] = useMemo(
    () => [
      { id: "ws-welcome", group: "Workspace", label: "Open Welcome Hub", run: () => setWorkspace("welcome_hub") },
      { id: "ws-composer", group: "Workspace", label: "Open Analysis Composer", run: () => setWorkspace("composer") },
      { id: "ws-bench", group: "Workspace", label: "Open Specimen Bench", run: () => setWorkspace("specimen_bench_3col") },
      { id: "ws-triage", group: "Workspace", label: "Open Triage & Maps", run: () => setWorkspace("triage_maps") },
      { id: "ws-pub", group: "Workspace", label: "Open Publication & Reader", run: () => setWorkspace("publication_studio") },
      { id: "ws-sidecar", group: "Workspace", label: "Open Sidecar Studio", run: () => setWorkspace("sidecar_studio") },
      { id: "open-settings", group: "Preferences", label: "Open Settings (Appearance, Authority, Vault, HPC)", run: () => openSettingsAt("appearance") },
      { id: "open-downloads", group: "Activity", label: "Open Downloads & Models Center", run: () => setDownloadsOpen(true) },
      { id: "tut-packera", group: "Tutorial", label: "Launch Packera Real-Voucher Tour (3 Min)", run: () => void startTutorial("packera_flatrock") },
      { id: "tut-quercus", group: "Tutorial", label: "Launch Quercus Real-Voucher Tour (3 Min)", run: () => void startTutorial("quercus_syngameon") },
      { id: "tut-asplenium", group: "Tutorial", label: "Launch Asplenium Real-Voucher Tour (3 Min)", run: () => void startTutorial("asplenium_polyploid") },
    ],
    [openSettingsAt, startTutorial],
  );

  return (
    <div className="app-frame">
      <AppSidebar
        workspace={workspace}
        locale={locale}
        activeGenus={activeGenus}
        activeBauplan={activeBauplanId}
        downloads={downloads}
        onSelectWorkspace={setWorkspace}
        onOpenDownloads={() => setDownloadsOpen(true)}
        onOpenSettings={() => openSettingsAt("appearance")}
      />

      <div className="app-main-col">
        <TopCommandBar
          workspace={workspace}
          locale={locale}
          activeGenus={activeGenus}
          activeBauplan={activeBauplanId}
          backendHealthy={backendHealthy}
          downloads={downloads}
          pipelineProgress={pipelineProgress}
          onOpenPalette={() => setPaletteOpen(true)}
          onOpenDownloads={() => setDownloadsOpen(true)}
          onOpenSettings={() => openSettingsAt("appearance")}
        />

        <CoachMarkOverlay
          tutorial={activeTutorial}
          stepIndex={coachIdx}
          completed={tutorialCompleted}
          locale={locale}
          onPrev={() => navigateCoach(coachIdx - 1)}
          onNext={() => navigateCoach(coachIdx + 1)}
          onFinish={() => {
            if (!activeTutorial) return;
            setTutorialCompleted(true);
            setCompletedTutorials((p) => (p.includes(activeTutorial.tutorial_id) ? p : [...p, activeTutorial.tutorial_id]));
          }}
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
                showToast(`Applied workflow recipe: ${rec.title}`);
              }}
              onOpenDownloads={() => setDownloadsOpen(true)}
              onOpenSettings={() => openSettingsAt("project")}
            />
          )}

          {workspace === "composer" && (
            <AnalysisComposer
              locale={locale}
              recipes={recipes}
              activeGenus={activeGenus}
              activeBauplanId={activeBauplanId}
              activeEvoMode={activeEvoMode}
              modalities={modalities}
              customAlpha={customAlpha}
              benchCsv={benchCsv}
              pipelineProgress={pipelineProgress}
              onChangeModalities={setModalities}
              onLaunchJob={handleLaunchJob}
              onOpenAnalysisSettings={() => openSettingsAt("analysis")}
            />
          )}

          {workspace === "specimen_bench_3col" && (
            <SpecimenBench
              vouchers={vouchers}
              curator={curator}
              selectedCatalog={selectedCatalog}
              verifiedCatalogs={verifiedCatalogs}
              locale={locale}
              onSelectCatalog={setSelectedCatalog}
              onCuratorialAction={handleCuratorialAction}
              onJumpToPlot={() => setWorkspace("triage_maps")}
              onOpenCuratorSettings={() => openSettingsAt("curator")}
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
              curator={curator}
              activeGenus={activeGenus}
              activeBauplanId={activeBauplanId}
              activeEvoMode={activeEvoMode}
              activeModalities={modalities}
              locale={locale}
              onOpenVaultSettings={() => openSettingsAt("curator")}
              onToast={showToast}
            />
          )}

          {workspace === "sidecar_studio" && (
            <SidecarPluginStudio
              locale={locale}
              activeBauplanId={activeBauplanId}
              curator={curator}
              sampleVoucher={vouchers[0] || null}
              hubPlugins={hubPlugins}
              downloads={downloads}
              onDownloadPluginPack={async (pl) => {
                await startDownloadAsset({ asset_id: pl.plugin_id, title: pl.name, category: "Community .pmplugin Pack", total_mb: pl.size_mb });
                setActiveBauplanId(pl.bauplan_id);
              }}
              onToast={showToast}
            />
          )}
        </main>
      </div>

      {toast && (
        <div className="toast-pill" role="status" data-testid="studio-toast">
          <CheckCircle2 size={15} color="var(--stream-pass)" />
          <span>{toast}</span>
        </div>
      )}

      <SettingsModal
        open={settingsOpen}
        initialTab={settingsTab}
        theme={theme}
        locale={locale}
        bauplans={bauplans}
        activeGenus={activeGenus}
        activeBauplanId={activeBauplanId}
        activeEvoMode={activeEvoMode}
        curator={curator}
        customAlpha={customAlpha}
        benchCsv={benchCsv}
        onClose={() => setSettingsOpen(false)}
        onChangeTheme={setTheme}
        onChangeLocale={setLocale}
        onChangeProject={(g, bp, evo) => {
          setActiveGenus(g);
          setActiveBauplanId(bp);
          setActiveEvoMode(evo);
        }}
        onChangeCurator={setCurator}
        onChangeCustomAlpha={setCustomAlpha}
        onChangeBenchCsv={setBenchCsv}
        onTestLeakageGuardrail={async () => {
          try {
            await apiClient.planComposer({
              modalities,
              target_genus: activeGenus,
              bauplan_id: activeBauplanId,
              custom_overrides: { disable_oof_cv: true },
            });
            return "Unexpectedly accepted";
          } catch (err) {
            return err instanceof Error ? err.message : String(err);
          }
        }}
        onConnectionTested={setBackendHealthy}
        onToast={showToast}
      />

      <DownloadsCenterModal
        open={downloadsOpen}
        assets={downloads}
        pipelineProgress={pipelineProgress}
        onStartDownload={startDownloadAsset}
        onPauseDownload={async (id) => {
          await apiClient.pauseDownload(id);
          const list = await apiClient.listDownloads();
          setDownloads(list.assets);
        }}
        onClose={() => setDownloadsOpen(false)}
      />

      <CommandPalette open={paletteOpen} commands={paletteCommands} onClose={() => setPaletteOpen(false)} />
    </div>
  );
}
