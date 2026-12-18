import { useCallback, useState } from "react";
import { apiClient } from "../api/client";
import { fetchWorkspaceScreenTours, getScreenTourTitle } from "../api/tutorialApi";
import type { ToastKind } from "../components/ActionFeedbackPopup";
import { applyStudyToSession, type PersistedSession, type StudySummary } from "./useSessionPersistence";
import type { SandboxVoucher, TutorialCohort, WorkspaceId } from "../types/plantmatics";

interface UseSandboxTutorialArgs {
  clearModalitySessions: () => void;
  setSession: React.Dispatch<React.SetStateAction<PersistedSession>>;
  setVouchers: React.Dispatch<React.SetStateAction<SandboxVoucher[]>>;
  setSelectedCatalog: (cat: string) => void;
  setWorkspace: (ws: WorkspaceId) => void;
  onOpenInstallWizard: () => void;
  showToast: (msg: string, undoableOrKind?: boolean | ToastKind) => void;
}

export function useSandboxTutorial(args: UseSandboxTutorialArgs) {
  const [activeTutorial, setActiveTutorial] = useState<TutorialCohort | null>(null);
  const [coachIdx, setCoachIdx] = useState(0);
  const [tutorialCompleted, setTutorialCompleted] = useState(false);
  const [completedTutorials, setCompletedTutorials] = useState<string[]>([]);
  const [hasCompletedRun, setHasCompletedRun] = useState(false);

  const hydrateFromLaunch = useCallback(
    async (res: { study: Record<string, unknown>; tutorial: TutorialCohort; vouchers: Array<Record<string, unknown>>; has_completed_run: boolean }) => {
      const study = res.study as unknown as StudySummary;
      const cohort = res.tutorial;
      const hydrated = (res.vouchers || []) as unknown as SandboxVoucher[];
      setActiveTutorial(cohort);
      setCoachIdx(0);
      setTutorialCompleted(false);
      setHasCompletedRun(Boolean(res.has_completed_run));
      args.setSession((prev) => applyStudyToSession(prev, study));
      args.setVouchers(hydrated);
      args.setSelectedCatalog(hydrated[0]?.catalogNumber || "");
      args.setWorkspace(cohort.coach_marks[0]?.workspace || "voucher_harvester");
    },
    [args],
  );

  const handleLaunchError = useCallback(
    (err: unknown, verb: string) => {
      const msg = err instanceof Error ? err.message : String(err);
      if (msg.includes("PM-VISION-MODELS-REQUIRED") || msg.includes("428") || msg.toLowerCase().includes("leafmachine3")) {
        args.onOpenInstallWizard();
        args.showToast(
          "Real LeafMachine3 ONNX vision models are required for Sandbox Mini-Runs. Install them in the Vision Model Wizard to proceed.",
          "info",
        );
        return;
      }
      args.showToast(`Failed to ${verb} sandbox tutorial: ${msg}`, "error");
    },
    [args],
  );

  const startTutorial = useCallback(
    async (tutorialId: string) => {
      try {
        args.clearModalitySessions();
        const res = await apiClient.launchTutorial(tutorialId);
        await hydrateFromLaunch(res);
        if (res.vision_models_ready === false) {
          args.showToast(
            `Launched Sandbox Mini-Run "${res.tutorial.title}" (${res.vouchers.length} real scans). Install LeafMachine3 ONNX models in Model Installer before running Step 02 Vision.`,
            "info",
          );
        } else {
          args.showToast(
            `Launched live Sandbox Mini-Run "${res.tutorial.title}" with ${res.vouchers.length} real herbarium scans (zero pre-baked results).`,
            "success",
          );
        }
      } catch (err) {
        handleLaunchError(err, "launch");
      }
    },
    [args, hydrateFromLaunch, handleLaunchError],
  );

  const resetSandboxTutorial = useCallback(async () => {
    if (!activeTutorial) return;
    try {
      args.clearModalitySessions();
      const res = await apiClient.resetTutorial(activeTutorial.tutorial_id);
      await hydrateFromLaunch(res);
      args.showToast(`Reset & wiped "${res.tutorial.title}" back to raw empirical inputs.`, "success");
    } catch (err) {
      handleLaunchError(err, "reset");
    }
  }, [activeTutorial, args, hydrateFromLaunch, handleLaunchError]);

  const exitSandboxTutorial = useCallback(
    async (returnStudy?: StudySummary | null) => {
      setActiveTutorial(null);
      setCoachIdx(0);
      setTutorialCompleted(false);
      setHasCompletedRun(false);
      args.clearModalitySessions();
      if (!returnStudy) {
        await apiClient.deactivateProject().catch(() => undefined);
        args.setSession((p) => ({ ...p, activeStudy: null }));
        args.setVouchers([]);
        args.setSelectedCatalog("");
        args.setWorkspace("welcome_hub");
        args.showToast("Exited Sandbox Mini-Run.", "info");
      }
    },
    [args],
  );

  const navigateCoach = useCallback(
    (nextIdx: number) => {
      if (!activeTutorial) return;
      const steps = activeTutorial.coach_marks || [];
      const gateIdx = activeTutorial.is_screen_tour ? -1 : steps.findIndex((s) => Boolean(s.requires_run_complete));
      if (gateIdx >= 0 && nextIdx > gateIdx && !hasCompletedRun) {
        args.showToast("Run the Live Mini-Run in Pipeline first so Steps 02-07 generate real masks and plots.", "info");
        setCoachIdx(gateIdx);
        args.setWorkspace("composer");
        return;
      }
      const clamped = Math.max(0, Math.min(steps.length - 1, nextIdx));
      setCoachIdx(clamped);
      const step = steps[clamped];
      if (step && !activeTutorial.is_screen_tour) args.setWorkspace(step.workspace);
    },
    [activeTutorial, hasCompletedRun, args],
  );

  const startScreenTour = useCallback(
    async (workspace: WorkspaceId) => {
      try {
        const tours = await fetchWorkspaceScreenTours();
        const wsSteps = tours[workspace] || [];
        if (wsSteps.length === 0) {
          args.showToast("No screen tour components registered for this workspace yet.", "info");
          return;
        }
        const tourTitle = getScreenTourTitle(workspace);
        const cohort: TutorialCohort = {
          tutorial_id: `screen_tour_${workspace}`,
          title: tourTitle,
          subtitle: "Interactive component-by-component guide for the current workspace",
          target_genus: "",
          bauplan_id: "",
          evolutionary_mode: "",
          estimated_minutes: 2,
          cover_image_uri: "",
          n_vouchers: 0,
          n_steps: wsSteps.length,
          n_chapters: 1,
          vouchers: [],
          coach_marks: wsSteps,
          chapters: [
            {
              chapter_id: wsSteps[0]?.chapter_id || workspace,
              chapter_num: 1,
              chapter_title: tourTitle,
              workspace,
              start_step_index: 0,
              step_count: wsSteps.length,
            },
          ],
          is_screen_tour: true,
        };
        setActiveTutorial(cohort);
        setCoachIdx(0);
        setTutorialCompleted(false);
      } catch (err) {
        args.showToast(`Failed to open Screen Tour: ${err instanceof Error ? err.message : String(err)}`, "error");
      }
    },
    [args],
  );

  const markRunCompleted = useCallback(() => {
    setHasCompletedRun(true);
    if (!activeTutorial || activeTutorial.is_screen_tour) return;
    const cur = activeTutorial.coach_marks[coachIdx];
    if (cur?.requires_run_complete && coachIdx + 1 < activeTutorial.coach_marks.length) {
      const nextStep = activeTutorial.coach_marks[coachIdx + 1];
      setCoachIdx(coachIdx + 1);
      if (nextStep) args.setWorkspace(nextStep.workspace);
    }
  }, [activeTutorial, coachIdx, args]);

  return {
    activeTutorial,
    setActiveTutorial,
    coachIdx,
    tutorialCompleted,
    setTutorialCompleted,
    completedTutorials,
    setCompletedTutorials,
    hasCompletedRun,
    setHasCompletedRun,
    startTutorial,
    startScreenTour,
    resetSandboxTutorial,
    exitSandboxTutorial,
    navigateCoach,
    markRunCompleted,
  };
}
