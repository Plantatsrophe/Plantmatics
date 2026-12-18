import { useCallback, useEffect, useMemo, useState } from "react";
import type { CoachMarkStep, SettingsTabId, TutorialCohort } from "../types/plantmatics";
import { dispatchTutorialUiAction } from "../utils/tutorialEvents";

export interface TutorialLiveSignals {
  harvesterSession: boolean;
  morphSession: boolean;
  ecologySession: boolean;
  genomicsSession: boolean;
  hasCompletedRun: boolean;
  hasCalibratedVoucher: boolean;
  hasVerifiedVoucher: boolean;
}

interface UseTutorialUiOrchestratorArgs {
  tutorial: TutorialCohort | null;
  stepIndex: number;
  completed: boolean;
  liveSignals: TutorialLiveSignals;
  onOpenSettingsTab?: (tab: SettingsTabId) => void;
  onCloseModals?: () => void;
}

export function useTutorialUiOrchestrator(args: UseTutorialUiOrchestratorArgs) {
  const { tutorial, stepIndex, completed, liveSignals, onOpenSettingsTab, onCloseModals } = args;
  const steps: CoachMarkStep[] = tutorial?.coach_marks || [];
  const curStep = steps[Math.min(stepIndex, Math.max(0, steps.length - 1))];

  const [visitedIndices, setVisitedIndices] = useState<number[]>([]);
  const [clickedTargets, setClickedTargets] = useState<Record<string, boolean>>({});
  const [skippedStepIds, setSkippedStepIds] = useState<Record<string, boolean>>({});

  // Reset per-tour tracking when switching tutorials or closing
  const tourKey = tutorial ? `${tutorial.tutorial_id}:${tutorial.is_screen_tour ? "tour" : "sandbox"}` : "";
  useEffect(() => {
    setVisitedIndices([]);
    setClickedTargets({});
    setSkippedStepIds({});
  }, [tourKey]);

  // Mark visited step indices
  useEffect(() => {
    if (!tutorial || completed) return;
    setVisitedIndices((prev) => (prev.includes(stepIndex) ? prev : [...prev, stepIndex]));
  }, [tutorial, stepIndex, completed]);

  // Automatic UI orchestration: switch sub-tabs, open Stage Gear popovers, open/close Settings modal
  useEffect(() => {
    if (!tutorial || completed || !curStep) return;
    const action = curStep.ui_action || {};

    if (action.open_settings_tab && onOpenSettingsTab) {
      onOpenSettingsTab(action.open_settings_tab);
    } else if (action.close_modals && onCloseModals) {
      onCloseModals();
    } else if (curStep.step_id !== "chrome_settings_modal" && document.querySelector('[data-testid="settings-modal"]')) {
      onCloseModals?.();
    }

    const hasWsAction =
      Boolean(action.tab) ||
      action.open_stage_gear !== undefined ||
      Boolean(action.ensure_sync) ||
      Boolean(action.execution_mode);

    if (!hasWsAction) return;

    const fire = () => dispatchTutorialUiAction(curStep.workspace, action);
    const t1 = window.setTimeout(fire, 60);
    const t2 = window.setTimeout(fire, 240);
    return () => {
      window.clearTimeout(t1);
      window.clearTimeout(t2);
    };
  }, [tutorial, completed, curStep?.step, curStep?.step_id, curStep?.workspace, onOpenSettingsTab, onCloseModals]);

  // Capture-phase click listener for live hands-on target interaction detection
  useEffect(() => {
    if (!tutorial || completed || !curStep?.hands_on?.target_testid) return;
    const expectedTid = curStep.hands_on.target_testid;
    const stepKey = curStep.step_id || String(curStep.step);

    function onDocumentClick(ev: MouseEvent) {
      const node = ev.target as HTMLElement | null;
      if (!node) return;
      if (node.closest(`[data-testid="${expectedTid}"]`)) {
        setClickedTargets((prev) => (prev[stepKey] ? prev : { ...prev, [stepKey]: true }));
      }
    }

    document.addEventListener("click", onDocumentClick, true);
    return () => document.removeEventListener("click", onDocumentClick, true);
  }, [tutorial, completed, curStep?.step, curStep?.step_id, curStep?.hands_on?.target_testid]);

  const isHandsOnSatisfied = useCallback(
    (step: CoachMarkStep | undefined): boolean => {
      if (!step?.hands_on) return true;
      const stepKey = step.step_id || String(step.step);
      if (step.requires_run_complete && !tutorial?.is_screen_tour) {
        return Boolean(liveSignals.hasCompletedRun);
      }
      if (clickedTargets[stepKey]) return true;
      const stateKey = step.hands_on.state_key as keyof TutorialLiveSignals | undefined;
      if (stateKey && Boolean(liveSignals[stateKey])) return true;
      return false;
    },
    [clickedTargets, liveSignals, tutorial?.is_screen_tour],
  );

  const curStepKey = curStep ? curStep.step_id || String(curStep.step) : "";
  const curHandsOnDone = isHandsOnSatisfied(curStep);
  const curHandsOnSkipped = Boolean(curStepKey && skippedStepIds[curStepKey]);
  const isRunGateStep = Boolean(curStep?.requires_run_complete && !tutorial?.is_screen_tour);
  const runGateLocked = isRunGateStep && !liveSignals.hasCompletedRun;

  // Earliest step index that gates subsequent chapters (Chapter 7 Step 7.6 in Sandbox mode)
  const runGateIndex = useMemo(() => {
    if (tutorial?.is_screen_tour) return -1;
    return steps.findIndex((s) => Boolean(s.requires_run_complete));
  }, [steps, tutorial?.is_screen_tour]);

  const canJumpToIndex = useCallback(
    (targetIdx: number): boolean => {
      if (runGateIndex < 0 || liveSignals.hasCompletedRun) return true;
      return targetIdx <= runGateIndex;
    },
    [runGateIndex, liveSignals.hasCompletedRun],
  );

  const skipCurrentHandsOn = useCallback(() => {
    if (!curStepKey || isRunGateStep) return;
    setSkippedStepIds((prev) => ({ ...prev, [curStepKey]: true }));
  }, [curStepKey, isRunGateStep]);

  return {
    visitedIndices,
    curHandsOnDone,
    curHandsOnSkipped,
    isRunGateStep,
    runGateLocked,
    runGateIndex,
    canJumpToIndex,
    skipCurrentHandsOn,
  };
}
