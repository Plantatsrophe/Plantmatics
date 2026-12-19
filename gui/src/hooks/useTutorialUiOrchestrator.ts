import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import type { CoachMarkStep, SettingsTabId, TutorialCohort } from "../types/plantmatics";
import { dispatchTutorialUiAction } from "../utils/tutorialEvents";

const EMPTY_STEPS: CoachMarkStep[] = [];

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
  const steps: CoachMarkStep[] = tutorial?.coach_marks || EMPTY_STEPS;
  const curStep = steps[Math.min(stepIndex, Math.max(0, steps.length - 1))];

  const openSettingsRef = useRef(onOpenSettingsTab);
  openSettingsRef.current = onOpenSettingsTab;
  const closeModalsRef = useRef(onCloseModals);
  closeModalsRef.current = onCloseModals;

  const [visitedIndices, setVisitedIndices] = useState<number[]>([]);
  const [clickedTargets, setClickedTargets] = useState<Record<string, boolean>>({});
  const [skippedStepIds, setSkippedStepIds] = useState<Record<string, boolean>>({});

  // Reset per-tour tracking when switching tutorials or closing
  const tourKey = tutorial ? `${tutorial.tutorial_id}:${tutorial.is_screen_tour ? "tour" : "sandbox"}` : "";
  useEffect(() => {
    setVisitedIndices((prev) => (prev.length === 0 ? prev : []));
    setClickedTargets((prev) => (Object.keys(prev).length === 0 ? prev : {}));
    setSkippedStepIds((prev) => (Object.keys(prev).length === 0 ? prev : {}));
  }, [tourKey]);

  // Mark visited step indices
  useEffect(() => {
    if (!tourKey || completed) return;
    setVisitedIndices((prev) => (prev.includes(stepIndex) ? prev : [...prev, stepIndex]));
  }, [tourKey, stepIndex, completed]);

  // Automatic UI orchestration: switch sub-tabs, open Stage Gear popovers, open/close Settings modal
  const stepNum = curStep?.step ?? -1;
  const stepId = curStep?.step_id ?? "";
  const stepWs = curStep?.workspace;
  const curActionRef = useRef(curStep?.ui_action);
  curActionRef.current = curStep?.ui_action;

  useEffect(() => {
    if (!tourKey || completed || !stepWs) return;
    const action = curActionRef.current || {};
    const settingsOpen = Boolean(document.querySelector('[data-testid="settings-modal"]'));

    if (action.open_settings_tab) {
      openSettingsRef.current?.(action.open_settings_tab);
    } else if ((action.close_modals || stepId !== "chrome_settings_modal") && settingsOpen) {
      closeModalsRef.current?.();
    }

    const hasWsAction =
      Boolean(action.tab) ||
      action.open_stage_gear !== undefined ||
      Boolean(action.ensure_sync) ||
      Boolean(action.execution_mode);

    if (!hasWsAction) return;

    const fire = () => dispatchTutorialUiAction(stepWs, action);
    const t1 = window.setTimeout(fire, 60);
    const t2 = window.setTimeout(fire, 240);
    const t3 = window.setTimeout(fire, 560);
    return () => {
      window.clearTimeout(t1);
      window.clearTimeout(t2);
      window.clearTimeout(t3);
    };
  }, [tourKey, completed, stepIndex, stepNum, stepId, stepWs]);

  // Capture-phase click listener for live hands-on target interaction detection
  const handsOnTid = curStep?.hands_on?.target_testid || "";
  useEffect(() => {
    if (!tourKey || completed || !handsOnTid) return;
    const stepKey = stepId || String(stepNum);

    function onDocumentClick(ev: MouseEvent) {
      const node = ev.target as HTMLElement | null;
      if (!node) return;
      if (node.closest(`[data-testid="${handsOnTid}"]`)) {
        setClickedTargets((prev) => (prev[stepKey] ? prev : { ...prev, [stepKey]: true }));
      }
    }

    document.addEventListener("click", onDocumentClick, true);
    return () => document.removeEventListener("click", onDocumentClick, true);
  }, [tourKey, completed, stepNum, stepId, handsOnTid]);

  const isScreenTour = Boolean(tutorial?.is_screen_tour);

  const isHandsOnSatisfied = useCallback(
    (step: CoachMarkStep | undefined): boolean => {
      if (!step?.hands_on) return true;
      const stepKey = step.step_id || String(step.step);
      if (step.requires_run_complete && !isScreenTour) {
        return Boolean(liveSignals.hasCompletedRun);
      }
      if (clickedTargets[stepKey]) return true;
      const stateKey = step.hands_on.state_key as keyof TutorialLiveSignals | undefined;
      if (stateKey && Boolean(liveSignals[stateKey])) return true;
      return false;
    },
    [clickedTargets, liveSignals, isScreenTour],
  );

  const curStepKey = curStep ? curStep.step_id || String(curStep.step) : "";
  const curHandsOnDone = isHandsOnSatisfied(curStep);
  const curHandsOnSkipped = Boolean(curStepKey && skippedStepIds[curStepKey]);
  const isRunGateStep = Boolean(curStep?.requires_run_complete && !isScreenTour);
  const runGateLocked = isRunGateStep && !liveSignals.hasCompletedRun;

  // Earliest step index that gates subsequent chapters (Chapter 7 Step 7.6 in Sandbox mode)
  const runGateIndex = useMemo(() => {
    if (isScreenTour) return -1;
    return steps.findIndex((s) => Boolean(s.requires_run_complete));
  }, [steps, isScreenTour]);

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
