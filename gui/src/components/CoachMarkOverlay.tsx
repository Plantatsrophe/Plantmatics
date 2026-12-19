import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { useTutorialUiOrchestrator, type TutorialLiveSignals } from "../hooks/useTutorialUiOrchestrator";
import type { CoachMarkStep, LocaleCode, SettingsTabId, TutorialCohort } from "../types/plantmatics";
import { findStepElement, measureElementRect, type MeasuredRect } from "../utils/tutorialEvents";
import { TutorialPopoverCard } from "./TutorialPopoverCard";
import { TutorialSpotlightSvg, type ScreenGroupPin } from "./TutorialSpotlightSvg";

const EMPTY_STEPS: CoachMarkStep[] = [];

export interface CoachMarkOverlayProps {
  tutorial: TutorialCohort | null;
  stepIndex: number;
  completed: boolean;
  hasCompletedRun?: boolean;
  liveSignals?: Partial<TutorialLiveSignals>;
  locale: LocaleCode;
  onPrev: () => void;
  onNext: () => void;
  onJumpToStep?: (idx: number) => void;
  onOpenSettingsTab?: (tab: SettingsTabId) => void;
  onCloseModals?: () => void;
  onFinish: () => void;
  onDismiss: () => void;
}

function sameRect(a: MeasuredRect | null, b: MeasuredRect | null): boolean {
  if (a === b) return true;
  if (!a || !b) return false;
  return (
    Math.abs(a.top - b.top) < 1 &&
    Math.abs(a.left - b.left) < 1 &&
    Math.abs(a.width - b.width) < 1 &&
    Math.abs(a.height - b.height) < 1
  );
}

function samePins(a: ScreenGroupPin[], b: ScreenGroupPin[]): boolean {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i += 1) {
    const x = a[i];
    const y = b[i];
    if (
      x.stepIndex !== y.stepIndex ||
      x.isCurrent !== y.isCurrent ||
      x.isVisited !== y.isVisited ||
      x.locked !== y.locked ||
      Math.abs(x.left - y.left) >= 1 ||
      Math.abs(x.top - y.top) >= 1
    ) {
      return false;
    }
  }
  return true;
}

function isInsideTutorialOverlay(node: Node | null): boolean {
  if (!node) return false;
  const el = node.nodeType === Node.ELEMENT_NODE ? (node as HTMLElement) : node.parentElement;
  return Boolean(el?.closest?.('[data-tutorial-overlay="1"]'));
}

export function CoachMarkOverlay(props: CoachMarkOverlayProps) {
  if (!props.tutorial) return null;
  return <CoachMarkOverlayActive {...props} tutorial={props.tutorial} />;
}

function CoachMarkOverlayActive(props: CoachMarkOverlayProps & { tutorial: TutorialCohort }) {
  const [spotRect, setSpotRect] = useState<MeasuredRect | null>(null);
  const [pins, setPins] = useState<ScreenGroupPin[]>([]);
  const [minimized, setMinimized] = useState(false);

  const steps: CoachMarkStep[] = props.tutorial.coach_marks || EMPTY_STEPS;
  const cur = steps[Math.min(props.stepIndex, Math.max(0, steps.length - 1))];
  const isLast = props.stepIndex >= steps.length - 1;

  const actionsRef = useRef({
    onPrev: props.onPrev,
    onNext: props.onNext,
    onFinish: props.onFinish,
    onDismiss: props.onDismiss,
  });
  actionsRef.current = {
    onPrev: props.onPrev,
    onNext: props.onNext,
    onFinish: props.onFinish,
    onDismiss: props.onDismiss,
  };

  const harv = Boolean(props.liveSignals?.harvesterSession);
  const morph = Boolean(props.liveSignals?.morphSession);
  const eco = Boolean(props.liveSignals?.ecologySession);
  const geno = Boolean(props.liveSignals?.genomicsSession);
  const runDone = Boolean(props.hasCompletedRun || props.liveSignals?.hasCompletedRun);
  const calDone = Boolean(props.liveSignals?.hasCalibratedVoucher);
  const verDone = Boolean(props.liveSignals?.hasVerifiedVoucher);

  const signals = useMemo<TutorialLiveSignals>(
    () => ({
      harvesterSession: harv,
      morphSession: morph,
      ecologySession: eco,
      genomicsSession: geno,
      hasCompletedRun: runDone,
      hasCalibratedVoucher: calDone,
      hasVerifiedVoucher: verDone,
    }),
    [harv, morph, eco, geno, runDone, calDone, verDone],
  );

  const orch = useTutorialUiOrchestrator({
    tutorial: props.tutorial,
    stepIndex: props.stepIndex,
    completed: props.completed,
    liveSignals: signals,
    onOpenSettingsTab: props.onOpenSettingsTab,
    onCloseModals: props.onCloseModals,
  });

  useEffect(() => {
    setMinimized(false);
  }, [props.tutorial.tutorial_id, props.stepIndex]);

  const recomputeGeometry = useCallback(
    (scrollIntoView: boolean) => {
      if (props.completed || !cur) {
        setSpotRect((prev) => (prev === null ? prev : null));
        setPins((prev) => (prev.length === 0 ? prev : []));
        return;
      }
      const el = findStepElement(cur);
      if (el && scrollIntoView) {
        const r = el.getBoundingClientRect();
        if (r.top < 16 || r.bottom > window.innerHeight - 16 || r.left < 8 || r.right > window.innerWidth - 8) {
          el.scrollIntoView({ block: "nearest", inline: "nearest", behavior: "smooth" });
        }
      }
      const nextSpot = measureElementRect(el, 5);
      setSpotRect((prev) => (sameRect(prev, nextSpot) ? prev : nextSpot));

      const groupKey = cur.screen_group;
      if (!groupKey) {
        setPins((prev) => (prev.length === 0 ? prev : []));
        return;
      }
      const placed: ScreenGroupPin[] = [];
      steps.forEach((st, idx) => {
        if (st.screen_group !== groupKey || st.workspace !== cur.workspace) return;
        const targetEl = findStepElement(st);
        const rect = measureElementRect(targetEl, 2);
        if (!rect) return;
        let pinLeft = Math.max(8, Math.min(window.innerWidth - 32, rect.left - 10));
        let pinTop = Math.max(8, Math.min(window.innerHeight - 32, rect.top - 10));
        for (const prev of placed) {
          if (Math.abs(prev.left - pinLeft) < 26 && Math.abs(prev.top - pinTop) < 26) {
            pinLeft = Math.min(window.innerWidth - 32, prev.left + 28);
          }
        }
        placed.push({
          stepIndex: idx,
          step: st,
          pinNum: st.pin_num || idx + 1,
          left: pinLeft,
          top: pinTop,
          isCurrent: idx === props.stepIndex,
          isVisited: orch.visitedIndices.includes(idx),
          locked: !orch.canJumpToIndex(idx),
        });
      });
      setPins((prev) => (samePins(prev, placed) ? prev : placed));
    },
    [props.completed, cur, steps, props.stepIndex, orch.visitedIndices, orch.canJumpToIndex],
  );

  useEffect(() => {
    if (props.completed || !cur) {
      setSpotRect((prev) => (prev === null ? prev : null));
      setPins((prev) => (prev.length === 0 ? prev : []));
      return;
    }
    let debounceId = 0;
    const scheduleRefresh = () => {
      if (debounceId) return;
      debounceId = window.setTimeout(() => {
        debounceId = 0;
        recomputeGeometry(false);
      }, 140);
    };
    const t1 = window.setTimeout(() => recomputeGeometry(true), 90);
    const t2 = window.setTimeout(() => recomputeGeometry(false), 360);
    const t3 = window.setTimeout(() => recomputeGeometry(false), 780);
    window.addEventListener("resize", scheduleRefresh);
    window.addEventListener("scroll", scheduleRefresh, { capture: true, passive: true });
    const obs = new MutationObserver((records) => {
      const relevant = records.some((rec) => !isInsideTutorialOverlay(rec.target));
      if (relevant) scheduleRefresh();
    });
    obs.observe(document.body, { childList: true, subtree: true, attributes: false });
    return () => {
      if (debounceId) window.clearTimeout(debounceId);
      window.clearTimeout(t1);
      window.clearTimeout(t2);
      window.clearTimeout(t3);
      window.removeEventListener("resize", scheduleRefresh);
      window.removeEventListener("scroll", scheduleRefresh, true);
      obs.disconnect();
    };
  }, [props.completed, cur, recomputeGeometry]);

  const handsOnBlocksKey =
    Boolean(cur?.hands_on) && !orch.curHandsOnDone && !orch.curHandsOnSkipped && !props.tutorial.is_screen_tour;

  useEffect(() => {
    if (props.completed) return;
    function onKey(e: KeyboardEvent) {
      const target = e.target as HTMLElement | null;
      const tag = target?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || target?.isContentEditable) return;
      if (e.key === "Escape") {
        actionsRef.current.onDismiss();
        return;
      }
      const inPopover = Boolean(target?.closest?.(".tutorial-popover-card, .tutorial-syllabus-popover"));
      const onNeutralBody = !target || target === document.body;
      if (!e.altKey && !inPopover && !onNeutralBody) return;
      if (e.key === "ArrowRight") {
        if (orch.runGateLocked || handsOnBlocksKey) return;
        e.preventDefault();
        if (isLast) actionsRef.current.onFinish();
        else actionsRef.current.onNext();
      } else if (e.key === "ArrowLeft" && props.stepIndex > 0) {
        e.preventDefault();
        actionsRef.current.onPrev();
      }
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [props.completed, props.stepIndex, isLast, orch.runGateLocked, handsOnBlocksKey]);

  const handleJump = (idx: number) => {
    if (props.onJumpToStep) props.onJumpToStep(idx);
    else if (idx > props.stepIndex) props.onNext();
    else if (idx < props.stepIndex) props.onPrev();
  };

  return (
    <>
      {!props.completed && (
        <TutorialSpotlightSvg spotRect={spotRect} pins={pins} minimized={minimized} onJumpToStep={handleJump} />
      )}
      <TutorialPopoverCard
        tutorial={props.tutorial}
        stepIndex={props.stepIndex}
        completed={props.completed}
        locale={props.locale}
        spotRect={spotRect}
        minimized={minimized}
        visitedIndices={orch.visitedIndices}
        curHandsOnDone={orch.curHandsOnDone}
        curHandsOnSkipped={orch.curHandsOnSkipped}
        isRunGateStep={orch.isRunGateStep}
        runGateLocked={orch.runGateLocked}
        canJumpToIndex={orch.canJumpToIndex}
        onToggleMinimize={() => setMinimized((m) => !m)}
        onPrev={props.onPrev}
        onNext={props.onNext}
        onSkipHandsOnAndNext={() => {
          orch.skipCurrentHandsOn();
          props.onNext();
        }}
        onJumpToStep={handleJump}
        onFinish={props.onFinish}
        onDismiss={() => {
          props.onCloseModals?.();
          props.onDismiss();
        }}
      />
    </>
  );
}
