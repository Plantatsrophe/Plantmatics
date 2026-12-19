import { useLayoutEffect, useMemo, useRef, useState } from "react";
import {
  BookOpen,
  CheckCircle2,
  ChevronLeft,
  ChevronRight,
  Compass,
  GraduationCap,
  ListTree,
  Maximize2,
  Minimize2,
  MousePointerClick,
  Sparkles,
  X,
} from "lucide-react";
import { tr } from "../i18n/translations";
import type { CoachMarkStep, LocaleCode, TutorialCohort } from "../types/plantmatics";
import type { MeasuredRect } from "../utils/tutorialEvents";
import { TutorialSyllabusPopover } from "./TutorialSyllabusPopover";

type PlacementSide = "right" | "left" | "bottom" | "top" | "dock";

interface PopoverPos {
  top: number;
  left: number;
  side: PlacementSide;
  caretOffset: number;
}

interface TutorialPopoverCardProps {
  tutorial: TutorialCohort;
  stepIndex: number;
  completed: boolean;
  locale: LocaleCode;
  spotRect: MeasuredRect | null;
  minimized: boolean;
  visitedIndices: number[];
  curHandsOnDone: boolean;
  curHandsOnSkipped: boolean;
  isRunGateStep: boolean;
  runGateLocked: boolean;
  canJumpToIndex: (idx: number) => boolean;
  onToggleMinimize: () => void;
  onPrev: () => void;
  onNext: () => void;
  onSkipHandsOnAndNext: () => void;
  onJumpToStep: (idx: number) => void;
  onFinish: () => void;
  onDismiss: () => void;
}

function computeAnchoredPosition(
  spot: MeasuredRect | null,
  cardW: number,
  cardH: number,
): PopoverPos {
  const vw = window.innerWidth;
  const vh = window.innerHeight;
  const gap = 16;
  const margin = 14;
  const clamp = (v: number, lo: number, hi: number) => Math.max(lo, Math.min(hi, v));

  // Compact/narrow viewports or no target rect -> safe bottom-right floating dock
  if (!spot || vw < 860 || (spot.width > vw * 0.72 && spot.height > vh * 0.68)) {
    return {
      top: clamp(vh - cardH - margin, margin, vh - cardH - margin),
      left: clamp(vw - cardW - margin, margin, vw - cardW - margin),
      side: "dock",
      caretOffset: 0,
    };
  }

  const spaceRight = vw - (spot.left + spot.width) - margin;
  const spaceLeft = spot.left - margin;
  const spaceBottom = vh - (spot.top + spot.height) - margin;
  const spaceTop = spot.top - margin;

  const spotMidY = spot.top + spot.height / 2;
  const spotMidX = spot.left + spot.width / 2;
  const isTopBarTarget = spot.top < 58 && spot.height < 64;
  const sideMinTop = spot.top >= 56 ? 68 : margin;

  // For top-bar controls, always prefer dropping directly below the top bar so neighboring
  // top-bar buttons and Option B anatomy callout pins stay 100% unobstructed.
  if (isTopBarTarget && spaceBottom >= cardH + gap) {
    const left = clamp(spotMidX - cardW / 2, margin, vw - cardW - margin);
    const top = spot.top + spot.height + gap;
    return { top, left, side: "bottom", caretOffset: clamp(spotMidX - left, 28, cardW - 28) };
  }

  if (spaceRight >= cardW + gap) {
    const top = clamp(spotMidY - cardH / 2, sideMinTop, vh - cardH - margin);
    const left = spot.left + spot.width + gap;
    return { top, left, side: "right", caretOffset: clamp(spotMidY - top, 28, cardH - 28) };
  }
  if (spaceLeft >= cardW + gap) {
    const top = clamp(spotMidY - cardH / 2, sideMinTop, vh - cardH - margin);
    const left = spot.left - cardW - gap;
    return { top, left, side: "left", caretOffset: clamp(spotMidY - top, 28, cardH - 28) };
  }
  if (spaceBottom >= cardH + gap) {
    const left = clamp(spotMidX - cardW / 2, margin, vw - cardW - margin);
    const top = spot.top + spot.height + gap;
    return { top, left, side: "bottom", caretOffset: clamp(spotMidX - left, 28, cardW - 28) };
  }
  if (spaceTop >= cardH + gap) {
    const left = clamp(spotMidX - cardW / 2, margin, vw - cardW - margin);
    const top = spot.top - cardH - gap;
    return { top, left, side: "top", caretOffset: clamp(spotMidX - left, 28, cardW - 28) };
  }

  // Fallback: pick whichever corner overlaps least with spot center
  const dockLeft = spotMidX > vw / 2 ? margin : vw - cardW - margin;
  const dockTop = spotMidY > vh / 2 ? margin + 52 : vh - cardH - margin;
  return {
    top: clamp(dockTop, margin, vh - cardH - margin),
    left: clamp(dockLeft, margin, vw - cardW - margin),
    side: "dock",
    caretOffset: 0,
  };
}

export function TutorialPopoverCard(props: TutorialPopoverCardProps) {
  const { tutorial, stepIndex, completed, locale, spotRect, minimized } = props;
  const steps: CoachMarkStep[] = tutorial.coach_marks || [];
  const cur = steps[Math.min(stepIndex, Math.max(0, steps.length - 1))];
  const isLast = stepIndex >= steps.length - 1;
  const isScreenTour = Boolean(tutorial.is_screen_tour);

  const [syllabusOpen, setSyllabusOpen] = useState(false);
  const cardRef = useRef<HTMLElement>(null);
  const [cardDims, setCardDims] = useState({ w: 420, h: 410 });

  useLayoutEffect(() => {
    const el = cardRef.current;
    if (!el || minimized) return;
    const r = el.getBoundingClientRect();
    if (r.width > 80 && r.height > 80) {
      setCardDims((prev) =>
        Math.abs(prev.w - r.width) > 4 || Math.abs(prev.h - r.height) > 4
          ? { w: r.width, h: r.height }
          : prev,
      );
    }
  }, [stepIndex, completed, minimized, cur?.step_id, props.curHandsOnDone]);

  const pos = useMemo(
    () => computeAnchoredPosition(spotRect, cardDims.w, cardDims.h),
    [spotRect, cardDims.w, cardDims.h],
  );

  const totalChapters = tutorial.chapters?.length || 1;
  const pct = steps.length ? Math.round(((stepIndex + 1) / steps.length) * 100) : 100;
  const hasHandsOn = Boolean(cur?.hands_on);
  const handsOnBlocking =
    !completed && hasHandsOn && !props.curHandsOnDone && !props.curHandsOnSkipped && !isScreenTour;
  const nextDisabled = props.runGateLocked || handsOnBlocking;

  if (minimized && !completed) {
    return (
      <section
        className="tutorial-minimized-pill"
        data-tutorial-overlay="1"
        aria-label="Minimized Tutorial Guide"
        data-testid="coach-mark-bar"
      >
        <GraduationCap size={16} color="var(--accent-botanical)" aria-hidden="true" />
        <span data-testid="coach-step-title" style={{ fontWeight: 650, fontSize: 12.5 }}>
          {stepIndex + 1}/{steps.length}: {cur?.title}
        </span>
        <button
          type="button"
          className="btn btn-primary"
          style={{ padding: "3px 9px", fontSize: 11.5 }}
          data-testid="coach-minimize-btn"
          onClick={props.onToggleMinimize}
        >
          <Maximize2 size={12} /> Expand Guide
        </button>
        <button
          type="button"
          className="icon-btn"
          data-testid="coach-close-btn"
          aria-label="Dismiss tutorial guide"
          onClick={props.onDismiss}
        >
          <X size={14} />
        </button>
      </section>
    );
  }

  return (
    <section
      ref={cardRef}
      className={`tutorial-popover-card placement-${pos.side}`}
      data-tutorial-overlay="1"
      aria-label={isScreenTour ? "Interactive Screen Tour Guide" : "Interactive Sandbox Tutorial Guide"}
      data-testid="coach-mark-bar"
      style={{ top: pos.top, left: pos.left }}
      onClick={(e) => e.stopPropagation()}
    >
      {pos.side !== "dock" && (
        <span
          className={`tutorial-popover-caret caret-${pos.side}`}
          style={
            pos.side === "right" || pos.side === "left"
              ? { top: pos.caretOffset }
              : { left: pos.caretOffset }
          }
          aria-hidden="true"
        />
      )}

      <div className="tutorial-popover-header">
        <div style={{ display: "flex", alignItems: "center", gap: 7, minWidth: 0 }}>
          {completed ? (
            <CheckCircle2 size={17} color="var(--stream-pass)" aria-hidden="true" />
          ) : isScreenTour ? (
            <Compass size={17} color="var(--stream-info)" aria-hidden="true" />
          ) : (
            <GraduationCap size={17} color="var(--accent-botanical)" aria-hidden="true" />
          )}
          <span className="tutorial-chapter-pill" data-testid="tutorial-chapter-pill">
            {isScreenTour
              ? `Screen Tour · ${stepIndex + 1}/${steps.length}`
              : `Ch. ${cur?.chapter_num || 1}/${totalChapters} · Step ${stepIndex + 1}/${steps.length}`}
          </span>
          {!completed && cur?.pin_num ? (
            <span className="tutorial-pin-mini mono-num">Pin {cur.pin_num}</span>
          ) : null}
        </div>

        <div style={{ display: "flex", alignItems: "center", gap: 4, flexShrink: 0 }}>
          {!completed && (
            <button
              type="button"
              className={`icon-btn ${syllabusOpen ? "active" : ""}`}
              data-testid="tutorial-syllabus-toggle"
              title="Open Chapter & Component Map"
              aria-label="Open Chapter and Component Map"
              aria-expanded={syllabusOpen}
              onClick={() => setSyllabusOpen((v) => !v)}
            >
              <ListTree size={14} />
            </button>
          )}
          {!completed && (
            <button
              type="button"
              className="icon-btn"
              data-testid="coach-minimize-btn"
              title="Minimize guide while interacting"
              aria-label="Minimize tutorial guide"
              onClick={props.onToggleMinimize}
            >
              <Minimize2 size={13} />
            </button>
          )}
          <button
            type="button"
            className="icon-btn"
            data-testid="coach-close-btn"
            aria-label="Dismiss tutorial guide"
            onClick={props.onDismiss}
          >
            <X size={14} />
          </button>
        </div>
      </div>

      <div className="tutorial-progress-strip">
        <div className="tutorial-progress-track">
          <div className="tutorial-progress-fill" style={{ width: `${completed ? 100 : pct}%` }} />
        </div>
        <div
          className="stepper-dots"
          data-testid="coach-stepper-dots"
          aria-label={`Step ${stepIndex + 1} of ${steps.length}`}
        >
          {steps.slice(0, 14).map((s, i) => (
            <span
              key={s.step}
              className={`stepper-dot ${completed || i < stepIndex ? "done" : i === stepIndex ? "current" : ""}`}
            />
          ))}
        </div>
      </div>

      <TutorialSyllabusPopover
        open={syllabusOpen && !completed}
        steps={steps}
        chapters={tutorial.chapters || []}
        currentIndex={stepIndex}
        visitedIndices={props.visitedIndices}
        canJumpToIndex={props.canJumpToIndex}
        onJumpToStep={props.onJumpToStep}
        onClose={() => setSyllabusOpen(false)}
      />

      <div className="tutorial-popover-body">
        {completed ? (
          <div style={{ display: "grid", gap: 8 }}>
            <div style={{ fontWeight: 700, fontSize: 15 }} data-testid="tutorial-completed-banner">
              {tr(locale, "tutorialComplete")}: {tutorial.title}
            </div>
            <p className="muted" style={{ margin: 0, fontSize: 12.5, lineHeight: 1.5 }}>
              You inspected every workspace, sub-tab, statistical guardrail, and export format. Use{" "}
              <strong>Tour Screen</strong> in the top bar anytime inside a Live Study to revisit any panel.
            </p>
          </div>
        ) : (
          cur && (
            <>
              {cur.chapter_title && (
                <div className="tutorial-chapter-subtitle">{cur.chapter_title}</div>
              )}
              <h3 className="tutorial-step-heading" data-testid="coach-step-title">
                {stepIndex + 1}. {cur.title}
              </h3>

              <p className="tutorial-what-text">{cur.what_it_is || cur.body}</p>

              {cur.controls_explained && cur.controls_explained.length > 0 && (
                <div className="tutorial-section-box" data-testid="tutorial-controls-list">
                  <div className="tutorial-section-label">
                    <Sparkles size={12} /> Every Control Explained
                  </div>
                  <ul className="tutorial-controls-ul">
                    {cur.controls_explained.map((item) => (
                      <li key={item.label}>
                        <strong>{item.label}:</strong> {item.detail}
                      </li>
                    ))}
                  </ul>
                </div>
              )}

              {cur.why_it_matters && (
                <div className="tutorial-why-box">
                  <div className="tutorial-section-label">
                    <BookOpen size={12} /> Why It Matters Scientifically
                  </div>
                  <p style={{ margin: 0, fontSize: 12, lineHeight: 1.48 }}>{cur.why_it_matters}</p>
                </div>
              )}

              {!isScreenTour && cur.cohort_note && (
                <div className="tutorial-cohort-box" data-testid="tutorial-cohort-note">
                  <div className="tutorial-section-label" style={{ color: "var(--accent-type-gold)" }}>
                    In This Cohort ({tutorial.target_genus})
                  </div>
                  <p style={{ margin: 0, fontSize: 12, lineHeight: 1.48 }}>{cur.cohort_note}</p>
                </div>
              )}

              {cur.hands_on && (
                <div
                  className={`tutorial-handson-banner ${props.curHandsOnDone ? "done" : ""}`}
                  data-testid="tutorial-handson-banner"
                >
                  <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 6 }}>
                    <span style={{ display: "inline-flex", alignItems: "center", gap: 6, fontWeight: 700, fontSize: 11.5 }}>
                      {props.curHandsOnDone ? (
                        <>
                          <CheckCircle2 size={14} color="var(--stream-pass)" />
                          <span data-testid="tutorial-handson-done">Action Completed</span>
                        </>
                      ) : (
                        <>
                          <MousePointerClick size={14} color="var(--stream-info)" />
                          <span>{props.isRunGateStep ? "Mandatory Live Run" : "Try It Live Inside Spotlight"}</span>
                        </>
                      )}
                    </span>
                    {!props.curHandsOnDone && !props.isRunGateStep && !isScreenTour && (
                      <button
                        type="button"
                        className="tutorial-skip-link"
                        data-testid="tutorial-skip-handson-btn"
                        onClick={props.onSkipHandsOnAndNext}
                      >
                        Skip hands-on
                      </button>
                    )}
                  </div>
                  <p style={{ margin: "4px 0 0", fontSize: 12, lineHeight: 1.45 }}>
                    {cur.hands_on.prompt}
                  </p>
                </div>
              )}
            </>
          )
        )}
      </div>

      {!completed && (
        <div className="tutorial-popover-footer">
          <button
            type="button"
            className="btn btn-ghost"
            data-testid="coach-prev-btn"
            disabled={stepIndex <= 0}
            onClick={props.onPrev}
          >
            <ChevronLeft size={14} /> Back
          </button>

          <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
            {isLast ? (
              <button
                type="button"
                className="btn btn-primary"
                data-testid="coach-finish-btn"
                onClick={props.onFinish}
              >
                Finish Tour
              </button>
            ) : (
              <button
                type="button"
                className="btn btn-primary"
                data-testid="coach-next-btn"
                disabled={nextDisabled}
                title={
                  props.runGateLocked
                    ? "Complete the Live Mini-Run in Pipeline first"
                    : handsOnBlocking
                      ? "Try the highlighted control above, or click Skip hands-on"
                      : undefined
                }
                onClick={props.onNext}
              >
                {props.runGateLocked ? (
                  "Run Live Mini-Run First"
                ) : handsOnBlocking ? (
                  "Do Action Above"
                ) : (
                  <>
                    Next Step <ChevronRight size={14} />
                  </>
                )}
              </button>
            )}
          </div>
        </div>
      )}
    </section>
  );
}
