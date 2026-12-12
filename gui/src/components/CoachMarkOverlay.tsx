import { useEffect, useState } from "react";
import { CheckCircle2, ChevronLeft, ChevronRight, GraduationCap, X } from "lucide-react";
import { tr } from "../i18n/translations";
import type { CoachMarkStep, LocaleCode, TutorialCohort } from "../types/plantmatics";

interface CoachMarkOverlayProps {
  tutorial: TutorialCohort | null;
  stepIndex: number;
  completed: boolean;
  locale: LocaleCode;
  onPrev: () => void;
  onNext: () => void;
  onFinish: () => void;
  onDismiss: () => void;
}

const TARGET_FALLBACKS: Record<string, string[]> = {
  composer_flow: ["composer-flow", "composer-parallel-lane"],
  voucher_filmstrip: ["voucher-filmstrip"],
  caliper_tool: ["caliper-tool-btn"],
  evidence_pills: ["evidence-pills"],
  brushing_plot: ["brushing-plot"],
  export_monograph: ["export-monograph-btn", "hybrid-reading-sheet"],
};

export function CoachMarkOverlay(props: CoachMarkOverlayProps) {
  const [spotRect, setSpotRect] = useState<{ top: number; left: number; width: number; height: number } | null>(null);
  const steps: CoachMarkStep[] = props.tutorial?.coach_marks || [];
  const cur = steps[Math.min(props.stepIndex, Math.max(0, steps.length - 1))];
  const isLast = props.stepIndex >= steps.length - 1;

  useEffect(() => {
    if (!props.tutorial || props.completed || !cur) {
      setSpotRect(null);
      return;
    }
    const candidates = [cur.target, ...(TARGET_FALLBACKS[cur.target] || [])];
    const measure = () => {
      for (const tid of candidates) {
        const el = document.querySelector<HTMLElement>(`[data-testid="${tid}"]`);
        if (el) {
          const r = el.getBoundingClientRect();
          if (r.width > 12 && r.height > 12) {
            setSpotRect({ top: r.top - 4, left: r.left - 4, width: r.width + 8, height: r.height + 8 });
            return;
          }
        }
      }
      setSpotRect(null);
    };
    const tid = window.setTimeout(measure, 80);
    window.addEventListener("resize", measure);
    return () => {
      window.clearTimeout(tid);
      window.removeEventListener("resize", measure);
    };
  }, [props.tutorial, props.stepIndex, props.completed, cur]);

  useEffect(() => {
    if (!props.tutorial || props.completed) return;
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT") return;
      if (e.key === "ArrowRight") {
        if (isLast) props.onFinish();
        else props.onNext();
      } else if (e.key === "ArrowLeft" && props.stepIndex > 0) {
        props.onPrev();
      } else if (e.key === "Escape") {
        props.onDismiss();
      }
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [props.tutorial, props.completed, props.stepIndex, isLast, props.onNext, props.onPrev, props.onFinish, props.onDismiss]);

  if (!props.tutorial) return null;

  return (
    <>
      {spotRect && !props.completed && (
        <div
          className="tutorial-spotlight-ring"
          data-testid="tutorial-spotlight-ring"
          style={{ top: spotRect.top, left: spotRect.left, width: spotRect.width, height: spotRect.height }}
        />
      )}
      <section
        className="coach-bar"
        aria-label="Interactive Sandbox Tutorial Guide"
        data-testid="coach-mark-bar"
      >
        <div style={{ display: "flex", alignItems: "center", gap: 12 }}>
          {props.completed ? (
            <CheckCircle2 size={20} color="var(--stream-pass)" aria-hidden="true" />
          ) : (
            <GraduationCap size={20} color="var(--stream-info)" aria-hidden="true" />
          )}
          <div>
            <div className="stepper-dots" data-testid="coach-stepper-dots" aria-label={`Step ${props.stepIndex + 1} of ${steps.length}`}>
              {steps.map((s, i) => (
                <span
                  key={s.step}
                  className={`stepper-dot ${props.completed || i < props.stepIndex ? "done" : i === props.stepIndex ? "current" : ""}`}
                />
              ))}
            </div>
            <div style={{ fontWeight: 650, fontSize: 13.5 }}>
              {props.completed ? (
                <span data-testid="tutorial-completed-banner">
                  {tr(props.locale, "tutorialComplete")}: {props.tutorial.title}
                </span>
              ) : (
                <span data-testid="coach-step-title">
                  {props.stepIndex + 1}. {cur?.title}
                </span>
              )}
            </div>
            {!props.completed && cur && (
              <div className="muted" style={{ fontSize: 12 }}>
                {cur.body}
              </div>
            )}
          </div>
        </div>

        <div style={{ display: "flex", alignItems: "center", gap: 8, flexShrink: 0 }}>
          {!props.completed && (
            <>
              <button
                type="button"
                className="btn btn-ghost"
                data-testid="coach-prev-btn"
                disabled={props.stepIndex <= 0}
                onClick={props.onPrev}
              >
                <ChevronLeft size={14} /> Back
              </button>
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
                  onClick={props.onNext}
                >
                  Next Step <ChevronRight size={14} />
                </button>
              )}
            </>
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
      </section>
    </>
  );
}
