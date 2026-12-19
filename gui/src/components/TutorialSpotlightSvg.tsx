import { Check } from "lucide-react";
import type { CoachMarkStep } from "../types/plantmatics";
import type { MeasuredRect } from "../utils/tutorialEvents";

export interface ScreenGroupPin {
  stepIndex: number;
  step: CoachMarkStep;
  pinNum: number;
  left: number;
  top: number;
  isCurrent: boolean;
  isVisited: boolean;
  locked: boolean;
}

interface TutorialSpotlightSvgProps {
  spotRect: MeasuredRect | null;
  pins: ScreenGroupPin[];
  minimized: boolean;
  onJumpToStep: (idx: number) => void;
}

export function TutorialSpotlightSvg(props: TutorialSpotlightSvgProps) {
  const { spotRect, pins, minimized, onJumpToStep } = props;
  const vw = typeof window !== "undefined" ? window.innerWidth : 1440;
  const vh = typeof window !== "undefined" ? window.innerHeight : 900;
  const cutTop = spotRect ? Math.max(0, Math.min(vh, Math.round(spotRect.top))) : 0;
  const cutLeft = spotRect ? Math.max(0, Math.min(vw, Math.round(spotRect.left))) : 0;
  const cutRight = spotRect ? Math.max(cutLeft, Math.min(vw, Math.round(spotRect.left + spotRect.width))) : 0;
  const cutBottom = spotRect ? Math.max(cutTop, Math.min(vh, Math.round(spotRect.top + spotRect.height))) : 0;
  const midH = Math.max(0, cutBottom - cutTop);

  return (
    <div data-tutorial-overlay="1" style={{ pointerEvents: "none" }}>
      {!minimized && (
        <div
          className={`tutorial-dim-backdrop ${spotRect ? "has-cutout" : "no-cutout"}`}
          data-testid="tutorial-dim-backdrop"
          aria-hidden="true"
        >
          {spotRect && (
            <>
              <div className="tutorial-dim-strip" style={{ top: 0, left: 0, right: 0, height: cutTop }} />
              <div className="tutorial-dim-strip" style={{ top: cutBottom, left: 0, right: 0, bottom: 0 }} />
              <div className="tutorial-dim-strip" style={{ top: cutTop, left: 0, width: cutLeft, height: midH }} />
              <div className="tutorial-dim-strip" style={{ top: cutTop, left: cutRight, right: 0, height: midH }} />
            </>
          )}
        </div>
      )}

      {spotRect && (
        <div
          className={`tutorial-spotlight-ring ${minimized ? "minimized" : "with-dimmer"}`}
          data-testid="tutorial-spotlight-ring"
          style={{
            top: spotRect.top,
            left: spotRect.left,
            width: spotRect.width,
            height: spotRect.height,
          }}
        />
      )}

      {!minimized &&
        pins.map((pin) => {
          const stateCls = pin.isCurrent
            ? "active"
            : pin.isVisited
              ? "done"
              : pin.locked
                ? "locked"
                : "upcoming";
          return (
            <button
              key={pin.step.step_id || pin.step.step}
              type="button"
              className={`tutorial-pin-badge ${stateCls}`}
              data-testid={`tutorial-pin-${pin.step.step}`}
              disabled={pin.locked}
              title={
                pin.locked
                  ? `${pin.pinNum}. ${pin.step.title} (Complete Live Mini-Run first)`
                  : `${pin.pinNum}. ${pin.step.title}`
              }
              aria-label={`Jump to component ${pin.pinNum}: ${pin.step.title}`}
              style={{ left: pin.left, top: pin.top, pointerEvents: "auto" }}
              onClick={(e) => {
                e.stopPropagation();
                if (!pin.locked) onJumpToStep(pin.stepIndex);
              }}
            >
              {pin.isVisited && !pin.isCurrent ? <Check size={12} strokeWidth={3} /> : pin.pinNum}
            </button>
          );
        })}
    </div>
  );
}
