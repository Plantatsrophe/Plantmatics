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

  return (
    <div data-tutorial-overlay="1" style={{ pointerEvents: "none" }}>
      {!minimized && (
        <div
          className={`tutorial-dim-backdrop ${spotRect ? "has-cutout" : "no-cutout"}`}
          data-testid="tutorial-dim-backdrop"
          aria-hidden="true"
        />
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
