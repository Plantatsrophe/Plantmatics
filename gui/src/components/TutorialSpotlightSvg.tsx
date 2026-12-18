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
    <>
      {!minimized && (
        <svg
          className="tutorial-dim-svg"
          data-testid="tutorial-dim-backdrop"
          width="100%"
          height="100%"
          aria-hidden="true"
        >
          <defs>
            <mask id="pm-tutorial-spotlight-mask">
              <rect x="0" y="0" width="100%" height="100%" fill="#ffffff" />
              {spotRect && (
                <rect
                  x={spotRect.left}
                  y={spotRect.top}
                  width={spotRect.width}
                  height={spotRect.height}
                  rx={12}
                  ry={12}
                  fill="#000000"
                />
              )}
            </mask>
          </defs>
          <rect
            x="0"
            y="0"
            width="100%"
            height="100%"
            fill="rgba(7, 10, 15, 0.56)"
            mask="url(#pm-tutorial-spotlight-mask)"
          />
        </svg>
      )}

      {spotRect && (
        <div
          className={`tutorial-spotlight-ring ${minimized ? "minimized" : ""}`}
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
              style={{ left: pin.left, top: pin.top }}
              onClick={(e) => {
                e.stopPropagation();
                if (!pin.locked) onJumpToStep(pin.stepIndex);
              }}
            >
              {pin.isVisited && !pin.isCurrent ? <Check size={12} strokeWidth={3} /> : pin.pinNum}
            </button>
          );
        })}
    </>
  );
}
