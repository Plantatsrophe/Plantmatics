import type { VisionPreviewResult } from "../api/visionPreviewApi";

interface VisionPreviewOverlaySvgProps {
  preview: VisionPreviewResult;
  pointerEventsNone: boolean;
}

const LABEL_COLOR: Record<string, string> = {
  leaf: "#00C896",
  leaf_partial: "#56B4E9",
  plant: "#3FA37A",
  flower: "#E69F00",
  fruit: "#CC79A7",
  stem: "#A78BFA",
  root: "#D8A95B",
};

const LANDMARK_COLOR: Record<string, string> = {
  lamina_tip: "#F2C94C",
  lamina_base: "#56B4E9",
  width_left: "#F472B6",
  width_right: "#F472B6",
  petiole_base: "#FB923C",
  midvein_mid: "#34D399",
};

export function VisionPreviewOverlaySvg({ preview, pointerEventsNone }: VisionPreviewOverlaySvgProps) {
  return (
    <svg
      viewBox="0 0 100 100"
      preserveAspectRatio="none"
      data-testid="vision-preview-overlay-svg"
      style={{
        position: "absolute",
        inset: 12,
        width: "calc(100% - 24px)",
        height: "calc(100% - 24px)",
        pointerEvents: pointerEventsNone ? "none" : "auto",
      }}
    >
      {/* Segmentation polygon masks & organ bboxes */}
      {preview.detections.map((det) => {
        const col = LABEL_COLOR[det.label] || "#00C896";
        const [bx, by, bw, bh] = det.bbox_pct;
        const polyStr = det.polygon_pct.map(([x, y]) => `${x},${y}`).join(" ");
        return (
          <g key={det.organ_id} data-testid={`vision-det-${det.organ_id}`}>
            {det.polygon_pct.length >= 3 ? (
              <polygon
                points={polyStr}
                fill={`${col}2a`}
                stroke={col}
                strokeWidth="0.65"
                strokeLinejoin="round"
              />
            ) : (
              <rect
                x={bx}
                y={by}
                width={bw}
                height={bh}
                rx="1.2"
                fill={`${col}1c`}
                stroke={col}
                strokeWidth="0.6"
                strokeDasharray="2 1.2"
              />
            )}
            <text
              x={Math.min(84, bx + 0.8)}
              y={Math.max(3.5, by + 2.8)}
              fill={col}
              fontSize="2.2"
              fontWeight="700"
              fontFamily="monospace"
            >
              {det.label} {Math.round(det.confidence * 100)}%
            </text>
          </g>
        );
      })}

      {/* Canonical leaf landmarks */}
      {preview.landmarks.map((lm, idx) => {
        const col = LANDMARK_COLOR[lm.name] || "#F2C94C";
        return (
          <g key={`${lm.organ_id}-${lm.name}-${idx}`} data-testid={`vision-landmark-${idx}`}>
            <circle cx={lm.x_pct} cy={lm.y_pct} r="1.15" fill={col} stroke="#0B0E11" strokeWidth="0.35" />
            <title>{`${lm.name} (${Math.round(lm.confidence * 100)}%)`}</title>
          </g>
        );
      })}

      {/* Automated ruler calibration box & px/mm badge */}
      {preview.ruler.ruler_bbox_pct && (
        <g data-testid="vision-ruler-overlay">
          <rect
            x={preview.ruler.ruler_bbox_pct[0]}
            y={preview.ruler.ruler_bbox_pct[1]}
            width={preview.ruler.ruler_bbox_pct[2]}
            height={preview.ruler.ruler_bbox_pct[3]}
            fill="rgba(216, 169, 91, 0.16)"
            stroke="#D8A95B"
            strokeWidth="0.8"
            strokeDasharray="2.2 1.2"
          />
          <text
            x={preview.ruler.ruler_bbox_pct[0] + 1}
            y={Math.max(4, preview.ruler.ruler_bbox_pct[1] - 1.2)}
            fill="#F7E3B8"
            fontSize="2.5"
            fontWeight="700"
            fontFamily="monospace"
          >
            {preview.ruler.calibrated && preview.ruler.pixels_per_mm
              ? `Ruler ${preview.ruler.pixels_per_mm} px/mm`
              : "Ruler (Uncalibrated)"}
          </text>
        </g>
      )}
    </svg>
  );
}
