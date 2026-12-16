import { useEffect, useState } from "react";
import { RotateCcw, Trash2 } from "lucide-react";
import { resolveMediaUrl } from "../utils/mediaUrl";

export interface DrawnTrainingBox {
  x: number;
  y: number;
  w: number;
  h: number;
  label: string;
}

export interface DrawnTrainingKeypoint {
  name: string;
  x: number;
  y: number;
}

interface VisionTrainingStep2CanvasProps {
  templateId: string;
  imageUri?: string;
  catalogNumber: string;
  organLabel: string;
  landmarkNames: string[];
  ordinalAnchors: Array<{ level: number; label: string; description?: string }>;
  scoreInput: string;
  boxes: DrawnTrainingBox[];
  keypoints: DrawnTrainingKeypoint[];
  onChangeScore: (val: string) => void;
  onChangeBoxes: (next: DrawnTrainingBox[]) => void;
  onChangeKeypoints: (next: DrawnTrainingKeypoint[]) => void;
  onQuickSaveOrdinal?: (level: number) => void;
}

export function VisionTrainingStep2Canvas(props: VisionTrainingStep2CanvasProps) {
  const [draftBox, setDraftBox] = useState<{ x0: number; y0: number; x1: number; y1: number } | null>(null);
  const isBoxMode = props.templateId === "organ_detection_mask";
  const isKpMode = props.templateId === "keypoint_landmarker";
  const isOrdinal = props.templateId === "coral_ordinal";

  useEffect(() => {
    if (!isOrdinal) return;
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey || e.altKey) return;
      if (/^[0-9]$/.test(e.key)) {
        const num = Number(e.key);
        if (num < props.ordinalAnchors.length) {
          e.preventDefault();
          props.onChangeScore(String(num));
          props.onQuickSaveOrdinal?.(num);
        }
      }
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [isOrdinal, props.ordinalAnchors.length, props.onChangeScore, props.onQuickSaveOrdinal]);

  function toPct(e: React.PointerEvent<HTMLDivElement>) {
    const r = e.currentTarget.getBoundingClientRect();
    return {
      x: Number(Math.max(0, Math.min(100, ((e.clientX - r.left) / Math.max(1, r.width)) * 100)).toFixed(1)),
      y: Number(Math.max(0, Math.min(100, ((e.clientY - r.top) / Math.max(1, r.height)) * 100)).toFixed(1)),
    };
  }

  return (
    <div style={{ display: "grid", gap: 8 }}>
      {props.imageUri && (
        <div
          data-testid="vtrain-step2-canvas"
          style={{
            position: "relative",
            height: "clamp(200px, 28vh, 340px)",
            background: "var(--bg-lightbox)",
            borderRadius: 10,
            display: "flex",
            justifyContent: "center",
            alignItems: "center",
            overflow: "hidden",
            cursor: isBoxMode || isKpMode ? "crosshair" : "default",
            userSelect: "none",
          }}
          onPointerDown={(e) => {
            if (isBoxMode) {
              const pt = toPct(e);
              setDraftBox({ x0: pt.x, y0: pt.y, x1: pt.x, y1: pt.y });
            } else if (isKpMode) {
              const pt = toPct(e);
              const idx = props.keypoints.length;
              const nm = props.landmarkNames[idx] || `LM${idx + 1}`;
              props.onChangeKeypoints([...props.keypoints, { name: nm, x: pt.x, y: pt.y }]);
            }
          }}
          onPointerMove={(e) => {
            if (!isBoxMode || !draftBox) return;
            const pt = toPct(e);
            setDraftBox((prev) => (prev ? { ...prev, x1: pt.x, y1: pt.y } : null));
          }}
          onPointerUp={() => {
            if (!isBoxMode || !draftBox) return;
            const x = Math.min(draftBox.x0, draftBox.x1);
            const y = Math.min(draftBox.y0, draftBox.y1);
            const w = Math.abs(draftBox.x1 - draftBox.x0);
            const h = Math.abs(draftBox.y1 - draftBox.y0);
            setDraftBox(null);
            if (w >= 2 && h >= 2) {
              props.onChangeBoxes([...props.boxes, { x, y, w, h, label: props.organLabel }]);
            }
          }}
        >
          <img src={resolveMediaUrl(props.imageUri)} draggable={false} alt={props.catalogNumber} style={{ height: "100%", objectFit: "contain" }} />
          {props.boxes.map((b, i) => (
            <div
              key={i}
              style={{
                position: "absolute", left: `${b.x}%`, top: `${b.y}%`, width: `${b.w}%`, height: `${b.h}%`,
                border: "2px solid var(--stream-caution)", background: "rgba(230,159,0,0.18)", borderRadius: 4, pointerEvents: "none",
              }}
            />
          ))}
          {draftBox && (
            <div
              style={{
                position: "absolute",
                left: `${Math.min(draftBox.x0, draftBox.x1)}%`, top: `${Math.min(draftBox.y0, draftBox.y1)}%`,
                width: `${Math.abs(draftBox.x1 - draftBox.x0)}%`, height: `${Math.abs(draftBox.y1 - draftBox.y0)}%`,
                border: "2px dashed #56B4E9", background: "rgba(86,180,233,0.16)", borderRadius: 4, pointerEvents: "none",
              }}
            />
          )}
          {props.keypoints.map((kp, i) => (
            <div
              key={i}
              style={{
                position: "absolute", left: `${kp.x}%`, top: `${kp.y}%`, transform: "translate(-50%, -50%)",
                width: 11, height: 11, borderRadius: 99, background: "#56B4E9", border: "2px solid #FFFFFF", pointerEvents: "none",
              }}
              title={kp.name}
            />
          ))}
        </div>
      )}

      {(isBoxMode || isKpMode) && (
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6, flexWrap: "wrap", fontSize: 11.5 }}>
          <span className="muted">
            {isBoxMode
              ? `Drag on the sheet to draw organ boxes (${props.boxes.length} drawn)`
              : `Click sheet to place landmark #${props.keypoints.length + 1}: ${props.landmarkNames[props.keypoints.length] || "Extra"} (${props.keypoints.length}/${props.landmarkNames.length})`}
          </span>
          <div style={{ display: "flex", gap: 5 }}>
            <button
              type="button"
              className="btn btn-ghost"
              style={{ padding: "2px 7px", fontSize: 11 }}
              onClick={() => (isBoxMode ? props.onChangeBoxes(props.boxes.slice(0, -1)) : props.onChangeKeypoints(props.keypoints.slice(0, -1)))}
            >
              <RotateCcw size={11} /> Undo
            </button>
            <button
              type="button"
              className="btn btn-ghost"
              style={{ padding: "2px 7px", fontSize: 11 }}
              onClick={() => (isBoxMode ? props.onChangeBoxes([]) : props.onChangeKeypoints([]))}
            >
              <Trash2 size={11} /> Clear
            </button>
          </div>
        </div>
      )}

      {isOrdinal && props.ordinalAnchors.length > 0 && (
        <div style={{ display: "flex", gap: 5, flexWrap: "wrap", alignItems: "center" }}>
          <span className="muted" style={{ fontSize: 11 }}>Quick Ordinal Score (keys 0–{props.ordinalAnchors.length - 1}):</span>
          {props.ordinalAnchors.map((anc) => (
            <button
              key={anc.level}
              type="button"
              className={`chip ${String(anc.level) === props.scoreInput ? "active" : ""}`}
              style={{ fontSize: 11 }}
              onClick={() => props.onChangeScore(String(anc.level))}
            >
              <span className="mono-num">{anc.level}</span> · {anc.label}
            </button>
          ))}
        </div>
      )}
    </div>
  );
}
