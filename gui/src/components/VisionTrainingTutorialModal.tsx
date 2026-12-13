import { useState } from "react";
import { ArrowLeft, ArrowRight, BookOpen, CheckCircle2, Sparkles, X } from "lucide-react";
import type { TrainingTutorialStep } from "../api/visionTrainingApi";

interface VisionTrainingTutorialModalProps {
  open: boolean;
  steps: TrainingTutorialStep[];
  onJumpToStep: (wizardStep: number) => void;
  onClose: () => void;
}

export function VisionTrainingTutorialModal({ open, steps, onJumpToStep, onClose }: VisionTrainingTutorialModalProps) {
  const [idx, setIdx] = useState(0);
  if (!open || steps.length === 0) return null;
  const cur = steps[Math.min(idx, steps.length - 1)];

  return (
    <div
      className="modal-backdrop"
      data-testid="vision-training-tutorial-modal"
      role="dialog"
      aria-label="Train Your First Custom Trait Model Tutorial"
      onClick={onClose}
    >
      <div
        className="modal-card"
        style={{ maxWidth: 620, width: "92%", display: "flex", flexDirection: "column", gap: 14 }}
        onClick={(e) => e.stopPropagation()}
      >
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
          <div style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
            <BookOpen size={17} color="var(--accent-botanical)" />
            <strong style={{ fontSize: 15 }}>Train Your First Custom Trait Model</strong>
          </div>
          <button type="button" className="icon-btn" aria-label="Close training tutorial" onClick={onClose}>
            <X size={15} />
          </button>
        </div>

        <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
          {steps.map((s, i) => (
            <button
              key={s.step_number}
              type="button"
              className={`chip ${i === idx ? "active" : ""}`}
              data-testid={`training-tutorial-pill-${s.step_number}`}
              onClick={() => setIdx(i)}
            >
              Step {s.step_number}
            </button>
          ))}
        </div>

        <div
          className="panel-card"
          style={{ background: "var(--bg-canvas)", boxShadow: "none", display: "flex", flexDirection: "column", gap: 10 }}
        >
          <div style={{ fontSize: 14.5, fontWeight: 700 }}>
            Step {cur.step_number} of {steps.length}: {cur.title}
          </div>
          <p style={{ margin: 0, fontSize: 13, lineHeight: 1.55 }}>{cur.plain_english}</p>
          <div
            style={{
              display: "flex",
              alignItems: "flex-start",
              gap: 8,
              padding: "9px 11px",
              borderRadius: 8,
              background: "rgba(0, 158, 115, 0.1)",
              border: "1px solid rgba(0, 158, 115, 0.25)",
              fontSize: 12,
            }}
          >
            <Sparkles size={14} color="var(--accent-botanical)" style={{ flexShrink: 0, marginTop: 2 }} />
            <span>{cur.tip}</span>
          </div>
        </div>

        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
          <button
            type="button"
            className="btn"
            disabled={idx === 0}
            onClick={() => setIdx((i) => Math.max(0, i - 1))}
          >
            <ArrowLeft size={13} /> Previous
          </button>

          <button
            type="button"
            className="btn"
            data-testid="training-tutorial-jump-btn"
            onClick={() => {
              onJumpToStep(cur.target_wizard_step);
              onClose();
            }}
          >
            Open Wizard Step {cur.target_wizard_step}
          </button>

          {idx < steps.length - 1 ? (
            <button
              type="button"
              className="btn btn-primary"
              data-testid="training-tutorial-next-btn"
              onClick={() => setIdx((i) => Math.min(steps.length - 1, i + 1))}
            >
              Next <ArrowRight size={13} />
            </button>
          ) : (
            <button
              type="button"
              className="btn btn-primary"
              data-testid="training-tutorial-finish-btn"
              onClick={() => {
                onJumpToStep(1);
                onClose();
              }}
            >
              <CheckCircle2 size={13} /> Start Training
            </button>
          )}
        </div>
      </div>
    </div>
  );
}
