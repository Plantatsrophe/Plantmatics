import { useState } from "react";
import { CheckCircle2, ChevronDown, ChevronRight, Lock } from "lucide-react";
import type { CoachMarkStep, TutorialChapterSummary } from "../types/plantmatics";

interface TutorialSyllabusPopoverProps {
  open: boolean;
  steps: CoachMarkStep[];
  chapters: TutorialChapterSummary[];
  currentIndex: number;
  visitedIndices: number[];
  canJumpToIndex: (idx: number) => boolean;
  onJumpToStep: (idx: number) => void;
  onClose: () => void;
}

export function TutorialSyllabusPopover(props: TutorialSyllabusPopoverProps) {
  const { open, steps, chapters, currentIndex, visitedIndices, canJumpToIndex, onJumpToStep, onClose } = props;
  const curStep = steps[currentIndex];
  const [expandedCh, setExpandedCh] = useState<string>(curStep?.chapter_id || chapters[0]?.chapter_id || "");

  if (!open) return null;

  const grouped: TutorialChapterSummary[] =
    chapters.length > 0
      ? chapters
      : [
          {
            chapter_id: curStep?.chapter_id || "tour",
            chapter_num: 1,
            chapter_title: curStep?.chapter_title || "Current Screen Components",
            workspace: curStep?.workspace || "welcome_hub",
            start_step_index: 0,
            step_count: steps.length,
          },
        ];

  return (
    <div
      className="tutorial-syllabus-popover"
      data-testid="tutorial-syllabus-popover"
      role="region"
      aria-label="Tutorial Chapters and Components"
      onClick={(e) => e.stopPropagation()}
    >
      <div className="tutorial-syllabus-header">
        <strong>Curriculum Map ({steps.length} Components)</strong>
        <span className="muted mono-num" style={{ fontSize: 11 }}>
          {visitedIndices.length}/{steps.length} viewed
        </span>
      </div>

      <div className="tutorial-syllabus-list">
        {grouped.map((ch) => {
          const chSteps = steps
            .map((s, idx) => ({ s, idx }))
            .filter(({ idx }) => idx >= ch.start_step_index && idx < ch.start_step_index + ch.step_count);
          const doneN = chSteps.filter(({ idx }) => visitedIndices.includes(idx)).length;
          const isCurrentCh = currentIndex >= ch.start_step_index && currentIndex < ch.start_step_index + ch.step_count;
          const isExpanded = grouped.length === 1 || expandedCh === ch.chapter_id || (isCurrentCh && expandedCh === "");
          const chLocked = chSteps.length > 0 && !canJumpToIndex(chSteps[0].idx);

          return (
            <div key={ch.chapter_id} className={`tutorial-syllabus-chapter ${isCurrentCh ? "current" : ""}`}>
              <button
                type="button"
                className="tutorial-syllabus-ch-btn"
                data-testid={`syllabus-chapter-${ch.chapter_id}`}
                onClick={() => setExpandedCh((cur) => (cur === ch.chapter_id ? "" : ch.chapter_id))}
              >
                <span style={{ display: "inline-flex", alignItems: "center", gap: 6, minWidth: 0 }}>
                  {isExpanded ? <ChevronDown size={13} /> : <ChevronRight size={13} />}
                  <span className="mono-num" style={{ opacity: 0.72, fontSize: 11 }}>
                    Ch.{ch.chapter_num}
                  </span>
                  <span style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
                    {ch.chapter_title}
                  </span>
                </span>
                <span style={{ display: "inline-flex", alignItems: "center", gap: 5, flexShrink: 0 }}>
                  {chLocked && <Lock size={11} color="var(--stream-caution)" />}
                  <span className="mono-num muted" style={{ fontSize: 10.5 }}>
                    {doneN}/{ch.step_count}
                  </span>
                </span>
              </button>

              {isExpanded && (
                <div className="tutorial-syllabus-steps">
                  {chSteps.map(({ s, idx }) => {
                    const locked = !canJumpToIndex(idx);
                    const visited = visitedIndices.includes(idx);
                    const isCur = idx === currentIndex;
                    return (
                      <button
                        key={s.step_id || s.step}
                        type="button"
                        className={`tutorial-syllabus-step-btn ${isCur ? "active" : ""}`}
                        data-testid={`syllabus-step-${s.step_id || s.step}`}
                        disabled={locked}
                        title={locked ? "Complete Live Mini-Run in Chapter 7 first" : s.title}
                        onClick={() => {
                          if (locked) return;
                          onJumpToStep(idx);
                          onClose();
                        }}
                      >
                        <span className="mono-num" style={{ fontSize: 10.5, width: 22, flexShrink: 0 }}>
                          {idx + 1}.
                        </span>
                        <span style={{ flex: 1, textAlign: "left", overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
                          {s.title}
                        </span>
                        {locked ? (
                          <Lock size={11} color="var(--stream-caution)" />
                        ) : visited ? (
                          <CheckCircle2 size={12} color="var(--stream-pass)" />
                        ) : null}
                      </button>
                    );
                  })}
                </div>
              )}
            </div>
          );
        })}
      </div>
    </div>
  );
}
