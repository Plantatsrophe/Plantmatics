import { useEffect, useRef } from "react";
import type { CoachMarkStep, CoachUiAction, WorkspaceId } from "../types/plantmatics";

export const TUTORIAL_UI_ACTION_EVENT = "plantmatics:tutorial-ui-action";

export interface TutorialUiActionDetail {
  workspace: WorkspaceId;
  action: CoachUiAction;
}

export interface MeasuredRect {
  top: number;
  left: number;
  width: number;
  height: number;
}

export function dispatchTutorialUiAction(workspace: WorkspaceId, action: CoachUiAction): void {
  window.dispatchEvent(
    new CustomEvent<TutorialUiActionDetail>(TUTORIAL_UI_ACTION_EVENT, {
      detail: { workspace, action },
    }),
  );
}

export function useTutorialUiAction(
  workspace: WorkspaceId,
  handler: (action: CoachUiAction) => void,
): void {
  const ref = useRef(handler);
  ref.current = handler;

  useEffect(() => {
    function onAction(ev: Event) {
      const detail = (ev as CustomEvent<TutorialUiActionDetail>).detail;
      if (!detail || detail.workspace !== workspace) return;
      ref.current(detail.action || {});
    }
    window.addEventListener(TUTORIAL_UI_ACTION_EVENT, onAction);
    return () => window.removeEventListener(TUTORIAL_UI_ACTION_EVENT, onAction);
  }, [workspace]);
}

const LEGACY_FALLBACKS: Record<string, string[]> = {
  harvester_sync: ["harvester-sync-study-btn", "voucher-harvester-workspace"],
  ecology_studio: ["ecology-raster-map-panel", "ecology-studio-workspace"],
  composer_flow: ["launch-dag-job-btn", "composer-flow", "composer-parallel-lane"],
  "launch-pipeline-btn": ["launch-dag-job-btn", "composer-flow"],
  "sidecar-audit-real-btn": ["sidecar-audit-clean-btn", "sidecar-annotator-canvas"],
  voucher_filmstrip: ["voucher-filmstrip"],
  caliper_tool: ["caliper-tool-btn"],
  evidence_pills: ["evidence-pills"],
  brushing_plot: ["brushing-plot"],
  sidecar_audit: ["sidecar-audit-clean-btn", "open-training-wizard-tab-btn"],
  export_monograph: ["export-monograph-btn", "hybrid-reading-sheet"],
};

function unwrapModalElement(el: HTMLElement): HTMLElement {
  if (el.classList.contains("modal-backdrop")) {
    const card = el.querySelector<HTMLElement>(".modal-card");
    if (card) return card;
  }
  return el;
}

export function findStepElement(step: CoachMarkStep | undefined): HTMLElement | null {
  if (!step) return null;
  const ids = [
    step.target,
    ...(step.fallback_targets || []),
    ...(LEGACY_FALLBACKS[step.target] || []),
  ];
  for (const tid of ids) {
    if (!tid) continue;
    const raw = document.querySelector<HTMLElement>(`[data-testid="${tid}"]`);
    if (!raw) continue;
    const el = unwrapModalElement(raw);
    const r = el.getBoundingClientRect();
    if (r.width > 6 && r.height > 6) return el;
  }
  return null;
}

export function measureElementRect(el: HTMLElement | null, pad = 5): MeasuredRect | null {
  if (!el) return null;
  const r = el.getBoundingClientRect();
  if (r.width <= 6 || r.height <= 6) return null;
  const top = Math.max(4, r.top - pad);
  const left = Math.max(4, r.left - pad);
  const right = Math.min(window.innerWidth - 4, r.right + pad);
  const bottom = Math.min(window.innerHeight - 4, r.bottom + pad);
  return {
    top,
    left,
    width: Math.max(12, right - left),
    height: Math.max(12, bottom - top),
  };
}
