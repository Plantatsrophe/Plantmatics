import type { SandboxVoucher, SettingsTabId, WorkspaceId } from "./plantmatics";

export interface CoachControlExplanation {
  label: string;
  detail: string;
}

export interface CoachHandsOnSpec {
  kind: "click_target" | "click_or_state" | "pipeline_run";
  target_testid: string;
  state_key?: string;
  prompt: string;
}

export interface CoachUiAction {
  tab?: string;
  ensure_sync?: boolean;
  open_stage_gear?: string;
  open_settings_tab?: SettingsTabId;
  close_modals?: boolean;
  execution_mode?: "live" | "dry_run";
}

export interface CoachMarkStep {
  step: number;
  step_id?: string;
  chapter_id?: string;
  chapter_num?: number;
  chapter_title?: string;
  pin_num?: number;
  screen_group?: string;
  workspace: WorkspaceId;
  target: string;
  fallback_targets?: string[];
  title: string;
  body: string;
  what_it_is?: string;
  controls_explained?: CoachControlExplanation[];
  why_it_matters?: string;
  cohort_note?: string;
  ui_action?: CoachUiAction;
  hands_on?: CoachHandsOnSpec | null;
  requires_run_complete?: boolean;
}

export interface TutorialChapterSummary {
  chapter_id: string;
  chapter_num: number;
  chapter_title: string;
  workspace: WorkspaceId;
  start_step_index: number;
  step_count: number;
  requires_run_complete_after?: boolean;
}

export interface TutorialSummary {
  tutorial_id: string;
  title: string;
  subtitle: string;
  target_genus: string;
  bauplan_id: string;
  evolutionary_mode: string;
  estimated_minutes: number;
  cover_image_uri: string;
  n_vouchers: number;
  n_steps: number;
  n_chapters?: number;
}

export interface TutorialCohort extends TutorialSummary {
  vouchers: SandboxVoucher[];
  coach_marks: CoachMarkStep[];
  chapters?: TutorialChapterSummary[];
  is_screen_tour?: boolean;
}
