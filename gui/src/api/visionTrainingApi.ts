import { apiClient } from "./client";
import type { SidecarAuditResult } from "../types/plantmatics";

export interface VisionTaskTemplate {
  template_id: string;
  title: string;
  short_label: string;
  description: string;
  annotation_mode: string;
  min_recommended: number;
  ideal_recommended: number;
  phase_d_key_trait_type: string;
  example_trait_name: string;
  default_class_labels?: string[];
  default_ordinal_anchors?: Array<{ level: number; label: string; description: string }>;
  default_unit?: string;
  allowed_units?: string[];
  default_landmark_names?: string[];
  supports_hard_negatives: boolean;
  requires_scale_calibration: boolean;
}

export interface BauplanStarterPreset {
  preset_id: string;
  chip_label: string;
  template_id: string;
  trait_name: string;
  organ_target: string;
  class_labels?: string[];
  ordinal_anchors?: Array<{ level: number; label: string; description: string }>;
  unit?: string;
  landmark_names?: string[];
}

export interface TrainingTutorialStep {
  step_number: number;
  title: string;
  plain_english: string;
  tip: string;
  target_wizard_step: number;
}

export interface VisionTemplatesResponse {
  bauplan_id: string;
  templates: VisionTaskTemplate[];
  bauplan_starter_presets: BauplanStarterPreset[];
  tutorial_steps: TrainingTutorialStep[];
}

export interface TrainingSessionSnapshot {
  session_id: string;
  trait_schema: {
    template_id: string;
    template_title: string;
    annotation_mode: string;
    trait_name: string;
    publication_label: string;
    column_slug: string;
    organ_target: string;
    bauplan_id: string;
    class_labels: string[];
    ordinal_anchors: Array<{ level: number; label: string; description: string }>;
    unit: string;
    landmark_names: string[];
    min_recommended: number;
    ideal_recommended: number;
    requires_scale_calibration: boolean;
    downstream_propagation: Record<string, string>;
  };
  annotations: Array<Record<string, unknown>>;
  label_balance: {
    n_total: number;
    n_hard_negatives: number;
    n_scale_calibrated: number;
    n_taxa: number;
    n_herbaria: number;
    readiness_pct: number;
    ideal_pct: number;
    ready_to_train: boolean;
    class_counts: Record<string, number>;
    taxon_counts: Record<string, number>;
    herbarium_counts: Record<string, number>;
    warnings: string[];
  };
  active_learning_queue: Array<{
    catalogNumber: string;
    species_standardized: string;
    institutionCode: string;
    priority_score: number;
    uncertainty_score: number;
    reason: string;
  }>;
  imported_onnx?: { onnx_path: string; original_filename: string; sha256: string } | null;
  last_training?: {
    training_tier: string;
    split_strategy: string;
    n_folds: number;
    n_annotations: number;
    scorecard: SidecarAuditResult;
    worst_errors: Array<{
      annotation_id: string;
      catalogNumber: string;
      species: string;
      institutionCode: string;
      ground_truth: number;
      predicted: number;
      abs_error: number;
      is_hard_negative: boolean;
      label?: string;
    }>;
    botanical_model_card: Record<string, unknown>;
  } | null;
  last_tier2_export?: Record<string, unknown> | null;
  last_package?: Record<string, unknown> | null;
}

async function req<T>(path: string, init?: RequestInit): Promise<T> {
  const conn = apiClient.getConnection();
  const headers: Record<string, string> = { "Content-Type": "application/json" };
  if (conn.apiToken) headers.Authorization = `Bearer ${conn.apiToken}`;
  const resp = await fetch(`${conn.baseUrl}${path}`, { ...init, headers });
  const data = await resp.json().catch(() => ({}));
  if (!resp.ok) throw new Error((data as { detail?: string }).detail || `HTTP ${resp.status}`);
  return data as T;
}

export const visionTrainingApi = {
  getTemplates(bauplanId?: string): Promise<VisionTemplatesResponse> {
    const qs = bauplanId ? `?bauplan_id=${encodeURIComponent(bauplanId)}` : "";
    return req(`/api/v2/vision-training/templates${qs}`);
  },
  createSession(payload: Record<string, unknown>): Promise<TrainingSessionSnapshot> {
    return req("/api/v2/vision-training/sessions", { method: "POST", body: JSON.stringify(payload) });
  },
  upsertAnnotation(sessionId: string, payload: Record<string, unknown>): Promise<TrainingSessionSnapshot> {
    return req(`/api/v2/vision-training/sessions/${encodeURIComponent(sessionId)}/annotations`, {
      method: "POST",
      body: JSON.stringify(payload),
    });
  },
  seedStarterBatch(sessionId: string): Promise<TrainingSessionSnapshot> {
    return req(`/api/v2/vision-training/sessions/${encodeURIComponent(sessionId)}/seed-starter`, {
      method: "POST",
      body: JSON.stringify({}),
    });
  },
  runTier1Training(sessionId: string, payload: Record<string, unknown>): Promise<{ training_result: NonNullable<TrainingSessionSnapshot["last_training"]>; session: TrainingSessionSnapshot }> {
    return req(`/api/v2/vision-training/sessions/${encodeURIComponent(sessionId)}/train`, {
      method: "POST",
      body: JSON.stringify(payload),
    });
  },
  exportTier2(sessionId: string, payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return req(`/api/v2/vision-training/sessions/${encodeURIComponent(sessionId)}/export-tier2`, {
      method: "POST",
      body: JSON.stringify(payload),
    });
  },
  importOnnx(sessionId: string, onnxPath: string): Promise<Record<string, unknown>> {
    return req(`/api/v2/vision-training/sessions/${encodeURIComponent(sessionId)}/import-onnx`, {
      method: "POST",
      body: JSON.stringify({ onnx_path: onnxPath }),
    });
  },
  packageAndActivate(sessionId: string, payload: Record<string, unknown>): Promise<Record<string, unknown>> {
    return req(`/api/v2/vision-training/sessions/${encodeURIComponent(sessionId)}/package-and-activate`, {
      method: "POST",
      body: JSON.stringify(payload),
    });
  },
};
