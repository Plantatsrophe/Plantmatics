import { apiClient } from "./client";

export interface VisionDetectionOverlay {
  organ_id: string;
  label: string;
  confidence: number;
  bbox_pct: [number, number, number, number];
  polygon_pct: Array<[number, number]>;
}

export interface VisionLandmarkPoint {
  organ_id: string;
  name: string;
  x_pct: number;
  y_pct: number;
  confidence: number;
}

export interface VisionRulerCalibration {
  detected: boolean;
  calibrated: boolean;
  pixels_per_mm: number | null;
  tick_spacing_px: number | null;
  confidence: number;
  method: string;
  ruler_bbox_pct: [number, number, number, number] | null;
  note: string;
}

export interface VisionPreviewResult {
  filename: string;
  preview_image_uri: string;
  image_width: number;
  image_height: number;
  preview_width: number;
  preview_height: number;
  elapsed_ms: number;
  engine: string;
  onnx_provider: string;
  models_used: string[];
  missing_models: string[];
  detections: VisionDetectionOverlay[];
  archival_components: Array<{ label: string; confidence: number; bbox_pct: [number, number, number, number] }>;
  landmarks: VisionLandmarkPoint[];
  ruler: VisionRulerCalibration;
}

export interface VisionModelsReadyResponse {
  onnx_provider: string;
  providers: string[];
  ready_count: number;
  total_count: number;
  models: Array<{
    asset_id: string;
    role: string;
    title: string;
    installed: boolean;
    enabled: boolean;
    ready: boolean;
    path: string;
  }>;
}

function headers(json = true): Record<string, string> {
  const { apiToken } = apiClient.getConnection();
  const h: Record<string, string> = {};
  if (json) h["Content-Type"] = "application/json";
  if (apiToken) h.Authorization = `Bearer ${apiToken}`;
  return h;
}

function urlFor(path: string): string {
  const { baseUrl } = apiClient.getConnection();
  return `${baseUrl}${path}`;
}

export async function fetchVisionModelsReady(): Promise<VisionModelsReadyResponse> {
  const res = await fetch(urlFor("/api/v2/vision/models-ready"), { headers: headers(false) });
  if (!res.ok) throw new Error(`Vision models readiness check failed (${res.status}).`);
  return (await res.json()) as VisionModelsReadyResponse;
}

export async function runSingleSheetVisionPreview(file: File, runOnnx = true): Promise<VisionPreviewResult> {
  const bytes = new Uint8Array(await file.arrayBuffer());
  const chunks: string[] = [];
  const step = 8192;
  for (let i = 0; i < bytes.length; i += step) {
    chunks.push(String.fromCharCode(...bytes.subarray(i, Math.min(bytes.length, i + step))));
  }
  const b64 = btoa(chunks.join(""));
  const res = await fetch(urlFor("/api/v2/vision/preview-sheet"), {
    method: "POST",
    headers: headers(true),
    body: JSON.stringify({ filename: file.name, image_base64: b64, run_onnx: runOnnx }),
  });
  if (!res.ok) {
    const txt = await res.text().catch(() => "");
    throw new Error(txt || `Vision preview failed (${res.status}).`);
  }
  return (await res.json()) as VisionPreviewResult;
}
