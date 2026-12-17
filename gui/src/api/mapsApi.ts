import { apiClient } from "./client";
import type {
  BasemapStyleId,
  GisExportFormat,
  GisExportResponse,
  MapBbox,
  MapRasterOverlay,
  MapStylesResponse,
  MapVoucherPoint,
  StudyRastersResponse,
} from "../types/maps";

function buildHeaders(json = true): Record<string, string> {
  const { apiToken } = apiClient.getConnection();
  const h: Record<string, string> = {};
  if (json) h["Content-Type"] = "application/json";
  if (apiToken) h.Authorization = `Bearer ${apiToken}`;
  return h;
}

function apiUrl(path: string): string {
  const { baseUrl } = apiClient.getConnection();
  return `${baseUrl}${path}`;
}

export function getMapTileUrlTemplate(style: BasemapStyleId): string {
  const { baseUrl, apiToken } = apiClient.getConnection();
  const origin = baseUrl || (typeof window !== "undefined" ? window.location.origin : "http://127.0.0.1:8765");
  const qs = apiToken ? `?token=${encodeURIComponent(apiToken)}` : "";
  return `${origin.replace(/\/$/, "")}/api/v2/maps/tiles/${style}/{z}/{x}/{y}.png${qs}`;
}

export function getGisDownloadUrl(relativeDownloadUrl: string): string {
  const { baseUrl, apiToken } = apiClient.getConnection();
  const qs = apiToken ? `?token=${encodeURIComponent(apiToken)}` : "";
  return `${baseUrl}${relativeDownloadUrl}${qs}`;
}

export async function fetchMapStyles(): Promise<MapStylesResponse> {
  const res = await fetch(apiUrl("/api/v2/maps/styles"), { headers: buildHeaders(false) });
  if (!res.ok) throw new Error(`Map styles request failed (${res.status}).`);
  return (await res.json()) as MapStylesResponse;
}

export async function exportMapGis(payload: {
  format: GisExportFormat;
  vouchers: MapVoucherPoint[];
  include_eoo_hulls: boolean;
  include_aoo_grid: boolean;
  output_dir?: string;
  filename_stem?: string;
  return_inline?: boolean;
}): Promise<GisExportResponse> {
  const res = await fetch(apiUrl("/api/v2/maps/export-gis"), {
    method: "POST",
    headers: buildHeaders(true),
    body: JSON.stringify(payload),
  });
  if (!res.ok) {
    const txt = await res.text().catch(() => "");
    throw new Error(txt || `GIS export failed (${res.status}).`);
  }
  return (await res.json()) as GisExportResponse;
}

export async function fetchStudyRasters(): Promise<StudyRastersResponse> {
  const res = await fetch(apiUrl("/api/v2/maps/study-rasters"), { headers: buildHeaders(false) });
  if (!res.ok) throw new Error(`Study rasters request failed (${res.status}).`);
  return (await res.json()) as StudyRastersResponse;
}

export async function fetchRasterOverlay(payload: {
  raster_path?: string;
  ramp?: "viridis" | "magma" | "botanical";
  bounds?: MapBbox;
  occurrences?: Array<{ decimalLatitude?: number; decimalLongitude?: number; lat?: number; lon?: number }>;
  label?: string;
}): Promise<MapRasterOverlay> {
  const res = await fetch(apiUrl("/api/v2/maps/raster-overlay"), {
    method: "POST",
    headers: buildHeaders(true),
    body: JSON.stringify(payload),
  });
  if (!res.ok) {
    const txt = await res.text().catch(() => "");
    throw new Error(txt || `Raster overlay failed (${res.status}).`);
  }
  return (await res.json()) as MapRasterOverlay;
}
