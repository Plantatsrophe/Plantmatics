import { apiClient } from "../api/client";

/**
 * Resolve backend media & tutorial asset URIs consistently across:
 * - Native Tauri desktop (`tauri://localhost` / `http://tauri.localhost` -> FastAPI `http://127.0.0.1:8765`),
 * - Hot-swap `override_app` desktop mode (served directly by FastAPI on `http://127.0.0.1:8765`), and
 * - Vite dev server / Playwright web mode (same-origin relative URLs).
 */
export function resolveMediaUrl(uri?: string | null): string {
  const raw = String(uri || "").trim();
  if (!raw) return "";
  if (
    raw.startsWith("data:") ||
    raw.startsWith("blob:") ||
    raw.startsWith("http://") ||
    raw.startsWith("https://")
  ) {
    return raw;
  }
  const baseUrl = apiClient.getConnection().baseUrl.replace(/\/$/, "");
  const isApi = raw.startsWith("/api/");
  const full = baseUrl && isApi ? `${baseUrl}${raw}` : raw;
  if (isApi) {
    const authQs = apiClient.getAuthQueryString(full.includes("?") ? "&" : "?");
    return `${full}${authQs}`;
  }
  return full;
}
