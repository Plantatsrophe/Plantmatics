/** Modular runtime API helpers for Auto-GPU, OS Credential Vault passphrases, streamed uploads, and Study CRUD. */

import { apiClient } from "./client";
import type { GpuRuntimeStatus } from "../types/plantmatics";
import { buildApiResponseError, buildTransportError } from "../utils/errorCatalog";

async function runtimeReq<T>(path: string, init?: RequestInit): Promise<T> {
  const conn = apiClient.getConnection();
  const headers: Record<string, string> = {
    ...(init?.body instanceof Blob || init?.body instanceof File ? {} : { "Content-Type": "application/json" }),
    ...(init?.headers as Record<string, string> | undefined),
  };
  if (conn.apiToken) headers.Authorization = `Bearer ${conn.apiToken}`;
  let resp: Response;
  try {
    resp = await fetch(`${conn.baseUrl}${path}`, { ...init, headers });
  } catch (err) {
    throw buildTransportError(err, path);
  }
  const data = (await resp.json().catch(() => ({}))) as Record<string, unknown>;
  if (!resp.ok) throw buildApiResponseError(resp.status, path, data);
  return data as T;
}

export const studioRuntimeApi = {
  getGpuRuntime: (): Promise<GpuRuntimeStatus> => runtimeReq("/api/v2/compute/gpu-runtime"),
  enableGpuRuntime: (backend = "auto"): Promise<GpuRuntimeStatus> =>
    runtimeReq(`/api/v2/compute/gpu-runtime/enable?backend=${encodeURIComponent(backend)}`, { method: "POST", body: "{}" }),
  disableGpuRuntime: (): Promise<GpuRuntimeStatus> =>
    runtimeReq("/api/v2/compute/gpu-runtime/disable", { method: "POST", body: "{}" }),
  getVaultPassphraseStatus: (): Promise<{ configured: boolean; storage_source: string; masked_preview: string }> =>
    runtimeReq("/api/v2/curator/vault-passphrase"),
  saveVaultPassphrase: (passphrase: string): Promise<{ configured: boolean; storage_source: string; masked_preview: string }> =>
    runtimeReq("/api/v2/curator/vault-passphrase", { method: "PUT", body: JSON.stringify({ passphrase }) }),
  deleteVaultPassphrase: (): Promise<{ configured: boolean; storage_source: string; masked_preview: string }> =>
    runtimeReq("/api/v2/curator/vault-passphrase", { method: "DELETE" }),
  async uploadStreamFiles(files: File[], bucket: string, studyId?: string): Promise<{ bucket: string; count: number; paths: string[] }> {
    const paths: string[] = [];
    for (const f of files) {
      const qs = new URLSearchParams({ bucket, filename: f.name });
      if (studyId) qs.set("study_id", studyId);
      const res = await runtimeReq<{ path?: string }>(`/api/v2/io/upload-stream?${qs.toString()}`, {
        method: "POST",
        headers: { "Content-Type": "application/octet-stream" },
        body: f,
      });
      if (typeof res.path === "string") paths.push(res.path);
    }
    return { bucket, count: paths.length, paths };
  },
  undoCuratorialAction: (actionId: number): Promise<Record<string, unknown>> =>
    runtimeReq(`/api/v2/curation/undo/${encodeURIComponent(String(actionId))}`, { method: "POST", body: "{}" }),
  renameProject: (studyId: string, name: string): Promise<Record<string, unknown>> =>
    runtimeReq(`/api/v2/projects/${encodeURIComponent(studyId)}`, { method: "PATCH", body: JSON.stringify({ name }) }),
  duplicateProject: (studyId: string, name?: string): Promise<Record<string, unknown>> =>
    runtimeReq(`/api/v2/projects/${encodeURIComponent(studyId)}/duplicate`, { method: "POST", body: JSON.stringify(name ? { name } : {}) }),
  deleteProject: (studyId: string): Promise<{ deleted: boolean; study_id: string }> =>
    runtimeReq(`/api/v2/projects/${encodeURIComponent(studyId)}`, { method: "DELETE" }),
  importRocrateProject: (bundlePath: string): Promise<Record<string, unknown>> =>
    runtimeReq("/api/v2/projects/import-rocrate", { method: "POST", body: JSON.stringify({ bundle_path: bundlePath }) }),
};
