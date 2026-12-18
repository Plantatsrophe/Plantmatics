/** API helpers for offline researcher profiles, per-study `project_state.json`, and `.pmproj` bundles. */

import type {
  AuthSessionResponse,
  AuthStatusResponse,
  ExportPmprojResponse,
  ImportPmprojResponse,
  ProjectStateSnapshot,
  ResearcherProfile,
} from "../types/authAndProjectState";
import { buildApiResponseError, buildTransportError } from "../utils/errorCatalog";
import { apiClient } from "./client";

async function reqAuthPm<T>(path: string, init?: RequestInit): Promise<T> {
  const conn = apiClient.getConnection();
  const headers: Record<string, string> = {
    "Content-Type": "application/json",
    ...apiClient.getAuthHeaders(),
    ...(init?.headers as Record<string, string> | undefined),
  };
  let resp: Response;
  try {
    resp = await fetch(`${conn.baseUrl}${path}`, { ...init, headers });
  } catch (err) {
    throw buildTransportError(err, path);
  }
  const data = (await resp.json().catch(() => ({}))) as Record<string, unknown>;
  if (!resp.ok) {
    throw buildApiResponseError(resp.status, path, data);
  }
  return data as T;
}

export const authAndPmprojApi = {
  getAuthStatus: (): Promise<AuthStatusResponse> => reqAuthPm("/api/v2/auth/status"),

  registerProfile: (payload: {
    username: string;
    password: string;
    display_name?: string;
    curator_orcid?: string;
    herbarium_header?: string;
    stay_signed_in?: boolean;
    migrate_existing_studies?: boolean;
  }): Promise<AuthSessionResponse> =>
    reqAuthPm("/api/v2/auth/register", { method: "POST", body: JSON.stringify(payload) }),

  loginProfile: (payload: {
    username: string;
    password: string;
    stay_signed_in?: boolean;
  }): Promise<AuthSessionResponse> =>
    reqAuthPm("/api/v2/auth/login", { method: "POST", body: JSON.stringify(payload) }),

  logoutProfile: (): Promise<{ logged_out: boolean; revoked: boolean }> =>
    reqAuthPm("/api/v2/auth/logout", { method: "POST", body: "{}" }),

  updateProfile: (payload: {
    display_name?: string;
    curator_orcid?: string;
    herbarium_header?: string;
    theme?: string;
    locale?: string;
    last_active_study_id?: string;
  }): Promise<{ user: ResearcherProfile }> =>
    reqAuthPm("/api/v2/auth/profile", { method: "PATCH", body: JSON.stringify(payload) }),

  changePassword: (payload: {
    current_password: string;
    new_password: string;
  }): Promise<{ updated: boolean; user: ResearcherProfile }> =>
    reqAuthPm("/api/v2/auth/change-password", { method: "POST", body: JSON.stringify(payload) }),

  deleteAccount: (payload: {
    current_password: string;
  }): Promise<{ deleted: boolean; user_id: string }> =>
    reqAuthPm("/api/v2/auth/delete-account", { method: "POST", body: JSON.stringify(payload) }),

  getProjectState: (studyId: string): Promise<{ study_id: string; project_state: ProjectStateSnapshot }> =>
    reqAuthPm(`/api/v2/projects/${encodeURIComponent(studyId)}/state`),

  saveProjectState: (
    studyId: string,
    state: Partial<ProjectStateSnapshot>,
  ): Promise<{ study_id: string; saved_at: string; project_state: ProjectStateSnapshot }> =>
    reqAuthPm(`/api/v2/projects/${encodeURIComponent(studyId)}/state`, {
      method: "PUT",
      body: JSON.stringify({ state }),
    }),

  exportPmproj: (
    studyId: string,
    payload: { output_path?: string; state?: Partial<ProjectStateSnapshot> },
  ): Promise<ExportPmprojResponse> =>
    reqAuthPm(`/api/v2/projects/${encodeURIComponent(studyId)}/export-pmproj`, {
      method: "POST",
      body: JSON.stringify(payload),
    }),

  getPmprojDownloadUrl: (studyId: string): string => {
    const { baseUrl } = apiClient.getConnection();
    const qs = apiClient.getAuthQueryString("?");
    return `${baseUrl}/api/v2/projects/${encodeURIComponent(studyId)}/download-pmproj${qs}`;
  },

  importPmproj: (pmprojPath: string, activate = true): Promise<ImportPmprojResponse> =>
    reqAuthPm("/api/v2/projects/import-pmproj", {
      method: "POST",
      body: JSON.stringify({ pmproj_path: pmprojPath, activate }),
    }),
};
