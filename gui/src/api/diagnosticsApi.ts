import { apiClient } from "./client";
import { buildApiResponseError, buildTransportError, type ErrorCatalogPayload, type StructuredErrorInfo } from "../utils/errorCatalog";

export interface BugReportPayload {
  title: string;
  summary: string;
  steps_to_reproduce: string;
  expected_behavior: string;
  selected_error: StructuredErrorInfo | null;
  session_errors: StructuredErrorInfo[];
  study_scope: Record<string, unknown>;
}

export interface BugReportPreviewResponse {
  title: string;
  markdown: string;
  github_issue_url: string;
  redaction_summary: {
    secrets_scrubbed: boolean;
    coordinates_redacted: boolean;
    home_paths_masked: boolean;
  };
}

export interface BugReportZipResponse extends BugReportPreviewResponse {
  zip_path: string;
  size_bytes: number;
}

async function diagReq<T>(path: string, init?: RequestInit): Promise<T> {
  const conn = apiClient.getConnection();
  const headers: Record<string, string> = { "Content-Type": "application/json" };
  if (conn.apiToken) headers.Authorization = `Bearer ${conn.apiToken}`;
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

export const diagnosticsApi = {
  getErrorCatalog(): Promise<ErrorCatalogPayload> {
    return diagReq("/api/v2/errors/catalog");
  },
  previewBugReport(payload: BugReportPayload): Promise<BugReportPreviewResponse> {
    return diagReq("/api/v2/diagnostics/bug-report/preview", {
      method: "POST",
      body: JSON.stringify(payload),
    });
  },
  exportBugReportZip(payload: BugReportPayload): Promise<BugReportZipResponse> {
    return diagReq("/api/v2/diagnostics/bug-report/export-zip", {
      method: "POST",
      body: JSON.stringify(payload),
    });
  },
  openGitHubIssue(githubIssueUrl: string): Promise<{ opened: boolean; github_issue_url: string }> {
    return diagReq("/api/v2/diagnostics/bug-report/open-github", {
      method: "POST",
      body: JSON.stringify({ github_issue_url: githubIssueUrl }),
    });
  },
};
