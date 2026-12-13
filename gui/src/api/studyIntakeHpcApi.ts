import { apiClient } from "./client";

export interface ByoTablePreviewResponse {
  filename: string;
  format: string;
  headers: string[];
  n_rows: number;
  sample_rows: Array<Record<string, string>>;
  suggested_mapping: Record<string, string>;
  canonical_fields: string[];
}

export interface ByoTableDraft {
  filename: string;
  content_text?: string;
  content_base64?: string;
  file_path?: string;
  column_mapping: Record<string, string>;
  image_folder?: string;
  filter_to_study_scope?: boolean;
  n_rows: number;
}

export interface ByoTableImportResponse {
  import_summary: {
    format: string;
    filename: string;
    n_imported: number;
    n_matched_images: number;
    rejected_citizen_science: number;
    n_out_of_scope_flagged?: number;
    n_filtered_out_of_scope?: number;
    catalog_numbers: string[];
    column_mapping: Record<string, string>;
  };
  study: Record<string, unknown>;
  voucher_count: number;
}

export interface HpcExportResponse {
  output_dir: string;
  scheduler: string;
  job_name: string;
  manifest_path: string;
  slurm_path: string | null;
  pbs_path: string | null;
  files: string[];
  slurm_preview: string;
  pbs_preview: string;
}

async function postJson<T>(path: string, body: Record<string, unknown>): Promise<T> {
  const conn = apiClient.getConnection();
  const headers: Record<string, string> = { "Content-Type": "application/json" };
  if (conn.apiToken) headers.Authorization = `Bearer ${conn.apiToken}`;
  const resp = await fetch(`${conn.baseUrl || ""}${path}`, {
    method: "POST",
    headers,
    body: JSON.stringify(body),
  });
  if (!resp.ok) {
    const txt = await resp.text();
    let msg = txt;
    try {
      const parsed = JSON.parse(txt) as { detail?: string };
      if (parsed.detail) msg = parsed.detail;
    } catch {
      // keep raw text
    }
    throw new Error(msg || `HTTP ${resp.status}`);
  }
  return (await resp.json()) as T;
}

export const studyIntakeHpcApi = {
  previewVoucherTable(payload: {
    filename: string;
    content_text?: string;
    content_base64?: string;
    file_path?: string;
  }): Promise<ByoTablePreviewResponse> {
    return postJson<ByoTablePreviewResponse>("/api/v2/projects/preview-table", payload);
  },

  importVoucherTable(
    studyId: string,
    payload: {
      filename: string;
      column_mapping: Record<string, string>;
      content_text?: string;
      content_base64?: string;
      file_path?: string;
      image_folder?: string;
      curator_name?: string;
      curator_orcid?: string;
      filter_to_study_scope?: boolean;
    },
  ): Promise<ByoTableImportResponse> {
    return postJson<ByoTableImportResponse>(
      `/api/v2/projects/${encodeURIComponent(studyId)}/import-table`,
      payload,
    );
  },

  exportHpcScripts(payload: {
    scheduler: "both" | "slurm" | "pbs";
    study_name?: string;
    target_genus?: string;
    bauplan_id?: string;
    evolutionary_mode?: string;
    modalities?: string[];
    cpus: number;
    mem_gb: number;
    gpus: number;
    walltime: string;
    partition: string;
    queue: string;
    account?: string;
    email?: string;
    job_name?: string;
    output_dir?: string;
  }): Promise<HpcExportResponse> {
    return postJson<HpcExportResponse>("/api/v2/compute/export-hpc", payload);
  },
};
