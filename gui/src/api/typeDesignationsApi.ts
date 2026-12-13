import { buildApiResponseError, buildTransportError } from "../utils/errorCatalog";
import type {
  SaveTypeDesignationPayload,
  SaveTypeDesignationResponse,
  TypeCandidatesResponse,
  TypeDesignationsListResponse,
} from "../types/typeDesignation";
import { apiClient } from "./client";

async function reqTypeApi<T>(path: string, init?: RequestInit): Promise<T> {
  const conn = apiClient.getConnection();
  const headers: Record<string, string> = {
    "Content-Type": "application/json",
    ...(init?.headers as Record<string, string> | undefined),
  };
  if (conn.apiToken) {
    headers.Authorization = `Bearer ${conn.apiToken}`;
  }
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

export const typeDesignationsApi = {
  listTypeDesignations(followupDir?: string): Promise<TypeDesignationsListResponse> {
    const qs = followupDir ? `?followup_dir=${encodeURIComponent(followupDir)}` : "";
    return reqTypeApi<TypeDesignationsListResponse>(`/api/v2/curation/type-designations${qs}`);
  },

  getTypeCandidates(params: {
    conceptId: string;
    includeAllStudyVouchers?: boolean;
    q?: string;
    followupDir?: string;
  }): Promise<TypeCandidatesResponse> {
    const sp = new URLSearchParams({ concept_id: params.conceptId });
    if (params.includeAllStudyVouchers) sp.set("include_all_study_vouchers", "true");
    if (params.q?.trim()) sp.set("q", params.q.trim());
    if (params.followupDir) sp.set("followup_dir", params.followupDir);
    return reqTypeApi<TypeCandidatesResponse>(`/api/v2/curation/type-candidates?${sp.toString()}`);
  },

  saveTypeDesignation(payload: SaveTypeDesignationPayload): Promise<SaveTypeDesignationResponse> {
    return reqTypeApi<SaveTypeDesignationResponse>("/api/v2/curation/type-designations", {
      method: "POST",
      body: JSON.stringify(payload),
    });
  },

  revokeTypeDesignation(
    designationId: number,
    params: { curatorName: string; curatorOrcid?: string; rationale?: string },
  ): Promise<{ revoked_designation_id: number; action_id: number; concept_id: string }> {
    const sp = new URLSearchParams({ curator_name: params.curatorName });
    if (params.curatorOrcid) sp.set("curator_orcid", params.curatorOrcid);
    if (params.rationale) sp.set("rationale", params.rationale);
    return reqTypeApi(`/api/v2/curation/type-designations/${designationId}?${sp.toString()}`, {
      method: "DELETE",
    });
  },
};
