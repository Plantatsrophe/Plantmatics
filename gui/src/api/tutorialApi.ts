import { apiClient } from "./client";
import type { CoachMarkStep, WorkspaceId } from "../types/plantmatics";

let screenToursCache: Record<string, CoachMarkStep[]> | null = null;

export async function fetchWorkspaceScreenTours(force = false): Promise<Record<string, CoachMarkStep[]>> {
  if (screenToursCache && !force) return screenToursCache;
  const { baseUrl } = apiClient.getConnection();
  const res = await fetch(`${baseUrl}/api/v2/tutorials/screen-tours`, {
    headers: { ...apiClient.getAuthHeaders() },
  });
  if (!res.ok) {
    throw new Error(`Could not load interactive screen tours (${res.status}).`);
  }
  const data = (await res.json()) as { screen_tours?: Record<string, CoachMarkStep[]> };
  screenToursCache = data.screen_tours || {};
  return screenToursCache;
}

export function getScreenTourTitle(workspace: WorkspaceId): string {
  const names: Record<WorkspaceId, string> = {
    welcome_hub: "Home Hub Tour",
    voucher_harvester: "Harvester Screen Tour",
    specimen_bench_3col: "Specimen Bench Tour",
    morphometrics_studio: "Morphometrics Lab Tour",
    ecology_studio: "Ecology Lab Tour",
    genomics_studio: "Genomics & Cytology Tour",
    composer: "Pipeline Composer Tour",
    triage_maps: "Triage & Maps Tour",
    sidecar_studio: "Custom Models Tour",
    publication_studio: "Publication Studio Tour",
  };
  return names[workspace] || "Interactive Screen Tour";
}
