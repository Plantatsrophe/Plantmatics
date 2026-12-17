import { useEffect, useState } from "react";
import type { CuratorProfile, LocaleCode, ThemeMode } from "../types/plantmatics";
import type { StudyScopePayload } from "../utils/projectScope";

const SESSION_KEY = "plantmatics_session_prefs_v2";

export interface StudySummary {
  study_id: string;
  name: string;
  taxon_rank_mode?: "genus" | "family";
  target_genus: string;
  target_genera?: string[];
  target_family?: string | null;
  target_species?: string[];
  focal_taxon?: string;
  auto_recruit_neighbors?: boolean;
  geographic_scope?: string;
  geographic_scope_label?: string;
  countries?: string[];
  states_provinces?: string[];
  tdwg_regions?: string[];
  bbox?: number[] | null;
  bauplan_id: string;
  evolutionary_mode: string;
  intake_mode?: "online" | "local" | "hybrid";
  determiner_name?: string;
  determiner_orcid?: string;
  herbarium_header?: string;
  study_dir: string;
  exports_dir: string;
  voucher_count: number;
  updated_at: string;
  is_sandbox?: boolean;
  tutorial_id?: string;
}

export interface PersistedSession {
  theme: ThemeMode;
  locale: LocaleCode;
  sidebarCollapsed: boolean;
  autoAdvance: boolean;
  activeTaxonRankMode: "genus" | "family";
  activeGenus: string;
  activeGenera: string[];
  activeFamily: string | null;
  activeSpecies: string[];
  activeAutoRecruitNeighbors: boolean;
  activeGeographicScope: string;
  activeCountries: string[];
  activeStatesProvinces: string[];
  activeTdwgRegions: string[];
  activeBbox: number[] | null;
  activeBauplanId: string;
  activeEvoMode: string;
  curator: CuratorProfile;
  activeStudy: StudySummary | null;
  lastLiveStudy?: StudySummary | null;
}

const LEGACY_PLACEHOLDER_PASSPHRASE = "HerbariumVault#2027";

const DEFAULT_SESSION: PersistedSession = {
  theme: "dark-hybrid",
  locale: "en",
  sidebarCollapsed: false,
  autoAdvance: false,
  activeTaxonRankMode: "genus",
  activeGenus: "Packera",
  activeGenera: ["Packera"],
  activeFamily: null,
  activeSpecies: [],
  activeAutoRecruitNeighbors: false,
  activeGeographicScope: "global",
  activeCountries: [],
  activeStatesProvinces: [],
  activeTdwgRegions: [],
  activeBbox: null,
  activeBauplanId: "herb_rosette_cauline",
  activeEvoMode: "bifurcating_sexual_msc",
  curator: {
    curatorName: "",
    curatorOrcid: "",
    herbariumHeader: "",
    vaultPassphrase: "",
  },
  activeStudy: null,
  lastLiveStudy: null,
};

function readStoredSession(): PersistedSession {
  if (typeof window === "undefined") return DEFAULT_SESSION;
  try {
    const raw = window.localStorage.getItem(SESSION_KEY);
    if (!raw) return DEFAULT_SESSION;
    const parsed = JSON.parse(raw) as Partial<PersistedSession>;
    const rawCur = parsed.curator || ({} as Partial<CuratorProfile>);
    const cleanPass =
      rawCur.vaultPassphrase && rawCur.vaultPassphrase !== LEGACY_PLACEHOLDER_PASSPHRASE
        ? ""
        : "";
    return {
      ...DEFAULT_SESSION,
      ...parsed,
      curator: {
        ...DEFAULT_SESSION.curator,
        ...rawCur,
        vaultPassphrase: cleanPass,
      },
    };
  } catch {
    return DEFAULT_SESSION;
  }
}

export function useSessionPersistence() {
  const [session, setSession] = useState<PersistedSession>(() => readStoredSession());

  useEffect(() => {
    try {
      const sanitized: PersistedSession = {
        ...session,
        curator: {
          ...session.curator,
          vaultPassphrase: "",
        },
      };
      window.localStorage.setItem(SESSION_KEY, JSON.stringify(sanitized));
    } catch {
      // ignore storage quota failures
    }
  }, [session]);

  return [session, setSession] as const;
}

export function applyStudyToSession(prev: PersistedSession, study: StudySummary): PersistedSession {
  return {
    ...prev,
    activeStudy: study,
    lastLiveStudy: study.is_sandbox ? prev.lastLiveStudy : study,
    activeTaxonRankMode: study.taxon_rank_mode || (study.target_family && !study.target_genera?.length ? "family" : "genus"),
    activeGenus: study.target_genus || prev.activeGenus,
    activeGenera: study.target_genera?.length ? study.target_genera : (study.target_genus ? [study.target_genus] : []),
    activeFamily: study.target_family ?? null,
    activeSpecies: Array.isArray(study.target_species) ? study.target_species : [],
    activeAutoRecruitNeighbors: Boolean(study.auto_recruit_neighbors),
    activeGeographicScope: study.geographic_scope || "global",
    activeCountries: Array.isArray(study.countries) ? study.countries : [],
    activeStatesProvinces: Array.isArray(study.states_provinces) ? study.states_provinces : [],
    activeTdwgRegions: Array.isArray(study.tdwg_regions) ? study.tdwg_regions : [],
    activeBbox: Array.isArray(study.bbox) && study.bbox.length === 4 ? study.bbox : null,
    activeBauplanId: study.bauplan_id || prev.activeBauplanId,
    activeEvoMode: study.evolutionary_mode || prev.activeEvoMode,
    curator: {
      ...prev.curator,
      curatorName: study.determiner_name?.trim() || prev.curator.curatorName,
      curatorOrcid: study.determiner_orcid !== undefined ? study.determiner_orcid : prev.curator.curatorOrcid,
      herbariumHeader: study.herbarium_header !== undefined ? study.herbarium_header : prev.curator.herbariumHeader,
    },
  };
}

export function applyScopeToSession(
  prev: PersistedSession,
  scope: StudyScopePayload,
  bauplanId?: string,
  evoMode?: string,
  updatedStudy?: StudySummary | null,
): PersistedSession {
  if (updatedStudy) return applyStudyToSession(prev, updatedStudy);
  return {
    ...prev,
    activeTaxonRankMode: scope.taxon_rank_mode,
    activeGenus: scope.target_genus,
    activeGenera: scope.target_genera,
    activeFamily: scope.target_family,
    activeSpecies: scope.target_species,
    activeAutoRecruitNeighbors: scope.auto_recruit_neighbors,
    activeGeographicScope: scope.geographic_scope,
    activeCountries: scope.countries,
    activeStatesProvinces: scope.states_provinces,
    activeTdwgRegions: scope.tdwg_regions,
    activeBbox: scope.bbox,
    activeBauplanId: bauplanId || prev.activeBauplanId,
    activeEvoMode: evoMode || prev.activeEvoMode,
  };
}
