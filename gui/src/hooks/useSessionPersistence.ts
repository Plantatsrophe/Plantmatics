import { useEffect, useState } from "react";
import type { CuratorProfile, LocaleCode, ThemeMode } from "../types/plantmatics";

const SESSION_KEY = "plantmatics_session_prefs_v2";

export interface StudySummary {
  study_id: string;
  name: string;
  target_genus: string;
  bauplan_id: string;
  evolutionary_mode: string;
  study_dir: string;
  exports_dir: string;
  voucher_count: number;
  updated_at: string;
}

export interface PersistedSession {
  theme: ThemeMode;
  locale: LocaleCode;
  sidebarCollapsed: boolean;
  autoAdvance: boolean;
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  curator: CuratorProfile;
  activeStudy: StudySummary | null;
}

const DEFAULT_SESSION: PersistedSession = {
  theme: "dark-hybrid",
  locale: "en",
  sidebarCollapsed: false,
  autoAdvance: false,
  activeGenus: "Packera",
  activeBauplanId: "herb_rosette_cauline",
  activeEvoMode: "bifurcating_sexual_msc",
  curator: {
    curatorName: "Brandon Fuller",
    curatorOrcid: "0000-0002-1234-5678",
    vaultPassphrase: "HerbariumVault#2027",
  },
  activeStudy: null,
};

function readStoredSession(): PersistedSession {
  if (typeof window === "undefined") return DEFAULT_SESSION;
  try {
    const raw = window.localStorage.getItem(SESSION_KEY);
    if (!raw) return DEFAULT_SESSION;
    const parsed = JSON.parse(raw) as Partial<PersistedSession>;
    return {
      ...DEFAULT_SESSION,
      ...parsed,
      curator: { ...DEFAULT_SESSION.curator, ...(parsed.curator || {}) },
    };
  } catch {
    return DEFAULT_SESSION;
  }
}

export function useSessionPersistence() {
  const [session, setSession] = useState<PersistedSession>(() => readStoredSession());

  useEffect(() => {
    try {
      window.localStorage.setItem(SESSION_KEY, JSON.stringify(session));
    } catch {
      // ignore storage quota failures
    }
  }, [session]);

  return [session, setSession] as const;
}
