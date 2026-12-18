import { useCallback, useEffect, useState } from "react";
import { authAndPmprojApi } from "../api/authAndPmprojApi";
import { apiClient } from "../api/client";
import type { ToastKind } from "../components/ActionFeedbackPopup";
import type { AuthStatusResponse, ResearcherProfile } from "../types/authAndProjectState";
import type { PersistedSession } from "./useSessionPersistence";

const TOKEN_LOCAL_KEY = "plantmatics_user_token_v1";
const TOKEN_SESSION_KEY = "plantmatics_user_session_token_v1";
const SKIP_FIRST_RUN_KEY = "plantmatics_skip_profile_setup_v1";
const WIZARD_DONE_KEY = "plantmatics_wizard_done_v2";

function loadStoredToken(): string {
  if (typeof window === "undefined") return "";
  return (
    window.sessionStorage.getItem(TOKEN_SESSION_KEY) ||
    window.localStorage.getItem(TOKEN_LOCAL_KEY) ||
    ""
  ).trim();
}

function persistToken(token: string, staySignedIn: boolean): void {
  if (typeof window === "undefined") return;
  window.sessionStorage.removeItem(TOKEN_SESSION_KEY);
  window.localStorage.removeItem(TOKEN_LOCAL_KEY);
  if (!token) return;
  if (staySignedIn) {
    window.localStorage.setItem(TOKEN_LOCAL_KEY, token);
  } else {
    window.sessionStorage.setItem(TOKEN_SESSION_KEY, token);
  }
}

export interface UseUserAuthArgs {
  setSession: React.Dispatch<React.SetStateAction<PersistedSession>>;
  onResetWorkspaceForSwitch: () => void;
  onAuthenticatedReady: (user: ResearcherProfile) => Promise<void>;
  showToast: (msg: string, kind?: ToastKind) => void;
}

export function useUserAuth(args: UseUserAuthArgs) {
  const { setSession, onResetWorkspaceForSwitch, onAuthenticatedReady, showToast } = args;
  const [authStatus, setAuthStatus] = useState<AuthStatusResponse | null>(null);
  const [authGateRequested, setAuthGateRequested] = useState(false);
  const [skippedSingleUser, setSkippedSingleUser] = useState<boolean>(() => {
    if (typeof window === "undefined") return false;
    return (
      window.localStorage.getItem(SKIP_FIRST_RUN_KEY) === "1" ||
      window.localStorage.getItem(WIZARD_DONE_KEY) === "1"
    );
  });

  useEffect(() => {
    const existing = loadStoredToken();
    if (existing) apiClient.setUserToken(existing);
  }, []);

  const syncUserToSession = useCallback(
    (user: ResearcherProfile) => {
      setSession((prev) => ({
        ...prev,
        theme: user.theme || prev.theme,
        locale: user.locale || prev.locale,
        curator: {
          ...prev.curator,
          curatorName: user.display_name || user.username,
          curatorOrcid: user.curator_orcid || "",
          herbariumHeader: user.herbarium_header || "",
        },
      }));
    },
    [setSession],
  );

  const refreshAuthStatus = useCallback(async (): Promise<AuthStatusResponse> => {
    const existing = loadStoredToken();
    if (existing) apiClient.setUserToken(existing);
    const st = await authAndPmprojApi.getAuthStatus();
    if (st.has_users && !st.authenticated) {
      persistToken("", false);
      apiClient.setUserToken(undefined);
    }
    if (st.authenticated && st.active_user) {
      syncUserToSession(st.active_user);
    }
    setAuthStatus(st);
    return st;
  }, [syncUserToSession]);

  const registerResearcher = useCallback(
    async (payload: {
      username: string;
      password: string;
      display_name?: string;
      curator_orcid?: string;
      herbarium_header?: string;
      stay_signed_in?: boolean;
      migrate_existing_studies?: boolean;
    }) => {
      const res = await authAndPmprojApi.registerProfile(payload);
      persistToken(res.token, res.stay_signed_in);
      apiClient.setUserToken(res.token);
      onResetWorkspaceForSwitch();
      syncUserToSession(res.user);
      const nextSt = await authAndPmprojApi.getAuthStatus();
      await onAuthenticatedReady(res.user);
      const migMsg =
        res.migrated_studies && res.migrated_studies > 0
          ? ` Migrated ${res.migrated_studies} existing study(ies) into your workspace.`
          : "";
      showToast(`Signed in as ${res.user.display_name}.${migMsg}`, "success");
      setAuthStatus(nextSt);
      setAuthGateRequested(false);
      return res;
    },
    [onResetWorkspaceForSwitch, syncUserToSession, onAuthenticatedReady, showToast],
  );

  const loginResearcher = useCallback(
    async (payload: { username: string; password: string; stay_signed_in?: boolean }) => {
      const res = await authAndPmprojApi.loginProfile(payload);
      persistToken(res.token, res.stay_signed_in);
      apiClient.setUserToken(res.token);
      onResetWorkspaceForSwitch();
      syncUserToSession(res.user);
      const nextSt = await authAndPmprojApi.getAuthStatus();
      await onAuthenticatedReady(res.user);
      showToast(`Welcome back, ${res.user.display_name}.`, "success");
      setAuthStatus(nextSt);
      setAuthGateRequested(false);
      return res;
    },
    [onResetWorkspaceForSwitch, syncUserToSession, onAuthenticatedReady, showToast],
  );

  const lockOrSwitchResearcher = useCallback(
    async (beforeLock?: () => Promise<void>) => {
      try {
        await beforeLock?.();
      } catch {
        // best-effort save before lock
      }
      await authAndPmprojApi.logoutProfile().catch(() => undefined);
      persistToken("", false);
      apiClient.setUserToken(undefined);
      onResetWorkspaceForSwitch();
      const nextSt = await authAndPmprojApi.getAuthStatus().catch(() => null);
      if (nextSt) setAuthStatus(nextSt);
      setAuthGateRequested(true);
      showToast("Researcher profile locked.", "info");
    },
    [onResetWorkspaceForSwitch, showToast],
  );

  const skipFirstRunProfile = useCallback(() => {
    if (typeof window !== "undefined") {
      window.localStorage.setItem(SKIP_FIRST_RUN_KEY, "1");
    }
    setSkippedSingleUser(true);
    setAuthGateRequested(false);
  }, []);

  const updateActiveUserProfile = useCallback(
    async (patch: {
      display_name?: string;
      curator_orcid?: string;
      herbarium_header?: string;
      theme?: string;
      locale?: string;
    }) => {
      if (!authStatus?.authenticated) return;
      try {
        const res = await authAndPmprojApi.updateProfile(patch);
        setAuthStatus((prev) => (prev ? { ...prev, active_user: res.user } : prev));
      } catch {
        // ignore offline profile sync error
      }
    },
    [authStatus?.authenticated],
  );

  const handleAccountDeleted = useCallback(async () => {
    persistToken("", false);
    apiClient.setUserToken(undefined);
    onResetWorkspaceForSwitch();
    const nextSt = await authAndPmprojApi.getAuthStatus().catch(() => null);
    if (nextSt) setAuthStatus(nextSt);
    setAuthGateRequested(true);
  }, [onResetWorkspaceForSwitch]);

  const mustAuthenticate = Boolean(authStatus?.has_users && !authStatus?.authenticated);
  const showAuthGate = Boolean(
    authStatus &&
      (mustAuthenticate || authGateRequested || (!authStatus.has_users && !skippedSingleUser)),
  );

  return {
    authStatus,
    activeUser: authStatus?.active_user || null,
    mustAuthenticate,
    showAuthGate,
    openAuthGate: () => setAuthGateRequested(true),
    closeAuthGate: () => {
      if (!mustAuthenticate) setAuthGateRequested(false);
    },
    refreshAuthStatus,
    registerResearcher,
    loginResearcher,
    lockOrSwitchResearcher,
    skipFirstRunProfile,
    updateActiveUserProfile,
    handleAccountDeleted,
  };
}
