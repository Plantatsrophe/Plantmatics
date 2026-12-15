import { useCallback, useEffect, useRef, useState } from "react";
import { apiClient } from "../api/client";
import type { ToastKind } from "../components/ActionFeedbackPopup";
import type { AppUpdateStatus, DownloadAsset, InstallStatusResponse } from "../types/plantmatics";

const WIZARD_DONE_KEY = "plantmatics_wizard_done_v2";

export function useInstallManager(showToast: (msg: string, undoableOrKind?: boolean | ToastKind) => void) {
  const [installStatus, setInstallStatus] = useState<InstallStatusResponse | null>(null);
  const [updateStatus, setUpdateStatus] = useState<AppUpdateStatus | null>(null);
  const [wizardOpen, setWizardOpen] = useState(false);
  const seenErrorsRef = useRef<Record<string, string>>({});
  const autoStartedModelsRef = useRef(false);
  const autoCheckedUpdateRef = useRef(false);

  const refreshInstallStatus = useCallback(async (checkFirstLaunch = false) => {
    const [status, upd] = await Promise.all([
      apiClient.getInstallStatus(),
      apiClient.getUpdateStatus().catch(() => null),
    ]);
    setInstallStatus(status);
    if (upd) setUpdateStatus(upd);
    if (checkFirstLaunch) {
      const doneLocally =
        typeof window !== "undefined" && window.localStorage.getItem(WIZARD_DONE_KEY) === "1";
      if (!status.setup_completed && !doneLocally) {
        setWizardOpen(true);
        if (
          status.auto_download_models &&
          !status.all_installed &&
          !status.airgapped_mode &&
          status.active_downloads === 0 &&
          !autoStartedModelsRef.current
        ) {
          autoStartedModelsRef.current = true;
          void apiClient
            .startInstallBatch({ profile: "full" })
            .then((next) => {
              setInstallStatus(next);
              showToast("Downloading Vision Models automatically...", "info");
            })
            .catch(() => undefined);
        }
      }
      if (
        status.auto_download_models &&
        upd &&
        upd.auto_check &&
        !upd.airgapped_mode &&
        upd.state === "idle" &&
        !autoCheckedUpdateRef.current
      ) {
        autoCheckedUpdateRef.current = true;
        window.setTimeout(() => {
          void apiClient
            .checkForUpdates()
            .then((checked) => {
              setUpdateStatus(checked);
              if (checked.update_available && checked.latest_version) {
                showToast(
                  `Plantmatics v${checked.latest_version} is available — click Update in the top bar or open Settings → Updates.`,
                  "info",
                );
              }
            })
            .catch(() => undefined);
        }, 2500);
      }
    }
    return status;
  }, [showToast]);

  const assets: DownloadAsset[] = installStatus?.assets || [];
  const isBusy =
    (installStatus?.active_downloads || 0) > 0 ||
    assets.some((d) => d.status === "downloading" || d.status === "verifying");

  useEffect(() => {
    if (!isBusy) return;
    const id = window.setInterval(() => {
      void apiClient.getInstallStatus().then(setInstallStatus).catch(() => undefined);
    }, 160);
    return () => window.clearInterval(id);
  }, [isBusy]);

  useEffect(() => {
    for (const a of assets) {
      const msg = (a.error_message || "").trim();
      if (msg && seenErrorsRef.current[a.asset_id] !== msg) {
        seenErrorsRef.current[a.asset_id] = msg;
        showToast(`Download failed for ${a.title}: ${msg}`, "error");
      } else if (!msg && seenErrorsRef.current[a.asset_id]) {
        delete seenErrorsRef.current[a.asset_id];
      }
    }
  }, [assets, showToast]);

  const startDownloadAsset = useCallback(
    async (asset: { asset_id: string; title?: string; category?: string; total_mb?: number }) => {
      try {
        delete seenErrorsRef.current[asset.asset_id];
        showToast(`Downloading ${asset.title || asset.asset_id}...`, "info");
        await apiClient.startDownload(asset);
        await refreshInstallStatus(false);
      } catch (err) {
        showToast(`Download failed: ${err instanceof Error ? err.message : String(err)}`, "error");
      }
    },
    [refreshInstallStatus, showToast],
  );

  const pauseDownloadAsset = useCallback(
    async (assetId: string) => {
      try {
        await apiClient.pauseDownload(assetId);
        await refreshInstallStatus(false);
        showToast(`Paused download for ${assetId}.`, "info");
      } catch (err) {
        showToast(`Failed to pause download: ${err instanceof Error ? err.message : String(err)}`, "error");
      }
    },
    [refreshInstallStatus, showToast],
  );

  const startInstallBatch = useCallback(
    async (profile: "full" | "custom" | "core", assetIds?: string[]) => {
      try {
        seenErrorsRef.current = {};
        const next = await apiClient.startInstallBatch({ profile, asset_ids: assetIds });
        setInstallStatus(next);
        showToast(
          profile === "full"
            ? "Downloading all Vision Models and Data Packs..."
            : `Downloading ${profile} package selection...`,
          "info",
        );
      } catch (err) {
        showToast(`Install batch failed: ${err instanceof Error ? err.message : String(err)}`, "error");
      }
    },
    [showToast],
  );

  const finishInstallWizard = useCallback(async () => {
    if (typeof window !== "undefined") {
      window.localStorage.setItem(WIZARD_DONE_KEY, "1");
    }
    try {
      const next = await apiClient.completeInstallWizard();
      setInstallStatus(next);
      showToast("Setup wizard completed.");
    } catch (err) {
      showToast(`Failed to save setup completion: ${err instanceof Error ? err.message : String(err)}`);
    }
  }, [showToast]);

  const toggleAssetEnabled = useCallback(
    async (assetId: string, enabled: boolean) => {
      try {
        const next = await apiClient.setAssetEnabled(assetId, enabled);
        setInstallStatus(next);
        showToast(`${enabled ? "Enabled" : "Disabled"} model for analysis.`, "info");
      } catch (err) {
        showToast(`Failed to update model toggle: ${err instanceof Error ? err.message : String(err)}`, "error");
      }
    },
    [showToast],
  );

  return {
    installStatus,
    updateStatus,
    setUpdateStatus,
    downloads: assets,
    wizardOpen,
    setWizardOpen,
    refreshInstallStatus,
    startDownloadAsset,
    pauseDownloadAsset,
    startInstallBatch,
    finishInstallWizard,
    toggleAssetEnabled,
  };
}
