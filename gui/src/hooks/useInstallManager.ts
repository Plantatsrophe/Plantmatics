import { useCallback, useEffect, useState } from "react";
import { apiClient } from "../api/client";
import type { AppUpdateStatus, DownloadAsset, InstallStatusResponse } from "../types/plantmatics";

const WIZARD_DONE_KEY = "plantmatics_wizard_done_v2";

export function useInstallManager(showToast: (msg: string) => void) {
  const [installStatus, setInstallStatus] = useState<InstallStatusResponse | null>(null);
  const [updateStatus, setUpdateStatus] = useState<AppUpdateStatus | null>(null);
  const [wizardOpen, setWizardOpen] = useState(false);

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
      }
    }
    return status;
  }, []);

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

  const startDownloadAsset = useCallback(
    async (asset: { asset_id: string; title?: string; category?: string; total_mb?: number }) => {
      try {
        await apiClient.startDownload(asset);
        await refreshInstallStatus(false);
        showToast(`Downloading ${asset.title || asset.asset_id}...`);
      } catch (err) {
        showToast(`Download failed: ${err instanceof Error ? err.message : String(err)}`);
      }
    },
    [refreshInstallStatus, showToast],
  );

  const pauseDownloadAsset = useCallback(
    async (assetId: string) => {
      try {
        await apiClient.pauseDownload(assetId);
        await refreshInstallStatus(false);
        showToast(`Paused download for ${assetId}.`);
      } catch (err) {
        showToast(`Failed to pause download: ${err instanceof Error ? err.message : String(err)}`);
      }
    },
    [refreshInstallStatus, showToast],
  );

  const startInstallBatch = useCallback(
    async (profile: "full" | "custom" | "core", assetIds?: string[]) => {
      try {
        const next = await apiClient.startInstallBatch({ profile, asset_ids: assetIds });
        setInstallStatus(next);
        showToast(
          profile === "full"
            ? "Installing all Vision Models and Data Packs..."
            : `Installing ${profile} package selection...`,
        );
      } catch (err) {
        showToast(`Install batch failed: ${err instanceof Error ? err.message : String(err)}`);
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
  };
}
