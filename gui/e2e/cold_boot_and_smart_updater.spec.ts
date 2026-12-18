import { expect, test } from "@playwright/test";

function makeShellUpdatePayload(downloading: boolean) {
  return {
    current_version: "1.3.0",
    shell_version: "1.2.2",
    min_shell_version: "1.4.0",
    package_format: "deb",
    shell_outdated: true,
    shell_update_required: true,
    native_shell_supported: true,
    latest_version: "1.4.0",
    platform: "linux-x86_64",
    app_flavor: "core",
    airgapped_mode: false,
    state: "update_available",
    update_available: true,
    channel: "stable",
    auto_check: true,
    auto_download: false,
    feed_url: "",
    effective_feed_url: "https://example.invalid/latest.json",
    skipped_version: "",
    last_checked_utc: "2026-12-17T23:00:00Z",
    release_notes: "Includes desktop shell upgrade.",
    pub_date: "2026-12-17T23:00:00Z",
    download_url: "https://example.invalid/core.tar.gz",
    expected_sha256: "",
    download_pct: 0,
    downloaded_mb: 0,
    total_mb: 26,
    speed_mbps: 0,
    sha256_verified: false,
    staged_installer_path: "",
    pending_restart: false,
    error_message: "",
    native_shell_update: {
      state: downloading ? "downloading" : "idle",
      target_version: "1.4.0",
      asset_name: "Plantmatics.Studio_1.4.0_amd64.deb",
      pct: downloading ? 12 : 0,
      downloaded_mb: downloading ? 112 : 0,
      total_mb: 938,
      sha256_verified: false,
      message: downloading ? "Downloading Plantmatics.Studio_1.4.0_amd64.deb..." : "",
      error_message: "",
    },
  };
}

test.describe("Cold-Boot Hydration, Simplified Names & Smart Shell Updater", () => {
  test("hydrates Tutorial & Workflows after delayed backend boot and routes shell-required updates in one click", async ({ page }) => {
    let healthAttempts = 0;
    await page.route("**/api/v2/health", async (route) => {
      healthAttempts += 1;
      if (healthAttempts <= 2) {
        await route.abort("connectionrefused");
        return;
      }
      await route.continue();
    });

    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready", { timeout: 10_000 });
    await expect(page.locator("#tutorials-heading")).toContainText("Tutorial");
    await expect(page.locator("#recipes-heading")).toContainText("Workflows");
    await expect(page.getByTestId("tutorial-card-packera_flatrock")).toBeVisible({ timeout: 10_000 });
    await expect(page.getByTestId("tutorial-card-quercus_syngameon")).toBeVisible({ timeout: 10_000 });
    await expect(page.getByTestId("tutorial-card-asplenium_polyploid")).toBeVisible({ timeout: 10_000 });
    await expect(page.getByTestId("welcome-recipe-clean_misids")).toBeVisible({ timeout: 10_000 });
    await expect(page.getByTestId("nav-welcome_hub")).toContainText("Home");
    await expect(page.getByTestId("nav-composer")).toContainText("Pipeline");

    let nativeShellCalled = false;
    let tarballCalled = false;
    await page.route("**/api/v2/updates/status", async (route) => {
      await route.fulfill({
        status: 200,
        contentType: "application/json",
        body: JSON.stringify(makeShellUpdatePayload(nativeShellCalled)),
      });
    });
    await page.route("**/api/v2/updates/download", async (route) => {
      tarballCalled = true;
      await route.fulfill({ status: 200, contentType: "application/json", body: "{}" });
    });
    await page.route("**/api/v2/updates/install-native-shell", async (route) => {
      nativeShellCalled = true;
      await route.fulfill({
        status: 200,
        contentType: "application/json",
        body: JSON.stringify(makeShellUpdatePayload(true)),
      });
    });

    await page.reload();
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready", { timeout: 10_000 });
    await page.setViewportSize({ width: 1040, height: 820 });
    await page.getByTestId("open-settings-btn").click();
    await expect(page.getByTestId("settings-tab-appearance").locator("span").first()).toBeVisible();
    await expect(page.getByTestId("settings-tab-appearance")).toContainText("Appearance");
    await expect(page.getByTestId("settings-tab-updates").locator("span").first()).toBeVisible();
    await page.getByTestId("settings-tab-updates").click();
    await expect(page.getByTestId("updates-shell-required-note")).toBeVisible();
    await expect(page.getByTestId("updates-download-btn")).toContainText("Install Full Update");
    await expect(page.getByTestId("updates-shell-outdated-banner")).toHaveCount(0);
    await page.getByTestId("updates-download-btn").click();
    await expect(page.getByTestId("updates-shell-progress")).toBeVisible();
    expect(nativeShellCalled).toBe(true);
    expect(tarballCalled).toBe(false);
  });
});
