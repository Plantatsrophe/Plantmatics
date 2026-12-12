import { expect, test } from "@playwright/test";

test.describe("Plantmatics 2.0 Global Voucher Harvester & API Key Vault E2E", () => {
  test("smart-routes global portals, opens contextual 3-step API key prompt, saves key in Settings vault, runs multi-portal harvest, and syncs Composer", async ({ page }) => {
    await page.addInitScript(() => {
      window.localStorage.setItem("plantmatics_wizard_done_v2", "1");
    });
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready", { timeout: 15000 });

    // Navigate to dedicated top-level Voucher Harvester workspace
    await page.getByTestId("nav-voucher_harvester").click();
    await expect(page.getByTestId("voucher-harvester-workspace")).toBeVisible();

    // Enter any vascular plant taxon worldwide and trigger Smart Auto-Routing for South America
    await page.getByTestId("harvester-taxon-input").fill("Eucalyptus");
    await page.getByTestId("harvester-region-select").selectOption("south_america");
    await page.getByTestId("harvester-smart-route-btn").click();

    // Clicking unconfigured optional keyed portal (speciesLink) opens contextual 3-step Key Prompt Modal
    await page.getByTestId("portal-toggle-specieslink").click();
    await expect(page.getByTestId("portal-key-prompt-modal")).toBeVisible();
    await expect(page.getByTestId("prompt-get-free-key-link")).toHaveAttribute("href", /specieslink\.net/);

    // Paste free key inline and verify encrypted local save
    await page.getByTestId("prompt-apikey-input").fill("splink-e2e-free-key-7731");
    await page.getByTestId("prompt-save-test-key-btn").click();
    await expect(page.getByTestId("portal-key-prompt-modal")).toBeHidden({ timeout: 8000 });
    await expect(page.getByTestId("portal-toggle-specieslink")).toContainText("Active");

    // Open Settings -> Portals & API Keys to verify masked preview and save reusable custom portal
    await page.getByTestId("harvester-open-vault-btn").click();
    await expect(page.getByTestId("settings-connections-panel")).toBeVisible();
    await expect(page.getByTestId("vault-status-specieslink")).toContainText("7731");
    await page.getByTestId("custom-portal-name").fill("Regional Andean Herbarium");
    await page.getByTestId("custom-portal-url").fill("https://andes-flora.example.org/portal");
    await page.getByTestId("custom-portal-add-btn").click();
    await expect(page.getByTestId("custom-portal-row-regional_andean_herbarium")).toBeVisible();
    await page.getByTestId("close-settings-btn").click();

    // Run Dry-Run Estimate & Multi-Portal Preview Harvest, then sync to Composer
    await page.getByTestId("harvester-estimate-btn").click();
    await expect(page.getByTestId("harvester-estimate-summary")).toBeVisible();
    await page.getByTestId("harvester-run-demo-btn").click();
    await expect(page.getByTestId("harvester-dedup-summary")).toBeVisible();
    await expect(page.getByTestId("harvested-card-MEL245102")).toBeVisible();

    await page.getByTestId("harvester-send-composer-btn").click();
    await expect(page.getByTestId("composer-harvester-summary-pill")).toContainText("unique vouchers");
  });
});
