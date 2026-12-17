import { expect, test } from "@playwright/test";

test.describe("Plantmatics Global Voucher Harvester & API Key Vault E2E", () => {
  test("smart-routes global portals, saves API key in vault, syncs real active-study DwC feed, and updates Composer", async ({ page }) => {
    await page.addInitScript(() => {
      window.localStorage.setItem("plantmatics_wizard_done_v2", "1");
    });
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready", { timeout: 15000 });

    // Launch real Packera Sandbox Mini-Run so authentic portal_harvest_raw.json is staged
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();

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

    // Sync authentic active-study multi-portal DwC feed (zero fabricated demo harvest)
    await page.getByTestId("harvester-sync-study-btn").click();
    await expect(page.getByTestId("harvester-dedup-summary")).toBeVisible({ timeout: 10000 });
    await expect(page.getByTestId("harvested-card-NY00232445")).toBeVisible();

    await page.getByTestId("harvester-send-composer-btn").click();
    await expect(page.getByTestId("composer-harvester-summary-pill")).toContainText("unique vouchers");
  });
});
