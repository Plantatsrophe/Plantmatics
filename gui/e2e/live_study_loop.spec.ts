import { expect, test } from "@playwright/test";

test.describe.serial("Plantmatics Live Study Loop & Execution Mode", () => {
  test("boots clean with no active study, creates a Live Study, shows guided empty bench, and runs real Sandbox Mini-Run Composer", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");
    await expect(page.getByTestId("study-mode-pill")).toContainText("No Study Active");

    // 1. Create a brand-new Live Study for Eucalyptus
    await page.getByTestId("welcome-new-study-btn").click();
    await page.getByTestId("new-study-name-input").fill("Tasmanian Gum Live Study");
    await page.getByTestId("new-study-genus-input").fill("Eucalyptus");
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-create-btn").click();
    await expect(page.getByTestId("new-study-modal")).toHaveCount(0);

    // Header pill switches explicitly to Live Study mode
    await expect(page.getByTestId("study-mode-pill")).toContainText("Live Study: Tasmanian Gum Live Study");

    // 2. Empty Live Study shows Guided Empty State on Specimen Bench
    await page.getByTestId("nav-specimen_bench_3col").click();
    await expect(page.getByTestId("bench-empty-study-state")).toBeVisible();
    await page.getByTestId("bench-empty-open-harvester").click();

    // 3. Voucher Harvester offers real Live Online Harvest & Active Study Feed Sync (zero spoofed demo buttons)
    await expect(page.getByTestId("voucher-harvester-workspace")).toBeVisible();
    await expect(page.getByTestId("harvester-run-live-btn")).toBeVisible();
    await expect(page.getByTestId("harvester-sync-study-btn")).toBeVisible();
    await expect(page.getByTestId("harvester-run-demo-btn")).toHaveCount(0);

    // 4. Launch real Packera Sandbox Mini-Run -> wait for async launch + coach mark before dismissing
    await page.getByTestId("nav-welcome_hub").click();
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();
    await expect(page.getByTestId("study-mode-pill")).toContainText("Sandbox Mini-Run");

    await page.getByTestId("nav-specimen_bench_3col").click();
    await expect(page.getByTestId("voucher-filmstrip")).toContainText("NY00232445");

    // 5. Composer defaults to Run Full Analysis and supports Dry Run cleanly
    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("execution-mode-live")).toHaveAttribute("aria-pressed", "true");
    await page.getByTestId("execution-mode-dryrun").click();
    await expect(page.getByTestId("execution-mode-dryrun")).toHaveAttribute("aria-pressed", "true");
    await page.getByTestId("launch-dag-job-btn").click();
    await expect(page.getByTestId("pipeline-progress-pct")).toHaveText("100%", { timeout: 10_000 });
  });

  test("configures geographic scope dropdown and comma-separated focal species with printed instructions and cross-workspace sync", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    await page.getByTestId("welcome-new-study-btn").click();
    await expect(page.getByTestId("project-species-instructions")).toBeVisible();
    await expect(page.getByTestId("project-species-instructions")).toContainText("commas");

    await page.getByTestId("new-study-genus-input").fill("Eucalyptus");
    await page.getByTestId("project-geo-scope-select").selectOption("australia");
    await page.getByTestId("quick-country-AU").click();
    await page.getByTestId("project-species-input").fill("globulus, regnans");

    await expect(page.getByTestId("species-chip-eucalyptus_globulus")).toBeVisible();
    await expect(page.getByTestId("species-chip-eucalyptus_regnans")).toBeVisible();
    await expect(page.getByTestId("new-study-name-input")).toHaveValue(/AU Eucalyptus Study|Australia & Tasmania Eucalyptus Study/);

    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("intake-mode-online").click();
    await page.getByTestId("new-study-next-btn").click();
    await expect(page.getByTestId("new-study-review-card")).toContainText("Eucalyptus globulus, Eucalyptus regnans");
    await expect(page.getByTestId("new-study-review-card")).toContainText("Australia & Tasmania");
    await expect(page.getByTestId("new-study-create-btn")).toContainText("Open Harvester");
    await page.getByTestId("new-study-create-btn").click();

    await expect(page.getByTestId("voucher-harvester-workspace")).toBeVisible();
    await expect(page.getByTestId("harvester-taxon-input")).toHaveValue("Eucalyptus globulus, Eucalyptus regnans");
    await expect(page.getByTestId("harvester-region-select")).toHaveValue("australia");

    await page.getByTestId("harvester-region-select").selectOption("oceania");
    await expect(page.getByTestId("harvester-sync-study-scope-btn")).toBeVisible();
    await page.getByTestId("harvester-sync-study-scope-btn").click();

    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("composer-taxon-scope-kpi")).toContainText("Eucalyptus (2 species)");
    await expect(page.getByTestId("composer-geo-scope-kpi")).toContainText("Oceania");
  });
});
