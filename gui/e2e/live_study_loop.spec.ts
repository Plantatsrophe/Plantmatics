import { expect, test } from "@playwright/test";

test.describe.serial("Plantmatics 2.0 Phase A Live Study Loop & Execution Mode", () => {
  test("creates a Live Study, shows guided empty bench, harvests into Study SQLite, and auto-activates Live Run mode", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");
    await expect(page.getByTestId("study-mode-pill")).toContainText("Sandbox Tutorial Mode");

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

    // 3. Harvest global vouchers -> persisted directly into Live Study SQLite & hydrated into Specimen Bench
    await expect(page.getByTestId("voucher-harvester-workspace")).toBeVisible();
    await page.getByTestId("harvester-run-demo-btn").click();
    await expect(page.getByTestId("harvested-card-MEL245102")).toBeVisible();

    await page.getByTestId("nav-specimen_bench_3col").click();
    await expect(page.getByTestId("voucher-filmstrip")).toContainText("MEL245102");

    // 4. Composer now has hydrated Live Study vouchers -> defaults to Run Full Analysis and can toggle Dry Run cleanly
    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("execution-mode-live")).toHaveAttribute("aria-pressed", "true");
    await page.getByTestId("execution-mode-dryrun").click();
    await expect(page.getByTestId("execution-mode-dryrun")).toHaveAttribute("aria-pressed", "true");
    await page.getByTestId("launch-dag-job-btn").click();
    await expect(page.getByTestId("pipeline-progress-pct")).toHaveText("100%", { timeout: 10_000 });
  });
});
