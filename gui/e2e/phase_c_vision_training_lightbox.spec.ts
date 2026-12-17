import { expect, test } from "@playwright/test";

test.describe("Phase C: 12-Bauplan Lightbox, 2D Landmarks, Bench Traits & Guided Vision Training Studio", () => {
  test("zero fake pre-run masks, 2D landmark clicking, manual bench traits, and 5-step Vision Training Studio + Tutorial", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");

    // 1. Load Fern Sandbox Mini-Run (lycophyte_monilophyte_frond Bauplan)
    await expect(page.getByTestId("launch-tutorial-asplenium_polyploid")).toBeVisible({ timeout: 10000 });
    await page.getByTestId("launch-tutorial-asplenium_polyploid").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();

    await page.getByTestId("nav-specimen_bench_3col").click();
    await expect(page.getByTestId("active-sheet-viewport")).toBeVisible({ timeout: 10000 });

    // Zero spoofed organ boxes before live ONNX run; honest unsegmented banner + Live ONNX trigger appear
    await expect(page.getByTestId("organ-mask-org_ffrond_1")).toHaveCount(0);
    await expect(page.getByTestId("unsegmented-voucher-banner")).toBeVisible();
    await expect(page.getByTestId("run-live-onnx-vision-btn")).toBeVisible();

    // Place 2 homologous 2D landmarks directly on the real herbarium sheet & save (.tps + Study DB)
    await page.getByTestId("landmark-tool-btn").click();
    await expect(page.getByTestId("landmark-bench-drawer")).toBeVisible();
    const overlay = page.getByTestId("caliper-interactive-layer");
    await overlay.click({ position: { x: 180, y: 120 } });
    await overlay.click({ position: { x: 240, y: 260 } });
    await expect(page.getByTestId("placed-landmark-1")).toBeVisible();
    await expect(page.getByTestId("placed-landmark-2")).toBeVisible();
    await page.getByTestId("save-landmarks-btn").click();
    await expect(page.getByTestId("drawer-save-status")).toContainText("2 homologous 2D landmarks");

    // Enter a manual ocular-micrometer bench trait & save
    await page.getByTestId("drawer-tab-bench").click();
    await page.getByTestId("bench-trait-val-0").fill("2.45");
    await page.getByTestId("save-bench-traits-btn").click();
    await expect(page.getByTestId("drawer-save-status")).toContainText("manual bench trait");

    // 2. Navigate to Sidecar Studio, open built-in Training Tutorial, then run Guided 5-Step Vision Training Wizard
    await page.getByTestId("nav-sidecar_studio").click();
    await expect(page.getByTestId("start-training-tutorial-btn")).toBeVisible();
    await page.getByTestId("start-training-tutorial-btn").click();
    await expect(page.getByTestId("vision-training-tutorial-modal")).toBeVisible();
    await page.getByTestId("training-tutorial-next-btn").click();
    await page.getByTestId("training-tutorial-jump-btn").click();
    await expect(page.getByTestId("vision-training-wizard")).toBeVisible();

    // Step 1: enter custom trait name & create training session
    await page.getByTestId("vtrain-step-tab-1").click();
    await page.getByTestId("vtrain-template-coral_ordinal").click();
    await page.getByTestId("vtrain-trait-name-input").fill("Indusium Margin Ciliation");
    await expect(page.getByTestId("vtrain-slug-preview")).toContainText("custom_indusium_margin_ciliation");
    await page.getByTestId("vtrain-create-session-btn").click();

    // Step 2: manually label 6 real herbarium sheets from the active learning queue (zero synthetic seeder!)
    await expect(page.getByTestId("vtrain-seed-starter-btn")).toBeVisible();
    for (let i = 0; i < 6; i++) {
      await page.getByTestId("vtrain-quick-score-input").fill(String(i % 4));
      await page.getByTestId("vtrain-save-label-btn").click();
    }
    await expect(page.getByTestId("vtrain-label-count")).toContainText("6");
    await page.getByTestId("vtrain-hardneg-barcode").click();
    await page.getByTestId("vtrain-goto-train-btn").click();

    // Step 3: Enable Leave-One-Herbarium-Out CV, export Tier 2 bundle, and run real-pixel Tier 1 CPU training
    await page.getByTestId("vtrain-loho-checkbox").check();
    await page.getByTestId("vtrain-export-tier2-btn").click();
    await expect(page.getByTestId("vtrain-status-banner")).toContainText("YOLO/COCO");
    await page.getByTestId("vtrain-run-tier1-btn").click();

    // Step 4: Verify real 4-Gate Firewall scorecard renders honestly (pass or fail without synthetic spoofing)
    await expect(page.getByTestId("vtrain-four-gate-verdict")).toBeVisible({ timeout: 20_000 });
  });
});
