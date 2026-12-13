import { expect, test } from "@playwright/test";

test.describe("Phase C: 12-Bauplan Lightbox, 2D Landmarks, Bench Traits & Guided Vision Training Studio", () => {
  test("Bauplan-adaptive organ tags, 2D landmark clicking, manual bench traits, and 5-step Vision Training Studio + Tutorial", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");

    // 1. Load Fern tutorial (lycophyte_monilophyte_frond Bauplan) to verify dynamic Lightbox organ tags + 2D landmarks + bench traits
    await expect(page.getByTestId("launch-tutorial-asplenium_polyploid")).toBeVisible({ timeout: 10000 });
    await page.getByTestId("launch-tutorial-asplenium_polyploid").click();

    // Dismiss coach mark overlay so lightbox clicks are unobstructed
    const dismissBtn = page.getByLabel("Dismiss tutorial");
    if (await dismissBtn.isVisible({ timeout: 2000 }).catch(() => false)) {
      await dismissBtn.click();
    }

    await page.getByTestId("nav-specimen_bench_3col").click();
    await expect(page.getByTestId("active-sheet-viewport")).toBeVisible({ timeout: 10000 });

    // Verify fern Bauplan organ tags (fertile_frond / sterile_frond / sori) instead of hardcoded Packera basal/cauline
    await expect(page.getByTestId("organ-mask-org_ffrond_1")).toBeVisible();
    await page.getByTestId("organ-mask-org_ffrond_1").click();
    await expect(page.getByTestId("organ-qc-popover")).toBeVisible();
    await expect(page.getByTestId("organ-zone-sori")).toBeVisible();
    await page.getByTestId("organ-zone-sori").click();

    // Place 2 homologous 2D landmarks directly on the herbarium sheet & save (.tps + Study DB)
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

    // 2. Navigate to Sidecar Studio, open built-in interactive Training Tutorial, then run full 5-Step Guided Vision Training Wizard
    await page.getByTestId("nav-sidecar_studio").click();
    await expect(page.getByTestId("start-training-tutorial-btn")).toBeVisible();
    await page.getByTestId("start-training-tutorial-btn").click();
    await expect(page.getByTestId("vision-training-tutorial-modal")).toBeVisible();
    await page.getByTestId("training-tutorial-next-btn").click();
    await page.getByTestId("training-tutorial-jump-btn").click();
    await expect(page.getByTestId("vision-training-wizard")).toBeVisible();

    // Jump to Step 1, enter a custom trait name & create training session
    await page.getByTestId("vtrain-step-tab-1").click();
    await page.getByTestId("vtrain-template-coral_ordinal").click();
    await page.getByTestId("vtrain-trait-name-input").fill("Indusium Margin Ciliation");
    await expect(page.getByTestId("vtrain-slug-preview")).toContainText("custom_indusium_margin_ciliation");
    await page.getByTestId("vtrain-create-session-btn").click();

    // Step 2: Load starter batch, tag a hard negative barcode, proceed to Step 3
    await expect(page.getByTestId("vtrain-seed-starter-btn")).toBeVisible();
    await page.getByTestId("vtrain-seed-starter-btn").click();
    await expect(page.getByTestId("vtrain-label-count")).toContainText("16");
    await page.getByTestId("vtrain-hardneg-barcode").click();
    await page.getByTestId("vtrain-goto-train-btn").click();

    // Step 3: Enable Leave-One-Herbarium-Out CV, export Tier 2 bundle, and run Tier 1 CPU training
    await page.getByTestId("vtrain-loho-checkbox").check();
    await page.getByTestId("vtrain-export-tier2-btn").click();
    await expect(page.getByTestId("vtrain-status-banner")).toContainText("YOLO/COCO");
    await page.getByTestId("vtrain-run-tier1-btn").click();

    // Step 4: Verify 4-Gate Firewall passed & Visual Error Inspector renders
    await expect(page.getByTestId("vtrain-four-gate-verdict")).toContainText("APPROVED_FOR_PMPLUGIN", { timeout: 10000 });
    await page.getByTestId("vtrain-goto-activate-btn").click();

    // Step 5: Verify Botanical Model Card & Activate + Export signed .pmplugin
    await expect(page.getByTestId("vtrain-model-card")).toContainText("custom_indusium_margin_ciliation");
    await page.getByTestId("vtrain-package-activate-btn").click();
    await expect(page.getByTestId("vtrain-status-banner")).toContainText("signed .pmplugin");
  });
});
