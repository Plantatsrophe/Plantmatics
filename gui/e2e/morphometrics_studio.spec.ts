import { expect, test } from "@playwright/test";

test.describe("Plantmatics 2.0 Morphometrics Studio E2E", () => {
  test("navigates to Morphometrics Studio, inspects multi-modal landmarks/traits, switches 12-Bauplan habit & symmetry, picks analyses, and syncs Composer", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Open Morphometrics Studio from Evidence Labs sidebar
    await page.getByTestId("nav-morphometrics_studio").click();
    await expect(page.getByTestId("morphometrics-studio-workspace")).toBeVisible();

    // Load multi-modal vascular-plant example (.tps landmarks + outlines + continuous mm + discrete characters)
    await page.getByTestId("morph-load-demo-btn").click();
    await expect(page.getByTestId("morph-detected-files")).toContainText("landmarks_2d.tps");
    await expect(page.getByTestId("morph-detected-files")).toContainText("mixed_traits_characters.csv");
    await expect(page.getByTestId("morph-capability-pills")).toContainText("100% mm Calibrated");
    await expect(page.getByTestId("morph-capability-pills")).toContainText("Zero-Vision Mode Ready");

    // Tab 2: Verify 12 Bauplan cards, switch to Climbing Vine + Preserve Natural Asymmetry, save
    await page.getByTestId("morph-tab-bauplan").click();
    await expect(page.getByTestId("morph-bauplan-panel")).toBeVisible();
    await expect(page.getByTestId("morph-bauplan-succulent_stem_cladode")).toBeVisible();
    await expect(page.getByTestId("morph-bauplan-aquatic_macrophyte")).toBeVisible();
    await expect(page.getByTestId("morph-bauplan-epiphyte_parasite_reduced")).toBeVisible();
    await page.getByTestId("morph-bauplan-vine_liana_twiner").click();
    await expect(page.getByTestId("morph-symmetry-select")).toHaveValue("preserve_asymmetry");
    await page.getByTestId("morph-save-config-btn").click();

    // Tab 3: Verify 22-analysis picker, Top Key Characters preview, Zero-Vision preset, strict lock & Step 07 preview
    await page.getByTestId("morph-tab-analyses").click();
    await expect(page.getByTestId("morph-analysis-picker")).toBeVisible();
    await expect(page.getByTestId("morph-key-characters-preview")).toContainText("pubescence_type");
    await expect(page.getByTestId("morph-analysis-lock-lm3_bauplan_segmentation")).toContainText("Unavailable");
    await page.getByTestId("morph-preset-zero_vision_tabular_landmarks").click();
    await expect(page.getByTestId("morph-step07-preview")).toContainText("Full Morphological Evidence Stream");
    await page.getByTestId("morph-analysis-toggle-procrustes_gpa_landmarks").click();
    await expect(page.getByTestId("morph-analysis-toggle-procrustes_gpa_landmarks")).toHaveAttribute("aria-checked", "false");
    await page.getByTestId("morph-analysis-toggle-procrustes_gpa_landmarks").click();
    await expect(page.getByTestId("morph-analysis-toggle-procrustes_gpa_landmarks")).toHaveAttribute("aria-checked", "true");

    // Jump back to Analysis Composer and confirm Step 03-04 summary pill updates live
    await page.getByTestId("morph-run-composer-btn").click();
    await expect(page.getByTestId("composer-morph-summary-pill")).toContainText("8 sources");
  });
});
