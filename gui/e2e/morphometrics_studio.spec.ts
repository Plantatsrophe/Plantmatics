import { expect, test } from "@playwright/test";

const SAMPLE_TPS = Array.from({ length: 12 }, (_, idx) => {
  const id = `V${String(idx + 1).padStart(2, "0")}`;
  const shift = idx >= 6 ? 12 : 0;
  return [
    "LM=4",
    `${10 + idx * 0.3} ${12 + idx * 0.2}`,
    `${42 + shift + idx * 0.4} ${15 + idx * 0.2}`,
    `${40 + shift + idx * 0.3} ${58 + shift + idx * 0.3}`,
    `${11 + idx * 0.2} ${55 + shift + idx * 0.2}`,
    `ID=${id}`,
    "SCALE=0.05",
  ].join("\n");
}).join("\n");

const SAMPLE_MIXED_CSV = [
  "catalogNumber,species_standardized,institutionCode,pixels_per_mm,blade_length_mm,blade_width_mm,pubescence_type",
  ...Array.from({ length: 6 }, (_, i) => `V${String(i + 1).padStart(2, "0")},Packera dubia,NCU,11.8,${(48 + i * 1.1).toFixed(1)},${(24 + i * 0.6).toFixed(1)},glabrous`),
  ...Array.from({ length: 6 }, (_, i) => `V${String(i + 7).padStart(2, "0")},Packera anonyma,NY,11.8,${(82 + i * 1.4).toFixed(1)},${(39 + i * 0.8).toFixed(1)},tomentose`),
].join("\n");

test.describe("Plantmatics Morphometrics Studio E2E", () => {
  test("uploads real landmarks & mixed trait CSVs, switches 12-Bauplan habit & symmetry, picks analyses, and syncs Composer", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Open Morphometrics Studio from Evidence Labs sidebar
    await page.getByTestId("nav-morphometrics_studio").click();
    await expect(page.getByTestId("morphometrics-studio-workspace")).toBeVisible();
    await expect(page.getByTestId("morph-load-demo-btn")).toHaveCount(0);

    // Upload genuine .tps landmarks + mixed continuous/discrete traits CSV
    await page.getByTestId("morph-file-upload-input").setInputFiles([
      { name: "landmarks_2d.tps", mimeType: "text/plain", buffer: Buffer.from(SAMPLE_TPS) },
      { name: "mixed_traits_characters.csv", mimeType: "text/csv", buffer: Buffer.from(SAMPLE_MIXED_CSV) },
    ]);
    await expect(page.getByTestId("morph-detected-files")).toContainText("landmarks_2d.tps", { timeout: 10_000 });
    await expect(page.getByTestId("morph-detected-files")).toContainText("mixed_traits_characters.csv");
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
    await expect(page.getByTestId("composer-morph-summary-pill")).toContainText("2 sources");
  });
});
