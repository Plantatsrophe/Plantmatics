import { expect, test } from "@playwright/test";

test("Empirical Step 07 Synthesis modes, 300-DPI Plate Customizer, per-taxon hex colors, and Tidy Plot-Data Export", async ({
  page,
}) => {
  await page.addInitScript(() => {
    window.localStorage.setItem("plantmatics_wizard_done_v2", "1");
  });
  await page.goto("/", { waitUntil: "networkidle" });

  // Launch Packera Sandbox Mini-Run so authentic vouchers & modality sessions are staged
  await page.getByTestId("launch-tutorial-packera_flatrock").click();
  await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
  await page.getByTestId("coach-close-btn").click();

  // Navigate to Triage & Maps hub
  await page.getByTestId("nav-triage_maps").click();
  await expect(page.getByTestId("tab-novel-synthesis")).toBeVisible();

  // Switch to Tab 2: Novel Taxa & Synthesis
  await page.getByTestId("tab-novel-synthesis").click();
  await expect(page.getByTestId("novel-synthesis-tab")).toBeVisible();
  await expect(page.getByTestId("evidence-manifest-card")).toBeVisible();
  await expect(page.getByTestId("synthesis-scenario-select")).toHaveCount(0);
  await expect(page.getByTestId("scale-firewall-badge")).toBeVisible();
  await expect(page.getByTestId("manifest-crs-badge")).toBeVisible();

  // Switch evolutionary mode empirically without synthetic scenario spoofing
  await page.getByTestId("synthesis-evo-mode-select").selectOption("homoploid_syngameon");
  await expect(page.getByTestId("evidence-manifest-card")).toContainText("Packera");

  // Jump to Tab 3: 300-DPI Plate Customizer
  await page.getByTestId("jump-plate-customizer-btn").click();
  await expect(page.getByTestId("adaptive-plate-customizer-tab")).toBeVisible();
  await expect(page.getByTestId("publication-plate-300dpi")).toBeVisible();

  // Verify Journal Column Width preset & Base Palette switcher
  await page.getByTestId("journal-preset-select").selectOption("journal_double_175mm");
  await page.getByTestId("base-palette-select").selectOption("paul_tol_muted");

  // Customize per-taxon hex color picker and verify live update
  const colorInput = page.getByTestId("taxon-color-input-0");
  await expect(colorInput).toBeVisible();
  await colorInput.fill("#e11d48");
  await expect(page.getByTestId("per-taxon-color-editor")).toContainText("#E11D48");

  // Verify synchronized auto-generated figure caption mentions active genus
  await expect(page.getByTestId("synchronized-caption-text")).toContainText("Packera");

  // Toggle panel slot off and verify dynamic layout compaction
  await page.getByTestId("slot-toggle-slot_geo_eco").click();
  await expect(page.getByTestId("adaptive-slot-slot_geo_eco")).toHaveCount(0);

  // Trigger Tidy Plot-Data (.zip) export
  await page.getByTestId("export-plot-data-btn").click();
  await expect(page.getByTestId("plate-export-status")).toContainText("Plot Data ZIP", { timeout: 10_000 });
});
