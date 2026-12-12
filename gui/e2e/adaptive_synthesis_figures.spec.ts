import { expect, test } from "@playwright/test";

test("Adaptive Step 07 Synthesis modes, 300-DPI Plate Customizer, per-taxon hex colors, and Tidy Plot-Data Export", async ({
  page,
}) => {
  await page.addInitScript(() => {
    window.localStorage.setItem("plantmatics_wizard_done_v2", "1");
  });
  await page.goto("/", { waitUntil: "networkidle" });

  // Navigate to Triage & Maps hub
  await page.getByTestId("nav-triage_maps").click();
  await expect(page.getByTestId("tab-novel-synthesis")).toBeVisible();

  // Switch to Tab 2: Novel Taxa & Synthesis
  await page.getByTestId("tab-novel-synthesis").click();
  await expect(page.getByTestId("novel-synthesis-tab")).toBeVisible();
  await expect(page.getByTestId("evidence-manifest-card")).toBeVisible();

  // Switch scenario to Borneo Begonia (Single-Locus ITS ASAP + Custom Soil PERMANOVA)
  await page.getByTestId("synthesis-scenario-select").selectOption("sanger_soil_begonia_borneo");
  await expect(page.getByTestId("single-locus-cap-badge")).toBeVisible();
  await expect(page.getByTestId("entity-recommended-rank")).toContainText("Candidate_New_Species_Pending_Nuclear_Data");
  await expect(page.getByTestId("manifest-crs-badge")).toContainText("LAEA");

  // Switch scenario to Australia Eucalyptus (Scale Firewall + EPSG:3577)
  await page.getByTestId("synthesis-scenario-select").selectOption("morph_only_eucalyptus_au");
  await expect(page.getByTestId("scale-firewall-badge")).toBeVisible();
  await expect(page.getByTestId("manifest-crs-badge")).toContainText("3577");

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

  // Verify synchronized auto-generated figure caption mentions active genus & projection
  await expect(page.getByTestId("synchronized-caption-text")).toContainText("Eucalyptus");

  // Toggle panel slot off and verify dynamic layout compaction
  await page.getByTestId("slot-toggle-slot_geo_eco").click();
  await expect(page.getByTestId("adaptive-slot-slot_geo_eco")).toHaveCount(0);

  // Trigger on-demand SVG export and Tidy Plot-Data (.zip) export
  await page.getByTestId("export-plate-svg-btn").click();
  await expect(page.getByTestId("plate-export-status")).toContainText("Exported SVG");

  await page.getByTestId("export-plot-data-btn").click();
  await expect(page.getByTestId("plate-export-status")).toContainText("Plot Data ZIP");
});
