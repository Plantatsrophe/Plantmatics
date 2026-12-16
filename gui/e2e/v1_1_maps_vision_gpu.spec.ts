import { expect, test } from "@playwright/test";

test.describe("Plantmatics v1.1.0: Dynamic World Map, GIS Exports, Drop & Run Vision, and GPU Toggle", () => {
  test("verifies MapLibre basemaps, EOO/AOO/GPS overlays, bidirectional map brushing, GIS exports, Harvester bbox map, Ecology raster overlay, Drop & Run Vision, and GPU card", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready", { timeout: 15_000 });

    // 1. Launch Packera tutorial and open Triage & Maps
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    const dismissBtn = page.getByLabel("Dismiss tutorial");
    if (await dismissBtn.isVisible({ timeout: 2000 }).catch(() => false)) {
      await dismissBtn.click();
    }
    await page.getByTestId("nav-triage_maps").click();
    await expect(page.getByTestId("brushing-map")).toBeVisible();
    await expect(page.getByTestId("offline-vector-basemap")).toBeVisible();

    // Basemap switching (Satellite, Topo, Light, Dark, Offline Vector)
    for (const style of ["satellite", "topo", "light_carto", "dark_carto", "offline_vector"]) {
      await page.getByTestId(`basemap-btn-${style}`).click();
      await expect(page.getByTestId("offline-vector-basemap")).toHaveAttribute("data-basemap-style", style);
    }

    // Layer toggles (EOO Hulls, AOO 2km, GPS Radius, Ecoregions)
    await page.getByTestId("map-aoo-toggle").click();
    await page.getByTestId("map-uncertainty-toggle").click();
    await page.getByTestId("map-ecoregion-toggle").click();

    // Bidirectional map brushing: draw box directly on the map
    await page.getByTestId("map-brush-toggle").click();
    const mapBox = await page.getByTestId("offline-vector-basemap").boundingBox();
    expect(mapBox).not.toBeNull();
    await page.mouse.move(mapBox!.x + 40, mapBox!.y + 30);
    await page.mouse.down();
    await page.mouse.move(mapBox!.x + mapBox!.width - 40, mapBox!.y + mapBox!.height - 30);
    await page.mouse.up();
    await expect(page.getByTestId("clear-brush-btn")).toBeVisible();
    await page.getByTestId("clear-brush-btn").click();
    await expect(page.getByTestId("clear-brush-btn")).toHaveCount(0);

    // One-click GIS exports (.gpkg, .geojson, .kml)
    await page.getByTestId("map-export-gpkg-btn").click();
    await expect(page.getByTestId("map-export-receipt")).toContainText(".gpkg", { timeout: 10_000 });
    await page.getByTestId("map-export-geojson-btn").click();
    await expect(page.getByTestId("map-export-receipt")).toContainText(".geojson", { timeout: 10_000 });
    await page.getByTestId("map-export-kml-btn").click();
    await expect(page.getByTestId("map-export-receipt")).toContainText(".kml", { timeout: 10_000 });

    // 2. Voucher Harvester interactive map bounding-box drawing
    await page.getByTestId("nav-voucher_harvester").click();
    await page.getByTestId("harvester-tab-scope").click();
    await expect(page.getByTestId("harvester-bbox-map")).toBeVisible();
    await page.getByTestId("harvester-bbox-preset-eastern_na").click();
    await expect(page.getByTestId("harvester-bbox-input")).toHaveValue(/-95\.000,24\.500,-66\.000,49\.000/);
    await page.getByTestId("harvester-bbox-clear-btn").click();
    await expect(page.getByTestId("harvester-bbox-input")).toHaveValue("");

    // 3. Ecology Studio dynamic map & terra SDM raster overlay
    await page.getByTestId("nav-ecology_studio").click();
    await page.getByTestId("ecology-load-demo-btn").click();
    await expect(page.getByTestId("ecology-raster-map-panel")).toBeVisible();
    await page.getByTestId("ecology-render-raster-btn").click();
    await expect(page.getByTestId("ecology-raster-legend")).toBeVisible({ timeout: 10_000 });

    // 4. Specimen Bench Drop & Run Vision live preview
    await page.getByTestId("nav-specimen_bench_3col").click();
    await expect(page.getByTestId("drop-vision-preview-zone")).toBeVisible();
    await page.getByTestId("drop-vision-file-input").setInputFiles("public/tutorial_assets/asplenium_01_CSUNIV0000620.webp");
    await expect(page.getByTestId("drop-vision-summary")).toBeVisible({ timeout: 15_000 });
    await expect(page.getByTestId("vision-preview-overlay-svg")).toBeVisible();
    await expect(page.getByTestId("drop-vision-ruler-badge")).toBeVisible();
    await page.getByTestId("drop-vision-clear-btn").click();
    await expect(page.getByTestId("drop-vision-summary")).toHaveCount(0);

    // 5. Settings -> Compute Optional GPU Acceleration Card
    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-compute").click();
    await expect(page.getByTestId("settings-gpu-accel-card")).toBeVisible();
    await expect(page.getByTestId("gpu-accel-detected-label")).toBeVisible();
    await expect(page.getByTestId("gpu-accel-status-msg")).toBeVisible();
  });
});
