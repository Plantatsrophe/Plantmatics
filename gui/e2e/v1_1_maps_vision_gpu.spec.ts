import { expect, test } from "@playwright/test";

test.describe("Plantmatics Dynamic World Map, GIS Exports, Live ONNX Vision, and GPU Toggle", () => {
  test("verifies MapLibre basemaps, EOO/AOO/GPS overlays, bidirectional map brushing, GIS exports, real GeoTIFF raster overlay, live ONNX preview, and GPU card", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready", { timeout: 15_000 });

    // 1. Launch Packera Sandbox Mini-Run (stages real vouchers + real WorldClim/SOLUS GeoTIFFs)
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();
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

    // 3. Ecology Studio dynamic map & real clipped WorldClim/SOLUS GeoTIFF raster overlay
    await page.getByTestId("nav-ecology_studio").click();
    await page.getByTestId("ecology-sync-study-btn").click();
    await expect(page.getByTestId("ecology-raster-map-panel")).toBeVisible({ timeout: 10_000 });
    await page.getByTestId("ecology-render-raster-btn").click();
    await expect(page.getByTestId("ecology-raster-legend")).toBeVisible({ timeout: 15_000 });

    // 4. Specimen Bench Drop & Run Live ONNX Vision preview (strict 428 gate when models absent in CI)
    const visionStatus = await page.request.get("/api/v2/vision/models-status").then((r) => r.json()).catch(() => ({ ready_count: 0 }));
    const hasCoreOnnx = Number(visionStatus?.ready_count || 0) >= 2;
    await page.getByTestId("nav-specimen_bench_3col").click();
    await expect(page.getByTestId("drop-vision-preview-zone")).toBeVisible();
    await page.getByTestId("drop-vision-file-input").setInputFiles("public/tutorial_assets/packera_01_NY00232445.webp");
    if (hasCoreOnnx) {
      await expect(page.getByTestId("drop-vision-summary")).toBeVisible({ timeout: 45_000 });
      await expect(page.getByTestId("vision-preview-overlay-svg")).toBeVisible();
      await page.getByTestId("drop-vision-clear-btn").click();
      await expect(page.getByTestId("drop-vision-summary")).toHaveCount(0);
    } else {
      await expect(page.getByTestId("drop-vision-error")).toContainText("PM-VISION-MODELS-REQUIRED", { timeout: 10_000 });
      await expect(page.getByTestId("vision-preview-overlay-svg")).toHaveCount(0);
    }

    // 5. Settings -> Compute Optional GPU Acceleration Card
    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-compute").click();
    await expect(page.getByTestId("settings-gpu-accel-card")).toBeVisible();
    await expect(page.getByTestId("gpu-accel-detected-label")).toBeVisible();
    await expect(page.getByTestId("gpu-accel-status-msg")).toBeVisible();
  });
});
