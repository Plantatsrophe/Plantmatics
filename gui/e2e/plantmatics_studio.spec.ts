import crypto from "node:crypto";
import http from "node:http";
import { expect, test } from "@playwright/test";

test.describe.serial("Plantmatics App-Store Studio E2E", () => {
  test("verifies zero terminal UI, real herbarium voucher photography, and real Sandbox Mini-Run launch & gating across all 3 tutorials", async ({ page }) => {
    const startMs = Date.now();
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Zero terminal drawers or console buttons visible anywhere in the GUI
    await expect(page.getByTestId("live-log-drawer")).toHaveCount(0);
    await expect(page.getByTestId("toggle-logs-btn")).toHaveCount(0);

    // All 3 tutorial covers render real high-res WebP herbarium photography
    for (const tutId of ["packera_flatrock", "quercus_syngameon", "asplenium_polyploid"]) {
      const cover = page.getByTestId(`tutorial-cover-${tutId}`);
      await expect(cover).toBeVisible();
      const src = await cover.getAttribute("src");
      expect(src).toMatch(/^\/tutorial_assets\/.+\.webp$/);
      await expect
        .poll(async () => cover.evaluate((img: HTMLImageElement) => img.naturalWidth), { timeout: 10_000 })
        .toBeGreaterThan(400);
    }

    // Launch each Sandbox Mini-Run and verify isolated study badge, 11-chapter interactive Pop-Up, and Run Live Mini-Run gate at Ch.7
    for (const tutId of ["packera_flatrock", "quercus_syngameon", "asplenium_polyploid"]) {
      await page.getByTestId("nav-welcome_hub").click();
      await page.getByTestId(`launch-tutorial-${tutId}`).click();
      await expect(page.getByTestId("study-mode-pill")).toContainText("Sandbox Mini-Run", { timeout: 10_000 });
      await expect(page.getByTestId("coach-mark-bar")).toBeVisible();
      await expect(page.getByTestId("coach-stepper-dots")).toBeVisible();
      await expect(page.getByTestId("tutorial-controls-list")).toBeVisible();
      await expect(page.getByTestId("tutorial-cohort-note")).toBeVisible();
      // Open 11-chapter Syllabus and jump to Ch.7 Run Live Mini-Run step (strictly locked until run completes)
      await page.getByTestId("tutorial-syllabus-toggle").click();
      await expect(page.getByTestId("tutorial-syllabus-popover")).toBeVisible();
      await page.getByTestId("syllabus-chapter-pipeline").click();
      await page.getByTestId("syllabus-step-pipe_execute_minirun").click();
      await expect(page.getByTestId("coach-next-btn")).toBeDisabled();
      await expect(page.getByTestId("coach-next-btn")).toContainText("Run Live Mini-Run First");
      await page.getByTestId("coach-close-btn").click();
    }
    expect(Date.now() - startMs).toBeLessThan(180_000);
  });

  test("verifies Downloads Center progress bars and Composer multi-stage visual progress bar", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("open-downloads-btn").click();
    await expect(page.getByTestId("downloads-modal")).toBeVisible();
    await expect(page.getByTestId("downloads-open-wizard-btn")).toBeVisible();

    const startDlBtn = page.getByTestId("download-start-lm3_unetpp_v9");
    const installedDl = page.getByTestId("download-installed-lm3_unetpp_v9");
    await expect(startDlBtn.or(installedDl)).toBeVisible({ timeout: 10_000 });
    if (await startDlBtn.isVisible()) {
      await startDlBtn.click();
    }
    await expect(installedDl).toBeVisible({ timeout: 10_000 });
    await page.getByTestId("close-downloads-btn").click();

    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("composer-parallel-lane")).toBeVisible();
    await expect(page.getByTestId("toggle-stage-ecology")).toHaveAttribute("role", "switch");
    await expect(page.getByTestId("composer-guardrail-banner")).toContainText("Formal Species-Split Eligible");

    await page.getByTestId("toggle-stage-ecology").click();
    await page.getByTestId("toggle-stage-genomics").click();
    await expect(page.getByTestId("composer-guardrail-banner")).toContainText("Formal Species Split Blocked");

    await page.getByTestId("composer-settings-btn").click();
    await expect(page.getByTestId("settings-modal")).toBeVisible();
    await page.getByTestId("drawer-tier-expert").click();
    await page.getByTestId("expert-alpha-input").fill("0.01");
    await page.getByTestId("test-leakage-guardrail-btn").click();
    await expect(page.getByTestId("settings-guardrail-error")).toContainText("disable_oof_cv");
    await page.getByTestId("close-settings-btn").click();
    await expect(page.getByTestId("exploratory-threshold-badge")).toBeVisible();

    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-analysis").click();
    await page.getByTestId("drawer-tier-expert").click();
    await page.getByTestId("expert-alpha-input").fill("");
    await page.getByTestId("close-settings-btn").click();

    await page.getByTestId("execution-mode-dryrun").click();
    await page.getByTestId("launch-dag-job-btn").click();
    await expect(page.getByTestId("pipeline-progress-pct")).toHaveText("100%");
  });

  test("runs 3-Column Lightbox Specimen Bench on real NCU/NY sheet with caliper, honest pre-run state, & ORCID curation", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();
    await page.getByTestId("nav-specimen_bench_3col").click();

    const firstItem = page.locator("[data-testid^='filmstrip-item-']").first();
    await firstItem.click();
    await expect(page.getByTestId("inspector-taxon-name")).toContainText("Packera");
    await expect(page.getByTestId("unsegmented-voucher-banner")).toBeVisible();

    // 2-click vernier caliper sets real px/mm from zero pre-baked calibration
    await page.getByTestId("caliper-tool-btn").click();
    const layer = page.getByTestId("caliper-interactive-layer");
    const box = await layer.boundingBox();
    expect(box).not.toBeNull();
    await page.mouse.click(box!.x + 120, box!.y + 220);
    await page.mouse.click(box!.x + 320, box!.y + 220);
    await expect(page.getByTestId("caliper-readout")).toContainText("px/mm");
    await expect(page.getByTestId("vernier-caliper-graphic")).toBeVisible();

    // Reassign determination with ORCID archival slip
    await page.getByTestId("reassign-taxon-input").fill("Packera anonyma");
    await page.getByTestId("curation-reassign-btn").click();
    await expect(page.getByTestId("curation-status-msg")).toContainText("Reassigned");
    await expect(page.getByTestId("archival-annotation-slip")).toBeVisible();
    await expect(page.getByTestId("inspector-taxon-name")).toHaveText("Packera anonyma");

    await page.getByTestId("nav-triage_maps").click();
    await expect(page.getByTestId("brushing-plot")).toBeVisible();
    await expect(page.getByTestId("triage-specimen-preview")).toBeVisible();
    await page.getByTestId("tab-300dpi-plate").click();
    await expect(page.getByTestId("publication-plate-300dpi")).toBeVisible();
  });

  test("enforces empirical Sidecar 4-Gate Firewall and downloads community .pmplugin packs", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("nav-sidecar_studio").click();

    await expect(page.getByTestId("package-pmplugin-btn")).toBeDisabled();
    await expect(page.getByTestId("pmplugin-lock-note")).toBeVisible();
    await expect(page.getByTestId("sidecar-audit-clean-btn")).toBeVisible();
    await expect(page.getByTestId("sidecar-audit-noisy-btn")).toBeVisible();

    await page.getByTestId("install-plugin-quercus_fagaceae_cupule_trichomes_v2").click();
    await expect(page.getByTestId("install-plugin-quercus_fagaceae_cupule_trichomes_v2")).toContainText("Installed", { timeout: 10_000 });
  });

  test("keeps settings behind Gear icon, verifies Hybrid Lightbox keys, RO-Crate Reader, i18n, & WCAG", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");

    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();

    await expect(page.getByTestId("locale-selector")).toHaveCount(0);
    await page.getByTestId("open-settings-btn").click();
    await expect(page.getByTestId("settings-modal")).toBeVisible();

    await page.getByTestId("settings-tab-project").click();
    await page.getByTestId("wizard-bootstrap-btn").click();
    await expect(page.getByTestId("authority-roster-table")).toContainText("Tier_1b_Author_Hypothesis", { timeout: 15_000 });

    await page.getByTestId("settings-tab-appearance").click();
    await page.getByTestId("locale-selector").selectOption("es");
    await expect(page.getByTestId("nav-composer")).toHaveText("Compositor");
    await page.getByTestId("locale-selector").selectOption("pt");
    await expect(page.getByTestId("nav-specimen_bench_3col")).toContainText("Bancada de Espécimes");
    await page.getByTestId("locale-selector").selectOption("fr");
    await expect(page.getByTestId("nav-sidecar_studio")).toHaveText("Studio Sidecar");
    await page.getByTestId("locale-selector").selectOption("en");
    await page.getByTestId("settings-tab-compute").click();
    await expect(page.getByTestId("settings-open-wizard-btn")).toBeVisible();
    await page.getByTestId("close-settings-btn").click();

    await page.getByTestId("nav-publication_studio").click();
    const readingBg = await page.getByTestId("hybrid-reading-sheet").evaluate((el) => getComputedStyle(el).backgroundColor);
    expect(readingBg).toBe("rgb(247, 244, 238)");

    await page.getByTestId("export-monograph-btn").click();
    await expect(page.getByTestId("rendered-key-output")).toContainText("Packera");
    await page.getByTestId("reader-inspect-btn").click();
    await expect(page.getByTestId("rocrate-valid-status")).toContainText("SHA-256 Integrity Verified");

    await page.keyboard.press("Control+k");
    await expect(page.getByTestId("command-palette-dialog")).toBeVisible();
    await page.keyboard.press("Escape");
    await expect(page.locator("header[role='banner']")).toBeVisible();
    await expect(page.locator("aside[aria-label='Workspace Presets']")).toBeVisible();
    await expect(page.locator("main[role='main']")).toBeVisible();
  });

  test("opens Install Wizard defaulting to Full Complete Install and installs all Vision Models & Data Packs", async ({ page }) => {
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready", { timeout: 10_000 });
    const skipAuth = page.getByTestId("auth-skip-single-user-btn");
    if (await skipAuth.isVisible({ timeout: 2000 }).catch(() => false)) {
      await skipAuth.click();
    }
    const modal = page.getByTestId("install-wizard-modal");
    try {
      await modal.waitFor({ state: "visible", timeout: 3000 });
    } catch {
      await page.getByTestId("welcome-install-wizard-btn").click();
    }
    await expect(modal).toBeVisible();
    await expect(page.getByTestId("wizard-hardware-pill")).toBeVisible();
    await expect(page.getByTestId("install-profile-full")).toHaveAttribute("aria-pressed", "true");
    await expect(page.getByTestId("wizard-install-all-btn")).toContainText("Install Everything");

    await page.getByTestId("install-profile-custom").click();
    await expect(page.getByTestId("install-profile-custom")).toHaveAttribute("aria-pressed", "true");
    await page.getByTestId("install-profile-full").click();
    await expect(page.getByTestId("install-profile-full")).toHaveAttribute("aria-pressed", "true");

    await page.getByTestId("wizard-install-all-btn").click();
    await expect(page.getByTestId("wizard-complete-pane")).toBeVisible({ timeout: 20_000 });
    await expect(page.getByTestId("wizard-complete-pane")).toContainText("All Vision Models & Data Packs Installed");
    await page.getByTestId("wizard-finish-enter-btn").click();
    await expect(page.getByTestId("install-wizard-modal")).toHaveCount(0);

    await page.reload();
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");
    await expect(page.getByTestId("install-wizard-modal")).toHaveCount(0);
    await page.getByTestId("welcome-install-wizard-btn").click();
    await expect(page.getByTestId("install-wizard-modal")).toBeVisible();
  });

  test("checks, downloads, SHA-256 verifies, and stages app updates inside Settings -> Updates", async ({ page }) => {
    const updateBlob = Buffer.from("PLANTMATICS_9_9_0_E2E_UPDATE_PAYLOAD_".repeat(1024));
    const expectedSha = crypto.createHash("sha256").update(updateBlob).digest("hex");
    let feedPort = 0;

    const feedServer = http.createServer((req, res) => {
      if (req.url === "/latest.json") {
        const feed = {
          version: "9.9.0",
          channel: "stable",
          notes: "Plantmatics 9.9.0 adds new bauplan models and faster Fourier contour extraction.",
          pub_date: "2026-12-20T12:00:00Z",
          platforms: {
            "linux-x86_64": { url: `http://127.0.0.1:${feedPort}/plantmatics-9.9.0.tar.gz`, sha256: expectedSha, size_mb: 0.04 },
            "darwin-aarch64": { url: `http://127.0.0.1:${feedPort}/plantmatics-9.9.0.tar.gz`, sha256: expectedSha, size_mb: 0.04 },
            "windows-x86_64": { url: `http://127.0.0.1:${feedPort}/plantmatics-9.9.0.tar.gz`, sha256: expectedSha, size_mb: 0.04 },
          },
        };
        res.writeHead(200, { "Content-Type": "application/json" });
        res.end(JSON.stringify(feed));
        return;
      }
      if (req.url === "/plantmatics-9.9.0.tar.gz") {
        res.writeHead(200, { "Content-Length": String(updateBlob.length) });
        res.end(updateBlob);
        return;
      }
      res.writeHead(404);
      res.end();
    });

    await new Promise<void>((resolve) => {
      feedServer.listen(0, "127.0.0.1", () => {
        const addr = feedServer.address();
        feedPort = typeof addr === "object" && addr ? addr.port : 0;
        resolve();
      });
    });

    try {
      await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
      await page.goto("/");
      await page.getByTestId("open-settings-btn").click();
      await page.getByTestId("settings-tab-updates").click();
      await expect(page.getByTestId("settings-updates-pane")).toBeVisible();
      await expect(page.getByTestId("updates-current-version")).toContainText(/v\d+\.\d+\.\d+/);

      await page.getByTestId("updates-channel-beta").click();
      await expect(page.getByTestId("updates-channel-beta")).toHaveClass(/active/);
      await page.getByTestId("updates-channel-stable").click();
      await page.getByTestId("updates-toggle-autocheck").click();
      await expect(page.getByTestId("updates-toggle-autocheck")).toHaveAttribute("aria-checked", "false");

      await page.getByTestId("updates-feed-url-input").fill(`http://127.0.0.1:${feedPort}/latest.json`);
      await page.getByTestId("updates-save-feed-btn").click();
      await page.getByTestId("updates-check-btn").click();

      await expect(page.getByTestId("updates-available-card")).toBeVisible();
      await expect(page.getByTestId("updates-available-card")).toContainText("Plantmatics v9.9.0 Available");
      await expect(page.getByTestId("settings-update-dot")).toBeVisible();
      await expect(page.getByTestId("update-available-pill")).toBeVisible();

      await page.getByTestId("updates-download-btn").click();
      await expect(page.getByTestId("updates-apply-btn")).toBeVisible({ timeout: 10_000 });
      await page.getByTestId("updates-apply-btn").click();
      await expect(page.getByTestId("updates-pending-restart-banner")).toContainText("Verified v9.9.0 staged");
    } finally {
      await new Promise<void>((resolve) => feedServer.close(() => resolve()));
    }
  });

  test("verifies 3-step New Study intake, Recent Studies hub, Composer stage popovers, collapsible sidebar, shortcuts, spotlight, & glossary", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    await page.getByTestId("welcome-new-study-btn").click();
    await expect(page.getByTestId("new-study-modal")).toBeVisible();
    await page.getByTestId("new-study-name-input").fill("Blue Ridge Oak Revision");
    await page.getByTestId("new-study-genus-input").fill("Quercus");
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("intake-mode-hybrid").click();
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-create-btn").click();
    await expect(page.getByTestId("new-study-modal")).toHaveCount(0);

    await expect(page.getByTestId("composer-parallel-lane")).toBeVisible();
    await page.getByTestId("stage-gear-ecology").click();
    await expect(page.getByTestId("stage-popover-ecology")).toBeVisible();
    await page.getByTestId("stage-gear-ecology").click();
    await page.getByTestId("glossary-btn-oof_cda").hover();
    await expect(page.getByTestId("glossary-card-oof_cda")).toContainText("Out-of-Fold");
    await page.mouse.move(10, 10);

    await page.getByTestId("execution-mode-dryrun").click();
    await page.getByTestId("launch-dag-job-btn").click();
    await expect(page.getByTestId("composer-inspect-results-btn")).toBeVisible({ timeout: 10_000 });
    await page.getByTestId("composer-inspect-results-btn").click();
    await expect(page.getByTestId("offline-vector-basemap")).toBeVisible();

    await page.getByTestId("nav-welcome_hub").click();
    await expect(page.getByTestId("recent-studies-section")).toContainText("Blue Ridge Oak Revision");

    await page.getByTestId("sidebar-collapse-btn").click();
    await expect(page.locator(".app-frame.sidebar-collapsed")).toBeVisible();
    await page.keyboard.press("Control+b");
    await expect(page.locator(".app-frame.sidebar-collapsed")).toHaveCount(0);
    await page.keyboard.press("?");
    await expect(page.getByTestId("shortcuts-modal")).toBeVisible();
    await page.keyboard.press("Escape");

    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("tutorial-spotlight-ring")).toBeVisible();
  });

  test("verifies Holotype 50/50 split, zero spoofed masks, Undo + ORCID drawer, vector basemap, & herbarium exports", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();
    await page.getByTestId("nav-specimen_bench_3col").click();

    await page.getByTestId("compare-type-btn").click();
    await expect(page.getByTestId("holotype-split-pane")).toBeVisible();
    await page.getByTestId("compare-type-btn").click();

    await expect(page.getByTestId("organ-mask-org_basal_1")).toHaveCount(0);
    await expect(page.getByTestId("unsegmented-voucher-banner")).toBeVisible();
    await expect(page.getByTestId("run-live-onnx-vision-btn")).toBeVisible();

    await page.getByTestId("reassign-taxon-input").fill("Packera sp. nov. Piedmont");
    await page.getByTestId("curation-reassign-btn").click();
    await expect(page.getByTestId("inspector-taxon-name")).toHaveText("Packera sp. nov. Piedmont");
    await expect(page.getByTestId("toast-undo-btn")).toBeVisible();
    await page.getByTestId("toast-undo-btn").click();
    await expect(page.getByTestId("inspector-taxon-name")).not.toHaveText("Packera sp. nov. Piedmont");

    await page.getByTestId("open-curation-history-btn").click();
    await expect(page.getByTestId("curation-history-drawer")).toBeVisible();
    await page.keyboard.press("Escape");

    await page.getByTestId("nav-triage_maps").click();
    await expect(page.getByTestId("offline-vector-basemap")).toBeVisible();
    await page.getByTestId("map-ecoregion-toggle").click();
    await page.getByTestId("triage-search-input").fill("Packera");
    await expect(page.getByTestId("triage-queue-table")).toContainText("Packera");

    await page.getByTestId("nav-publication_studio").click();
    await page.getByTestId("export-dwc-btn").click();
    await page.getByTestId("export-slips-btn").click();
    await page.getByTestId("reveal-exports-btn").click();
    await expect(page.getByTestId("studio-toast")).toContainText("Exports folder ready");
  });

  test("autodetects local hardware, runs Quick Benchmark, persists Compute presets, and shows Activity telemetry", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-compute").click();
    await expect(page.getByTestId("compute-hardware-card")).toBeVisible();
    await expect(page.getByTestId("compute-resolved-summary")).toContainText("threads");

    await page.getByTestId("compute-benchmark-btn").click();
    await expect(page.getByTestId("compute-benchmark-result")).toContainText("sheets/min");

    await page.getByTestId("compute-preset-eco").click();
    await page.getByTestId("compute-provider-select").selectOption("cpu");
    await page.getByTestId("compute-advanced-toggle").click();
    await expect(page.getByTestId("compute-advanced-drawer")).toBeVisible();
    await page.getByTestId("compute-batch-select").selectOption("4");
    await page.getByTestId("compute-warmr-select").selectOption("0");
    await page.getByTestId("compute-save-btn").click();
    await expect(page.getByTestId("compute-resolved-summary")).toContainText("Batch 4");
    await expect(page.getByTestId("compute-resolved-summary")).toContainText("Low-RAM Cold-R");
    await page.getByTestId("close-settings-btn").click();

    await page.reload();
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");
    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("composer-compute-estimate")).toContainText("CPU");

    await page.getByTestId("open-downloads-btn").click();
    await expect(page.getByTestId("activity-telemetry-meter")).toContainText("RAM");
    await page.getByTestId("close-downloads-btn").click();

    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-compute").click();
    await page.getByTestId("compute-preset-balanced").click();
    await page.getByTestId("compute-provider-select").selectOption("auto");
    await page.getByTestId("close-settings-btn").click();
  });

  test("syncs authentic NCBI FASTA/VCF/CCDB genomics and real clipped WorldClim/SOLUS GeoTIFF ecology from launched Sandbox", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Launch real Packera Sandbox Mini-Run (auto-stages real NCBI GenBank FASTA, VCF, CCDB CSV, and 11 real GeoTIFFs)
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-close-btn")).toBeVisible({ timeout: 15_000 });
    await page.getByTestId("coach-close-btn").click();

    await page.getByTestId("nav-genomics_studio").click();
    await expect(page.getByTestId("genomics-studio-workspace")).toBeVisible();
    await expect(page.getByTestId("genomics-load-demo-btn")).toHaveCount(0);
    await page.getByTestId("genomics-sync-study-btn").click();
    await expect(page.getByTestId("genomics-detected-files")).toContainText(".vcf", { timeout: 10_000 });
    await expect(page.getByTestId("genomics-detected-files")).toContainText(".fasta");
    await page.getByTestId("genomics-tab-samples").click();
    await expect(page.getByTestId("genomics-sample-map")).toBeVisible();
    await page.getByTestId("genomics-save-sample-map-btn").click();
    await page.getByTestId("genomics-tab-analyses").click();
    await expect(page.getByTestId("genomics-analysis-picker")).toBeVisible();
    await page.getByTestId("genomics-run-composer-btn").click();
    await expect(page.getByTestId("composer-genomics-summary-pill")).toContainText("files");

    await page.getByTestId("nav-ecology_studio").click();
    await expect(page.getByTestId("ecology-studio-workspace")).toBeVisible();
    await expect(page.getByTestId("ecology-load-demo-btn")).toHaveCount(0);
    await page.getByTestId("ecology-sync-study-btn").click();
    await expect(page.getByTestId("ecology-detected-files")).toContainText("wc2.1_2.5m_bio_", { timeout: 10_000 });
    await page.getByTestId("eco-scenario-toggle-chelsa_cmip6_ssp585_2070").click();
    await page.getByTestId("ecology-tab-hygiene").click();
    await expect(page.getByTestId("ecology-hygiene-panel")).toBeVisible();
    await page.getByTestId("eco-root-depth-select").selectOption("0-60cm");
    await page.getByTestId("ecology-save-hygiene-btn").click();
    await page.getByTestId("ecology-tab-analyses").click();
    await expect(page.getByTestId("ecology-analysis-picker")).toBeVisible();
    await expect(page.getByTestId("ecology-iucn-preview-bar")).toContainText("EOO");
    await page.getByTestId("ecology-run-composer-btn").click();
    await expect(page.getByTestId("composer-ecology-summary-pill")).toContainText("layers");
  });
});
