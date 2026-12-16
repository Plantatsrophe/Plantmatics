import crypto from "node:crypto";
import http from "node:http";
import { expect, test } from "@playwright/test";

test.describe.serial("Plantmatics App-Store Studio E2E", () => {
  test("verifies zero terminal UI, real herbarium voucher photography, and completes all 3 offline tutorials", async ({ page }) => {
    const startMs = Date.now();
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Zero terminal drawers or console buttons visible anywhere in the GUI
    await expect(page.getByTestId("live-log-drawer")).toHaveCount(0);
    await expect(page.getByTestId("toggle-logs-btn")).toHaveCount(0);

    // All 3 tutorial covers render real WebP herbarium photography (not cartoon SVGs)
    for (const tutId of ["packera_flatrock", "quercus_syngameon", "asplenium_polyploid"]) {
      const cover = page.getByTestId(`tutorial-cover-${tutId}`);
      await expect(cover).toBeVisible();
      const src = await cover.getAttribute("src");
      expect(src).toMatch(/^\/tutorial_assets\/.+\.webp$/);
      await expect
        .poll(async () => cover.evaluate((img: HTMLImageElement) => img.naturalWidth), { timeout: 10_000 })
        .toBeGreaterThan(400);
    }

    for (const tutId of ["packera_flatrock", "quercus_syngameon", "asplenium_polyploid"]) {
      await page.getByTestId("nav-welcome_hub").click();
      await page.getByTestId(`launch-tutorial-${tutId}`).click();
      await expect(page.getByTestId("coach-mark-bar")).toBeVisible();
      await expect(page.getByTestId("coach-stepper-dots")).toBeVisible();
      for (let s = 0; s < 5; s++) {
        await page.getByTestId("coach-next-btn").click();
      }
      await page.getByTestId("coach-finish-btn").click();
      await expect(page.getByTestId("tutorial-completed-banner")).toBeVisible();
    }
    expect(Date.now() - startMs).toBeLessThan(180_000);
  });

  test("verifies Downloads Center progress bars and Composer multi-stage visual progress bar", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("open-downloads-btn").click();
    await expect(page.getByTestId("downloads-modal")).toBeVisible();
    await expect(page.getByTestId("downloads-open-wizard-btn")).toBeVisible();

    await page.getByTestId("download-start-lm3_unetpp_v9").click();
    await expect(page.getByTestId("download-installed-lm3_unetpp_v9")).toBeVisible({ timeout: 10_000 });
    await page.getByTestId("close-downloads-btn").click();

    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("composer-parallel-lane")).toBeVisible();
    await expect(page.getByTestId("toggle-stage-ecology")).toHaveAttribute("role", "switch");
    await expect(page.getByTestId("composer-guardrail-banner")).toContainText("Formal Species-Split Eligible");

    // Partial modality check
    await page.getByTestId("toggle-stage-ecology").click();
    await page.getByTestId("toggle-stage-genomics").click();
    await expect(page.getByTestId("composer-guardrail-banner")).toContainText("Formal Species Split Blocked");

    // Advanced guardrails live behind the Gear Settings sheet
    await page.getByTestId("composer-settings-btn").click();
    await expect(page.getByTestId("settings-modal")).toBeVisible();
    await page.getByTestId("drawer-tier-expert").click();
    await page.getByTestId("expert-alpha-input").fill("0.01");
    await page.getByTestId("test-leakage-guardrail-btn").click();
    await expect(page.getByTestId("settings-guardrail-error")).toContainText("disable_oof_cv");
    await page.getByTestId("close-settings-btn").click();
    await expect(page.getByTestId("exploratory-threshold-badge")).toBeVisible();

    // Clear custom alpha in Settings and launch job -> visual pipeline progress bar reaches 100%
    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-analysis").click();
    await page.getByTestId("drawer-tier-expert").click();
    await page.getByTestId("expert-alpha-input").fill("");
    await page.getByTestId("close-settings-btn").click();

    await page.getByTestId("launch-dag-job-btn").click();
    await expect(page.getByTestId("pipeline-progress-pct")).toHaveText("100%");
  });

  test("runs 3-Column Lightbox Specimen Bench on real NCU/herbarium sheet with caliper, 5-Stream Pills, & ORCID curation", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await page.getByTestId("nav-specimen_bench_3col").click();

    await page.getByTestId("filmstrip-filter-misid").click();
    const firstMisid = page.locator("[data-testid^='filmstrip-item-']").first();
    await firstMisid.click();
    await expect(page.getByTestId("inspector-taxon-name")).toHaveText("Packera dubia");

    await page.getByTestId("caliper-tool-btn").click();
    const layer = page.getByTestId("caliper-interactive-layer");
    const box = await layer.boundingBox();
    expect(box).not.toBeNull();
    await page.mouse.click(box!.x + 120, box!.y + 220);
    await page.mouse.click(box!.x + 320, box!.y + 220);
    await expect(page.getByTestId("caliper-readout")).toContainText("px/mm");
    await expect(page.getByTestId("vernier-caliper-graphic")).toBeVisible();

    await page.getByTestId("evidence-pill-Niche").click();
    await expect(page.getByTestId("why-verdict-drawer")).toContainText("Schoener D");

    await page.getByTestId("curation-reassign-btn").click();
    await expect(page.getByTestId("curation-status-msg")).toContainText("Reassigned");
    await expect(page.getByTestId("archival-annotation-slip")).toBeVisible();
    await expect(page.getByTestId("inspector-taxon-name")).toHaveText("Packera anonyma");

    await page.getByTestId("jump-to-plot-btn").click();
    await expect(page.getByTestId("brushing-plot")).toBeVisible();
    await expect(page.getByTestId("triage-specimen-preview")).toBeVisible();
    await expect(page.getByTestId("triage-queue-table")).not.toContainText("Likely_Misidentification");
    await page.getByTestId("tab-300dpi-plate").click();
    await expect(page.getByTestId("publication-plate-300dpi")).toBeVisible();
  });

  test("rejects noisy synthetic sidecars in 4-Gate Firewall and downloads community .pmplugin packs with progress bar", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("nav-sidecar_studio").click();

    await page.getByTestId("sidecar-audit-noisy-btn").click();
    await expect(page.getByTestId("sidecar-audit-verdict")).toContainText("REJECTED_FAILED_AUDIT");
    await expect(page.getByTestId("package-pmplugin-btn")).toBeDisabled();
    await expect(page.getByTestId("pmplugin-lock-note")).toBeVisible();

    await page.getByTestId("sidecar-audit-clean-btn").click();
    await expect(page.getByTestId("sidecar-audit-verdict")).toContainText("APPROVED_FOR_PMPLUGIN");
    await expect(page.getByTestId("package-pmplugin-btn")).toBeEnabled();
    await page.getByTestId("package-pmplugin-btn").click();
    await expect(page.getByTestId("pmplugin-export-msg")).toContainText(".pmplugin");

    await page.getByTestId("install-plugin-quercus_fagaceae_cupule_trichomes_v2").click();
    await expect(page.getByTestId("install-plugin-quercus_fagaceae_cupule_trichomes_v2")).toContainText("Installed", { timeout: 10_000 });
  });

  test("keeps all settings behind the Gear icon, verifies Hybrid Lightbox keys, RO-Crate Reader, i18n, & WCAG", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");

    // Language & Theme selectors are NOT cluttering the top bar; they live behind the Gear icon
    await expect(page.getByTestId("locale-selector")).toHaveCount(0);
    await page.getByTestId("open-settings-btn").click();
    await expect(page.getByTestId("settings-modal")).toBeVisible();

    // Authority Bootstrap inside Settings -> Project & Authority
    await page.getByTestId("settings-tab-project").click();
    await page.getByTestId("wizard-bootstrap-btn").click();
    await expect(page.getByTestId("authority-roster-table")).toContainText("Tier_1b_Author_Hypothesis");

    // Switch Language inside Settings -> Appearance
    await page.getByTestId("settings-tab-appearance").click();
    await page.getByTestId("locale-selector").selectOption("es");
    await expect(page.getByTestId("nav-composer")).toHaveText("Compositor");
    await page.getByTestId("locale-selector").selectOption("pt");
    await expect(page.getByTestId("nav-specimen_bench_3col")).toContainText("Bancada de Espécimes");
    await expect(page.getByTestId("sidebar-misid-badge")).toHaveText("1");
    await page.getByTestId("locale-selector").selectOption("fr");
    await expect(page.getByTestId("nav-sidecar_studio")).toHaveText("Studio Sidecar");
    await page.getByTestId("locale-selector").selectOption("en");
    await page.getByTestId("settings-tab-compute").click();
    await expect(page.getByTestId("settings-open-wizard-btn")).toBeVisible();
    await page.getByTestId("close-settings-btn").click();

    // Publication Studio Hybrid Lightbox (#F7F4EE) + RO-Crate Reader
    await page.getByTestId("nav-publication_studio").click();
    const readingBg = await page.getByTestId("hybrid-reading-sheet").evaluate((el) => getComputedStyle(el).backgroundColor);
    expect(readingBg).toBe("rgb(247, 244, 238)");

    await page.getByTestId("export-monograph-btn").click();
    await expect(page.getByTestId("rendered-key-output")).toContainText("Packera dubia");
    await page.getByTestId("reader-inspect-btn").click();
    await expect(page.getByTestId("rocrate-valid-status")).toContainText("SHA-256 Integrity Verified");

    // Command Palette & WCAG landmarks
    await page.keyboard.press("Control+k");
    await expect(page.getByTestId("command-palette-dialog")).toBeVisible();
    await page.keyboard.press("Escape");
    await expect(page.locator("header[role='banner']")).toBeVisible();
    await expect(page.locator("aside[aria-label='Workspace Presets']")).toBeVisible();
    await expect(page.locator("main[role='main']")).toBeVisible();
  });

  test("auto-opens first-launch Install Wizard defaulting to Full Complete Install and installs all Vision Models & Data Packs", async ({ page }) => {
    await page.goto("/");
    await expect(page.getByTestId("install-wizard-modal")).toBeVisible();
    await expect(page.getByTestId("wizard-hardware-pill")).toBeVisible();
    await expect(page.getByTestId("install-profile-full")).toHaveAttribute("aria-pressed", "true");
    await expect(page.getByTestId("wizard-install-all-btn")).toContainText("Install Everything");

    // Verify Custom mode unlocks macOS toggles, then switch back to default Full Complete Install
    await page.getByTestId("install-profile-custom").click();
    await expect(page.getByTestId("wizard-toggle-global_tdwg_climate_index")).toBeEnabled();
    await page.getByTestId("install-profile-full").click();
    await expect(page.getByTestId("install-profile-full")).toHaveAttribute("aria-pressed", "true");

    // Trigger full install -> watch animated progress -> reach verified completion -> enter Studio
    await page.getByTestId("wizard-install-all-btn").click();
    await expect(page.getByTestId("wizard-complete-pane")).toBeVisible({ timeout: 20_000 });
    await expect(page.getByTestId("wizard-complete-pane")).toContainText("All Vision Models & Data Packs Installed");
    await page.getByTestId("wizard-finish-enter-btn").click();
    await expect(page.getByTestId("install-wizard-modal")).toHaveCount(0);

    // Reloading does not auto-reopen once completed, and manual relaunch from Welcome Hub works cleanly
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

      // Toggle release channel & macOS switches cleanly
      await page.getByTestId("updates-channel-beta").click();
      await expect(page.getByTestId("updates-channel-beta")).toHaveClass(/active/);
      await page.getByTestId("updates-channel-stable").click();
      await page.getByTestId("updates-toggle-autocheck").click();
      await expect(page.getByTestId("updates-toggle-autocheck")).toHaveAttribute("aria-checked", "false");

      // Point feed to local signed test feed, check for updates, download, verify SHA-256, and stage restart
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

    // 3-step New Study creation flow on Welcome Hub
    await page.getByTestId("welcome-new-study-btn").click();
    await expect(page.getByTestId("new-study-modal")).toBeVisible();
    await page.getByTestId("new-study-name-input").fill("Blue Ridge Oak Revision");
    await page.getByTestId("new-study-genus-input").fill("Quercus");
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("intake-mode-hybrid").click();
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-create-btn").click();
    await expect(page.getByTestId("new-study-modal")).toHaveCount(0);

    // Lands in Analysis Composer -> focused Stage Gear Popover + Glossary Popover
    await expect(page.getByTestId("composer-parallel-lane")).toBeVisible();
    await page.getByTestId("stage-gear-ecology").click();
    await expect(page.getByTestId("stage-popover-ecology")).toBeVisible();
    await page.getByTestId("stage-gear-ecology").click();
    await page.getByTestId("glossary-btn-oof_cda").hover();
    await expect(page.getByTestId("glossary-card-oof_cda")).toContainText("Out-of-Fold");
    await page.mouse.move(10, 10);

    // Launch run and follow post-run Inspect Results CTA
    await page.getByTestId("launch-dag-job-btn").click();
    await expect(page.getByTestId("composer-inspect-results-btn")).toBeVisible({ timeout: 10_000 });
    await page.getByTestId("composer-inspect-results-btn").click();
    await expect(page.getByTestId("offline-vector-basemap")).toBeVisible();

    // Return to Welcome Hub -> verify created study appears in Recent Studies
    await page.getByTestId("nav-welcome_hub").click();
    await expect(page.getByTestId("recent-studies-section")).toContainText("Blue Ridge Oak Revision");

    // Collapsible Sidebar (Ctrl+B) and Shortcuts Modal (?)
    await page.getByTestId("sidebar-collapse-btn").click();
    await expect(page.locator(".app-frame.sidebar-collapsed")).toBeVisible();
    await page.keyboard.press("Control+b");
    await expect(page.locator(".app-frame.sidebar-collapsed")).toHaveCount(0);
    await page.keyboard.press("?");
    await expect(page.getByTestId("shortcuts-modal")).toBeVisible();
    await page.keyboard.press("Escape");

    // Tutorial Spotlight Ring anchors cleanly to target element
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("tutorial-spotlight-ring")).toBeVisible();
  });

  test("verifies Holotype 50/50 split, clickable organ mask QC, floating micro-loupe, Undo + ORCID drawer, vector basemap, & herbarium exports", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await page.getByTestId("nav-specimen_bench_3col").click();

    // Toggle 50/50 Holotype Split Compare
    await page.getByTestId("compare-type-btn").click();
    await expect(page.getByTestId("holotype-split-pane")).toBeVisible();
    await page.getByTestId("compare-type-btn").click();

    // Click an organ mask contour -> open Organ QC Popover -> exclude & change zone
    await page.getByTestId("organ-mask-org_basal_1").click();
    await expect(page.getByTestId("organ-qc-popover")).toBeVisible();
    await page.getByTestId("organ-zone-cauline").click();
    await page.getByTestId("organ-toggle-exclude-btn").click();

    // Click a bottom micro-organ thumbnail -> Floating Micro-Loupe + Swap to Main Stage
    const firstMicro = page.locator("[data-testid^='micro-thumb-']").first();
    if ((await firstMicro.count()) > 0) {
      await firstMicro.click();
      await expect(page.getByTestId("micro-loupe-card")).toBeVisible();
      await page.getByTestId("micro-loupe-swap-btn").click();
    }

    // Searchable Taxon Reassign + Toast Undo (Cmd+Z) + ORCID Audit History Drawer
    await page.getByTestId("reassign-taxon-input").fill("Packera sp. nov. Piedmont");
    await page.getByTestId("curation-reassign-btn").click();
    await expect(page.getByTestId("inspector-taxon-name")).toHaveText("Packera sp. nov. Piedmont");
    await expect(page.getByTestId("toast-undo-btn")).toBeVisible();
    await page.getByTestId("toast-undo-btn").click();
    await expect(page.getByTestId("inspector-taxon-name")).not.toHaveText("Packera sp. nov. Piedmont");

    await page.getByTestId("open-curation-history-btn").click();
    await expect(page.getByTestId("curation-history-drawer")).toBeVisible();
    await page.keyboard.press("Escape");

    // Offline Vector Basemap + Ecoregions toggle + Triage Queue search
    await page.getByTestId("nav-triage_maps").click();
    await expect(page.getByTestId("offline-vector-basemap")).toBeVisible();
    await page.getByTestId("map-ecoregion-toggle").click();
    await page.getByTestId("triage-search-input").fill("Packera");
    await expect(page.getByTestId("triage-queue-table")).toContainText("Packera");

    // Publication Studio Herbarium Write-Back + Printable Slips + Reveal Folder
    await page.getByTestId("nav-publication_studio").click();
    await page.getByTestId("export-dwc-btn").click();
    await page.getByTestId("export-slips-btn").click();
    await page.getByTestId("reveal-exports-btn").click();
    await expect(page.getByTestId("studio-toast")).toContainText("Exports folder ready");
  });

  test("autodetects local hardware, runs Quick Benchmark, persists Compute parallelization presets, and shows live Activity telemetry", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Open Settings -> Compute & HPC and verify hardware autodetection cards
    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-compute").click();
    await expect(page.getByTestId("compute-hardware-card")).toBeVisible();
    await expect(page.getByTestId("compute-resolved-summary")).toContainText("threads");

    // Run 3-second Quick Benchmark
    await page.getByTestId("compute-benchmark-btn").click();
    await expect(page.getByTestId("compute-benchmark-result")).toContainText("sheets/min");

    // Switch to Eco preset, then customize threads + accelerator inside Advanced Hardware drawer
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

    // Reload and verify persisted Compute settings survive reload + update Composer pre-flight estimate
    await page.reload();
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");
    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("composer-compute-estimate")).toContainText("CPU");

    // Verify live Activity telemetry meter inside Downloads & Activity modal
    await page.getByTestId("open-downloads-btn").click();
    await expect(page.getByTestId("activity-telemetry-meter")).toContainText("RAM");
    await page.getByTestId("close-downloads-btn").click();

    // Reset back to Balanced preset cleanly
    await page.getByTestId("open-settings-btn").click();
    await page.getByTestId("settings-tab-compute").click();
    await page.getByTestId("compute-preset-balanced").click();
    await page.getByTestId("compute-provider-select").selectOption("auto");
    await page.getByTestId("close-settings-btn").click();
  });

  test("navigates to Genomics Studio workspace, inspects multi-format data, edits Sample Map, picks analyses, and syncs Composer summary", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Open top-level Genomics Studio from Evidence Labs sidebar section
    await page.getByTestId("nav-genomics_studio").click();
    await expect(page.getByTestId("genomics-studio-workspace")).toBeVisible();

    // Load mixed multi-format dataset (VCF with depths + plastid FASTA + cytology + metadata)
    await page.getByTestId("genomics-load-demo-btn").click();
    await expect(page.getByTestId("genomics-detected-files")).toContainText("radseq_snps.vcf");
    await expect(page.getByTestId("genomics-detected-files")).toContainText("plastid_rbcL.fasta");
    await expect(page.getByTestId("genomics-capability-pills")).toContainText("Allele Read Depths");

    // Verify interactive Sample & Voucher Map tab
    await page.getByTestId("genomics-tab-samples").click();
    await expect(page.getByTestId("genomics-sample-map")).toBeVisible();
    await page.getByTestId("genomics-save-sample-map-btn").click();

    // Verify 21-analysis capability picker: switch to Fast Triage, toggle an analysis, inspect lock badge & Step 07 preview
    await page.getByTestId("genomics-tab-analyses").click();
    await expect(page.getByTestId("genomics-analysis-picker")).toBeVisible();
    await expect(page.getByTestId("analysis-lock-coalescent_species_tree")).toContainText("Unavailable");
    await page.getByTestId("genomics-preset-fast_triage").click();
    await expect(page.getByTestId("genomics-step07-preview")).toContainText("Tier 1 Full Nuclear Phylogenomics");
    await page.getByTestId("analysis-toggle-popgen_diversity_fst").click();
    await expect(page.getByTestId("analysis-toggle-popgen_diversity_fst")).toHaveAttribute("aria-checked", "true");

    // Jump back to Analysis Composer and confirm Step 06 card shows live Genomics summary pill
    await page.getByTestId("genomics-run-composer-btn").click();
    await expect(page.getByTestId("composer-genomics-summary-pill")).toContainText("4 files");
  });

  test("navigates to Ecology Studio workspace, inspects multi-source layers, edits hygiene, picks analyses, and syncs Composer", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");
    await page.getByTestId("nav-ecology_studio").click();
    await expect(page.getByTestId("ecology-studio-workspace")).toBeVisible();
    await page.getByTestId("ecology-load-demo-btn").click();
    await expect(page.getByTestId("ecology-detected-files")).toContainText("custom_elevation.asc");
    await expect(page.getByTestId("ecology-detected-files")).toContainText("100% overlap");
    await expect(page.getByTestId("ecology-capability-pills")).toContainText("24 Clean Localities");
    await page.getByTestId("eco-scenario-toggle-chelsa_cmip6_ssp585_2070").click();
    await page.getByTestId("ecology-tab-hygiene").click();
    await expect(page.getByTestId("ecology-hygiene-panel")).toBeVisible();
    await expect(page.getByTestId("eco-quarantine-summary")).toContainText("2 occurrence");
    await page.getByTestId("eco-root-depth-select").selectOption("0-60cm");
    await page.getByTestId("ecology-save-hygiene-btn").click();
    await page.getByTestId("ecology-tab-analyses").click();
    await expect(page.getByTestId("ecology-analysis-picker")).toBeVisible();
    await expect(page.getByTestId("ecology-iucn-preview-bar")).toContainText("EOO");
    await page.getByTestId("ecology-preset-fast_point_niche").click();
    await expect(page.getByTestId("ecology-step07-preview")).toContainText("Full Ecological Evidence Stream");
    await page.getByTestId("eco-analysis-toggle-climate_shift_paleo_proj").click();
    await expect(page.getByTestId("eco-analysis-toggle-climate_shift_paleo_proj")).toHaveAttribute("aria-checked", "true");
    await page.getByTestId("ecology-run-composer-btn").click();
    await expect(page.getByTestId("composer-ecology-summary-pill")).toContainText("5 layers");
  });
});
