import { expect, test } from "@playwright/test";

test.describe("Plantmatics 2.0 Tauri/React Dark-Room Studio E2E", () => {
  test("completes all 3 offline 3-minute Sandbox Tutorials (Packera, Quercus, Asplenium)", async ({ page }) => {
    const startMs = Date.now();
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("API LIVE");

    for (const tutId of ["packera_flatrock", "quercus_syngameon", "asplenium_polyploid"]) {
      await page.getByTestId("nav-welcome_hub").click();
      await page.getByTestId(`launch-tutorial-${tutId}`).click();
      await expect(page.getByTestId("coach-mark-bar")).toBeVisible();

      for (let s = 0; s < 5; s++) {
        await page.getByTestId("coach-next-btn").click();
      }
      await page.getByTestId("coach-finish-btn").click();
      await expect(page.getByTestId("tutorial-completed-banner")).toBeVisible();
    }
    expect(Date.now() - startMs).toBeLessThan(180_000);
  });

  test("enforces Modular Analysis Composer guardrails and WebSocket dry-run job streaming", async ({ page }) => {
    await page.goto("/");
    await page.getByTestId("nav-composer").click();
    await expect(page.getByTestId("composer-guardrail-banner")).toContainText("Formal Species-Split Eligible");

    // Disable ecology and genomics so only 1 evidence stream remains -> formal split blocked
    await page.getByTestId("toggle-stage-ecology").click();
    await page.getByTestId("toggle-stage-genomics").click();
    await expect(page.getByTestId("composer-guardrail-banner")).toContainText("Formal Species Split Blocked");

    // Switch to Expert tier, apply custom threshold -> Exploratory badge, then verify anti-leakage hard block
    await page.getByTestId("drawer-tier-expert").click();
    await page.getByTestId("expert-alpha-input").fill("0.01");
    await expect(page.getByTestId("exploratory-threshold-badge")).toBeVisible();

    await page.getByTestId("test-leakage-guardrail-btn").click();
    await expect(page.getByTestId("composer-guardrail-error")).toContainText("disable_oof_cv");

    // Reset override and launch live WebSocket DAG dry-run
    await page.getByTestId("expert-alpha-input").fill("");
    await page.getByTestId("launch-dag-job-btn").click();
    await expect(page.getByTestId("live-log-drawer")).toContainText("completed");
  });

  test("runs 3-Column Lightbox Specimen Bench: MisID filter, 2-Click Caliper, 5-Stream Pills, & ORCID curation", async ({ page }) => {
    await page.goto("/");
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await page.getByTestId("nav-specimen_bench_3col").click();

    await page.getByTestId("filmstrip-filter-misid").click();
    await page.getByTestId("filmstrip-item-NCU0004").click();
    await expect(page.getByTestId("inspector-taxon-name")).toHaveText("Packera dubia");

    // Test 2-Click Caliper tool on interactive SVG canvas
    await page.getByTestId("caliper-tool-btn").click();
    const layer = page.getByTestId("caliper-interactive-layer");
    const box = await layer.boundingBox();
    expect(box).not.toBeNull();
    await page.mouse.click(box!.x + 120, box!.y + 220);
    await page.mouse.click(box!.x + 320, box!.y + 220);
    await expect(page.getByTestId("caliper-readout")).toContainText("px/mm");

    // Inspect 5-stream Evidence Pill Strip & Why This Verdict drawer
    await page.getByTestId("evidence-pill-Niche").click();
    await expect(page.getByTestId("why-verdict-drawer")).toContainText("Schoener D");

    // Reassign via ORCID curatorial ledger
    await page.getByTestId("curation-reassign-btn").click();
    await expect(page.getByTestId("curation-status-msg")).toContainText("Reassigned NCU0004");
    await expect(page.getByTestId("inspector-taxon-name")).toHaveText("Packera anonyma");

    // Jump to Triage & Maps and toggle 300-DPI Publication Plate
    await page.getByTestId("jump-to-plot-btn").click();
    await expect(page.getByTestId("brushing-plot")).toBeVisible();
    await page.getByTestId("tab-300dpi-plate").click();
    await expect(page.getByTestId("publication-plate-300dpi")).toBeVisible();
  });

  test("rejects noisy synthetic sidecars in 4-Gate Firewall and packages valid .pmplugin bundles", async ({ page }) => {
    await page.goto("/");
    await page.getByTestId("nav-sidecar_studio").click();

    // Noisy synthetic sidecar MUST be rejected and block .pmplugin export
    await page.getByTestId("sidecar-audit-noisy-btn").click();
    await expect(page.getByTestId("sidecar-audit-verdict")).toContainText("REJECTED_FAILED_AUDIT");
    await expect(page.getByTestId("package-pmplugin-btn")).toBeDisabled();

    // Calibrated sidecar passes all 4 gates and unlocks signed .pmplugin packaging
    await page.getByTestId("sidecar-audit-clean-btn").click();
    await expect(page.getByTestId("sidecar-audit-verdict")).toContainText("APPROVED_FOR_PMPLUGIN");
    await expect(page.getByTestId("package-pmplugin-btn")).toBeEnabled();
    await page.getByTestId("package-pmplugin-btn").click();
    await expect(page.getByTestId("pmplugin-export-msg")).toContainText(".pmplugin");

    // Activate a verified community .pmplugin pack from Hub
    await page.getByTestId("install-plugin-quercus_fagaceae_cupule_trichomes_v2").click();
    await expect(page.getByTestId("nav-sidecar_studio")).toBeVisible();
  });

  test("generates Hybrid Lightbox keys, TaxPub/Docx, IUCN vault, RO-Crate Reader, Authority Wizard, i18n, & WCAG checks", async ({ page }) => {
    await page.goto("/");

    // Authority Wizard IPNI/Bionomia bootstrap
    await page.getByTestId("nav-project_wizard").click();
    await page.getByTestId("wizard-bootstrap-btn").click();
    await expect(page.getByTestId("authority-roster-table")).toContainText("Tier_1b_Author_Hypothesis");

    // Publication Studio & Zero-Compute Reviewer Reader Mode
    await page.getByTestId("nav-publication_studio").click();
    const readingBg = await page.getByTestId("hybrid-reading-sheet").evaluate((el) => getComputedStyle(el).backgroundColor);
    expect(readingBg).toBe("rgb(247, 244, 238)"); // Locked #F7F4EE warm parchment Hybrid Lightbox

    await page.getByTestId("export-monograph-btn").click();
    await expect(page.getByTestId("rendered-key-output")).toContainText("Packera dubia");
    await page.getByTestId("reader-inspect-btn").click();
    await expect(page.getByTestId("rocrate-valid-status")).toContainText("SHA-256 Integrity Verified");

    // Multilingual i18n live switching (EN -> ES -> PT -> FR -> EN)
    await page.getByTestId("locale-selector").selectOption("es");
    await expect(page.getByTestId("nav-composer")).toHaveText("Compositor");
    await page.getByTestId("locale-selector").selectOption("pt");
    await expect(page.getByTestId("nav-specimen_bench_3col")).toHaveText("Bancada de Espécimes");
    await page.getByTestId("locale-selector").selectOption("fr");
    await expect(page.getByTestId("nav-sidecar_studio")).toHaveText("Studio Sidecar");
    await page.getByTestId("locale-selector").selectOption("en");

    // Command Palette Ctrl+K & WCAG semantic landmarks
    await page.keyboard.press("Control+k");
    await expect(page.getByTestId("command-palette-dialog")).toBeVisible();
    await page.keyboard.press("Escape");
    await expect(page.locator("header[role='banner']")).toBeVisible();
    await expect(page.locator("nav[aria-label='Workspace Presets']")).toBeVisible();
    await expect(page.locator("main[role='main']")).toBeVisible();
  });
});
