import { expect, test } from "@playwright/test";

test.describe.serial("Detailed Option A+B Interactive Tutorial & Live Screen Tour", () => {
  test("verifies spotlight cutout, clickable 1..N anatomy pins, auto Settings/sub-tab/popover orchestration, hands-on sync, and run gate", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Launch real Packera Sandbox Mini-Run
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await expect(page.getByTestId("coach-mark-bar")).toBeVisible({ timeout: 15_000 });
    await expect(page.getByTestId("tutorial-dim-backdrop")).toBeVisible();
    await expect(page.getByTestId("tutorial-spotlight-ring")).toBeVisible();
    await expect(page.locator(".tutorial-dim-strip")).toHaveCount(4);
    // Regression guard: ensure no giant 9999px spread box-shadow that can blow WebKitGTK GL texture limits
    const ringShadow = await page.getByTestId("tutorial-spotlight-ring").evaluate((el) => getComputedStyle(el).boxShadow);
    expect(ringShadow).not.toContain("9999px");
    await expect(page.getByTestId("tutorial-chapter-pill")).toContainText("Ch. 1/11");
    await expect(page.getByTestId("tutorial-controls-list")).toBeVisible();
    await expect(page.getByTestId("tutorial-cohort-note")).toContainText("Packera");

    // Regression guard: ensure zero infinite render/mutation loop while sitting idle on Step 1.1
    await page.waitForTimeout(350);
    const idleMutations = await page.evaluate(
      () =>
        new Promise<number>((resolve) => {
          let count = 0;
          const obs = new MutationObserver(() => {
            count += 1;
          });
          obs.observe(document.body, { childList: true, subtree: true, attributes: true });
          window.setTimeout(() => {
            obs.disconnect();
            resolve(count);
          }, 700);
        }),
    );
    expect(idleMutations).toBeLessThan(25);

    // Option B: Clickable numbered callout pins (1..4 in Chrome screen group)
    await expect(page.getByTestId("tutorial-pin-1")).toBeVisible();
    await expect(page.getByTestId("tutorial-pin-3")).toBeVisible();
    await page.getByTestId("tutorial-pin-3").click();
    await expect(page.getByTestId("coach-step-title")).toContainText("3. Study Switcher");

    // Minimize & Expand guide toggle
    await page.getByTestId("coach-minimize-btn").click();
    await expect(page.getByTestId("tutorial-controls-list")).toHaveCount(0);
    await page.getByTestId("coach-minimize-btn").click();
    await expect(page.getByTestId("tutorial-controls-list")).toBeVisible();

    // Advance to Step 1.5 -> automatically opens Settings Modal
    await page.getByTestId("coach-next-btn").click();
    await page.getByTestId("coach-next-btn").click();
    await expect(page.getByTestId("settings-modal")).toBeVisible({ timeout: 8_000 });
    await expect(page.getByTestId("coach-step-title")).toContainText("Settings Dialog");

    // Advance into Ch.2 Harvester -> auto-closes Settings Modal cleanly
    await page.getByTestId("coach-next-btn").click();
    await expect(page.getByTestId("settings-modal")).toHaveCount(0);
    await expect(page.getByTestId("tutorial-chapter-pill")).toContainText("Ch. 2/11");

    // Step 2.2 -> Step 2.3 auto-switches Harvester to Scope & Quality sub-tab
    await page.getByTestId("coach-next-btn").click();
    await page.getByTestId("coach-next-btn").click();
    await expect(page.getByTestId("harvester-bbox-map-card")).toBeVisible({ timeout: 8_000 });

    // Step 2.4 Hands-On Live Checkpoint: Next is blocked until user clicks Sync Active Study Feed (or Skip)
    await page.getByTestId("coach-next-btn").click();
    await expect(page.getByTestId("tutorial-handson-banner")).toBeVisible();
    await expect(page.getByTestId("coach-next-btn")).toBeDisabled();
    await expect(page.getByTestId("tutorial-skip-handson-btn")).toBeVisible();

    // Perform the real live Sync inside the spotlight cutout -> flips green Action Completed & unlocks Next!
    await page.getByTestId("harvester-sync-study-btn").click();
    await expect(page.getByTestId("tutorial-handson-done")).toBeVisible({ timeout: 10_000 });
    await expect(page.getByTestId("coach-next-btn")).toBeEnabled();

    // Advance to Step 2.5 Queue sub-tab showing fused cross-portal duplicates
    await page.getByTestId("coach-next-btn").click();
    await expect(page.getByTestId("harvester-dedup-summary")).toBeVisible({ timeout: 10_000 });

    // Open 11-chapter Syllabus: confirm Post-Run Ch.8 is locked, jump to Ch.7 Step 7.5 auto-opens Stage Gear Popover
    await page.getByTestId("tutorial-syllabus-toggle").click();
    await expect(page.getByTestId("tutorial-syllabus-popover")).toBeVisible();
    await page.getByTestId("syllabus-chapter-bench_postrun").click();
    await expect(page.getByTestId("syllabus-step-bench_filmstrip_triage")).toBeDisabled();
    await page.getByTestId("syllabus-chapter-pipeline").click();
    await page.getByTestId("syllabus-step-pipe_stage_popovers").click();
    await expect(page.getByTestId("stage-popover-ecology")).toBeVisible({ timeout: 8_000 });

    // Step 7.6 closes stage popover and strictly locks Next behind Live Mini-Run
    await page.getByTestId("coach-next-btn").click();
    await expect(page.getByTestId("stage-popover-ecology")).toHaveCount(0);
    await expect(page.getByTestId("coach-next-btn")).toBeDisabled();
    await expect(page.getByTestId("coach-next-btn")).toContainText("Run Live Mini-Run First");
    await expect(page.getByTestId("tutorial-skip-handson-btn")).toHaveCount(0);

    await page.getByTestId("coach-close-btn").click();
    await expect(page.getByTestId("coach-mark-bar")).toHaveCount(0);
  });

  test("launches on-demand Tour Screen inside a Live Study without resetting or switching to Sandbox mode", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Create a persistent Live Study
    await page.getByTestId("welcome-new-study-btn").click();
    await page.getByTestId("new-study-name-input").fill("Piedmont Tour Test Study");
    await page.getByTestId("new-study-genus-input").fill("Packera");
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-create-btn").click();
    await expect(page.getByTestId("new-study-modal")).toHaveCount(0);
    await expect(page.getByTestId("study-mode-pill")).toContainText("Piedmont Tour Test Study");
    await expect(page.getByTestId("topbar-save-project-btn")).toBeVisible();

    // Launch on-demand Tour Screen directly from the Top Bar while inside Pipeline
    await page.getByTestId("topbar-tour-screen-btn").click();
    await expect(page.getByTestId("coach-mark-bar")).toBeVisible({ timeout: 8_000 });
    await expect(page.getByTestId("tutorial-chapter-pill")).toContainText("Screen Tour");
    // Cohort-specific sandbox callout is omitted & Live Study Save button remains visible
    await expect(page.getByTestId("tutorial-cohort-note")).toHaveCount(0);
    await expect(page.getByTestId("study-mode-pill")).toContainText("Piedmont Tour Test Study");
    await expect(page.getByTestId("topbar-save-project-btn")).toBeVisible();

    // Jump straight to Pipeline Stage Popover step inside Screen Tour -> auto-opens stage-popover-ecology
    await page.getByTestId("tutorial-syllabus-toggle").click();
    await page.getByTestId("syllabus-step-pipe_stage_popovers").click();
    await expect(page.getByTestId("stage-popover-ecology")).toBeVisible({ timeout: 8_000 });

    // Navigate to Publication Studio -> Screen Tour auto-dismisses cleanly on workspace switch, then relaunches for Publication
    await page.getByTestId("nav-publication_studio").click();
    await expect(page.getByTestId("coach-mark-bar")).toHaveCount(0);
    await page.getByTestId("topbar-tour-screen-btn").click();
    await expect(page.getByTestId("coach-mark-bar")).toBeVisible();
    await expect(page.getByTestId("coach-step-title")).toContainText("8 Global Flora Key Styles");
    await page.getByTestId("coach-next-btn").click();
    await expect(page.getByTestId("pub-tab-iucn")).toHaveAttribute("aria-selected", "true", { timeout: 6_000 });
    await page.getByTestId("coach-close-btn").click();
  });

  test("auto-recovers from vite:preloadError stale chunk 404 via single cache-busting reload", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("/");
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");

    // Simulate a stale-cache Vite chunk preload failure -> triggers automatic cache-busting reload (?r=...)
    await Promise.all([
      page.waitForURL((u) => u.searchParams.has("r"), { timeout: 10_000 }),
      page.evaluate(() => {
        window.dispatchEvent(new Event("vite:preloadError", { cancelable: true }));
      }),
    ]);
    await expect(page.getByTestId("backend-status-pill")).toHaveText("Ready");
    await expect(page.getByTestId("studio-error-boundary")).toHaveCount(0);
  });
});
