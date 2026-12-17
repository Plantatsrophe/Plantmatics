import { expect, test, type Page } from "@playwright/test";

interface OverlapReport {
  a: string;
  b: string;
  dx: number;
  dy: number;
}

async function findVisibleControlOverlaps(page: Page, rootSelector: string): Promise<OverlapReport[]> {
  return page.evaluate((sel) => {
    const root = document.querySelector(sel);
    if (!root) return [];
    const nodes = Array.from(
      root.querySelectorAll<HTMLElement>("input:not([type='hidden']), select, textarea, button"),
    ).filter((el) => {
      const st = window.getComputedStyle(el);
      if (st.display === "none" || st.visibility === "hidden" || Number(st.opacity) === 0) return false;
      const r = el.getBoundingClientRect();
      return r.width > 4 && r.height > 4;
    });

    const labelOf = (el: HTMLElement) =>
      el.dataset.testid ||
      el.getAttribute("aria-label") ||
      el.getAttribute("placeholder") ||
      (el.textContent || "").trim().slice(0, 28) ||
      el.tagName.toLowerCase();

    const hits: OverlapReport[] = [];
    for (let i = 0; i < nodes.length; i += 1) {
      const a = nodes[i];
      const ra = a.getBoundingClientRect();
      for (let j = i + 1; j < nodes.length; j += 1) {
        const b = nodes[j];
        if (a.contains(b) || b.contains(a)) continue;
        const rb = b.getBoundingClientRect();
        const dx = Math.min(ra.right, rb.right) - Math.max(ra.left, rb.left);
        const dy = Math.min(ra.bottom, rb.bottom) - Math.max(ra.top, rb.top);
        if (dx > 2.5 && dy > 2.5) {
          hits.push({ a: labelOf(a), b: labelOf(b), dx: Math.round(dx), dy: Math.round(dy) });
        }
      }
    }
    return hits;
  }, rootSelector);
}

const VIEWPORTS = [
  { name: "portrait_900x1600", width: 900, height: 1600 },
  { name: "portrait_1080x1920", width: 1080, height: 1920 },
  { name: "laptop_1280x800", width: 1280, height: 800 },
  { name: "desktop_1440x900", width: 1440, height: 900 },
  { name: "uhd_3840x2160", width: 3840, height: 2160 },
];

test.describe("Phase 2 Responsive Layout & Zero-Overlap Form Gate", () => {
  test("verifies fluid scaling across portrait/4K viewports and zero overlapping inputs or dropdowns", async ({ page }) => {
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.setViewportSize({ width: 1440, height: 900 });
    await page.goto("/");
    await expect(page.getByTestId("welcome-heading")).toBeVisible({ timeout: 15_000 });
    await expect(page.getByTestId("tutorial-cover-packera_flatrock")).toBeVisible({ timeout: 15_000 });

    // 1. Verify tutorial cover images actually render (non-zero naturalWidth)
    const coverStats = await page.evaluate(async () => {
      const imgs = Array.from(document.querySelectorAll<HTMLImageElement>("[data-testid^='tutorial-cover-']"));
      await Promise.all(
        imgs.map((img) =>
          img.complete
            ? Promise.resolve()
            : new Promise<void>((res) => {
                img.addEventListener("load", () => res(), { once: true });
                img.addEventListener("error", () => res(), { once: true });
              }),
        ),
      );
      return imgs.map((i) => ({ src: i.getAttribute("src"), nw: i.naturalWidth, nh: i.naturalHeight }));
    });
    expect(coverStats.length).toBeGreaterThanOrEqual(3);
    for (const c of coverStats) {
      expect(c.nw, `Broken tutorial cover image: ${c.src}`).toBeGreaterThan(100);
    }

    // 2. Verify fluid full-width expansion at 4K (no 1380px centered island)
    await page.setViewportSize({ width: 3840, height: 2160 });
    const widths = await page.evaluate(() => {
      const body = document.querySelector<HTMLElement>(".workspace-body");
      const fluid = document.querySelector<HTMLElement>(".workspace-fluid");
      return {
        bodyW: body ? body.clientWidth : 0,
        fluidW: fluid ? fluid.getBoundingClientRect().width : 0,
      };
    });
    expect(widths.fluidW).toBeGreaterThan(widths.bodyW * 0.85);
    expect(widths.fluidW).toBeGreaterThan(2200);

    // 3. Sweep viewports across key workspaces and Settings modal tabs
    for (const vp of VIEWPORTS) {
      await page.setViewportSize({ width: vp.width, height: vp.height });
      await page.waitForTimeout(80);

      const frameMetrics = await page.evaluate(() => {
        const frame = document.querySelector<HTMLElement>(".app-frame");
        const searchBtn = document.querySelector<HTMLElement>("[data-testid='open-command-palette-btn']");
        return {
          frameW: frame ? Math.round(frame.getBoundingClientRect().width) : 0,
          frameH: frame ? Math.round(frame.getBoundingClientRect().height) : 0,
          scrollW: document.documentElement.scrollWidth,
          searchH: searchBtn ? Math.round(searchBtn.getBoundingClientRect().height) : 0,
        };
      });
      expect(frameMetrics.frameW, `${vp.name} frame width did not fill viewport`).toBeGreaterThanOrEqual(vp.width - 2);
      expect(frameMetrics.frameH, `${vp.name} frame height did not fill viewport`).toBeGreaterThanOrEqual(vp.height - 2);
      expect(frameMetrics.scrollW, `${vp.name} horizontal overflow`).toBeLessThanOrEqual(vp.width + 2);
      expect(frameMetrics.searchH, `${vp.name} top-bar search trigger wrapped onto 2 lines`).toBeLessThanOrEqual(42);

      for (const navId of ["welcome_hub", "voucher_harvester", "composer"]) {
        await page.getByTestId(`nav-${navId}`).click();
        await page.waitForTimeout(80);
        const wsOverlaps = await findVisibleControlOverlaps(page, ".workspace-body");
        expect(wsOverlaps, `${vp.name} workspace ${navId} had overlapping controls`).toEqual([]);
      }

      await expect(page.getByTestId("toggle-fullscreen-btn")).toHaveCount(0);

      // Settings modal tabs (Project, Connections, Curator, Compute + Advanced, Updates)
      await page.getByTestId("open-settings-btn").click();
      await expect(page.getByTestId("settings-modal")).toBeVisible();
      for (const tabId of ["project", "connections", "curator", "compute", "updates"]) {
        await page.getByTestId(`settings-tab-${tabId}`).click();
        await page.waitForTimeout(80);
        if (tabId === "compute") {
          const adv = page.getByTestId("compute-advanced-toggle");
          if (await adv.isVisible().catch(() => false)) {
            const expanded = await page.getByTestId("compute-advanced-drawer").isVisible().catch(() => false);
            if (!expanded) await adv.click();
          }
        }
        const modalOverlaps = await findVisibleControlOverlaps(page, "[data-testid='settings-modal'] .modal-card");
        expect(modalOverlaps, `${vp.name} settings tab ${tabId} had overlapping controls`).toEqual([]);
      }
      await page.getByTestId("close-settings-btn").click();
    }
  });
});
