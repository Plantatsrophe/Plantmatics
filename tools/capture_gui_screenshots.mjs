#!/usr/bin/env node
/**
 * Plantmatics High-DPI Studio Screenshot Generator (`tools/capture_gui_screenshots.mjs`).
 * Boots an isolated temporary SQLite FastAPI backend + Vite preview server, walks all six
 * Plantmatics Studio workspaces via headless Chrome (1440x900 @ 2x Retina), and saves crisp
 * PNG showcase images into `docs/readme_assets/gui_*.png` for `README.md`.
 */

import { spawn } from "node:child_process";
import fs from "node:fs";
import http from "node:http";
import os from "node:os";
import path from "node:path";
import { createRequire } from "node:module";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(__dirname, "..");
const GUI_DIR = path.join(ROOT, "gui");
const OUT_DIR = path.join(ROOT, "docs", "readme_assets");
const PYTHON = fs.existsSync(path.join(ROOT, ".venv", "bin", "python"))
  ? path.join(ROOT, ".venv", "bin", "python")
  : "python3";
const CHROME = process.env.CHROME_PATH || "/usr/bin/google-chrome";

const require = createRequire(import.meta.url);
const { chromium } = require(path.join(GUI_DIR, "node_modules", "@playwright", "test"));

function probeHttp(url) {
  return new Promise((resolve) => {
    const req = http.get(url, (res) => {
      res.resume();
      resolve(res.statusCode && res.statusCode < 500);
    });
    req.on("error", () => resolve(false));
    req.setTimeout(1500, () => {
      req.destroy();
      resolve(false);
    });
  });
}

async function waitForReady(url, label, maxAttempts = 60) {
  for (let i = 0; i < maxAttempts; i += 1) {
    if (await probeHttp(url)) return;
    await new Promise((r) => setTimeout(r, 250));
  }
  throw new Error(`Timed out waiting for ${label} at ${url}`);
}

async function waitImagesLoaded(page) {
  await page.evaluate(async () => {
    const imgs = Array.from(document.querySelectorAll("img"));
    await Promise.all(
      imgs.map((img) =>
        img.complete
          ? Promise.resolve()
          : new Promise((res) => {
              img.addEventListener("load", res, { once: true });
              img.addEventListener("error", res, { once: true });
              setTimeout(res, 2500);
            }),
      ),
    );
  });
  await page.waitForTimeout(350);
}

async function main() {
  fs.mkdirSync(OUT_DIR, { recursive: true });
  const tmpDir = fs.mkdtempSync(path.join(os.tmpdir(), "plantmatics_shots_"));
  const dbPath = path.join(tmpDir, "studio_shots.sqlite");

  const backend = spawn(
    PYTHON,
    [path.join(ROOT, "main.py"), "serve-gui", "--host", "127.0.0.1", "--port", "8765", "--db", dbPath],
    {
      cwd: ROOT,
      stdio: "ignore",
      env: {
        ...process.env,
        HOME: tmpDir,
        XDG_DATA_HOME: path.join(tmpDir, "data"),
        XDG_CONFIG_HOME: path.join(tmpDir, "config"),
        PLANTMATICS_STUDIES_DIR: path.join(tmpDir, "studies"),
        PLANTMATICS_VAULT_DIR: path.join(tmpDir, "vault"),
        PLANTMATICS_NO_WARM_R: "1",
      },
    },
  );
  const vite = spawn(
    "npx",
    ["vite", "preview", "--host", "127.0.0.1", "--port", "4173", "--strictPort"],
    { cwd: GUI_DIR, stdio: "ignore" },
  );

  let browser;
  try {
    await waitForReady("http://127.0.0.1:8765/api/v2/health", "FastAPI backend");
    await waitForReady("http://127.0.0.1:4173/", "Vite preview");

    browser = await chromium.launch({
      executablePath: CHROME,
      headless: true,
      args: ["--no-sandbox", "--disable-gpu", "--disable-dev-shm-usage"],
    });
    const context = await browser.newContext({
      viewport: { width: 1440, height: 900 },
      deviceScaleFactor: 2,
    });
    // 0. First-Launch Setup & Model Installer (Full Complete Install default)
    const wizardPage = await context.newPage();
    await wizardPage.goto("http://127.0.0.1:4173/", { waitUntil: "networkidle" });
    await wizardPage.getByTestId("install-wizard-modal").waitFor({ state: "visible" });
    await wizardPage.waitForTimeout(350);
    await wizardPage.screenshot({ path: path.join(OUT_DIR, "gui_install_wizard.png") });
    await wizardPage.close();
    console.log("Captured gui_install_wizard.png");

    const page = await context.newPage();
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));

    await page.goto("http://127.0.0.1:4173/", { waitUntil: "networkidle" });
    await page.getByTestId("backend-status-pill").waitFor({ state: "visible" });

    // Seed a realistic Recent Study so Welcome Hub showcases Recent Studies + real-voucher tutorials
    await page.getByTestId("welcome-new-study-btn").click();
    await page.getByTestId("new-study-name-input").fill("Blue Ridge Quercus Revision");
    await page.getByTestId("new-study-genus-input").fill("Quercus");
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("intake-mode-hybrid").click();
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-create-btn").click();
    await page.getByTestId("composer-parallel-lane").waitFor({ state: "visible" });

    const hideToasts = async () => {
      await page.evaluate(() => {
        for (const el of document.querySelectorAll("[data-testid='studio-toast'], .studio-toast")) {
          el.remove();
        }
      });
      await page.waitForTimeout(150);
    };

    // 1. Welcome Hub (Recent Studies + 3 real herbarium voucher tutorials)
    await page.getByTestId("nav-welcome_hub").click();
    await page.getByTestId("recent-studies-section").waitFor({ state: "visible" });
    await waitImagesLoaded(page);
    await hideToasts();
    await page.screenshot({ path: path.join(OUT_DIR, "gui_welcome_hub.png") });
    console.log("Captured gui_welcome_hub.png");

    // 2. Modular Analysis Composer (DAG lane + Dynamic Guardrail + Stage Gear Popover)
    await page.getByTestId("nav-composer").click();
    await page.getByTestId("composer-parallel-lane").waitFor({ state: "visible" });
    await page.getByTestId("stage-gear-ecology").click();
    await page.getByTestId("stage-popover-ecology").waitFor({ state: "visible" });
    await hideToasts();
    await page.screenshot({ path: path.join(OUT_DIR, "gui_analysis_composer.png") });
    await page.getByTestId("stage-gear-ecology").click();
    console.log("Captured gui_analysis_composer.png");

    // Launch real-voucher tutorial cohort to populate Specimen Bench, Triage, and Publication views
    await page.getByTestId("nav-welcome_hub").click();
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await page.getByTestId("coach-mark-bar").waitFor({ state: "visible" });
    for (let s = 0; s < 5; s += 1) {
      await page.getByTestId("coach-next-btn").click();
    }
    await page.getByTestId("coach-finish-btn").click();
    const dismissBanner = page.locator("[data-testid='tutorial-completed-banner']").locator("xpath=ancestor-or-self::*[.//button][1]//button").last();
    if ((await dismissBanner.count()) > 0) {
      await dismissBanner.click();
    }

    // 3. Darkroom Specimen Bench (MisID voucher vs Holotype 50/50 split + 5-Stream Evidence Inspector)
    await page.getByTestId("nav-specimen_bench_3col").click();
    await page.getByTestId("filmstrip-filter-misid").click();
    await page.locator("[data-testid^='filmstrip-item-']").first().click();
    await page.getByTestId("filmstrip-filter-all").click();
    await page.getByTestId("compare-type-btn").click();
    await page.getByTestId("holotype-split-pane").waitFor({ state: "visible" });
    await page.getByTestId("evidence-pill-Niche").click();
    await page.getByTestId("why-verdict-drawer").waitFor({ state: "visible" });
    await waitImagesLoaded(page);
    await hideToasts();
    await page.screenshot({ path: path.join(OUT_DIR, "gui_specimen_bench_split.png") });
    console.log("Captured gui_specimen_bench_split.png");

    // 4. Triage & Offline Vector Maps (Morphospace brushing + EPA Ecoregion vector basemap + queue)
    await page.getByTestId("nav-triage_maps").click();
    await page.getByTestId("offline-vector-basemap").waitFor({ state: "visible" });
    await page.getByTestId("map-ecoregion-toggle").click();
    await waitImagesLoaded(page);
    await hideToasts();
    await page.screenshot({ path: path.join(OUT_DIR, "gui_triage_vector_map.png") });
    console.log("Captured gui_triage_vector_map.png");

    // 5. Publication Studio (Hybrid Archival Lightbox + Rendered Dichotomous Key + Verified RO-Crate)
    await page.getByTestId("nav-publication_studio").click();
    await page.getByTestId("export-monograph-btn").click();
    await page.getByTestId("rendered-key-output").waitFor({ state: "visible" });
    await page.getByTestId("reader-inspect-btn").click();
    await page.getByTestId("rocrate-valid-status").waitFor({ state: "visible" });
    await page.getByText("Dichotomous Key", { exact: true }).click();
    await page.getByTestId("rendered-key-output").waitFor({ state: "visible" });
    await hideToasts();
    await page.screenshot({ path: path.join(OUT_DIR, "gui_publication_studio.png") });
    console.log("Captured gui_publication_studio.png");

    // 6. Few-Shot Organ Sidecar Studio (4-Gate Firewall Approved + Community .pmplugin Hub)
    await page.getByTestId("nav-sidecar_studio").click();
    await page.getByTestId("sidecar-audit-clean-btn").click();
    await page.getByTestId("sidecar-audit-verdict").waitFor({ state: "visible" });
    await hideToasts();
    await page.screenshot({ path: path.join(OUT_DIR, "gui_sidecar_studio.png") });
    console.log("Captured gui_sidecar_studio.png");
  } finally {
    if (browser) await browser.close();
    backend.kill("SIGTERM");
    vite.kill("SIGTERM");
    fs.rmSync(tmpDir, { recursive: true, force: true });
  }
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
