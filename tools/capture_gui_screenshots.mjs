#!/usr/bin/env node
/**
 * Plantmatics High-DPI Studio Screenshot Generator (`tools/capture_gui_screenshots.mjs`).
 * Boots an isolated temporary SQLite FastAPI backend + Vite preview server, executes an
 * authentic Packera Sandbox Mini-Run (real LeafMachine3 ONNX vision + R statistical stages),
 * and captures crisp 1440x900 @ 2x PNG showcase images into `docs/readme_assets/gui_*.png`.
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

async function waitForReady(url, label, maxAttempts = 80) {
  for (let i = 0; i < maxAttempts; i += 1) {
    if (await probeHttp(url)) return;
    await new Promise((r) => setTimeout(r, 250));
  }
  throw new Error(`Timed out waiting for ${label} at ${url}`);
}

async function postJson(url, payload, headers = {}) {
  const res = await fetch(url, {
    method: "POST",
    headers: { "Content-Type": "application/json", ...headers },
    body: JSON.stringify(payload),
  });
  const text = await res.text();
  if (!res.ok) throw new Error(`POST ${url} -> ${res.status}: ${text}`);
  return JSON.parse(text);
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
              setTimeout(res, 3000);
            }),
      ),
    );
  });
  await page.waitForTimeout(450);
}

async function hideToasts(page) {
  await page.evaluate(() => {
    for (const el of document.querySelectorAll("[data-testid='studio-toast'], .studio-toast")) {
      el.style.opacity = "0";
      el.style.pointerEvents = "none";
    }
  });
  await page.waitForTimeout(150);
}

async function main() {
  fs.mkdirSync(OUT_DIR, { recursive: true });
  const tmpDir = fs.mkdtempSync(path.join(os.tmpdir(), "plantmatics_shots_"));
  const dbPath = path.join(tmpDir, "studio_shots.sqlite");
  // Symlink read-only repo code, config, models, and raw tutorial assets into tmpDir so
  // PLANTMATICS_WORKSPACE_ROOT stays hermetically isolated for auth/ and users/ while Warm-R
  // and LeafMachine3 resolve every script and ONNX checkpoint natively.
  for (const rel of ["plantmatics", "config", "models", "LeafMachine3", "gui", "packaging", ".venv", ".venv_LM3", "main.py"]) {
    const src = path.join(ROOT, rel);
    if (fs.existsSync(src)) fs.symlinkSync(src, path.join(tmpDir, rel));
  }
  fs.mkdirSync(path.join(tmpDir, "data"), { recursive: true });
  for (const dataSub of ["tutorial_raw_inputs", "taxonomy", "cytology", "environmental"]) {
    const src = path.join(ROOT, "data", dataSub);
    if (fs.existsSync(src)) fs.symlinkSync(src, path.join(tmpDir, "data", dataSub));
  }

  const backend = spawn(
    PYTHON,
    [path.join(ROOT, "main.py"), "serve-gui", "--host", "127.0.0.1", "--port", "8765", "--db", dbPath],
    {
      cwd: ROOT,
      stdio: ["ignore", "ignore", "pipe"],
      env: {
        ...process.env,
        XDG_DATA_HOME: path.join(tmpDir, "data"),
        XDG_CONFIG_HOME: path.join(tmpDir, "config"),
        PLANTMATICS_WORKSPACE_ROOT: tmpDir,
        PLANTMATICS_STUDIES_DIR: path.join(tmpDir, "studies"),
        PLANTMATICS_VAULT_DIR: path.join(tmpDir, "vault"),
        PLANTMATICS_MODELS_DIR: path.join(ROOT, "models", "lm3"),
        LM3_STARTUP_GATE: "0",
      },
    },
  );
  let backendStderr = "";
  backend.stderr?.on("data", (chunk) => {
    backendStderr = (backendStderr + chunk.toString()).slice(-6000);
  });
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
      args: [
        "--no-sandbox",
        "--disable-dev-shm-usage",
        "--use-gl=angle",
        "--use-angle=swiftshader",
        "--enable-webgl",
        "--ignore-gpu-blocklist",
      ],
    });
    const context = await browser.newContext({
      viewport: { width: 1440, height: 900 },
      deviceScaleFactor: 2,
    });

    // 0. First-Launch Setup & Model Installer (before profiles exist, skip auth gate for setup screenshot)
    const wizardPage = await context.newPage();
    await wizardPage.goto("http://127.0.0.1:4173/", { waitUntil: "networkidle" });
    const skipAuth = wizardPage.getByTestId("auth-skip-single-user-btn");
    if (await skipAuth.isVisible({ timeout: 5000 }).catch(() => false)) {
      await skipAuth.click();
    }
    const wizModal = wizardPage.getByTestId("install-wizard-modal");
    if (!(await wizModal.isVisible({ timeout: 3000 }).catch(() => false))) {
      await wizardPage.getByTestId("welcome-install-wizard-btn").click();
    }
    await wizModal.waitFor({ state: "visible", timeout: 10_000 });
    await wizardPage.waitForTimeout(450);
    await wizardPage.screenshot({ path: path.join(OUT_DIR, "gui_install_wizard.png") });
    await wizardPage.close();
    console.log("Captured gui_install_wizard.png");

    // 1. Offline Researcher Sign-In Gate (2 shared-workstation local scrypt profiles)
    await postJson("http://127.0.0.1:8765/api/v2/auth/register", {
      username: "bfuller",
      display_name: "Dr. J. Brandon Fuller",
      orcid: "0000-0002-1825-0097",
      institution: "UNC-Chapel Hill Herbarium (NCU)",
      password: "shot-password-1",
      stay_signed_in: false,
      migrate_legacy_studies: false,
    });
    await postJson("http://127.0.0.1:8765/api/v2/auth/register", {
      username: "aweakley",
      display_name: "Dr. Alan S. Weakley",
      institution: "UNC-Chapel Hill Herbarium (NCU)",
      password: "shot-password-2",
      stay_signed_in: false,
      migrate_legacy_studies: false,
    });

    const page = await context.newPage();
    page.on("pageerror", (err) => console.error("[PAGEERROR]", err.message));
    page.on("console", (msg) => {
      if (msg.type() === "error") console.error("[CONSOLE ERROR]", msg.text());
    });
    await page.addInitScript(() => localStorage.setItem("plantmatics_wizard_done_v2", "1"));
    await page.goto("http://127.0.0.1:4173/", { waitUntil: "networkidle" });
    await page.getByTestId("researcher-auth-gate").waitFor({ state: "visible", timeout: 15_000 });
    await page.getByTestId("auth-profile-card-bfuller").click();
    await page.waitForTimeout(300);
    await page.screenshot({ path: path.join(OUT_DIR, "gui_researcher_profiles.png") });
    console.log("Captured gui_researcher_profiles.png");

    // Sign in as Dr. J. Brandon Fuller
    await page.getByTestId("auth-password-input").fill("shot-password-1");
    await page.getByTestId("auth-submit-btn").click();
    await page.getByTestId("researcher-auth-gate").waitFor({ state: "detached", timeout: 15_000 });
    await page.getByTestId("backend-status-pill").waitFor({ state: "visible", timeout: 15_000 });

    // Seed a realistic Recent Study for Home & Pipeline showcases
    await page.getByTestId("welcome-new-study-btn").click();
    await page.getByTestId("new-study-name-input").fill("Blue Ridge Quercus Revision");
    await page.getByTestId("new-study-genus-input").fill("Quercus");
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("intake-mode-hybrid").click();
    await page.getByTestId("new-study-next-btn").click();
    await page.getByTestId("new-study-create-btn").click();
    await page.getByTestId("composer-parallel-lane").waitFor({ state: "visible", timeout: 15_000 });

    // 2. Home (Recent Studies + Open .pmproj + Tutorial + Workflows + Researcher Profile Pill)
    await page.getByTestId("nav-welcome_hub").click();
    await page.getByTestId("recent-studies-section").waitFor({ state: "visible" });
    await page.getByTestId("tutorial-card-packera_flatrock").waitFor({ state: "visible", timeout: 15_000 });
    await waitImagesLoaded(page);
    await hideToasts(page);
    await page.screenshot({ path: path.join(OUT_DIR, "gui_welcome_hub.png") });
    console.log("Captured gui_welcome_hub.png");

    // 3. Pipeline (Parallel Streams + Dynamic Guardrail + Stage Settings Popover)
    await page.getByTestId("nav-composer").click();
    await page.getByTestId("composer-parallel-lane").waitFor({ state: "visible" });
    await page.getByTestId("stage-gear-ecology").click();
    await page.getByTestId("stage-popover-ecology").waitFor({ state: "visible" });
    await hideToasts(page);
    await page.screenshot({ path: path.join(OUT_DIR, "gui_analysis_composer.png") });
    await page.getByTestId("stage-gear-ecology").click();
    console.log("Captured gui_analysis_composer.png");

    // 4. 11-Chapter Interactive Spotlight Tutorial (Real Packera Herbarium Sheets + Callout Pins + Pop-Up Card)
    await page.getByTestId("nav-welcome_hub").click();
    await page.getByTestId("launch-tutorial-packera_flatrock").click();
    await page.getByTestId("coach-mark-bar").waitFor({ state: "visible", timeout: 20_000 });
    await page.getByTestId("tutorial-syllabus-toggle").click();
    await page.getByTestId("tutorial-syllabus-popover").waitFor({ state: "visible" });
    await page.getByTestId("syllabus-chapter-bench_prerun").click();
    await page.getByTestId("syllabus-step-bench_compare_type").click();
    await page.getByTestId("tutorial-handson-banner").waitFor({ state: "visible", timeout: 10_000 });
    await waitImagesLoaded(page);
    await hideToasts(page);
    await page.waitForTimeout(350);
    await page.screenshot({ path: path.join(OUT_DIR, "gui_interactive_tutorial.png") });
    console.log("Captured gui_interactive_tutorial.png");

    // Dismiss tutorial overlay cleanly before capturing the remaining live workspaces
    await page.getByTestId("coach-close-btn").click();
    await page.getByTestId("coach-mark-bar").waitFor({ state: "detached", timeout: 8000 });

    // 5. Specimen Bench (Live Single-Sheet LeafMachine3 ONNX YOLO26-seg Polygons + Real Herbarium Lightbox)
    await page.getByTestId("nav-specimen_bench_3col").click();
    await page.getByTestId("voucher-filmstrip").waitFor({ state: "visible", timeout: 15_000 });
    const visRespPromise = page
      .waitForResponse(
        (r) => r.url().includes("/api/v2/vision/preview-sheet") && r.request().method() === "POST",
        { timeout: 90_000 },
      )
      .catch(() => null);
    await page.getByTestId("drop-vision-file-input").setInputFiles(
      path.join(GUI_DIR, "public", "tutorial_assets", "packera_10_NCU00445950.webp"),
    );
    const visResp = await visRespPromise;
    if (visResp) {
      console.log("Vision preview POST HTTP status:", visResp.status());
      const vtxt = await visResp.text().catch(() => "");
      console.log("Vision preview JSON preview:", vtxt.slice(0, 320));
    }
    const summaryOk = await page
      .getByTestId("drop-vision-summary")
      .waitFor({ state: "visible", timeout: 10_000 })
      .then(() => true)
      .catch(() => false);
    if (!summaryOk) {
      const bodyTxt = await page.evaluate(() => document.body.innerText.slice(0, 500));
      console.warn("drop-vision-summary missing! Page text:\n", bodyTxt);
    } else {
      await page.getByTestId("vision-preview-overlay-svg").waitFor({ state: "visible", timeout: 10_000 }).catch(() => {});
    }
    await waitImagesLoaded(page);
    await hideToasts(page);
    await page.screenshot({ path: path.join(OUT_DIR, "gui_specimen_bench_split.png") });
    console.log("Captured gui_specimen_bench_split.png (live ONNX summary:", summaryOk, ")");

    // 6. Triage & Maps (Interactive MapLibre GL Satellite Basemap + EOO Hulls + 2km AOO + GIS Exports)
    await page.getByTestId("nav-triage_maps").click();
    await page.getByTestId("offline-vector-basemap").waitFor({ state: "visible", timeout: 15_000 });
    await page.getByTestId("basemap-btn-satellite").click();
    await page.getByTestId("map-eoo-toggle").click();
    await page.getByTestId("map-aoo-toggle").click();
    await page.waitForTimeout(3500);
    await waitImagesLoaded(page);
    await hideToasts(page);
    await page.screenshot({ path: path.join(OUT_DIR, "gui_triage_vector_map.png") });
    console.log("Captured gui_triage_vector_map.png");

    // 7. Publication (Hybrid Archival Lightbox + Rendered Dichotomous Key + ICN Type Bar + Verified RO-Crate)
    await page.getByTestId("nav-publication_studio").click();
    await page.getByTestId("export-monograph-btn").click();
    await page.getByTestId("rendered-key-output").waitFor({ state: "visible", timeout: 25_000 });
    await page.getByTestId("reader-inspect-btn").click();
    await page.getByTestId("rocrate-valid-status").waitFor({ state: "visible", timeout: 15_000 });
    await page.getByTestId("pub-tab-key").click();
    await page.getByTestId("rendered-key-output").waitFor({ state: "visible" });
    await hideToasts(page);
    await page.screenshot({ path: path.join(OUT_DIR, "gui_publication_studio.png") });
    console.log("Captured gui_publication_studio.png");

    // 8. Custom Models (Real Organ Box Annotator + 4-Gate Firewall + 12-Clade Community .pmplugin Hub)
    await page.getByTestId("nav-sidecar_studio").click();
    await page.getByTestId("sidecar-annotator-canvas").waitFor({ state: "visible", timeout: 15_000 });
    await waitImagesLoaded(page);
    const canvasBox = await page.getByTestId("sidecar-annotator-canvas").boundingBox();
    if (canvasBox) {
      // Draw two real organ bounding boxes over capitula & basal rosette on the specimen sheet
      await page.mouse.move(canvasBox.x + canvasBox.width * 0.42, canvasBox.y + canvasBox.height * 0.14);
      await page.mouse.down();
      await page.mouse.move(canvasBox.x + canvasBox.width * 0.58, canvasBox.y + canvasBox.height * 0.34, { steps: 6 });
      await page.mouse.up();
      await page.waitForTimeout(200);
      await page.mouse.move(canvasBox.x + canvasBox.width * 0.38, canvasBox.y + canvasBox.height * 0.54);
      await page.mouse.down();
      await page.mouse.move(canvasBox.x + canvasBox.width * 0.56, canvasBox.y + canvasBox.height * 0.78, { steps: 6 });
      await page.mouse.up();
      await page.waitForTimeout(200);
    }
    const installBtn = page.getByTestId("install-plugin-packera_asteraceae_capitula_vestiture_v2");
    if (await installBtn.isVisible({ timeout: 4000 }).catch(() => false)) {
      await installBtn.click();
      await page.waitForTimeout(700);
    }
    await hideToasts(page);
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
