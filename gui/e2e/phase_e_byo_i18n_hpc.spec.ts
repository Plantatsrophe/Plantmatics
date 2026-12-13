import { expect, test } from "@playwright/test";

test("Phase E: BYO CSV column-mapper intake, 5-language i18n, HPC batch export, and editable Phytotaxa key", async ({ page }) => {
  await page.addInitScript(() => {
    localStorage.setItem("plantmatics_wizard_done_v2", "1");
  });
  await page.goto("/");

  // 1) Create a Live Study via NewStudyModal using BYO CSV spreadsheet column-mapper
  await page.getByTestId("welcome-new-study-btn").click();
  await expect(page.getByTestId("new-study-modal")).toBeVisible();
  await page.getByTestId("new-study-name-input").fill("Borneo Carex BYO Study");
  await page.getByTestId("new-study-genus-input").fill("Carex");
  await page.getByTestId("new-study-next-btn").click();

  await page.getByTestId("intake-mode-local").click();
  await expect(page.getByTestId("byo-table-mapper-panel")).toBeVisible();
  const csvText = [
    "BarCode,TaxonName,Lat,Lon,DateCollected,HerbCode,ScanName",
    "SAN-1001,Carex kinabaluensis,6.05,116.58,2023-07-12,SAN,SAN-1001.jpg",
    "SAN-1002,Carex cruciata,6.08,116.61,2023-07-14,SAN,SAN-1002.jpg",
  ].join("\n");
  await page.getByTestId("byo-table-file-input").setInputFiles({
    name: "borneo_carex.csv",
    mimeType: "text/csv",
    buffer: Buffer.from(csvText),
  });
  await expect(page.getByTestId("byo-table-summary")).toContainText("2 voucher rows");
  await page.getByTestId("byo-map-catalogNumber").selectOption("BarCode");
  await page.getByTestId("byo-map-taxon").selectOption("TaxonName");
  await page.getByTestId("new-study-next-btn").click();
  await page.getByTestId("new-study-create-btn").click();

  // Verify the mapped vouchers hydrated directly into the Live Study Specimen Bench
  await page.getByTestId("nav-specimen_bench_3col").click();
  await expect(page.locator("body")).toContainText("SAN-1001");

  // 2) Switch Interface Language to Chinese (ZH) and verify translated studios
  await page.getByTestId("open-settings-btn").click();
  await expect(page.getByTestId("settings-modal")).toBeVisible();
  await page.getByTestId("locale-selector").selectOption("zh");
  await page.getByTestId("close-settings-btn").click();

  await page.getByTestId("nav-voucher_harvester").click();
  await expect(page.getByTestId("voucher-harvester-workspace")).toContainText("全球凭证标本采集器");
  await page.getByTestId("nav-morphometrics_studio").click();
  await expect(page.getByTestId("morphometrics-studio-workspace")).toContainText("形态计量工作室");
  await page.getByTestId("nav-ecology_studio").click();
  await expect(page.getByTestId("ecology-studio-workspace")).toContainText("生态分析工作室");
  await page.getByTestId("nav-genomics_studio").click();
  await expect(page.getByTestId("genomics-studio-workspace")).toContainText("基因组工作室");
  await page.getByTestId("nav-triage_maps").click();
  await page.getByTestId("tab-novel-synthesis").click();
  await expect(page.getByTestId("novel-synthesis-tab")).toContainText("自适应 Step 07");
  await page.getByTestId("tab-300dpi-plate").click();
  await expect(page.getByTestId("adaptive-plate-customizer-tab")).toContainText("自适应 300-DPI 图版定制");

  // 3) Export one-click SLURM + PBS HPC batch scripts from Settings -> Compute & HPC
  await page.getByTestId("open-settings-btn").click();
  await page.getByTestId("locale-selector").selectOption("en");
  await page.getByTestId("settings-tab-compute").click();
  await expect(page.getByTestId("hpc-export-card")).toBeVisible();
  await page.getByTestId("hpc-scheduler-select").selectOption("both");
  await page.getByTestId("hpc-cpus-input").fill("24");
  await page.getByTestId("export-hpc-scripts-btn").click();
  await expect(page.getByTestId("hpc-export-result")).toBeVisible();
  await expect(page.getByTestId("hpc-export-result")).toContainText("submit_plantmatics.sbatch");
  await expect(page.getByTestId("hpc-export-result")).toContainText("submit_plantmatics.pbs");
  await page.getByTestId("close-settings-btn").click();

  // 4) Phase D Publication Studio check: Phytotaxa style + inline editable dichotomous key
  await page.getByTestId("nav-publication_studio").click();
  await page.getByTestId("key-style-select").selectOption("phytotaxa");
  await page.getByTestId("export-monograph-btn").click();
  await expect(page.getByTestId("pub-toggle-edit-draft-btn")).toBeVisible();
  await page.getByTestId("pub-toggle-edit-draft-btn").click();
  await page.getByTestId("pub-edit-key").fill("1. Custom Carex utricle key lead ...... Carex kinabaluensis");
  await page.getByTestId("pub-apply-edits-btn").click();
  await expect(page.getByTestId("rendered-key-output")).toContainText("Custom Carex utricle key lead");
});
