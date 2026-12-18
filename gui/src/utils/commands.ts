import type { PaletteCommand } from "../components/CommandPalette";
import type { SandboxVoucher, SettingsTabId, WorkspaceId } from "../types/plantmatics";
import { formatShortcut } from "./formatters";

interface CommandBuilderArgs {
  setWorkspace: (ws: WorkspaceId) => void;
  openSettingsAt: (tab: SettingsTabId) => void;
  openDownloads: () => void;
  openInstallWizard: () => void;
  openNewStudy: () => void;
  saveProject?: () => void;
  exportPmproj?: () => void;
  importPmproj?: () => void;
  lockSwitchUser?: () => void;
  openShortcuts: () => void;
  openLegalNotices?: () => void;
  openHistory: () => void;
  toggleSidebar: () => void;
  undoLast: () => void;
  startTutorial: (id: string) => Promise<void>;
  startScreenTour?: () => void;
}

export function applyLocalVoucherMutation(
  vouchers: SandboxVoucher[],
  catalogNumber: string,
  actionType: string,
  newValue: unknown,
): SandboxVoucher[] {
  if (typeof newValue !== "object" || !newValue) return vouchers;
  const nv = newValue as Record<string, unknown>;
  if (actionType === "DETERMINATION_APPROVE") {
    const confirmedSp = String(nv.species_standardized || "");
    return vouchers.map((v) =>
      v.catalogNumber === catalogNumber
        ? { ...v, species_standardized: confirmedSp || v.species_standardized, triage_status: "Confirmed_Species" }
        : v,
    );
  }
  if (actionType === "DETERMINATION_REASSIGN") {
    const nextTaxon = String(nv.species_standardized || "");
    if (!nextTaxon) return vouchers;
    return vouchers.map((v) =>
      v.catalogNumber === catalogNumber ? { ...v, species_standardized: nextTaxon, triage_status: "Curator_Reassigned" } : v,
    );
  }
  if (actionType === "CALIBRATE_SCALE_2CLICK") {
    const ppm = Number(nv.pixels_per_mm || 0);
    if (ppm <= 0) return vouchers;
    return vouchers.map((v) => (v.catalogNumber === catalogNumber ? { ...v, pixels_per_mm: ppm } : v));
  }
  if (actionType === "MASK_QC_EXCLUDE" || actionType === "MASK_QC_INCLUDE") {
    const oid = String(nv.organ_id || "");
    const excluded = actionType === "MASK_QC_EXCLUDE" ? nv.efa_qc_pass !== 1 : false;
    return vouchers.map((v) =>
      v.catalogNumber === catalogNumber && v.organ_regions?.length
        ? { ...v, organ_regions: v.organ_regions.map((o) => (o.id === oid ? { ...o, excluded } : o)) }
        : v,
    );
  }
  if (actionType === "ORGAN_ZONE_OVERRIDE") {
    const oid = String(nv.organ_id || "");
    const zone = String(nv.leaf_zone || "");
    if (!oid || !zone) return vouchers;
    return vouchers.map((v) =>
      v.catalogNumber === catalogNumber && v.organ_regions?.length
        ? { ...v, organ_regions: v.organ_regions.map((o) => (o.id === oid ? { ...o, zone } : o)) }
        : v,
    );
  }
  return vouchers;
}

export function buildStudioPaletteCommands(args: CommandBuilderArgs): PaletteCommand[] {
  return [
    { id: "new-study", group: "Studies", label: "New Study", run: args.openNewStudy },
    ...(args.saveProject ? [{ id: "save-project", group: "Studies", label: "Save Project", shortcut: formatShortcut("Mod+S"), run: args.saveProject }] : []),
    ...(args.exportPmproj ? [{ id: "export-pmproj", group: "Studies", label: "Save Project File (.pmproj)", run: args.exportPmproj }] : []),
    ...(args.importPmproj ? [{ id: "import-pmproj", group: "Studies", label: "Open Project File (.pmproj)", run: args.importPmproj }] : []),
    ...(args.lockSwitchUser ? [{ id: "lock-switch-user", group: "Account", label: "Lock / Switch Researcher", run: args.lockSwitchUser }] : []),
    { id: "ws-welcome", group: "Workspace", label: "Open Home", run: () => args.setWorkspace("welcome_hub") },
    { id: "ws-composer", group: "Workspace", label: "Open Pipeline", run: () => args.setWorkspace("composer") },
    { id: "ws-harvester", group: "Workspace", label: "Open Harvester", run: () => args.setWorkspace("voucher_harvester") },
    { id: "ws-bench", group: "Workspace", label: "Open Specimen Bench", run: () => args.setWorkspace("specimen_bench_3col") },
    { id: "ws-morph", group: "Workspace", label: "Open Morphometrics", run: () => args.setWorkspace("morphometrics_studio") },
    { id: "ws-ecology", group: "Workspace", label: "Open Ecology", run: () => args.setWorkspace("ecology_studio") },
    { id: "ws-genomics", group: "Workspace", label: "Open Genomics", run: () => args.setWorkspace("genomics_studio") },
    { id: "ws-triage", group: "Workspace", label: "Open Triage & Maps", run: () => args.setWorkspace("triage_maps") },
    { id: "ws-pub", group: "Workspace", label: "Open Publication", run: () => args.setWorkspace("publication_studio") },
    { id: "ws-sidecar", group: "Workspace", label: "Open Custom Models", run: () => args.setWorkspace("sidecar_studio") },
    { id: "toggle-sidebar", group: "View", label: "Toggle Sidebar", shortcut: formatShortcut("Mod+B"), run: args.toggleSidebar },
    { id: "undo-curation", group: "Curator", label: "Undo Last Action", shortcut: formatShortcut("Mod+Z"), run: args.undoLast },
    { id: "open-history", group: "Curator", label: "Open Curation History", run: args.openHistory },
    { id: "open-shortcuts", group: "Help", label: "Open Help & Shortcuts", shortcut: "?", run: args.openShortcuts },
    ...(args.openLegalNotices
      ? [{ id: "open-legal-notices", group: "Help", label: "View Licenses & Legal Notices", run: args.openLegalNotices }]
      : []),
    { id: "open-settings", group: "Preferences", label: "Open Settings", run: () => args.openSettingsAt("appearance") },
    { id: "open-updates", group: "Preferences", label: "Check for Updates", run: () => args.openSettingsAt("updates") },
    { id: "open-downloads", group: "Activity", label: "Open Downloads", run: args.openDownloads },
    { id: "open-install-wizard", group: "Activity", label: "Open Model Installer", run: args.openInstallWizard },
    ...(args.startScreenTour
      ? [{ id: "tour-current-screen", group: "Tutorial", label: "Tour This Screen (Component Pop-Up Guide)", run: args.startScreenTour }]
      : []),
    { id: "tut-packera", group: "Tutorial", label: "Start Packera Tutorial", run: () => void args.startTutorial("packera_flatrock") },
    { id: "tut-quercus", group: "Tutorial", label: "Start Quercus Tutorial", run: () => void args.startTutorial("quercus_syngameon") },
    { id: "tut-asplenium", group: "Tutorial", label: "Start Asplenium Tutorial", run: () => void args.startTutorial("asplenium_polyploid") },
  ];
}
