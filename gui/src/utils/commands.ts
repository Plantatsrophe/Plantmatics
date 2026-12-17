import type { PaletteCommand } from "../components/CommandPalette";
import type { SandboxVoucher, SettingsTabId, WorkspaceId } from "../types/plantmatics";
import { formatShortcut } from "./formatters";

interface CommandBuilderArgs {
  setWorkspace: (ws: WorkspaceId) => void;
  openSettingsAt: (tab: SettingsTabId) => void;
  openDownloads: () => void;
  openInstallWizard: () => void;
  openNewStudy: () => void;
  openShortcuts: () => void;
  openLegalNotices?: () => void;
  openHistory: () => void;
  toggleSidebar: () => void;
  undoLast: () => void;
  startTutorial: (id: string) => Promise<void>;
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
    { id: "new-study", group: "Studies", label: "Create New Vascular Plant Study", run: args.openNewStudy },
    { id: "ws-welcome", group: "Workspace", label: "Open Welcome Hub", run: () => args.setWorkspace("welcome_hub") },
    { id: "ws-composer", group: "Workspace", label: "Open Analysis Composer", run: () => args.setWorkspace("composer") },
    { id: "ws-harvester", group: "Workspace", label: "Open Global Voucher Harvester (9 Keyless + Optional Portals)", run: () => args.setWorkspace("voucher_harvester") },
    { id: "ws-bench", group: "Workspace", label: "Open Specimen Bench", run: () => args.setWorkspace("specimen_bench_3col") },
    { id: "ws-morph", group: "Workspace", label: "Open Morphometrics Studio (12 Habits, Landmarks & 22 Analyses)", run: () => args.setWorkspace("morphometrics_studio") },
    { id: "ws-ecology", group: "Workspace", label: "Open Ecology Studio (Layers, Hygiene & 20 Analyses)", run: () => args.setWorkspace("ecology_studio") },
    { id: "ws-genomics", group: "Workspace", label: "Open Genomics Studio (Import & Pick Analyses)", run: () => args.setWorkspace("genomics_studio") },
    { id: "ws-triage", group: "Workspace", label: "Open Triage & Maps", run: () => args.setWorkspace("triage_maps") },
    { id: "ws-pub", group: "Workspace", label: "Open Publication & Reader", run: () => args.setWorkspace("publication_studio") },
    { id: "ws-sidecar", group: "Workspace", label: "Open Sidecar Studio", run: () => args.setWorkspace("sidecar_studio") },
    { id: "toggle-sidebar", group: "View", label: "Toggle Collapsible Sidebar", shortcut: formatShortcut("Mod+B"), run: args.toggleSidebar },
    { id: "undo-curation", group: "Curator", label: "Undo Last Curatorial Action", shortcut: formatShortcut("Mod+Z"), run: args.undoLast },
    { id: "open-history", group: "Curator", label: "Open ORCID Curatorial Audit Ledger", run: args.openHistory },
    { id: "open-shortcuts", group: "Help", label: "Show Keyboard Shortcuts Overlay", shortcut: "?", run: args.openShortcuts },
    ...(args.openLegalNotices
      ? [{ id: "open-legal-notices", group: "Help", label: "View Legal Notices & Licenses (AGPL-3.0, LeafMachine3, DINOv3)", run: args.openLegalNotices }]
      : []),
    { id: "open-settings", group: "Preferences", label: "Open Settings (Appearance, Authority, Vault, HPC)", run: () => args.openSettingsAt("appearance") },
    { id: "open-updates", group: "Preferences", label: "Check for Plantmatics Updates", run: () => args.openSettingsAt("updates") },
    { id: "open-downloads", group: "Activity", label: "Open Downloads & Models Center", run: args.openDownloads },
    { id: "open-install-wizard", group: "Activity", label: "Open Vision Model & Data Pack Install Wizard", run: args.openInstallWizard },
    { id: "tut-packera", group: "Tutorial", label: "Launch Packera Real-Voucher Tour (3 Min)", run: () => void args.startTutorial("packera_flatrock") },
    { id: "tut-quercus", group: "Tutorial", label: "Launch Quercus Real-Voucher Tour (3 Min)", run: () => void args.startTutorial("quercus_syngameon") },
    { id: "tut-asplenium", group: "Tutorial", label: "Launch Asplenium Real-Voucher Tour (3 Min)", run: () => void args.startTutorial("asplenium_polyploid") },
  ];
}
