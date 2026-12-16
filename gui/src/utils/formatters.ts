/** Human-readable display formatters eliminating raw internal snake_case tokens across the GUI. */

const BAUPLAN_LABELS: Record<string, string> = {
  herb_rosette_cauline: "Rosette & Cauline Herb",
  herb_cauline_only: "Cauline Herb",
  woody_simple_branch: "Woody Simple Branch",
  compound_leaf_eudicot: "Compound-Leaved Eudicot",
  graminoid_cyperoid_culm: "Graminoid / Sedge Culm",
  petaloid_geophyte_monocot: "Petaloid Geophyte Monocot",
  lycophyte_monilophyte_frond: "Fern / Lycophyte Frond",
  gymnosperm_shoot_cone: "Gymnosperm Shoot & Cone",
  succulent_stem_cladode: "Succulent Stem / Cladode",
  vine_liana_twiner: "Vine / Liana / Twiner",
  aquatic_macrophyte: "Aquatic Macrophyte",
  epiphyte_parasite_reduced: "Epiphyte / Parasitic / Reduced",
  auto: "Auto-Detected Bauplan",
};

const EVO_MODE_LABELS: Record<string, string> = {
  bifurcating_sexual_msc: "Bifurcating Sexual MSC",
  allopolyploid_subgenome_reticulation: "Allopolyploid Reticulation",
  apomictic_clonal_microspecies: "Apomictic Microspecies",
  homoploid_syngameon: "Homoploid Syngameon",
  auto: "Auto Evolutionary Mode",
};

export interface StatusBadgeSpec {
  label: string;
  tone: "pass" | "conflict" | "gold" | "info" | "neutral";
  symbol: string;
}

export function formatBauplanLabel(id: string): string {
  return BAUPLAN_LABELS[id] || id.replace(/_/g, " ");
}

export function formatEvoModeLabel(id: string): string {
  return EVO_MODE_LABELS[id] || id.replace(/_/g, " ");
}

export function formatTierLabel(tier: string): string {
  if (tier === "Tier_0_Type_Anchor") return "Type Anchor";
  if (tier === "Tier_1_Gold") return "Gold Specialist";
  if (tier === "Tier_1b_Author_Hypothesis") return "Author Hypothesis";
  if (tier === "Tier_2_Silver") return "Silver Specialist";
  if (tier === "Tier_3_Bronze") return "General Herbarium";
  return tier.replace(/_/g, " ");
}

export function formatTriageBadge(status: string): StatusBadgeSpec {
  if (status === "Likely_Misidentification") {
    return { label: "MisID Flagged", tone: "conflict", symbol: "▲" };
  }
  if (status === "Type_Anchor_Confirmed") {
    return { label: "Type Anchor", tone: "gold", symbol: "★" };
  }
  if (status === "Curator_Reassigned") {
    return { label: "Curator Reassigned", tone: "info", symbol: "◆" };
  }
  if (status === "Confirmed_Concordant") {
    return { label: "Concordant", tone: "pass", symbol: "✓" };
  }
  if (status === "Confirmed_Species") {
    return { label: "Verified Species", tone: "pass", symbol: "✓" };
  }
  return { label: status.replace(/_/g, " "), tone: "neutral", symbol: "○" };
}

/** Detect macOS / iOS so keyboard hints render ⌘ on Apple platforms and Ctrl on Linux/Windows. */
export function isApplePlatform(): boolean {
  if (typeof navigator === "undefined") return false;
  const nav = navigator as Navigator & { userAgentData?: { platform?: string } };
  const plat = String(nav.userAgentData?.platform || navigator.platform || navigator.userAgent || "").toLowerCase();
  return /mac|iphone|ipad|ipod|darwin/.test(plat);
}

export function modKeyLabel(): string {
  return isApplePlatform() ? "⌘" : "Ctrl";
}

export function formatShortcut(combo: string): string {
  const apple = isApplePlatform();
  const normalized = combo.replace(/^(?:Mod|Ctrl|Cmd)\+/i, "");
  return apple ? `⌘${normalized}` : `Ctrl+${normalized}`;
}
