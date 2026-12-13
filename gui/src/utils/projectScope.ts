export interface GeographicScopeOption {
  id: string;
  label: string;
  shortLabel: string;
  quickCountries: Array<{ code: string; name: string }>;
}

export interface GeographicScopeGroup {
  groupId: "global" | "continent" | "biogeographic_region";
  groupLabel: string;
  options: GeographicScopeOption[];
}

export interface ProjectScopeDraft {
  taxonRankMode: "genus" | "family";
  targetHigherTaxon: string;
  targetSpeciesText: string;
  autoRecruitNeighbors: boolean;
  geographicScope: string;
  countriesText: string;
  statesProvincesText: string;
  tdwgRegionsText: string;
  bboxText: string;
}

export const GEOGRAPHIC_SCOPE_GROUPS: GeographicScopeGroup[] = [
  {
    groupId: "global",
    groupLabel: "Global",
    options: [
      {
        id: "global",
        label: "Global (All Continents)",
        shortLabel: "Global",
        quickCountries: [
          { code: "US", name: "United States" },
          { code: "CA", name: "Canada" },
          { code: "AU", name: "Australia" },
          { code: "BR", name: "Brazil" },
          { code: "GB", name: "United Kingdom" },
          { code: "ZA", name: "South Africa" },
        ],
      },
    ],
  },
  {
    groupId: "continent",
    groupLabel: "Continents (TDWG Level-1)",
    options: [
      { id: "north_america", label: "North America (US, Canada & Mexico)", shortLabel: "North America", quickCountries: [{ code: "US", name: "USA" }, { code: "CA", name: "Canada" }, { code: "MX", name: "Mexico" }] },
      { id: "central_america", label: "Central America & Caribbean", shortLabel: "Central America", quickCountries: [{ code: "MX", name: "Mexico" }, { code: "CR", name: "Costa Rica" }, { code: "PA", name: "Panama" }, { code: "GT", name: "Guatemala" }, { code: "CU", name: "Cuba" }, { code: "PR", name: "Puerto Rico" }] },
      { id: "south_america", label: "South America", shortLabel: "South America", quickCountries: [{ code: "BR", name: "Brazil" }, { code: "CO", name: "Colombia" }, { code: "PE", name: "Peru" }, { code: "EC", name: "Ecuador" }, { code: "AR", name: "Argentina" }, { code: "CL", name: "Chile" }, { code: "BO", name: "Bolivia" }] },
      { id: "europe", label: "Europe", shortLabel: "Europe", quickCountries: [{ code: "GB", name: "UK" }, { code: "FR", name: "France" }, { code: "DE", name: "Germany" }, { code: "ES", name: "Spain" }, { code: "IT", name: "Italy" }, { code: "AT", name: "Austria" }, { code: "SE", name: "Sweden" }] },
      { id: "africa", label: "Africa", shortLabel: "Africa", quickCountries: [{ code: "ZA", name: "South Africa" }, { code: "MG", name: "Madagascar" }, { code: "KE", name: "Kenya" }, { code: "TZ", name: "Tanzania" }, { code: "CM", name: "Cameroon" }, { code: "MA", name: "Morocco" }] },
      { id: "asia", label: "Temperate & East Asia", shortLabel: "Temperate Asia", quickCountries: [{ code: "CN", name: "China" }, { code: "JP", name: "Japan" }, { code: "KR", name: "South Korea" }, { code: "TW", name: "Taiwan" }, { code: "TR", name: "Turkey" }, { code: "NP", name: "Nepal" }] },
      { id: "tropical_asia", label: "Tropical South & Southeast Asia (Indo-Malaya)", shortLabel: "Tropical Asia", quickCountries: [{ code: "IN", name: "India" }, { code: "ID", name: "Indonesia" }, { code: "MY", name: "Malaysia" }, { code: "TH", name: "Thailand" }, { code: "VN", name: "Vietnam" }, { code: "PH", name: "Philippines" }] },
      { id: "oceania", label: "Australasia & Pacific (Australia, NZ & Islands)", shortLabel: "Oceania", quickCountries: [{ code: "AU", name: "Australia" }, { code: "NZ", name: "New Zealand" }, { code: "NC", name: "New Caledonia" }, { code: "PG", name: "Papua New Guinea" }, { code: "FJ", name: "Fiji" }] },
    ],
  },
  {
    groupId: "biogeographic_region",
    groupLabel: "Biogeographic & Floristic Regions",
    options: [
      { id: "eastern_na", label: "Eastern North America (East of 104°W)", shortLabel: "Eastern NA", quickCountries: [{ code: "US", name: "USA" }, { code: "CA", name: "Canada" }] },
      { id: "western_na", label: "Western North America (West of 104°W)", shortLabel: "Western NA", quickCountries: [{ code: "US", name: "USA" }, { code: "CA", name: "Canada" }, { code: "MX", name: "Mexico" }] },
      { id: "southeastern_us", label: "Southeastern US (FSUS Floristic Province)", shortLabel: "Southeastern US", quickCountries: [{ code: "US", name: "USA" }] },
      { id: "california_fp", label: "California Floristic Province", shortLabel: "California FP", quickCountries: [{ code: "US", name: "USA" }, { code: "MX", name: "Mexico" }] },
      { id: "circumboreal", label: "Circumboreal / Holarctic (Boreal & Arctic)", shortLabel: "Circumboreal", quickCountries: [{ code: "CA", name: "Canada" }, { code: "NO", name: "Norway" }, { code: "SE", name: "Sweden" }, { code: "FI", name: "Finland" }, { code: "RU", name: "Russia" }, { code: "US", name: "USA" }] },
      { id: "neotropics", label: "Neotropics (Mesoamerica, Caribbean & Tropical SA)", shortLabel: "Neotropics", quickCountries: [{ code: "BR", name: "Brazil" }, { code: "CO", name: "Colombia" }, { code: "PE", name: "Peru" }, { code: "EC", name: "Ecuador" }, { code: "MX", name: "Mexico" }, { code: "CR", name: "Costa Rica" }] },
      { id: "andes", label: "Andean Cordillera (Venezuela to Chile)", shortLabel: "Andes", quickCountries: [{ code: "CO", name: "Colombia" }, { code: "EC", name: "Ecuador" }, { code: "PE", name: "Peru" }, { code: "BO", name: "Bolivia" }, { code: "CL", name: "Chile" }, { code: "AR", name: "Argentina" }] },
      { id: "amazonia", label: "Amazonia & Guiana Shield", shortLabel: "Amazonia", quickCountries: [{ code: "BR", name: "Brazil" }, { code: "PE", name: "Peru" }, { code: "CO", name: "Colombia" }, { code: "GY", name: "Guyana" }, { code: "SR", name: "Suriname" }, { code: "VE", name: "Venezuela" }] },
      { id: "mediterranean", label: "Mediterranean Basin (S. Europe, N. Africa & Levant)", shortLabel: "Mediterranean", quickCountries: [{ code: "ES", name: "Spain" }, { code: "IT", name: "Italy" }, { code: "GR", name: "Greece" }, { code: "FR", name: "France" }, { code: "PT", name: "Portugal" }, { code: "TR", name: "Turkey" }, { code: "MA", name: "Morocco" }] },
      { id: "subsaharan_africa", label: "Sub-Saharan Africa", shortLabel: "Sub-Saharan Africa", quickCountries: [{ code: "ZA", name: "South Africa" }, { code: "KE", name: "Kenya" }, { code: "TZ", name: "Tanzania" }, { code: "CM", name: "Cameroon" }, { code: "ET", name: "Ethiopia" }, { code: "MG", name: "Madagascar" }] },
      { id: "cape_floristic", label: "Cape Floristic Region (Southern Africa)", shortLabel: "Cape Floristic", quickCountries: [{ code: "ZA", name: "South Africa" }, { code: "NA", name: "Namibia" }] },
      { id: "madagascar", label: "Madagascar & Western Indian Ocean Islands", shortLabel: "Madagascar", quickCountries: [{ code: "MG", name: "Madagascar" }, { code: "RE", name: "Réunion" }, { code: "MU", name: "Mauritius" }] },
      { id: "himalaya_hengduan", label: "Himalaya & Hengduan Mountains", shortLabel: "Himalaya-Hengduan", quickCountries: [{ code: "CN", name: "China" }, { code: "NP", name: "Nepal" }, { code: "IN", name: "India" }, { code: "BT", name: "Bhutan" }, { code: "MM", name: "Myanmar" }] },
      { id: "sino_japanese", label: "Sino-Japanese East Asia", shortLabel: "Sino-Japanese", quickCountries: [{ code: "CN", name: "China" }, { code: "JP", name: "Japan" }, { code: "KR", name: "South Korea" }, { code: "TW", name: "Taiwan" }] },
      { id: "malesia", label: "Malesia (Malay Archipelago & New Guinea)", shortLabel: "Malesia", quickCountries: [{ code: "ID", name: "Indonesia" }, { code: "MY", name: "Malaysia" }, { code: "PH", name: "Philippines" }, { code: "PG", name: "Papua New Guinea" }, { code: "SG", name: "Singapore" }] },
      { id: "australia", label: "Australia & Tasmania", shortLabel: "Australia & Tasmania", quickCountries: [{ code: "AU", name: "Australia" }] },
    ],
  },
];

export const ALL_GEOGRAPHIC_SCOPE_OPTIONS: GeographicScopeOption[] = GEOGRAPHIC_SCOPE_GROUPS.flatMap((g) => g.options);

export function getGeographicScopeOption(scopeId?: string): GeographicScopeOption {
  const low = String(scopeId || "global").trim().toLowerCase();
  return ALL_GEOGRAPHIC_SCOPE_OPTIONS.find((o) => o.id === low) || ALL_GEOGRAPHIC_SCOPE_OPTIONS[0];
}

function capWord(tok: string): string {
  return tok ? tok.charAt(0).toUpperCase() + tok.slice(1).toLowerCase() : "";
}

function splitCsv(raw: string): string[] {
  return String(raw || "")
    .split(/[,;\n]+/)
    .map((s) => s.replace(/\s+/g, " ").trim())
    .filter(Boolean);
}

export function parseHigherTaxonInput(
  rawHigher: string,
  rankMode: "genus" | "family",
): { targetGenus: string; targetGenera: string[]; targetFamily: string | null } {
  const toks = Array.from(new Set(splitCsv(rawHigher).map((t) => t.replace(/[.\s]+$/g, "")).filter((t) => /^[A-Za-z][A-Za-z-]{1,}$/.test(t)).map(capWord)));
  if (rankMode === "family") {
    const fam = toks[0] || "Asteraceae";
    return { targetGenus: fam, targetGenera: [], targetFamily: fam };
  }
  const genera = toks.length ? toks : ["Packera"];
  return { targetGenus: genera[0], targetGenera: genera, targetFamily: null };
}

function extractInfra(rest: string): string {
  const m = rest.match(/\b(subsp\.|ssp\.|var\.|f\.|forma)\s+([a-z][a-z-]+)\b/i);
  if (!m) return "";
  const r = m[1].toLowerCase();
  const rk = r === "ssp." || r === "subsp." ? "subsp." : r === "f." || r === "forma" ? "f." : "var.";
  return ` ${rk} ${m[2].toLowerCase()}`;
}

function cleanAuthorTail(raw: string): string {
  return raw
    .replace(/\[[^\]]*\]/g, " ")
    .replace(/\([^()]*\)/g, " ")
    .replace(/\s+\b(?:sensu|s\.l\.|s\.str\.|auct\.|non|nec|as)\b\s+.*$/i, "")
    .replace(/\s+/g, " ")
    .trim();
}

export function parseCommaSeparatedSpecies(
  rawText: string,
  primaryGenus: string,
  allowedGenera: string[] = [],
): string[] {
  const prim = capWord(primaryGenus.trim());
  const allGen = Array.from(new Set([prim, ...allowedGenera.map((g) => capWord(g.trim()))].filter(Boolean)));
  const canPrefix = Boolean(prim && !prim.toLowerCase().endsWith("aceae"));
  const out: string[] = [];
  const seen = new Set<string>();

  for (const rawTok of splitCsv(rawText)) {
    const cleaned = cleanAuthorTail(rawTok);
    if (!cleaned) continue;
    let parsed = "";
    const mAbbr = cleaned.match(/^([A-Za-z])\.\s*(?:([xX×])\s*)?([a-z][a-z-]+)(.*)$/);
    if (mAbbr && allGen.length) {
      const init = mAbbr[1].toUpperCase();
      const matched = allGen.find((g) => g.startsWith(init)) || (canPrefix ? prim : "");
      if (matched) {
        parsed = `${matched}${mAbbr[2] ? " × " : " "}${mAbbr[3].toLowerCase()}${extractInfra(mAbbr[4] || "")}`;
      }
    }
    if (!parsed && !/^(?:x|×)\s+/i.test(cleaned)) {
      const mFull = cleaned.match(/^([A-Za-z][a-z-]{1,})\s+(?:([xX×])\s+)?([a-z][a-z-]+)(.*)$/);
      if (mFull) {
        parsed = `${capWord(mFull[1])}${mFull[2] ? " × " : " "}${mFull[3].toLowerCase()}${extractInfra(mFull[4] || "")}`;
      }
    }
    if (!parsed && canPrefix) {
      const mBare = cleaned.match(/^(?:([xX×])\s*)?([a-z][a-z-]+)(.*)$/i);
      if (mBare) {
        parsed = `${prim}${mBare[1] ? " × " : " "}${mBare[2].toLowerCase()}${extractInfra(mBare[3] || "")}`;
      }
    }
    if (parsed && !seen.has(parsed.toLowerCase())) {
      seen.add(parsed.toLowerCase());
      out.push(parsed);
    }
  }
  return out;
}

export function removeSpeciesTokenFromText(
  rawText: string,
  speciesToRemove: string,
  primaryGenus: string,
  allowedGenera: string[] = [],
): string {
  const remaining = parseCommaSeparatedSpecies(rawText, primaryGenus, allowedGenera).filter(
    (sp) => sp.toLowerCase() !== speciesToRemove.toLowerCase(),
  );
  return remaining.join(", ");
}

export function parseCsvList(rawText: string, uppercase = false): string[] {
  const items = splitCsv(rawText).map((s) => (uppercase ? s.toUpperCase() : s));
  return Array.from(new Set(items));
}

export function toggleCsvChip(rawText: string, token: string): string {
  const cur = parseCsvList(rawText, true);
  const up = token.trim().toUpperCase();
  const next = cur.includes(up) ? cur.filter((x) => x !== up) : [...cur, up];
  return next.join(", ");
}

export function suggestStudyTitle(draft: ProjectScopeDraft): string {
  const higher = parseHigherTaxonInput(draft.targetHigherTaxon, draft.taxonRankMode);
  const species = parseCommaSeparatedSpecies(draft.targetSpeciesText, higher.targetGenus, higher.targetGenera);
  const geo = getGeographicScopeOption(draft.geographicScope);
  const countries = parseCsvList(draft.countriesText, true);
  const geoPart = countries.length === 1 ? countries[0] : geo.shortLabel;
  const taxonPart = species.length === 1
    ? species[0]
    : draft.taxonRankMode === "family"
      ? `${higher.targetFamily || higher.targetGenus}`
      : higher.targetGenera.length > 1
        ? `${higher.targetGenera[0]} & ${higher.targetGenera[1]}`
        : higher.targetGenus;
  return `${geoPart} ${taxonPart} Study`;
}

export function formatGeographicScopeBadge(
  scopeId?: string,
  countries?: string[],
  statesProvinces?: string[],
  tdwgRegions?: string[],
): string {
  const base = getGeographicScopeOption(scopeId).shortLabel;
  const extras: string[] = [];
  if (countries && countries.length) extras.push(countries.slice(0, 3).join(", "));
  if (statesProvinces && statesProvinces.length) extras.push(statesProvinces.slice(0, 2).join(", "));
  if (tdwgRegions && tdwgRegions.length) extras.push(`TDWG: ${tdwgRegions.slice(0, 2).join(", ")}`);
  return extras.length ? `${base} (${extras.join(" · ")})` : base;
}

export function formatTaxonScopeBadge(
  genus: string,
  species?: string[],
  targetFamily?: string | null,
  targetGenera?: string[],
): string {
  if (species && species.length === 1) return species[0];
  if (species && species.length > 1) return `${genus} (${species.length} species)`;
  if (targetFamily && targetFamily.toLowerCase() === genus.toLowerCase()) return `${targetFamily} (Family)`;
  if (targetGenera && targetGenera.length > 1) return targetGenera.slice(0, 3).join(", ");
  return `${genus} (All species)`;
}

export interface StudyScopePayload {
  taxon_rank_mode: "genus" | "family";
  target_genus: string;
  target_genera: string[];
  target_family: string | null;
  target_species: string[];
  auto_recruit_neighbors: boolean;
  geographic_scope: string;
  countries: string[];
  states_provinces: string[];
  tdwg_regions: string[];
  bbox: number[] | null;
}

export function buildScopePayloadFromDraft(draft: ProjectScopeDraft): StudyScopePayload {
  const higher = parseHigherTaxonInput(draft.targetHigherTaxon, draft.taxonRankMode);
  const species = parseCommaSeparatedSpecies(draft.targetSpeciesText, higher.targetGenus, higher.targetGenera);
  const bboxNums = splitCsv(draft.bboxText).map((s) => Number(s)).filter((n) => Number.isFinite(n));
  return {
    taxon_rank_mode: draft.taxonRankMode,
    target_genus: higher.targetGenus,
    target_genera: higher.targetGenera,
    target_family: higher.targetFamily,
    target_species: species,
    auto_recruit_neighbors: species.length === 1 ? Boolean(draft.autoRecruitNeighbors) : false,
    geographic_scope: draft.geographicScope || "global",
    countries: parseCsvList(draft.countriesText, false),
    states_provinces: parseCsvList(draft.statesProvincesText, false),
    tdwg_regions: parseCsvList(draft.tdwgRegionsText, true),
    bbox: bboxNums.length === 4 ? bboxNums : null,
  };
}

