import { useCallback, useEffect, useRef, useState } from "react";
import { ArrowRight, CheckCircle2, CloudDownload, KeyRound, Play, Search, ShieldCheck, Square } from "lucide-react";
import { apiClient } from "../api/client";
import { HarvesterGeoQualityPanel } from "../components/HarvesterGeoQualityPanel";
import { HarvesterPortalMatrix } from "../components/HarvesterPortalMatrix";
import { PortalKeyPromptModal } from "../components/PortalKeyPromptModal";
import type {
  CustomPortalEntry,
  HarvestEstimateResponse,
  HarvesterPortalDef,
  HarvestSessionSummary,
  SubPortalPreset,
} from "../types/harvester";
import { tr } from "../i18n/translations";
import type { LocaleCode, WorkspaceId } from "../types/plantmatics";
import { resolveMediaUrl } from "../utils/mediaUrl";
import { useTutorialUiAction } from "../utils/tutorialEvents";
import {
  parseCommaSeparatedSpecies,
  parseCsvList,
  type StudyScopePayload,
} from "../utils/projectScope";

interface VoucherHarvesterWorkspaceProps {
  locale?: LocaleCode;
  activeStudyId?: string;
  activeTaxonRankMode?: "genus" | "family";
  activeGenus: string;
  activeGenera?: string[];
  activeFamily?: string | null;
  activeSpecies?: string[];
  activeGeographicScope?: string;
  activeCountries?: string[];
  activeStatesProvinces?: string[];
  activeTdwgRegions?: string[];
  activeBbox?: number[] | null;
  activeBauplanId: string;
  onUpdateStudyScope?: (scope: StudyScopePayload) => Promise<void>;
  onSessionChange: (sess: HarvestSessionSummary | null) => void;
  onNavigateWorkspace: (ws: WorkspaceId) => void;
  onOpenPortalSettings: () => void;
  onToast: (msg: string) => void;
}

export function VoucherHarvesterWorkspace(props: VoucherHarvesterWorkspaceProps) {
  const [tab, setTab] = useState<"portals" | "scope" | "queue">("portals");
  const [portals, setPortals] = useState<HarvesterPortalDef[]>([]);
  const [symbiotaPresets, setSymbiotaPresets] = useState<SubPortalPreset[]>([]);
  const [livingAtlasPresets, setLivingAtlasPresets] = useState<SubPortalPreset[]>([]);
  const [customPortals, setCustomPortals] = useState<CustomPortalEntry[]>([]);

  const seededTaxon = props.activeSpecies?.length
    ? props.activeSpecies.join(", ")
    : props.activeTaxonRankMode === "family" && props.activeFamily
      ? props.activeFamily
      : props.activeGenera?.length
        ? props.activeGenera.join(", ")
        : props.activeGenus || "Eucalyptus";
  const seededGeo = props.activeGeographicScope || "global";
  const seededCountries = (props.activeCountries || []).join(", ");
  const seededStates = (props.activeStatesProvinces || []).join(", ");
  const seededTdwg = (props.activeTdwgRegions || []).join(", ");
  const seededBbox = props.activeBbox?.length === 4 ? props.activeBbox.join(", ") : "";

  const [targetTaxon, setTargetTaxon] = useState(seededTaxon);
  const [geographicScope, setGeographicScope] = useState(seededGeo);
  const [selectedPortals, setSelectedPortals] = useState<string[]>(["gbif", "idigbio", "avh_ala", "symbiota", "naturalis", "dissco", "jacq"]);
  const [selectedSymbiota, setSelectedSymbiota] = useState<string[]>(["sernec", "seinet", "neotrop"]);
  const [selectedAtlases, setSelectedAtlases] = useState<string[]>(["avh"]);
  const [recommendedOptional, setRecommendedOptional] = useState<Array<{ portal_id: string; name: string; reason: string }>>([]);

  const [countriesText, setCountriesText] = useState(seededCountries);
  const [statesText, setStatesText] = useState(seededStates);
  const [tdwgText, setTdwgText] = useState(seededTdwg);
  const [bboxText, setBboxText] = useState(seededBbox);
  const [maxRecords, setMaxRecords] = useState(500);
  const [maxUncertaintyM, setMaxUncertaintyM] = useState(5000);
  const [minMegapixels, setMinMegapixels] = useState(4);
  const [retainUngeoref, setRetainUngeoref] = useState(true);
  const [expandSynonyms, setExpandSynonyms] = useState(true);
  const [requestGbifDoi, setRequestGbifDoi] = useState(false);

  const [iiifDraft, setIiifDraft] = useState("");
  const [jstorDraft, setJstorDraft] = useState("");
  const [promptPortal, setPromptPortal] = useState<HarvesterPortalDef | null>(null);
  const [estimate, setEstimate] = useState<HarvestEstimateResponse | null>(null);
  const [session, setSession] = useState<HarvestSessionSummary | null>(null);
  const [busy, setBusy] = useState(false);
  const [progressPct, setProgressPct] = useState(0);
  const cancelRef = useRef(false);

  const loadCatalog = useCallback(async () => {
    try {
      const cat = await apiClient.getHarvesterPortals();
      setPortals(cat.portals);
      setSymbiotaPresets(cat.symbiota_presets);
      setLivingAtlasPresets(cat.living_atlas_presets);
      setCustomPortals(cat.custom_portals);
      if (cat.active_session) {
        setSession(cat.active_session);
      }
    } catch {
      // offline tolerance
    }
  }, []);

  useEffect(() => {
    void loadCatalog();
  }, [loadCatalog]);

  useTutorialUiAction("voucher_harvester", (a) => {
    if (a.ensure_sync && !session && !busy) void handleSyncActiveStudyFeed();
    if (a.tab === "portals" || a.tab === "scope" || a.tab === "queue") setTab(a.tab);
  });

  const studySyncKey = `${props.activeStudyId || ""}|${seededTaxon}|${seededGeo}|${seededCountries}|${seededStates}|${seededTdwg}|${seededBbox}`;
  useEffect(() => {
    setTargetTaxon(seededTaxon);
    setGeographicScope(seededGeo);
    setCountriesText(seededCountries);
    setStatesText(seededStates);
    setTdwgText(seededTdwg);
    setBboxText(seededBbox);
    if (seededGeo !== "global" || seededCountries || seededTdwg) {
      void apiClient
        .routeHarvesterPortals({
          geographic_scope: seededGeo,
          countries: parseCsvList(seededCountries, true),
          tdwg_regions: parseCsvList(seededTdwg, true),
          target_genus: props.activeGenus,
          bauplan_id: props.activeBauplanId,
        })
        .then((res) => {
          setSelectedPortals(res.selected_portals);
          setSelectedSymbiota(res.recommended_symbiota_portals);
          setRecommendedOptional(res.recommended_optional_keys);
        })
        .catch(() => undefined);
    }
  }, [studySyncKey]);

  const scopeDiffersFromStudy = Boolean(
    props.activeStudyId &&
      props.onUpdateStudyScope &&
      (targetTaxon.trim() !== seededTaxon.trim() ||
        geographicScope !== seededGeo ||
        countriesText.trim() !== seededCountries.trim() ||
        statesText.trim() !== seededStates.trim() ||
        tdwgText.trim() !== seededTdwg.trim() ||
        bboxText.trim() !== seededBbox.trim()),
  );

  async function handleSyncScopeToStudy() {
    if (!props.onUpdateStudyScope) return;
    const rawItems = parseCsvList(targetTaxon, false);
    const hasSpecies = rawItems.some((t) => /\s/.test(t));
    const firstGen = rawItems[0]?.split(/\s+/)[0] || props.activeGenus;
    const generaList = hasSpecies
      ? Array.from(new Set(rawItems.map((t) => t.split(/\s+/)[0]).filter(Boolean)))
      : rawItems.length ? rawItems : [props.activeGenus];
    const parsedSp = hasSpecies ? parseCommaSeparatedSpecies(targetTaxon, firstGen, generaList) : [];
    const bboxNums = bboxText.split(",").map((s) => Number(s.trim())).filter((n) => Number.isFinite(n));
    await props.onUpdateStudyScope({
      taxon_rank_mode: props.activeTaxonRankMode || "genus",
      target_genus: firstGen,
      target_genera: props.activeTaxonRankMode === "family" ? [] : generaList,
      target_family: props.activeTaxonRankMode === "family" ? (rawItems[0] || props.activeFamily || firstGen) : null,
      target_species: parsedSp,
      auto_recruit_neighbors: false,
      geographic_scope: geographicScope,
      countries: parseCsvList(countriesText, false),
      states_provinces: parseCsvList(statesText, false),
      tdwg_regions: parseCsvList(tdwgText, true),
      bbox: bboxNums.length === 4 ? bboxNums : null,
    });
  }

  const applySmartRoute = useCallback(async (scopeOverride?: string) => {
    const sc = scopeOverride || geographicScope;
    const countries = countriesText.split(",").map((s) => s.trim().toUpperCase()).filter(Boolean);
    const tdwg = tdwgText.split(",").map((s) => s.trim().toUpperCase()).filter(Boolean);
    try {
      const res = await apiClient.routeHarvesterPortals({
        geographic_scope: sc,
        countries,
        tdwg_regions: tdwg,
        target_genus: targetTaxon.split(",")[0]?.trim() || props.activeGenus,
        bauplan_id: props.activeBauplanId,
      });
      setSelectedPortals(res.selected_portals);
      setSelectedSymbiota(res.recommended_symbiota_portals);
      setRecommendedOptional(res.recommended_optional_keys);
      props.onToast(`Smart Auto-Routed ${res.selected_portals.length} portal(s) for ${res.matched_regions.join(", ")}.`);
    } catch (err) {
      props.onToast(`Smart Auto-Route failed: ${err instanceof Error ? err.message : String(err)}`);
    }
  }, [geographicScope, countriesText, tdwgText, targetTaxon, props]);

  function buildPayload(demo: boolean): Record<string, unknown> {
    const taxa = targetTaxon.split(",").map((s) => s.trim()).filter(Boolean);
    const countries = countriesText.split(",").map((s) => s.trim().toUpperCase()).filter(Boolean);
    const states_provinces = statesText.split(",").map((s) => s.trim()).filter(Boolean);
    const tdwg_regions = tdwgText.split(",").map((s) => s.trim().toUpperCase()).filter(Boolean);
    const bboxNums = bboxText.split(",").map((s) => Number(s.trim())).filter((n) => Number.isFinite(n));
    return {
      taxa: taxa.length ? taxa : [props.activeGenus],
      target_genus: taxa[0]?.split(/\s+/)[0] || props.activeGenus,
      target_family: props.activeFamily || "",
      geographic_scope: geographicScope,
      countries,
      states_provinces,
      tdwg_regions,
      bbox: bboxNums.length === 4 ? bboxNums : null,
      portals: selectedPortals,
      symbiota_portals: selectedSymbiota,
      living_atlas_ids: selectedAtlases,
      max_records_per_taxon: maxRecords,
      max_uncertainty_m: maxUncertaintyM,
      min_megapixels: minMegapixels,
      retain_ungeoreferenced: retainUngeoref,
      expand_synonyms: expandSynonyms,
      request_gbif_doi: requestGbifDoi,
      iiif_manifest_urls: iiifDraft.trim() ? [iiifDraft.trim()] : [],
      jstor_refs: jstorDraft.trim() ? [jstorDraft.trim()] : [],
      study_id: props.activeStudyId || undefined,
      demo,
    };
  }

  async function runDryEstimate(demo: boolean) {
    setBusy(true);
    try {
      const res = await apiClient.estimateHarvest(buildPayload(demo));
      setEstimate(res);
      setTab("queue");
      props.onToast(`Estimated ~${res.estimated_total_records.toLocaleString()} specimen sheets across ${Object.keys(res.portals).length} portals.`);
    } catch (err) {
      props.onToast(`Harvest estimate failed: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleSyncActiveStudyFeed() {
    cancelRef.current = false;
    setBusy(true);
    setProgressPct(25);
    setTab("queue");
    try {
      const res = await apiClient.syncHarvesterStudy(buildPayload(false));
      if (cancelRef.current) return;
      setProgressPct(100);
      setSession(res);
      props.onSessionChange(res);
      props.onToast(`Synced ${res.n_unique_vouchers} real deduplicated voucher(s) from the active study's multi-portal DwC feed.`);
    } catch (err) {
      if (cancelRef.current) return;
      setProgressPct(0);
      props.onToast(`Study feed sync failed: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function runHarvest(demo: boolean) {
    cancelRef.current = false;
    setBusy(true);
    setProgressPct(15);
    setTab("queue");
    try {
      const res = await apiClient.runGlobalHarvest(buildPayload(demo));
      if (cancelRef.current) return;
      setProgressPct(100);
      setSession(res);
      props.onSessionChange(res);
      props.onToast(`Harvested ${res.n_unique_vouchers} deduplicated vouchers across ${res.selected_portals.length} global portal(s).`);
    } catch (err) {
      if (cancelRef.current) return;
      setProgressPct(0);
      props.onToast(`Voucher harvest failed: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleImportDropin() {
    if (!iiifDraft.trim() && !jstorDraft.trim()) {
      props.onToast("Failed to import drop-in: enter an IIIF manifest URL or JSTOR reference first.");
      return;
    }
    try {
      const res = await apiClient.importHarvesterDropin({
        iiif_manifest_urls: iiifDraft.trim() ? [iiifDraft.trim()] : [],
        jstor_refs: jstorDraft.trim() ? [jstorDraft.trim()] : [],
        offline_demo: !props.activeStudyId,
      });
      const parsedN = res.jstor_parsed.filter((x) => x.parsed).length;
      props.onToast(`Validated ${parsedN} JSTOR bridge reference(s) and ${res.imported_count} drop-in sheet(s).`);
    } catch (err) {
      props.onToast(`Drop-in import failed: ${err instanceof Error ? err.message : String(err)}`);
    }
  }

  const gbifDlDef = portals.find((p) => p.portal_id === "gbif_downloads");
  const loc: LocaleCode = props.locale || "en";

  return (
    <div className="workspace-fluid" style={{ gap: 14 }} data-testid="voucher-harvester-workspace">
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 10 }}>
        <div>
          <h1 style={{ margin: 0, fontSize: 21, fontWeight: 750, letterSpacing: "-0.02em" }}>{tr(loc, "harvesterTitle")}</h1>
          <div className="muted" style={{ fontSize: 12.5 }}>
            {tr(loc, "harvesterSub")}
          </div>
        </div>
        <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
          <button type="button" className="btn" data-testid="harvester-open-vault-btn" onClick={props.onOpenPortalSettings}>
            <KeyRound size={14} /> {tr(loc, "harvesterApiVault")}
          </button>
          <button type="button" className="btn" data-testid="harvester-estimate-btn" disabled={busy} onClick={() => void runDryEstimate(false)}>
            <Search size={14} /> {tr(loc, "harvesterDryRun")}
          </button>
          {busy && (
            <button type="button" className="btn btn-warn" data-testid="harvester-cancel-btn" onClick={() => { cancelRef.current = true; setBusy(false); setProgressPct(0); props.onToast("Cancelled voucher harvest request."); }}>
              <Square size={13} /> Cancel Harvest
            </button>
          )}
          <button type="button" className="btn" data-testid="harvester-sync-study-btn" disabled={busy} onClick={() => void handleSyncActiveStudyFeed()}>
            <CloudDownload size={14} /> Sync Active Study Feed
          </button>
          <button type="button" className="btn btn-primary" data-testid="harvester-run-live-btn" disabled={busy} onClick={() => void runHarvest(false)}>
            <Play size={14} /> Run Live Online Harvest
          </button>
        </div>
      </div>

      <div style={{ display: "flex", gap: 8, borderBottom: "1px solid var(--border-subtle)", paddingBottom: 8 }}>
        {[
          { id: "portals" as const, label: tr(loc, "harvesterTabPortals") },
          { id: "scope" as const, label: tr(loc, "harvesterTabScope") },
          { id: "queue" as const, label: tr(loc, "harvesterTabQueue") },
        ].map((t) => (
          <button key={t.id} type="button" data-testid={`harvester-tab-${t.id}`} className={`chip ${tab === t.id ? "active" : ""}`} onClick={() => setTab(t.id)}>
            {t.label}
          </button>
        ))}
      </div>

      {tab === "portals" && (
        <HarvesterPortalMatrix
          targetTaxon={targetTaxon}
          geographicScope={geographicScope}
          portals={portals}
          customPortals={customPortals}
          symbiotaPresets={symbiotaPresets}
          livingAtlasPresets={livingAtlasPresets}
          selectedPortals={selectedPortals}
          selectedSymbiota={selectedSymbiota}
          selectedAtlases={selectedAtlases}
          recommendedOptionalKeys={recommendedOptional}
          iiifUrlDraft={iiifDraft}
          jstorRefDraft={jstorDraft}
          scopeDiffersFromStudy={scopeDiffersFromStudy}
          onSyncScopeToStudy={() => void handleSyncScopeToStudy()}
          onChangeTargetTaxon={setTargetTaxon}
          onChangeGeographicScope={(sc) => { setGeographicScope(sc); void applySmartRoute(sc); }}
          onSmartAutoRoute={() => void applySmartRoute()}
          onTogglePortal={(p) => setSelectedPortals((prev) => (prev.includes(p.portal_id) ? prev.filter((x) => x !== p.portal_id) : [...prev, p.portal_id]))}
          onToggleSymbiota={(id) => setSelectedSymbiota((prev) => (prev.includes(id) ? prev.filter((x) => x !== id) : [...prev, id]))}
          onToggleAtlas={(id) => setSelectedAtlases((prev) => (prev.includes(id) ? prev.filter((x) => x !== id) : [...prev, id]))}
          onChangeIiifDraft={setIiifDraft}
          onChangeJstorDraft={setJstorDraft}
          onImportDropin={() => void handleImportDropin()}
          onOpenKeyPrompt={(p) => setPromptPortal(p)}
        />
      )}

      {tab === "scope" && (
        <HarvesterGeoQualityPanel
          countriesText={countriesText}
          statesText={statesText}
          tdwgText={tdwgText}
          bboxText={bboxText}
          maxRecords={maxRecords}
          maxUncertaintyM={maxUncertaintyM}
          minMegapixels={minMegapixels}
          retainUngeoref={retainUngeoref}
          expandSynonyms={expandSynonyms}
          requestGbifDoi={requestGbifDoi}
          gbifAcctReady={Boolean(gbifDlDef?.ready)}
          onChangeCountries={setCountriesText}
          onChangeStates={setStatesText}
          onChangeTdwg={setTdwgText}
          onChangeBbox={setBboxText}
          onChangeMaxRecords={setMaxRecords}
          onChangeMaxUncertainty={setMaxUncertaintyM}
          onChangeMinMp={setMinMegapixels}
          onToggleRetainUngeoref={setRetainUngeoref}
          onToggleExpandSynonyms={setExpandSynonyms}
          onToggleGbifDoi={() => {
            if (!requestGbifDoi && gbifDlDef && !gbifDlDef.ready) {
              setPromptPortal(gbifDlDef);
              return;
            }
            setRequestGbifDoi((v) => !v);
          }}
        />
      )}

      {tab === "queue" && (
        <div style={{ display: "grid", gap: 14 }}>
          <div className="panel-card" style={{ boxShadow: "none", display: "grid", gap: 10 }}>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8 }}>
              <strong style={{ fontSize: 13.5 }}>Multi-Portal Acquisition Progress</strong>
              <div style={{ display: "flex", gap: 8 }}>
                <button type="button" className="btn" disabled={busy} onClick={() => void runHarvest(false)}>
                  <Play size={13} /> Run Live Online Harvest
                </button>
                <button type="button" className="btn btn-primary" data-testid="harvester-send-composer-btn" onClick={() => props.onNavigateWorkspace("composer")}>
                  Send to Analysis Composer <ArrowRight size={13} />
                </button>
              </div>
            </div>
            <div className="progress-track" style={{ height: 8 }}>
              <div className={`progress-fill ${busy ? "active" : ""}`} style={{ width: `${progressPct}%` }} />
            </div>

            {estimate && (
              <div data-testid="harvester-estimate-summary" style={{ display: "flex", gap: 8, flexWrap: "wrap", fontSize: 12 }}>
                <span className="chip active">Est. Total: {estimate.estimated_total_records.toLocaleString()}</span>
                {Object.entries(estimate.portals).map(([pid, info]) => (
                  <span key={pid} className="chip">{pid.toUpperCase()}: {info.count ?? "ready"}</span>
                ))}
              </div>
            )}

            {session && (
              <div data-testid="harvester-dedup-summary" style={{ display: "grid", gap: 10 }}>
                <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
                  <span className="chip active"><CheckCircle2 size={12} /> {session.n_unique_vouchers} Unique Vouchers</span>
                  <span className="chip"><ShieldCheck size={12} /> Merged {session.dedup_stats.merged_by_pid + session.dedup_stats.merged_by_catalog} Cross-Portal Duplicates</span>
                  <span className="chip">Exsiccatae Groups: {session.dedup_stats.exsiccatae_groups}</span>
                  {session.gbif_download_doi && <span className="chip active">GBIF DOI: {session.gbif_download_doi}</span>}
                </div>
                <div className="grid-2" style={{ gap: 10 }}>
                  {session.sample_records.map((rec) => (
                    <div key={rec.catalogNumber} className="panel-card" data-testid={`harvested-card-${rec.catalogNumber}`} style={{ padding: 10, boxShadow: "none", background: "var(--bg-canvas)", display: "flex", gap: 10, alignItems: "center" }}>
                      {rec.image_preview && (
                        <img src={resolveMediaUrl(rec.image_preview)} alt={rec.catalogNumber} style={{ width: 52, height: 68, objectFit: "cover", borderRadius: 6, border: "1px solid var(--border-subtle)" }} />
                      )}
                      <div style={{ minWidth: 0, flex: 1 }}>
                        <div style={{ fontWeight: 650, fontSize: 12.5 }}>
                          <span className="taxon-serif">{rec.scientificName}</span>
                          {rec.typeStatus && <span className="chip active" style={{ marginLeft: 6, fontSize: 10 }}>{rec.typeStatus}</span>}
                        </div>
                        <div className="muted mono-num" style={{ fontSize: 11.5 }}>{rec.institutionCode} • {rec.catalogNumber} • {rec.countryCode || "Global"}</div>
                        <div className="muted" style={{ fontSize: 11 }}>
                          Sources: {rec.harvest_sources_json || "GBIF"} • {rec.tdwg_range_status || "unassessed"}
                        </div>
                      </div>
                    </div>
                  ))}
                </div>
              </div>
            )}
          </div>
        </div>
      )}

      <PortalKeyPromptModal
        portal={promptPortal}
        onClose={() => setPromptPortal(null)}
        onSaved={(pid) => {
          setPromptPortal(null);
          if (pid === "gbif_downloads") {
            setRequestGbifDoi(true);
          } else {
            setSelectedPortals((prev) => (prev.includes(pid) ? prev : [...prev, pid]));
          }
          void loadCatalog();
        }}
        onSkip={(pid) => {
          setPromptPortal(null);
          setSelectedPortals((prev) => prev.filter((x) => x !== pid));
          props.onToast("Skipped optional portal; continuing with keyless global herbarium networks.");
        }}
        onToast={props.onToast}
      />
    </div>
  );
}
