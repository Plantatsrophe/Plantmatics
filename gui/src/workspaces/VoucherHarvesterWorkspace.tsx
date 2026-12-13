import { useCallback, useEffect, useState } from "react";
import { ArrowRight, CheckCircle2, CloudDownload, KeyRound, Play, Search, ShieldCheck } from "lucide-react";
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

interface VoucherHarvesterWorkspaceProps {
  locale?: LocaleCode;
  activeGenus: string;
  activeBauplanId: string;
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

  const [targetTaxon, setTargetTaxon] = useState(props.activeGenus || "Eucalyptus");
  const [geographicScope, setGeographicScope] = useState("global");
  const [selectedPortals, setSelectedPortals] = useState<string[]>(["gbif", "idigbio", "avh_ala", "symbiota", "naturalis", "dissco", "jacq"]);
  const [selectedSymbiota, setSelectedSymbiota] = useState<string[]>(["sernec", "seinet", "neotrop"]);
  const [selectedAtlases, setSelectedAtlases] = useState<string[]>(["avh"]);
  const [recommendedOptional, setRecommendedOptional] = useState<Array<{ portal_id: string; name: string; reason: string }>>([]);

  const [countriesText, setCountriesText] = useState("");
  const [tdwgText, setTdwgText] = useState("");
  const [bboxText, setBboxText] = useState("");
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

  const loadCatalog = useCallback(async () => {
    try {
      const cat = await apiClient.getHarvesterPortals();
      setPortals(cat.portals);
      setSymbiotaPresets(cat.symbiota_presets);
      setLivingAtlasPresets(cat.living_atlas_presets);
      setCustomPortals(cat.custom_portals);
      if (cat.active_session) {
        setSession(cat.active_session);
        props.onSessionChange(cat.active_session);
      }
    } catch {
      // offline tolerance
    }
  }, [props.onSessionChange]);

  useEffect(() => {
    void loadCatalog();
  }, [loadCatalog]);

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
    const tdwg_regions = tdwgText.split(",").map((s) => s.trim().toUpperCase()).filter(Boolean);
    const bboxNums = bboxText.split(",").map((s) => Number(s.trim())).filter((n) => Number.isFinite(n));
    return {
      taxa: taxa.length ? taxa : [props.activeGenus],
      target_genus: taxa[0]?.split(/\s+/)[0] || props.activeGenus,
      geographic_scope: geographicScope,
      countries,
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

  async function runHarvest(demo: boolean) {
    setBusy(true);
    setProgressPct(28);
    setTab("queue");
    try {
      const res = await apiClient.runGlobalHarvest(buildPayload(demo));
      setProgressPct(100);
      setSession(res);
      props.onSessionChange(res);
      props.onToast(`Harvested ${res.n_unique_vouchers} deduplicated vouchers across ${res.selected_portals.length} global portal(s).`);
    } catch (err) {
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
        offline_demo: true,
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
    <div style={{ display: "grid", gap: 14, maxWidth: 1180, margin: "0 auto" }} data-testid="voucher-harvester-workspace">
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
          <button type="button" className="btn" data-testid="harvester-estimate-btn" disabled={busy} onClick={() => void runDryEstimate(true)}>
            <Search size={14} /> {tr(loc, "harvesterDryRun")}
          </button>
          <button type="button" className="btn btn-primary" data-testid="harvester-run-demo-btn" disabled={busy} onClick={() => void runHarvest(true)}>
            <CloudDownload size={14} /> {tr(loc, "harvesterRunPreview")}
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
                        <img src={rec.image_preview} alt={rec.catalogNumber} style={{ width: 52, height: 68, objectFit: "cover", borderRadius: 6, border: "1px solid var(--border-subtle)" }} />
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
