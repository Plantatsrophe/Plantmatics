import { useEffect, useMemo, useRef, useState } from "react";
import { DownloadCloud, FolderOpen, Play, Search } from "lucide-react";
import { previewStudyVoucherVision, type VisionPreviewResult } from "../api/visionPreviewApi";
import { DeepZoomCanvas } from "../components/DeepZoomCanvas";
import { DropVisionPreviewBar } from "../components/DropVisionPreviewBar";
import { EvidenceInspector } from "../components/EvidenceInspector";
import { tr } from "../i18n/translations";
import type { CuratorProfile, LocaleCode, SandboxVoucher, TypeModalRequest } from "../types/plantmatics";
import { resolveMediaUrl } from "../utils/mediaUrl";

interface SpecimenBenchProps {
  vouchers: SandboxVoucher[];
  activeGenus: string;
  activeBauplanId?: string;
  curator: CuratorProfile;
  selectedCatalog: string;
  verifiedCatalogs: string[];
  autoAdvance: boolean;
  locale: LocaleCode;
  onSelectCatalog: (cat: string) => void;
  onToggleAutoAdvance: () => void;
  onOpenHistory: () => void;
  onPrintSlip: (voucher: SandboxVoucher) => Promise<void>;
  onCuratorialAction: (payload: {
    catalogNumber: string;
    action_type: string;
    previous_value?: unknown;
    new_value: unknown;
    rationale: string;
  }) => Promise<void>;
  onJumpToPlot: () => void;
  onOpenCuratorSettings: () => void;
  isLiveStudy?: boolean;
  activeStudyId?: string;
  activeStudyName?: string;
  onOpenHarvester?: () => void;
  onOpenComposer?: () => void;
  onOpenWelcome?: () => void;
  onOpenInstallWizard?: () => void;
  onOpenTypeModal?: (req: TypeModalRequest) => void;
  onToast?: (msg: string, kind?: "info" | "success" | "error") => void;
}

export function SpecimenBench(props: SpecimenBenchProps) {
  const [filter, setFilter] = useState<"all" | "misid" | "types" | "micro">("all");
  const [searchQuery, setSearchQuery] = useState("");
  const [sortBy, setSortBy] = useState<"default" | "misid" | "taxon" | "institution">("default");
  const [toolMode, setToolMode] = useState<"pan" | "caliper" | "landmark" | "mask_qc">("pan");
  const [showMask, setShowMask] = useState(true);
  const [compareType, setCompareType] = useState(false);
  const [filmScrollTop, setFilmScrollTop] = useState(0);
  const [visionPreview, setVisionPreview] = useState<VisionPreviewResult | null>(null);
  const [liveVisionBusy, setLiveVisionBusy] = useState(false);
  const filmListRef = useRef<HTMLDivElement>(null);

  const filtered = useMemo(() => {
    const q = searchQuery.trim().toLowerCase();
    const base = props.vouchers.filter((v) => {
      if (filter === "misid" && v.triage_status !== "Likely_Misidentification") return false;
      if (filter === "types" && !v.is_type_specimen) return false;
      if (filter === "micro" && v.micro_images.length === 0) return false;
      if (q) {
        const hay = `${v.catalogNumber} ${v.species_standardized} ${v.recordedBy} ${v.county} ${v.stateProvince} ${v.institutionCode}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });
    if (sortBy === "misid") {
      return [...base].sort((a, b) => Number(b.triage_status === "Likely_Misidentification") - Number(a.triage_status === "Likely_Misidentification"));
    }
    if (sortBy === "taxon") return [...base].sort((a, b) => a.species_standardized.localeCompare(b.species_standardized));
    if (sortBy === "institution") return [...base].sort((a, b) => a.institutionCode.localeCompare(b.institutionCode));
    return base;
  }, [props.vouchers, filter, searchQuery, sortBy]);

  const droppedVoucher = useMemo<SandboxVoucher | null>(() => {
    if (!visionPreview) return null;
    const stem = visionPreview.filename.replace(/\.[^.]+$/, "") || "LIVE_PREVIEW";
    return {
      catalogNumber: `PREVIEW_${stem.slice(0, 24)}`,
      plant_individual_id: 0,
      institutionCode: "LOCAL",
      species_standardized: props.activeGenus || "Unidentified Specimen",
      recommended_taxon: props.activeGenus || "Unidentified Specimen",
      triage_status: "Confirmed_Species",
      determiner_tier: "Tier_2_Silver",
      is_type_specimen: false,
      recordedBy: "Drop & Run Vision Preview",
      recordNumber: "LIVE",
      eventDate: new Date().toISOString().slice(0, 10),
      countryCode: "",
      stateProvince: "",
      county: `${visionPreview.image_width}×${visionPreview.image_height} px`,
      locality: visionPreview.ruler.note,
      decimalLatitude: 0,
      decimalLongitude: 0,
      PC1: 0,
      PC2: 0,
      blade_length_cm: 0,
      blade_width_cm: 0,
      lobe_depth_ratio: 0,
      vest_density: 0,
      capitula_count: 0,
      pixels_per_mm: visionPreview.ruler.pixels_per_mm ?? null,
      is_calibrated_mm: Boolean(visionPreview.ruler.calibrated),
      sheet_image_uri: visionPreview.preview_image_uri,
      thumb_image_uri: visionPreview.preview_image_uri,
      micro_images: [],
      pills: [],
      pill_states: {},
    };
  }, [visionPreview, props.activeGenus]);

  const active =
    droppedVoucher ||
    filtered.find((v) => v.catalogNumber === props.selectedCatalog) ||
    props.vouchers.find((v) => v.catalogNumber === props.selectedCatalog) ||
    filtered[0] ||
    props.vouchers[0];

  const allTaxa = useMemo(
    () => Array.from(new Set(props.vouchers.map((v) => v.species_standardized))).sort(),
    [props.vouchers],
  );

  const holotypeVoucher = useMemo(() => {
    if (!active) return null;
    return (
      props.vouchers.find((v) => v.is_type_specimen && v.species_standardized === active.species_standardized) ||
      props.vouchers.find((v) => v.is_type_specimen) ||
      null
    );
  }, [props.vouchers, active]);

  useEffect(() => {
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey) return;
      const k = e.key.toLowerCase();
      if (k === "c") setToolMode((m) => (m === "caliper" ? "pan" : "caliper"));
      else if (k === "m") setShowMask((v) => !v);
      else if (k === "t") setCompareType((v) => !v);
      else if ((k === "j" || e.key === "ArrowDown") && filtered.length > 0 && active) {
        e.preventDefault();
        const idx = filtered.findIndex((v) => v.catalogNumber === active.catalogNumber);
        const next = filtered[(idx + 1) % filtered.length];
        if (next) props.onSelectCatalog(next.catalogNumber);
      } else if ((k === "k" || e.key === "ArrowUp") && filtered.length > 0 && active) {
        e.preventDefault();
        const idx = filtered.findIndex((v) => v.catalogNumber === active.catalogNumber);
        const prev = filtered[(idx - 1 + filtered.length) % filtered.length];
        if (prev) props.onSelectCatalog(prev.catalogNumber);
      }
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [filtered, active, props.onSelectCatalog]);

  // Predictive next-3 neighbor prefetch on browser idle time so J / K flips feel instant
  useEffect(() => {
    if (!active || filtered.length < 2) return;
    const idx = filtered.findIndex((v) => v.catalogNumber === active.catalogNumber);
    if (idx < 0) return;
    const neighbors = [
      filtered[(idx + 1) % filtered.length],
      filtered[(idx - 1 + filtered.length) % filtered.length],
      filtered[(idx + 2) % filtered.length],
    ].filter((v): v is SandboxVoucher => Boolean(v && v.catalogNumber !== active.catalogNumber));

    const runPrefetch = () => {
      for (const nv of neighbors) {
        const uri = resolveMediaUrl(nv.thumb_image_uri || nv.sheet_image_uri);
        if (uri) {
          const img = new Image();
          img.decoding = "async";
          img.src = uri;
        }
      }
    };
    const wAny = window as unknown as { requestIdleCallback?: (cb: () => void, opts?: { timeout: number }) => number; cancelIdleCallback?: (id: number) => void };
    if (typeof wAny.requestIdleCallback === "function") {
      const id = wAny.requestIdleCallback(runPrefetch, { timeout: 600 });
      return () => wAny.cancelIdleCallback?.(id);
    }
    const tid = window.setTimeout(runPrefetch, 120);
    return () => window.clearTimeout(tid);
  }, [active, filtered]);

  // Auto-scroll active voucher into view when stepping via keyboard (J/K/ArrowUp/ArrowDown)
  useEffect(() => {
    if (!active || !filmListRef.current) return;
    const idx = filtered.findIndex((v) => v.catalogNumber === active.catalogNumber);
    if (idx < 0) return;
    const container = filmListRef.current;
    if (filtered.length > 120) {
      const CARD_H = 74;
      const top = idx * CARD_H;
      const bottom = top + CARD_H;
      if (top < container.scrollTop) container.scrollTop = top;
      else if (bottom > container.scrollTop + container.clientHeight) container.scrollTop = bottom - container.clientHeight;
      return;
    }
    const card = container.querySelector<HTMLElement>(`[data-testid="filmstrip-item-${active.catalogNumber.replace(/"/g, '\\"')}"]`);
    card?.scrollIntoView({ block: "nearest" });
  }, [active?.catalogNumber, filtered]);

  function maybeAdvance() {
    if (!props.autoAdvance || !active) return;
    const idx = filtered.findIndex((v) => v.catalogNumber === active.catalogNumber);
    const orderedFiltered = idx >= 0 ? [...filtered.slice(idx + 1), ...filtered.slice(0, idx)] : filtered;
    const nextInFilter = orderedFiltered.find(
      (v) => v.catalogNumber !== active.catalogNumber && v.triage_status === "Likely_Misidentification",
    );
    const nextFlagged =
      nextInFilter ||
      props.vouchers.find((v) => v.catalogNumber !== active.catalogNumber && v.triage_status === "Likely_Misidentification");
    if (nextFlagged) props.onSelectCatalog(nextFlagged.catalogNumber);
  }

  if (!active) {
    return (
      <div className="panel-card" data-testid="bench-empty-study-state" style={{ maxWidth: 680, margin: "32px auto", display: "grid", gap: 12 }}>
        <div style={{ fontWeight: 700, fontSize: 16 }}>
          {props.isLiveStudy ? `No Herbarium Vouchers in "${props.activeStudyName || props.activeGenus}" Yet` : "No Herbarium Sheets Loaded"}
        </div>
        <div className="muted" style={{ fontSize: 13 }}>
          {props.isLiveStudy
            ? "This live study database is ready and isolated. Harvest digital vouchers from global portals (GBIF, iDigBio, AVH, Symbiota, Naturalis, DiSSCo, JACQ) or import local herbarium scans to start curating."
            : "Launch any offline Sandbox Tutorial or create a Live Study on Welcome Hub to inspect real herbarium sheets."}
        </div>
        <div style={{ display: "flex", gap: 10, flexWrap: "wrap", marginTop: 4 }}>
          {props.onOpenHarvester && (
            <button type="button" className="btn btn-primary" data-testid="bench-empty-open-harvester" onClick={props.onOpenHarvester}>
              <DownloadCloud size={14} /> Open Global Voucher Harvester
            </button>
          )}
          {props.onOpenComposer && (
            <button type="button" className="btn" data-testid="bench-empty-open-composer" onClick={props.onOpenComposer}>
              <Play size={14} /> Configure Analysis Composer
            </button>
          )}
          {props.onOpenWelcome && (
            <button type="button" className="btn btn-ghost" data-testid="bench-empty-open-welcome" onClick={props.onOpenWelcome}>
              <FolderOpen size={14} /> Back to Welcome Hub
            </button>
          )}
        </div>
        <DropVisionPreviewBar
          activePreview={visionPreview}
          onPreviewReady={(res) => {
            setVisionPreview(res);
            setShowMask(true);
          }}
          onClearPreview={() => setVisionPreview(null)}
        />
      </div>
    );
  }

  const misidN = props.vouchers.filter((v) => v.triage_status === "Likely_Misidentification").length;

  async function handleRunLiveVoucherVision() {
    if (!active || !props.activeStudyId) return;
    setLiveVisionBusy(true);
    try {
      const res = await previewStudyVoucherVision(props.activeStudyId, active.catalogNumber);
      setVisionPreview(res); setShowMask(true);
      props.onToast?.(`LeafMachine3 ONNX detected ${res.detections.length} organ(s) in ${Math.round(res.elapsed_ms)} ms.`, "success");
    } catch (err) {
      const e = err as Error & { status?: number; errorCode?: string };
      if (e.status === 428 || e.errorCode === "PM-VISION-MODELS-REQUIRED" || e.message.includes("PM-VISION-MODELS-REQUIRED")) {
        props.onOpenInstallWizard?.();
        props.onToast?.("Install real LeafMachine3 ONNX vision models in the Install Wizard to run live segmentation.", "info");
      } else { props.onToast?.(`Live ONNX vision failed: ${e.message}`, "error"); }
    } finally { setLiveVisionBusy(false); }
  }

  return (
    <div className="bench-3col">
      <aside className="filmstrip-pane" aria-label={tr(props.locale, "benchFilmstrip")} data-testid="voucher-filmstrip">
        <div style={{ padding: "12px 12px 10px", borderBottom: "1px solid var(--border-subtle)", display: "grid", gap: 8 }}>
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
            <span style={{ fontWeight: 650, fontSize: 13 }}>
              {tr(props.locale, "benchFilmstrip")} ({filtered.length})
            </span>
            <select
              aria-label="Sort filmstrip"
              className="select-ctrl"
              style={{ padding: "2px 6px", fontSize: 11 }}
              value={sortBy}
              onChange={(e) => setSortBy(e.target.value as typeof sortBy)}
            >
              <option value="default">Order</option>
              <option value="misid">MisID First</option>
              <option value="taxon">Taxon A to Z</option>
              <option value="institution">Herbarium</option>
            </select>
          </div>

          <div style={{ position: "relative" }}>
            <Search size={13} color="var(--text-muted)" style={{ position: "absolute", left: 9, top: 9 }} />
            <input
              className="input-ctrl"
              data-testid="filmstrip-search-input"
              style={{ width: "100%", padding: "5px 8px 5px 28px", fontSize: 12 }}
              placeholder="Filter catalog, taxon, county..."
              value={searchQuery}
              onChange={(e) => setSearchQuery(e.target.value)}
            />
          </div>

          <div style={{ display: "flex", gap: 5, flexWrap: "wrap" }}>
            {(["all", "misid", "types", "micro"] as const).map((f) => (
              <button
                key={f}
                type="button"
                className={`chip ${filter === f ? "active" : ""}`}
                data-testid={`filmstrip-filter-${f}`}
                onClick={() => setFilter(f)}
              >
                {f === "all" ? "All" : f === "misid" ? `MisID (${misidN})` : f === "types" ? "Types" : "Detail"}
              </button>
            ))}
          </div>
          <DropVisionPreviewBar
            compact
            activePreview={visionPreview}
            onPreviewReady={(res) => {
              setVisionPreview(res);
              setShowMask(true);
            }}
            onClearPreview={() => setVisionPreview(null)}
          />
        </div>

        <div ref={filmListRef} className="filmstrip-list" onScroll={(e) => setFilmScrollTop(e.currentTarget.scrollTop)}>
          {(() => {
            const CARD_H = 74;
            const useWin = filtered.length > 120;
            const startI = useWin ? Math.max(0, Math.floor(filmScrollTop / CARD_H) - 6) : 0;
            const endI = useWin ? Math.min(filtered.length, startI + 24) : filtered.length;
            const slice = filtered.slice(startI, endI);
            const topPad = useWin ? startI * CARD_H : 0;
            const botPad = useWin ? Math.max(0, (filtered.length - endI) * CARD_H) : 0;
            return (
              <>
                {topPad > 0 && <div style={{ height: topPad, flexShrink: 0 }} aria-hidden="true" />}
                {slice.map((v) => {
                  const sel = v.catalogNumber === active.catalogNumber;
                  const isMisid = v.triage_status === "Likely_Misidentification";
                  return (
                    <button
                      key={v.catalogNumber}
                      type="button"
                      className={`voucher-card ${sel ? "selected" : ""}`}
                      data-testid={`filmstrip-item-${v.catalogNumber}`}
                      onClick={() => {
                        setVisionPreview(null);
                        props.onSelectCatalog(v.catalogNumber);
                      }}
                    >
                      <img
                        src={resolveMediaUrl(v.thumb_image_uri || v.sheet_image_uri)}
                        loading="lazy"
                        decoding="async"
                        alt={`Thumbnail of ${v.catalogNumber}`}
                        style={{ width: 42, height: 56, borderRadius: 6, objectFit: "cover", flexShrink: 0, background: "#0D1014" }}
                      />
                      <div style={{ minWidth: 0, flex: 1 }}>
                        <div className="mono-num" style={{ fontSize: 11, fontWeight: 600, display: "flex", justifyContent: "space-between", gap: 4 }}>
                          <span style={{ whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis" }}>{v.catalogNumber}</span>
                          {isMisid && <span style={{ color: "var(--stream-conflict)" }}>MisID</span>}
                          {v.is_type_specimen && <span style={{ color: "var(--accent-type-gold)" }}>{v.designated_type_status || "TYPE"}</span>}
                        </div>
                        <div className="taxon-serif" style={{ fontSize: 12.5, whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis" }}>
                          {v.species_standardized}
                        </div>
                        <div className="muted" style={{ fontSize: 11, whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis" }}>
                          {v.institutionCode} • {v.county || v.stateProvince}
                        </div>
                      </div>
                    </button>
                  );
                })}
                {botPad > 0 && <div style={{ height: botPad, flexShrink: 0 }} aria-hidden="true" />}
              </>
            );
          })()}
          {filtered.length === 0 && <div className="muted" style={{ padding: 12, fontSize: 12 }}>No vouchers match this filter.</div>}
        </div>
      </aside>

        <DeepZoomCanvas
        voucher={active}
        holotypeVoucher={holotypeVoucher}
        activeBauplanId={props.activeBauplanId}
        locale={props.locale}
        toolMode={toolMode}
        showMask={showMask}
        compareType={compareType}
        visionPreview={visionPreview}
        liveVisionBusy={liveVisionBusy}
        onRunLiveVision={props.activeStudyId ? () => void handleRunLiveVoucherVision() : undefined}
        onChangeToolMode={setToolMode}
        onToggleMask={() => setShowMask((v) => !v)}
        onToggleCompareType={() => setCompareType((v) => !v)}
        onSaveCaliper={async (p1, p2, knownMm, ppm) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "CALIBRATE_SCALE_2CLICK",
            previous_value: { pixels_per_mm: active.pixels_per_mm },
            new_value: { p1, p2, known_mm: knownMm, pixels_per_mm: ppm },
            rationale: `Lightbox 2-click caliper calibration (${ppm} px/mm)`,
          });
        }}
        onExcludeMask={async (organId, detail) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "MASK_QC_EXCLUDE",
            new_value: { organ_id: organId || "sheet_mask", efa_qc_pass: 0 },
            rationale: detail || "Curator flagged obscured leaf mask on dark-room lightbox.",
          });
        }}
        onOverrideOrganZone={async (organId, zone) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "ORGAN_ZONE_OVERRIDE",
            new_value: { organ_id: organId, leaf_zone: zone },
            rationale: `Curator assigned ${organId} to ${zone} zone.`,
          });
        }}
        onSaveLandmarks={async (landmarks) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "SAVE_2D_LANDMARKS",
            new_value: { landmarks, pixels_per_mm: active.pixels_per_mm, bauplan_id: props.activeBauplanId || "herb_rosette_cauline" },
            rationale: `Saved ${landmarks.length} homologous 2D landmarks (.tps + Study DB).`,
          });
        }}
        onSaveBenchTraits={async (traits) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "SAVE_BENCH_TRAITS",
            new_value: {
              traits: traits.map((t, idx) => ({
                name: t.name, value: t.value, unit: t.unit, organ: t.organ,
                state_label: t.kind === "discrete" ? t.value : undefined, state_index: idx,
              })),
            },
            rationale: `Saved ${traits.length} manual bench/micrometer trait(s).`,
          });
        }}
      />

      <EvidenceInspector
        voucher={active}
        allTaxa={allTaxa}
        activeGenus={props.activeGenus}
        curator={props.curator}
        locale={props.locale}
        verifiedCatalogs={props.verifiedCatalogs}
        autoAdvance={props.autoAdvance}
        onToggleAutoAdvance={props.onToggleAutoAdvance}
        onApprove={async (rationale) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "DETERMINATION_APPROVE",
            previous_value: { species_standardized: active.species_standardized, triage_status: active.triage_status },
            new_value: { species_standardized: active.species_standardized },
            rationale,
          });
          maybeAdvance();
        }}
        onReassign={async (newTaxon, rationale) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "DETERMINATION_REASSIGN",
            previous_value: { species_standardized: active.species_standardized, triage_status: active.triage_status },
            new_value: { species_standardized: newTaxon },
            rationale,
          });
          maybeAdvance();
        }}
        onJumpToPlot={props.onJumpToPlot}
        onOpenHistory={props.onOpenHistory}
        onPrintSlip={() => props.onPrintSlip(active)}
        onOpenCuratorSettings={props.onOpenCuratorSettings}
        onDesignateType={props.onOpenTypeModal ? () => props.onOpenTypeModal?.({
          conceptId: active.designated_type_concept_id || undefined,
          preselectedCatalog: active.catalogNumber,
          fallbackLabel: active.species_standardized,
          parentSpecies: active.species_standardized,
        }) : undefined}
      />
    </div>
  );
}
