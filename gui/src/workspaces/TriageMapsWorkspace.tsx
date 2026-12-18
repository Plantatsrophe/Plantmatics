import { useEffect, useMemo, useState } from "react";
import { FilterX, Image as ImageIcon, Layers, Map as MapIcon, Microscope, Sparkles } from "lucide-react";
import { AdaptivePlateCustomizerTab } from "../components/AdaptivePlateCustomizerTab";
import { DynamicWorldMap } from "../components/DynamicWorldMap";
import { GlossaryTip } from "../components/GlossaryTip";
import { HighNScatterCanvas, buildScatterSpatialGrid, pickFromScatterGrid } from "../components/HighNScatterCanvas";
import { MapExportToolbar } from "../components/MapExportToolbar";
import { NovelTaxaSynthesisTab } from "../components/NovelTaxaSynthesisTab";
import { TriageQueueTableCard } from "../components/TriageQueueTableCard";
import { useAdaptiveSynthesis } from "../hooks/useAdaptiveSynthesis";
import { tr } from "../i18n/translations";
import type { MapBbox } from "../types/maps";
import type { LocaleCode, SandboxVoucher, TypeModalRequest } from "../types/plantmatics";
import type { CaptionMethodsBundle } from "../types/synthesis";
import { formatTriageBadge } from "../utils/formatters";
import { resolveMediaUrl } from "../utils/mediaUrl";
import { computeTaxonCovarianceEllipses, hasRealOrdination } from "../utils/morphospaceEllipses";
import { useTutorialUiAction } from "../utils/tutorialEvents";

interface TriageMapsWorkspaceProps {
  vouchers: SandboxVoucher[];
  selectedCatalog: string;
  locale: LocaleCode;
  activeGenus: string;
  activeBauplanId?: string;
  activeEvoMode?: string;
  studyExportsDir?: string;
  taxonColorOverrides?: Record<string, string>;
  onChangeTaxonColorOverrides?: (next: Record<string, string>) => void;
  onSyncCaptionBundle?: (bundle: CaptionMethodsBundle) => void;
  onSelectCatalog: (cat: string) => void;
  onInspectVoucher: (cat: string) => void;
  typeDesigRev?: number;
  onOpenTypeModal?: (req: TypeModalRequest) => void;
  onToast?: (msg: string) => void;
}

const OKABE_ITO = ["#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00", "#56B4E9"];

export function TriageMapsWorkspace(props: TriageMapsWorkspaceProps) {
  const [viewTab, setViewTab] = useState<"interactive" | "novel_synthesis" | "plate300">("interactive");
  const [localColorOverrides, setLocalColorOverrides] = useState<Record<string, string>>({});
  const [hoverCatalog, setHoverCatalog] = useState<string>("");
  const [searchQ, setSearchQ] = useState<string>("");
  const [sortBy, setSortBy] = useState<"status" | "taxon" | "catalog">("status");
  const [brushBox, setBrushBox] = useState<{ x0: number; y0: number; x1: number; y1: number } | null>(null);
  const [brushing, setBrushing] = useState(false);
  const [mapBrushBbox, setMapBrushBbox] = useState<MapBbox | null>(null);
  const [mapLayers, setMapLayers] = useState({ showEooHulls: true, showAooGrid: false, showUncertainty: false });

  const colorOverrides = props.taxonColorOverrides ?? localColorOverrides;
  const setColorOverrides = props.onChangeTaxonColorOverrides ?? setLocalColorOverrides;
  useTutorialUiAction("triage_maps", (a) => { if (a.tab === "interactive" || a.tab === "novel_synthesis" || a.tab === "plate300") setViewTab(a.tab); });

  useEffect(() => {
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey) return;
      if (e.key.toLowerCase() === "p") setViewTab((t) => (t === "interactive" ? "plate300" : "interactive"));
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  const taxa = useMemo(() => Array.from(new Set(props.vouchers.map((v) => v.species_standardized))).sort(), [props.vouchers]);
  const synth = useAdaptiveSynthesis({
    activeGenus: props.activeGenus,
    activeBauplanId: props.activeBauplanId || "auto",
    activeEvoMode: props.activeEvoMode || "bifurcating_sexual_msc",
    vouchers: props.vouchers,
    taxa,
    studyExportsDir: props.studyExportsDir,
    taxonColorOverrides: colorOverrides,
    onChangeTaxonColorOverrides: setColorOverrides,
    onSyncCaptionBundle: props.onSyncCaptionBundle,
    onToast: props.onToast,
  });

  const colorOf = (tx: string) =>
    colorOverrides[tx] || synth.figurePlan?.taxon_palette?.[tx] || OKABE_ITO[Math.max(0, taxa.indexOf(tx)) % OKABE_ITO.length];

  const useHighNCanvas = props.vouchers.length > 400;

  const { minX, maxX, minY, maxY } = useMemo(() => {
    let x0 = -3, x1 = 3, y0 = -2, y1 = 3;
    for (const v of props.vouchers) {
      if (v.PC1 < x0) x0 = v.PC1;
      if (v.PC1 > x1) x1 = v.PC1;
      if (v.PC2 < y0) y0 = v.PC2;
      if (v.PC2 > y1) y1 = v.PC2;
    }
    return { minX: x0 - 0.5, maxX: x1 + 0.5, minY: y0 - 0.5, maxY: y1 + 0.5 };
  }, [props.vouchers]);

  const sx = (v: number) => 42 + ((v - minX) / Math.max(0.1, maxX - minX)) * 316;
  const sy = (v: number) => 210 - ((v - minY) / Math.max(0.1, maxY - minY)) * 180;

  // Bidirectional brushing: intersect Morphospace box brush and DynamicWorldMap geographic bbox brush
  const brushedSet = useMemo(() => {
    let morphSet: Set<string> | null = null;
    if (brushBox) {
      const bx0 = Math.min(brushBox.x0, brushBox.x1);
      const bx1 = Math.max(brushBox.x0, brushBox.x1);
      const by0 = Math.min(brushBox.y0, brushBox.y1);
      const by1 = Math.max(brushBox.y0, brushBox.y1);
      if (bx1 - bx0 >= 8 && by1 - by0 >= 8) {
        morphSet = new Set(
          props.vouchers
            .filter((v) => {
              const px = sx(v.PC1);
              const py = sy(v.PC2);
              return px >= bx0 && px <= bx1 && py >= by0 && py <= by1;
            })
            .map((v) => v.catalogNumber),
        );
      }
    }
    let mapSet: Set<string> | null = null;
    if (mapBrushBbox) {
      const [lo0, la0, lo1, la1] = mapBrushBbox;
      mapSet = new Set(
        props.vouchers
          .filter((v) => v.decimalLongitude >= lo0 && v.decimalLongitude <= lo1 && v.decimalLatitude >= la0 && v.decimalLatitude <= la1)
          .map((v) => v.catalogNumber),
      );
    }
    if (morphSet && mapSet) return new Set(Array.from(morphSet).filter((c) => mapSet!.has(c)));
    return morphSet || mapSet;
  }, [brushBox, mapBrushBbox, props.vouchers, minX, maxX, minY, maxY]);

  const tableVouchers = useMemo(() => {
    const q = searchQ.trim().toLowerCase();
    const list = props.vouchers.filter((v) => {
      if (brushedSet && !brushedSet.has(v.catalogNumber)) return false;
      if (q) {
        const hay = `${v.catalogNumber} ${v.species_standardized} ${v.recommended_taxon} ${v.triage_status} ${v.county}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });
    if (sortBy === "status") {
      return [...list].sort((a, b) => Number(b.triage_status === "Likely_Misidentification") - Number(a.triage_status === "Likely_Misidentification"));
    }
    if (sortBy === "taxon") return [...list].sort((a, b) => a.species_standardized.localeCompare(b.species_standardized));
    return [...list].sort((a, b) => a.catalogNumber.localeCompare(b.catalogNumber));
  }, [props.vouchers, brushedSet, searchQ, sortBy]);

  const ordinationReady = useMemo(() => hasRealOrdination(props.vouchers), [props.vouchers]);
  const halos = useMemo(
    () => (ordinationReady ? computeTaxonCovarianceEllipses(taxa, props.vouchers, sx, sy, colorOf) : []),
    [ordinationReady, taxa, props.vouchers, minX, maxX, minY, maxY, colorOverrides, synth.figurePlan],
  );

  const highNPoints = useMemo(() => {
    if (!useHighNCanvas) return [];
    return props.vouchers.map((v) => ({
      catalogNumber: v.catalogNumber,
      x: sx(v.PC1),
      y: sy(v.PC2),
      color: colorOf(v.species_standardized),
      dimmed: Boolean(brushedSet && !brushedSet.has(v.catalogNumber)),
      isType: Boolean(v.is_type_specimen),
      isMisid: v.triage_status === "Likely_Misidentification",
      selected: v.catalogNumber === props.selectedCatalog,
    }));
  }, [useHighNCanvas, props.vouchers, props.selectedCatalog, brushedSet, minX, maxX, minY, maxY, colorOverrides, synth.figurePlan]);

  const highNGrid = useMemo(() => (useHighNCanvas ? buildScatterSpatialGrid(highNPoints, 14) : null), [useHighNCanvas, highNPoints]);

  const activeVoucher =
    props.vouchers.find((v) => v.catalogNumber === (hoverCatalog || props.selectedCatalog)) || tableVouchers[0] || props.vouchers[0];

  function toSvgPoint(e: React.MouseEvent<SVGSVGElement>): { x: number; y: number } {
    const rect = e.currentTarget.getBoundingClientRect();
    return {
      x: ((e.clientX - rect.left) / Math.max(1, rect.width)) * 400,
      y: ((e.clientY - rect.top) / Math.max(1, rect.height)) * 245,
    };
  }

  return (
    <div className="workspace-fluid">
      <div className="panel-card" style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 10 }}>
        <div>
          <strong style={{ fontSize: 15 }}>{tr(props.locale, "triageTitle")}</strong>
          <div className="muted" style={{ fontSize: 12 }}>
            Bidirectional brushing: drag on Morphospace or draw a box on the MapLibre world map to filter both views, GIS exports, and the triage queue.
          </div>
        </div>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          {brushedSet && (
            <button
              type="button"
              className="btn btn-warn"
              data-testid="clear-brush-btn"
              style={{ padding: "5px 10px", fontSize: 12 }}
              onClick={() => {
                setBrushBox(null);
                setMapBrushBbox(null);
              }}
            >
              <FilterX size={13} /> Clear Brush ({brushedSet.size})
            </button>
          )}
          <div className="segmented-control" role="tablist" aria-label="Triage View Mode">
            <button
              type="button"
              role="tab"
              aria-selected={viewTab === "interactive"}
              className={`segmented-btn ${viewTab === "interactive" ? "active" : ""}`}
              data-testid="tab-interactive-brushing"
              onClick={() => setViewTab("interactive")}
            >
              <Layers size={13} style={{ verticalAlign: "middle", marginRight: 5 }} /> Linked Brushing
            </button>
            <button
              type="button"
              role="tab"
              aria-selected={viewTab === "novel_synthesis"}
              className={`segmented-btn ${viewTab === "novel_synthesis" ? "active" : ""}`}
              data-testid="tab-novel-synthesis"
              onClick={() => setViewTab("novel_synthesis")}
            >
              <Sparkles size={13} style={{ verticalAlign: "middle", marginRight: 5 }} /> Novel Taxa &amp; Synthesis
            </button>
            <button
              type="button"
              role="tab"
              aria-selected={viewTab === "plate300"}
              className={`segmented-btn ${viewTab === "plate300" ? "active" : ""}`}
              data-testid="tab-300dpi-plate"
              onClick={() => setViewTab("plate300")}
            >
              <ImageIcon size={13} style={{ verticalAlign: "middle", marginRight: 5 }} /> {tr(props.locale, "plate300Dpi")}
            </button>
          </div>
        </div>
      </div>

      {viewTab === "interactive" ? (
        <>
          <div className="grid-golden">
            <div className="grid-2" style={{ gap: 14 }}>
              <section className="panel-card" data-testid="brushing-plot">
                <div className="panel-title" style={{ marginBottom: 8 }}>
                  <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                    Morphospace (MFA PC1 vs PC2)
                    <GlossaryTip termKey="efa_ect" />
                  </span>
                  <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
                    {taxa.map((tx) => (
                      <span key={tx} className="taxon-serif" style={{ fontSize: 11.5, color: colorOf(tx) }}>● {tx}</span>
                    ))}
                  </div>
                </div>
                <div className="morphospace-stage" style={{ position: "relative" }}>
                  {!ordinationReady && (
                    <div
                      data-testid="morphospace-pending-overlay"
                      style={{
                        position: "absolute",
                        inset: 12,
                        zIndex: 8,
                        display: "flex",
                        alignItems: "center",
                        justifyContent: "center",
                        textAlign: "center",
                        padding: 18,
                        borderRadius: 10,
                        background: "rgba(14, 18, 23, 0.84)",
                        border: "1px dashed var(--border-subtle)",
                        fontSize: 12.5,
                        color: "var(--text-secondary)",
                      }}
                    >
                      Run Step 04 Morphometrics &amp; MFA in Analysis Composer to compute empirical PC1/PC2 ordination and 85% covariance ellipses.
                    </div>
                  )}
                  {useHighNCanvas && ordinationReady && <HighNScatterCanvas points={highNPoints} />}
                  <svg
                    viewBox="0 0 400 245"
                    style={{ position: "relative", width: "100%", height: "100%", background: "transparent", borderRadius: 10, cursor: "crosshair", userSelect: "none" }}
                    onMouseDown={(e) => {
                      const pt = toSvgPoint(e);
                      setBrushing(true);
                      setBrushBox({ x0: pt.x, y0: pt.y, x1: pt.x, y1: pt.y });
                    }}
                    onMouseMove={(e) => {
                      const pt = toSvgPoint(e);
                      if (brushing) {
                        setBrushBox((prev) => (prev ? { ...prev, x1: pt.x, y1: pt.y } : null));
                      } else if (highNGrid) {
                        setHoverCatalog(pickFromScatterGrid(highNGrid, pt.x, pt.y, 10));
                      }
                    }}
                    onMouseUp={(e) => {
                      setBrushing(false);
                      if (highNGrid && brushBox && Math.abs(brushBox.x1 - brushBox.x0) < 6 && Math.abs(brushBox.y1 - brushBox.y0) < 6) {
                        const hit = pickFromScatterGrid(highNGrid, toSvgPoint(e).x, toSvgPoint(e).y, 10);
                        if (hit) props.onSelectCatalog(hit);
                      }
                    }}
                    onMouseLeave={() => { setBrushing(false); if (useHighNCanvas) setHoverCatalog(""); }}
                  >
                    {[60, 110, 160].map((y) => (
                      <line key={y} x1="42" y1={y} x2="365" y2={y} stroke="var(--plot-grid)" strokeDasharray="4 4" />
                    ))}
                    {[120, 200, 280].map((x) => (
                      <line key={x} x1={x} y1="22" x2={x} y2="210" stroke="var(--plot-grid)" strokeDasharray="4 4" />
                    ))}
                    {halos.map((h) => (
                      <ellipse
                        key={h.tx}
                        cx={h.cx}
                        cy={h.cy}
                        rx={h.rx}
                        ry={h.ry}
                        transform={`rotate(${h.angleDeg.toFixed(1)} ${h.cx.toFixed(1)} ${h.cy.toFixed(1)})`}
                        fill={h.color}
                        fillOpacity="0.11"
                        stroke={h.color}
                        strokeOpacity="0.45"
                        strokeDasharray="3 3"
                      />
                    ))}
                    <line x1="42" y1="210" x2="365" y2="210" stroke="var(--plot-axis)" strokeWidth="1" />
                    <line x1="42" y1="22" x2="42" y2="210" stroke="var(--plot-axis)" strokeWidth="1" />
                    <text x="175" y="236" fill="var(--plot-label)" fontSize="10" fontFamily="sans-serif">MFA PC1 (Outline + ECT + Micro)</text>
                    <text x="14" y="122" fill="var(--plot-label)" fontSize="10" fontFamily="sans-serif" transform="rotate(-90 14 122)">MFA PC2</text>
                    {brushBox && (
                      <rect
                        x={Math.min(brushBox.x0, brushBox.x1)}
                        y={Math.min(brushBox.y0, brushBox.y1)}
                        width={Math.abs(brushBox.x1 - brushBox.x0)}
                        height={Math.abs(brushBox.y1 - brushBox.y0)}
                        fill="rgba(56, 178, 126, 0.14)"
                        stroke="var(--accent-botanical)"
                        strokeWidth="1.4"
                        strokeDasharray="4 3"
                      />
                    )}
                    {!useHighNCanvas && ordinationReady && props.vouchers.map((v) => {
                      const sel = v.catalogNumber === props.selectedCatalog;
                      const dimmed = Boolean(brushedSet && !brushedSet.has(v.catalogNumber));
                      const col = colorOf(v.species_standardized);
                      const cx = sx(v.PC1);
                      const cy = sy(v.PC2);
                      return (
                        <g
                          key={v.catalogNumber}
                          data-testid={`plot-pt-${v.catalogNumber}`}
                          style={{ cursor: "pointer", opacity: dimmed ? 0.22 : 1 }}
                          onMouseEnter={() => setHoverCatalog(v.catalogNumber)}
                          onMouseLeave={() => setHoverCatalog("")}
                          onClick={(ev) => { ev.stopPropagation(); props.onSelectCatalog(v.catalogNumber); }}
                        >
                          {sel && <circle cx={cx} cy={cy} r="11" fill="none" stroke="var(--text-primary)" strokeWidth="2" />}
                          {v.is_type_specimen && <circle cx={cx} cy={cy} r="8.5" fill="none" stroke="#D8A95B" strokeWidth="2" />}
                          <circle cx={cx} cy={cy} r="5.5" fill={v.triage_status === "Likely_Misidentification" ? "#D55E00" : "none"} stroke={col} strokeWidth="2.2" />
                        </g>
                      );
                    })}
                  </svg>
                </div>
              </section>

              <section className="panel-card" data-testid="brushing-map">
                <div className="panel-title" style={{ marginBottom: 6 }}>
                  <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                    <MapIcon size={14} color="var(--accent-botanical)" /> Dynamic World Range Map (MapLibre GL)
                  </span>
                </div>
                <DynamicWorldMap
                  vouchers={props.vouchers}
                  colorOf={colorOf}
                  selectedCatalog={props.selectedCatalog}
                  brushedSet={brushedSet}
                  activeBbox={mapBrushBbox}
                  height="clamp(255px, 34vh, 520px)"
                  allowBboxDraw
                  showEooHullsDefault
                  testId="offline-vector-basemap"
                  onHoverCatalog={setHoverCatalog}
                  onSelectCatalog={props.onSelectCatalog}
                  onBboxChange={setMapBrushBbox}
                  onLayerStateChange={setMapLayers}
                />
                <MapExportToolbar
                  vouchers={tableVouchers}
                  activeGenus={props.activeGenus}
                  studyExportsDir={props.studyExportsDir}
                  includeEooHulls={mapLayers.showEooHulls}
                  includeAooGrid={mapLayers.showAooGrid}
                  onToast={props.onToast}
                />
              </section>
            </div>

            {activeVoucher && (
              <aside className="panel-card" data-testid="triage-specimen-preview" style={{ display: "flex", flexDirection: "column", gap: 10 }}>
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
                  <span className="muted" style={{ fontSize: 11, fontWeight: 700, textTransform: "uppercase" }}>
                    {hoverCatalog ? "Hover Preview" : "Selected Specimen"}
                  </span>
                  <span className={`status-badge ${formatTriageBadge(activeVoucher.triage_status).tone}`}>
                    {formatTriageBadge(activeVoucher.triage_status).symbol} {formatTriageBadge(activeVoucher.triage_status).label}
                  </span>
                </div>
                <div className="triage-preview-img-box">
                  <img src={resolveMediaUrl(activeVoucher.thumb_image_uri || activeVoucher.sheet_image_uri)} alt={activeVoucher.catalogNumber} loading="lazy" decoding="async" style={{ height: "100%", maxWidth: "100%", objectFit: "contain" }} />
                </div>
                <div>
                  <div className="taxon-serif" style={{ fontSize: 16, fontWeight: 600 }}>{activeVoucher.species_standardized}</div>
                  <div className="muted" style={{ fontSize: 12 }}>
                    {activeVoucher.catalogNumber} • {activeVoucher.institutionCode} • {activeVoucher.county || activeVoucher.stateProvince}
                  </div>
                </div>
                <button
                  type="button"
                  className="btn btn-primary"
                  style={{ marginTop: "auto" }}
                  onClick={() => props.onInspectVoucher(activeVoucher.catalogNumber)}
                >
                  <Microscope size={14} /> Open on Specimen Bench
                </button>
              </aside>
            )}
          </div>

          <TriageQueueTableCard
            tableVouchers={tableVouchers}
            totalCount={props.vouchers.length}
            selectedCatalog={props.selectedCatalog}
            searchQ={searchQ}
            sortBy={sortBy}
            onChangeSearch={setSearchQ}
            onChangeSort={setSortBy}
            onHoverCatalog={setHoverCatalog}
            onSelectCatalog={props.onSelectCatalog}
            onInspectVoucher={props.onInspectVoucher}
          />
        </>
      ) : viewTab === "novel_synthesis" ? (
        <NovelTaxaSynthesisTab
          locale={props.locale}
          evalResult={synth.evalResult}
          evolutionaryModes={synth.evolutionaryModes}
          selectedEvoMode={synth.selectedEvoMode}
          busy={synth.busy}
          onChangeEvoMode={synth.setSelectedEvoMode}
          onReevaluate={() => void synth.runEvaluate()}
          onOpenPlateCustomizer={() => setViewTab("plate300")}
          onInspectVoucher={props.onInspectVoucher}
          typeDesigRev={props.typeDesigRev}
          onOpenTypeModal={props.onOpenTypeModal}
        />
      ) : (
        <AdaptivePlateCustomizerTab
          locale={props.locale}
          manifest={synth.evalResult?.manifest ?? null}
          figurePlan={synth.figurePlan}
          captionBundle={synth.captionBundle}
          entities={synth.evalResult?.entities ?? []}
          diagnosticCharacters={synth.evalResult?.diagnostic_characters ?? []}
          studyPlates={synth.studyPlates}
          vouchers={props.vouchers}
          journalPresets={synth.journalPresets}
          basePalettes={synth.basePalettes}
          selectedPresetId={synth.selectedPresetId}
          selectedPaletteId={synth.selectedPaletteId}
          enabledSlots={synth.enabledSlots}
          taxonColorOverrides={colorOverrides}
          busy={synth.busy}
          lastExportSummary={synth.lastExportSummary}
          onChangePreset={synth.handleChangePreset}
          onChangePalette={synth.handleChangePalette}
          onToggleSlot={synth.handleToggleSlot}
          onChangeTaxonColor={synth.handleChangeTaxonColor}
          onResetTaxonColors={synth.handleResetTaxonColors}
          onExportFormat={(fmt) => void synth.handleExportFormat(fmt)}
          onExportPlotData={() => void synth.handleExportPlotData()}
          onCopyCaption={(txt) => {
            if (typeof navigator !== "undefined" && navigator.clipboard) void navigator.clipboard.writeText(txt);
            props.onToast?.("Copied adaptive figure text to clipboard.");
          }}
        />
      )}
    </div>
  );
}
