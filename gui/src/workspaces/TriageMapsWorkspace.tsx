import { useEffect, useMemo, useState } from "react";
import { FilterX, Image as ImageIcon, Layers, Map as MapIcon, Microscope, RotateCcw, Search, ZoomIn, ZoomOut } from "lucide-react";
import { GlossaryTip } from "../components/GlossaryTip";
import { TriagePlatePreview } from "../components/TriagePlatePreview";
import { tr } from "../i18n/translations";
import type { EvidencePill, LocaleCode, SandboxVoucher } from "../types/plantmatics";
import { formatTriageBadge } from "../utils/formatters";
import {
  APPALACHIAN_PIEDMONT_ECOREGIONS,
  computeScaleBarKm,
  EASTERN_NA_BORDERS,
  OFFLINE_COASTLINES,
} from "../utils/offlineBasemap";

interface TriageMapsWorkspaceProps {
  vouchers: SandboxVoucher[];
  selectedCatalog: string;
  locale: LocaleCode;
  activeGenus: string;
  onSelectCatalog: (cat: string) => void;
  onInspectVoucher: (cat: string) => void;
  onToast?: (msg: string) => void;
}

const OKABE_ITO = ["#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00", "#56B4E9"];

function streamGlyph(status: EvidencePill["status"]): string {
  if (status === "pass") return "✓";
  if (status === "conflict") return "▲";
  if (status === "caution") return "◆";
  if (status === "info") return "●";
  return "○";
}

export function TriageMapsWorkspace(props: TriageMapsWorkspaceProps) {
  const [viewTab, setViewTab] = useState<"interactive" | "plate300">("interactive");
  const [hoverCatalog, setHoverCatalog] = useState<string>("");
  const [showEcoregions, setShowEcoregions] = useState<boolean>(true);
  const [mapZoom, setMapZoom] = useState<number>(1);
  const [searchQ, setSearchQ] = useState<string>("");
  const [sortBy, setSortBy] = useState<"status" | "taxon" | "catalog">("status");
  const [brushBox, setBrushBox] = useState<{ x0: number; y0: number; x1: number; y1: number } | null>(null);
  const [brushing, setBrushing] = useState(false);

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
  const colorOf = (tx: string) => OKABE_ITO[Math.max(0, taxa.indexOf(tx)) % OKABE_ITO.length];

  const pc1Vals = props.vouchers.map((v) => v.PC1);
  const pc2Vals = props.vouchers.map((v) => v.PC2);
  const minX = Math.min(...pc1Vals, -3) - 0.5;
  const maxX = Math.max(...pc1Vals, 3) + 0.5;
  const minY = Math.min(...pc2Vals, -2) - 0.5;
  const maxY = Math.max(...pc2Vals, 3) + 0.5;

  const latVals = props.vouchers.map((v) => v.decimalLatitude);
  const lonVals = props.vouchers.map((v) => v.decimalLongitude);
  const rawMinLon = Math.min(...lonVals, -88) - 2.2;
  const rawMaxLon = Math.max(...lonVals, -75) + 2.2;
  const rawMinLat = Math.min(...latVals, 32) - 1.8;
  const rawMaxLat = Math.max(...latVals, 41) + 1.8;
  const midLon = (rawMinLon + rawMaxLon) / 2;
  const midLat = (rawMinLat + rawMaxLat) / 2;
  const halfLon = (rawMaxLon - rawMinLon) / (2 * mapZoom);
  const halfLat = (rawMaxLat - rawMinLat) / (2 * mapZoom);
  const minLon = midLon - halfLon;
  const maxLon = midLon + halfLon;
  const minLat = midLat - halfLat;
  const maxLat = midLat + halfLat;

  const sx = (v: number) => 42 + ((v - minX) / Math.max(0.1, maxX - minX)) * 316;
  const sy = (v: number) => 210 - ((v - minY) / Math.max(0.1, maxY - minY)) * 180;
  const mx = (v: number) => 42 + ((v - minLon) / Math.max(0.1, maxLon - minLon)) * 316;
  const my = (v: number) => 210 - ((v - minLat) / Math.max(0.1, maxLat - minLat)) * 180;
  const toSvgPoly = (ring: Array<[number, number]>) => ring.map(([lo, la]) => `${mx(lo).toFixed(1)},${my(la).toFixed(1)}`).join(" ");

  const scaleBar = computeScaleBarKm(minLon, maxLon, midLat);

  const brushedSet = useMemo(() => {
    if (!brushBox) return null;
    const bx0 = Math.min(brushBox.x0, brushBox.x1);
    const bx1 = Math.max(brushBox.x0, brushBox.x1);
    const by0 = Math.min(brushBox.y0, brushBox.y1);
    const by1 = Math.max(brushBox.y0, brushBox.y1);
    if (bx1 - bx0 < 8 || by1 - by0 < 8) return null;
    return new Set(
      props.vouchers
        .filter((v) => {
          const px = sx(v.PC1);
          const py = sy(v.PC2);
          return px >= bx0 && px <= bx1 && py >= by0 && py <= by1;
        })
        .map((v) => v.catalogNumber),
    );
  }, [brushBox, props.vouchers, minX, maxX, minY, maxY]);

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

  const halos = taxa.map((tx) => {
    const pts = props.vouchers.filter((v) => v.species_standardized === tx && v.triage_status !== "Likely_Misidentification");
    const cx = pts.length ? pts.reduce((a, p) => a + sx(p.PC1), 0) / pts.length : 200;
    const cy = pts.length ? pts.reduce((a, p) => a + sy(p.PC2), 0) / pts.length : 120;
    return { tx, cx, cy, color: colorOf(tx) };
  });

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
    <div style={{ display: "flex", flexDirection: "column", gap: 16, maxWidth: 1380, margin: "0 auto" }}>
      <div className="panel-card" style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 10 }}>
        <div>
          <strong style={{ fontSize: 15 }}>{tr(props.locale, "triageTitle")}</strong>
          <div className="muted" style={{ fontSize: 12 }}>
            Drag a selection box on Morphospace to filter the offline vector range map and triage queue simultaneously.
          </div>
        </div>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          {brushedSet && (
            <button type="button" className="btn btn-warn" data-testid="clear-brush-btn" style={{ padding: "5px 10px", fontSize: 12 }} onClick={() => setBrushBox(null)}>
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
                <svg
                  viewBox="0 0 400 245"
                  style={{ width: "100%", height: 245, background: "var(--bg-canvas)", borderRadius: 10, cursor: "crosshair", userSelect: "none" }}
                  onMouseDown={(e) => {
                    const pt = toSvgPoint(e);
                    setBrushing(true);
                    setBrushBox({ x0: pt.x, y0: pt.y, x1: pt.x, y1: pt.y });
                  }}
                  onMouseMove={(e) => {
                    if (!brushing) return;
                    const pt = toSvgPoint(e);
                    setBrushBox((prev) => (prev ? { ...prev, x1: pt.x, y1: pt.y } : null));
                  }}
                  onMouseUp={() => setBrushing(false)}
                  onMouseLeave={() => setBrushing(false)}
                >
                  {[60, 110, 160].map((y) => (
                    <line key={y} x1="42" y1={y} x2="365" y2={y} stroke="var(--plot-grid)" strokeDasharray="4 4" />
                  ))}
                  {[120, 200, 280].map((x) => (
                    <line key={x} x1={x} y1="22" x2={x} y2="210" stroke="var(--plot-grid)" strokeDasharray="4 4" />
                  ))}
                  {halos.map((h) => (
                    <ellipse key={h.tx} cx={h.cx} cy={h.cy} rx="42" ry="26" fill={h.color} fillOpacity="0.11" stroke={h.color} strokeOpacity="0.35" strokeDasharray="3 3" />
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
                  {props.vouchers.map((v) => {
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
              </section>

              <section className="panel-card" data-testid="brushing-map">
                <div className="panel-title" style={{ marginBottom: 8 }}>
                  <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                    <MapIcon size={14} color="var(--accent-botanical)" /> Equal-Area Vector Range
                  </span>
                  <div style={{ display: "flex", alignItems: "center", gap: 4 }}>
                    <button
                      type="button"
                      className={`chip ${showEcoregions ? "active" : ""}`}
                      data-testid="map-ecoregion-toggle"
                      style={{ fontSize: 10.5, padding: "2px 8px" }}
                      onClick={() => setShowEcoregions((v) => !v)}
                    >
                      Ecoregions
                    </button>
                    <button type="button" className="icon-btn" style={{ width: 24, height: 24 }} aria-label="Zoom out map" onClick={() => setMapZoom((z) => Math.max(0.7, Number((z - 0.3).toFixed(2))))}><ZoomOut size={12} /></button>
                    <button type="button" className="icon-btn" style={{ width: 24, height: 24 }} aria-label="Zoom in map" onClick={() => setMapZoom((z) => Math.min(3.5, Number((z + 0.35).toFixed(2))))}><ZoomIn size={12} /></button>
                    <button type="button" className="icon-btn" style={{ width: 24, height: 24 }} aria-label="Reset map" onClick={() => setMapZoom(1)}><RotateCcw size={11} /></button>
                  </div>
                </div>
                <svg viewBox="0 0 400 245" data-testid="offline-vector-basemap" style={{ width: "100%", height: 245, background: "var(--bg-canvas)", borderRadius: 10 }}>
                  <defs>
                    <clipPath id="map-frame-clip">
                      <rect x="42" y="22" width="322" height="188" rx="6" />
                    </clipPath>
                  </defs>
                  <rect x="42" y="22" width="322" height="188" fill="var(--plot-frame-bg)" stroke="var(--plot-axis)" strokeOpacity="0.45" strokeWidth="1" rx="6" />
                  <g clipPath="url(#map-frame-clip)">
                    {OFFLINE_COASTLINES.map((ring, idx) => (
                      <polygon key={`coast-${idx}`} points={toSvgPoly(ring)} fill="rgba(127, 140, 153, 0.14)" stroke="var(--plot-axis)" strokeWidth="1.1" />
                    ))}
                    {showEcoregions && APPALACHIAN_PIEDMONT_ECOREGIONS.map((eco) => (
                      <polygon key={eco.name} points={toSvgPoly(eco.ring)} fill={eco.color} stroke="none" />
                    ))}
                    {EASTERN_NA_BORDERS.map((line, idx) => (
                      <polyline key={`bdr-${idx}`} points={toSvgPoly(line)} fill="none" stroke="var(--plot-grid)" strokeWidth="1" strokeDasharray="3 2" />
                    ))}
                    {props.vouchers.map((v) => {
                      const sel = v.catalogNumber === props.selectedCatalog;
                      const dimmed = Boolean(brushedSet && !brushedSet.has(v.catalogNumber));
                      const col = colorOf(v.species_standardized);
                      const cx = mx(v.decimalLongitude);
                      const cy = my(v.decimalLatitude);
                      return (
                        <g
                          key={v.catalogNumber}
                          style={{ cursor: "pointer", opacity: dimmed ? 0.22 : 1 }}
                          onMouseEnter={() => setHoverCatalog(v.catalogNumber)}
                          onMouseLeave={() => setHoverCatalog("")}
                          onClick={() => props.onSelectCatalog(v.catalogNumber)}
                        >
                          {sel && <circle cx={cx} cy={cy} r="10.5" fill="none" stroke="var(--text-primary)" strokeWidth="2" />}
                          {v.is_type_specimen && <circle cx={cx} cy={cy} r="8" fill="none" stroke="#D8A95B" strokeWidth="1.8" />}
                          <circle cx={cx} cy={cy} r="5.2" fill={sel ? col : "none"} stroke={col} strokeWidth="2.2" />
                        </g>
                      );
                    })}
                  </g>
                  {/* Metric scale bar */}
                  <g transform="translate(52, 196)">
                    <line x1="0" y1="0" x2={scaleBar.widthFraction * 260} y2="0" stroke="var(--plot-label)" strokeWidth="2" />
                    <text x="0" y="-4" fill="var(--plot-label)" fontSize="9.5" fontFamily="monospace">{scaleBar.km} km (Offline Vector)</text>
                  </g>
                  <text x="152" y="236" fill="var(--plot-label)" fontSize="10" fontFamily="sans-serif">Longitude (Equal-Area Frame)</text>
                  <text x="14" y="122" fill="var(--plot-label)" fontSize="10" fontFamily="sans-serif" transform="rotate(-90 14 122)">Latitude</text>
                </svg>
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
                <div style={{ height: 158, borderRadius: 10, overflow: "hidden", background: "#0B0D10", display: "flex", alignItems: "center", justifyContent: "center" }}>
                  <img src={activeVoucher.sheet_image_uri} alt={activeVoucher.catalogNumber} style={{ height: "100%", objectFit: "contain" }} />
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

          <section className="panel-card">
            <div className="panel-title" style={{ flexWrap: "wrap" }}>
              <span>Integrative Triage Queue ({tableVouchers.length} of {props.vouchers.length} Vouchers)</span>
              <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
                <div style={{ position: "relative" }}>
                  <Search size={13} color="var(--text-muted)" style={{ position: "absolute", left: 9, top: 8 }} />
                  <input
                    className="input-ctrl"
                    data-testid="triage-search-input"
                    style={{ padding: "5px 9px 5px 28px", fontSize: 12, width: 210 }}
                    placeholder="Filter catalog, taxon, county..."
                    value={searchQ}
                    onChange={(e) => setSearchQ(e.target.value)}
                  />
                </div>
                <select
                  className="select-ctrl"
                  aria-label="Sort triage table"
                  style={{ padding: "5px 8px", fontSize: 12 }}
                  value={sortBy}
                  onChange={(e) => setSortBy(e.target.value as typeof sortBy)}
                >
                  <option value="status">Sort: MisID First</option>
                  <option value="taxon">Sort: Taxon A to Z</option>
                  <option value="catalog">Sort: Catalog #</option>
                </select>
              </div>
            </div>
            <div style={{ overflowX: "auto", maxHeight: 360, overflowY: "auto" }}>
              <table className="data-table" data-testid="triage-queue-table">
                <thead>
                  <tr>
                    <th>Voucher</th>
                    <th>Current Taxon</th>
                    <th>Recommended</th>
                    <th>Status</th>
                    <th>5-Stream Evidence</th>
                    <th>Action</th>
                  </tr>
                </thead>
                <tbody>
                  {tableVouchers.slice(0, 200).map((v) => {
                    const badge = formatTriageBadge(v.triage_status);
                    return (
                      <tr
                        key={v.catalogNumber}
                        className={v.catalogNumber === props.selectedCatalog ? "selected-row" : ""}
                        onMouseEnter={() => setHoverCatalog(v.catalogNumber)}
                        onMouseLeave={() => setHoverCatalog("")}
                        onClick={() => props.onSelectCatalog(v.catalogNumber)}
                        style={{ cursor: "pointer" }}
                      >
                        <td className="mono-num">{v.catalogNumber}</td>
                        <td className="taxon-serif">{v.species_standardized}</td>
                        <td className="taxon-serif">{v.recommended_taxon}</td>
                        <td>
                          <span className={`status-badge ${badge.tone}`}>
                            <span>{badge.symbol}</span> {badge.label}
                          </span>
                        </td>
                        <td>
                          <span style={{ display: "inline-flex", gap: 5 }}>
                            {v.pills.map((p) => (
                              <span
                                key={p.stream}
                                title={`${p.stream}: ${p.status}`}
                                style={{
                                  display: "inline-flex",
                                  alignItems: "center",
                                  justifyContent: "center",
                                  width: 19,
                                  height: 19,
                                  borderRadius: 6,
                                  fontSize: 10,
                                  fontWeight: 700,
                                  border: `1px solid ${p.color}`,
                                  color: p.color,
                                }}
                              >
                                {streamGlyph(p.status)}
                              </span>
                            ))}
                          </span>
                        </td>
                        <td>
                          <button
                            type="button"
                            className="btn btn-ghost"
                            onClick={(e) => {
                              e.stopPropagation();
                              props.onInspectVoucher(v.catalogNumber);
                            }}
                          >
                            <Microscope size={13} /> Inspect
                          </button>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          </section>
        </>
      ) : (
        <TriagePlatePreview
          activeGenus={props.activeGenus}
          vouchers={props.vouchers}
          minX={minX}
          maxX={maxX}
          minY={minY}
          maxY={maxY}
          minLon={minLon}
          maxLon={maxLon}
          minLat={minLat}
          maxLat={maxLat}
          colorOf={colorOf}
          onToast={props.onToast}
        />
      )}
    </div>
  );
}
