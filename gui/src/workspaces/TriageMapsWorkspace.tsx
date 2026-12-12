import { useEffect, useState } from "react";
import { Image as ImageIcon, Layers, Microscope } from "lucide-react";
import { tr } from "../i18n/translations";
import type { EvidencePill, LocaleCode, SandboxVoucher } from "../types/plantmatics";
import { formatTriageBadge } from "../utils/formatters";

interface TriageMapsWorkspaceProps {
  vouchers: SandboxVoucher[];
  selectedCatalog: string;
  locale: LocaleCode;
  activeGenus: string;
  onSelectCatalog: (cat: string) => void;
  onInspectVoucher: (cat: string) => void;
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

  useEffect(() => {
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey) return;
      if (e.key.toLowerCase() === "p") setViewTab((t) => (t === "interactive" ? "plate300" : "interactive"));
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  const taxa = Array.from(new Set(props.vouchers.map((v) => v.species_standardized))).sort();
  const colorOf = (tx: string) => OKABE_ITO[Math.max(0, taxa.indexOf(tx)) % OKABE_ITO.length];

  const pc1Vals = props.vouchers.map((v) => v.PC1);
  const pc2Vals = props.vouchers.map((v) => v.PC2);
  const minX = Math.min(...pc1Vals, -3) - 0.5;
  const maxX = Math.max(...pc1Vals, 3) + 0.5;
  const minY = Math.min(...pc2Vals, -2) - 0.5;
  const maxY = Math.max(...pc2Vals, 3) + 0.5;

  const latVals = props.vouchers.map((v) => v.decimalLatitude);
  const lonVals = props.vouchers.map((v) => v.decimalLongitude);
  const minLon = Math.min(...lonVals, -88) - 1;
  const maxLon = Math.max(...lonVals, -76) + 1;
  const minLat = Math.min(...latVals, 32) - 1;
  const maxLat = Math.max(...latVals, 41) + 1;

  const sx = (v: number) => 42 + ((v - minX) / Math.max(0.1, maxX - minX)) * 316;
  const sy = (v: number) => 210 - ((v - minY) / Math.max(0.1, maxY - minY)) * 180;
  const mx = (v: number) => 42 + ((v - minLon) / Math.max(0.1, maxLon - minLon)) * 316;
  const my = (v: number) => 210 - ((v - minLat) / Math.max(0.1, maxLat - minLat)) * 180;

  // Compute species centroid halos for Attractive Bias & Visual Grouping
  const halos = taxa.map((tx) => {
    const pts = props.vouchers.filter((v) => v.species_standardized === tx && v.triage_status !== "Likely_Misidentification");
    const cx = pts.length ? pts.reduce((a, p) => a + sx(p.PC1), 0) / pts.length : 200;
    const cy = pts.length ? pts.reduce((a, p) => a + sy(p.PC2), 0) / pts.length : 120;
    return { tx, cx, cy, color: colorOf(tx) };
  });

  const activeVoucher =
    props.vouchers.find((v) => v.catalogNumber === (hoverCatalog || props.selectedCatalog)) || props.vouchers[0];

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 16, maxWidth: 1380, margin: "0 auto" }}>
      <div className="panel-card" style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 10 }}>
        <div>
          <strong style={{ fontSize: 15 }}>{tr(props.locale, "triageTitle")}</strong>
          <div className="muted" style={{ fontSize: 12 }}>
            Hover or click any point to preview its real herbarium sheet across morphospace, map, and queue.
          </div>
        </div>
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

      {viewTab === "interactive" ? (
        <>
          <div className="grid-golden">
            <div className="grid-2" style={{ gap: 14 }}>
              <section className="panel-card" data-testid="brushing-plot">
                <div className="panel-title" style={{ marginBottom: 8 }}>
                  <span>Morphospace (MFA PC1 vs PC2)</span>
                  <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
                    {taxa.map((tx) => (
                      <span key={tx} className="taxon-serif" style={{ fontSize: 11.5, color: colorOf(tx) }}>● {tx}</span>
                    ))}
                  </div>
                </div>
                <svg viewBox="0 0 400 245" style={{ width: "100%", height: 245, background: "var(--bg-canvas)", borderRadius: 10 }}>
                  {[60, 110, 160].map((y) => (
                    <line key={y} x1="42" y1={y} x2="365" y2={y} stroke="rgba(255,255,255,0.06)" strokeDasharray="4 4" />
                  ))}
                  {[120, 200, 280].map((x) => (
                    <line key={x} x1={x} y1="22" x2={x} y2="210" stroke="rgba(255,255,255,0.06)" strokeDasharray="4 4" />
                  ))}
                  {halos.map((h) => (
                    <ellipse key={h.tx} cx={h.cx} cy={h.cy} rx="42" ry="26" fill={h.color} fillOpacity="0.11" stroke={h.color} strokeOpacity="0.35" strokeDasharray="3 3" />
                  ))}
                  <line x1="42" y1="210" x2="365" y2="210" stroke="#4D5966" strokeWidth="1" />
                  <line x1="42" y1="22" x2="42" y2="210" stroke="#4D5966" strokeWidth="1" />
                  <text x="195" y="236" fill="#93A1B0" fontSize="10" fontFamily="sans-serif">MFA PC1 (Outline + ECT + Micro)</text>
                  <text x="14" y="122" fill="#93A1B0" fontSize="10" fontFamily="sans-serif" transform="rotate(-90 14 122)">MFA PC2</text>
                  {props.vouchers.map((v) => {
                    const sel = v.catalogNumber === props.selectedCatalog;
                    const col = colorOf(v.species_standardized);
                    const cx = sx(v.PC1);
                    const cy = sy(v.PC2);
                    return (
                      <g
                        key={v.catalogNumber}
                        data-testid={`plot-pt-${v.catalogNumber}`}
                        style={{ cursor: "pointer" }}
                        onMouseEnter={() => setHoverCatalog(v.catalogNumber)}
                        onMouseLeave={() => setHoverCatalog("")}
                        onClick={() => props.onSelectCatalog(v.catalogNumber)}
                      >
                        {sel && <circle cx={cx} cy={cy} r="11" fill="none" stroke="#F0F4F8" strokeWidth="2" />}
                        {v.is_type_specimen && <circle cx={cx} cy={cy} r="8.5" fill="none" stroke="#D8A95B" strokeWidth="2" />}
                        <circle cx={cx} cy={cy} r="5.5" fill={v.triage_status === "Likely_Misidentification" ? "#D55E00" : "none"} stroke={col} strokeWidth="2.2" />
                      </g>
                    );
                  })}
                </svg>
              </section>

              <section className="panel-card" data-testid="brushing-map">
                <div className="panel-title" style={{ marginBottom: 8 }}>
                  <span>Equal-Area Geographic Range</span>
                  <span className="muted" style={{ fontSize: 11.5, fontWeight: 500 }}>Auto-CRS Projection</span>
                </div>
                <svg viewBox="0 0 400 245" style={{ width: "100%", height: 245, background: "var(--bg-canvas)", borderRadius: 10 }}>
                  <rect x="42" y="22" width="322" height="188" fill="rgba(86,180,233,0.04)" stroke="rgba(255,255,255,0.09)" strokeWidth="1" rx="6" />
                  <text x="165" y="236" fill="#93A1B0" fontSize="10" fontFamily="sans-serif">Longitude (Equal-Area Frame)</text>
                  <text x="14" y="122" fill="#93A1B0" fontSize="10" fontFamily="sans-serif" transform="rotate(-90 14 122)">Latitude</text>
                  {props.vouchers.map((v) => {
                    const sel = v.catalogNumber === props.selectedCatalog;
                    const col = colorOf(v.species_standardized);
                    const cx = mx(v.decimalLongitude);
                    const cy = my(v.decimalLatitude);
                    return (
                      <g
                        key={v.catalogNumber}
                        style={{ cursor: "pointer" }}
                        onMouseEnter={() => setHoverCatalog(v.catalogNumber)}
                        onMouseLeave={() => setHoverCatalog("")}
                        onClick={() => props.onSelectCatalog(v.catalogNumber)}
                      >
                        {sel && <circle cx={cx} cy={cy} r="11" fill="none" stroke="#F0F4F8" strokeWidth="2" />}
                        <circle cx={cx} cy={cy} r="5.5" fill={sel ? col : "none"} stroke={col} strokeWidth="2.2" />
                      </g>
                    );
                  })}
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
            <div className="panel-title">
              <span>Integrative Triage Queue ({props.vouchers.length} Physical Vouchers)</span>
              <span className="muted" style={{ fontSize: 12, fontWeight: 400 }}>Shape & color redundant stream summary</span>
            </div>
            <div style={{ overflowX: "auto" }}>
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
                  {props.vouchers.map((v) => {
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
        <section className="reading-sheet" data-testid="publication-plate-300dpi">
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 14 }}>
            <div>
              <h2 style={{ margin: 0, fontFamily: "var(--font-serif)" }}>
                Figure 7A. Integrative Taxonomic Synthesis Plate (<span className="taxon-serif">{props.activeGenus}</span>)
              </h2>
              <div style={{ fontSize: 12, color: "var(--reading-muted)" }}>
                300-DPI PNG Manuscript Specification • Okabe-Ito Palette • ICN Italics • Double-Ringed Type Symbols
              </div>
            </div>
            <span className="mono-num" style={{ fontSize: 11.5, border: "1px solid var(--reading-border)", padding: "4px 10px", borderRadius: 8 }}>
              300 DPI • RGB PNG
            </span>
          </div>
          <svg viewBox="0 0 820 300" style={{ width: "100%", maxHeight: 360, background: "#FFFFFF", border: "1px solid #D4CEC2", borderRadius: 8 }}>
            <text x="20" y="24" fontSize="13" fontWeight="700" fill="#1B2025">A. Multivariate Morphospace (EFA + ECT + Micro MFA)</text>
            <text x="430" y="24" fontSize="13" fontWeight="700" fill="#1B2025">B. Equal-Area Geographic Distribution</text>
            <rect x="20" y="36" width="370" height="238" fill="#FAF9F6" stroke="#222" strokeWidth="1" />
            <rect x="430" y="36" width="370" height="238" fill="#FAF9F6" stroke="#222" strokeWidth="1" />
            {props.vouchers.map((v) => {
              const col = colorOf(v.species_standardized);
              return (
                <g key={v.catalogNumber}>
                  <circle cx={20 + ((v.PC1 - minX) / Math.max(0.1, maxX - minX)) * 340 + 15} cy={260 - ((v.PC2 - minY) / Math.max(0.1, maxY - minY)) * 205} r="5" fill="none" stroke={col} strokeWidth="2" />
                  <circle cx={430 + ((v.decimalLongitude - minLon) / Math.max(0.1, maxLon - minLon)) * 340 + 15} cy={260 - ((v.decimalLatitude - minLat) / Math.max(0.1, maxLat - minLat)) * 205} r="5" fill="none" stroke={col} strokeWidth="2" />
                </g>
              );
            })}
          </svg>
        </section>
      )}
    </div>
  );
}
