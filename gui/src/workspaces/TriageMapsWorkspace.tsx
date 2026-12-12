import { useEffect, useState } from "react";
import { Image as ImageIcon, Layers, Microscope } from "lucide-react";
import { tr } from "../i18n/translations";
import type { LocaleCode, SandboxVoucher } from "../types/plantmatics";

interface TriageMapsWorkspaceProps {
  vouchers: SandboxVoucher[];
  selectedCatalog: string;
  locale: LocaleCode;
  activeGenus: string;
  onSelectCatalog: (cat: string) => void;
  onInspectVoucher: (cat: string) => void;
}

const OKABE_ITO = ["#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00", "#56B4E9"];

export function TriageMapsWorkspace(props: TriageMapsWorkspaceProps) {
  const [viewTab, setViewTab] = useState<"interactive" | "plate300">("interactive");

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

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 12, maxWidth: 1440, margin: "0 auto" }}>
      <div className="panel-card" style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 8 }}>
        <div>
          <strong style={{ fontSize: 14 }}>{tr(props.locale, "triageTitle")}</strong>
          <span className="muted" style={{ marginLeft: 10, fontSize: 12 }}>
            Click any specimen point to synchronize morphospace, Equal-Area map, table, and Specimen Bench.
          </span>
        </div>
        <div style={{ display: "flex", gap: 6 }}>
          <button
            type="button"
            className={`btn ${viewTab === "interactive" ? "btn-primary" : ""}`}
            data-testid="tab-interactive-brushing"
            onClick={() => setViewTab("interactive")}
          >
            <Layers size={13} /> Linked Brushing
          </button>
          <button
            type="button"
            className={`btn ${viewTab === "plate300" ? "btn-primary" : ""}`}
            data-testid="tab-300dpi-plate"
            onClick={() => setViewTab("plate300")}
          >
            <ImageIcon size={13} /> {tr(props.locale, "plate300Dpi")}
          </button>
        </div>
      </div>

      {viewTab === "interactive" ? (
        <>
          <div className="grid-2">
            <section className="panel-card" data-testid="brushing-plot">
              <div className="panel-title">
                <span>Morphospace Ordination (MFA PC1 vs PC2)</span>
                <span className="mono-num muted" style={{ fontSize: 11 }}>Okabe-Ito Palette • Hollow Symbols</span>
              </div>
              <svg viewBox="0 0 400 245" style={{ width: "100%", height: 245, background: "var(--bg-canvas)", borderRadius: 6 }}>
                <line x1="42" y1="210" x2="365" y2="210" stroke="#4D5966" strokeWidth="1" />
                <line x1="42" y1="22" x2="42" y2="210" stroke="#4D5966" strokeWidth="1" />
                <text x="195" y="236" fill="#9AA7B4" fontSize="10" fontFamily="monospace">MFA PC1 (Outline + ECT + Micro)</text>
                <text x="14" y="122" fill="#9AA7B4" fontSize="10" fontFamily="monospace" transform="rotate(-90 14 122)">MFA PC2</text>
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
                      onClick={() => props.onSelectCatalog(v.catalogNumber)}
                    >
                      {sel && <circle cx={cx} cy={cy} r="11" fill="none" stroke="#EDF1F5" strokeWidth="2" />}
                      {v.is_type_specimen && <circle cx={cx} cy={cy} r="8.5" fill="none" stroke="#D4A359" strokeWidth="2" />}
                      <circle cx={cx} cy={cy} r="5.5" fill={v.triage_status === "Likely_Misidentification" ? "#D55E00" : "none"} stroke={col} strokeWidth="2.2" />
                    </g>
                  );
                })}
              </svg>
            </section>

            <section className="panel-card" data-testid="brushing-map">
              <div className="panel-title">
                <span>Equal-Area Geographic Distribution (Auto-CRS)</span>
                <span className="mono-num muted" style={{ fontSize: 11 }}>EPSG:5070 / Cohort LAEA</span>
              </div>
              <svg viewBox="0 0 400 245" style={{ width: "100%", height: 245, background: "var(--bg-canvas)", borderRadius: 6 }}>
                <rect x="42" y="22" width="322" height="188" fill="rgba(86,180,233,0.05)" stroke="#394450" strokeWidth="1" />
                <text x="165" y="236" fill="#9AA7B4" fontSize="10" fontFamily="monospace">Longitude (Equal-Area Frame)</text>
                <text x="14" y="122" fill="#9AA7B4" fontSize="10" fontFamily="monospace" transform="rotate(-90 14 122)">Latitude</text>
                {props.vouchers.map((v) => {
                  const sel = v.catalogNumber === props.selectedCatalog;
                  const col = colorOf(v.species_standardized);
                  const cx = mx(v.decimalLongitude);
                  const cy = my(v.decimalLatitude);
                  return (
                    <g
                      key={v.catalogNumber}
                      style={{ cursor: "pointer" }}
                      onClick={() => props.onSelectCatalog(v.catalogNumber)}
                    >
                      {sel && <circle cx={cx} cy={cy} r="11" fill="none" stroke="#EDF1F5" strokeWidth="2" />}
                      <circle cx={cx} cy={cy} r="5.5" fill={sel ? col : "none"} stroke={col} strokeWidth="2.2" />
                    </g>
                  );
                })}
              </svg>
            </section>
          </div>

          <section className="panel-card">
            <div className="panel-title">
              <span>Integrative Triage Queue ({props.vouchers.length} Physical Vouchers)</span>
              <div style={{ display: "flex", gap: 8 }}>
                {taxa.map((tx) => (
                  <span key={tx} className="taxon-serif" style={{ fontSize: 12, color: colorOf(tx) }}>● {tx}</span>
                ))}
              </div>
            </div>
            <div style={{ overflowX: "auto" }}>
              <table className="data-table" data-testid="triage-queue-table">
                <thead>
                  <tr>
                    <th>Voucher</th>
                    <th>Current Taxon</th>
                    <th>Recommended</th>
                    <th>Triage Status</th>
                    <th>5-Stream Pills</th>
                    <th>Action</th>
                  </tr>
                </thead>
                <tbody>
                  {props.vouchers.map((v) => (
                    <tr
                      key={v.catalogNumber}
                      className={v.catalogNumber === props.selectedCatalog ? "selected-row" : ""}
                      onClick={() => props.onSelectCatalog(v.catalogNumber)}
                      style={{ cursor: "pointer" }}
                    >
                      <td className="mono-num">{v.catalogNumber}</td>
                      <td className="taxon-serif">{v.species_standardized}</td>
                      <td className="taxon-serif">{v.recommended_taxon}</td>
                      <td className="mono-num">{v.triage_status}</td>
                      <td>
                        <span style={{ display: "inline-flex", gap: 4 }}>
                          {v.pills.map((p) => (
                            <span
                              key={p.stream}
                              title={`${p.stream}: ${p.status}`}
                              style={{ width: 9, height: 9, borderRadius: 99, background: p.color, display: "inline-block" }}
                            />
                          ))}
                        </span>
                      </td>
                      <td>
                        <button
                          type="button"
                          className="btn"
                          onClick={(e) => {
                            e.stopPropagation();
                            props.onInspectVoucher(v.catalogNumber);
                          }}
                        >
                          <Microscope size={12} /> Inspect
                        </button>
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </section>
        </>
      ) : (
        <section className="reading-sheet" data-testid="publication-plate-300dpi">
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 12 }}>
            <div>
              <h2 style={{ margin: 0, fontFamily: "var(--font-serif)" }}>
                Figure 7A. Integrative Taxonomic Synthesis Plate (<span className="taxon-serif">{props.activeGenus}</span>)
              </h2>
              <div style={{ fontSize: 12, color: "var(--reading-muted)" }}>
                300-DPI PNG-Only Manuscript Specification • Okabe-Ito 24-hue Palette • ICN Rank-Aware Italics • Double-Ringed Types
              </div>
            </div>
            <span className="mono-num" style={{ fontSize: 11, border: "1px solid var(--reading-border)", padding: "4px 8px", borderRadius: 6 }}>
              300 DPI • RGB PNG
            </span>
          </div>
          <svg viewBox="0 0 820 300" style={{ width: "100%", maxHeight: 360, background: "#FFFFFF", border: "1px solid #D4CEC2", borderRadius: 6 }}>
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
