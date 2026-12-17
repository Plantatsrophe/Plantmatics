import { useState } from "react";
import { Copy, Database, Download, FileCode2, FileImage, Palette, RotateCcw, SlidersHorizontal } from "lucide-react";
import { tr } from "../i18n/translations";
import type { LocaleCode, SandboxVoucher } from "../types/plantmatics";
import type {
  AdaptiveFigurePlan,
  AdaptiveNovelEntityCard,
  BasePaletteSpec,
  CaptionMethodsBundle,
  DiagnosticCharacterItem,
  JournalSizePreset,
  Step07EvidenceManifest,
  StudyPlateFile,
} from "../types/synthesis";
import { computeGlobalMapBounds, OFFLINE_COASTLINES } from "../utils/offlineBasemap";
import { isValidCoord } from "../utils/mapGeometry";
import { resolveMediaUrl } from "../utils/mediaUrl";

interface AdaptivePlateCustomizerTabProps {
  locale?: LocaleCode;
  manifest: Step07EvidenceManifest | null;
  figurePlan: AdaptiveFigurePlan | null;
  captionBundle: CaptionMethodsBundle | null;
  entities: AdaptiveNovelEntityCard[];
  diagnosticCharacters: DiagnosticCharacterItem[];
  studyPlates?: StudyPlateFile[];
  vouchers: SandboxVoucher[];
  journalPresets: JournalSizePreset[];
  basePalettes: BasePaletteSpec[];
  selectedPresetId: string;
  selectedPaletteId: string;
  enabledSlots: string[];
  taxonColorOverrides: Record<string, string>;
  busy: boolean;
  lastExportSummary: string;
  onChangePreset: (id: string) => void;
  onChangePalette: (id: string) => void;
  onToggleSlot: (slotId: string) => void;
  onChangeTaxonColor: (taxon: string, hex: string) => void;
  onResetTaxonColors: () => void;
  onExportFormat: (fmt: "png" | "svg" | "tiff") => void;
  onExportPlotData: () => void;
  onCopyCaption: (text: string) => void;
}

const ALL_SLOT_TOGGLES: Array<{ id: string; label: string }> = [
  { id: "slot_morph", label: "Morphospace" },
  { id: "slot_geo_eco", label: "Global Map / Niche" },
  { id: "slot_consensus", label: "Dynamic Consensus Grid" },
  { id: "slot_molecular_or_key", label: "Molecular / Key Characters" },
];

export function AdaptivePlateCustomizerTab(props: AdaptivePlateCustomizerTabProps) {
  const loc: LocaleCode = props.locale || "en";
  const [captionMode, setCaptionMode] = useState<"caption" | "methods">("caption");
  const [selectedPlateIdx, setSelectedPlateIdx] = useState<number>(0);
  const realPlates = props.studyPlates || [];
  const activePlate = realPlates[selectedPlateIdx] || realPlates[0] || null;
  const plan = props.figurePlan;
  const slots = plan?.slots || [];
  const paletteMap = plan?.taxon_palette || {};
  const taxa = Object.keys(paletteMap);
  const gridCols = plan?.grid_layout?.cols || 2;

  const pc1 = props.vouchers.map((v) => v.PC1);
  const pc2 = props.vouchers.map((v) => v.PC2);
  const minX = Math.min(...pc1, -3) - 0.5;
  const maxX = Math.max(...pc1, 3) + 0.5;
  const minY = Math.min(...pc2, -2) - 0.5;
  const maxY = Math.max(...pc2, 3) + 0.5;
  const geoVouchers = props.vouchers.filter((v) => isValidCoord(v.decimalLongitude, v.decimalLatitude));
  const bounds = computeGlobalMapBounds(
    geoVouchers.map((v) => v.decimalLongitude),
    geoVouchers.map((v) => v.decimalLatitude),
  );
  const sx = (v: number) => 30 + ((v - minX) / Math.max(0.1, maxX - minX)) * 270;
  const sy = (v: number) => 156 - ((v - minY) / Math.max(0.1, maxY - minY)) * 126;
  const mx = (v: number) => 22 + ((v - bounds.minLon) / Math.max(0.1, bounds.maxLon - bounds.minLon)) * 286;
  const my = (v: number) => 156 - ((v - bounds.minLat) / Math.max(0.1, bounds.maxLat - bounds.minLat)) * 126;
  const colorOf = (tx: string) => paletteMap[tx] || "#0072B2";

  const activeText =
    captionMode === "caption"
      ? props.captionBundle?.figure_caption || "Select active slots to generate a synchronized figure legend."
      : props.captionBundle?.methods_snippet || "Select active slots to generate a synchronized Methods paragraph.";

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14 }} data-testid="adaptive-plate-customizer-tab">
      <section className="panel-card">
        <div className="panel-title" style={{ marginBottom: 10, flexWrap: "wrap", gap: 8 }}>
          <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
            <SlidersHorizontal size={14} color="var(--accent-botanical)" />
            {tr(loc, "plateCustomizerTitle")}
          </span>
          <div style={{ display: "flex", gap: 7, flexWrap: "wrap" }}>
            <button type="button" className="btn btn-primary" data-testid="export-plate-png-btn" disabled={props.busy} onClick={() => props.onExportFormat("png")}>
              <FileImage size={13} /> {tr(loc, "plateExportPng")}
            </button>
            <button type="button" className="btn" data-testid="export-plate-svg-btn" disabled={props.busy} onClick={() => props.onExportFormat("svg")}>
              <FileCode2 size={13} /> {tr(loc, "plateExportSvg")}
            </button>
            <button type="button" className="btn" data-testid="export-plate-tiff-btn" disabled={props.busy} onClick={() => props.onExportFormat("tiff")}>
              <Download size={13} /> {tr(loc, "plateExportTiff")}
            </button>
            <button type="button" className="btn btn-warn" data-testid="export-plot-data-btn" disabled={props.busy} onClick={props.onExportPlotData}>
              <Database size={13} /> {tr(loc, "plateExportData")}
            </button>
          </div>
        </div>

        <div className="grid-2" style={{ gap: 12, marginBottom: 12 }}>
          <label style={{ display: "flex", flexDirection: "column", gap: 5, fontSize: 12 }}>
            <span className="muted">Journal Column Width & Aspect Preset</span>
            <select
              className="select-ctrl"
              data-testid="journal-preset-select"
              value={props.selectedPresetId}
              onChange={(e) => props.onChangePreset(e.target.value)}
            >
              {props.journalPresets.map((jp) => (
                <option key={jp.preset_id} value={jp.preset_id}>
                  {jp.label} ({jp.width_in} × {jp.height_in} in @ {jp.dpi} DPI)
                </option>
              ))}
            </select>
          </label>

          <label style={{ display: "flex", flexDirection: "column", gap: 5, fontSize: 12 }}>
            <span className="muted">Color-Blind-Safe Base Palette</span>
            <select
              className="select-ctrl"
              data-testid="base-palette-select"
              value={props.selectedPaletteId}
              onChange={(e) => props.onChangePalette(e.target.value)}
            >
              {props.basePalettes.map((bp) => (
                <option key={bp.palette_id} value={bp.palette_id}>
                  {bp.label}
                </option>
              ))}
            </select>
          </label>
        </div>

        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 10, marginBottom: 12 }}>
          <div style={{ display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
            <span className="muted" style={{ fontSize: 11.5, fontWeight: 700 }}>Active Panels ({plan?.grid_layout?.code || "2x2"}):</span>
            {ALL_SLOT_TOGGLES.map((st) => {
              const active = props.enabledSlots.includes(st.id);
              return (
                <button
                  key={st.id}
                  type="button"
                  data-testid={`slot-toggle-${st.id}`}
                  className={`chip ${active ? "active" : ""}`}
                  style={{ fontSize: 11.5, padding: "4px 10px" }}
                  onClick={() => props.onToggleSlot(st.id)}
                >
                  {active ? "✓ " : ""}{st.label}
                </button>
              );
            })}
          </div>
          {props.lastExportSummary && (
            <span className="status-badge pass" data-testid="plate-export-status">{props.lastExportSummary}</span>
          )}
        </div>

        <div style={{ padding: "10px 12px", borderRadius: 10, background: "var(--bg-canvas)", border: "1px solid var(--border-subtle)" }} data-testid="per-taxon-color-editor">
          <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", marginBottom: 8 }}>
            <span style={{ fontSize: 12, fontWeight: 700, display: "inline-flex", alignItems: "center", gap: 6 }}>
              <Palette size={13} color="var(--accent-botanical)" />
              Per-Taxon Color Customization (Synced Live to Interactive Plots & 300-DPI Exports)
            </span>
            <button type="button" className="btn btn-ghost" data-testid="reset-taxon-colors-btn" style={{ padding: "3px 8px", fontSize: 11.5 }} onClick={props.onResetTaxonColors}>
              <RotateCcw size={12} /> Reset Colors
            </button>
          </div>
          <div style={{ display: "flex", flexWrap: "wrap", gap: 10 }}>
            {taxa.map((tx, idx) => {
              const hex = paletteMap[tx] || "#0072B2";
              const isCustom = Boolean(props.taxonColorOverrides[tx]);
              return (
                <label
                  key={tx}
                  style={{
                    display: "inline-flex",
                    alignItems: "center",
                    gap: 7,
                    padding: "4px 9px",
                    borderRadius: 8,
                    border: `1px solid ${isCustom ? "var(--accent-botanical)" : "var(--border-subtle)"}`,
                    background: "var(--bg-surface)",
                    fontSize: 12,
                    cursor: "pointer",
                  }}
                >
                  <input
                    type="color"
                    aria-label={`Color for ${tx}`}
                    data-testid={`taxon-color-input-${idx}`}
                    value={hex}
                    onChange={(e) => props.onChangeTaxonColor(tx, e.target.value)}
                    style={{ width: 22, height: 22, border: "none", background: "transparent", cursor: "pointer", padding: 0 }}
                  />
                  <span className="taxon-serif">{tx}</span>
                  <span className="mono-num muted" style={{ fontSize: 10.5 }}>{hex}</span>
                </label>
              );
            })}
          </div>
        </div>
      </section>

      {realPlates.length > 0 && activePlate && (
        <section className="panel-card" style={{ background: "#FFFFFF", color: "#111827" }} data-testid="real-study-plates-gallery">
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8, marginBottom: 10 }}>
            <strong style={{ fontSize: 13.5, color: "#0F172A" }}>
              Rendered 300-DPI Study Plates ({realPlates.length})
            </strong>
            <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
              {realPlates.map((pl, idx) => (
                <button
                  key={pl.rel_path}
                  type="button"
                  className={`chip ${idx === selectedPlateIdx ? "active" : ""}`}
                  style={{ fontSize: 11 }}
                  onClick={() => setSelectedPlateIdx(idx)}
                >
                  {pl.filename} ({pl.size_kb} KB)
                </button>
              ))}
            </div>
          </div>
          <div style={{ textAlign: "center", background: "#F8FAFC", border: "1px solid #CBD5E1", borderRadius: 8, padding: 8 }}>
            <img
              src={resolveMediaUrl(activePlate.url)}
              alt={activePlate.filename}
              style={{ maxWidth: "100%", maxHeight: 460, objectFit: "contain", borderRadius: 4 }}
            />
          </div>
        </section>
      )}

      <section className="panel-card" style={{ background: "#FFFFFF", color: "#111827" }} data-testid="publication-plate-300dpi">
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 10, borderBottom: "1px solid #E2E8F0", paddingBottom: 8 }}>
          <div>
            <strong style={{ fontSize: 14, color: "#0F172A" }}>
              Adaptive Synthesis Plate: <em>{props.manifest?.target_genus || "Plantmatics"}</em>
            </strong>
            <div style={{ fontSize: 11.5, color: "#475569" }}>
              {plan?.journal_preset?.label} • Grid {plan?.grid_layout?.code} ({slots.length} active panels, zero empty boxes) • {props.manifest?.map_projection?.crs_label}
            </div>
          </div>
          <span style={{ fontSize: 11, fontWeight: 700, padding: "3px 9px", borderRadius: 999, background: "#ECFDF5", color: "#065F46", border: "1px solid #A7F3D0" }}>
            300-DPI Print Ready (Zero PDF)
          </span>
        </div>

        <div style={{ display: "grid", gridTemplateColumns: `repeat(${gridCols}, minmax(0, 1fr))`, gap: 12 }} data-testid="adaptive-plate-grid">
          {slots.map((slot, sIdx) => {
            const letter = String.fromCharCode(65 + sIdx);
            return (
              <div key={slot.slot_id} style={{ border: "1px solid #CBD5E1", borderRadius: 10, padding: 10, background: "#F8FAFC" }} data-testid={`adaptive-slot-${slot.slot_id}`}>
                <div style={{ fontSize: 12, fontWeight: 700, color: "#0F172A", marginBottom: 2 }}>
                  {letter}. {slot.title}
                </div>
                <div style={{ fontSize: 10.5, color: "#475569", marginBottom: 6 }}>{slot.note}</div>

                {slot.slot_id === "slot_morph" && (
                  <svg viewBox="0 0 330 175" style={{ width: "100%", height: 165, background: "#FFFFFF", borderRadius: 6, border: "1px solid #E2E8F0" }}>
                    <line x1="30" y1="156" x2="310" y2="156" stroke="#475569" strokeWidth="1" />
                    <line x1="30" y1="20" x2="30" y2="156" stroke="#475569" strokeWidth="1" />
                    {props.vouchers.map((v) => (
                      <circle key={v.catalogNumber} cx={sx(v.PC1)} cy={sy(v.PC2)} r="4.5" fill="none" stroke={colorOf(v.species_standardized)} strokeWidth="2" />
                    ))}
                  </svg>
                )}

                {slot.slot_id === "slot_geo_eco" && (
                  <svg viewBox="0 0 330 175" style={{ width: "100%", height: 165, background: "#EEF4F8", borderRadius: 6, border: "1px solid #E2E8F0" }}>
                    {OFFLINE_COASTLINES.map((ring, rIdx) => (
                      <polygon
                        key={rIdx}
                        points={ring.map(([lo, la]) => `${mx(lo).toFixed(1)},${my(la).toFixed(1)}`).join(" ")}
                        fill="#FFFFFF"
                        stroke="#94A3B8"
                        strokeWidth="0.9"
                      />
                    ))}
                    {geoVouchers.map((v) => (
                      <circle key={v.catalogNumber} cx={mx(v.decimalLongitude)} cy={my(v.decimalLatitude)} r="4.2" fill="none" stroke={colorOf(v.species_standardized)} strokeWidth="2" />
                    ))}
                  </svg>
                )}

                {slot.slot_id === "slot_consensus" && (
                  <div style={{ background: "#FFFFFF", borderRadius: 6, border: "1px solid #E2E8F0", padding: 8, minHeight: 150 }}>
                    {props.entities.length === 0 ? (
                      <div style={{ fontSize: 11.5, color: "#64748B", padding: 12 }}>
                        No empirical candidate lineages yet. Run Steps 02-07 in Analysis Composer to populate consensus streams.
                      </div>
                    ) : (
                      props.entities.map((ent) => (
                        <div key={ent.novel_entity_id} style={{ display: "flex", flexDirection: "column", gap: 6 }}>
                          <div style={{ fontSize: 11.5, fontWeight: 700, color: "#0F172A" }}>
                            {ent.novel_entity_id} — <span style={{ color: "#6D28D9" }}>{ent.recommended_rank}</span> ({ent.consensus_fraction})
                          </div>
                          <div style={{ display: "grid", gridTemplateColumns: `repeat(${Math.max(1, (props.manifest?.active_streams || []).length)}, 1fr)`, gap: 4 }}>
                            {(props.manifest?.active_streams || []).map((stName) => {
                              const keyMap: Record<string, string> = {
                                Morphology: ent.stream_morphology,
                                Ecology: ent.stream_ecology,
                                Phenology: ent.stream_phenology,
                                Genomics: ent.stream_phylogenomics,
                                Cytology: ent.stream_cytology,
                              };
                              const val = keyMap[stName] || "MISSING";
                              const bg = val === "DIVERGENT" ? "#6D28D9" : val === "PARTIAL" ? "#E69F00" : val === "HYBRID" ? "#D55E00" : val === "NESTED" ? "#0072B2" : "#94A3B8";
                              return (
                                <div key={stName} style={{ textAlign: "center", padding: "8px 4px", borderRadius: 6, background: bg, color: "#FFFFFF", fontSize: 10.5, fontWeight: 700 }}>
                                  <div>{stName}</div>
                                  <div style={{ opacity: 0.9, fontSize: 9.5 }}>{val}</div>
                                </div>
                              );
                            })}
                          </div>
                        </div>
                      ))
                    )}
                  </div>
                )}

                {slot.slot_id === "slot_molecular_or_key" && (
                  <div style={{ background: "#FFFFFF", borderRadius: 6, border: "1px solid #E2E8F0", padding: 8, minHeight: 150, display: "flex", flexDirection: "column", gap: 6 }}>
                    {props.diagnosticCharacters.length > 0 ? (
                      props.diagnosticCharacters.slice(0, 5).map((dc) => (
                        <div key={dc.character} style={{ display: "flex", flexDirection: "column", gap: 2 }}>
                          <div style={{ display: "flex", justifyContent: "space-between", fontSize: 10.5, color: "#1E293B" }}>
                            <span>{dc.character}</span>
                            <span className="mono-num">η² {(dc.importance * 100).toFixed(0)}%</span>
                          </div>
                          <div style={{ height: 7, background: "#E2E8F0", borderRadius: 999 }}>
                            <div style={{ width: `${Math.round(dc.importance * 100)}%`, height: "100%", borderRadius: 999, background: "#0F766E" }} />
                          </div>
                        </div>
                      ))
                    ) : (
                      <div style={{ fontSize: 11.5, color: "#64748B", padding: 12 }}>
                        No empirical character rankings yet. Run Step 02 &amp; Step 04 to rank measured organ traits across taxa.
                      </div>
                    )}
                  </div>
                )}
              </div>
            );
          })}
        </div>
      </section>

      <section className="panel-card" data-testid="synchronized-caption-panel">
        <div className="panel-title" style={{ marginBottom: 8 }}>
          <div className="segmented-control">
            <button type="button" className={`segmented-btn ${captionMode === "caption" ? "active" : ""}`} onClick={() => setCaptionMode("caption")}>
              Auto Figure Caption
            </button>
            <button type="button" className={`segmented-btn ${captionMode === "methods" ? "active" : ""}`} onClick={() => setCaptionMode("methods")}>
              Auto Methods Snippet
            </button>
          </div>
          <button type="button" className="btn btn-ghost" data-testid="copy-caption-btn" style={{ padding: "4px 10px", fontSize: 12 }} onClick={() => props.onCopyCaption(activeText)}>
            <Copy size={13} /> Copy Text
          </button>
        </div>
        <p className="taxon-serif" data-testid="synchronized-caption-text" style={{ margin: 0, fontSize: 13.5, lineHeight: 1.6 }}>
          {activeText}
        </p>
      </section>
    </div>
  );
}
