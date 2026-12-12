import { useEffect, useState } from "react";
import { DeepZoomCanvas } from "../components/DeepZoomCanvas";
import { EvidenceInspector } from "../components/EvidenceInspector";
import { tr } from "../i18n/translations";
import type { CuratorProfile, LocaleCode, SandboxVoucher } from "../types/plantmatics";

interface SpecimenBenchProps {
  vouchers: SandboxVoucher[];
  curator: CuratorProfile;
  selectedCatalog: string;
  verifiedCatalogs: string[];
  locale: LocaleCode;
  onSelectCatalog: (cat: string) => void;
  onCuratorialAction: (payload: {
    catalogNumber: string;
    action_type: string;
    new_value: unknown;
    rationale: string;
  }) => Promise<void>;
  onJumpToPlot: () => void;
  onOpenCuratorSettings: () => void;
}

export function SpecimenBench(props: SpecimenBenchProps) {
  const [filter, setFilter] = useState<"all" | "misid" | "types" | "micro">("all");
  const [toolMode, setToolMode] = useState<"pan" | "caliper" | "mask_qc">("pan");
  const [showMask, setShowMask] = useState(true);

  const filtered = props.vouchers.filter((v) => {
    if (filter === "misid") return v.triage_status === "Likely_Misidentification";
    if (filter === "types") return v.is_type_specimen;
    if (filter === "micro") return v.micro_images.length > 0;
    return true;
  });

  const active =
    filtered.find((v) => v.catalogNumber === props.selectedCatalog) ||
    props.vouchers.find((v) => v.catalogNumber === props.selectedCatalog) ||
    filtered[0] ||
    props.vouchers[0];

  useEffect(() => {
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey) return;
      const k = e.key.toLowerCase();
      if (k === "c") setToolMode((m) => (m === "caliper" ? "pan" : "caliper"));
      if (k === "m") setShowMask((v) => !v);
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  if (!active) {
    return <div className="panel-card">Launch any offline Sandbox Tutorial from Welcome Hub to inspect real herbarium sheets.</div>;
  }

  return (
    <div className="bench-3col">
      <aside className="filmstrip-pane" aria-label={tr(props.locale, "benchFilmstrip")} data-testid="voucher-filmstrip">
        <div style={{ padding: "12px 12px 10px", borderBottom: "1px solid var(--border-subtle)" }}>
          <div style={{ fontWeight: 650, fontSize: 13, marginBottom: 8 }}>
            {tr(props.locale, "benchFilmstrip")} ({filtered.length})
          </div>
          <div style={{ display: "flex", gap: 5, flexWrap: "wrap" }}>
            {(["all", "misid", "types", "micro"] as const).map((f) => {
              const misidN = props.vouchers.filter((v) => v.triage_status === "Likely_Misidentification").length;
              return (
                <button
                  key={f}
                  type="button"
                  className={`chip ${filter === f ? "active" : ""}`}
                  data-testid={`filmstrip-filter-${f}`}
                  onClick={() => setFilter(f)}
                >
                  {f === "all" ? "All" : f === "misid" ? `MisID (${misidN})` : f === "types" ? "Types" : "Detail"}
                </button>
              );
            })}
          </div>
        </div>

        <div className="filmstrip-list">
          {filtered.map((v) => {
            const sel = v.catalogNumber === active.catalogNumber;
            const isMisid = v.triage_status === "Likely_Misidentification";
            return (
              <button
                key={v.catalogNumber}
                type="button"
                className={`voucher-card ${sel ? "selected" : ""}`}
                data-testid={`filmstrip-item-${v.catalogNumber}`}
                onClick={() => props.onSelectCatalog(v.catalogNumber)}
              >
                <img
                  src={v.sheet_image_uri}
                  alt={`Thumbnail of ${v.catalogNumber}`}
                  style={{ width: 42, height: 56, borderRadius: 6, objectFit: "cover", flexShrink: 0, background: "#0D1014" }}
                />
                <div style={{ minWidth: 0, flex: 1 }}>
                  <div className="mono-num" style={{ fontSize: 11, fontWeight: 600, display: "flex", justifyContent: "space-between", gap: 4 }}>
                    <span style={{ whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis" }}>{v.catalogNumber}</span>
                    {isMisid && <span style={{ color: "var(--stream-conflict)" }}>MisID</span>}
                    {v.is_type_specimen && <span style={{ color: "var(--accent-type-gold)" }}>TYPE</span>}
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
        </div>
      </aside>

      <DeepZoomCanvas
        voucher={active}
        locale={props.locale}
        toolMode={toolMode}
        showMask={showMask}
        onChangeToolMode={setToolMode}
        onToggleMask={() => setShowMask((v) => !v)}
        onSaveCaliper={async (p1, p2, knownMm, ppm) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "CALIBRATE_SCALE_2CLICK",
            new_value: { p1, p2, known_mm: knownMm, pixels_per_mm: ppm },
            rationale: `Lightbox 2-click caliper calibration (${ppm} px/mm)`,
          });
        }}
        onExcludeMask={async () => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "MASK_QC_EXCLUDE",
            new_value: { efa_qc_pass: 0 },
            rationale: "Curator flagged obscured leaf mask on dark-room lightbox.",
          });
        }}
      />

      <EvidenceInspector
        voucher={active}
        curator={props.curator}
        locale={props.locale}
        verifiedCatalogs={props.verifiedCatalogs}
        onApprove={async (rationale) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "DETERMINATION_APPROVE",
            new_value: { species_standardized: active.species_standardized },
            rationale,
          });
        }}
        onReassign={async (newTaxon, rationale) => {
          await props.onCuratorialAction({
            catalogNumber: active.catalogNumber,
            action_type: "DETERMINATION_REASSIGN",
            new_value: { species_standardized: newTaxon },
            rationale,
          });
        }}
        onJumpToPlot={props.onJumpToPlot}
        onOpenCuratorSettings={props.onOpenCuratorSettings}
      />
    </div>
  );
}
