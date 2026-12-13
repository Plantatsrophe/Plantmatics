import { Eye, Search } from "lucide-react";
import type { TypeCandidateVoucher } from "../types/typeDesignation";

interface TypeCandidateListPaneProps {
  candidates: TypeCandidateVoucher[];
  selectedCat: string;
  searchQ: string;
  includeAll: boolean;
  loading: boolean;
  onChangeSearch: (q: string) => void;
  onToggleIncludeAll: (v: boolean) => void;
  onSelectCat: (cat: string) => void;
  onInspectVoucher?: (cat: string) => void;
}

function scoreTone(score: number): { bg: string; fg: string } {
  if (score >= 75) return { bg: "rgba(31, 122, 85, 0.2)", fg: "#34D399" };
  if (score >= 45) return { bg: "rgba(217, 119, 6, 0.2)", fg: "#FBBF24" };
  return { bg: "rgba(148, 163, 184, 0.16)", fg: "#CBD5E1" };
}

export function TypeCandidateListPane(props: TypeCandidateListPaneProps) {
  return (
    <div style={{ display: "grid", gap: 8 }}>
      <div style={{ display: "flex", gap: 8, alignItems: "center" }}>
        <div style={{ position: "relative", flex: 1 }}>
          <Search size={13} color="var(--text-muted)" style={{ position: "absolute", left: 9, top: 9 }} />
          <input
            className="input-ctrl"
            data-testid="type-candidate-search"
            style={{ width: "100%", paddingLeft: 28, fontSize: 12 }}
            placeholder="Filter barcode, collector, herbarium, county..."
            value={props.searchQ}
            onChange={(e) => props.onChangeSearch(e.target.value)}
          />
        </div>
        <label style={{ display: "inline-flex", alignItems: "center", gap: 5, fontSize: 11.5, cursor: "pointer", whiteSpace: "nowrap" }}>
          <input
            type="checkbox"
            data-testid="type-search-all-toggle"
            checked={props.includeAll}
            onChange={(e) => props.onToggleIncludeAll(e.target.checked)}
          />
          All study scans
        </label>
      </div>

      <div style={{ maxHeight: 370, overflowY: "auto", display: "grid", gap: 6, paddingRight: 2 }} data-testid="type-candidate-list">
        {props.loading && props.candidates.length === 0 && (
          <div className="muted" style={{ fontSize: 12, padding: 10 }}>Scoring candidate physical vouchers...</div>
        )}
        {!props.loading && props.candidates.length === 0 && (
          <div className="muted" style={{ fontSize: 12, padding: 10 }}>
            No eligible physical herbarium vouchers found. Try enabling &ldquo;All study scans&rdquo;.
          </div>
        )}
        {props.candidates.map((cand) => {
          const isSel = cand.catalogNumber === props.selectedCat;
          const tone = scoreTone(cand.suitability_score);
          return (
            <div
              key={cand.catalogNumber}
              role="button"
              tabIndex={0}
              data-testid={`type-candidate-${cand.catalogNumber}`}
              onClick={() => props.onSelectCat(cand.catalogNumber)}
              onKeyDown={(e) => {
                if (e.key === "Enter" || e.key === " ") {
                  e.preventDefault();
                  props.onSelectCat(cand.catalogNumber);
                }
              }}
              style={{
                padding: "8px 10px",
                borderRadius: 9,
                cursor: "pointer",
                border: `1.5px solid ${isSel ? "var(--accent-type-gold)" : "var(--border-subtle)"}`,
                background: isSel ? "rgba(216, 169, 91, 0.12)" : "var(--bg-canvas)",
              }}
            >
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6 }}>
                <strong className="mono-num" style={{ fontSize: 12.5 }}>
                  {cand.catalogNumber} ({cand.institutionCode || "NO INST"})
                </strong>
                <div style={{ display: "inline-flex", alignItems: "center", gap: 5 }}>
                  <span
                    className="mono-num"
                    style={{ fontSize: 11, fontWeight: 700, padding: "2px 7px", borderRadius: 999, background: tone.bg, color: tone.fg }}
                  >
                    Score {cand.suitability_score}
                  </span>
                  {props.onInspectVoucher && (
                    <button
                      type="button"
                      className="chip"
                      title="Inspect on Specimen Bench"
                      style={{ padding: "2px 6px", fontSize: 10.5 }}
                      onClick={(e) => {
                        e.stopPropagation();
                        props.onInspectVoucher?.(cand.catalogNumber);
                      }}
                    >
                      <Eye size={11} />
                    </button>
                  )}
                </div>
              </div>
              <div className="muted" style={{ fontSize: 11, marginTop: 2 }}>
                {cand.recordedBy || "s.coll."} #{cand.recordNumber || "s.n."} • {cand.eventDate || "s.d."} • {cand.county ? `${cand.county}, ` : ""}{cand.stateProvince}
              </div>
              <div style={{ display: "flex", gap: 4, flexWrap: "wrap", marginTop: 5 }}>
                {cand.suitability_badges.map((b) => (
                  <span key={b} className="status-badge pass" style={{ fontSize: 10, padding: "1px 6px" }}>{b}</span>
                ))}
                {cand.warnings.map((w) => (
                  <span key={w} className="status-badge warn" style={{ fontSize: 10, padding: "1px 6px" }}>{w}</span>
                ))}
              </div>
            </div>
          );
        })}
      </div>
    </div>
  );
}
