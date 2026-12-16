import { useState } from "react";
import { Microscope, Search } from "lucide-react";
import type { EvidencePill, SandboxVoucher } from "../types/plantmatics";
import { formatTriageBadge } from "../utils/formatters";

interface TriageQueueTableCardProps {
  tableVouchers: SandboxVoucher[];
  totalCount: number;
  selectedCatalog: string;
  searchQ: string;
  sortBy: "status" | "taxon" | "catalog";
  onChangeSearch: (q: string) => void;
  onChangeSort: (s: "status" | "taxon" | "catalog") => void;
  onHoverCatalog: (cat: string) => void;
  onSelectCatalog: (cat: string) => void;
  onInspectVoucher: (cat: string) => void;
}

const ROW_HEIGHT = 40;
const VIEWPORT_HEIGHT = 680;
const OVERSCAN = 8;

function streamGlyph(status: EvidencePill["status"]): string {
  if (status === "pass") return "✓";
  if (status === "conflict") return "▲";
  if (status === "caution") return "◆";
  if (status === "info") return "●";
  return "○";
}

export function TriageQueueTableCard(props: TriageQueueTableCardProps) {
  const [scrollTop, setScrollTop] = useState(0);
  const totalRows = props.tableVouchers.length;
  const useWindowing = totalRows > 60;
  const startIdx = useWindowing ? Math.max(0, Math.floor(scrollTop / ROW_HEIGHT) - OVERSCAN) : 0;
  const visibleCount = Math.ceil(VIEWPORT_HEIGHT / ROW_HEIGHT) + OVERSCAN * 2;
  const endIdx = useWindowing ? Math.min(totalRows, startIdx + visibleCount) : totalRows;
  const topPadPx = useWindowing ? startIdx * ROW_HEIGHT : 0;
  const bottomPadPx = useWindowing ? Math.max(0, (totalRows - endIdx) * ROW_HEIGHT) : 0;
  const visibleRows = props.tableVouchers.slice(startIdx, endIdx);

  return (
    <section className="panel-card">
      <div className="panel-title" style={{ flexWrap: "wrap" }}>
        <span>Integrative Triage Queue ({props.tableVouchers.length} of {props.totalCount} Vouchers)</span>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <div style={{ position: "relative" }}>
            <Search size={13} color="var(--text-muted)" style={{ position: "absolute", left: 9, top: 8 }} />
            <input
              className="input-ctrl"
              data-testid="triage-search-input"
              style={{ padding: "5px 9px 5px 28px", fontSize: 12, width: "min(230px, 100%)" }}
              placeholder="Filter catalog, taxon, county..."
              value={props.searchQ}
              onChange={(e) => {
                setScrollTop(0);
                props.onChangeSearch(e.target.value);
              }}
            />
          </div>
          <select
            className="select-ctrl"
            aria-label="Sort triage table"
            style={{ padding: "5px 8px", fontSize: 12 }}
            value={props.sortBy}
            onChange={(e) => {
              setScrollTop(0);
              props.onChangeSort(e.target.value as "status" | "taxon" | "catalog");
            }}
          >
            <option value="status">Sort: MisID First</option>
            <option value="taxon">Sort: Taxon A to Z</option>
            <option value="catalog">Sort: Catalog #</option>
          </select>
        </div>
      </div>
      <div
        className="triage-queue-scroll"
        onScroll={(e) => setScrollTop(e.currentTarget.scrollTop)}
      >
        <table className="data-table" data-testid="triage-queue-table">
          <thead>
            <tr>
              <th>Voucher</th>
              <th>Current Taxon</th>
              <th>Recommended</th>
              <th>Status</th>
              <th>
                <div>5-Stream Evidence</div>
                <div className="muted mono-num" style={{ fontSize: 9.5, fontWeight: 500, letterSpacing: "0.24em" }} title="Morphology · Niche · Phenology · DNA · Type">
                  M N P D T
                </div>
              </th>
              <th>Action</th>
            </tr>
          </thead>
          <tbody>
            {topPadPx > 0 && (
              <tr aria-hidden="true">
                <td colSpan={6} style={{ height: topPadPx, padding: 0, border: "none" }} />
              </tr>
            )}
            {visibleRows.map((v) => {
              const badge = formatTriageBadge(v.triage_status);
              return (
                <tr
                  key={v.catalogNumber}
                  className={v.catalogNumber === props.selectedCatalog ? "selected-row" : ""}
                  onMouseEnter={() => props.onHoverCatalog(v.catalogNumber)}
                  onMouseLeave={() => props.onHoverCatalog("")}
                  onClick={() => props.onSelectCatalog(v.catalogNumber)}
                  style={{ cursor: "pointer", height: ROW_HEIGHT }}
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
                      {(v.pills || []).map((p) => (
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
            {bottomPadPx > 0 && (
              <tr aria-hidden="true">
                <td colSpan={6} style={{ height: bottomPadPx, padding: 0, border: "none" }} />
              </tr>
            )}
          </tbody>
        </table>
      </div>
    </section>
  );
}
