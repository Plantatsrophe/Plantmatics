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

function streamGlyph(status: EvidencePill["status"]): string {
  if (status === "pass") return "✓";
  if (status === "conflict") return "▲";
  if (status === "caution") return "◆";
  if (status === "info") return "●";
  return "○";
}

export function TriageQueueTableCard(props: TriageQueueTableCardProps) {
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
              style={{ padding: "5px 9px 5px 28px", fontSize: 12, width: 210 }}
              placeholder="Filter catalog, taxon, county..."
              value={props.searchQ}
              onChange={(e) => props.onChangeSearch(e.target.value)}
            />
          </div>
          <select
            className="select-ctrl"
            aria-label="Sort triage table"
            style={{ padding: "5px 8px", fontSize: 12 }}
            value={props.sortBy}
            onChange={(e) => props.onChangeSort(e.target.value as "status" | "taxon" | "catalog")}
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
            {props.tableVouchers.slice(0, 200).map((v) => {
              const badge = formatTriageBadge(v.triage_status);
              return (
                <tr
                  key={v.catalogNumber}
                  className={v.catalogNumber === props.selectedCatalog ? "selected-row" : ""}
                  onMouseEnter={() => props.onHoverCatalog(v.catalogNumber)}
                  onMouseLeave={() => props.onHoverCatalog("")}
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
  );
}
