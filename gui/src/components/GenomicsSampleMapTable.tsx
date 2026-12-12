import { useState } from "react";
import { Check, Search, ShieldCheck, Users } from "lucide-react";
import type { GeneticSampleRecord } from "../types/plantmatics";

interface GenomicsSampleMapTableProps {
  samples: GeneticSampleRecord[];
  busy: boolean;
  onSaveSampleMap: (rows: GeneticSampleRecord[]) => Promise<void>;
}

const ROLE_OPTIONS: Array<{ value: GeneticSampleRecord["role_in_run"]; label: string }> = [
  { value: "ingroup", label: "Ingroup" },
  { value: "outgroup", label: "Outgroup" },
  { value: "putative_novel", label: "Putative Novel" },
  { value: "putative_hybrid", label: "Putative Hybrid" },
  { value: "replicate", label: "Replicate" },
  { value: "exclude", label: "Exclude" },
];

export function GenomicsSampleMapTable(props: GenomicsSampleMapTableProps) {
  const [rows, setRows] = useState<GeneticSampleRecord[]>(props.samples);
  const [search, setSearch] = useState("");
  const [bulkOutgroup, setBulkOutgroup] = useState("");
  const [dirty, setDirty] = useState(false);

  // Sync when new files are inspected
  const sig = props.samples.map((s) => `${s.genetic_sample_id}:${s.role_in_run}:${s.species_standardized}`).join("|");
  const [lastSig, setLastSig] = useState(sig);
  if (sig !== lastSig) {
    setLastSig(sig);
    setRows(props.samples);
    setDirty(false);
  }

  const taxa = Array.from(new Set(rows.map((r) => r.species_standardized).filter(Boolean))).sort();
  const q = search.trim().toLowerCase();
  const visible = rows.filter(
    (r) =>
      !q ||
      r.genetic_sample_id.toLowerCase().includes(q) ||
      r.species_standardized.toLowerCase().includes(q) ||
      r.catalogNumber.toLowerCase().includes(q),
  );

  function patchRow(sid: string, patch: Partial<GeneticSampleRecord>) {
    setDirty(true);
    setRows((cur) => cur.map((r) => (r.genetic_sample_id === sid ? { ...r, ...patch } : r)));
  }

  function applyBulkOutgroup(taxon: string) {
    setBulkOutgroup(taxon);
    if (!taxon) return;
    setDirty(true);
    setRows((cur) =>
      cur.map((r) => ({
        ...r,
        role_in_run: r.species_standardized === taxon ? "outgroup" : r.role_in_run === "outgroup" ? "ingroup" : r.role_in_run,
      })),
    );
  }

  const outCount = rows.filter((r) => r.role_in_run === "outgroup").length;
  const linkedCount = rows.filter((r) => Boolean(r.catalogNumber)).length;

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 12 }} data-testid="genomics-sample-map">
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 10, flexWrap: "wrap" }}>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <div style={{ position: "relative" }}>
            <Search size={13} style={{ position: "absolute", left: 9, top: 9, color: "var(--text-muted)" }} />
            <input
              className="input-ctrl"
              style={{ paddingLeft: 28, width: 220 }}
              placeholder="Filter samples or vouchers..."
              value={search}
              onChange={(e) => setSearch(e.target.value)}
            />
          </div>
          <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 12 }}>
            <span className="muted">Bulk Outgroup:</span>
            <select
              className="select-ctrl"
              data-testid="genomics-bulk-outgroup-select"
              style={{ padding: "4px 8px", fontSize: 12 }}
              value={bulkOutgroup}
              onChange={(e) => applyBulkOutgroup(e.target.value)}
            >
              <option value="">Select taxon...</option>
              {taxa.map((t) => <option key={t} value={t}>{t}</option>)}
            </select>
          </label>
        </div>

        <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
          <span className="muted mono-num" style={{ fontSize: 11.5 }}>
            <Users size={12} style={{ verticalAlign: "middle" }} /> {rows.length} samples · {linkedCount} linked · {outCount} outgroup
          </span>
          <button
            type="button"
            className="btn btn-primary"
            data-testid="genomics-save-sample-map-btn"
            disabled={props.busy}
            onClick={() => {
              setDirty(false);
              void props.onSaveSampleMap(rows);
            }}
          >
            <Check size={14} /> {dirty ? "Apply Sample Map*" : "Apply Sample Map"}
          </button>
        </div>
      </div>

      <div style={{ overflowX: "auto", border: "1px solid var(--border-subtle)", borderRadius: 10 }}>
        <table className="data-table" style={{ width: "100%", fontSize: 12 }}>
          <thead>
            <tr>
              <th>Sample ID</th>
              <th>Taxon</th>
              <th>Herbarium Voucher</th>
              <th>Ploidy</th>
              <th>Compartments</th>
              <th>Role</th>
            </tr>
          </thead>
          <tbody>
            {visible.map((r) => (
              <tr key={r.genetic_sample_id} data-testid={`sample-map-row-${r.genetic_sample_id}`}>
                <td className="mono-num" style={{ fontWeight: 600 }}>{r.genetic_sample_id}</td>
                <td>
                  <input
                    className="input-ctrl"
                    style={{ padding: "3px 7px", fontSize: 11.5, minWidth: 140 }}
                    value={r.species_standardized}
                    placeholder="Genus species"
                    onChange={(e) => patchRow(r.genetic_sample_id, { species_standardized: e.target.value })}
                  />
                </td>
                <td>
                  <div style={{ display: "flex", alignItems: "center", gap: 5 }}>
                    <input
                      className="input-ctrl mono-num"
                      style={{ padding: "3px 7px", fontSize: 11.5, width: 125 }}
                      value={r.catalogNumber}
                      placeholder="Optional barcode"
                      onChange={(e) => patchRow(r.genetic_sample_id, { catalogNumber: e.target.value })}
                    />
                    {r.voucher_match_confidence !== "none" && (
                      <span title={`Matched via ${r.voucher_match_method}`}>
                        <ShieldCheck size={13} color="var(--stream-pass)" />
                      </span>
                    )}
                  </div>
                </td>
                <td>
                  <input
                    className="input-ctrl mono-num"
                    type="number"
                    min={1}
                    max={16}
                    style={{ padding: "3px 6px", fontSize: 11.5, width: 58 }}
                    value={r.ploidy_level ?? ""}
                    placeholder="2x"
                    onChange={(e) => patchRow(r.genetic_sample_id, { ploidy_level: e.target.value ? Number(e.target.value) : null })}
                  />
                </td>
                <td className="muted" style={{ fontSize: 11 }}>{r.compartments}</td>
                <td>
                  <select
                    className="select-ctrl"
                    data-testid={`sample-role-${r.genetic_sample_id}`}
                    style={{ padding: "3px 7px", fontSize: 11.5 }}
                    value={r.role_in_run}
                    onChange={(e) => patchRow(r.genetic_sample_id, { role_in_run: e.target.value as GeneticSampleRecord["role_in_run"] })}
                  >
                    {ROLE_OPTIONS.map((opt) => <option key={opt.value} value={opt.value}>{opt.label}</option>)}
                  </select>
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
}
