import { useState } from "react";
import { CheckCircle2, FileSpreadsheet, FolderOpen, Table2 } from "lucide-react";
import {
  studyIntakeHpcApi,
  type ByoTableDraft,
  type ByoTablePreviewResponse,
} from "../api/studyIntakeHpcApi";

interface ByoTableMapperPanelProps {
  value: ByoTableDraft | null;
  onChange: (next: ByoTableDraft | null) => void;
}

const FIELD_LABELS: Array<{ key: string; label: string }> = [
  { key: "catalogNumber", label: "Catalog / Barcode" },
  { key: "taxon", label: "Taxon / Scientific Name" },
  { key: "latitude", label: "Latitude" },
  { key: "longitude", label: "Longitude" },
  { key: "date", label: "Collection Date" },
  { key: "herbarium", label: "Herbarium Code" },
  { key: "image_filename", label: "Image Filename" },
];

export function ByoTableMapperPanel(props: ByoTableMapperPanelProps) {
  const [preview, setPreview] = useState<ByoTablePreviewResponse | null>(null);
  const [mapping, setMapping] = useState<Record<string, string>>({});
  const [rawContent, setRawContent] = useState<{ text?: string; b64?: string; path?: string }>({});
  const [imageFolder, setImageFolder] = useState("");
  const [filterToScope, setFilterToScope] = useState(false);
  const [error, setError] = useState("");
  const [busy, setBusy] = useState(false);

  function syncParent(
    prevObj: ByoTablePreviewResponse,
    nextMap: Record<string, string>,
    raw: { text?: string; b64?: string; path?: string },
    folder: string,
    filterScope: boolean,
  ) {
    props.onChange({
      filename: prevObj.filename,
      content_text: raw.text,
      content_base64: raw.b64,
      file_path: raw.path,
      column_mapping: nextMap,
      image_folder: folder.trim() || undefined,
      filter_to_study_scope: filterScope,
      n_rows: prevObj.n_rows,
    });
  }

  async function handleFileSelect(file: File | null) {
    if (!file) return;
    setBusy(true);
    setError("");
    try {
      const isXlsx = file.name.toLowerCase().endsWith(".xlsx");
      let raw: { text?: string; b64?: string } = {};
      if (isXlsx) {
        const bytes = new Uint8Array(await file.arrayBuffer());
        let bin = "";
        for (let i = 0; i < bytes.length; i += 1) bin += String.fromCharCode(bytes[i]);
        raw = { b64: btoa(bin) };
      } else {
        raw = { text: await file.text() };
      }
      const res = await studyIntakeHpcApi.previewVoucherTable({
        filename: file.name,
        content_text: raw.text,
        content_base64: raw.b64,
      });
      setPreview(res);
      setMapping(res.suggested_mapping);
      setRawContent(raw);
      syncParent(res, res.suggested_mapping, raw, imageFolder, filterToScope);
    } catch (err) {
      setError(err instanceof Error ? err.message : "Could not parse voucher spreadsheet.");
    } finally {
      setBusy(false);
    }
  }

  function updateField(field: string, colName: string) {
    const next = { ...mapping, [field]: colName };
    setMapping(next);
    if (preview) syncParent(preview, next, rawContent, imageFolder, filterToScope);
  }

  function updateFolder(nextFolder: string) {
    setImageFolder(nextFolder);
    if (preview) syncParent(preview, mapping, rawContent, nextFolder, filterToScope);
  }

  function updateFilterScope(checked: boolean) {
    setFilterToScope(checked);
    if (preview) syncParent(preview, mapping, rawContent, imageFolder, checked);
  }

  return (
    <div
      className="panel-card"
      data-testid="byo-table-mapper-panel"
      style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 10 }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
        <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
          <FileSpreadsheet size={15} color="var(--accent-botanical)" />
          <strong style={{ fontSize: 12.5 }}>BYO Voucher Spreadsheet & Column Mapper (.csv / .tsv / .xlsx)</strong>
        </div>
        <label className="btn" style={{ padding: "4px 10px", fontSize: 11.5, cursor: "pointer" }}>
          <Table2 size={12} /> {busy ? "Parsing..." : preview ? "Replace Table" : "Load CSV / TSV / XLSX"}
          <input
            type="file"
            accept=".csv,.tsv,.tab,.xlsx"
            data-testid="byo-table-file-input"
            style={{ display: "none" }}
            onChange={(e) => void handleFileSelect(e.target.files?.[0] || null)}
          />
        </label>
      </div>

      {error && (
        <div className="guardrail-banner err" style={{ marginBottom: 0, fontSize: 11.5 }}>
          {error}
        </div>
      )}

      {preview && (
        <>
          <div className="guardrail-banner ok" data-testid="byo-table-summary" style={{ marginBottom: 0, padding: "6px 10px", fontSize: 11.5 }}>
            <CheckCircle2 size={13} />
            <span>
              Loaded <strong>{preview.filename}</strong> ({preview.format.toUpperCase()} • {preview.n_rows} voucher row{preview.n_rows === 1 ? "" : "s"} • {preview.headers.length} columns detected)
            </span>
          </div>

          <div className="grid-2" style={{ gap: 8 }}>
            {FIELD_LABELS.map((f) => (
              <label key={f.key} style={{ display: "grid", gap: 3 }}>
                <span className="muted" style={{ fontSize: 11 }}>{f.label}</span>
                <select
                  className="select-ctrl"
                  data-testid={`byo-map-${f.key}`}
                  value={mapping[f.key] || ""}
                  onChange={(e) => updateField(f.key, e.target.value)}
                >
                  <option value="">-- Unmapped --</option>
                  {preview.headers.map((h) => (
                    <option key={h} value={h}>{h}</option>
                  ))}
                </select>
              </label>
            ))}

            <label style={{ display: "grid", gap: 3 }}>
              <span className="muted" style={{ fontSize: 11, display: "inline-flex", alignItems: "center", gap: 4 }}>
                <FolderOpen size={11} /> Local Scan Folder (optional auto-match)
              </span>
              <input
                className="input-ctrl"
                data-testid="byo-image-folder-input"
                placeholder="/path/to/herbarium_scans/"
                value={imageFolder}
                onChange={(e) => updateFolder(e.target.value)}
              />
            </label>
          </div>

          <label style={{ display: "inline-flex", alignItems: "center", gap: 7, fontSize: 11.5, cursor: "pointer" }} className="muted">
            <input
              type="checkbox"
              data-testid="byo-filter-scope-checkbox"
              checked={filterToScope}
              onChange={(e) => updateFilterScope(e.target.checked)}
            />
            <span>Filter spreadsheet rows to study Species &amp; Geographic Scope on import (unchecked keeps all rows and flags out-of-scope records for preflight)</span>
          </label>

          {preview.sample_rows.length > 0 && (
            <div style={{ overflowX: "auto", maxHeight: 118, border: "1px solid var(--border-subtle)", borderRadius: 8 }}>
              <table className="data-table" style={{ fontSize: 11 }}>
                <thead>
                  <tr>
                    {preview.headers.slice(0, 6).map((h) => (
                      <th key={h}>{h}</th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {preview.sample_rows.slice(0, 3).map((row, idx) => (
                    <tr key={idx}>
                      {preview.headers.slice(0, 6).map((h) => (
                        <td key={h}>{row[h] || ""}</td>
                      ))}
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
        </>
      )}
    </div>
  );
}
