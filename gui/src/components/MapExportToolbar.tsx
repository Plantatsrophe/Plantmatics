import { useState } from "react";
import { Download, FileSpreadsheet, Globe, Layers } from "lucide-react";
import { exportMapGis, getGisDownloadUrl } from "../api/mapsApi";
import type { GisExportFormat, GisExportResponse, MapVoucherPoint } from "../types/maps";

interface MapExportToolbarProps {
  vouchers: MapVoucherPoint[];
  activeGenus: string;
  studyExportsDir?: string;
  includeEooHulls: boolean;
  includeAooGrid: boolean;
  onToast?: (msg: string) => void;
}

function downloadDarwinCoreCsv(vouchers: MapVoucherPoint[], genus: string) {
  const cols = [
    "catalogNumber",
    "scientificName",
    "institutionCode",
    "stateProvince",
    "county",
    "decimalLatitude",
    "decimalLongitude",
    "coordinateUncertaintyInMeters",
    "typeStatus",
    "identificationVerificationStatus",
  ];
  const esc = (val: unknown) => `"${String(val ?? "").replace(/"/g, '""')}"`;
  const rows = [
    cols.join(","),
    ...vouchers.map((v) =>
      [
        v.catalogNumber,
        v.species_standardized,
        v.institutionCode || "",
        v.stateProvince || "",
        v.county || "",
        v.decimalLatitude,
        v.decimalLongitude,
        v.coordinateUncertaintyInMeters ?? "",
        v.is_type_specimen ? "Type" : "",
        v.triage_status || "",
      ]
        .map(esc)
        .join(","),
    ),
  ];
  const blob = new Blob([rows.join("\n") + "\n"], { type: "text/csv;charset=utf-8" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = `${genus.toLowerCase().replace(/[^a-z0-9]+/g, "_") || "plantmatics"}_dwc_filtered.csv`;
  a.click();
  URL.revokeObjectURL(url);
}

export function MapExportToolbar(props: MapExportToolbarProps) {
  const [busyFmt, setBusyFmt] = useState<string>("");
  const [lastExport, setLastExport] = useState<GisExportResponse | null>(null);

  async function handleExport(fmt: GisExportFormat) {
    setBusyFmt(fmt);
    try {
      const stem = `${props.activeGenus.toLowerCase().replace(/[^a-z0-9]+/g, "_") || "plantmatics"}_filtered_vouchers`;
      const res = await exportMapGis({
        format: fmt,
        vouchers: props.vouchers,
        include_eoo_hulls: props.includeEooHulls,
        include_aoo_grid: props.includeAooGrid,
        output_dir: props.studyExportsDir,
        filename_stem: stem,
      });
      setLastExport(res);
      props.onToast?.(`Exported ${res.n_vouchers} vouchers & ${res.n_hulls} EOO hull(s) -> ${res.filename}`);
    } catch (err) {
      props.onToast?.(`GIS export failed: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusyFmt("");
    }
  }

  return (
    <div
      data-testid="map-gis-export-toolbar"
      style={{
        display: "flex",
        alignItems: "center",
        justifyContent: "space-between",
        flexWrap: "wrap",
        gap: 6,
        marginTop: 6,
        paddingTop: 6,
        borderTop: "1px solid var(--border-subtle)",
      }}
    >
      <div style={{ display: "inline-flex", alignItems: "center", gap: 5, flexWrap: "wrap" }}>
        <span className="muted" style={{ fontSize: 11, fontWeight: 600 }}>GIS Export ({props.vouchers.length}):</span>
        <button
          type="button"
          className="btn"
          data-testid="map-export-gpkg-btn"
          disabled={Boolean(busyFmt) || props.vouchers.length === 0}
          style={{ padding: "3px 8px", fontSize: 11 }}
          onClick={() => void handleExport("gpkg")}
        >
          <Layers size={11} /> {busyFmt === "gpkg" ? "..." : "GeoPackage (.gpkg)"}
        </button>
        <button
          type="button"
          className="btn"
          data-testid="map-export-geojson-btn"
          disabled={Boolean(busyFmt) || props.vouchers.length === 0}
          style={{ padding: "3px 8px", fontSize: 11 }}
          onClick={() => void handleExport("geojson")}
        >
          <Globe size={11} /> {busyFmt === "geojson" ? "..." : "GeoJSON"}
        </button>
        <button
          type="button"
          className="btn"
          data-testid="map-export-kml-btn"
          disabled={Boolean(busyFmt) || props.vouchers.length === 0}
          style={{ padding: "3px 8px", fontSize: 11 }}
          onClick={() => void handleExport("kml")}
        >
          <Download size={11} /> {busyFmt === "kml" ? "..." : "KML"}
        </button>
        <button
          type="button"
          className="btn"
          data-testid="map-export-dwc-btn"
          disabled={props.vouchers.length === 0}
          style={{ padding: "3px 8px", fontSize: 11 }}
          onClick={() => {
            downloadDarwinCoreCsv(props.vouchers, props.activeGenus);
            props.onToast?.(`Exported ${props.vouchers.length} filtered vouchers as Darwin Core CSV.`);
          }}
        >
          <FileSpreadsheet size={11} /> DwC CSV
        </button>
      </div>

      {lastExport && (
        <a
          href={getGisDownloadUrl(lastExport.download_url)}
          download={lastExport.filename}
          data-testid="map-export-receipt"
          className="badge-pill"
          style={{ fontSize: 10.5, textDecoration: "none", color: "var(--accent-botanical)" }}
        >
          Saved {lastExport.filename} ({lastExport.n_vouchers} pts · {lastExport.n_hulls} hulls)
        </a>
      )}
    </div>
  );
}
