import { useEffect, useMemo, useState } from "react";
import { Layers, Sparkles } from "lucide-react";
import { fetchRasterOverlay, fetchStudyRasters } from "../api/mapsApi";
import type { MapRasterOverlay, MapVoucherPoint, StudyRasterItem } from "../types/maps";
import type { EcologySessionResponse } from "../types/plantmatics";
import { DynamicWorldMap } from "./DynamicWorldMap";

interface EcologyRasterMapPanelProps {
  session: EcologySessionResponse | null;
  activeGenus: string;
  onToast?: (msg: string) => void;
}

const OKABE = ["#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00", "#56B4E9"];

export function EcologyRasterMapPanel(props: EcologyRasterMapPanelProps) {
  const [studyRasters, setStudyRasters] = useState<StudyRasterItem[]>([]);
  const [selectedRasterPath, setSelectedRasterPath] = useState<string>("");
  const [ramp, setRamp] = useState<"viridis" | "magma" | "botanical">("viridis");
  const [opacity, setOpacity] = useState<number>(0.72);
  const [overlay, setOverlay] = useState<MapRasterOverlay | null>(null);
  const [unavailableMsg, setUnavailableMsg] = useState<string>("");
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    let active = true;
    fetchStudyRasters()
      .then((res) => {
        if (!active) return;
        setStudyRasters(res.rasters || []);
        if (!selectedRasterPath && res.rasters?.length) {
          setSelectedRasterPath(res.rasters[0].path);
        }
      })
      .catch(() => {
        if (active) setStudyRasters([]);
      });
    return () => { active = false; };
  }, [props.session, props.activeGenus]);

  const rasterChoices = useMemo(() => {
    const byPath = new Map<string, { path: string; label: string }>();
    for (const r of studyRasters) {
      byPath.set(r.path, { path: r.path, label: `${r.label} (${r.category})` });
    }
    for (const f of props.session?.profile.files || []) {
      if (/\.(tif|tiff|asc|nc|png)$/i.test(f.filename) || f.format_id.includes("raster")) {
        if (!byPath.has(f.path)) byPath.set(f.path, { path: f.path, label: f.filename });
      }
    }
    return Array.from(byPath.values());
  }, [studyRasters, props.session]);

  const mapVouchers = useMemo<MapVoucherPoint[]>(() => {
    const occs = props.session?.occurrences || [];
    return occs
      .filter((o) => o.decimalLatitude !== null && o.decimalLongitude !== null && Number.isFinite(o.decimalLatitude) && Number.isFinite(o.decimalLongitude))
      .map((o) => ({
        catalogNumber: o.catalogNumber,
        species_standardized: o.species_standardized || props.activeGenus,
        decimalLatitude: o.decimalLatitude as number,
        decimalLongitude: o.decimalLongitude as number,
        coordinateUncertaintyInMeters: o.coordinateUncertaintyInMeters ?? undefined,
        is_type_specimen: Boolean(o.type_status),
        triage_status: o.quarantined ? "Likely_Misidentification" : "Confirmed_Species",
      }));
  }, [props.session, props.activeGenus]);

  const taxa = useMemo(() => Array.from(new Set(mapVouchers.map((v) => v.species_standardized))).sort(), [mapVouchers]);
  const colorOf = (tx: string) => OKABE[Math.max(0, taxa.indexOf(tx)) % OKABE.length];

  async function handleRenderOverlay(nextRamp = ramp, nextPath = selectedRasterPath) {
    setBusy(true);
    setUnavailableMsg("");
    try {
      const targetPath = nextPath || rasterChoices[0]?.path || "";
      const res = await fetchRasterOverlay({
        raster_path: targetPath || undefined,
        ramp: nextRamp,
        label: targetPath ? targetPath.split(/[\\/]/).pop() : `${props.activeGenus} Environmental Raster`,
      });
      if (res.available === false || !res.image_data_url) {
        setOverlay(null);
        const msg = res.reason || "No real GeoTIFF or ASCII raster is available yet. Stage rasters or run Step 05 Ecological Modeling.";
        setUnavailableMsg(msg);
        props.onToast?.(msg);
        return;
      }
      setOverlay(res);
      props.onToast?.(`Overlayed real ${res.label} (${res.width}x${res.height} px, ${res.ramp}).`);
    } catch (err) {
      props.onToast?.(`Could not render raster overlay: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  return (
    <div
      className="panel-card"
      data-testid="ecology-raster-map-panel"
      style={{ display: "grid", gap: 10, padding: 12, boxShadow: "none", background: "var(--bg-canvas)" }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8 }}>
        <strong style={{ fontSize: 13, display: "inline-flex", alignItems: "center", gap: 6 }}>
          <Layers size={14} color="var(--accent-botanical)" /> Real GeoTIFF &amp; Step 05 SDM Raster Map
        </strong>
        <div style={{ display: "inline-flex", alignItems: "center", gap: 6, flexWrap: "wrap" }}>
          <select
            className="select-ctrl"
            data-testid="ecology-raster-select"
            style={{ padding: "3px 8px", fontSize: 11.5 }}
            value={selectedRasterPath}
            onChange={(e) => setSelectedRasterPath(e.target.value)}
          >
            {rasterChoices.length === 0 ? (
              <option value="">No GeoTIFF layers staged yet</option>
            ) : (
              rasterChoices.map((f) => (
                <option key={f.path} value={f.path}>{f.label}</option>
              ))
            )}
          </select>
          <select
            className="select-ctrl"
            data-testid="ecology-ramp-select"
            style={{ padding: "3px 8px", fontSize: 11.5 }}
            value={ramp}
            onChange={(e) => {
              const r = e.target.value as "viridis" | "magma" | "botanical";
              setRamp(r);
              if (overlay) void handleRenderOverlay(r, selectedRasterPath);
            }}
          >
            <option value="viridis">Viridis</option>
            <option value="magma">Magma</option>
            <option value="botanical">Botanical</option>
          </select>
          <label style={{ display: "inline-flex", alignItems: "center", gap: 4, fontSize: 11 }} className="muted">
            Opacity {Math.round(opacity * 100)}%
            <input
              type="range"
              min={0.15}
              max={1}
              step={0.05}
              value={opacity}
              onChange={(e) => setOpacity(Number(e.target.value))}
              style={{ width: 68 }}
            />
          </label>
          <button
            type="button"
            className="btn btn-primary"
            data-testid="ecology-render-raster-btn"
            style={{ padding: "4px 10px", fontSize: 11.5 }}
            disabled={busy || rasterChoices.length === 0}
            onClick={() => void handleRenderOverlay()}
          >
            <Sparkles size={12} /> {busy ? "Rendering..." : "Overlay GeoTIFF"}
          </button>
          {overlay && (
            <button type="button" className="btn" style={{ padding: "4px 8px", fontSize: 11 }} onClick={() => setOverlay(null)}>
              Clear
            </button>
          )}
        </div>
      </div>

      {unavailableMsg && (
        <div className="muted" data-testid="ecology-raster-unavailable" style={{ fontSize: 11.5, padding: "6px 10px", borderRadius: 8, border: "1px dashed var(--border-subtle)" }}>
          {unavailableMsg}
        </div>
      )}

      <DynamicWorldMap
        vouchers={mapVouchers}
        colorOf={colorOf}
        height={255}
        showEooHullsDefault={mapVouchers.length >= 3}
        rasterOverlay={overlay && overlay.image_data_url ? overlay : null}
        rasterOpacity={opacity}
        testId="ecology-world-map"
      />

      {overlay && overlay.image_data_url && (
        <div className="muted" data-testid="ecology-raster-legend" style={{ fontSize: 11, display: "flex", justifyContent: "space-between", flexWrap: "wrap", gap: 6 }}>
          <span>Active layer: <strong>{overlay.label}</strong> ({overlay.source_kind})</span>
          <span className="mono-num">
            Range [{overlay.min_val != null ? overlay.min_val.toFixed(2) : "--"} - {overlay.max_val != null ? overlay.max_val.toFixed(2) : "--"}] • Bounds [{overlay.bounds.map((v) => v.toFixed(2)).join(", ")}]
          </span>
        </div>
      )}
    </div>
  );
}
