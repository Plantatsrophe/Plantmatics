import { useMemo } from "react";
import { Compass, Trash2 } from "lucide-react";
import type { MapBbox } from "../types/maps";
import { formatBboxText, parseBboxText } from "../utils/mapGeometry";
import { DynamicWorldMap } from "./DynamicWorldMap";

interface HarvesterBboxMapProps {
  bboxText: string;
  onChangeBbox: (nextText: string) => void;
}

const REGION_PRESETS: Array<{ id: string; label: string; bbox: MapBbox }> = [
  { id: "eastern_na", label: "Eastern NA", bbox: [-95.0, 24.5, -66.0, 49.0] },
  { id: "neotropics", label: "Andes / Brazil", bbox: [-82.0, -35.0, -34.0, 14.0] },
  { id: "europe", label: "Europe", bbox: [-11.0, 35.0, 32.0, 65.0] },
  { id: "australasia", label: "Australia & NZ", bbox: [112.0, -47.0, 179.0, -10.0] },
];

export function HarvesterBboxMap(props: HarvesterBboxMapProps) {
  const activeBbox = useMemo(() => parseBboxText(props.bboxText), [props.bboxText]);

  function applyBbox(next: MapBbox | null) {
    props.onChangeBbox(next ? formatBboxText(next) : "");
  }

  return (
    <div
      data-testid="harvester-bbox-map-card"
      style={{
        display: "grid",
        gap: 8,
        padding: 10,
        borderRadius: 10,
        border: "1px solid var(--border-subtle)",
        background: "var(--bg-canvas)",
      }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 6 }}>
        <span style={{ fontSize: 12, fontWeight: 600, display: "inline-flex", alignItems: "center", gap: 5 }}>
          <Compass size={13} color="var(--accent-botanical)" /> Interactive Geographic Search Box (Drag on Map)
        </span>
        <div style={{ display: "inline-flex", alignItems: "center", gap: 4, flexWrap: "wrap" }}>
          {REGION_PRESETS.map((p) => (
            <button
              key={p.id}
              type="button"
              className="chip"
              data-testid={`harvester-bbox-preset-${p.id}`}
              style={{ fontSize: 10.5, padding: "2px 7px" }}
              onClick={() => applyBbox(p.bbox)}
            >
              {p.label}
            </button>
          ))}
          {activeBbox && (
            <button
              type="button"
              className="btn"
              data-testid="harvester-bbox-clear-btn"
              style={{ padding: "2px 7px", fontSize: 10.5 }}
              onClick={() => applyBbox(null)}
            >
              <Trash2 size={10} /> Clear
            </button>
          )}
        </div>
      </div>

      <DynamicWorldMap
        vouchers={[]}
        activeBbox={activeBbox}
        defaultBounds={activeBbox || [-130, -48, 165, 65]}
        height={220}
        allowBboxDraw
        defaultBrushMode
        showLayerToggles={false}
        testId="harvester-bbox-map"
        onBboxChange={applyBbox}
      />

      <div className="muted" style={{ fontSize: 11 }}>
        {activeBbox
          ? `Active search extent: Lon [${activeBbox[0].toFixed(2)}°, ${activeBbox[2].toFixed(2)}°], Lat [${activeBbox[1].toFixed(2)}°, ${activeBbox[3].toFixed(2)}°]`
          : "Drag anywhere across the world map (or click a regional preset) to populate minLon,minLat,maxLon,maxLat automatically."}
      </div>
    </div>
  );
}
