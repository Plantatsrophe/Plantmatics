import { useState } from "react";
import type { BasemapStyleId, MapBbox, MapRasterOverlay, MapVoucherPoint } from "../types/maps";
import {
  buildTaxonAooGridGeoJson,
  buildTaxonEooHullsGeoJson,
  buildUncertaintyCirclesGeoJson,
  isValidCoord,
} from "../utils/mapGeometry";
import {
  APPALACHIAN_PIEDMONT_ECOREGIONS,
  computeGlobalMapBounds,
  computeScaleBarKm,
  EASTERN_NA_BORDERS,
  OFFLINE_COASTLINES,
} from "../utils/offlineBasemap";

interface MapFallbackSvgProps {
  vouchers: MapVoucherPoint[];
  colorOf: (taxon: string) => string;
  selectedCatalog: string;
  brushedSet: Set<string> | null;
  basemapStyle: BasemapStyleId;
  showEcoregions: boolean;
  showEooHulls: boolean;
  showAooGrid: boolean;
  showUncertainty: boolean;
  brushMode: boolean;
  activeBbox: MapBbox | null;
  rasterOverlay?: MapRasterOverlay | null;
  rasterOpacity?: number;
  zoom: number;
  height: number;
  defaultBounds?: MapBbox;
  onHoverCatalog?: (cat: string) => void;
  onSelectCatalog?: (cat: string) => void;
  onBboxChange?: (bbox: MapBbox | null) => void;
}

const STYLE_BG: Record<BasemapStyleId, { water: string; land: string; stroke: string }> = {
  dark_carto: { water: "#111720", land: "rgba(92, 110, 128, 0.24)", stroke: "#3B4A5A" },
  light_carto: { water: "#DDEAF2", land: "#F4F7FA", stroke: "#94A3B8" },
  satellite: { water: "#0E1D2B", land: "rgba(44, 78, 56, 0.45)", stroke: "#4E6A58" },
  topo: { water: "#D6E8F0", land: "#E9E5D5", stroke: "#8C8470" },
  offline_vector: { water: "var(--plot-frame-bg)", land: "rgba(127, 140, 153, 0.16)", stroke: "var(--plot-axis)" },
};

export function MapFallbackSvg(props: MapFallbackSvgProps) {
  const [dragBox, setDragBox] = useState<{ x0: number; y0: number; x1: number; y1: number } | null>(null);
  const [dragging, setDragging] = useState(false);

  const valid = props.vouchers.filter((v) => isValidCoord(v.decimalLongitude, v.decimalLatitude));
  const autoBounds = computeGlobalMapBounds(
    valid.map((v) => v.decimalLongitude),
    valid.map((v) => v.decimalLatitude),
  );
  const baseMinLon = props.defaultBounds ? props.defaultBounds[0] : autoBounds.minLon;
  const baseMinLat = props.defaultBounds ? props.defaultBounds[1] : autoBounds.minLat;
  const baseMaxLon = props.defaultBounds ? props.defaultBounds[2] : autoBounds.maxLon;
  const baseMaxLat = props.defaultBounds ? props.defaultBounds[3] : autoBounds.maxLat;

  const midLon = (baseMinLon + baseMaxLon) / 2;
  const midLat = (baseMinLat + baseMaxLat) / 2;
  const minLon = midLon - (baseMaxLon - baseMinLon) / (2 * props.zoom);
  const maxLon = midLon + (baseMaxLon - baseMinLon) / (2 * props.zoom);
  const minLat = midLat - (baseMaxLat - baseMinLat) / (2 * props.zoom);
  const maxLat = midLat + (baseMaxLat - baseMinLat) / (2 * props.zoom);

  const W = 440;
  const H = 260;
  const padL = 24;
  const padR = 12;
  const padT = 12;
  const padB = 24;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const mx = (lon: number) => padL + ((lon - minLon) / Math.max(0.05, maxLon - minLon)) * plotW;
  const my = (lat: number) => padT + plotH - ((lat - minLat) / Math.max(0.05, maxLat - minLat)) * plotH;
  const invLon = (x: number) => minLon + ((x - padL) / plotW) * (maxLon - minLon);
  const invLat = (y: number) => minLat + ((padT + plotH - y) / plotH) * (maxLat - minLat);
  const toPts = (ring: Array<[number, number]>) => ring.map(([lo, la]) => `${mx(lo).toFixed(1)},${my(la).toFixed(1)}`).join(" ");

  const palette = STYLE_BG[props.basemapStyle] || STYLE_BG.offline_vector;
  const hulls = props.showEooHulls ? buildTaxonEooHullsGeoJson(valid, props.colorOf).features : [];
  const aooCells = props.showAooGrid ? buildTaxonAooGridGeoJson(valid, props.colorOf).features : [];
  const uncCircles = props.showUncertainty ? buildUncertaintyCirclesGeoJson(valid, props.colorOf, 18).features : [];
  const scaleBar = computeScaleBarKm(minLon, maxLon, midLat);

  function toSvgXY(e: React.MouseEvent<SVGSVGElement>): { x: number; y: number } {
    const r = e.currentTarget.getBoundingClientRect();
    return {
      x: ((e.clientX - r.left) / Math.max(1, r.width)) * W,
      y: ((e.clientY - r.top) / Math.max(1, r.height)) * H,
    };
  }

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`}
      data-testid="map-fallback-svg"
      style={{
        width: "100%",
        height: props.height,
        background: "var(--bg-canvas)",
        borderRadius: 10,
        cursor: props.brushMode ? "crosshair" : "default",
        userSelect: "none",
        display: "block",
      }}
      onMouseDown={(e) => {
        if (!props.brushMode && !e.shiftKey) return;
        const p = toSvgXY(e);
        setDragging(true);
        setDragBox({ x0: p.x, y0: p.y, x1: p.x, y1: p.y });
      }}
      onMouseMove={(e) => {
        if (!dragging) return;
        const p = toSvgXY(e);
        setDragBox((prev) => (prev ? { ...prev, x1: p.x, y1: p.y } : null));
      }}
      onMouseUp={() => {
        if (!dragging || !dragBox) return;
        setDragging(false);
        const x0 = Math.min(dragBox.x0, dragBox.x1);
        const x1 = Math.max(dragBox.x0, dragBox.x1);
        const y0 = Math.min(dragBox.y0, dragBox.y1);
        const y1 = Math.max(dragBox.y0, dragBox.y1);
        setDragBox(null);
        if (x1 - x0 >= 8 && y1 - y0 >= 8) {
          props.onBboxChange?.([
            Number(invLon(x0).toFixed(4)),
            Number(invLat(y1).toFixed(4)),
            Number(invLon(x1).toFixed(4)),
            Number(invLat(y0).toFixed(4)),
          ]);
        }
      }}
      onMouseLeave={() => {
        if (dragging) {
          setDragging(false);
          setDragBox(null);
        }
      }}
    >
      <defs>
        <clipPath id="pm-fallback-map-clip">
          <rect x={padL} y={padT} width={plotW} height={plotH} rx="6" />
        </clipPath>
      </defs>
      <rect x={padL} y={padT} width={plotW} height={plotH} fill={palette.water} stroke={palette.stroke} strokeOpacity="0.45" rx="6" />
      <g clipPath="url(#pm-fallback-map-clip)">
        {OFFLINE_COASTLINES.map((ring, idx) => (
          <polygon key={`c-${idx}`} points={toPts(ring)} fill={palette.land} stroke={palette.stroke} strokeWidth="0.95" />
        ))}
        {props.showEcoregions && autoBounds.isNorthAmerica && APPALACHIAN_PIEDMONT_ECOREGIONS.map((eco) => (
          <polygon key={eco.name} points={toPts(eco.ring)} fill={eco.color} />
        ))}
        {autoBounds.isNorthAmerica && EASTERN_NA_BORDERS.map((line, idx) => (
          <polyline key={`b-${idx}`} points={toPts(line)} fill="none" stroke={palette.stroke} strokeOpacity="0.45" strokeWidth="0.8" strokeDasharray="3 2" />
        ))}
        {props.rasterOverlay?.image_data_url && (
          <image
            href={props.rasterOverlay.image_data_url}
            x={mx(props.rasterOverlay.bounds[0])}
            y={my(props.rasterOverlay.bounds[3])}
            width={Math.max(4, mx(props.rasterOverlay.bounds[2]) - mx(props.rasterOverlay.bounds[0]))}
            height={Math.max(4, my(props.rasterOverlay.bounds[1]) - my(props.rasterOverlay.bounds[3]))}
            opacity={props.rasterOpacity ?? 0.72}
            preserveAspectRatio="none"
          />
        )}
        {hulls.map((h, i) => (
          <polygon
            key={`hull-${i}`}
            points={toPts((h.geometry.coordinates as Array<Array<[number, number]>>)[0])}
            fill={String(h.properties.color)}
            fillOpacity="0.16"
            stroke={String(h.properties.color)}
            strokeWidth="1.4"
            strokeDasharray="4 2"
          />
        ))}
        {aooCells.map((c, i) => (
          <polygon
            key={`aoo-${i}`}
            points={toPts((c.geometry.coordinates as Array<Array<[number, number]>>)[0])}
            fill={String(c.properties.color)}
            fillOpacity="0.28"
            stroke={String(c.properties.color)}
            strokeWidth="0.9"
          />
        ))}
        {uncCircles.map((u, i) => (
          <polygon
            key={`unc-${i}`}
            points={toPts((u.geometry.coordinates as Array<Array<[number, number]>>)[0])}
            fill="rgba(216, 169, 91, 0.14)"
            stroke="#D8A95B"
            strokeOpacity="0.65"
            strokeWidth="0.8"
          />
        ))}
        {props.activeBbox && (
          <rect
            x={mx(props.activeBbox[0])}
            y={my(props.activeBbox[3])}
            width={Math.max(2, mx(props.activeBbox[2]) - mx(props.activeBbox[0]))}
            height={Math.max(2, my(props.activeBbox[1]) - my(props.activeBbox[3]))}
            fill="rgba(63, 163, 122, 0.16)"
            stroke="#3FA37A"
            strokeWidth="1.6"
            strokeDasharray="5 3"
          />
        )}
        {dragBox && (
          <rect
            x={Math.min(dragBox.x0, dragBox.x1)}
            y={Math.min(dragBox.y0, dragBox.y1)}
            width={Math.abs(dragBox.x1 - dragBox.x0)}
            height={Math.abs(dragBox.y1 - dragBox.y0)}
            fill="rgba(63, 163, 122, 0.22)"
            stroke="#3FA37A"
            strokeWidth="1.6"
          />
        )}
        {valid.slice(0, 2500).map((v) => {
          const sel = v.catalogNumber === props.selectedCatalog;
          const dimmed = Boolean(props.brushedSet && !props.brushedSet.has(v.catalogNumber));
          const col = props.colorOf(v.species_standardized);
          const cx = mx(v.decimalLongitude);
          const cy = my(v.decimalLatitude);
          const isMisid = v.triage_status === "Likely_Misidentification";
          return (
            <g
              key={v.catalogNumber}
              style={{ cursor: "pointer", opacity: dimmed ? 0.2 : 1 }}
              onMouseEnter={() => props.onHoverCatalog?.(v.catalogNumber)}
              onMouseLeave={() => props.onHoverCatalog?.("")}
              onClick={() => props.onSelectCatalog?.(v.catalogNumber)}
            >
              {sel && <circle cx={cx} cy={cy} r="9.5" fill="none" stroke="var(--text-primary)" strokeWidth="1.8" />}
              {v.is_type_specimen && (
                <text x={cx} y={cy + 3.5} textAnchor="middle" fill="#F2C94C" stroke="#111" strokeWidth="0.3" fontSize="12">★</text>
              )}
              {!v.is_type_specimen && (
                <circle cx={cx} cy={cy} r="4.8" fill={isMisid ? "#D55E00" : col} fillOpacity={isMisid ? 0.9 : 0.78} stroke={isMisid ? "#FFF" : "#0B0E11"} strokeWidth="1.2" />
              )}
            </g>
          );
        })}
      </g>
      <g transform={`translate(${padL + 10}, ${H - padB - 10})`}>
        <line x1="0" y1="0" x2={scaleBar.widthFraction * 220} y2="0" stroke="var(--plot-label)" strokeWidth="2" />
        <text x="0" y="-4" fill="var(--plot-label)" fontSize="9" fontFamily="monospace">{scaleBar.km} km</text>
      </g>
      <text x={W / 2} y={H - 6} textAnchor="middle" fill="var(--plot-label)" fontSize="9.5" fontFamily="sans-serif">
        {autoBounds.regionLabel} • {props.basemapStyle.replace("_", " ")}
      </text>
    </svg>
  );
}
