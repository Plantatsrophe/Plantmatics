import type { StyleSpecification } from "maplibre-gl";
import { getMapTileUrlTemplate } from "../api/mapsApi";
import type { BasemapStyleId } from "../types/maps";
import { buildOfflineVectorGeoJson } from "./mapGeometry";

export function detectThemeBasemap(): BasemapStyleId {
  if (typeof document === "undefined") return "dark_carto";
  const theme = document.documentElement.dataset.theme || "";
  return theme.startsWith("light") ? "light_carto" : "dark_carto";
}

export function buildMapLibreStyle(styleId: BasemapStyleId): StyleSpecification {
  const offline = buildOfflineVectorGeoJson();
  const isLight = styleId === "light_carto" || styleId === "topo";
  const sources: StyleSpecification["sources"] = {
    "pm-coast": { type: "geojson", data: offline.coastlines as never },
    "pm-borders": { type: "geojson", data: offline.borders as never },
    "pm-ecoregions": { type: "geojson", data: offline.ecoregions as never },
    "pm-hulls": { type: "geojson", data: { type: "FeatureCollection", features: [] } },
    "pm-aoo": { type: "geojson", data: { type: "FeatureCollection", features: [] } },
    "pm-unc": { type: "geojson", data: { type: "FeatureCollection", features: [] } },
    "pm-bbox": { type: "geojson", data: { type: "FeatureCollection", features: [] } },
    "pm-vouchers": { type: "geojson", data: { type: "FeatureCollection", features: [] } },
  };
  const layers: StyleSpecification["layers"] = [
    { id: "pm-bg", type: "background", paint: { "background-color": isLight ? "#DDEAF2" : "#111720" } },
    {
      id: "pm-coast-fill",
      type: "fill",
      source: "pm-coast",
      paint: { "fill-color": isLight ? "#EEF3F7" : "#1D2632", "fill-opacity": styleId === "offline_vector" ? 1 : 0.65 },
    },
    {
      id: "pm-coast-line",
      type: "line",
      source: "pm-coast",
      paint: { "line-color": isLight ? "#94A3B8" : "#3B4A5A", "line-width": 0.9 },
    },
  ];
  if (styleId !== "offline_vector") {
    sources["pm-raster-tiles"] = {
      type: "raster",
      tiles: [getMapTileUrlTemplate(styleId)],
      tileSize: 256,
      maxzoom: styleId === "satellite" || styleId === "topo" ? 17 : 18,
      attribution: styleId === "satellite" ? "© Esri World Imagery" : styleId === "topo" ? "© OpenTopoMap / OSM" : "© CARTO · © OpenStreetMap",
    };
    layers.push({ id: "pm-tiles-layer", type: "raster", source: "pm-raster-tiles" });
  }
  layers.push(
    { id: "pm-ecoregions-layer", type: "fill", source: "pm-ecoregions", paint: { "fill-color": ["get", "color"], "fill-opacity": 0.32 } },
    { id: "pm-borders-layer", type: "line", source: "pm-borders", paint: { "line-color": "#64748B", "line-opacity": 0.45, "line-dasharray": [3, 2] } },
    { id: "pm-hulls-fill", type: "fill", source: "pm-hulls", paint: { "fill-color": ["get", "color"], "fill-opacity": 0.16 } },
    { id: "pm-hulls-line", type: "line", source: "pm-hulls", paint: { "line-color": ["get", "color"], "line-width": 1.8, "line-dasharray": [4, 2] } },
    { id: "pm-aoo-fill", type: "fill", source: "pm-aoo", paint: { "fill-color": ["get", "color"], "fill-opacity": 0.28 } },
    { id: "pm-aoo-line", type: "line", source: "pm-aoo", paint: { "line-color": ["get", "color"], "line-width": 1 } },
    { id: "pm-unc-fill", type: "fill", source: "pm-unc", paint: { "fill-color": "#D8A95B", "fill-opacity": 0.12 } },
    { id: "pm-unc-line", type: "line", source: "pm-unc", paint: { "line-color": "#D8A95B", "line-width": 1, "line-opacity": 0.65 } },
    { id: "pm-bbox-fill", type: "fill", source: "pm-bbox", paint: { "fill-color": "#3FA37A", "fill-opacity": 0.15 } },
    { id: "pm-bbox-line", type: "line", source: "pm-bbox", paint: { "line-color": "#3FA37A", "line-width": 2, "line-dasharray": [4, 2] } },
    {
      id: "pm-voucher-selected",
      type: "circle",
      source: "pm-vouchers",
      filter: ["==", ["get", "selected"], 1],
      paint: { "circle-radius": 11, "circle-color": "transparent", "circle-stroke-color": "#FFFFFF", "circle-stroke-width": 2.4 },
    },
    {
      id: "pm-voucher-pts",
      type: "circle",
      source: "pm-vouchers",
      paint: {
        "circle-radius": ["case", ["==", ["get", "is_type"], 1], 7.5, ["==", ["get", "is_misid"], 1], 6.2, 5.2],
        "circle-color": ["case", ["==", ["get", "is_misid"], 1], "#D55E00", ["get", "color"]],
        "circle-opacity": ["case", ["==", ["get", "dimmed"], 1], 0.18, 0.9],
        "circle-stroke-color": ["case", ["==", ["get", "is_type"], 1], "#F2C94C", "#0B0E11"],
        "circle-stroke-width": ["case", ["==", ["get", "is_type"], 1], 2.5, 1.3],
      },
    },
  );
  return { version: 8, sources, layers };
}
