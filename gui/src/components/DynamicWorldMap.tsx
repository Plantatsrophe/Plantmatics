import { useEffect, useMemo, useRef, useState } from "react";
import * as maplibregl from "maplibre-gl";
import type { GeoJSONSource, ImageSource, MapLayerMouseEvent, StyleSpecification } from "maplibre-gl";
import "maplibre-gl/dist/maplibre-gl.css";
import { BoxSelect, Globe2, RotateCcw, ZoomIn, ZoomOut } from "lucide-react";
import { getMapTileUrlTemplate } from "../api/mapsApi";
import type { BasemapStyleId, MapBbox, MapRasterOverlay, MapVoucherPoint } from "../types/maps";
import {
  buildBboxPolygonGeoJson,
  buildOfflineVectorGeoJson,
  buildTaxonAooGridGeoJson,
  buildTaxonEooHullsGeoJson,
  buildUncertaintyCirclesGeoJson,
  buildVoucherGeoJson,
  isValidCoord,
} from "../utils/mapGeometry";
import { computeGlobalMapBounds } from "../utils/offlineBasemap";
import { MapFallbackSvg } from "./MapFallbackSvg";

export interface DynamicWorldMapProps {
  vouchers?: MapVoucherPoint[];
  colorOf?: (taxon: string) => string;
  selectedCatalog?: string;
  brushedSet?: Set<string> | null;
  activeBbox?: MapBbox | null;
  defaultBounds?: MapBbox;
  height?: number;
  initialStyle?: BasemapStyleId;
  allowBboxDraw?: boolean;
  defaultBrushMode?: boolean;
  showLayerToggles?: boolean;
  showEooHullsDefault?: boolean;
  showAooGridDefault?: boolean;
  showUncertaintyDefault?: boolean;
  rasterOverlay?: MapRasterOverlay | null;
  rasterOpacity?: number;
  testId?: string;
  onHoverCatalog?: (cat: string) => void;
  onSelectCatalog?: (cat: string) => void;
  onBboxChange?: (bbox: MapBbox | null) => void;
  onLayerStateChange?: (st: { showEooHulls: boolean; showAooGrid: boolean; showUncertainty: boolean }) => void;
}

const BASEMAP_BUTTONS: Array<{ id: BasemapStyleId; label: string }> = [
  { id: "dark_carto", label: "Dark" },
  { id: "light_carto", label: "Light" },
  { id: "satellite", label: "Satellite" },
  { id: "topo", label: "Topo" },
  { id: "offline_vector", label: "Offline" },
];

function detectThemeBasemap(): BasemapStyleId {
  if (typeof document === "undefined") return "dark_carto";
  return document.documentElement.dataset.theme === "light" ? "light_carto" : "dark_carto";
}

function hasWebGlSupport(): boolean {
  if (typeof document === "undefined") return false;
  try {
    const c = document.createElement("canvas");
    return Boolean(c.getContext("webgl2") || c.getContext("webgl"));
  } catch {
    return false;
  }
}

function buildMapLibreStyle(styleId: BasemapStyleId): StyleSpecification {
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

export function DynamicWorldMap(props: DynamicWorldMapProps) {
  const vouchers = props.vouchers ?? [];
  const colorOf = props.colorOf ?? (() => "#3FA37A");
  const height = props.height ?? 290;

  const [userChoseStyle, setUserChoseStyle] = useState(Boolean(props.initialStyle));
  const [basemapStyle, setBasemapStyle] = useState<BasemapStyleId>(props.initialStyle || detectThemeBasemap());
  const [showEcoregions, setShowEcoregions] = useState(true);
  const [showEooHulls, setShowEooHulls] = useState(Boolean(props.showEooHullsDefault));
  const [showAooGrid, setShowAooGrid] = useState(Boolean(props.showAooGridDefault));
  const [showUncertainty, setShowUncertainty] = useState(Boolean(props.showUncertaintyDefault));
  const [brushMode, setBrushMode] = useState(Boolean(props.defaultBrushMode));
  const [webglOk, setWebglOk] = useState<boolean>(() => hasWebGlSupport());
  const [fallbackZoom, setFallbackZoom] = useState(1);
  const [hoverInfo, setHoverInfo] = useState<{ voucher: MapVoucherPoint; x: number; y: number } | null>(null);
  const [dragRect, setDragRect] = useState<{ x0: number; y0: number; x1: number; y1: number } | null>(null);

  const containerRef = useRef<HTMLDivElement | null>(null);
  const mapRef = useRef<maplibregl.Map | null>(null);
  const dragStartRef = useRef<{ x: number; y: number } | null>(null);
  const voucherByCat = useMemo(() => new Map(vouchers.map((v) => [v.catalogNumber, v])), [vouchers]);

  useEffect(() => {
    props.onLayerStateChange?.({ showEooHulls, showAooGrid, showUncertainty });
  }, [showEooHulls, showAooGrid, showUncertainty]);

  useEffect(() => {
    if (userChoseStyle || typeof MutationObserver === "undefined") return;
    const obs = new MutationObserver(() => setBasemapStyle(detectThemeBasemap()));
    obs.observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
    return () => obs.disconnect();
  }, [userChoseStyle]);

  const initialBounds = useMemo<MapBbox>(() => {
    if (props.defaultBounds) return props.defaultBounds;
    const valid = vouchers.filter((v) => isValidCoord(v.decimalLongitude, v.decimalLatitude));
    const b = computeGlobalMapBounds(valid.map((v) => v.decimalLongitude), valid.map((v) => v.decimalLatitude));
    return [b.minLon, b.minLat, b.maxLon, b.maxLat];
  }, [props.defaultBounds, vouchers]);

  const voucherGeo = useMemo(
    () => buildVoucherGeoJson(vouchers, colorOf, props.selectedCatalog || "", props.brushedSet || null),
    [vouchers, colorOf, props.selectedCatalog, props.brushedSet],
  );
  const hullsGeo = useMemo(
    () => (showEooHulls ? buildTaxonEooHullsGeoJson(vouchers, colorOf) : { type: "FeatureCollection" as const, features: [] }),
    [showEooHulls, vouchers, colorOf],
  );
  const aooGeo = useMemo(
    () => (showAooGrid ? buildTaxonAooGridGeoJson(vouchers, colorOf) : { type: "FeatureCollection" as const, features: [] }),
    [showAooGrid, vouchers, colorOf],
  );
  const uncGeo = useMemo(
    () => (showUncertainty ? buildUncertaintyCirclesGeoJson(vouchers, colorOf) : { type: "FeatureCollection" as const, features: [] }),
    [showUncertainty, vouchers, colorOf],
  );
  const bboxGeo = useMemo(() => buildBboxPolygonGeoJson(props.activeBbox || null), [props.activeBbox]);

  const syncMapSources = (map: maplibregl.Map) => {
    if (!map.isStyleLoaded()) return;
    (map.getSource("pm-vouchers") as GeoJSONSource | undefined)?.setData(voucherGeo as never);
    (map.getSource("pm-hulls") as GeoJSONSource | undefined)?.setData(hullsGeo as never);
    (map.getSource("pm-aoo") as GeoJSONSource | undefined)?.setData(aooGeo as never);
    (map.getSource("pm-unc") as GeoJSONSource | undefined)?.setData(uncGeo as never);
    (map.getSource("pm-bbox") as GeoJSONSource | undefined)?.setData(bboxGeo as never);
    if (map.getLayer("pm-ecoregions-layer")) {
      map.setLayoutProperty("pm-ecoregions-layer", "visibility", showEcoregions ? "visible" : "none");
    }
    const existingRaster = map.getSource("pm-sdm-raster") as ImageSource | undefined;
    if (props.rasterOverlay) {
      const [w, s, e, n] = props.rasterOverlay.bounds;
      const coords: [[number, number], [number, number], [number, number], [number, number]] = [[w, n], [e, n], [e, s], [w, s]];
      if (existingRaster) {
        existingRaster.updateImage({ url: props.rasterOverlay.image_data_url, coordinates: coords });
      } else {
        map.addSource("pm-sdm-raster", { type: "image", url: props.rasterOverlay.image_data_url, coordinates: coords });
        map.addLayer(
          { id: "pm-sdm-raster-layer", type: "raster", source: "pm-sdm-raster", paint: { "raster-opacity": props.rasterOpacity ?? 0.72 } },
          "pm-hulls-fill",
        );
      }
      if (map.getLayer("pm-sdm-raster-layer")) {
        map.setPaintProperty("pm-sdm-raster-layer", "raster-opacity", props.rasterOpacity ?? 0.72);
      }
    } else if (existingRaster) {
      if (map.getLayer("pm-sdm-raster-layer")) map.removeLayer("pm-sdm-raster-layer");
      map.removeSource("pm-sdm-raster");
    }
  };

  useEffect(() => {
    if (!webglOk || !containerRef.current) return;
    let map: maplibregl.Map;
    try {
      map = new maplibregl.Map({
        container: containerRef.current,
        style: buildMapLibreStyle(basemapStyle),
        bounds: [
          [initialBounds[0], initialBounds[1]],
          [initialBounds[2], initialBounds[3]],
        ],
        fitBoundsOptions: { padding: 26, maxZoom: 9 },
        attributionControl: false,
      });
    } catch {
      setWebglOk(false);
      return;
    }
    mapRef.current = map;
    map.on("load", () => syncMapSources(map));
    map.on("error", (ev: { error?: { message?: string } }) => {
      const msg = String(ev?.error?.message || "");
      if (msg.toLowerCase().includes("webgl")) setWebglOk(false);
    });
    map.on("mousemove", "pm-voucher-pts", (e: MapLayerMouseEvent) => {
      map.getCanvas().style.cursor = "pointer";
      const cat = String(e.features?.[0]?.properties?.catalogNumber || "");
      if (cat) {
        props.onHoverCatalog?.(cat);
        const v = voucherByCat.get(cat);
        if (v) setHoverInfo({ voucher: v, x: e.point.x, y: e.point.y });
      }
    });
    map.on("mouseleave", "pm-voucher-pts", () => {
      map.getCanvas().style.cursor = brushMode ? "crosshair" : "";
      props.onHoverCatalog?.("");
      setHoverInfo(null);
    });
    map.on("click", "pm-voucher-pts", (e: MapLayerMouseEvent) => {
      const cat = String(e.features?.[0]?.properties?.catalogNumber || "");
      if (cat) props.onSelectCatalog?.(cat);
    });
    return () => {
      map.remove();
      mapRef.current = null;
    };
  }, [webglOk]);

  useEffect(() => {
    const map = mapRef.current;
    if (!map) return;
    map.setStyle(buildMapLibreStyle(basemapStyle));
    map.once("style.load", () => syncMapSources(map));
  }, [basemapStyle]);

  useEffect(() => {
    const map = mapRef.current;
    if (map) syncMapSources(map);
  }, [voucherGeo, hullsGeo, aooGeo, uncGeo, bboxGeo, showEcoregions, props.rasterOverlay, props.rasterOpacity]);

  useEffect(() => {
    const map = mapRef.current;
    if (!map) return;
    if (brushMode) map.dragPan.disable();
    else map.dragPan.enable();
  }, [brushMode]);

  function handleResetView() {
    setFallbackZoom(1);
    mapRef.current?.fitBounds(
      [[initialBounds[0], initialBounds[1]], [initialBounds[2], initialBounds[3]]],
      { padding: 26, maxZoom: 9, duration: 350 },
    );
  }

  function handleOverlayMouseDown(e: React.MouseEvent<HTMLDivElement>) {
    if (!props.allowBboxDraw || (!brushMode && !e.shiftKey) || !mapRef.current) return;
    const rect = e.currentTarget.getBoundingClientRect();
    const x = e.clientX - rect.left;
    const y = e.clientY - rect.top;
    dragStartRef.current = { x, y };
    setDragRect({ x0: x, y0: y, x1: x, y1: y });
  }

  function handleOverlayMouseMove(e: React.MouseEvent<HTMLDivElement>) {
    if (!dragStartRef.current) return;
    const rect = e.currentTarget.getBoundingClientRect();
    setDragRect({ x0: dragStartRef.current.x, y0: dragStartRef.current.y, x1: e.clientX - rect.left, y1: e.clientY - rect.top });
  }

  function handleOverlayMouseUp() {
    const map = mapRef.current;
    if (!dragStartRef.current || !dragRect || !map) {
      dragStartRef.current = null;
      setDragRect(null);
      return;
    }
    const x0 = Math.min(dragRect.x0, dragRect.x1);
    const x1 = Math.max(dragRect.x0, dragRect.x1);
    const y0 = Math.min(dragRect.y0, dragRect.y1);
    const y1 = Math.max(dragRect.y0, dragRect.y1);
    dragStartRef.current = null;
    setDragRect(null);
    if (x1 - x0 >= 10 && y1 - y0 >= 10) {
      const sw = map.unproject([x0, y1]);
      const ne = map.unproject([x1, y0]);
      props.onBboxChange?.([Number(sw.lng.toFixed(4)), Number(sw.lat.toFixed(4)), Number(ne.lng.toFixed(4)), Number(ne.lat.toFixed(4))]);
    }
  }

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 6 }}>
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 6 }}>
        <div style={{ display: "inline-flex", alignItems: "center", gap: 3, flexWrap: "wrap" }} data-testid="map-basemap-switcher">
          <Globe2 size={13} color="var(--accent-botanical)" style={{ marginRight: 2 }} />
          {BASEMAP_BUTTONS.map((b) => (
            <button
              key={b.id}
              type="button"
              className={`chip ${basemapStyle === b.id ? "active" : ""}`}
              data-testid={`basemap-btn-${b.id}`}
              style={{ fontSize: 10.5, padding: "2px 7px" }}
              onClick={() => {
                setUserChoseStyle(true);
                setBasemapStyle(b.id);
              }}
            >
              {b.label}
            </button>
          ))}
        </div>

        <div style={{ display: "inline-flex", alignItems: "center", gap: 4, flexWrap: "wrap" }}>
          {props.showLayerToggles !== false && (
            <>
              <button type="button" className={`chip ${showEcoregions ? "active" : ""}`} data-testid="map-ecoregion-toggle" style={{ fontSize: 10.5, padding: "2px 7px" }} onClick={() => setShowEcoregions((v) => !v)}>
                Ecoregions
              </button>
              <button type="button" className={`chip ${showEooHulls ? "active" : ""}`} data-testid="map-eoo-toggle" style={{ fontSize: 10.5, padding: "2px 7px" }} onClick={() => setShowEooHulls((v) => !v)}>
                EOO Hulls
              </button>
              <button type="button" className={`chip ${showAooGrid ? "active" : ""}`} data-testid="map-aoo-toggle" style={{ fontSize: 10.5, padding: "2px 7px" }} onClick={() => setShowAooGrid((v) => !v)}>
                AOO 2km
              </button>
              <button type="button" className={`chip ${showUncertainty ? "active" : ""}`} data-testid="map-uncertainty-toggle" style={{ fontSize: 10.5, padding: "2px 7px" }} onClick={() => setShowUncertainty((v) => !v)}>
                GPS Radius
              </button>
            </>
          )}
          {props.allowBboxDraw && (
            <button
              type="button"
              className={`chip ${brushMode ? "active" : ""}`}
              data-testid="map-brush-toggle"
              style={{ fontSize: 10.5, padding: "2px 7px", display: "inline-flex", alignItems: "center", gap: 3 }}
              onClick={() => setBrushMode((v) => !v)}
            >
              <BoxSelect size={11} /> {brushMode ? "Drawing Box" : "Draw Box"}
            </button>
          )}
          <button type="button" className="icon-btn" style={{ width: 22, height: 22 }} aria-label="Zoom out map" onClick={() => { mapRef.current?.zoomOut(); setFallbackZoom((z) => Math.max(0.7, Number((z - 0.3).toFixed(2)))); }}>
            <ZoomOut size={11} />
          </button>
          <button type="button" className="icon-btn" style={{ width: 22, height: 22 }} aria-label="Zoom in map" onClick={() => { mapRef.current?.zoomIn(); setFallbackZoom((z) => Math.min(4.0, Number((z + 0.35).toFixed(2)))); }}>
            <ZoomIn size={11} />
          </button>
          <button type="button" className="icon-btn" style={{ width: 22, height: 22 }} aria-label="Reset map" onClick={handleResetView}>
            <RotateCcw size={10} />
          </button>
        </div>
      </div>

      <div
        data-testid={props.testId || "offline-vector-basemap"}
        data-basemap-style={basemapStyle}
        data-map-engine={webglOk ? "maplibre-webgl" : "svg-fallback"}
        style={{ position: "relative", width: "100%", height, borderRadius: 10, overflow: "hidden", border: "1px solid var(--border-subtle)" }}
        onMouseDown={webglOk ? handleOverlayMouseDown : undefined}
        onMouseMove={webglOk ? handleOverlayMouseMove : undefined}
        onMouseUp={webglOk ? handleOverlayMouseUp : undefined}
      >
        {webglOk ? (
          <div ref={containerRef} style={{ width: "100%", height: "100%" }} />
        ) : (
          <MapFallbackSvg
            vouchers={vouchers}
            colorOf={colorOf}
            selectedCatalog={props.selectedCatalog || ""}
            brushedSet={props.brushedSet || null}
            basemapStyle={basemapStyle}
            showEcoregions={showEcoregions}
            showEooHulls={showEooHulls}
            showAooGrid={showAooGrid}
            showUncertainty={showUncertainty}
            brushMode={brushMode}
            activeBbox={props.activeBbox || null}
            rasterOverlay={props.rasterOverlay}
            rasterOpacity={props.rasterOpacity}
            zoom={fallbackZoom}
            height={height}
            defaultBounds={props.defaultBounds}
            onHoverCatalog={props.onHoverCatalog}
            onSelectCatalog={props.onSelectCatalog}
            onBboxChange={props.onBboxChange}
          />
        )}

        {dragRect && (
          <div
            style={{
              position: "absolute",
              left: Math.min(dragRect.x0, dragRect.x1),
              top: Math.min(dragRect.y0, dragRect.y1),
              width: Math.abs(dragRect.x1 - dragRect.x0),
              height: Math.abs(dragRect.y1 - dragRect.y0),
              border: "1.5px dashed #3FA37A",
              background: "rgba(63, 163, 122, 0.18)",
              pointerEvents: "none",
            }}
          />
        )}

        {hoverInfo && (
          <div
            data-testid="map-hover-card"
            style={{
              position: "absolute",
              left: Math.min(hoverInfo.x + 12, 240),
              top: Math.max(8, hoverInfo.y - 78),
              width: 195,
              padding: 7,
              borderRadius: 8,
              background: "var(--bg-elevated)",
              border: "1px solid var(--border-subtle)",
              boxShadow: "0 8px 20px rgba(0,0,0,0.35)",
              pointerEvents: "none",
              zIndex: 5,
              display: "flex",
              gap: 8,
              alignItems: "center",
            }}
          >
            {(hoverInfo.voucher.thumb_image_uri || hoverInfo.voucher.sheet_image_uri) && (
              <img
                src={hoverInfo.voucher.thumb_image_uri || hoverInfo.voucher.sheet_image_uri}
                alt={hoverInfo.voucher.catalogNumber}
                style={{ width: 38, height: 50, objectFit: "cover", borderRadius: 4, background: "#0B0D10" }}
              />
            )}
            <div style={{ minWidth: 0, fontSize: 11 }}>
              <div className="taxon-serif" style={{ fontWeight: 650, overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
                {hoverInfo.voucher.is_type_specimen ? "★ " : ""}{hoverInfo.voucher.species_standardized}
              </div>
              <div className="muted">{hoverInfo.voucher.catalogNumber}</div>
              <div className="muted">{hoverInfo.voucher.decimalLatitude.toFixed(2)}°, {hoverInfo.voucher.decimalLongitude.toFixed(2)}°</div>
            </div>
          </div>
        )}
      </div>
    </div>
  );
}
