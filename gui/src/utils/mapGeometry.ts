import type { MapBbox, MapVoucherPoint } from "../types/maps";
import {
  APPALACHIAN_PIEDMONT_ECOREGIONS,
  EASTERN_NA_BORDERS,
  OFFLINE_COASTLINES,
} from "./offlineBasemap";

export interface GeoJsonFeature {
  type: "Feature";
  geometry: {
    type: "Point" | "LineString" | "Polygon";
    coordinates: unknown;
  };
  properties: Record<string, unknown>;
}

export interface GeoJsonFeatureCollection {
  type: "FeatureCollection";
  features: GeoJsonFeature[];
}

export function isValidCoord(lon: number, lat: number): boolean {
  return (
    Number.isFinite(lon) &&
    Number.isFinite(lat) &&
    lon >= -180 &&
    lon <= 180 &&
    lat >= -90 &&
    lat <= 90 &&
    !(Math.abs(lon) < 1e-5 && Math.abs(lat) < 1e-5)
  );
}

/** Andrew's monotone chain convex hull on [lon, lat] points. */
export function computeConvexHullLonLat(points: Array<[number, number]>): Array<[number, number]> {
  const uniqMap = new Map<string, [number, number]>();
  for (const [x, y] of points) {
    uniqMap.set(`${x.toFixed(5)},${y.toFixed(5)}`, [x, y]);
  }
  const pts = Array.from(uniqMap.values()).sort((a, b) => (a[0] === b[0] ? a[1] - b[1] : a[0] - b[0]));
  if (pts.length < 3) return [];

  const cross = (o: [number, number], a: [number, number], b: [number, number]) =>
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);

  const lower: Array<[number, number]> = [];
  for (const p of pts) {
    while (lower.length >= 2 && cross(lower[lower.length - 2], lower[lower.length - 1], p) <= 0) {
      lower.pop();
    }
    lower.push(p);
  }
  const upper: Array<[number, number]> = [];
  for (let i = pts.length - 1; i >= 0; i--) {
    const p = pts[i];
    while (upper.length >= 2 && cross(upper[upper.length - 2], upper[upper.length - 1], p) <= 0) {
      upper.pop();
    }
    upper.push(p);
  }
  lower.pop();
  upper.pop();
  const hull = [...lower, ...upper];
  if (hull.length < 3) return [];
  hull.push(hull[0]);
  return hull;
}

export function estimatePolygonAreaKm2(ring: Array<[number, number]>): number {
  if (ring.length < 4) return 0;
  const meanLat = ring.reduce((s, p) => s + p[1], 0) / ring.length;
  const kmLat = 111.32;
  const kmLon = 111.32 * Math.max(0.15, Math.cos((meanLat * Math.PI) / 180));
  let area2 = 0;
  for (let i = 0; i < ring.length - 1; i++) {
    const x0 = ring[i][0] * kmLon;
    const y0 = ring[i][1] * kmLat;
    const x1 = ring[i + 1][0] * kmLon;
    const y1 = ring[i + 1][1] * kmLat;
    area2 += x0 * y1 - x1 * y0;
  }
  return Math.round(Math.abs(area2) * 0.5);
}

export function buildVoucherGeoJson(
  vouchers: MapVoucherPoint[],
  colorOf: (taxon: string) => string,
  selectedCatalog: string,
  brushedSet: Set<string> | null,
): GeoJsonFeatureCollection {
  const features: GeoJsonFeature[] = [];
  for (const v of vouchers) {
    if (!isValidCoord(v.decimalLongitude, v.decimalLatitude)) continue;
    const dimmed = Boolean(brushedSet && !brushedSet.has(v.catalogNumber));
    features.push({
      type: "Feature",
      geometry: { type: "Point", coordinates: [v.decimalLongitude, v.decimalLatitude] },
      properties: {
        catalogNumber: v.catalogNumber,
        taxon: v.species_standardized,
        color: colorOf(v.species_standardized),
        selected: v.catalogNumber === selectedCatalog ? 1 : 0,
        is_type: v.is_type_specimen ? 1 : 0,
        is_misid: v.triage_status === "Likely_Misidentification" ? 1 : 0,
        dimmed: dimmed ? 1 : 0,
        uncertainty_m: Number(v.coordinateUncertaintyInMeters || 0),
      },
    });
  }
  return { type: "FeatureCollection", features };
}

export function buildTaxonEooHullsGeoJson(
  vouchers: MapVoucherPoint[],
  colorOf: (taxon: string) => string,
): GeoJsonFeatureCollection {
  const byTaxon = new Map<string, Array<[number, number]>>();
  for (const v of vouchers) {
    if (!isValidCoord(v.decimalLongitude, v.decimalLatitude)) continue;
    const list = byTaxon.get(v.species_standardized) || [];
    list.push([v.decimalLongitude, v.decimalLatitude]);
    byTaxon.set(v.species_standardized, list);
  }
  const features: GeoJsonFeature[] = [];
  for (const [taxon, pts] of Array.from(byTaxon.entries()).sort((a, b) => a[0].localeCompare(b[0]))) {
    const ring = computeConvexHullLonLat(pts);
    if (ring.length >= 4) {
      features.push({
        type: "Feature",
        geometry: { type: "Polygon", coordinates: [ring] },
        properties: {
          taxon,
          color: colorOf(taxon),
          n_vouchers: pts.length,
          eoo_km2: estimatePolygonAreaKm2(ring),
        },
      });
    }
  }
  return { type: "FeatureCollection", features };
}

export function buildTaxonAooGridGeoJson(
  vouchers: MapVoucherPoint[],
  colorOf: (taxon: string) => string,
  cellKm = 2.0,
): GeoJsonFeatureCollection {
  const features: GeoJsonFeature[] = [];
  const seen = new Set<string>();
  const dLat = cellKm / 111.32;
  for (const v of vouchers) {
    if (!isValidCoord(v.decimalLongitude, v.decimalLatitude)) continue;
    const cosLat = Math.max(0.2, Math.cos((v.decimalLatitude * Math.PI) / 180));
    const dLon = cellKm / (111.32 * cosLat);
    const ix = Math.floor(v.decimalLongitude / dLon);
    const iy = Math.floor(v.decimalLatitude / dLat);
    const key = `${v.species_standardized}:${ix}:${iy}`;
    if (seen.has(key)) continue;
    seen.add(key);
    const x0 = ix * dLon;
    const y0 = iy * dLat;
    const ring: Array<[number, number]> = [
      [x0, y0],
      [x0 + dLon, y0],
      [x0 + dLon, y0 + dLat],
      [x0, y0 + dLat],
      [x0, y0],
    ];
    features.push({
      type: "Feature",
      geometry: { type: "Polygon", coordinates: [ring] },
      properties: { taxon: v.species_standardized, color: colorOf(v.species_standardized), cell_km: cellKm },
    });
  }
  return { type: "FeatureCollection", features };
}

export function buildUncertaintyCirclesGeoJson(
  vouchers: MapVoucherPoint[],
  colorOf: (taxon: string) => string,
  segments = 24,
): GeoJsonFeatureCollection {
  const features: GeoJsonFeature[] = [];
  for (const v of vouchers) {
    const uncM = Number(v.coordinateUncertaintyInMeters || 0);
    if (!isValidCoord(v.decimalLongitude, v.decimalLatitude) || uncM <= 0) continue;
    const rKm = Math.min(250, Math.max(0.5, uncM / 1000));
    const dLat = rKm / 111.32;
    const dLon = rKm / (111.32 * Math.max(0.2, Math.cos((v.decimalLatitude * Math.PI) / 180)));
    const ring: Array<[number, number]> = [];
    for (let i = 0; i <= segments; i++) {
      const a = (i / segments) * Math.PI * 2;
      ring.push([v.decimalLongitude + Math.cos(a) * dLon, v.decimalLatitude + Math.sin(a) * dLat]);
    }
    features.push({
      type: "Feature",
      geometry: { type: "Polygon", coordinates: [ring] },
      properties: {
        catalogNumber: v.catalogNumber,
        taxon: v.species_standardized,
        color: colorOf(v.species_standardized),
        uncertainty_m: uncM,
      },
    });
  }
  return { type: "FeatureCollection", features };
}

export function buildBboxPolygonGeoJson(bbox: MapBbox | null): GeoJsonFeatureCollection {
  if (!bbox) return { type: "FeatureCollection", features: [] };
  const [minLon, minLat, maxLon, maxLat] = bbox;
  return {
    type: "FeatureCollection",
    features: [
      {
        type: "Feature",
        geometry: {
          type: "Polygon",
          coordinates: [[[minLon, minLat], [maxLon, minLat], [maxLon, maxLat], [minLon, maxLat], [minLon, minLat]]],
        },
        properties: { label: "Selected Region" },
      },
    ],
  };
}

export function buildOfflineVectorGeoJson(): {
  coastlines: GeoJsonFeatureCollection;
  borders: GeoJsonFeatureCollection;
  ecoregions: GeoJsonFeatureCollection;
} {
  return {
    coastlines: {
      type: "FeatureCollection",
      features: OFFLINE_COASTLINES.map((ring, idx) => ({
        type: "Feature",
        geometry: { type: "Polygon", coordinates: [ring] },
        properties: { idx },
      })),
    },
    borders: {
      type: "FeatureCollection",
      features: EASTERN_NA_BORDERS.map((line, idx) => ({
        type: "Feature",
        geometry: { type: "LineString", coordinates: line },
        properties: { idx },
      })),
    },
    ecoregions: {
      type: "FeatureCollection",
      features: APPALACHIAN_PIEDMONT_ECOREGIONS.map((e) => ({
        type: "Feature",
        geometry: { type: "Polygon", coordinates: [e.ring] },
        properties: { name: e.name, color: e.color },
      })),
    },
  };
}

export function parseBboxText(raw: string): MapBbox | null {
  const parts = raw
    .split(/[,\s]+/)
    .map((s) => Number(s.trim()))
    .filter((n) => Number.isFinite(n));
  if (parts.length !== 4) return null;
  const minLon = Math.max(-180, Math.min(parts[0], parts[2]));
  const maxLon = Math.min(180, Math.max(parts[0], parts[2]));
  const minLat = Math.max(-85, Math.min(parts[1], parts[3]));
  const maxLat = Math.min(85, Math.max(parts[1], parts[3]));
  if (maxLon - minLon < 0.01 || maxLat - minLat < 0.01) return null;
  return [minLon, minLat, maxLon, maxLat];
}

export function formatBboxText(bbox: MapBbox): string {
  return bbox.map((v) => v.toFixed(3)).join(",");
}
