/**
 * Compact offline geographic vector coastlines, Eastern/Western NA state borders,
 * and regional ecoregion polygons for zero-network Equal-Area cartography.
 */

export type LonLatRing = Array<[number, number]>;

export const OFFLINE_COASTLINES: LonLatRing[] = [
  // North America simplified coastline (Atlantic, Gulf, Pacific, Arctic)
  [
    [-124.7, 48.4], [-124.5, 42.0], [-122.4, 37.8], [-117.1, 32.5], [-110.0, 23.0],
    [-105.5, 20.4], [-97.2, 26.0], [-94.8, 29.3], [-89.4, 29.1], [-84.0, 30.1],
    [-81.8, 24.6], [-80.1, 25.8], [-81.4, 30.7], [-79.9, 32.8], [-75.5, 35.2],
    [-75.1, 38.8], [-74.0, 40.7], [-70.0, 41.8], [-67.0, 45.0], [-61.0, 46.8],
    [-66.5, 49.0], [-78.5, 52.0], [-95.0, 58.0], [-125.0, 68.0], [-141.0, 69.5],
    [-162.0, 55.0], [-136.0, 58.0], [-128.0, 51.0], [-124.7, 48.4],
  ],
  // South America simplified coastline
  [
    [-79.0, 9.0], [-72.0, 11.5], [-61.0, 10.0], [-50.0, 1.5], [-35.0, -6.0],
    [-40.0, -22.5], [-53.0, -34.0], [-66.0, -45.0], [-69.0, -54.5], [-75.0, -47.0],
    [-71.5, -33.0], [-70.5, -18.5], [-81.2, -5.0], [-79.0, 9.0],
  ],
  // Europe simplified coastline
  [
    [-9.5, 37.0], [-9.0, 43.0], [-1.8, 43.5], [-4.5, 48.4], [2.0, 51.0],
    [8.5, 54.0], [10.5, 57.5], [18.5, 54.5], [28.0, 60.0], [20.0, 66.0],
    [10.0, 63.5], [5.0, 59.0], [15.0, 45.0], [18.0, 40.0], [12.0, 42.0],
    [5.0, 43.3], [-5.5, 36.0], [-9.5, 37.0],
  ],
  // Africa simplified coastline
  [
    [-17.5, 14.7], [-5.5, 35.8], [10.5, 37.0], [32.5, 31.2], [43.3, 12.6],
    [51.4, 11.9], [40.5, -10.5], [32.6, -26.0], [18.4, -34.4], [11.8, -17.0],
    [9.2, 4.0], [-7.5, 4.4], [-17.5, 14.7],
  ],
  // Asia & Malesia simplified coastline
  [
    [27.0, 41.0], [40.0, 41.5], [56.0, 26.0], [67.0, 25.0], [77.5, 8.1],
    [88.5, 22.0], [100.5, 13.5], [103.8, 1.3], [109.0, 12.5], [121.5, 31.2],
    [130.0, 42.5], [142.0, 53.0], [160.0, 60.0], [125.0, 72.0], [75.0, 72.0],
    [55.0, 68.0], [35.0, 60.0], [27.0, 41.0],
  ],
  // Borneo / Maritime SE Asia simplified island ring
  [
    [109.0, 1.5], [115.2, 5.2], [118.8, 5.8], [117.8, 1.0], [115.8, -3.5], [110.5, -2.8], [109.0, 1.5],
  ],
  // Australia simplified coastline
  [
    [114.0, -22.0], [122.0, -17.0], [131.0, -12.0], [142.5, -11.0], [153.5, -28.0],
    [150.0, -37.5], [140.0, -38.0], [131.0, -31.5], [115.0, -34.0], [114.0, -22.0],
  ],
  // New Zealand simplified coastline
  [
    [166.5, -46.0], [173.0, -41.0], [178.0, -37.5], [173.5, -35.0], [170.5, -43.5], [166.5, -46.0],
  ],
];

export const EASTERN_NA_BORDERS: LonLatRing[] = [
  // US-Canada Eastern Border
  [[-95.0, 49.0], [-89.0, 48.0], [-83.0, 45.8], [-82.4, 42.3], [-79.0, 43.2], [-75.0, 45.0], [-71.5, 45.0], [-67.8, 47.2]],
  // NC / VA / SC / GA / TN / KY / WV / PA reference parallels & Appalachian divides
  [[-84.3, 35.0], [-81.0, 35.2], [-78.5, 33.9]], // NC-SC
  [[-83.7, 36.55], [-75.9, 36.55]], // NC-VA
  [[-84.3, 35.0], [-83.1, 35.0], [-81.1, 32.1]], // GA-SC
  [[-88.0, 35.0], [-84.3, 35.0], [-81.7, 36.6]], // TN-AL/GA/NC
  [[-89.1, 36.55], [-81.9, 37.2]], // KY-TN/VA
  [[-80.5, 39.7], [-75.1, 39.7]], // PA-MD (Mason-Dixon)
  [[-79.8, 42.0], [-74.7, 42.0]], // NY-PA
  [[-84.8, 38.8], [-84.8, 41.7]], // OH-IN
  [[-80.5, 39.7], [-80.5, 42.0]], // OH-PA
  [[-87.5, 37.8], [-87.5, 41.8]], // IL-IN
];

export const APPALACHIAN_PIEDMONT_ECOREGIONS: Array<{ name: string; color: string; ring: LonLatRing }> = [
  {
    name: "Blue Ridge & Appalachian Highlands",
    color: "rgba(0, 158, 115, 0.14)",
    ring: [[-84.2, 34.8], [-82.5, 35.1], [-80.2, 36.9], [-78.1, 39.0], [-77.5, 40.3], [-79.2, 40.4], [-81.9, 37.6], [-83.8, 35.7], [-84.2, 34.8]],
  },
  {
    name: "Piedmont Granitic Flatrocks & Uplands",
    color: "rgba(216, 169, 91, 0.14)",
    ring: [[-84.8, 33.2], [-81.2, 33.9], [-78.0, 36.4], [-77.1, 38.9], [-78.2, 39.1], [-80.4, 36.8], [-82.7, 34.9], [-84.8, 33.2]],
  },
  {
    name: "Atlantic Coastal Plain",
    color: "rgba(86, 180, 233, 0.12)",
    ring: [[-81.4, 31.0], [-79.9, 32.8], [-75.6, 35.3], [-75.2, 38.8], [-77.1, 38.9], [-78.0, 36.4], [-81.2, 33.9], [-81.4, 31.0]],
  },
];

export function computeGlobalMapBounds(
  lons: number[],
  lats: number[],
): { minLon: number; maxLon: number; minLat: number; maxLat: number; regionLabel: string; isNorthAmerica: boolean } {
  const validLo = lons.filter((x) => Number.isFinite(x) && x >= -180 && x <= 180);
  const validLa = lats.filter((y) => Number.isFinite(y) && y >= -90 && y <= 90);
  if (!validLo.length || !validLa.length) {
    return { minLon: -90.2, maxLon: -72.8, minLat: 30.2, maxLat: 42.8, regionLabel: "EPSG:5070 Albers (NA)", isNorthAmerica: true };
  }
  const lo0 = Math.min(...validLo);
  const lo1 = Math.max(...validLo);
  const la0 = Math.min(...validLa);
  const la1 = Math.max(...validLa);
  const padLo = Math.max(2.2, (lo1 - lo0) * 0.22);
  const padLa = Math.max(1.8, (la1 - la0) * 0.22);
  const isNA = lo0 >= -170 && lo1 <= -50 && la0 >= 14 && la1 <= 75;
  const isAU = lo0 >= 110 && lo1 <= 180 && la0 >= -50 && la1 <= -8;
  const isEU = lo0 >= -25 && lo1 <= 45 && la0 >= 34 && la1 <= 72;
  const midLo = ((lo0 + lo1) / 2).toFixed(1);
  const midLa = ((la0 + la1) / 2).toFixed(1);
  const regionLabel = isNA
    ? "EPSG:5070 Albers (NA)"
    : isAU
      ? "EPSG:3577 Albers (Oceania)"
      : isEU
        ? "EPSG:3035 LAEA (Europe)"
        : `Local LAEA (${midLa}°, ${midLo}°)`;
  return {
    minLon: Math.max(-179, lo0 - padLo),
    maxLon: Math.min(179, lo1 + padLo),
    minLat: Math.max(-80, la0 - padLa),
    maxLat: Math.min(80, la1 + padLa),
    regionLabel,
    isNorthAmerica: isNA,
  };
}

export function computeScaleBarKm(minLon: number, maxLon: number, meanLat: number): { km: number; widthFraction: number } {
  const degSpan = Math.max(0.2, maxLon - minLon);
  const kmTotal = degSpan * 111.32 * Math.max(0.2, Math.cos((meanLat * Math.PI) / 180));
  const target = kmTotal * 0.24;
  const niceSteps = [10, 25, 50, 100, 200, 500, 1000, 2000];
  const km = niceSteps.find((s) => s >= target) || 500;
  return { km, widthFraction: Math.min(0.45, Math.max(0.12, km / Math.max(1, kmTotal))) };
}
