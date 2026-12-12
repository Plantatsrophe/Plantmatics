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
  // Australia simplified coastline
  [
    [114.0, -22.0], [122.0, -17.0], [131.0, -12.0], [142.5, -11.0], [153.5, -28.0],
    [150.0, -37.5], [140.0, -38.0], [131.0, -31.5], [115.0, -34.0], [114.0, -22.0],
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

export function computeScaleBarKm(minLon: number, maxLon: number, meanLat: number): { km: number; widthFraction: number } {
  const degSpan = Math.max(0.2, maxLon - minLon);
  const kmTotal = degSpan * 111.32 * Math.max(0.2, Math.cos((meanLat * Math.PI) / 180));
  const target = kmTotal * 0.24;
  const niceSteps = [10, 25, 50, 100, 200, 500, 1000, 2000];
  const km = niceSteps.find((s) => s >= target) || 500;
  return { km, widthFraction: Math.min(0.45, Math.max(0.12, km / Math.max(1, kmTotal))) };
}
