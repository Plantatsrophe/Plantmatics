export type BasemapStyleId = "dark_carto" | "light_carto" | "satellite" | "topo" | "offline_vector";

export type MapBbox = [number, number, number, number]; // [minLon, minLat, maxLon, maxLat]

export interface MapStyleItem {
  style_id: BasemapStyleId;
  label: string;
  attribution: string;
  max_zoom: number;
  requires_network: boolean;
}

export interface MapStylesResponse {
  styles: MapStyleItem[];
  airgapped: boolean;
  tile_cache_dir: string;
  cached_tiles: number;
  cache_mb: number;
}

export type GisExportFormat = "gpkg" | "geojson" | "kml";

export interface GisExportResponse {
  format: GisExportFormat;
  filename: string;
  path: string;
  size_bytes: number;
  n_vouchers: number;
  n_hulls: number;
  n_aoo_cells: number;
  download_url: string;
  content_text?: string;
}

export interface StudyRasterItem {
  path: string;
  label: string;
  category: string;
  size_kb: number;
}

export interface StudyRastersResponse {
  study_id: string | null;
  rasters: StudyRasterItem[];
  count: number;
}

export interface MapRasterOverlay {
  available?: boolean;
  reason?: string;
  raster_path?: string;
  image_data_url: string | null;
  bounds: MapBbox; // [west, south, east, north]
  min_val: number | null;
  max_val: number | null;
  label: string;
  ramp: string;
  width: number;
  height: number;
  source_kind: string;
}

export interface MapVoucherPoint {
  catalogNumber: string;
  species_standardized: string;
  recommended_taxon?: string;
  triage_status?: string;
  institutionCode?: string;
  county?: string;
  stateProvince?: string;
  decimalLatitude: number;
  decimalLongitude: number;
  coordinateUncertaintyInMeters?: number;
  is_type_specimen?: boolean;
  determiner_tier?: string;
  thumb_image_uri?: string;
  sheet_image_uri?: string;
}
