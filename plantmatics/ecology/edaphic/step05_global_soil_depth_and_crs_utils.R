if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/edaphic/step05_global_soil_depth_and_crs_utils.R
# Bauplan-Driven Trapezoidal Soil-Depth Integration (0-15 / 0-30 / 0-60 / 0-200 cm),
# Custom User GeoTIFF Extraction + Collinearity Screening, and Global Equal-Area
# Auto-CRS Resolution (EPSG:5070 in NA; cohort-centered LAEA or Equal Earth globally).
# Pure POSIX ERE compliant.
# ==============================================================================

.BAUPLAN_SOIL_DEPTH_WEIGHTS <- list(
  shallow_fibrous_0_15cm = c("0-5cm" = 5.0, "5-15cm" = 10.0),
  shallow_rhizome_0_15cm = c("0-5cm" = 5.0, "5-15cm" = 10.0),
  graminoid_root_0_30cm = c("0-5cm" = 5.0, "5-15cm" = 10.0, "15-30cm" = 15.0),
  geophyte_root_0_30cm = c("0-5cm" = 5.0, "5-15cm" = 10.0, "15-30cm" = 15.0),
  perennial_root_0_60cm = c("0-5cm" = 5.0, "5-15cm" = 10.0, "15-30cm" = 15.0, "30-60cm" = 30.0),
  taproot_subshrub_0_60cm = c("0-5cm" = 5.0, "5-15cm" = 10.0, "15-30cm" = 15.0, "30-60cm" = 30.0),
  deep_woody_0_200cm = c("0-5cm" = 5.0, "5-15cm" = 10.0, "15-30cm" = 15.0, "30-60cm" = 30.0, "60-100cm" = 40.0, "100-200cm" = 100.0)
)

.BAUPLAN_TO_DEPTH_REGIME <- c(
  herb_rosette_cauline = "shallow_fibrous_0_15cm",
  lycophyte_monilophyte_frond = "shallow_rhizome_0_15cm",
  graminoid_cyperoid_culm = "graminoid_root_0_30cm",
  petaloid_geophyte_monocot = "geophyte_root_0_30cm",
  herb_cauline_only = "perennial_root_0_60cm",
  compound_leaf_eudicot = "taproot_subshrub_0_60cm",
  woody_simple_branch = "deep_woody_0_200cm",
  gymnosperm_shoot_cone = "deep_woody_0_200cm"
)

resolve_bauplan_soil_weights_r <- function(bauplan_id = "herb_rosette_cauline", depth_max_cm = NULL) {
  if (!is.null(depth_max_cm) && is.finite(suppressWarnings(as.numeric(depth_max_cm)[1L]))) {
    dm <- as.numeric(depth_max_cm)[1L]
    if (dm <= 15.0) return(.BAUPLAN_SOIL_DEPTH_WEIGHTS[["shallow_fibrous_0_15cm"]])
    if (dm <= 30.0) return(.BAUPLAN_SOIL_DEPTH_WEIGHTS[["graminoid_root_0_30cm"]])
    if (dm <= 60.0) return(.BAUPLAN_SOIL_DEPTH_WEIGHTS[["taproot_subshrub_0_60cm"]])
    return(.BAUPLAN_SOIL_DEPTH_WEIGHTS[["deep_woody_0_200cm"]])
  }
  bid <- tolower(trimws(as.character(bauplan_id)[1L]))
  if (bid %in% names(.BAUPLAN_SOIL_DEPTH_WEIGHTS)) return(.BAUPLAN_SOIL_DEPTH_WEIGHTS[[bid]])
  if (bid %in% names(.BAUPLAN_TO_DEPTH_REGIME)) {
    return(.BAUPLAN_SOIL_DEPTH_WEIGHTS[[.BAUPLAN_TO_DEPTH_REGIME[[bid]]]])
  }
  .BAUPLAN_SOIL_DEPTH_WEIGHTS[["shallow_fibrous_0_15cm"]]
}

integrate_bauplan_soil_horizons_r <- function(horizon_list, bauplan_id = "herb_rosette_cauline", depth_max_cm = NULL) {
  if (is.data.frame(horizon_list)) horizon_list <- as.list(horizon_list)
  if (!is.list(horizon_list) || length(horizon_list) == 0L) return(numeric(0))
  wts <- resolve_bauplan_soil_weights_r(bauplan_id = bauplan_id, depth_max_cm = depth_max_cm)
  norm_key <- function(k) {
    s <- tolower(gsub("[^0-9]+", "_", trimws(as.character(k))))
    gsub("^_+|_+$", "", s)
  }
  wt_keys <- vapply(names(wts), norm_key, character(1L))
  in_keys <- vapply(names(horizon_list), norm_key, character(1L))
  lens <- vapply(horizon_list, length, integer(1L))
  n <- max(lens, 0L)
  if (n == 0L) return(numeric(0))
  num <- rep(0.0, n)
  den <- rep(0.0, n)
  for (i in seq_along(wts)) {
    hit <- which(in_keys == wt_keys[i])
    if (length(hit) == 0L) next
    v <- suppressWarnings(as.numeric(horizon_list[[hit[1L]]]))
    if (length(v) != n) v <- rep_len(v, n)
    ok <- is.finite(v)
    if (any(ok)) {
      w_i <- as.numeric(wts[i])
      num[ok] <- num[ok] + w_i * v[ok]
      den[ok] <- den[ok] + w_i
    }
  }
  out <- rep(NA_real_, n)
  pos <- den > 0.0
  out[pos] <- num[pos] / den[pos]
  out
}

.compute_collinearity_screen_r <- function(df, cols, max_abs_r = 0.70, max_vif = 5.0) {
  cols <- intersect(as.character(cols), names(df))
  if (length(cols) <= 1L) return(list(kept = cols, dropped = character(0)))
  X <- as.matrix(df[, cols, drop = FALSE]); storage.mode(X) <- "double"
  vars <- apply(X, 2L, stats::var, na.rm = TRUE)
  valid <- cols[is.finite(vars) & vars > 1e-10]
  if (length(valid) <= 1L) return(list(kept = valid, dropped = setdiff(cols, valid)))
  kept <- character(0)
  dropped <- setdiff(cols, valid)
  for (cl in valid) {
    if (length(kept) == 0L) { kept <- cl; next }
    cors <- vapply(kept, function(kc) {
      r <- suppressWarnings(stats::cor(df[[cl]], df[[kc]], use = "pairwise.complete.obs"))
      if (is.finite(r)) abs(r) else 0.0
    }, numeric(1L))
    if (max(cors) > as.numeric(max_abs_r)) {
      dropped <- c(dropped, cl)
    } else {
      kept <- c(kept, cl)
    }
  }
  while (length(kept) >= 3L) {
    Xm <- as.matrix(df[, kept, drop = FALSE]); storage.mode(Xm) <- "double"
    cc <- stats::complete.cases(Xm)
    if (sum(cc) < length(kept) + 2L) break
    Xc <- scale(Xm[cc, , drop = FALSE])
    R_mat <- tryCatch(stats::cor(Xc), error = function(e) NULL)
    if (is.null(R_mat)) break
    R_inv <- tryCatch(solve(R_mat + diag(1e-8, ncol(R_mat))), error = function(e) NULL)
    if (is.null(R_inv)) break
    vifs <- diag(R_inv)
    if (all(is.finite(vifs)) && max(vifs) > as.numeric(max_vif)) {
      drop_i <- which.max(vifs)
      dropped <- c(dropped, kept[drop_i])
      kept <- kept[-drop_i]
    } else {
      break
    }
  }
  list(kept = kept, dropped = unique(dropped))
}

extract_custom_user_geotiffs_r <- function(df, raster_paths, buffer_radius_m = NULL, max_abs_r = 0.70, max_vif = 5.0) {
  if (!is.data.frame(df) || nrow(df) == 0L || length(raster_paths) == 0L) {
    return(list(df = df, added_cols = character(0), kept_cols = character(0), dropped_cols = character(0)))
  }
  if (!requireNamespace("terra", quietly = TRUE)) {
    return(list(df = df, added_cols = character(0), kept_cols = character(0), dropped_cols = character(0)))
  }
  lon_col <- intersect(c("decimalLongitude", "longitude"), names(df))[1L]
  lat_col <- intersect(c("decimalLatitude", "latitude"), names(df))[1L]
  if (is.na(lon_col) || is.na(lat_col)) {
    return(list(df = df, added_cols = character(0), kept_cols = character(0), dropped_cols = character(0)))
  }
  lon <- suppressWarnings(as.numeric(df[[lon_col]]))
  lat <- suppressWarnings(as.numeric(df[[lat_col]]))
  ok_pt <- is.finite(lon) & is.finite(lat) & lat >= -90.0 & lat <= 90.0 & lon >= -180.0 & lon <= 180.0
  if (!any(ok_pt)) {
    return(list(df = df, added_cols = character(0), kept_cols = character(0), dropped_cols = character(0)))
  }
  pts_ll <- terra::vect(cbind(lon[ok_pt], lat[ok_pt]), crs = "EPSG:4326")
  added <- character(0)
  for (rp in as.character(raster_paths)) {
    if (!nzchar(rp) || !file.exists(rp)) next
    r <- tryCatch(terra::rast(rp), error = function(e) NULL)
    if (is.null(r)) next
    stem <- tolower(gsub("[^A-Za-z0-9]+", "_", tools::file_path_sans_ext(basename(rp))))
    stem <- gsub("^_+|_+$", "", stem)
    col_nm <- if (grepl("^custom_", stem)) stem else paste0("custom_", stem)
    pts_prj <- tryCatch({
      r_crs <- terra::crs(r)
      if (!is.na(r_crs) && nzchar(r_crs)) terra::project(pts_ll, r_crs) else pts_ll
    }, error = function(e) pts_ll)
    vals <- rep(NA_real_, nrow(df))
    ext_v <- tryCatch({
      if (!is.null(buffer_radius_m) && is.finite(as.numeric(buffer_radius_m)[1L]) && as.numeric(buffer_radius_m)[1L] > 0.0) {
        buf_v <- terra::buffer(pts_ll, width = as.numeric(buffer_radius_m)[1L])
        r_crs <- terra::crs(r)
        if (!is.na(r_crs) && nzchar(r_crs)) buf_v <- terra::project(buf_v, r_crs)
        terra::extract(r, buf_v, fun = mean, na.rm = TRUE)[, 2L]
      } else {
        terra::extract(r, pts_prj)[, 2L]
      }
    }, error = function(e) rep(NA_real_, sum(ok_pt)))
    vals[ok_pt] <- suppressWarnings(as.numeric(ext_v))
    df[[col_nm]] <- vals
    added <- c(added, col_nm)
  }
  scr <- .compute_collinearity_screen_r(df, added, max_abs_r = max_abs_r, max_vif = max_vif)
  list(df = df, added_cols = added, kept_cols = scr$kept, dropped_cols = scr$dropped)
}

resolve_global_equal_area_crs_r <- function(lon_vec, lat_vec, geographic_scope = "auto") {
  lon <- suppressWarnings(as.numeric(lon_vec))
  lat <- suppressWarnings(as.numeric(lat_vec))
  ok <- is.finite(lon) & is.finite(lat) & lat >= -90.0 & lat <= 90.0 & lon >= -180.0 & lon <= 180.0
  scope_s <- tolower(trimws(as.character(geographic_scope)[1L]))
  if (!any(ok)) {
    return(list(crs_type = "north_america_albers", epsg = 5070L, proj4 = "EPSG:5070", lat_0 = 37.5, lon_0 = -96.0, is_north_america = TRUE))
  }
  lo <- lon[ok]; la <- lat[ok]
  in_na_frac <- mean(lo >= -170.0 & lo <= -50.0 & la >= 14.0 & la <= 75.0)
  if ((scope_s %in% c("eastern_na", "north_america")) || (scope_s == "auto" && in_na_frac >= 0.85)) {
    return(list(
      crs_type = "north_america_albers",
      epsg = 5070L,
      proj4 = "EPSG:5070",
      lat_0 = round(stats::median(la), 3),
      lon_0 = round(stats::median(lo), 3),
      is_north_america = TRUE
    ))
  }
  lon_span <- diff(range(lo))
  lat_span <- diff(range(la))
  lat_0 <- round(stats::median(la), 3)
  lon_0 <- round(stats::median(lo), 3)
  if (lon_span > 90.0 || lat_span > 70.0) {
    return(list(
      crs_type = "global_equal_earth",
      epsg = NA_integer_,
      proj4 = sprintf("+proj=eqearth +lon_0=%.3f +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs", lon_0),
      lat_0 = lat_0,
      lon_0 = lon_0,
      is_north_america = FALSE
    ))
  }
  list(
    crs_type = "regional_laea",
    epsg = NA_integer_,
    proj4 = sprintf("+proj=laea +lat_0=%.3f +lon_0=%.3f +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs", lat_0, lon_0),
    lat_0 = lat_0,
    lon_0 = lon_0,
    is_north_america = FALSE
  )
}

load_global_basemap_sf <- function(lon_vec, lat_vec, geographic_scope = "auto") {
  crs_spec <- resolve_global_equal_area_crs_r(lon_vec, lat_vec, geographic_scope = geographic_scope)
  if (isTRUE(crs_spec$is_north_america) && exists("load_canonical_na_sf", mode = "function")) {
    b <- load_canonical_na_sf(target_crs = 5070L, allow_download = FALSE)
    b$crs_spec <- crs_spec
    return(b)
  }
  if (!requireNamespace("sf", quietly = TRUE) || !requireNamespace("maps", quietly = TRUE)) {
    return(list(land = NULL, states = NULL, lakes = NULL, land_terrestrial = NULL, crs_spec = crs_spec))
  }
  old_s2 <- tryCatch(suppressMessages(sf::sf_use_s2(FALSE)), error = function(e) NULL)
  on.exit(if (!is.null(old_s2)) tryCatch(suppressMessages(sf::sf_use_s2(old_s2)), error = function(e) NULL), add = TRUE)
  w_sf <- tryCatch({
    mw <- sf::st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
    mw <- if (is.na(sf::st_crs(mw))) sf::st_set_crs(mw, 4326L) else sf::st_transform(mw, 4326L)
    mw <- suppressWarnings(sf::st_make_valid(mw))
    suppressWarnings(sf::st_transform(mw, crs_spec$proj4))
  }, error = function(e) NULL)
  list(land = w_sf, states = w_sf, lakes = NULL, land_terrestrial = w_sf, crs_spec = crs_spec)
}
