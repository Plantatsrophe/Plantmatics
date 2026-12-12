if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/shared/basemap_global_adaptive.R
# Global equal-area auto-projected basemap engine:
#   - North America -> EPSG:5070 Albers (delegates to canonical NA basemap)
#   - Australia / Oceania -> EPSG:3577 Australian Albers
#   - Europe & Mediterranean -> EPSG:3035 ETRS89 LAEA
#   - Transcontinental spans -> Equal Earth (+proj=eqearth)
#   - Any regional flora worldwide -> centered local LAEA (+proj=laea)
# Pure POSIX ERE compliant; 300-DPI PNG / on-demand SVG & TIFF compatible.
# ==============================================================================

if (!exists("build_na_projected_basemap_gg", mode = "function") && file.exists("plantmatics/figures/shared/basemap_canonical_na.R")) {
  tryCatch(source("plantmatics/figures/shared/basemap_canonical_na.R"), error = function(e) NULL)
}

resolve_global_crs_spec_r <- function(lon_vec, lat_vec) {
  lo <- suppressWarnings(as.numeric(lon_vec))
  la <- suppressWarnings(as.numeric(lat_vec))
  ok <- is.finite(lo) & is.finite(la) & lo >= -180.0 & lo <= 180.0 & la >= -90.0 & la <= 90.0 & !(abs(lo) < 0.01 & abs(la) < 0.01)
  if (!any(ok)) {
    return(list(
      region_code = "global",
      crs = "+proj=eqearth +datum=WGS84 +units=m +no_defs",
      crs_epsg = NA_integer_,
      crs_label = "Equal Earth Global",
      center_lon = 0.0,
      center_lat = 0.0,
      xlim_ll = c(-175.0, 175.0),
      ylim_ll = c(-56.0, 72.0)
    ))
  }
  lo <- lo[ok]; la <- la[ok]
  min_lo <- min(lo); max_lo <- max(lo); min_la <- min(la); max_la <- max(la)
  mid_lo <- round((min_lo + max_lo) / 2.0, 3)
  mid_la <- round((min_la + max_la) / 2.0, 3)
  span_lo <- max_lo - min_lo; span_la <- max_la - min_la
  pad_lo <- max(2.2, 0.25 * span_lo); pad_la <- max(1.8, 0.25 * span_la)
  xl <- c(max(-179.0, min_lo - pad_lo), min(179.0, max_lo + pad_lo))
  yl <- c(max(-82.0, min_la - pad_la), min(82.0, max_la + pad_la))

  if (min_lo >= -170.0 && max_lo <= -50.0 && min_la >= 14.0 && max_la <= 75.0) {
    return(list(
      region_code = "north_america",
      crs = 5070L,
      crs_epsg = 5070L,
      crs_label = "EPSG:5070 NAD83 / Conus Albers",
      center_lon = mid_lo,
      center_lat = mid_la,
      xlim_ll = c(max(-168.0, xl[1L]), min(-52.0, xl[2L])),
      ylim_ll = c(max(18.0, yl[1L]), min(72.0, yl[2L]))
    ))
  }
  if (min_lo >= 110.0 && max_lo <= 180.0 && min_la >= -50.0 && max_la <= -8.0) {
    return(list(
      region_code = "oceania",
      crs = 3577L,
      crs_epsg = 3577L,
      crs_label = "EPSG:3577 GDA94 / Australian Albers",
      center_lon = mid_lo,
      center_lat = mid_la,
      xlim_ll = xl,
      ylim_ll = yl
    ))
  }
  if (min_lo >= -25.0 && max_lo <= 45.0 && min_la >= 34.0 && max_la <= 72.0) {
    return(list(
      region_code = "europe",
      crs = 3035L,
      crs_epsg = 3035L,
      crs_label = "EPSG:3035 ETRS89 / LAEA Europe",
      center_lon = mid_lo,
      center_lat = mid_la,
      xlim_ll = xl,
      ylim_ll = yl
    ))
  }
  if (span_lo > 120.0 || span_la > 80.0) {
    return(list(
      region_code = "global",
      crs = "+proj=eqearth +datum=WGS84 +units=m +no_defs",
      crs_epsg = NA_integer_,
      crs_label = "Equal Earth Global Projection",
      center_lon = mid_lo,
      center_lat = mid_la,
      xlim_ll = xl,
      ylim_ll = yl
    ))
  }
  reg_nm <- if (max_lo <= -30.0) "south_america" else if (max_lo <= 55.0) "africa" else "asia_malesia"
  laea_p4 <- sprintf("+proj=laea +lat_0=%.3f +lon_0=%.3f +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs", mid_la, mid_lo)
  list(
    region_code = reg_nm,
    crs = laea_p4,
    crs_epsg = NA_integer_,
    crs_label = sprintf("Local Equal-Area LAEA (%.1f, %.1f)", mid_la, mid_lo),
    center_lon = mid_lo,
    center_lat = mid_la,
    xlim_ll = xl,
    ylim_ll = yl
  )
}

build_global_projected_basemap_gg <- function(lon_vec, lat_vec) {
  spec <- resolve_global_crs_spec_r(lon_vec, lat_vec)

  # Delegate North America strictly to canonical EPSG:5070 Albers builder when available
  if (identical(spec$region_code, "north_america") && exists("build_na_projected_basemap_gg", mode = "function")) {
    na_ctx <- tryCatch(build_na_projected_basemap_gg(spec$xlim_ll, spec$ylim_ll), error = function(e) NULL)
    if (!is.null(na_ctx) && !is.null(na_ctx$plot)) {
      na_ctx$crs_spec <- spec
      return(na_ctx)
    }
  }

  # Global projected vector world basemap via sf + maps::world
  if (requireNamespace("sf", quietly = TRUE) && requireNamespace("maps", quietly = TRUE)) {
    old_s2 <- tryCatch(suppressMessages(sf::sf_use_s2(FALSE)), error = function(e) NULL)
    on.exit(if (!is.null(old_s2)) tryCatch(suppressMessages(sf::sf_use_s2(old_s2)), error = function(e) NULL), add = TRUE)
    sf_res <- tryCatch({
      w_sf <- sf::st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
      w_sf <- if (is.na(sf::st_crs(w_sf))) sf::st_set_crs(w_sf, 4326L) else sf::st_transform(w_sf, 4326L)
      w_sf <- suppressWarnings(sf::st_make_valid(w_sf))
      xl <- spec$xlim_ll; yl <- spec$ylim_ll
      crop_bb <- c(
        xmin = max(-179.9, xl[1L] - 12.0),
        ymin = max(-85.0, yl[1L] - 10.0),
        xmax = min(179.9, xl[2L] + 12.0),
        ymax = min(85.0, yl[2L] + 10.0)
      )
      w_crop <- suppressWarnings(sf::st_crop(w_sf, crop_bb))
      if (nrow(w_crop) == 0L) w_crop <- w_sf
      w_proj <- suppressWarnings(sf::st_transform(w_crop, spec$crs))
      # Project viewport corners to determine exact projected x/y bounds
      c_pts <- expand.grid(
        lon = seq(xl[1L], xl[2L], length.out = 5L),
        lat = seq(yl[1L], yl[2L], length.out = 5L)
      )
      c_sf <- sf::st_transform(sf::st_as_sf(c_pts, coords = c("lon", "lat"), crs = 4326L), spec$crs)
      bb_p <- sf::st_bbox(c_sf)
      p_base <- ggplot2::ggplot() +
        ggplot2::geom_sf(data = w_proj, fill = "#F8FAFC", color = "#94A3B8", linewidth = 0.28) +
        ggplot2::coord_sf(
          crs = spec$crs,
          xlim = c(as.numeric(bb_p["xmin"]), as.numeric(bb_p["xmax"])),
          ylim = c(as.numeric(bb_p["ymin"]), as.numeric(bb_p["ymax"])),
          expand = FALSE
        )
      list(
        plot = p_base,
        projected = TRUE,
        crs = spec$crs,
        crs_spec = spec,
        xlim = c(as.numeric(bb_p["xmin"]), as.numeric(bb_p["xmax"])),
        ylim = c(as.numeric(bb_p["ymin"]), as.numeric(bb_p["ymax"]))
      )
    }, error = function(e) NULL)
    if (!is.null(sf_res)) return(sf_res)
  }

  # Clean fallback: WGS84 ggplot2::map_data("world")
  w_df <- tryCatch(ggplot2::map_data("world"), error = function(e) data.frame(long = numeric(0), lat = numeric(0), group = integer(0)))
  p_fb <- ggplot2::ggplot()
  if (nrow(w_df) > 0L) {
    p_fb <- p_fb + ggplot2::geom_polygon(
      data = w_df, ggplot2::aes(x = .data$long, y = .data$lat, group = .data$group),
      fill = "#F8FAFC", color = "#94A3B8", linewidth = 0.26
    )
  }
  p_fb <- p_fb + ggplot2::coord_cartesian(xlim = spec$xlim_ll, ylim = spec$ylim_ll, expand = FALSE)
  list(plot = p_fb, projected = FALSE, crs = 4326L, crs_spec = spec, xlim = spec$xlim_ll, ylim = spec$ylim_ll)
}

project_global_lonlat_points_r <- function(df, m_ctx, lon_col = "decimalLongitude", lat_col = "decimalLatitude") {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(df)
  out <- df
  lo <- suppressWarnings(as.numeric(out[[lon_col]]))
  la <- suppressWarnings(as.numeric(out[[lat_col]]))
  ok <- is.finite(lo) & is.finite(la)
  out <- out[ok, , drop = FALSE]
  if (nrow(out) == 0L) return(out)
  lo <- lo[ok]; la <- la[ok]

  if (isTRUE(m_ctx$projected) && !is.null(m_ctx$crs) && requireNamespace("sf", quietly = TRUE)) {
    xy <- tryCatch({
      pts_sf <- sf::st_as_sf(data.frame(lon = lo, lat = la), coords = c("lon", "lat"), crs = 4326L)
      sf::st_coordinates(sf::st_transform(pts_sf, m_ctx$crs))
    }, error = function(e) NULL)
    if (!is.null(xy) && nrow(xy) == nrow(out)) {
      out$map_x <- as.numeric(xy[, 1L])
      out$map_y <- as.numeric(xy[, 2L])
      return(out[is.finite(out$map_x) & is.finite(out$map_y), , drop = FALSE])
    }
  }
  out$map_x <- lo
  out$map_y <- la
  out
}
