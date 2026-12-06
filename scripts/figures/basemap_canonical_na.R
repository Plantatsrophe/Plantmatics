if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/basemap_canonical_na.R
# Shared EPSG:5070 US states + Canadian provinces + Great Lakes + terrestrial
# land mask cache, Eastern NA framing, and continental locator insets.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.na_basemap_disk_paths <- function() {
  ws <- if (exists(".resolve_self_dir", mode = "function")) {
    normalizePath(file.path(.resolve_self_dir("scripts/figures", "icn_palette_utils.R"), "..", ".."), mustWork = FALSE)
  } else normalizePath(".", mustWork = FALSE)
  bdir <- file.path(ws, "data", "environmental", "basemap")
  list(
    dir = bdir,
    rds_5070 = file.path(bdir, "na_basemap_5070.rds"),
    json_ll = file.path(bdir, "na_basemap_lonlat.json"),
    gadm_dir = file.path(bdir, "gadm_cache")
  )
}

.extract_sf_lonlat_rings_list <- function(sf_obj, max_decimals = 3L) {
  if (is.null(sf_obj) || nrow(sf_obj) == 0L) return(list())
  sf_ll <- tryCatch(sf::st_transform(sf_obj, 4326L), error = function(e) NULL)
  if (is.null(sf_ll)) return(list())
  geoms <- sf::st_geometry(sf_ll)
  rings <- list()
  for (gi in seq_along(geoms)) {
    coords <- tryCatch(sf::st_coordinates(geoms[[gi]]), error = function(e) NULL)
    if (is.null(coords) || nrow(coords) < 4L) next
    grp_id <- apply(coords[, intersect(c("L1", "L2", "L3"), colnames(coords)), drop = FALSE], 1L, paste, collapse = "_")
    for (sp_m in split(seq_len(nrow(coords)), grp_id)) {
      if (length(sp_m) < 4L) next
      xy <- round(coords[sp_m, 1:2, drop = FALSE], max_decimals)
      if ((diff(range(xy[, 1L])) + diff(range(xy[, 2L]))) < 0.08) next
      keep_r <- c(TRUE, (abs(diff(xy[, 1L])) + abs(diff(xy[, 2L]))) > 0.008)
      xy <- xy[keep_r, , drop = FALSE]
      if (nrow(xy) >= 4L) {
        rings[[length(rings) + 1L]] <- list(lon = as.numeric(xy[, 1L]), lat = as.numeric(xy[, 2L]))
      }
    }
  }
  rings
}

.build_na_basemap_5070_bundle <- function(allow_download = TRUE) {
  if (!requireNamespace("sf", quietly = TRUE) || !requireNamespace("maps", quietly = TRUE)) {
    return(list(land = NULL, states = NULL, lakes = NULL, land_terrestrial = NULL))
  }
  old_s2 <- tryCatch(suppressMessages(sf::sf_use_s2(FALSE)), error = function(e) NULL)
  on.exit(if (!is.null(old_s2)) tryCatch(suppressMessages(sf::sf_use_s2(old_s2)), error = function(e) NULL), add = TRUE)
  paths <- .na_basemap_disk_paths()
  demo_raw <- if (exists("env_plantmatics_or_packera", mode = "function")) {
    env_plantmatics_or_packera("PLANTMATICS_DEMO_MODE", "PACKERA_DEMO_MODE")
  } else {
    v_pm <- Sys.getenv("PLANTMATICS_DEMO_MODE", unset = "")
    if (nzchar(v_pm)) v_pm else Sys.getenv("PACKERA_DEMO_MODE", unset = "")
  }
  is_demo <- identical(trimws(demo_raw), "1")
  crop_bb <- c(xmin = -170, ymin = 14, xmax = -50, ymax = 75)

  admin_sf <- NULL
  if (isTRUE(allow_download) && !is_demo && requireNamespace("geodata", quietly = TRUE)) {
    admin_sf <- tryCatch({
      dir.create(paths$gadm_dir, recursive = TRUE, showWarnings = FALSE)
      g_us <- sf::st_as_sf(geodata::gadm(country = "USA", level = 1, path = paths$gadm_dir, resolution = 2))
      g_ca <- sf::st_as_sf(geodata::gadm(country = "CAN", level = 1, path = paths$gadm_dir, resolution = 2))
      g_mx <- sf::st_as_sf(geodata::gadm(country = "MEX", level = 0, path = paths$gadm_dir, resolution = 2))
      g_all <- rbind(
        sf::st_sf(country = "USA", name = as.character(g_us$NAME_1), geom = sf::st_geometry(g_us)),
        sf::st_sf(country = "CAN", name = as.character(g_ca$NAME_1), geom = sf::st_geometry(g_ca)),
        sf::st_sf(country = "MEX", name = "Mexico", geom = sf::st_geometry(g_mx))
      )
      g_all <- suppressWarnings(sf::st_crop(sf::st_make_valid(sf::st_transform(g_all, 4326L)), crop_bb))
      g_5070 <- sf::st_transform(g_all, 5070L)
      suppressWarnings(sf::st_make_valid(sf::st_simplify(g_5070, preserveTopology = TRUE, dTolerance = 1200)))
    }, error = function(e) NULL)
  }

  if (is.null(admin_sf) || nrow(admin_sf) == 0L) {
    admin_sf <- tryCatch({
      sf_usa <- sf::st_as_sf(maps::map("state", plot = FALSE, fill = TRUE))
      sf_usa <- if (is.na(sf::st_crs(sf_usa))) sf::st_set_crs(sf_usa, 4326L) else sf::st_transform(sf_usa, 4326L)
      sf_w <- sf::st_as_sf(maps::map("world", regions = c("Canada", "USA:Alaska", "Mexico"), plot = FALSE, fill = TRUE))
      sf_w <- if (is.na(sf::st_crs(sf_w))) sf::st_set_crs(sf_w, 4326L) else sf::st_transform(sf_w, 4326L)
      sf_w <- suppressWarnings(sf::st_crop(sf::st_make_valid(sf_w), crop_bb))
      rbind(
        sf::st_sf(country = "USA", name = as.character(sf_usa$ID), geom = sf::st_geometry(sf::st_transform(sf::st_make_valid(sf_usa), 5070L))),
        sf::st_sf(country = "OTHER", name = as.character(sf_w$ID), geom = sf::st_geometry(sf::st_transform(sf_w, 5070L)))
      )
    }, error = function(e) NULL)
  }

  lakes_sf <- tryCatch({
    lk <- sf::st_as_sf(maps::map("lakes", plot = FALSE, fill = TRUE))
    lk <- if (is.na(sf::st_crs(lk))) sf::st_set_crs(lk, 4326L) else sf::st_transform(lk, 4326L)
    lk <- suppressWarnings(sf::st_crop(sf::st_make_valid(lk), c(xmin = -135, ymin = 24, xmax = -55, ymax = 68)))
    if (nrow(lk) > 0L) suppressWarnings(sf::st_make_valid(sf::st_transform(lk, 5070L))) else NULL
  }, error = function(e) NULL)

  land_sf <- tryCatch({
    if (!is.null(admin_sf) && nrow(admin_sf) > 0L) {
      u_land <- suppressWarnings(sf::st_make_valid(sf::st_union(admin_sf)))
      sf::st_sf(id = "NA_Land", geom = u_land)
    } else NULL
  }, error = function(e) NULL)

  land_terr <- tryCatch({
    if (!is.null(land_sf) && !is.null(lakes_sf) && nrow(lakes_sf) > 0L) {
      u_lk <- suppressWarnings(sf::st_make_valid(sf::st_union(lakes_sf)))
      sf::st_sf(id = "NA_Terrestrial", geom = suppressWarnings(sf::st_make_valid(sf::st_difference(sf::st_geometry(land_sf), u_lk))))
    } else land_sf
  }, error = function(e) land_sf)

  bundle <- list(land = land_sf, states = admin_sf, lakes = lakes_sf, land_terrestrial = land_terr)
  if (!is_demo && isTRUE(allow_download) && !is.null(admin_sf) && nrow(admin_sf) >= 55L) {
    tryCatch({
      dir.create(paths$dir, recursive = TRUE, showWarnings = FALSE)
      tmp_rds <- paste0(paths$rds_5070, ".", Sys.getpid(), ".tmp")
      saveRDS(bundle, file = tmp_rds, compress = "xz")
      file.rename(tmp_rds, paths$rds_5070)
      if (requireNamespace("jsonlite", quietly = TRUE)) {
        j_obj <- list(
          admin1 = .extract_sf_lonlat_rings_list(admin_sf, max_decimals = 3L),
          lakes = .extract_sf_lonlat_rings_list(lakes_sf, max_decimals = 3L)
        )
        tmp_js <- paste0(paths$json_ll, ".", Sys.getpid(), ".tmp")
        jsonlite::write_json(j_obj, path = tmp_js, auto_unbox = TRUE, digits = 3L)
        file.rename(tmp_js, paths$json_ll)
      }
    }, error = function(e) NULL)
  }
  bundle
}

load_canonical_na_sf <- function(target_crs = 5070L, allow_download = FALSE) {
  paths <- .na_basemap_disk_paths()
  b_5070 <- NULL
  if (file.exists(paths$rds_5070) && file.info(paths$rds_5070)$size > 512L) {
    b_5070 <- tryCatch(readRDS(paths$rds_5070), error = function(e) NULL)
  }
  if (is.null(b_5070) || is.null(b_5070$states)) {
    b_5070 <- .build_na_basemap_5070_bundle(allow_download = allow_download)
  }
  crs_int <- suppressWarnings(as.integer(target_crs)[1L])
  if (!is.na(crs_int) && crs_int != 5070L && requireNamespace("sf", quietly = TRUE)) {
    xf <- function(x) if (is.null(x)) NULL else tryCatch(sf::st_transform(x, crs_int), error = function(e) x)
    return(list(land = xf(b_5070$land), states = xf(b_5070$states), lakes = xf(b_5070$lakes), land_terrestrial = xf(b_5070$land_terrestrial)))
  }
  b_5070
}

resolve_map_framing_ll <- function(lon_vec, lat_vec, geographic_scope = "auto", narrow_km = 500.0) {
  lon <- suppressWarnings(as.numeric(lon_vec)); lat <- suppressWarnings(as.numeric(lat_vec))
  ok <- is.finite(lon) & is.finite(lat) & lat >= 10 & lat <= 75 & lon >= -170 & lon <= -50
  lon_all <- if (any(ok)) lon[ok] else c(-96.0, -75.0)
  lat_all <- if (any(ok)) lat[ok] else c(30.0, 44.0)
  scope_s <- tolower(trimws(as.character(geographic_scope)[1L]))
  env_scope <- tolower(trimws(env_plantmatics_or_packera("PLANTMATICS_GEOGRAPHIC_SCOPE", "GEOGRAPHIC_SCOPE")))
  if (scope_s == "auto" && nzchar(env_scope)) scope_s <- env_scope

  east_mask <- lon_all >= -103.5 & lat_all <= 54.5
  has_west_outliers <- any(!east_mask) && any(east_mask)
  use_east_frame <- (scope_s == "eastern_na" && any(east_mask)) ||
    (scope_s == "auto" && has_west_outliers && mean(east_mask) >= 0.72)
  lon_f <- if (use_east_frame) lon_all[east_mask] else lon_all
  lat_f <- if (use_east_frame) lat_all[east_mask] else lat_all

  cos_m <- cos(mean(range(lat_f)) * pi / 180.0)
  span_ew_km <- diff(range(lon_f)) * 111.32 * max(0.35, cos_m)
  span_ns_km <- diff(range(lat_f)) * 110.57
  max_span_km <- max(span_ew_km, span_ns_km)
  is_narrow <- is.finite(max_span_km) && max_span_km < as.numeric(narrow_km)

  pad_lon <- if (is_narrow) max(1.85, 0.28 * diff(range(lon_f))) else max(2.2, 0.12 * diff(range(lon_f)))
  pad_lat <- if (is_narrow) max(1.45, 0.28 * diff(range(lat_f))) else max(1.7, 0.12 * diff(range(lat_f)))
  xlim_ll <- c(max(if (use_east_frame) -104.5 else -168.0, min(lon_f) - pad_lon), min(-52.0, max(lon_f) + pad_lon))
  ylim_ll <- c(max(if (use_east_frame) 24.0 else 18.0, min(lat_f) - pad_lat), min(if (use_east_frame) 54.0 else 72.0, max(lat_f) + pad_lat))
  list(
    xlim = xlim_ll, ylim = ylim_ll,
    has_western_outliers = isTRUE(use_east_frame && has_west_outliers),
    is_narrow_endemic = is_narrow,
    all_lon = lon_all, all_lat = lat_all
  )
}

attach_continental_locator_inset_gg <- function(p_main, frame_info, target_crs = 5070L, lon_all = NULL, lat_all = NULL) {
  if (is.null(frame_info)) return(p_main)
  if (!requireNamespace("patchwork", quietly = TRUE) || !requireNamespace("sf", quietly = TRUE)) return(p_main)
  sf_pair <- .get_cached_na_sf(target_crs)
  if (is.null(sf_pair$land)) return(p_main)
  bb_na <- tryCatch({
    pts_c <- sf::st_sfc(sf::st_point(c(-165, 22)), sf::st_point(c(-52, 22)), sf::st_point(c(-52, 69)), sf::st_point(c(-165, 69)), crs = 4326L)
    sf::st_bbox(sf::st_transform(pts_c, target_crs))
  }, error = function(e) NULL)
  is_proj_bb <- inherits(frame_info, "bbox") || (is.numeric(frame_info) && all(c("xmin", "ymin", "xmax", "ymax") %in% names(frame_info)))
  bb_box <- if (is_proj_bb) {
    tryCatch(sf::st_as_sfc(sf::st_bbox(c(xmin = as.numeric(frame_info["xmin"]), ymin = as.numeric(frame_info["ymin"]), xmax = as.numeric(frame_info["xmax"]), ymax = as.numeric(frame_info["ymax"])), crs = target_crs)), error = function(e) NULL)
  } else if (is.list(frame_info)) {
    if (!isTRUE(frame_info$has_western_outliers) && !isTRUE(frame_info$is_narrow_endemic)) return(p_main)
    if (is.null(lon_all)) lon_all <- frame_info$all_lon
    if (is.null(lat_all)) lat_all <- frame_info$all_lat
    tryCatch({
      xl <- frame_info$xlim; yl <- frame_info$ylim
      poly_ll <- sf::st_sfc(sf::st_polygon(list(rbind(c(xl[1], yl[1]), c(xl[2], yl[1]), c(xl[2], yl[2]), c(xl[1], yl[2]), c(xl[1], yl[1])))), crs = 4326L)
      sf::st_transform(poly_ll, target_crs)
    }, error = function(e) NULL)
  } else NULL
  ok_ll <- !is.null(lon_all) && !is.null(lat_all) && length(lon_all) == length(lat_all) && any(is.finite(lon_all) & is.finite(lat_all))
  pts_all <- if (ok_ll) tryCatch({
    keep_p <- is.finite(lon_all) & is.finite(lat_all)
    d_p <- data.frame(lon = as.numeric(lon_all[keep_p]), lat = as.numeric(lat_all[keep_p]))
    sf::st_transform(sf::st_as_sf(d_p, coords = c("lon", "lat"), crs = 4326L), target_crs)
  }, error = function(e) NULL) else NULL
  if (is.null(bb_na) || is.null(bb_box)) return(p_main)

  in_k <- paste0("inset_", as.character(target_crs)[1L])
  land_in <- if (exists(".na_basemap_cache", inherits = TRUE)) get0(in_k, envir = .na_basemap_cache, inherits = FALSE) else NULL
  if (is.null(land_in)) {
    land_in <- tryCatch(suppressWarnings(sf::st_simplify(sf_pair$land, dTolerance = if (as.integer(target_crs) == 4326L) 0.12 else 12000.0)), error = function(e) sf_pair$land)
    if (exists(".na_basemap_cache", inherits = TRUE)) assign(in_k, land_in, envir = .na_basemap_cache)
  }
  p_in <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = land_in, fill = "#F8FAFC", color = "#94A3B8", linewidth = 0.22)
  if (!is.null(pts_all) && nrow(pts_all) > 0L) {
    p_in <- p_in + ggplot2::geom_sf(data = pts_all, color = "#334155", size = 0.45, alpha = 0.65)
  }
  p_in <- p_in +
    ggplot2::geom_sf(data = bb_box, fill = grDevices::adjustcolor("#D55E00", alpha.f = 0.12), color = "#D55E00", linewidth = 0.55) +
    ggplot2::coord_sf(crs = target_crs, xlim = c(as.numeric(bb_na["xmin"]), as.numeric(bb_na["xmax"])),
                      ylim = c(as.numeric(bb_na["ymin"]), as.numeric(bb_na["ymax"])), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = grDevices::adjustcolor("#EEF4F8", alpha.f = 0.94), color = "#64748B", linewidth = 0.45),
      plot.margin = ggplot2::margin(1, 1, 1, 1, unit = "pt")
    )
  p_main + patchwork::inset_element(p_in, left = 0.015, bottom = 0.72, right = 0.27, top = 0.985, align_to = "panel")
}

build_us_canada_basemap_layers <- function(lon_vec = c(-96.0, -75.0), lat_vec = c(30.0, 44.0), target_crs = 5070L, geographic_scope = "auto") {
  build_na_projected_basemap_gg(lon_vec = lon_vec, lat_vec = lat_vec, target_crs = target_crs, geographic_scope = geographic_scope)
}
