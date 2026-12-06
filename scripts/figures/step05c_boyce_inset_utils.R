if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step05c_boyce_inset_utils.R
# Helpers for Step 05 Plate 05C (`fig05c_sdm_suitability_and_distribution_map.png`):
#   1. Terrestrial land + Great Lakes masking for projected EPSG:5070 SpatRasters.
#   2. Hirzel et al. (2006) Continuous Boyce P/E ratio calibration inset.
#   3. Auto-zoomed regional suitability sub-strip for narrow endemics (< 500 km).
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

mask_sdm_raster_terrestrial_5070 <- function(r_proj, na_sf = NULL) {
  if (is.null(r_proj) || !requireNamespace("terra", quietly = TRUE)) return(r_proj)
  if (is.null(na_sf) && exists("load_canonical_na_sf", mode = "function")) {
    na_sf <- tryCatch(load_canonical_na_sf(5070L), error = function(e) NULL)
  }
  land_mask_sf <- if (is.list(na_sf) && !is.null(na_sf$land_terrestrial)) na_sf$land_terrestrial else if (is.list(na_sf)) na_sf$land else NULL
  if (is.null(land_mask_sf)) return(r_proj)
  tryCatch({
    lm_poly <- if (requireNamespace("sf", quietly = TRUE)) suppressWarnings(sf::st_collection_extract(sf::st_make_valid(land_mask_sf), "POLYGON")) else land_mask_sf
    v_land <- terra::vect(lm_poly)
    terra::crs(v_land) <- terra::crs(r_proj)
    r_m <- terra::mask(r_proj, v_land)
    if (!is.null(na_sf$lakes) && nrow(na_sf$lakes) > 0L) {
      lk_poly <- if (requireNamespace("sf", quietly = TRUE)) suppressWarnings(sf::st_collection_extract(sf::st_make_valid(na_sf$lakes), "POLYGON")) else na_sf$lakes
      v_lk <- terra::vect(lk_poly)
      terra::crs(v_lk) <- terra::crs(r_proj)
      r_m <- terra::mask(r_m, v_lk, inverse = TRUE)
    }
    r_m
  }, error = function(e) r_proj)
}

compute_taxon_span_km_5070 <- function(px, py) {
  ok <- is.finite(px) & is.finite(py)
  if (sum(ok) < 2L) return(0.0)
  dx <- diff(range(px[ok])) / 1000.0
  dy <- diff(range(py[ok])) / 1000.0
  sqrt(dx * dx + dy * dy)
}

resolve_sdm_viewport_5070 <- function(r_df, clean_p, narrow_zoom = FALSE) {
  rx <- range(r_df$x, na.rm = TRUE); ry <- range(r_df$y, na.rm = TRUE)
  if (nrow(clean_p) >= 2L) {
    span_km <- compute_taxon_span_km_5070(clean_p$px, clean_p$py)
    if (isTRUE(narrow_zoom) && span_km < 500.0) {
      pad_m <- max(175000.0, span_km * 1000.0 * 0.55)
      cx <- range(clean_p$px, na.rm = TRUE); cy <- range(clean_p$py, na.rm = TRUE)
      zx <- c(max(rx[1L], cx[1L] - pad_m), min(rx[2L], cx[2L] + pad_m))
      zy <- c(max(ry[1L], cy[1L] - pad_m), min(ry[2L], cy[2L] + pad_m))
      if (diff(zx) > 60000.0 && diff(zy) > 60000.0) return(list(xlim = zx, ylim = zy, is_zoomed = TRUE, span_km = span_km))
    }
    if (exists("resolve_map_framing_ll", mode = "function") && "lon_num" %in% names(clean_p) && requireNamespace("sf", quietly = TRUE)) {
      fr <- resolve_map_framing_ll(clean_p$lon_num, clean_p$lat_num)
      if (is.numeric(fr$xlim) && length(fr$xlim) == 2L && fr$xlim[1L] >= -106.0) {
        eg <- expand.grid(lon = seq(fr$xlim[1L], fr$xlim[2L], length.out = 20L), lat = seq(fr$ylim[1L], fr$ylim[2L], length.out = 20L))
        xy_f <- tryCatch(sf::st_coordinates(sf::st_transform(sf::st_as_sf(eg, coords = c("lon", "lat"), crs = 4326L), 5070L)), error = function(e) NULL)
        if (!is.null(xy_f)) {
          ex <- c(max(rx[1L], min(xy_f[, 1L])), min(rx[2L], max(xy_f[, 1L])))
          ey <- c(max(ry[1L], min(xy_f[, 2L])), min(ry[2L], max(xy_f[, 2L])))
          if (diff(ex) > 250000.0 && diff(ey) > 250000.0) return(list(xlim = ex, ylim = ey, is_zoomed = FALSE, has_west_outliers = isTRUE(fr$has_western_outliers), span_km = span_km))
        }
      }
    }
  }
  list(xlim = rx, ylim = ry, is_zoomed = FALSE, has_west_outliers = FALSE, span_km = NA_real_)
}

build_boyce_pe_inset_gg <- function(boyce_df, boyce_r = NA_real_) {
  if (is.null(boyce_df) || !is.data.frame(boyce_df) || nrow(boyce_df) < 3L || !all(c("suitability", "pe_ratio") %in% names(boyce_df))) {
    return(NULL)
  }
  bdf <- data.frame(
    suit = suppressWarnings(as.numeric(boyce_df$suitability)),
    pe = suppressWarnings(as.numeric(boyce_df$pe_ratio))
  )
  bdf <- bdf[is.finite(bdf$suit) & is.finite(bdf$pe) & bdf$pe >= 0, , drop = FALSE]
  if (nrow(bdf) < 3L) return(NULL)
  bdf <- bdf[order(bdf$suit), , drop = FALSE]
  ttl_in <- if (is.finite(boyce_r)) sprintf("Boyce P/E (r = %+.2f)", boyce_r) else "Boyce P/E Curve"
  ggplot2::ggplot(bdf, ggplot2::aes(x = .data$suit, y = .data$pe)) +
    ggplot2::geom_hline(yintercept = 1.0, linetype = "dashed", color = "#D55E00", linewidth = 0.45) +
    ggplot2::geom_line(color = "#0072B2", linewidth = 0.75) +
    ggplot2::geom_point(shape = 21L, fill = "white", color = "#0072B2", size = 1.4, stroke = 0.65) +
    ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1.0), limits = c(0, 1)) +
    ggplot2::labs(title = ttl_in, x = "Suitability", y = "P / E") +
    ggplot2::theme_bw(base_size = 7.8) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 7.8, hjust = 0.5, margin = ggplot2::margin(b = 1)),
      plot.background = ggplot2::element_rect(fill = grDevices::adjustcolor("white", alpha.f = 0.92), color = "#94A3B8", linewidth = 0.35),
      panel.grid.minor = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2, 4, 2, 3)
    )
}

build_zoomed_narrow_endemic_sdm_row_05c <- function(raw_infos, multi_names, cln_e, na_sf, span_thresh_km = 500.0) {
  if (length(raw_infos) < 2L || nrow(cln_e) == 0L || is.null(na_sf$states)) return(NULL)
  end_plots <- list()
  for (ki in seq_along(raw_infos)) {
    tx_k <- multi_names[ki]
    ri <- raw_infos[[ki]]
    if (is.null(ri) || !isTRUE(ri$projected) || nrow(ri$df) == 0L) next
    pts_k <- cln_e[cln_e$plot_group == tx_k, , drop = FALSE]
    if (nrow(pts_k) < 2L) next
    sp_km <- compute_taxon_span_km_5070(pts_k$px, pts_k$py)
    if (!is.finite(sp_km) || sp_km >= span_thresh_km) next
    pad_m <- max(150000.0, sp_km * 1000.0 * 0.60)
    zx <- range(pts_k$px, na.rm = TRUE) + c(-pad_m, pad_m)
    zy <- range(pts_k$py, na.rm = TRUE) + c(-pad_m, pad_m)
    rdf_sub <- ri$df[ri$df$x >= (zx[1L] - 25000) & ri$df$x <= (zx[2L] + 25000) & ri$df$y >= (zy[1L] - 25000) & ri$df$y <= (zy[2L] + 25000), , drop = FALSE]
    if (nrow(rdf_sub) == 0L) next
    tx_short <- abbreviate_icn_taxon(tx_k, abbreviate_genus = TRUE)
    t_expr <- if (exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("", tx_short, "", bold_all = TRUE) else tx_short
    adm_sf <- if (!is.null(na_sf$admin1)) na_sf$admin1 else na_sf$states
    p_z <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = adm_sf, fill = "#F3F4F6", color = NA, inherit.aes = FALSE) +
      ggplot2::geom_tile(data = rdf_sub, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$suitability), na.rm = TRUE) +
      ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 1), guide = "none")
    if (!is.null(na_sf$lakes)) p_z <- p_z + ggplot2::geom_sf(data = na_sf$lakes, fill = "#EEF4F8", color = "#94A3B8", linewidth = 0.20, inherit.aes = FALSE)
    p_z <- p_z +
      ggplot2::geom_sf(data = adm_sf, fill = NA, color = "#CBD5E1", linewidth = 0.28, inherit.aes = FALSE) +
      ggplot2::geom_point(data = pts_k, ggplot2::aes(x = .data$px, y = .data$py), shape = 1L, size = 1.65, stroke = 0.65, color = "#FF6B00", alpha = 0.85, inherit.aes = FALSE)
    if (exists("add_projected_scale_north_gg", mode = "function")) {
      p_z <- add_projected_scale_north_gg(p_z, c(xmin = zx[1L], xmax = zx[2L], ymin = zy[1L], ymax = zy[2L]))
    }
    p_z <- p_z +
      ggplot2::coord_sf(crs = 5070L, xlim = zx, ylim = zy, expand = FALSE) +
      theme_packera_pub(base_size = 9.6) +
      ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA), axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = 9.4), plot.subtitle = ggplot2::element_text(size = 8.4), plot.margin = ggplot2::margin(3, 8, 3, 8)) +
      ggplot2::labs(title = t_expr, subtitle = sprintf("Range span = %.0f km", sp_km), x = NULL, y = NULL)
    end_plots[[length(end_plots) + 1L]] <- p_z
  }
  if (length(end_plots) == 0L) return(NULL)
  end_keep <- utils::head(end_plots, 4L)
  hdr_z <- ggplot2::ggplot() + ggplot2::theme_void() +
    ggplot2::labs(title = sprintf("D. Auto-Zoomed Regional Detail: Narrow-Endemic Taxa (< %.0f km Range Span, Individual Metric Scale Bars)", span_thresh_km)) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11.4, hjust = 0, margin = ggplot2::margin(b = 2)))
  patchwork::wrap_plots(hdr_z, patchwork::wrap_plots(end_keep, ncol = length(end_keep)), ncol = 1L, heights = c(0.11, 1.0))
}
