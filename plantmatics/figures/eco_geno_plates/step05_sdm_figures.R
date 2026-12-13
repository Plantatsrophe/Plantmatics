if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/eco_geno_plates/step05_sdm_figures.R
# Terrestrial-masked EPSG:5070 SDM suitability plates with Boyce P/E insets.
# ==============================================================================

if (!exists("build_sdm_multi_auc_lollipop_05c", mode = "function")) {
  for (.c_vp in c("plantmatics/figures/eco_geno_plates/step05c_validation_panels.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step05c_validation_panels.R"))) {
    if (!is.na(.c_vp) && nzchar(.c_vp) && file.exists(.c_vp)) { source(.c_vp); break }
  }
}

if (!exists("build_global_projected_basemap_gg", mode = "function") && file.exists("plantmatics/figures/shared/basemap_global_adaptive.R")) {
  tryCatch(source("plantmatics/figures/shared/basemap_global_adaptive.R"), error = function(e) NULL)
}

.load_na_sf_5070 <- function() {
  if (exists("load_canonical_na_sf", mode = "function")) return(load_canonical_na_sf(5070L))
  if (exists(".get_cached_na_sf", mode = "function")) return(.get_cached_na_sf(5070L))
  list(land = NULL, states = NULL, admin1 = NULL, lakes = NULL, land_terrestrial = NULL)
}

.sdm_filter_occ <- function(d_in) {
  if (exists("filter_map_occurrences_r", mode = "function")) return(filter_map_occurrences_r(d_in, lon_col = "decimalLongitude", lat_col = "decimalLatitude"))
  list(clean_df = d_in, uncertain_type_df = d_in[0L, , drop = FALSE], n_quarantined_non_type = 0L)
}

.sdm_proj_xy <- function(d_in, projected = TRUE) {
  if (is.null(d_in) || nrow(d_in) == 0L) return(data.frame())
  lon <- suppressWarnings(as.numeric(d_in$decimalLongitude)); lat <- suppressWarnings(as.numeric(d_in$decimalLatitude))
  ok <- is.finite(lon) & is.finite(lat) & abs(lat) <= 90 & abs(lon) <= 180; if (!any(ok)) return(data.frame())
  sub <- d_in[ok, , drop = FALSE]; sub$lon_num <- lon[ok]; sub$lat_num <- lat[ok]; sub$px <- sub$lon_num; sub$py <- sub$lat_num
  if (isTRUE(projected) && requireNamespace("sf", quietly = TRUE)) {
    xy <- tryCatch(sf::st_coordinates(sf::st_transform(sf::st_as_sf(sub, coords = c("lon_num", "lat_num"), crs = 4326), 5070L)), error = function(e) NULL)
    if (!is.null(xy) && nrow(xy) == nrow(sub)) { sub$px <- as.numeric(xy[, 1L]); sub$py <- as.numeric(xy[, 2L]) }
  }
  sub
}

.sdm_overlay_types <- function(p, clean_p, unc_p, x_col = "px", y_col = "py", facet_col = NULL) {
  cm <- intersect(names(clean_p), names(unc_p))
  t_all <- if (nrow(clean_p) > 0L && nrow(unc_p) > 0L) rbind(clean_p[, cm, drop = FALSE], unc_p[, cm, drop = FALSE]) else if (nrow(unc_p) > 0L) unc_p else clean_p
  if (nrow(t_all) == 0L || !all(c(x_col, y_col) %in% names(t_all))) return(p)
  if (is.null(facet_col)) {
    if (!exists("add_nomenclatural_type_layer_gg", mode = "function")) return(p)
    return(add_nomenclatural_type_layer_gg(p, t_all, x_col, y_col, show_uncertain_coord = TRUE))
  }
  if (!exists("classify_type_plot_tier_r", mode = "function") || !(facet_col %in% names(t_all))) return(p)
  t_all$.tier <- classify_type_plot_tier_r(t_all)
  t_all <- t_all[t_all$.tier != "None" & is.finite(suppressWarnings(as.numeric(t_all[[x_col]]))) & is.finite(suppressWarnings(as.numeric(t_all[[y_col]]))), , drop = FALSE]
  if (nrow(t_all) == 0L) return(p)
  for (sp in list(
    list(tr = "Confirmed_Type_Control", s1 = 23, f1 = NA, z1 = 3.3, c1 = "#332288", s2 = 5, z2 = 1.9, c2 = "#111827"),
    list(tr = "Type_Synonymy_Candidate", s1 = 24, f1 = NA, z1 = 3.2, c1 = "#882255", s2 = 2, z2 = 1.8, c2 = "#882255"),
    list(tr = "Passive_Type_Uncertain_Coord", s1 = 1, f1 = NA, z1 = 3.4, c1 = "#64748B", s2 = 5, z2 = 1.8, c2 = "#64748B")
  )) {
    sd_t <- t_all[t_all$.tier == sp$tr, , drop = FALSE]
    if (nrow(sd_t) > 0L) {
      p <- p + ggplot2::geom_point(data = sd_t, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]]), shape = sp$s1, fill = sp$f1, size = sp$z1, stroke = 0.95, color = sp$c1, inherit.aes = FALSE, show.legend = FALSE) +
        ggplot2::geom_point(data = sd_t, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]]), shape = sp$s2, size = sp$z2, stroke = 0.80, color = sp$c2, inherit.aes = FALSE, show.legend = FALSE)
    }
  }
  p
}

.sdm_raster_to_proj_df <- function(r_obj, max_cells = 45000L, target_crs = "EPSG:5070", na_sf = NULL) {
  if (is.null(r_obj) || !requireNamespace("terra", quietly = TRUE)) return(list(df = data.frame(), projected = FALSE))
  tryCatch({
    r_use <- if (terra::ncell(r_obj) > max_cells) terra::aggregate(r_obj, fact = max(2L, ceiling(sqrt(terra::ncell(r_obj) / max_cells))), fun = "mean", na.rm = TRUE) else r_obj
    is_proj <- FALSE; r_out <- r_use
    if (requireNamespace("sf", quietly = TRUE)) {
      if (!nzchar(terra::crs(r_use))) terra::crs(r_use) <- "EPSG:4326"
      r_tmp <- tryCatch(terra::project(r_use, target_crs, method = "bilinear"), error = function(e) NULL)
      if (!is.null(r_tmp) && terra::ncell(r_tmp) > 0L) {
        if (exists("mask_sdm_raster_terrestrial_5070", mode = "function")) r_tmp <- mask_sdm_raster_terrestrial_5070(r_tmp, na_sf)
        d_chk <- as.data.frame(r_tmp, xy = TRUE, na.rm = TRUE)
        if (ncol(d_chk) >= 3L && nrow(d_chk) > 0L && any(is.finite(d_chk[[3L]]))) { r_out <- r_tmp; is_proj <- TRUE }
      }
    }
    d_r <- as.data.frame(r_out, xy = TRUE, na.rm = TRUE)
    if (ncol(d_r) < 3L || nrow(d_r) == 0L) return(list(df = data.frame(), projected = FALSE))
    names(d_r)[1:3] <- c("x", "y", "suitability")
    list(df = d_r[is.finite(d_r$suitability), c("x", "y", "suitability"), drop = FALSE], projected = is_proj)
  }, error = function(e) list(df = data.frame(), projected = FALSE))
}

.sdm_stack_to_proj_dfs <- function(r_list, max_cells = 18000L, target_crs = "EPSG:5070", na_sf = NULL) {
  n_l <- length(r_list); if (n_l == 0L) return(list())
  if (n_l >= 2L && requireNamespace("terra", quietly = TRUE)) {
    ok_r <- vapply(r_list, function(x) !is.null(x) && inherits(x, "SpatRaster") && terra::nlyr(x) == 1L, logical(1))
    if (sum(ok_r) >= 2L) {
      stk <- tryCatch(terra::rast(unname(r_list[ok_r])), error = function(e) NULL)
      if (!is.null(stk) && terra::nlyr(stk) == sum(ok_r)) {
        st_res <- tryCatch({
          names(stk) <- sprintf("b%d", seq_len(terra::nlyr(stk)))
          r_u <- if (terra::ncell(stk) > max_cells) terra::aggregate(stk, fact = max(2L, ceiling(sqrt(terra::ncell(stk) / max_cells))), fun = "mean", na.rm = TRUE) else stk
          is_p <- FALSE; r_o <- r_u; d_all <- NULL
          if (requireNamespace("sf", quietly = TRUE)) {
            if (!nzchar(terra::crs(r_u))) terra::crs(r_u) <- "EPSG:4326"
            r_t <- tryCatch(terra::project(r_u, target_crs, method = "bilinear"), error = function(e) NULL)
            if (!is.null(r_t) && terra::ncell(r_t) > 0L) {
              if (exists("mask_sdm_raster_terrestrial_5070", mode = "function")) r_t <- mask_sdm_raster_terrestrial_5070(r_t, na_sf)
              dc <- as.data.frame(r_t, xy = TRUE, na.rm = FALSE)
              if (ncol(dc) >= (2L + terra::nlyr(r_t)) && nrow(dc) > 0L && any(is.finite(as.matrix(dc[, -(1:2), drop = FALSE])))) { r_o <- r_t; is_p <- TRUE; d_all <- dc }
            }
          }
          if (is.null(d_all)) d_all <- as.data.frame(r_o, xy = TRUE, na.rm = FALSE)
          ok_pos <- which(ok_r); out <- vector("list", n_l); names(out) <- names(r_list)
          for (bi in seq_along(ok_pos)) {
            vals <- d_all[[2L + bi]]; fm <- is.finite(vals)
            out[[ok_pos[bi]]] <- if (any(fm)) list(df = data.frame(x = d_all[[1L]][fm], y = d_all[[2L]][fm], suitability = vals[fm]), projected = is_p) else list(df = data.frame(), projected = FALSE)
          }
          for (mi in which(!ok_r)) out[[mi]] <- .sdm_raster_to_proj_df(r_list[[mi]], max_cells = max_cells, target_crs = target_crs, na_sf = na_sf)
          out
        }, error = function(e) NULL)
        if (!is.null(st_res)) return(st_res)
      }
    }
  }
  lapply(r_list, .sdm_raster_to_proj_df, max_cells = max_cells, target_crs = target_crs, na_sf = na_sf)
}

render_step05c_sdm_suitability_png <- function(
  df, focal_rasters = NULL, multi_rasters = NULL, perf_df = NULL, resp_df = NULL,
  roc_df = NULL, boyce_df = NULL, figures_dir = "outputs/figures", focal_taxon = "", out_sdm_path = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- as.character(figures_dir); dir.create(fdir, recursive = TRUE, showWarnings = FALSE); vdf <- as.data.frame(df, stringsAsFactors = FALSE); if (nrow(vdf) == 0L) return(invisible(""))
  if (!("decimalLongitude" %in% names(vdf)) && "longitude" %in% names(vdf)) vdf$decimalLongitude <- vdf$longitude
  if (!("decimalLatitude" %in% names(vdf)) && "latitude" %in% names(vdf)) vdf$decimalLatitude <- vdf$latitude
  grp_col_sdm <- if (is.list(multi_rasters) && any(grepl("^Ecotype_", names(multi_rasters))) && "analysis_group" %in% names(vdf)) "analysis_group" else NULL
  vdf$plot_group <- resolve_plot_group_labels(vdf, group_col = grp_col_sdm); active_groups <- sort(unique(vdf$plot_group[!is.na(vdf$plot_group) & nzchar(vdf$plot_group)]))
  pal_map <- if (exists("get_fixed_taxon_palette_r", mode = "function") && any(grepl("^Packera[[:space:]]", active_groups))) get_fixed_taxon_palette_r(active_groups) else get_combinatorial_palette_r(active_groups)
  shp_map <- if (exists("get_fixed_taxon_shapes_r", mode = "function") && any(grepl("^Packera[[:space:]]", active_groups))) get_fixed_taxon_shapes_r(active_groups) else get_combinatorial_hollow_shapes_r(active_groups)
  cnt_sdm <- table(vdf$plot_group)
  .fmt_eco_05c <- function(v) {
    s <- gsub("_", " ", as.character(v))
    for (pr in list(c("outcrop ler 10km", "Outcrop LER"), c("ssurgo disk outcrop prob", "Disk Outcrop Prob."), c("ssurgo disk lithic prob", "Disk Lithic Prob."), c("ssurgo disk hydric prob", "Disk Hydric Prob."), c("dtb abs cm 250m", "Bedrock Depth 250m"), c("sedimentary thickness m", "Regolith Thickness"), c("topo tpi 100m", "TPI 100m"), c("topo tpi 1000m", "TPI 1000m"), c("topo twi 30m", "TWI"), c("topo tpi 30m", "TPI"), c("topo hli 30m", "HLI"), c("topo slope deg", "Slope"), c("fine soil ph", "Soil pH"), c("soil ca mg molar ratio", "Ca:Mg"), c("fine bedrock depth cm", "Bedrock Depth"), c("lithic outcrop index", "Lithic Outcrop"), c("wetland seepage index", "Wetland Seepage"), c("elevation m", "Elevation"))) s <- gsub(pr[1L], pr[2L], s, ignore.case = TRUE)
    sub("^(Ecotype [0-9]+) (.+)$", "\\1 (\\2)", s)
  }
  lbl_exprs <- if (any(grepl("^Ecotype_", active_groups))) {
    stats::setNames(vapply(active_groups, function(g) sprintf("%s (n=%d)", .fmt_eco_05c(g), as.integer(cnt_sdm[[g]])), character(1)), active_groups)
  } else {
    ex <- format_icn_label_vec(active_groups, abbreviate_genus = TRUE, counts_map = cnt_sdm); names(ex) <- active_groups; ex
  }

  na_sf <- .load_na_sf_5070()
  adm_sf <- if (!is.null(na_sf$admin1)) na_sf$admin1 else na_sf$states
  water_bg <- ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA))
  .app_q <- function(s, nq, ninb = 0L) { l2 <- c(if (is.finite(nq) && nq > 0L) sprintf("%d centroid/inst. non-types excluded", as.integer(nq)) else NULL, if (is.finite(ninb) && ninb > 0L) sprintf("+%d inbound reassigned", as.integer(ninb)) else NULL); if (length(l2) > 0L) paste0(s, "\n", paste(l2, collapse = " | ")) else s }
  .inb_mask_sdm <- function(d) if (!is.data.frame(d) || nrow(d) == 0L) logical(0) else ((if ("is_reassigned_inbound" %in% names(d)) tolower(trimws(as.character(d$is_reassigned_inbound))) %in% c("true", "1", "t", "yes") else rep(FALSE, nrow(d))) | (if ("determiner_tier" %in% names(d)) !is.na(d$determiner_tier) & trimws(as.character(d$determiner_tier)) == "Reassigned_Passive" else rep(FALSE, nrow(d))))

  build_suitability_panel <- function(r_info, pts_sub, title_expr, sub_txt = "", add_locator = FALSE) {
    r_df <- if (is.list(r_info) && is.data.frame(r_info$df)) r_info$df else data.frame()
    if (nrow(r_df) > 0L) r_df <- r_df[is.finite(r_df$x) & is.finite(r_df$y) & is.finite(r_df$suitability), , drop = FALSE]
    occ_s <- .sdm_filter_occ(pts_sub); sub_u <- .app_q(sub_txt, occ_s$n_quarantined_non_type, sum(.inb_mask_sdm(occ_s$clean_df)))
    is_proj <- is.list(r_info) && isTRUE(r_info$projected) && !is.null(adm_sf)
    if (nrow(r_df) > 0L) {
      clean_p <- .sdm_proj_xy(occ_s$clean_df, projected = is_proj)
      unc_p <- .sdm_proj_xy(occ_s$uncertain_type_df, projected = is_proj)
      if (is_proj && requireNamespace("sf", quietly = TRUE)) {
        vp <- if (exists("resolve_sdm_viewport_5070", mode = "function")) resolve_sdm_viewport_5070(r_df, clean_p, narrow_zoom = TRUE) else list(xlim = range(r_df$x), ylim = range(r_df$y), is_zoomed = FALSE)
        bb_c <- sf::st_bbox(c(xmin = vp$xlim[1L] - 120000, ymin = vp$ylim[1L] - 120000, xmax = vp$xlim[2L] + 120000, ymax = vp$ylim[2L] + 120000), crs = 5070L)
        adm_v <- tryCatch(suppressWarnings(sf::st_simplify(sf::st_crop(adm_sf, bb_c), dTolerance = 1200, preserveTopology = TRUE)), error = function(e) adm_sf)
        lk_v <- if (!is.null(na_sf$lakes)) tryCatch(suppressWarnings(sf::st_simplify(sf::st_crop(na_sf$lakes, bb_c), dTolerance = 1200, preserveTopology = TRUE)), error = function(e) na_sf$lakes) else NULL
        p_m <- ggplot2::ggplot() +
          ggplot2::geom_sf(data = adm_v, fill = "#F3F4F6", color = NA, inherit.aes = FALSE) +
          ggplot2::geom_raster(data = r_df, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$suitability), alpha = 0.94, na.rm = TRUE) +
          ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 1), name = "Suitability", guide = ggplot2::guide_colorbar(barwidth = grid::unit(7.5, "cm"), barheight = grid::unit(0.40, "cm"), title.vjust = 0.85))
        if (!is.null(lk_v) && nrow(lk_v) > 0L) p_m <- p_m + ggplot2::geom_sf(data = lk_v, fill = "#EEF4F8", color = "#94A3B8", linewidth = 0.22, inherit.aes = FALSE)
        p_m <- p_m + ggplot2::geom_sf(data = adm_v, fill = NA, color = "#94A3B8", linewidth = 0.26, inherit.aes = FALSE)
        if (nrow(clean_p) > 0L) {
          cp_s <- if (nrow(clean_p) > 350L) clean_p[unique(round(seq(1L, nrow(clean_p), length.out = 350L))), , drop = FALSE] else clean_p
          p_m <- p_m + ggplot2::geom_point(data = cp_s, ggplot2::aes(x = .data$px, y = .data$py), shape = 1, size = if (nrow(clean_p) > 200L) 1.25 else 1.95, stroke = 0.60, color = "#FF6B00", alpha = if (nrow(clean_p) > 200L) 0.45 else 0.80, inherit.aes = FALSE)
          inb_p <- clean_p[.inb_mask_sdm(clean_p), , drop = FALSE]
          if (nrow(inb_p) > 0L) p_m <- p_m + ggplot2::geom_point(data = inb_p, ggplot2::aes(x = .data$px, y = .data$py), shape = 5L, fill = NA, size = 2.8, stroke = 0.85, color = "#0E7490", inherit.aes = FALSE)
        }
        p_m <- .sdm_overlay_types(p_m, clean_p, unc_p, "px", "py")
        bb_r <- c(xmin = vp$xlim[1L], xmax = vp$xlim[2L], ymin = vp$ylim[1L], ymax = vp$ylim[2L])
        if (exists("add_projected_scale_north_gg", mode = "function")) p_m <- add_projected_scale_north_gg(p_m, bb_r)
        p_out <- p_m + ggplot2::coord_sf(crs = 5070L, xlim = vp$xlim, ylim = vp$ylim, expand = FALSE) + theme_plantmatics_pub(base_size = 10.8) + water_bg + ggplot2::labs(title = title_expr, subtitle = sub_u, x = NULL, y = NULL)
        if (isTRUE(add_locator) && (isTRUE(vp$is_zoomed) || isTRUE(vp$has_west_outliers)) && exists("attach_continental_locator_inset_gg", mode = "function")) {
          p_out <- attach_continental_locator_inset_gg(p_out, bb_r, lon_all = clean_p$lon_num, lat_all = clean_p$lat_num)
        }
        return(p_out)
      }
      cos_l <- cos(mean(range(r_df$y, na.rm = TRUE)) * pi / 180.0)
      p_m <- ggplot2::ggplot() +
        ggplot2::geom_raster(data = r_df, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$suitability), alpha = 0.90, na.rm = TRUE) +
        ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 1), name = "Suitability")
      if (nrow(clean_p) > 0L) p_m <- p_m + ggplot2::geom_point(data = clean_p, ggplot2::aes(x = .data$px, y = .data$py), shape = 1, size = 2.0, stroke = 0.8, color = "#FF6B00", alpha = 0.88)
      p_m <- .sdm_overlay_types(p_m, clean_p, unc_p, "px", "py")
      return(p_m + ggplot2::coord_fixed(ratio = 1.0 / max(0.25, cos_l), xlim = range(r_df$x), ylim = range(r_df$y), expand = FALSE) + theme_plantmatics_pub(base_size = 10.8) + water_bg + ggplot2::labs(title = title_expr, subtitle = sub_u, x = "Longitude (\u00b0E)", y = "Latitude (\u00b0N)"))
    }
    if (exists("build_global_projected_basemap_gg", mode = "function") && exists("project_global_lonlat_points_r", mode = "function")) {
      m_ctx <- build_global_projected_basemap_gg(occ_s$clean_df$decimalLongitude, occ_s$clean_df$decimalLatitude)
      clean_p <- project_global_lonlat_points_r(occ_s$clean_df, m_ctx)
      unc_p <- project_global_lonlat_points_r(occ_s$uncertain_type_df, m_ctx)
    } else {
      m_ctx <- build_na_projected_basemap_gg(occ_s$clean_df$decimalLongitude, occ_s$clean_df$decimalLatitude)
      clean_p <- project_lonlat_points_r(occ_s$clean_df, m_ctx); unc_p <- project_lonlat_points_r(occ_s$uncertain_type_df, m_ctx)
    }
    p_m <- m_ctx$plot
    if (nrow(clean_p) > 0L) {
      p_m <- p_m + ggplot2::geom_point(data = clean_p, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$plot_group, shape = .data$plot_group), size = 2.3, stroke = 0.85, alpha = 0.84) +
        ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") + ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group")
    }
    p_m <- .sdm_overlay_types(p_m, clean_p, unc_p, "map_x", "map_y")
    p_m <- apply_high_richness_legend_gg(p_m, length(active_groups))
    p_m + ggplot2::labs(title = title_expr, subtitle = sub_u, x = if (isTRUE(m_ctx$projected)) NULL else "Longitude (\u00b0E)", y = if (isTRUE(m_ctx$projected)) NULL else "Latitude (\u00b0N)")
  }

  has_multi_sdm <- is.list(multi_rasters) && length(multi_rasters) >= 2L
  has_focal_sdm <- is.list(focal_rasters) && (!is.null(focal_rasters$maxent) || !is.null(focal_rasters$ensemble))
  p_multi_grid <- NULL; p_zoom_endemic <- NULL; n_rows_multi <- 0L
  if (has_multi_sdm) {
    is_ecotype_m <- any(grepl("^(Ecotype|Morphotype|Complex|Cluster)", names(multi_rasters)))
    .fmt_sdm_strip <- function(v) {
      vc <- as.character(v); if (length(vc) == 0L) return(character(0))
      u <- unique(vc)
      lbl_u <- if (!is_ecotype_m && exists("format_icn_repel_plotmath_vec", mode = "function")) {
        format_icn_repel_plotmath_vec(abbreviate_icn_taxon(u, abbreviate_genus = TRUE), bold_latin = TRUE)
      } else if (is_ecotype_m) wrap_clean_label_r(.fmt_eco_05c(u), width = 26L) else wrap_clean_label_r(gsub("_", " ", abbreviate_icn_taxon(u, abbreviate_genus = TRUE)), width = 22L)
      lbl_u[match(vc, u)]
    }
    raw_infos <- .sdm_stack_to_proj_dfs(multi_rasters, max_cells = 55000L, na_sf = na_sf)
    grid_infos <- lapply(seq_along(multi_rasters), function(ki) { ri <- raw_infos[[ki]]; if (nrow(ri$df) > 0L) ri$df$taxon_lbl <- .fmt_sdm_strip(names(multi_rasters)[ki]); ri })
    proj_m <- all(vapply(grid_infos, function(ri) nrow(ri$df) == 0L || isTRUE(ri$projected), logical(1))) && !is.null(adm_sf)
    grid_all <- do.call(rbind, lapply(grid_infos, `[[`, "df"))
    if (!is.null(grid_all) && nrow(grid_all) > 0L) grid_all <- grid_all[is.finite(grid_all$x) & is.finite(grid_all$y) & is.finite(grid_all$suitability), , drop = FALSE]
    if (!is.null(grid_all) && nrow(grid_all) > 0L) {
      occ_all <- .sdm_filter_occ(vdf)
      np_note <- if (is_ecotype_m && "stream_b_nunes_p" %in% names(vdf) && any(is.finite(suppressWarnings(as.numeric(vdf$stream_b_nunes_p))))) {
        npv <- stats::na.omit(suppressWarnings(as.numeric(vdf$stream_b_nunes_p)))[1L]
        sprintf("Stream B Potts-MRF substrate regimes (Nunes-Pearson p = %.4f) | ", npv)
      } else ""
      sub_e_txt <- .app_q(paste0(np_note, "Terrestrial-masked surfaces | Orange \u25cb: herbarium presence | Double \u25c7: Confirmed Type Control"), occ_all$n_quarantined_non_type)
      cln_e <- .sdm_proj_xy(occ_all$clean_df, projected = proj_m); unc_e <- .sdm_proj_xy(occ_all$uncertain_type_df, projected = proj_m)
      if (!is_ecotype_m && exists("build_zoomed_narrow_endemic_sdm_row_05c", mode = "function")) {
        p_zoom_endemic <- build_zoomed_narrow_endemic_sdm_row_05c(raw_infos, names(multi_rasters), cln_e, na_sf, span_thresh_km = 500.0, multi_rasters = multi_rasters, unc_e = unc_e)
      }
      if (nrow(cln_e) > 0L) { cln_e$taxon_lbl <- .fmt_sdm_strip(cln_e$plot_group); cln_e <- cln_e[cln_e$taxon_lbl %in% unique(grid_all$taxon_lbl), , drop = FALSE] }
      if (nrow(unc_e) > 0L) { unc_e$taxon_lbl <- .fmt_sdm_strip(unc_e$plot_group); unc_e <- unc_e[unc_e$taxon_lbl %in% unique(grid_all$taxon_lbl), , drop = FALSE] }
      n_sp_m <- length(unique(grid_all$taxon_lbl)); ncol_m <- if (n_sp_m <= 3L) n_sp_m else min(4L, max(2L, ceiling(sqrt(n_sp_m)))); n_rows_multi <- as.integer(ceiling(n_sp_m / ncol_m))
      vp_m <- if (proj_m && exists("resolve_sdm_viewport_5070", mode = "function")) resolve_sdm_viewport_5070(grid_all, cln_e, narrow_zoom = FALSE) else list(xlim = range(grid_all$x), ylim = range(grid_all$y))
      adm_g <- adm_sf; lk_g <- na_sf$lakes
      if (proj_m && requireNamespace("sf", quietly = TRUE)) {
        bb_g <- sf::st_bbox(c(xmin = vp_m$xlim[1L] - 150000, ymin = vp_m$ylim[1L] - 150000, xmax = vp_m$xlim[2L] + 150000, ymax = vp_m$ylim[2L] + 150000), crs = 5070L)
        adm_g <- tryCatch(suppressWarnings(sf::st_simplify(sf::st_crop(adm_sf, bb_g), dTolerance = 4000, preserveTopology = TRUE)), error = function(e) adm_sf)
        if (!is.null(lk_g)) lk_g <- tryCatch(suppressWarnings(sf::st_simplify(sf::st_crop(lk_g, bb_g), dTolerance = 4000, preserveTopology = TRUE)), error = function(e) lk_g)
      }
      p_mg <- ggplot2::ggplot(grid_all, ggplot2::aes(x = .data$x, y = .data$y))
      if (proj_m) p_mg <- p_mg + ggplot2::geom_sf(data = adm_g, fill = "#F3F4F6", color = NA, inherit.aes = FALSE)
      p_mg <- p_mg + ggplot2::geom_raster(ggplot2::aes(fill = .data$suitability), na.rm = TRUE)
      if (proj_m) {
        if (!is.null(lk_g) && nrow(lk_g) > 0L) p_mg <- p_mg + ggplot2::geom_sf(data = lk_g, fill = "#EEF4F8", color = "#94A3B8", linewidth = 0.18, inherit.aes = FALSE)
        p_mg <- p_mg + ggplot2::geom_sf(data = adm_g, fill = NA, color = "#CBD5E1", linewidth = 0.22, inherit.aes = FALSE)
      }
      if (nrow(cln_e) > 0L) {
        cln_th <- do.call(rbind, lapply(split(cln_e, cln_e$taxon_lbl), function(dd) if (nrow(dd) > 220L) dd[unique(round(seq(1L, nrow(dd), length.out = 220L))), , drop = FALSE] else dd))
        p_mg <- p_mg + ggplot2::geom_point(data = cln_th, ggplot2::aes(x = .data$px, y = .data$py), shape = 1, size = 0.85, stroke = 0.45, color = "#FF6B00", alpha = 0.40, inherit.aes = FALSE)
      }
      p_mg <- .sdm_overlay_types(p_mg, cln_e, unc_e, "px", "py", facet_col = "taxon_lbl") +
        ggplot2::facet_wrap(~ taxon_lbl, ncol = ncol_m, labeller = if (!is_ecotype_m) ggplot2::label_parsed else ggplot2::label_value) +
        ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 1), name = "Ensemble Suitability", guide = ggplot2::guide_colorbar(barwidth = grid::unit(8.0, "cm"), barheight = grid::unit(0.42, "cm"), title.vjust = 0.85))
      thm_e <- ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank(), legend.margin = ggplot2::margin(2, 0, 2, 0), strip.background = ggplot2::element_rect(fill = "#F8FAFC", color = NA),
                              strip.text = ggplot2::element_text(face = "bold", size = if (is_ecotype_m && ncol_m >= 3L) 8.8 else 9.4, color = "#0F172A", lineheight = 0.94, margin = ggplot2::margin(3, 4, 3, 4)), panel.spacing = grid::unit(if (ncol_m >= 3L) 0.45 else 0.35, "lines"))
      ttl_e <- if (is_ecotype_m) sprintf("E. Comparative Ecotype Ensemble Habitat Suitability (%d Substrate Regimes%s)", n_sp_m, if (proj_m) ", EPSG:5070" else "") else sprintf("E. Comparative Multi-Taxon Ensemble Habitat Suitability (%d Modeled Taxa%s)", n_sp_m, if (proj_m) ", EPSG:5070" else "")
      p_multi_grid <- if (proj_m) {
        p_mg + ggplot2::coord_sf(crs = 5070L, xlim = vp_m$xlim, ylim = vp_m$ylim, expand = FALSE) + theme_plantmatics_pub(base_size = 10.6) + water_bg + thm_e +
          ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank()) +
          ggplot2::labs(title = ttl_e, subtitle = sub_e_txt, x = NULL, y = NULL)
      } else {
        cos_m <- cos(mean(range(grid_all$y, na.rm = TRUE)) * pi / 180.0)
        p_mg + ggplot2::coord_fixed(ratio = 1.0 / max(0.25, cos_m), expand = FALSE) + theme_plantmatics_pub(base_size = 10.6) + water_bg + thm_e +
          ggplot2::labs(title = ttl_e, subtitle = sub_e_txt, x = "Longitude (\u00b0E)", y = "Latitude (\u00b0N)")
      }
    }
  }

  f_raw <- trimws(as.character(focal_taxon)); f_tx <- if (nzchar(f_raw)) f_raw else active_groups[1L]
  pts_f <- if (has_focal_sdm && f_tx %in% vdf$plot_group) vdf[vdf$plot_group == f_tx, , drop = FALSE]
    else if (has_focal_sdm && ("species_standardized" %in% names(vdf)) && (f_tx %in% vdf$species_standardized)) vdf[vdf$species_standardized == f_tx, , drop = FALSE] else vdf
  foc_pair <- if (has_focal_sdm) .sdm_stack_to_proj_dfs(list(maxent = focal_rasters$maxent, ensemble = focal_rasters$ensemble), max_cells = 45000L, na_sf = na_sf) else list(maxent = list(df = data.frame(), projected = FALSE), ensemble = list(df = data.frame(), projected = FALSE))
  info_max <- foc_pair$maxent; info_ens <- foc_pair$ensemble
  out_canon <- file.path(fdir, "fig05c_sdm_suitability_and_distribution_map.png")

  if (nrow(info_max$df) > 0L || nrow(info_ens$df) > 0L) {
    .mk_t <- function(pre) if (exists("format_icn_title_expr", mode = "function")) format_icn_title_expr(prefix = pre, taxon = f_tx) else paste0(pre, gsub("_", " ", f_tx))
    p_a <- build_suitability_panel(if (nrow(info_max$df) > 0L) info_max else info_ens, pts_f, .mk_t("A. MaxEnt (cloglog) Suitability: "), "L1 IPP cloglog (EPSG:5070) | Orange \u25cb: presence | \u25c7: Type", add_locator = TRUE)
    p_b <- build_suitability_panel(if (nrow(info_ens$df) > 0L) info_ens else info_max, pts_f, .mk_t("B. Spatial RF + MaxEnt Ensemble: "), "CBI/AUC ensemble (EPSG:5070) | Orange \u25cb: presence | \u25c7: Type", add_locator = FALSE)
    p_c <- if (exists("build_sdm_response_curves_gg", mode = "function")) build_sdm_response_curves_gg(resp_df) else ggplot2::ggplot() + theme_plantmatics_pub(base_size = 11.0) + ggplot2::labs(title = "C. Marginal Response Curves")
    p_d <- if (exists("build_sdm_focal_roc_boyce_05c", mode = "function")) build_sdm_focal_roc_boyce_05c(roc_df, boyce_df, perf_df, f_tx) else ggplot2::ggplot() + theme_plantmatics_pub(base_size = 10.8) + ggplot2::labs(title = "D. Spatial Block-CV ROC & Boyce Calibration")

    if (!is.null(p_multi_grid) && (!nzchar(f_raw) || (length(multi_rasters) >= 6L && !any(grepl("^(Ecotype|Morphotype)_", names(multi_rasters)))))) {
      p_auc_multi <- if (exists("build_sdm_multi_auc_lollipop_05c", mode = "function")) build_sdm_multi_auc_lollipop_05c(perf_df) else p_d
      p_b_multi <- if (exists("build_sdm_auc_cbi_quadrant_05c", mode = "function")) build_sdm_auc_cbi_quadrant_05c(perf_df) else p_c
      p_mg_clean <- p_multi_grid + ggplot2::labs(title = sprintf("C. Comparative Multi-Taxon Ensemble Habitat Suitability (%d Modeled Taxa, EPSG:5070)", length(unique(grid_all$taxon_lbl))))
      plate_05c <- if (!is.null(p_zoom_endemic)) {
        ((p_auc_multi | p_b_multi) / p_mg_clean / p_zoom_endemic) + patchwork::plot_layout(heights = c(0.92, max(1.42, 0.80 * n_rows_multi), 0.86))
      } else {
        ((p_auc_multi | p_b_multi) / p_mg_clean) + patchwork::plot_layout(heights = c(0.94, max(1.45, 0.82 * n_rows_multi)))
      }
      plate_05c <- plate_05c + patchwork::plot_annotation(title = "Multi-Taxon Ensemble Species Distribution Modeling & Spatial-Block Validation", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
      h_tot <- 5.6 + 2.75 * n_rows_multi + (if (!is.null(p_zoom_endemic)) 3.1 else 0.0)
      return(save_packera_png_300(plate_05c, out_canon, width = 14.4, height = h_tot, also_copy_to = out_sdm_path))
    }
    top_ab <- (p_a | p_b) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank(), legend.margin = ggplot2::margin(2, 0, 2, 0))
    if (exists("compose_focal_with_ecotypes_05c", mode = "function")) {
      return(compose_focal_with_ecotypes_05c(top_ab, p_c, p_d, p_multi_grid, n_rows_multi, out_canon, out_sdm_path, focal_taxon = f_tx))
    }
    ttl_f <- if (nzchar(f_tx) && exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("", f_tx, ": Ensemble Species Distribution Modeling & Spatial-Block Validation", bold_all = TRUE) else "Focal Ensemble Species Distribution Modeling & Spatial-Block Validation"
    plate_05c <- (top_ab / (p_c | p_d)) + patchwork::plot_layout(heights = c(1.26, 0.98)) + patchwork::plot_annotation(title = ttl_f, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
    return(save_packera_png_300(plate_05c, out_canon, width = 14.6, height = 10.4, also_copy_to = out_sdm_path))
  }

  f_sp_fb <- if (nzchar(f_raw)) f_raw else if ("species_standardized" %in% names(vdf)) { u_s <- unique(trimws(stats::na.omit(as.character(vdf$species_standardized)))); u_s <- u_s[nzchar(u_s) & u_s != "Unknown"]; if (length(u_s) == 1L) u_s[1L] else "" } else ""
  crs_tag <- if (exists("resolve_global_crs_spec_r", mode = "function")) resolve_global_crs_spec_r(vdf$decimalLongitude, vdf$decimalLatitude)$crs_label else "Albers EPSG:5070"
  ttl_geo <- if (nzchar(f_sp_fb) && exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("", f_sp_fb, sprintf(": Geographic Distribution (%s)", crs_tag), bold_all = TRUE) else sprintf("Equal-Area Projected Geographic Distribution (%s)", crs_tag)
  p_geo <- build_suitability_panel(data.frame(), vdf, ttl_geo, "Hollow markers stratified by taxon; equal-area projected basemap")
  save_packera_png_300(p_geo, out_canon, width = 12.2, height = 8.6, also_copy_to = out_sdm_path)
}
