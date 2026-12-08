if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step03b_ect_figures.R
# Step 03 Plate 03B (`fig03b_topological_ect_and_heteroblasty.png`):
# Fixed CVD-safe species styles, adaptive focal EPA ecoregion stratification,
# legible dark #0F172A repelled labels, basal-vs-cauline focal ECT medoids,
# multi-leaf rosette dispersion filter, open spines, and Kruskal-Wallis tests.
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_03b <- function(base_size = 11.0) {
  theme_packera_pub(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
      panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.6, color = "#0F172A", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = base_size - 1.7, color = "#475569", margin = ggplot2::margin(b = 5))
    )
}

.build_ect_colorbar_strip_03b <- function() {
  cb_df <- data.frame(x = seq(-1.0, 1.0, length.out = 121L), y = 1.0)
  ggplot2::ggplot(cb_df, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$x)) +
    ggplot2::geom_tile(height = 0.55) +
    ggplot2::scale_fill_viridis_c(option = "viridis", limits = c(-1, 1), guide = "none") +
    ggplot2::scale_x_continuous(
      breaks = c(-1.0, -0.5, 0.0, 0.5, 1.0),
      labels = c("-1.0 (Sinus)", "-0.5", "0.0", "+0.5", "+1.0 (Apex)"),
      expand = c(0.01, 0.01)
    ) +
    ggplot2::labs(x = "Normalized Euler Characteristic \u03c7(r, \u03b8) Across 32 Rings \u00d7 360\u00b0 Polar Directions", y = NULL) +
    ggplot2::theme_void(base_size = 9.0) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 8.3, color = "#334155", margin = ggplot2::margin(t = 2)),
      axis.title.x = ggplot2::element_text(size = 8.6, face = "bold", color = "#1E293B", margin = ggplot2::margin(t = 3)),
      plot.margin = ggplot2::margin(2, 24, 2, 24)
    )
}

.resolve_03b_groups_and_styles <- function(spec_df) {
  if (exists(".resolve_03a_groups_and_styles", mode = "function")) return(.resolve_03a_groups_and_styles(spec_df))
  sp_raw <- resolve_plot_group_labels(spec_df)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
  shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
  list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = (length(sp_u) <= 1L), focal_sp = if (length(sp_u) == 1L) sp_u[1L] else "", leg_title = "Taxon (Fixed Monograph Key)")
}

.add_clean_repel_labels_03b <- function(p, cent_df, pal_map, is_species = TRUE) {
  if (exists(".add_clean_repel_labels_03a", mode = "function")) return(.add_clean_repel_labels_03a(p, cent_df, pal_map, is_species = is_species))
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(cent_df$lbl, bold_all = FALSE) else gsub("_", " ", cent_df$lbl)
  rep_df <- data.frame(rx = cent_df$cx, ry = cent_df$cy, rlbl = lbl_clean, rcol = as.character(pal_map[cent_df$group]), stringsAsFactors = FALSE)
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90), segment.color = rep_df$rcol, segment.size = 0.45,
      size = 3.10, parse = use_pm, label.size = 0.28, label.padding = grid::unit(0.15, "lines"),
      box.padding = 0.42, point.padding = 0.28, force = 2.6, max.overlaps = Inf, min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p
}

.build_ect_medoid_tile_03b <- function(img_path, title_expr, accent_col = NULL, accent_shp = NULL, sub_txt = "", title_sz = 7.6) {
  grob_e <- read_png_raster_grob_safe(img_path)
  if (is.null(grob_e)) return(NULL)
  p_t <- ggplot2::ggplot() +
    ggplot2::annotation_custom(grob_e, xmin = 0.04, xmax = 0.96, ymin = 0.04, ymax = 0.96) +
    ggplot2::coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::labs(title = title_expr, subtitle = if (nzchar(sub_txt)) sub_txt else NULL) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = title_sz, hjust = 0.5, color = "#0F172A", margin = ggplot2::margin(b = 1)),
      plot.subtitle = ggplot2::element_text(size = max(6.8, title_sz - 1.2), hjust = 0.5, color = "#475569", margin = ggplot2::margin(b = 2)),
      plot.margin = ggplot2::margin(2, 5, 2, 5)
    )
  if (!is.null(accent_col) && nzchar(accent_col)) {
    shp_v <- if (!is.null(accent_shp) && is.finite(accent_shp)) as.integer(accent_shp) else 1L
    p_t <- p_t +
      ggplot2::annotate("point", x = 0.11, y = 0.11, shape = 21L, size = 3.2, fill = "white", color = "white") +
      ggplot2::annotate("point", x = 0.11, y = 0.11, shape = shp_v, size = 2.15, stroke = 1.05, color = accent_col)
  }
  p_t
}

.build_ect_gallery_panel_03b <- function(ect_sub, active_groups, pal_map, shp_map, fdir, is_focal = FALSE, focal_sp = "") {
  norm_key <- function(v) gsub("[[:space:]_]+", " ", tolower(gsub("\\.", "", trimws(as.character(v)))))
  lm3_bas <- resolve_lm3_exemplar_manifest_r(fdir, zone = "basal")
  if (isTRUE(is_focal)) {
    lm3_cau <- resolve_lm3_exemplar_manifest_r(fdir, zone = "cauline")
    fk <- norm_key(focal_sp)
    pick_entry <- function(man) {
      if (length(man) == 0L) return(NULL)
      hit <- which(norm_key(names(man)) == fk)
      if (length(hit) >= 1L) man[[hit[1L]]] else man[[1L]]
    }
    eb <- pick_entry(lm3_bas); ec <- pick_entry(lm3_cau)
    tiles <- list()
    fmt_meta <- function(ent) {
      parts <- character(0)
      ar_v <- suppressWarnings(as.numeric(ent$aspect_ratio)); sol_v <- suppressWarnings(as.numeric(ent$solidity))
      if (length(ar_v) == 1L && is.finite(ar_v)) parts <- c(parts, sprintf("AR = %.2f", ar_v))
      if (length(sol_v) == 1L && is.finite(sol_v)) parts <- c(parts, sprintf("Solidity = %.2f", sol_v))
      paste(parts, collapse = " | ")
    }
    if (!is.null(eb) && !is.null(eb$image_path)) {
      tb <- .build_ect_medoid_tile_03b(eb$image_path, "Basal Rosette Medoid", sub_txt = fmt_meta(eb), title_sz = 9.8)
      if (!is.null(tb)) tiles[[length(tiles) + 1L]] <- tb
    }
    if (!is.null(ec) && !is.null(ec$image_path)) {
      tc <- .build_ect_medoid_tile_03b(ec$image_path, "Cauline Stem-Leaf Medoid", sub_txt = fmt_meta(ec), title_sz = 9.8)
      if (!is.null(tc)) tiles[[length(tiles) + 1L]] <- tc
    }
    if (length(tiles) > 0L) {
      g_hdr <- ggplot2::ggplot() + ggplot2::theme_void() +
        ggplot2::labs(
          title = "B. Native LeafMachine3 Radial ECT Medoids",
          subtitle = if (length(tiles) >= 2L) "Heteroblastic shift from basal rosette to pinnatifid cauline leaf" else "Focal taxon basal rosette radial ECT medoid"
        ) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold", size = 11.6, hjust = 0, color = "#0F172A", margin = ggplot2::margin(b = 2)),
          plot.subtitle = ggplot2::element_text(size = 9.3, hjust = 0, color = "#475569", margin = ggplot2::margin(b = 4))
        )
      grid_row <- if (length(tiles) >= 2L) patchwork::wrap_plots(tiles, ncol = 2L) else patchwork::wrap_plots(patchwork::plot_spacer(), tiles[[1L]], patchwork::plot_spacer(), ncol = 3L, widths = c(0.25, 0.50, 0.25))
      return(patchwork::wrap_plots(g_hdr, grid_row, .build_ect_colorbar_strip_03b(), ncol = 1L, heights = c(0.14, 0.90, 0.19)))
    }
  }
  gallery_plots <- list()
  if (length(lm3_bas) > 0L) {
    ag_norm <- norm_key(active_groups)
    man_names <- names(lm3_bas)[norm_key(names(lm3_bas)) %in% ag_norm]
    if (length(man_names) == 0L) man_names <- names(lm3_bas)
    if (nrow(ect_sub) > 0L && length(man_names) > 1L) {
      med_e1 <- tapply(ect_sub$ect1, norm_key(ect_sub$plot_group_03b), stats::median, na.rm = TRUE)
      mk_n <- norm_key(man_names)
      man_names <- man_names[order(ifelse(mk_n %in% names(med_e1), as.numeric(med_e1[mk_n]), 0.0))]
    }
    pal_norm <- stats::setNames(as.character(pal_map), norm_key(names(pal_map)))
    shp_norm <- stats::setNames(as.integer(shp_map), norm_key(names(shp_map)))
    for (m_tx in man_names) {
      mk <- norm_key(m_tx)
      m_short <- abbreviate_icn_taxon(m_tx, abbreviate_genus = TRUE)
      t_expr <- if (exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("", m_short, "", bold_all = FALSE) else m_short
      ac_col <- if (mk %in% names(pal_norm)) pal_norm[[mk]] else NULL
      ac_shp <- if (mk %in% names(shp_norm)) shp_norm[[mk]] else NULL
      tl <- .build_ect_medoid_tile_03b(lm3_bas[[m_tx]]$image_path, t_expr, accent_col = ac_col, accent_shp = ac_shp, title_sz = 7.4)
      if (!is.null(tl)) gallery_plots[[length(gallery_plots) + 1L]] <- tl
    }
  }
  if (length(gallery_plots) > 0L) {
    g_hdr <- ggplot2::ggplot() + ggplot2::theme_void() +
      ggplot2::labs(
        title = "B. Native LeafMachine3 Radial ECT Medoids",
        subtitle = "Ordered by Basal ECT PC1 (broad/cordate to narrow/dissected)"
      ) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 11.6, hjust = 0, color = "#0F172A", margin = ggplot2::margin(b = 2)),
        plot.subtitle = ggplot2::element_text(size = 9.3, hjust = 0, color = "#475569", margin = ggplot2::margin(b = 3))
      )
    n_col_g <- min(5L, max(2L, ceiling(sqrt(length(gallery_plots)))))
    return(patchwork::wrap_plots(g_hdr, patchwork::wrap_plots(gallery_plots, ncol = n_col_g), .build_ect_colorbar_strip_03b(), ncol = 1L, heights = c(0.13, 1.0, 0.18)))
  }
  ect_sub$dis_num <- if ("dissection_index" %in% names(ect_sub)) suppressWarnings(as.numeric(ect_sub$dissection_index)) else (1.0 - suppressWarnings(as.numeric(ect_sub$solidity)))
  d_sub <- ect_sub[is.finite(ect_sub$ect1) & is.finite(ect_sub$dis_num), , drop = FALSE]
  ad_d <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), d_sub, "dis_num", "ect1", "plot_group_03b", pal_map, shp_map, active_groups, repel_centroids = FALSE)
  ad_d$plot + .theme_open_03b(base_size = 11.0) + ggplot2::theme(legend.position = "none") +
    ggplot2::labs(title = "B. Topological ECT PC1 vs. Foliar Dissection Index", x = "Perimeter Dissection Ratio", y = "Basal ECT PC1")
}

render_step03b_ect_variation_png <- function(
  efa_df, specimen_df, bas_spec_df, bas_efa_df, fdir = "outputs/figures"
) {
  spec_df <- bas_spec_df
  grp_info <- .resolve_03b_groups_and_styles(spec_df)
  spec_df$plot_group_03b <- grp_info$group_vec
  active_groups <- grp_info$active
  pal_map <- grp_info$pal
  shp_map <- grp_info$shp
  is_sp_grp <- !isTRUE(grp_info$is_focal) || identical(grp_info$leg_title, "Focal Taxon")

  spec_df$ect1 <- if ("ECT_PC1" %in% names(spec_df)) suppressWarnings(as.numeric(spec_df$ECT_PC1)) else spec_df$pc1_num
  spec_df$ect2 <- if ("ECT_PC2" %in% names(spec_df)) suppressWarnings(as.numeric(spec_df$ECT_PC2)) else spec_df$pc2_num
  ect_all <- spec_df[is.finite(spec_df$ect1) & is.finite(spec_df$ect2), , drop = FALSE]
  ect_sub <- ect_all[ect_all$plot_group_03b %in% active_groups, , drop = FALSE]
  if (nrow(ect_sub) == 0L) ect_sub <- ect_all
  cnt_map <- table(ect_sub$plot_group_03b)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups
  lbl_exprs <- if (is_sp_grp) format_icn_label_vec(active_present, abbreviate_genus = (length(active_present) > 5L), counts_map = cnt_map) else {
    stats::setNames(vapply(active_present, function(g) sprintf("%s (n=%d)", gsub("_", " ", g), as.integer(cnt_map[[g]])), character(1)), active_present)
  }

  ect_vexp <- suppressWarnings(as.numeric(if (!is.null(attr(specimen_df, "ect_basal_var_exp"))) attr(specimen_df, "ect_basal_var_exp") else attr(bas_efa_df, "ect_basal_var_exp")))
  x_ect_lbl <- if (length(ect_vexp) >= 1L && is.finite(ect_vexp[1L])) sprintf("Basal Topological ECT PC1 (%.1f%%)", ect_vexp[1L]) else "Basal Topological ECT PC1"
  y_ect_lbl <- if (length(ect_vexp) >= 2L && is.finite(ect_vexp[2L])) sprintf("Basal Topological ECT PC2 (%.1f%%)", ect_vexp[2L]) else "Basal Topological ECT PC2"

  p03b_base <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.5)
  ad_ect <- add_adaptive_2d_layer_gg(
    p03b_base, ect_sub, "ect1", "ect2", "plot_group_03b", pal_map[active_present], shp_map[active_present],
    lbl_exprs, contour_level = 0.50, pad_frac = 0.12, overlay_types = TRUE, repel_centroids = FALSE
  )
  p_ord_core <- .add_clean_repel_labels_03b(ad_ect$plot, ad_ect$centroids, pal_map[active_present], is_species = is_sp_grp)
  sub_a <- if (isTRUE(ad_ect$is_high_n)) {
    sprintf("n = %s OTUs | 32 \u00d7 360\u00b0 thresholds | 50%% core contours + Types", format(nrow(ect_sub), big.mark = ","))
  } else sprintf("n = %s OTUs | 32 \u00d7 360\u00b0 thresholds | Hollow markers + 85%% ellipses", format(nrow(ect_sub), big.mark = ","))
  p03b_ord <- p_ord_core + .theme_open_03b(base_size = 11.0) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(2, 6, 8, 4)) +
    ggplot2::labs(title = "A. Topological Euler Characteristic Transform (ECT) Space", subtitle = sub_a, x = x_ect_lbl, y = y_ect_lbl)

  p03b_gal <- .build_ect_gallery_panel_03b(
    ect_sub, active_present, pal_map[active_present], shp_map[active_present], fdir,
    is_focal = isTRUE(grp_info$is_focal), focal_sp = grp_info$focal_sp
  )

  # Panel C: Foliar Lobe & Sinus Complexity
  lobe_col <- if ("ect_lobe_complexity" %in% names(ect_sub) && any(is.finite(suppressWarnings(as.numeric(ect_sub$ect_lobe_complexity))))) "ect_lobe_complexity" else if ("dissection_index" %in% names(ect_sub)) "dissection_index" else "solidity"
  p03b_lobe <- build_clean_1d_interval_gg(
    ect_sub, val_col = lobe_col, group_col = "plot_group_03b", pal_map = pal_map[active_present], shp_map = shp_map[active_present],
    title = "C. Foliar Lobe & Sinus Complexity", subtitle = "Median, IQR (thick bar) & 10th to 90th percentile",
    x_lbl = if (lobe_col == "ect_lobe_complexity") "Topological ECT Lobe Complexity" else "Lamina Dissection Index",
    sort_by_median = TRUE, show_kw_p = TRUE
  ) + .theme_open_03b(base_size = 10.8) + ggplot2::theme(legend.position = "none")

  # Panel D: Within-Rosette Foliar Shape Dispersion (strictly multi-leaf basal rosettes)
  disp_col <- if ("within_rosette_efa_dispersion" %in% names(ect_sub) && any(is.finite(suppressWarnings(as.numeric(ect_sub$within_rosette_efa_dispersion))))) {
    "within_rosette_efa_dispersion"
  } else if ("foliar_variance" %in% names(ect_sub) && any(is.finite(suppressWarnings(as.numeric(ect_sub$foliar_variance))))) {
    "foliar_variance"
  } else if ("basal_vs_cauline_solidity_delta" %in% names(ect_sub)) "basal_vs_cauline_solidity_delta" else ""
  p03b_disp <- if (nzchar(disp_col)) {
    disp_df <- ect_sub
    d_sub_txt <- "Intraplant morphological spread (basal-to-cauline norms on fig03c)"
    if (disp_col %in% c("within_rosette_efa_dispersion", "foliar_variance")) {
      dv <- suppressWarnings(as.numeric(disp_df[[disp_col]]))
      blc_v <- if ("basal_leaf_count" %in% names(disp_df)) suppressWarnings(as.integer(disp_df$basal_leaf_count)) else if ("leaf_count" %in% names(disp_df)) suppressWarnings(as.integer(disp_df$leaf_count)) else rep(NA_integer_, nrow(disp_df))
      keep_d <- is.finite(dv) & (dv > 0) & (is.na(blc_v) | blc_v >= 2L)
      if (sum(keep_d) >= 5L) {
        n_excl <- sum(is.finite(dv) & !keep_d)
        disp_df <- disp_df[keep_d, , drop = FALSE]
        d_sub_txt <- sprintf("\u22652 basal EFA leaves (%s 1-leaf excl.)", format(n_excl, big.mark = ","))
      }
    }
    build_clean_1d_interval_gg(
      disp_df, val_col = disp_col, group_col = "plot_group_03b", pal_map = pal_map[active_present], shp_map = shp_map[active_present],
      title = "D. Within-Rosette Foliar Shape Dispersion", subtitle = d_sub_txt,
      x_lbl = if (disp_col == "within_rosette_efa_dispersion") "Within-Rosette EFA Dispersion" else humanize_trait_or_axis_label_r(disp_col),
      sort_by_median = TRUE, show_kw_p = TRUE
    ) + .theme_open_03b(base_size = 10.8) + ggplot2::theme(legend.position = "none")
  } else {
    empty_packera_panel_gg("D. Within-Rosette Dispersion", "Single-leaf rosette cohort\n(dispersion N/A)")
  }

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_03b <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = grp_info$leg_title, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L))
  } else NULL
  ord_key_03b <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(ect_sub, is_high_n = ad_ect$is_high_n) else NULL
  mid_leg_03b <- if (!is.null(leg_03b) && !is.null(ord_key_03b)) (leg_03b / ord_key_03b) + patchwork::plot_layout(heights = c(max(0.95, 0.36 * n_leg_rows), 0.34)) else if (!is.null(leg_03b)) leg_03b else ord_key_03b
  leg_h_03b <- 0.28 + 0.088 * n_leg_rows
  dyn_h_03b <- max(11.6, 8.2 + 0.28 * length(active_present) + 0.25 * max(0L, n_leg_rows - 3L))
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, ": Topological Euler Characteristic Transform (ECT) & Within-Rosette Variation", bold_all = TRUE)
  } else "Topological Euler Characteristic Transform (ECT) & Within-Rosette Variation"

  p03b_ord_u <- if (exists("free", envir = asNamespace("patchwork"), mode = "function")) patchwork::free(p03b_ord, type = "panel", side = "l") else p03b_ord
  plate_03b <- (if (!is.null(mid_leg_03b)) {
    ((p03b_ord_u | p03b_gal) / mid_leg_03b / (p03b_lobe | p03b_disp)) + patchwork::plot_layout(heights = c(1.06, leg_h_03b, 1.0))
  } else {
    ((p03b_ord_u | p03b_gal) / (p03b_lobe | p03b_disp))
  }) + patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  save_packera_png_300(plate_03b, file.path(fdir, "fig03b_topological_ect_and_heteroblasty.png"), width = 14.2, height = dyn_h_03b)
}
