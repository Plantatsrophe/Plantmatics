if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step03c_ontogeny_figures.R
# Step 03 Plate 03C (`fig03c_ontogenetic_heteroblasty_norms.png`):
#   Continuous shoot-coordinate (s_dev: 0 = basal rosette to 1 = apical cauline)
#   ontogenetic reaction norms, petiole/clasping architectural shifts, and
#   heteroblasty magnitude intervals. Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.compute_s_dev_safe_03c <- function(df) {
  if (exists("resolve_continuous_shoot_index_r", mode = "function")) {
    return(resolve_continuous_shoot_index_r(df))
  }
  n <- nrow(df)
  lz <- if ("leaf_zone" %in% names(df)) tolower(trimws(as.character(df$leaf_zone))) else rep("basal", n)
  zc <- if ("leaf_zone_confidence" %in% names(df)) suppressWarnings(as.numeric(df$leaf_zone_confidence)) else rep(0.85, n)
  zc[!is.finite(zc)] <- 0.85
  p_bas <- ifelse(lz == "cauline", 1.0 - pmin(0.98, pmax(0.50, zc)), pmin(0.98, pmax(0.50, zc)))
  pmin(0.98, pmax(0.02, 1.0 - p_bas))
}

.build_binned_reaction_norm_df <- function(df, y_col, grp_col, s_col = "s_dev", n_bins = 7L, top_groups = NULL, stat_mode = "median") {
  y <- suppressWarnings(as.numeric(df[[y_col]]))
  s <- suppressWarnings(as.numeric(df[[s_col]]))
  g <- as.character(df[[grp_col]])
  ok <- is.finite(y) & is.finite(s) & !is.na(g) & nzchar(g)
  if (!is.null(top_groups)) ok <- ok & (g %in% top_groups)
  if (sum(ok) < 6L) return(data.frame())
  d <- data.frame(group = g[ok], s = pmin(1.0, pmax(0.0, s[ok])), y = y[ok], stringsAsFactors = FALSE)
  non_neg <- min(d$y, na.rm = TRUE) >= -1e-9
  brks <- seq(0.0, 1.0, length.out = as.integer(n_bins) + 1L)
  mids <- 0.5 * (brks[-1L] + brks[-length(brks)])
  d$sbin <- cut(d$s, breaks = brks, include.lowest = TRUE, labels = FALSE)
  rows <- list()
  for (gn in unique(d$group)) {
    dg <- d[d$group == gn, , drop = FALSE]
    if (nrow(dg) < 4L) next
    for (b in sort(unique(stats::na.omit(dg$sbin)))) {
      vals <- dg$y[dg$sbin == b]
      if (length(vals) < 2L) next
      if (identical(stat_mode, "mean_se")) {
        cen_v <- mean(vals, na.rm = TRUE)
        se_v <- stats::sd(vals, na.rm = TRUE) / sqrt(length(vals))
        lo_v <- if (non_neg) max(0.0, cen_v - se_v) else (cen_v - se_v)
        hi_v <- cen_v + se_v
      } else {
        cen_v <- stats::median(vals)
        qv <- as.numeric(stats::quantile(vals, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE))
        lo_v <- qv[1L]; hi_v <- qv[2L]
      }
      rows[[length(rows) + 1L]] <- data.frame(
        group = gn, s_mid = mids[b], n = length(vals),
        y_med = cen_v, y_lo = lo_v, y_hi = hi_v,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) return(data.frame())
  out <- do.call(rbind, rows)
  g_cnt <- table(out$group)
  out[out$group %in% names(g_cnt)[g_cnt >= 2L], , drop = FALSE]
}

.build_reaction_curve_panel_03c <- function(leaf_df, y_col, grp_col, pal_map, top_groups, title, subtitle, y_lbl, show_end_labels = TRUE, stat_mode = "median") {
  rn_df <- .build_binned_reaction_norm_df(leaf_df, y_col, grp_col, top_groups = top_groups, stat_mode = stat_mode)
  if (nrow(rn_df) == 0L) {
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient basal-to-cauline leaf span\nfor continuous shoot curves", color = "#6B7280", size = 3.6) +
      theme_packera_pub(base_size = 11.2) + ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL))
  }
  end_pts <- do.call(rbind, lapply(split(rn_df, rn_df$group), function(dd) dd[which.max(dd$s_mid), , drop = FALSE]))
  end_pts$lbl <- if (any(grepl("^Packera[[:space:]]", end_pts$group)) && exists("abbreviate_icn_taxon", mode = "function")) {
    abbreviate_icn_taxon(end_pts$group, abbreviate_genus = TRUE)
  } else gsub("_", " ", end_pts$group)

  p <- ggplot2::ggplot(rn_df, ggplot2::aes(x = .data$s_mid, y = .data$y_med, color = .data$group, fill = .data$group, group = .data$group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$y_lo, ymax = .data$y_hi), alpha = 0.12, color = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 1.0, alpha = 0.94) +
    ggplot2::geom_point(shape = 21L, fill = "white", size = 2.2, stroke = 1.0) +
    ggplot2::scale_color_manual(values = pal_map, guide = "none") +
    ggplot2::scale_fill_manual(values = pal_map, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0.0, if (isTRUE(show_end_labels)) 1.18 else 1.04), breaks = c(0.0, 0.25, 0.50, 0.75, 1.0), labels = c("0.0\n(Basal)", "0.25", "0.50", "0.75", "1.0\n(Apical)")) +
    theme_packera_pub(base_size = 11.2) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Continuous Shoot Coordinate (s_dev: Basal Rosette \u2192 Apical Cauline)", y = y_lbl)
  if (isTRUE(show_end_labels) && nrow(end_pts) >= 1L && exists("add_centroid_repel_labels_gg", mode = "function")) {
    p <- add_centroid_repel_labels_gg(p, end_pts, "s_mid", "y_med", "lbl", color_col = "group", size = 3.0)
  }
  p
}

render_step03c_ontogeny_norms_png <- function(
  efa_df,
  specimen_df,
  figures_dir = "outputs/figures",
  output_path = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  out_png <- if (!is.null(output_path) && nzchar(output_path)) output_path else file.path(figures_dir, "fig03c_ontogenetic_heteroblasty_norms.png")
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)

  spec_df <- as.data.frame(if (!is.null(specimen_df) && nrow(specimen_df) > 0L) specimen_df else efa_df, stringsAsFactors = FALSE)
  leaf_df <- as.data.frame(if (!is.null(efa_df) && nrow(efa_df) > 0L) efa_df else spec_df, stringsAsFactors = FALSE)
  if (nrow(spec_df) == 0L) return(invisible(""))

  grp_info <- resolve_adaptive_group_col_r(spec_df)
  spec_df$plot_group <- grp_info$values
  active_groups <- sort(unique(spec_df$plot_group[!is.na(spec_df$plot_group) & nzchar(spec_df$plot_group) & spec_df$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- unique(spec_df$plot_group)
  spec_df <- spec_df[spec_df$plot_group %in% active_groups, , drop = FALSE]

  if (isTRUE(grp_info$is_focal) && "catalogNumber" %in% names(leaf_df) && "catalogNumber" %in% names(spec_df)) {
    g_lkp <- stats::setNames(spec_df$plot_group, as.character(spec_df$catalogNumber))
    mapped_g <- unname(g_lkp[as.character(leaf_df$catalogNumber)])
    leaf_df$plot_group <- ifelse(!is.na(mapped_g) & nzchar(mapped_g), mapped_g, resolve_plot_group_labels(leaf_df))
  } else {
    leaf_df$plot_group <- resolve_plot_group_labels(leaf_df)
  }
  leaf_df <- leaf_df[leaf_df$plot_group %in% active_groups, , drop = FALSE]
  if ("is_contour_outlier" %in% names(leaf_df)) {
    ol_c <- !is.na(leaf_df$is_contour_outlier) & as.logical(leaf_df$is_contour_outlier)
    tl_c <- if ("is_type_specimen" %in% names(leaf_df)) (!is.na(leaf_df$is_type_specimen) & as.logical(leaf_df$is_type_specimen)) else rep(FALSE, nrow(leaf_df))
    keep_c <- (!ol_c) | tl_c
    if (sum(keep_c) >= 6L) leaf_df <- leaf_df[keep_c, , drop = FALSE]
  }
  leaf_df$s_dev <- .compute_s_dev_safe_03c(leaf_df)

  pal_map <- get_combinatorial_palette_r(active_groups)
  shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  g_tab <- sort(table(leaf_df$plot_group), decreasing = TRUE)
  top_curve_groups <- names(utils::head(g_tab, 8L))

  # Panel A: Shoot Ontogeny Reaction Norms (EFA PC1 & Solidity across s_dev)
  p_a1 <- .build_reaction_curve_panel_03c(
    leaf_df, if ("PC1" %in% names(leaf_df)) "PC1" else "aspect_ratio", "plot_group", pal_map, top_curve_groups,
    title = "A1. EFA Shape Trajectory Along Shoot (PC1 vs. s_dev)",
    subtitle = sprintf("Binned median + IQR ribbon across top %d groups (outlier-screened)", length(top_curve_groups)),
    y_lbl = if ("PC1" %in% names(leaf_df)) "Symmetric EFA PC1" else "Aspect Ratio"
  )
  p_a2 <- .build_reaction_curve_panel_03c(
    leaf_df, if ("solidity" %in% names(leaf_df)) "solidity" else "dissection_index", "plot_group", pal_map, top_curve_groups,
    title = "A2. Foliar Dissection Shift Along Shoot (Solidity vs. s_dev)",
    subtitle = "Drop toward apical cauline leaves captures pinnatifid heteroblasty",
    y_lbl = if ("solidity" %in% names(leaf_df)) "Blade Solidity (Area / Convex Hull)" else "Dissection Index"
  )

  # Panel B: Non-circular blade-base / clasping architectural shift across s_dev (mean +/- SE handles zero-inflated clasping)
  b_col <- if ("auriculate_clasping_score" %in% names(leaf_df) && sum(is.finite(suppressWarnings(as.numeric(leaf_df$auriculate_clasping_score)))) >= 10L) {
    "auriculate_clasping_score"
  } else if ("basal_cordate_index" %in% names(leaf_df) && sum(is.finite(suppressWarnings(as.numeric(leaf_df$basal_cordate_index)))) >= 10L) {
    "basal_cordate_index"
  } else "aspect_ratio"
  b_vals_ok <- suppressWarnings(as.numeric(leaf_df[[b_col]])); b_vals_ok <- b_vals_ok[is.finite(b_vals_ok)]
  b_inc_tag <- if (b_col == "auriculate_clasping_score" && length(b_vals_ok) > 0L) sprintf(" (mean \u00b1 1 SE; %.1f%% leaves clasping > 0.05)", 100.0 * mean(b_vals_ok > 0.05)) else " (mean \u00b1 1 SE along basal-to-cauline gradient)"
  b_ylbl <- if (b_col == "auriculate_clasping_score") "Mean Auriculate Stem-Clasping Score" else if (b_col == "basal_cordate_index") "Mean Basal Cordate Sinus Index" else "Mean Blade Aspect Ratio (L / W)"
  p_b1 <- .build_reaction_curve_panel_03c(
    leaf_df, b_col, "plot_group", pal_map, top_curve_groups,
    title = "B. Blade-Base & Stem-Clasping Shift Across s_dev",
    subtitle = paste0("Lamina-base architecture across shoot position", b_inc_tag),
    y_lbl = b_ylbl, show_end_labels = TRUE, stat_mode = "mean_se"
  )

  # Panel C: Heteroblasty Magnitude & Reaction-Norm Slope Intervals (all groups)
  het_cands <- intersect(c("heteroblasty_ect_distance", "ontogeny_efa_slope_pc1", "ontogeny_solidity_slope", "heteroblasty_efa_distance", "ontogeny_blup_r2"), names(spec_df))
  het_cands <- het_cands[vapply(het_cands, function(cc) sum(is.finite(suppressWarnings(as.numeric(spec_df[[cc]])))) >= 3L, logical(1))]
  het_use <- utils::head(het_cands, 2L)
  het_lbl_map <- c(
    heteroblasty_ect_distance = "Basal-to-Cauline ECT Distance",
    heteroblasty_efa_distance = "Basal-to-Cauline EFA Distance",
    ontogeny_efa_slope_pc1 = "BLUP Ontogeny Slope (PC1)",
    ontogeny_solidity_slope = "BLUP Solidity Slope",
    ontogeny_blup_r2 = "Reaction-Norm BLUP R\u00b2"
  )
  p_c <- if (length(het_use) > 0L) {
    build_clean_multifacet_1d_intervals_gg(
      spec_df, var_cols = het_use, var_labels = unname(het_lbl_map[het_use]),
      group_col = "plot_group", pal_map = pal_map, shp_map = shp_map,
      title = "C. Species Heteroblasty Magnitude & Ontogenetic Slopes",
      subtitle = "Median, IQR (thick bar) & 10th to 90th percentile interval per group",
      x_lbl = "Heteroblasty / Reaction-Norm Metric", ncol = length(het_use)
    )
  } else {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Heteroblasty reaction-norm columns\nnot populated in cohort", color = "#6B7280", size = 3.6) +
      theme_packera_pub(base_size = 11.2) + ggplot2::labs(title = "C. Heteroblasty Magnitude Summary", x = NULL, y = NULL)
  }

  leg_ttl_03c <- if (length(active_groups) > length(top_curve_groups)) {
    sprintf("Taxon / Group (All %d Groups in C; Top %d High-Coverage Curves in A1, A2 & B)", length(active_groups), length(top_curve_groups))
  } else "Taxon / Group (Shared Across Panels A1, A2, B & C)"
  shared_leg_03c <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_groups, pal_map, counts_map = table(spec_df$plot_group), title = leg_ttl_03c, direction = "horizontal")
  } else NULL
  dyn_h <- max(11.4, 7.4 + 0.26 * length(active_groups))
  plate_03c <- if (!is.null(shared_leg_03c)) {
    ((p_a1 | p_a2) / shared_leg_03c / (p_b1 | p_c)) + patchwork::plot_layout(heights = c(1.0, 0.32, 1.05))
  } else ((p_a1 | p_a2) / (p_b1 | p_c))
  plate_03c <- plate_03c +
    patchwork::plot_annotation(
      title = if (isTRUE(grp_info$is_focal)) sprintf("Step 03: Intraspecific Ontogenetic Heteroblasty Reaction Norms (%s)", grp_info$mode_label)
      else "Step 03: Shoot Ontogenetic Heteroblasty & Empirical Bayes BLUP Reaction Norms",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))
    )
  save_packera_png_300(plate_03c, out_png, width = 14.2, height = dyn_h)
}
