if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step03c_ontogeny_figures.R
# Step 03 Plate 03C (`fig03c_ontogenetic_heteroblasty_norms.png`):
# Continuous shoot-coordinate (s_dev: 0 = basal rosette to 1 = apical cauline)
# ontogenetic reaction norms, stem-clasping shifts, and heteroblasty intervals.
# Fixed CVD-safe monograph palette + hollow shapes; clean focal EPA ecoregions;
# pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_03c <- function(base_size = 10.8) {
  theme_packera_pub(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
      panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "#F8FAFC", color = NA),
      strip.text = ggplot2::element_text(size = base_size - 1.3, face = "bold", color = "#0F172A", lineheight = 0.96, margin = ggplot2::margin(3, 3, 3, 3, unit = "pt")),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.6, color = "#0F172A", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = base_size - 1.7, color = "#475569", margin = ggplot2::margin(b = 5))
    )
}

.compute_s_dev_safe_03c <- function(df) {
  if (exists("resolve_continuous_shoot_index_r", mode = "function")) return(resolve_continuous_shoot_index_r(df))
  n <- nrow(df)
  lz <- if ("leaf_zone" %in% names(df)) tolower(trimws(as.character(df$leaf_zone))) else rep("basal", n)
  zc <- if ("leaf_zone_confidence" %in% names(df)) suppressWarnings(as.numeric(df$leaf_zone_confidence)) else rep(0.85, n)
  zc[!is.finite(zc)] <- 0.85
  p_bas <- ifelse(lz == "cauline", 1.0 - pmin(0.98, pmax(0.50, zc)), pmin(0.98, pmax(0.50, zc)))
  pmin(0.98, pmax(0.02, 1.0 - p_bas))
}

.resolve_03c_groups_and_styles <- function(spec_df) {
  if (exists(".resolve_03a_groups_and_styles", mode = "function")) return(.resolve_03a_groups_and_styles(spec_df))
  sp_raw <- resolve_plot_group_labels(spec_df)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
  shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
  list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = (length(sp_u) <= 1L), focal_sp = if (length(sp_u) == 1L) sp_u[1L] else "", leg_title = "Taxon (Fixed Monograph Key)")
}

.select_top_curve_groups_03c <- function(leaf_df, grp_col, active_groups, max_k = 8L, n_bins = 6L) {
  if (length(active_groups) <= max_k) return(active_groups)
  s <- suppressWarnings(as.numeric(leaf_df$s_dev))
  g <- as.character(leaf_df[[grp_col]])
  ok <- is.finite(s) & !is.na(g) & (g %in% active_groups)
  if (sum(ok) < 6L) return(utils::head(active_groups, max_k))
  brks <- seq(0.0, 1.0, length.out = as.integer(n_bins) + 1L)
  sb <- cut(pmin(1.0, pmax(0.0, s[ok])), breaks = brks, include.lowest = TRUE, labels = FALSE)
  gv <- g[ok]
  min_b <- if (sum(ok) >= 500L) 5L else 3L
  stats_df <- do.call(rbind, lapply(active_groups, function(gn) {
    idx <- which(gv == gn)
    if (length(idx) == 0L) return(data.frame(grp = gn, n_bins_ok = 0L, n_tot = 0L, stringsAsFactors = FALSE))
    bt <- table(sb[idx])
    data.frame(grp = gn, n_bins_ok = sum(bt >= min_b), n_tot = length(idx), stringsAsFactors = FALSE)
  }))
  stats_df <- stats_df[order(-stats_df$n_bins_ok, -stats_df$n_tot), , drop = FALSE]
  picked <- utils::head(stats_df$grp[stats_df$n_tot > 0L], max_k)
  dom_g <- stats_df$grp[which.max(stats_df$n_tot)]
  if (nzchar(dom_g) && !(dom_g %in% picked) && length(picked) >= 1L) picked[length(picked)] <- dom_g
  picked
}

.build_binned_reaction_norm_df <- function(df, y_col, grp_col, s_col = "s_dev", n_bins = 6L, top_groups = NULL, stat_mode = "median") {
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
  min_n_pref <- if (nrow(d) >= 500L) 5L else 3L
  rows <- list()
  for (gn in unique(d$group)) {
    dg <- d[d$group == gn, , drop = FALSE]
    if (nrow(dg) < 4L) next
    bt <- table(dg$sbin)
    min_use <- if (sum(bt >= min_n_pref) >= 2L) min_n_pref else if (sum(bt >= 3L) >= 2L) 3L else 2L
    for (b in sort(unique(stats::na.omit(dg$sbin)))) {
      vals <- dg$y[dg$sbin == b]
      if (length(vals) < min_use) next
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
      rows[[length(rows) + 1L]] <- data.frame(group = gn, s_mid = mids[b], n = length(vals), y_med = cen_v, y_lo = lo_v, y_hi = hi_v, stringsAsFactors = FALSE)
    }
  }
  if (length(rows) == 0L) return(data.frame())
  out <- do.call(rbind, rows)
  g_cnt <- table(out$group)
  out[out$group %in% names(g_cnt)[g_cnt >= 2L], , drop = FALSE]
}

.build_reaction_curve_panel_03c <- function(leaf_df, y_col, grp_col, pal_map, shp_map, top_groups, title, subtitle, y_lbl, is_species = TRUE, stat_mode = "median") {
  rn_df <- .build_binned_reaction_norm_df(leaf_df, y_col, grp_col, top_groups = top_groups, stat_mode = stat_mode)
  if (nrow(rn_df) == 0L) {
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient basal-to-cauline leaf span\nfor continuous shoot curves", color = "#64748B", size = 3.5) +
      .theme_open_03c(base_size = 10.8) + ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL))
  }
  end_pts <- do.call(rbind, lapply(split(rn_df, rn_df$group), function(dd) dd[which.max(dd$s_mid), , drop = FALSE]))
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  raw_lbl <- if (isTRUE(is_species) && exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(end_pts$group, abbreviate_genus = TRUE) else gsub("_", " ", end_pts$group)
  end_pts$rlbl <- if (use_pm) format_icn_repel_plotmath_vec(raw_lbl, bold_all = FALSE) else raw_lbl
  end_pts$rcol <- as.character(pal_map[end_pts$group])
  end_pts$rcol[is.na(end_pts$rcol)] <- "#475569"
  x_lim_hi <- if (isTRUE(is_species)) 1.24 else 1.46
  x_lbl_lo <- min(0.97, max(end_pts$s_mid, na.rm = TRUE) + 0.04)

  sub_eff <- if (grepl("%d", subtitle, fixed = TRUE)) sprintf(subtitle, length(unique(rn_df$group))) else subtitle
  p <- ggplot2::ggplot(rn_df, ggplot2::aes(x = .data$s_mid, y = .data$y_med, color = .data$group, fill = .data$group, group = .data$group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$y_lo, ymax = .data$y_hi), alpha = 0.08, color = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.95, alpha = 0.94) +
    ggplot2::geom_point(shape = 21L, fill = "white", color = "white", size = 2.65, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$group), size = 2.25, stroke = 1.0, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = pal_map, guide = "none") +
    ggplot2::scale_fill_manual(values = pal_map, guide = "none") +
    ggplot2::scale_shape_manual(values = shp_map, guide = "none") +
    ggplot2::scale_x_continuous(
      limits = c(0.0, x_lim_hi), breaks = c(0.0, 0.25, 0.50, 0.75, 1.0),
      labels = c("0.0\n(Basal)", "0.25", "0.50", "0.75", "1.0\n(Apical)"),
      expand = ggplot2::expansion(mult = c(0.03, 0.02))
    ) +
    .theme_open_03c(base_size = 10.8) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 6, 6, 4)) +
    ggplot2::labs(title = title, subtitle = sub_eff, x = "Continuous Shoot Coordinate (s_dev: 0 = Basal Rosette, 1 = Apical Cauline)", y = y_lbl)
  if (nrow(end_pts) >= 1L && requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_label_repel(
      data = end_pts, mapping = ggplot2::aes(x = .data$s_mid, y = .data$y_med, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.92),
      segment.color = end_pts$rcol, segment.size = 0.45, size = 2.95, parse = use_pm,
      label.size = 0.26, label.padding = grid::unit(0.14, "lines"),
      xlim = c(x_lbl_lo, x_lim_hi), direction = "y", hjust = 0, box.padding = 0.22,
      point.padding = 0.18, force = 1.8, max.overlaps = Inf, min.segment.length = 0.05,
      seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    )
  }
  p
}

render_step03c_ontogeny_norms_png <- function(efa_df, specimen_df, figures_dir = "outputs/figures", output_path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  out_png <- if (!is.null(output_path) && nzchar(output_path)) output_path else file.path(figures_dir, "fig03c_ontogenetic_heteroblasty_norms.png")
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)

  spec_df <- as.data.frame(if (!is.null(specimen_df) && nrow(specimen_df) > 0L) specimen_df else efa_df, stringsAsFactors = FALSE)
  leaf_df <- as.data.frame(if (!is.null(efa_df) && nrow(efa_df) > 0L) efa_df else spec_df, stringsAsFactors = FALSE)
  if (nrow(spec_df) == 0L) return(invisible(""))

  grp_info <- .resolve_03c_groups_and_styles(spec_df)
  spec_df$plot_group_03c <- grp_info$group_vec
  active_groups <- grp_info$active
  pal_map <- grp_info$pal
  shp_map <- grp_info$shp
  is_sp_grp <- !isTRUE(grp_info$is_focal) || identical(grp_info$leg_title, "Focal Taxon")

  spec_sub <- spec_df[spec_df$plot_group_03c %in% active_groups, , drop = FALSE]
  if (nrow(spec_sub) == 0L) spec_sub <- spec_df
  if (isTRUE(grp_info$is_focal) && !is_sp_grp && "catalogNumber" %in% names(leaf_df) && "catalogNumber" %in% names(spec_sub)) {
    g_lkp <- stats::setNames(spec_sub$plot_group_03c, as.character(spec_sub$catalogNumber))
    mapped_g <- unname(g_lkp[as.character(leaf_df$catalogNumber)])
    leaf_df$plot_group_03c <- ifelse(!is.na(mapped_g) & nzchar(mapped_g), mapped_g, "")
  } else {
    leaf_df$plot_group_03c <- resolve_plot_group_labels(leaf_df)
  }
  leaf_df <- leaf_df[leaf_df$plot_group_03c %in% active_groups, , drop = FALSE]
  if ("is_contour_outlier" %in% names(leaf_df)) {
    ol_c <- !is.na(leaf_df$is_contour_outlier) & as.logical(leaf_df$is_contour_outlier)
    tl_c <- if ("is_type_specimen" %in% names(leaf_df)) (!is.na(leaf_df$is_type_specimen) & as.logical(leaf_df$is_type_specimen)) else rep(FALSE, nrow(leaf_df))
    keep_c <- (!ol_c) | tl_c
    if (sum(keep_c) >= 6L) leaf_df <- leaf_df[keep_c, , drop = FALSE]
  }
  leaf_df$s_dev <- .compute_s_dev_safe_03c(leaf_df)

  cnt_map <- table(spec_sub$plot_group_03c)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups
  top_curve_groups <- .select_top_curve_groups_03c(leaf_df, "plot_group_03c", active_present, max_k = 8L, n_bins = 6L)

  p_a1 <- .build_reaction_curve_panel_03c(
    leaf_df, if ("PC1" %in% names(leaf_df)) "PC1" else "aspect_ratio", "plot_group_03c",
    pal_map[active_present], shp_map[active_present], top_curve_groups,
    title = "A1. EFA Shape Trajectory Along Shoot (PC1 vs. s_dev)",
    subtitle = "Binned median + IQR ribbon across %d multi-bin groups",
    y_lbl = if ("PC1" %in% names(leaf_df)) "Symmetric EFA PC1" else "Aspect Ratio", is_species = is_sp_grp
  )
  p_a2 <- .build_reaction_curve_panel_03c(
    leaf_df, if ("solidity" %in% names(leaf_df)) "solidity" else "dissection_index", "plot_group_03c",
    pal_map[active_present], shp_map[active_present], top_curve_groups,
    title = "A2. Foliar Dissection Shift Along Shoot (Solidity vs. s_dev)",
    subtitle = "Drop toward apical cauline leaves captures pinnatifid heteroblasty",
    y_lbl = if ("solidity" %in% names(leaf_df)) "Blade Solidity (Area / Convex Hull)" else "Dissection Index", is_species = is_sp_grp
  )

  b_col <- if ("auriculate_clasping_score" %in% names(leaf_df) && sum(is.finite(suppressWarnings(as.numeric(leaf_df$auriculate_clasping_score)))) >= 10L) {
    "auriculate_clasping_score"
  } else if ("basal_cordate_index" %in% names(leaf_df) && sum(is.finite(suppressWarnings(as.numeric(leaf_df$basal_cordate_index)))) >= 10L) {
    "basal_cordate_index"
  } else "aspect_ratio"
  b_vals_ok <- suppressWarnings(as.numeric(leaf_df[[b_col]])); b_vals_ok <- b_vals_ok[is.finite(b_vals_ok)]
  b_inc_tag <- if (b_col == "auriculate_clasping_score" && length(b_vals_ok) > 0L) sprintf(" (mean \u00b1 1 SE; %.1f%% clasping > 0.05)", 100.0 * mean(b_vals_ok > 0.05)) else " (mean \u00b1 1 SE along shoot)"
  b_ylbl <- if (b_col == "auriculate_clasping_score") "Mean Auriculate Stem-Clasping Score" else if (b_col == "basal_cordate_index") "Mean Basal Cordate Sinus Index" else "Mean Blade Aspect Ratio (L / W)"
  p_b1 <- .build_reaction_curve_panel_03c(
    leaf_df, b_col, "plot_group_03c", pal_map[active_present], shp_map[active_present], top_curve_groups,
    title = "B. Blade-Base & Stem-Clasping Shift Across s_dev",
    subtitle = paste0("Lamina-base architecture", b_inc_tag),
    y_lbl = b_ylbl, is_species = is_sp_grp, stat_mode = "mean_se"
  )

  het_cands <- intersect(c("heteroblasty_ect_distance", "ontogeny_efa_slope_pc1", "ontogeny_solidity_slope", "heteroblasty_efa_distance", "ontogeny_blup_r2"), names(spec_sub))
  het_cands <- het_cands[vapply(het_cands, function(cc) sum(is.finite(suppressWarnings(as.numeric(spec_sub[[cc]])))) >= 3L, logical(1))]
  het_use <- utils::head(het_cands, 2L)
  het_lbl_map <- c(
    heteroblasty_ect_distance = "Basal-to-Cauline ECT Distance",
    heteroblasty_efa_distance = "Basal-to-Cauline EFA Distance",
    ontogeny_efa_slope_pc1 = "BLUP Ontogeny Slope (PC1)",
    ontogeny_solidity_slope = "BLUP Solidity Slope",
    ontogeny_blup_r2 = "Reaction-Norm BLUP R\u00b2"
  )
  c_ttl <- if (is_sp_grp) "C. Species Heteroblasty Magnitude & Ontogenetic Slopes" else "C. Regional Heteroblasty Magnitude & Ontogenetic Slopes"
  p_c <- if (length(het_use) > 0L) {
    build_clean_multifacet_1d_intervals_gg(
      spec_sub, var_cols = het_use, var_labels = unname(het_lbl_map[het_use]),
      group_col = "plot_group_03c", pal_map = pal_map[active_present], shp_map = shp_map[active_present],
      title = c_ttl, subtitle = "Median, IQR (thick bar) & 10th to 90th percentile interval",
      x_lbl = "Heteroblasty / Reaction-Norm Metric", ncol = length(het_use), show_kw_p = TRUE
    ) + .theme_open_03c(base_size = 10.6) + ggplot2::theme(legend.position = "none")
  } else {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Heteroblasty reaction-norm columns\nnot populated in cohort", color = "#64748B", size = 3.5) +
      .theme_open_03c(base_size = 10.8) + ggplot2::labs(title = c_ttl, x = NULL, y = NULL)
  }

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_ttl_03c <- if (length(active_present) > length(top_curve_groups)) {
    sprintf("%s (All %d in C; Top %d Full-Span Curves in A1, A2 & B)", grp_info$leg_title, length(active_present), length(top_curve_groups))
  } else grp_info$leg_title
  shared_leg_03c <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = leg_ttl_03c, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L))
  } else NULL
  leg_h <- 0.16 + 0.082 * n_leg_rows
  dyn_h <- max(11.4, 7.8 + 0.25 * length(active_present) + 0.24 * max(0L, n_leg_rows - 3L))
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, ": Shoot Ontogenetic Heteroblasty & Reaction Norms", bold_all = TRUE)
  } else "Shoot Ontogenetic Heteroblasty & Empirical Bayes BLUP Reaction Norms"

  plate_03c <- (if (!is.null(shared_leg_03c)) {
    ((p_a1 | p_a2) / shared_leg_03c / (p_b1 | p_c)) + patchwork::plot_layout(heights = c(1.0, leg_h, 1.04))
  } else ((p_a1 | p_a2) / (p_b1 | p_c))) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  save_packera_png_300(plate_03c, out_png, width = 14.4, height = dyn_h)
}
