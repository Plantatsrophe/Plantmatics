if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/pub_high_n_plot_utils.R
# Shared adaptive high-N visualization helpers (N > 400 density + 50% core
# contours + centroids; clean 1D median + IQR + 10th-90th percentile intervals;
# robust quantile clipping; adaptive genus vs. focal grouping).
# Strictly pure POSIX ERE; zero PDF output.
# ==============================================================================

PACKERA_HIGH_N_THRESHOLD <- 400L

robust_quantile_limits_r <- function(vals, probs = c(0.01, 0.99), pad_frac = 0.08) {
  v <- suppressWarnings(as.numeric(vals))
  v <- v[is.finite(v)]
  if (length(v) < 2L) return(NULL)
  qs <- as.numeric(stats::quantile(v, probs = probs, na.rm = TRUE, names = FALSE))
  if (!all(is.finite(qs))) return(NULL)
  span <- qs[2L] - qs[1L]
  if (!is.finite(span) || span <= 1e-9) {
    rng <- range(v, na.rm = TRUE)
    span <- rng[2L] - rng[1L]
    if (!is.finite(span) || span <= 1e-9) return(c(qs[1L] - 0.5, qs[1L] + 0.5))
    qs <- rng
  }
  pad <- span * pad_frac
  c(qs[1L] - pad, qs[2L] + pad)
}

safe_has_2d_cov_r <- function(x, y, min_n = 8L) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < as.integer(min_n)) return(FALSE)
  cm <- tryCatch(stats::cov(cbind(x[ok], y[ok])), error = function(e) NULL)
  if (is.null(cm) || any(!is.finite(cm))) return(FALSE)
  ev <- tryCatch(eigen(cm, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NULL)
  if (is.null(ev) || length(ev) < 2L || any(!is.finite(ev))) return(FALSE)
  min(ev) > 1e-10 && (min(ev) / max(ev, 1e-12)) > 1e-7
}

resolve_adaptive_group_col_r <- function(df, prefer_ecotype = FALSE) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(list(col = "plot_group", values = character(0), is_focal = FALSE, mode_label = "Taxon"))
  }
  sp_v <- if ("species_standardized" %in% names(df)) trimws(as.character(df$species_standardized)) else rep("", nrow(df))
  sp_u <- unique(sp_v[!is.na(sp_v) & nzchar(sp_v) & sp_v != "Unknown"])
  if (length(sp_u) >= 2L && !isTRUE(prefer_ecotype)) {
    vals <- resolve_plot_group_labels(df, group_col = "species_standardized")
    return(list(col = "species_standardized", values = vals, is_focal = FALSE, mode_label = "Taxon"))
  }
  # Focal single-species run: group by ecotype_regime, morphotype cluster, or top regional_group
  if ("ecotype_regime" %in% names(df)) {
    ev <- trimws(as.character(df$ecotype_regime))
    eu <- unique(ev[!is.na(ev) & nzchar(ev) & grepl("^(Ecotype|Morphotype)_", ev)])
    if (length(eu) >= 2L) {
      ev[is.na(ev) | !nzchar(ev)] <- "Unassigned"
      return(list(col = "ecotype_regime", values = ev, is_focal = TRUE, mode_label = "Ecotype / Morphotype"))
    }
  }
  if ("gmm_cluster" %in% names(df)) {
    gv <- suppressWarnings(as.integer(df$gmm_cluster))
    gu <- unique(gv[is.finite(gv) & gv > 0L])
    if (length(gu) >= 2L) {
      vals <- ifelse(is.finite(gv) & gv > 0L, paste0("Morphotype_", gv), "Unassigned")
      return(list(col = "gmm_cluster", values = vals, is_focal = TRUE, mode_label = "Morphotype Cluster"))
    }
  }
  if ("regional_group" %in% names(df)) {
    rv <- trimws(as.character(df$regional_group))
    ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "unknown", "unassigned", "none"))
    if (sum(ok_r) >= 6L) {
      rtab <- sort(table(rv[ok_r]), decreasing = TRUE)
      top_r <- names(rtab)[rtab >= max(3L, as.integer(floor(0.02 * sum(ok_r))))]
      top_r <- utils::head(top_r, 8L)
      if (length(top_r) >= 2L) {
        vals <- ifelse(rv %in% top_r, rv, "Other_Regions")
        return(list(col = "regional_group", values = vals, is_focal = TRUE, mode_label = "EPA Ecoregion"))
      }
    }
  }
  vals <- resolve_plot_group_labels(df, group_col = NULL)
  list(col = "species_standardized", values = vals, is_focal = (length(sp_u) <= 1L), mode_label = "Taxon")
}

.format_group_axis_labels_r <- function(groups) {
  g <- as.character(groups)
  is_sp <- any(grepl("^Packera[[:space:]]", g))
  if (is_sp && exists("icn_discrete_labeller", mode = "function")) {
    return(icn_discrete_labeller(abbreviate_genus = TRUE))
  }
  function(x) gsub("_", " ", as.character(x))
}

.build_group_legend_exprs_r <- function(groups, counts_map = NULL) {
  g <- as.character(groups)
  is_sp <- any(grepl("^Packera[[:space:]]", g))
  if (is_sp && exists("format_icn_label_vec", mode = "function")) {
    out <- format_icn_label_vec(g, abbreviate_genus = (length(g) > 5L), counts_map = counts_map)
    names(out) <- g
    return(out)
  }
  out <- vapply(g, function(nm) {
    clean_nm <- gsub("_", " ", nm)
    if (!is.null(counts_map) && nm %in% names(counts_map)) {
      sprintf("%s (n=%d)", clean_nm, as.integer(counts_map[[nm]]))
    } else clean_nm
  }, character(1))
  names(out) <- g
  out
}

add_adaptive_2d_layer_gg <- function(
  p, df, x_col, y_col, group_col, pal_map, shp_map, lbl_exprs = NULL,
  threshold = PACKERA_HIGH_N_THRESHOLD, rare_n = 40L, contour_level = 0.50,
  repel_centroids = TRUE, show_small_ellipses = TRUE, ellipse_small_level = 0.85,
  max_bg_pts = 2400L, legend_name = "Taxon / Group", clip_axes = TRUE,
  overlay_types = FALSE, show_uncertain_types = FALSE, pad_frac = 0.10, show_uncertain_coord = NULL
) {
  if (!is.null(show_uncertain_coord)) show_uncertain_types <- isTRUE(show_uncertain_coord)
  sub <- df
  sub$.ax_x <- suppressWarnings(as.numeric(sub[[x_col]]))
  sub$.ax_y <- suppressWarnings(as.numeric(sub[[y_col]]))
  sub$.ax_g <- as.character(sub[[group_col]])
  sub <- sub[is.finite(sub$.ax_x) & is.finite(sub$.ax_y) & !is.na(sub$.ax_g) & nzchar(sub$.ax_g), , drop = FALSE]
  if (nrow(sub) == 0L) return(list(plot = p, is_high_n = FALSE, centroids = data.frame()))

  is_high_n <- nrow(sub) > as.integer(threshold)
  g_tab <- table(sub$.ax_g)
  groups_u <- sort(names(g_tab))
  if (is.null(lbl_exprs)) lbl_exprs <- .build_group_legend_exprs_r(groups_u, counts_map = g_tab)

  cent_df <- stats::aggregate(cbind(.ax_x, .ax_y) ~ .ax_g, data = sub, FUN = stats::median)
  names(cent_df) <- c("group", "cx", "cy")
  cent_df$n <- as.integer(g_tab[cent_df$group])
  cent_df$lbl <- if (any(grepl("^Packera[[:space:]]", cent_df$group)) && exists("abbreviate_icn_taxon", mode = "function")) {
    abbreviate_icn_taxon(cent_df$group, abbreviate_genus = TRUE)
  } else gsub("_", " ", cent_df$group)

  if (is_high_n) {
    # 1. Translucent neutral density backdrop + deterministic thinned micro-cloud
    if (nrow(sub) >= 25L && stats::sd(sub$.ax_x) > 1e-8 && stats::sd(sub$.ax_y) > 1e-8) {
      p <- p + ggplot2::stat_density_2d(
        data = sub,
        mapping = ggplot2::aes(x = .data$.ax_x, y = .data$.ax_y),
        color = "#CBD5E1", linewidth = 0.30, bins = 7L, alpha = 0.65,
        inherit.aes = FALSE, show.legend = FALSE
      )
    }
    bg_idx <- if (nrow(sub) > max_bg_pts) unique(round(seq(1L, nrow(sub), length.out = max_bg_pts))) else seq_len(nrow(sub))
    p <- p + ggplot2::geom_point(
      data = sub[bg_idx, , drop = FALSE],
      mapping = ggplot2::aes(x = .data$.ax_x, y = .data$.ax_y, color = .data$.ax_g),
      shape = 1L, size = 0.85, stroke = 0.35, alpha = 0.10,
      inherit.aes = FALSE, show.legend = FALSE
    )

    # 2. Clean 50% core contours per group (non-degenerate covariance only)
    el_groups <- groups_u[vapply(groups_u, function(g) {
      sg <- sub[sub$.ax_g == g, , drop = FALSE]
      safe_has_2d_cov_r(sg$.ax_x, sg$.ax_y, min_n = 8L)
    }, logical(1))]
    if (length(el_groups) > 0L) {
      p <- p + ggplot2::stat_ellipse(
        data = sub[sub$.ax_g %in% el_groups, , drop = FALSE],
        mapping = ggplot2::aes(x = .data$.ax_x, y = .data$.ax_y, color = .data$.ax_g),
        level = contour_level, linewidth = 0.82, alpha = 0.90,
        inherit.aes = FALSE, show.legend = FALSE
      )
    }

    # 3. Rare taxa (n <= rare_n) retain individual hollow points so endemics stay visible
    rare_g <- names(g_tab)[as.integer(g_tab) <= as.integer(rare_n)]
    if (length(rare_g) > 0L) {
      p <- p + ggplot2::geom_point(
        data = sub[sub$.ax_g %in% rare_g, , drop = FALSE],
        mapping = ggplot2::aes(x = .data$.ax_x, y = .data$.ax_y, color = .data$.ax_g, shape = .data$.ax_g),
        size = 1.9, stroke = 0.72, alpha = 0.78, fill = NA,
        inherit.aes = FALSE, show.legend = FALSE
      )
    }

    # 4. High-contrast group centroids (white halo + combinatorial colored hollow shape)
    p <- p +
      ggplot2::geom_point(
        data = cent_df,
        mapping = ggplot2::aes(x = .data$cx, y = .data$cy),
        shape = 16L, size = 4.0, color = "white", alpha = 0.92,
        inherit.aes = FALSE, show.legend = FALSE
      ) +
      ggplot2::geom_point(
        data = cent_df,
        mapping = ggplot2::aes(x = .data$cx, y = .data$cy, color = .data$group, shape = .data$group),
        size = 3.2, stroke = 1.25, fill = NA,
        inherit.aes = FALSE
      )
  } else {
    if (isTRUE(show_small_ellipses)) {
      el_groups <- groups_u[vapply(groups_u, function(g) {
        sg <- sub[sub$.ax_g == g, , drop = FALSE]
        safe_has_2d_cov_r(sg$.ax_x, sg$.ax_y, min_n = 5L)
      }, logical(1))]
      if (length(el_groups) > 0L) {
        p <- p + ggplot2::stat_ellipse(
          data = sub[sub$.ax_g %in% el_groups, , drop = FALSE],
          mapping = ggplot2::aes(x = .data$.ax_x, y = .data$.ax_y, color = .data$.ax_g),
          level = ellipse_small_level, linetype = "dashed", linewidth = 0.55,
          inherit.aes = FALSE, show.legend = FALSE
        )
      }
    }
    p <- p + ggplot2::geom_point(
      data = sub,
      mapping = ggplot2::aes(x = .data$.ax_x, y = .data$.ax_y, color = .data$.ax_g, shape = .data$.ax_g),
      size = 2.2, stroke = 0.80, alpha = 0.80, fill = NA,
      inherit.aes = FALSE
    )
  }

  p <- p +
    ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = legend_name) +
    ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = legend_name)

  if (isTRUE(overlay_types) && exists("add_nomenclatural_type_layer_gg", mode = "function")) {
    p <- add_nomenclatural_type_layer_gg(p, df, x_col, y_col, show_uncertain_coord = show_uncertain_types)
  }

  if (isTRUE(repel_centroids) && (is_high_n || length(groups_u) > 8L) && nrow(cent_df) >= 2L && exists("add_centroid_repel_labels_gg", mode = "function")) {
    obs_t <- if (exists("extract_type_obstacles_df", mode = "function")) extract_type_obstacles_df(df, x_col, y_col, show_uncertain_coord = show_uncertain_types) else NULL
    p <- add_centroid_repel_labels_gg(p, cent_df, "cx", "cy", "lbl", color_col = "group", size = 3.55, obstacle_df = obs_t)
  }

  if (isTRUE(clip_axes) && is_high_n) {
    xlims <- robust_quantile_limits_r(sub$.ax_x, probs = c(0.01, 0.99), pad_frac = pad_frac)
    ylims <- robust_quantile_limits_r(sub$.ax_y, probs = c(0.01, 0.99), pad_frac = pad_frac)
    if (!is.null(xlims) && !is.null(ylims)) {
      p <- p + ggplot2::coord_cartesian(xlim = xlims, ylim = ylims)
    }
  }
  list(plot = p, is_high_n = is_high_n, centroids = cent_df)
}

.summarize_1d_intervals_r <- function(df, val_col, group_col, facet_lbl = NULL) {
  v <- suppressWarnings(as.numeric(df[[val_col]]))
  g <- as.character(df[[group_col]])
  ok <- is.finite(v) & !is.na(g) & nzchar(g)
  if (!any(ok)) return(data.frame())
  d_ok <- data.frame(group = g[ok], val = v[ok], stringsAsFactors = FALSE)
  gs <- unique(d_ok$group)
  rows <- lapply(gs, function(nm) {
    x <- d_ok$val[d_ok$group == nm]
    qs <- as.numeric(stats::quantile(x, probs = c(0.10, 0.25, 0.50, 0.75, 0.90), na.rm = TRUE, names = FALSE))
    data.frame(
      group = nm, n = length(x), q10 = qs[1L], q25 = qs[2L], med = qs[3L], q75 = qs[4L], q90 = qs[5L],
      facet_lbl = if (is.null(facet_lbl)) "" else as.character(facet_lbl),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

build_clean_1d_interval_gg <- function(
  df, val_col, group_col, pal_map, shp_map = NULL,
  title = "", subtitle = "", x_lbl = "", sort_by_median = TRUE,
  threshold = PACKERA_HIGH_N_THRESHOLD, rare_n = 25L, show_kw_p = FALSE
) {
  v <- suppressWarnings(as.numeric(df[[val_col]]))
  g <- as.character(df[[group_col]])
  ok <- is.finite(v) & !is.na(g) & nzchar(g)
  if (sum(ok) < 2L) {
    return(ggplot2::ggplot() + theme_packera_pub(base_size = 9.2) + ggplot2::labs(title = title, subtitle = "Insufficient finite observations"))
  }
  d_ok <- data.frame(group = g[ok], val = v[ok], stringsAsFactors = FALSE)
  s_df <- .summarize_1d_intervals_r(d_ok, "val", "group")
  ord_g <- if (isTRUE(sort_by_median)) s_df$group[order(s_df$med, decreasing = FALSE)] else rev(sort(s_df$group))
  d_ok$group <- factor(d_ok$group, levels = ord_g)
  s_df$group <- factor(s_df$group, levels = ord_g)

  is_post_sel <- any(grepl("^(Ecotype|Morphotype)_", as.character(ord_g)))
  sub_eff <- subtitle
  if (isTRUE(show_kw_p) && !is_post_sel && length(ord_g) >= 2L && nrow(d_ok) >= 5L) {
    kw_p <- tryCatch(stats::kruskal.test(val ~ group, data = d_ok)$p.value, error = function(e) NA_real_)
    if (is.finite(kw_p)) {
      kw_txt <- if (exists("format_pub_pvalue_r", mode = "function")) format_pub_pvalue_r(kw_p, prefix = "Kruskal-Wallis P") else sprintf("Kruskal-Wallis P = %.3g", kw_p)
      sub_eff <- if (nzchar(sub_eff)) paste0(sub_eff, " | ", kw_txt) else kw_txt
    }
  }

  is_high_n <- nrow(d_ok) > as.integer(threshold)
  if (is_high_n) {
    p <- ggplot2::ggplot(s_df, ggplot2::aes(y = .data$group, color = .data$group)) +
      ggplot2::geom_segment(ggplot2::aes(x = .data$q10, xend = .data$q90, yend = .data$group), color = "#94A3B8", linewidth = 0.65, lineend = "round") +
      ggplot2::geom_segment(ggplot2::aes(x = .data$q25, xend = .data$q75, yend = .data$group), linewidth = 2.7, alpha = 0.88, lineend = "round") +
      ggplot2::geom_point(ggplot2::aes(x = .data$med), shape = 21L, fill = "white", size = 2.4, stroke = 1.15)
    rare_g <- as.character(s_df$group[s_df$n <= as.integer(rare_n)])
    if (length(rare_g) > 0L) {
      d_rare <- d_ok[as.character(d_ok$group) %in% rare_g, , drop = FALSE]
      p <- p + ggplot2::geom_jitter(
        data = d_rare, mapping = ggplot2::aes(x = .data$val, y = .data$group, color = .data$group),
        shape = 1L, height = 0.14, width = 0, size = 1.4, stroke = 0.6, alpha = 0.72, inherit.aes = FALSE
      )
    }
    xlims <- robust_quantile_limits_r(d_ok$val, probs = c(0.01, 0.99), pad_frac = 0.08)
    grp_rng <- range(c(s_df$q10, s_df$q90), na.rm = TRUE)
    if (!is.null(xlims) && all(is.finite(grp_rng))) {
      pad_g <- max(1e-6, 0.05 * diff(grp_rng))
      xlims <- c(min(xlims[1L], grp_rng[1L] - pad_g), max(xlims[2L], grp_rng[2L] + pad_g))
    }
    if (!is.null(xlims)) p <- p + ggplot2::coord_cartesian(xlim = xlims)
  } else {
    p <- ggplot2::ggplot(d_ok, ggplot2::aes(x = .data$val, y = .data$group)) +
      ggplot2::geom_boxplot(fill = NA, color = "#4B5563", outlier.shape = NA, width = if (length(ord_g) <= 1L) 0.30 else 0.54, linewidth = 0.45)
    if (!is.null(shp_map)) {
      p <- p + ggplot2::geom_jitter(ggplot2::aes(color = .data$group, shape = .data$group), height = 0.15, width = 0, size = 1.8, stroke = 0.75, alpha = 0.78, fill = NA) +
        ggplot2::scale_shape_manual(values = shp_map, guide = "none")
    } else {
      p <- p + ggplot2::geom_jitter(ggplot2::aes(color = .data$group), shape = 1L, height = 0.15, width = 0, size = 1.8, stroke = 0.75, alpha = 0.78)
    }
  }

  p +
    ggplot2::scale_color_manual(values = pal_map, guide = "none") +
    ggplot2::scale_y_discrete(labels = .format_group_axis_labels_r(ord_g)) +
    theme_packera_pub(base_size = 11.4) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(title = title, subtitle = sub_eff, x = x_lbl, y = NULL)
}

build_clean_multifacet_1d_intervals_gg <- function(
  df, var_cols, var_labels = NULL, group_col, pal_map, shp_map = NULL,
  title = "", subtitle = "", x_lbl = "", ncol = 2L,
  threshold = PACKERA_HIGH_N_THRESHOLD, show_kw_p = FALSE
) {
  valid_vars <- intersect(as.character(var_cols), names(df))
  if (length(valid_vars) == 0L) {
    return(ggplot2::ggplot() + theme_packera_pub(base_size = 9.2) + ggplot2::labs(title = title, subtitle = "No available trait columns"))
  }
  g_all <- as.character(df[[group_col]])
  ord_g <- rev(sort(unique(g_all[!is.na(g_all) & nzchar(g_all)])))
  is_post_sel <- any(grepl("^(Ecotype|Morphotype)_", ord_g))

  sum_list <- list(); raw_list <- list()
  for (idx in seq_along(valid_vars)) {
    vc <- valid_vars[idx]
    lbl <- if (!is.null(var_labels) && length(var_labels) >= idx) as.character(var_labels[idx]) else gsub("_", " ", vc)
    vv <- suppressWarnings(as.numeric(df[[vc]]))
    ok <- is.finite(vv) & !is.na(g_all) & nzchar(g_all)
    if (sum(ok) < 2L) next
    if (isTRUE(show_kw_p) && !is_post_sel && length(unique(g_all[ok])) >= 2L && sum(ok) >= 5L) {
      kw_p <- tryCatch(stats::kruskal.test(vv[ok] ~ factor(g_all[ok]))$p.value, error = function(e) NA_real_)
      if (is.finite(kw_p)) {
        p_s <- if (exists("format_pub_pvalue_r", mode = "function")) format_pub_pvalue_r(kw_p, prefix = "KW P") else sprintf("KW P=%.2g", kw_p)
        lbl <- sprintf("%s (%s)", lbl, p_s)
      }
    }
    flbl <- if (exists("wrap_no_orphan_units_r", mode = "function")) wrap_no_orphan_units_r(lbl, width = 26L) else paste(strwrap(lbl, width = 24L), collapse = "\n")
    d_sub <- data.frame(group = g_all[ok], val = vv[ok], facet_lbl = flbl, stringsAsFactors = FALSE)
    s_sub <- .summarize_1d_intervals_r(d_sub, "val", "group", facet_lbl = flbl)
    sum_list[[length(sum_list) + 1L]] <- s_sub
    raw_list[[length(raw_list) + 1L]] <- d_sub
  }
  if (length(sum_list) == 0L) {
    return(ggplot2::ggplot() + theme_packera_pub(base_size = 9.2) + ggplot2::labs(title = title, subtitle = "Insufficient finite observations"))
  }
  s_all <- do.call(rbind, sum_list)
  r_all <- do.call(rbind, raw_list)
  f_order <- unique(s_all$facet_lbl)
  s_all$facet_lbl <- factor(s_all$facet_lbl, levels = f_order)
  r_all$facet_lbl <- factor(r_all$facet_lbl, levels = f_order)
  s_all$group <- factor(s_all$group, levels = ord_g)
  r_all$group <- factor(r_all$group, levels = ord_g)

  is_high_n <- nrow(df) > as.integer(threshold)
  if (is_high_n) {
    p <- ggplot2::ggplot(s_all, ggplot2::aes(y = .data$group, color = .data$group)) +
      ggplot2::geom_segment(ggplot2::aes(x = .data$q10, xend = .data$q90, yend = .data$group), color = "#94A3B8", linewidth = 0.62, lineend = "round") +
      ggplot2::geom_segment(ggplot2::aes(x = .data$q25, xend = .data$q75, yend = .data$group), linewidth = 2.5, alpha = 0.88, lineend = "round") +
      ggplot2::geom_point(ggplot2::aes(x = .data$med), shape = 21L, fill = "white", size = 2.1, stroke = 1.05)
  } else {
    p <- ggplot2::ggplot(r_all, ggplot2::aes(x = .data$val, y = .data$group)) +
      ggplot2::geom_boxplot(fill = NA, color = "#4B5563", outlier.shape = NA, width = if (length(ord_g) <= 1L) 0.30 else 0.54, linewidth = 0.42)
    if (!is.null(shp_map)) {
      p <- p + ggplot2::geom_jitter(ggplot2::aes(color = .data$group, shape = .data$group), height = 0.15, width = 0, size = 1.65, stroke = 0.72, alpha = 0.78, fill = NA) +
        ggplot2::scale_shape_manual(values = shp_map, guide = "none")
    } else {
      p <- p + ggplot2::geom_jitter(ggplot2::aes(color = .data$group), shape = 1L, height = 0.15, width = 0, size = 1.65, stroke = 0.72, alpha = 0.78)
    }
  }
  p +
    ggplot2::facet_wrap(~ facet_lbl, scales = "free_x", ncol = as.integer(ncol)) +
    ggplot2::scale_color_manual(values = pal_map, guide = "none") +
    ggplot2::scale_y_discrete(labels = .format_group_axis_labels_r(ord_g)) +
    theme_packera_pub(base_size = 11.2) +
    ggplot2::theme(legend.position = "none", panel.spacing = grid::unit(0.95, "lines"), strip.text = ggplot2::element_text(size = 9.8, face = "bold", lineheight = 0.96, margin = ggplot2::margin(3, 3, 3, 3, unit = "pt"))) +
    ggplot2::labs(title = title, subtitle = subtitle, x = x_lbl, y = NULL)
}

extract_shared_legend_gg <- function(p, position = "bottom") {
  if (is.null(p) || !requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(NULL)
  p_leg <- p + ggplot2::theme(legend.position = position, legend.margin = ggplot2::margin(2, 4, 2, 4))
  gb <- tryCatch(ggplot2::ggplotGrob(p_leg), error = function(e) NULL)
  if (is.null(gb) || is.null(gb$layout)) return(NULL)
  idx <- which(grepl("^guide-box", gb$layout$name))
  if (length(idx) == 0L) return(NULL)
  # Pick the first non-zeroGrob guide-box (ggplot2 >= 3.5 has position-specific guide-box-bottom/right)
  picked <- NULL
  for (ii in idx) {
    gr <- gb$grobs[[ii]]
    if (!inherits(gr, "zeroGrob")) { picked <- gr; break }
  }
  if (is.null(picked)) return(NULL)
  patchwork::wrap_elements(full = picked) + ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))
}

build_shared_taxon_legend_gg <- function(
  groups, pal_map, shp_map = NULL, counts_map = NULL,
  title = "Taxon / Group", direction = "horizontal",
  nrow = NULL, ncol = NULL, abbreviate_genus = TRUE
) {
  g_u <- unique(as.character(groups[!is.na(groups) & nzchar(as.character(groups)) & groups != "Unknown"]))
  if (length(g_u) == 0L) return(NULL)
  pal_use <- pal_map[intersect(g_u, names(pal_map))]
  if (length(pal_use) == 0L) return(NULL)
  g_u <- names(pal_use)
  df_l <- data.frame(x = seq_along(g_u), y = 1.0, grp = factor(g_u, levels = g_u), stringsAsFactors = FALSE)
  lbl_e <- if (exists("format_icn_label_vec", mode = "function")) {
    format_icn_label_vec(g_u, abbreviate_genus = abbreviate_genus, counts_map = counts_map)
  } else g_u
  names(lbl_e) <- g_u
  is_v <- identical(direction, "vertical")
  per_row_max <- if (max(nchar(g_u), na.rm = TRUE) >= 28L) 2L else 4L
  nr <- if (!is.null(nrow)) as.integer(nrow) else if (is_v) NULL else min(5L, max(1L, as.integer(ceiling(length(g_u) / per_row_max))))
  nc <- if (!is.null(ncol)) as.integer(ncol) else if (is_v) 1L else NULL
  pos <- if (is_v) "right" else "bottom"
  p0 <- ggplot2::ggplot(df_l, ggplot2::aes(x = .data$x, y = .data$y, color = .data$grp))
  if (!is.null(shp_map) && all(g_u %in% names(shp_map))) {
    p0 <- p0 + ggplot2::geom_point(ggplot2::aes(shape = .data$grp), size = 2.6, stroke = 1.05, fill = NA) +
      ggplot2::scale_shape_manual(values = shp_map[g_u], labels = lbl_e, name = title)
  } else {
    p0 <- p0 + ggplot2::geom_point(shape = 21L, size = 2.6, stroke = 1.15, fill = "white")
  }
  p0 <- p0 +
    ggplot2::scale_color_manual(values = pal_use, labels = lbl_e, name = title) +
    ggplot2::guides(
      color = ggplot2::guide_legend(nrow = nr, ncol = nc, byrow = TRUE, title.position = if (is_v) "top" else "top", title.hjust = 0.5, override.aes = list(size = 2.6, stroke = 1.1, alpha = 1.0)),
      shape = ggplot2::guide_legend(nrow = nr, ncol = nc, byrow = TRUE, title.position = "top", title.hjust = 0.5)
    ) +
    theme_packera_pub(base_size = 10.8) +
    ggplot2::theme(
      legend.position = pos,
      legend.direction = direction,
      legend.title = ggplot2::element_text(face = "bold", size = 10.2),
      legend.text = ggplot2::element_text(size = 9.6, margin = ggplot2::margin(r = 10)),
      legend.key.size = grid::unit(0.88, "lines"),
      legend.key.spacing.x = grid::unit(0.75, "cm"),
      legend.spacing.x = grid::unit(0.55, "cm"),
      legend.margin = ggplot2::margin(2, 6, 2, 6)
    )
  extract_shared_legend_gg(p0, position = pos)
}

build_interval_key_legend_gg <- function(title = "Distribution Key") {
  lv_k <- c("Median", "Interquartile Range (25 to 75%)", "10th to 90th Percentile")
  dk <- data.frame(x = c(1, 2, 3), y = c(1, 1, 1), item = factor(lv_k, levels = lv_k))
  p0 <- ggplot2::ggplot(dk, ggplot2::aes(x = .data$x, y = .data$y, color = .data$item, linetype = .data$item, shape = .data$item)) +
    ggplot2::geom_point(size = 2.8, stroke = 1.1, fill = "white") +
    ggplot2::geom_line(linewidth = 1.4) +
    ggplot2::scale_color_manual(values = c("Median" = "#111827", "Interquartile Range (25 to 75%)" = "#334155", "10th to 90th Percentile" = "#94A3B8"), name = title) +
    ggplot2::scale_linetype_manual(values = c("Median" = "blank", "Interquartile Range (25 to 75%)" = "solid", "10th to 90th Percentile" = "solid"), name = title) +
    ggplot2::scale_shape_manual(values = c("Median" = 21L, "Interquartile Range (25 to 75%)" = NA, "10th to 90th Percentile" = NA), name = title) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1L, override.aes = list(linewidth = c(0, 2.8, 0.9), shape = c(21L, NA, NA), fill = "white"))) +
    theme_packera_pub(base_size = 10.8) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(face = "bold", size = 10.2), legend.text = ggplot2::element_text(size = 9.6))
  extract_shared_legend_gg(p0, position = "bottom")
}
