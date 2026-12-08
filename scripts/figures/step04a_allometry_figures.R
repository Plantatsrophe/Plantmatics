if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step04a_allometry_figures.R
# Step 04 Plate 04A (`fig04a_foliar_allometry_audit.png`):
# Exact ruler-calibrated `log_centsize_mm` predictor, fixed CVD-safe monograph
# palette + hollow shapes, adaptive focal EPA ecoregion stratification,
# legible dark #0F172A repelled labels, full-width bottom legend strip,
# solid-vs-dashed small-n forest plot consistency, and open top/right spines.
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_04a <- function(base_size = 11.0) {
  theme_packera_pub(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
      panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.6, color = "#0F172A", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.15, margin = ggplot2::margin(b = 5))
    )
}

.filter_calibrated_04a <- function(df, is_cal_tier) {
  if (!isTRUE(is_cal_tier) || nrow(df) == 0L) return(df)
  if (exists("is_step04_calibrated_mm", mode = "function")) {
    cal_m <- is_step04_calibrated_mm(df)
    if (length(cal_m) == nrow(df) && sum(cal_m) >= 10L) return(df[cal_m, , drop = FALSE])
    return(df)
  }
  n <- nrow(df); has_c <- "is_calibrated_mm" %in% names(df); has_s <- "scale_source" %in% names(df)
  if (!has_c && !has_s) return(df)
  cal_ok <- if (has_c) {
    rc <- df$is_calibrated_mm
    if (is.character(rc) || is.factor(rc)) tolower(trimws(as.character(rc))) %in% c("true", "t", "1", "1.0", "yes") else (!is.na(rc) & as.logical(rc))
  } else rep(TRUE, n)
  if (has_s) {
    ss <- tolower(trimws(as.character(df$scale_source))); ss[is.na(ss)] <- ""
    cal_ok <- cal_ok & !(ss %in% c("mp_estimated", "predicted_from_megapixels", "uncalibrated", "tick_lattice_unboxed"))
  }
  if (sum(cal_ok) >= 10L) df[cal_ok, , drop = FALSE] else df
}

.resolve_04a_groups_and_styles <- function(df) {
  if (exists(".resolve_03a_groups_and_styles", mode = "function")) return(.resolve_03a_groups_and_styles(df))
  sp_raw <- resolve_plot_group_labels(df)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  is_focal <- length(sp_u) <= 1L
  focal_sp <- if (length(sp_u) == 1L) sp_u[1L] else ""
  if (!is_focal) {
    pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
    shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
    return(list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = FALSE, focal_sp = "", leg_title = "Taxon (Fixed Monograph Key)"))
  }
  if ("regional_group" %in% names(df)) {
    rv <- trimws(as.character(df$regional_group))
    ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "nan", "none", "unknown", "unassigned"))
    if (sum(ok_r) >= 10L) {
      rtab <- sort(table(rv[ok_r]), decreasing = TRUE)
      top_r <- utils::head(names(rtab)[rtab >= 5L], 8L)
      if (length(top_r) >= 2L) {
        g_vec <- ifelse(rv %in% top_r, rv, "")
        active_r <- sort(top_r)
        pal_r <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(active_r) else get_combinatorial_palette_r(active_r)
        shp_r <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(active_r) else get_combinatorial_hollow_shapes_r(active_r)
        return(list(group_vec = g_vec, active = active_r, pal = pal_r, shp = shp_r, is_focal = TRUE, focal_sp = focal_sp, leg_title = "EPA Level III Ecoregion"))
      }
    }
  }
  act_fb <- if (length(sp_u) > 0L) sp_u else unique(sp_raw)
  pal_fb <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(act_fb) else get_combinatorial_palette_r(act_fb)
  shp_fb <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(act_fb) else get_combinatorial_hollow_shapes_r(act_fb)
  list(group_vec = sp_raw, active = act_fb, pal = pal_fb, shp = shp_fb, is_focal = TRUE, focal_sp = focal_sp, leg_title = "Focal Taxon")
}

.add_repel_04a <- function(p, cent_df, pal_map, is_species = TRUE) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  raw_lbl <- if (isTRUE(is_species) && exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(cent_df$plot_group_04a, abbreviate_genus = TRUE) else gsub("_", " ", cent_df$plot_group_04a)
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(raw_lbl, bold_all = FALSE) else raw_lbl
  rep_df <- data.frame(rx = cent_df$cs_x, ry = cent_df$shape_y, rlbl = lbl_clean, rcol = as.character(pal_map[cent_df$plot_group_04a]), stringsAsFactors = FALSE)
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      segment.color = rep_df$rcol, segment.size = 0.45, size = 3.05, parse = use_pm,
      label.size = 0.26, label.padding = grid::unit(0.15, "lines"),
      box.padding = 0.40, point.padding = 0.26, force = 2.8, max.overlaps = Inf,
      min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p
}

.resolve_decision_tag_04a <- function(df, corrected) {
  ar_cols <- grep("^allom_resid_", names(df), value = TRUE)
  has_ar <- length(ar_cols) > 0L && any(is.finite(suppressWarnings(as.numeric(df[[ar_cols[1L]]]))))
  pc_diff <- FALSE
  if (all(c("PC1", "PC1_raw_individual") %in% names(df))) {
    d1 <- suppressWarnings(as.numeric(df$PC1)); d0 <- suppressWarnings(as.numeric(df$PC1_raw_individual))
    ok <- is.finite(d1) & is.finite(d0)
    if (any(ok) && max(abs(d1[ok] - d0[ok])) > 1e-5) pc_diff <- TRUE
  }
  if (isTRUE(pc_diff)) return("allometry-adjusted PCs retained")
  if (isTRUE(has_ar) || isTRUE(corrected)) return("primary PCs preserved (allom_resid stored)")
  "raw harmonics retained"
}

render_step04a_allometry_png <- function(
  sub_df, r2_size = 0.0, p_size = 1.0, r2_int = 0.0,
  output_path = "outputs/figures/fig04a_foliar_allometry_audit.png",
  p_int = 1.0, pairwise_df = NULL, r2_within = NA_real_, p_within = NA_real_,
  scale_tier = "verified_ruler", corrected = FALSE
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(dirname(output_path), output_path) else dirname(output_path)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(sub_df, stringsAsFactors = FALSE)
  if ("morph_tier_source" %in% names(df)) {
    bm04a <- is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive"))
    if (any(bm04a)) df <- df[bm04a, , drop = FALSE]
  }
  if (nrow(df) == 0L) return(invisible(""))

  tier_chr <- if (is.null(scale_tier) || length(scale_tier) == 0L || is.na(scale_tier[1L]) || !nzchar(trimws(as.character(scale_tier)[1L]))) "verified_ruler" else trimws(as.character(scale_tier)[1L])
  is_cal_tier <- identical(tier_chr, "verified_ruler")
  df <- .filter_calibrated_04a(df, is_cal_tier = is_cal_tier)

  grp_info <- .resolve_04a_groups_and_styles(df)
  df$plot_group_04a <- grp_info$group_vec
  active_groups <- grp_info$active
  pal_map <- grp_info$pal
  shp_map <- grp_info$shp
  is_sp_grp <- !isTRUE(grp_info$is_focal) || identical(grp_info$leg_title, "Focal Taxon")

  lc_mm <- if ("log_centsize_mm" %in% names(df)) suppressWarnings(as.numeric(df$log_centsize_mm)) else rep(NA_real_, nrow(df))
  lc_raw <- if ("log_centsize" %in% names(df)) suppressWarnings(as.numeric(df$log_centsize)) else rep(NA_real_, nrow(df))
  df$cs_x <- if (is_cal_tier && any(is.finite(lc_mm))) ifelse(is.finite(lc_mm), lc_mm, lc_raw) else lc_raw
  y_cand <- if ("PC1_raw" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$PC1_raw))))) "PC1_raw" else if ("PC1" %in% names(df)) "PC1" else "solidity"
  y_pretty <- if (y_cand == "PC1_raw") "Raw Foliar Shape PC1" else if (y_cand == "PC1") "Symmetric Foliar Shape PC1" else "Blade Solidity"
  df$shape_y <- suppressWarnings(as.numeric(df[[y_cand]]))

  sub_all <- df[is.finite(df$cs_x) & is.finite(df$shape_y), , drop = FALSE]
  sub_a <- sub_all[sub_all$plot_group_04a %in% active_groups, , drop = FALSE]
  if (nrow(sub_a) == 0L) sub_a <- sub_all
  if (nrow(sub_a) == 0L) return(invisible(""))
  cnt_map <- table(sub_a$plot_group_04a)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups

  tier_pretty <- if (is_cal_tier) "Verified Ruler (mm)" else gsub("_", " ", tier_chr)
  x_size_lbl <- if (is_cal_tier) expression(log[10]("Centroid Size [mm]")) else "log(Centroid Size) [uncalibrated]"
  within_tag <- if (is.finite(r2_within)) sprintf("Within-taxon R\u00b2 = %.3f (%s) | ", r2_within, format_pub_pvalue_r(p_within)) else ""
  retained_tag <- .resolve_decision_tag_04a(df, corrected = corrected)
  int_clause <- if (isTRUE(grp_info$is_focal)) {
    if (!is_sp_grp) sprintf("Stratified across %d EPA Ecoregions", length(active_present)) else sprintf("n = %s calibrated OTUs", format(nrow(sub_a), big.mark = ","))
  } else {
    sprintf("Size \u00d7 Taxon R\u00b2 = %.3f (%s; %s)", ifelse(is.finite(r2_int), r2_int, 0.0), format_pub_pvalue_r(p_int), ifelse(!is.finite(p_int) || p_int > 0.05, "homogeneous slopes", "heterogeneous slopes"))
  }
  sub_stats <- sprintf("%sSize R\u00b2 = %.3f (%s) | %s\nScale: %s | %s | Solid: n \u2265 20, Dashed: 4 \u2264 n < 20",
                       within_tag, ifelse(is.finite(r2_size), r2_size, 0.0), format_pub_pvalue_r(p_size), int_clause, tier_pretty, retained_tag)

  is_high_n <- nrow(sub_a) > PACKERA_HIGH_N_THRESHOLD
  p_reg <- ggplot2::ggplot(sub_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y))
  if (is_high_n) {
    if (nrow(sub_a) >= 25L && stats::sd(sub_a$cs_x) > 1e-8 && stats::sd(sub_a$shape_y) > 1e-8) {
      p_reg <- p_reg + ggplot2::stat_density_2d(color = "#CBD5E1", linewidth = 0.28, bins = 7L, alpha = 0.58, show.legend = FALSE)
    }
    big_g <- names(cnt_map)[as.integer(cnt_map) >= 20L]
    sm_g <- names(cnt_map)[as.integer(cnt_map) < 20L & as.integer(cnt_map) >= 4L]
    if (length(big_g) > 0L) {
      p_reg <- p_reg + ggplot2::geom_smooth(data = sub_a[sub_a$plot_group_04a %in% big_g, , drop = FALSE], ggplot2::aes(color = .data$plot_group_04a, fill = .data$plot_group_04a), method = "lm", formula = y ~ x, se = TRUE, alpha = 0.07, linewidth = 0.92, show.legend = FALSE)
    }
    if (length(sm_g) > 0L) {
      p_reg <- p_reg + ggplot2::geom_smooth(data = sub_a[sub_a$plot_group_04a %in% sm_g, , drop = FALSE], ggplot2::aes(color = .data$plot_group_04a), method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", linewidth = 0.78, show.legend = FALSE)
    }
    cent_a <- stats::aggregate(cbind(cs_x, shape_y) ~ plot_group_04a, data = sub_a, FUN = stats::median)
    p_reg <- p_reg +
      ggplot2::geom_point(data = cent_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y), shape = 16L, size = 3.9, color = "white", inherit.aes = FALSE) +
      ggplot2::geom_point(data = cent_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y, color = .data$plot_group_04a, shape = .data$plot_group_04a), size = 2.95, stroke = 1.15, fill = NA, inherit.aes = FALSE) +
      ggplot2::scale_color_manual(values = pal_map[active_present], guide = "none") +
      ggplot2::scale_fill_manual(values = pal_map[active_present], guide = "none") +
      ggplot2::scale_shape_manual(values = shp_map[active_present], guide = "none")
    p_reg <- add_nomenclatural_type_layer_gg(p_reg, sub_a, "cs_x", "shape_y")
    p_reg <- .add_repel_04a(p_reg, cent_a, pal_map[active_present], is_species = is_sp_grp)
    xlims_a <- robust_quantile_limits_r(sub_a$cs_x, probs = c(0.01, 0.99), pad_frac = 0.10)
    ylims_a <- robust_quantile_limits_r(sub_a$shape_y, probs = c(0.01, 0.99), pad_frac = 0.11)
    if (!is.null(xlims_a) && !is.null(ylims_a)) p_reg <- p_reg + ggplot2::coord_cartesian(xlim = xlims_a, ylim = ylims_a)
  } else {
    p_reg <- p_reg +
      ggplot2::geom_point(ggplot2::aes(color = .data$plot_group_04a, shape = .data$plot_group_04a), size = 2.2, stroke = 0.85, alpha = 0.78, fill = NA) +
      ggplot2::geom_smooth(ggplot2::aes(color = .data$plot_group_04a), method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.88, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = pal_map[active_present], guide = "none") +
      ggplot2::scale_shape_manual(values = shp_map[active_present], guide = "none")
    p_reg <- add_nomenclatural_type_layer_gg(p_reg, sub_a, "cs_x", "shape_y")
  }
  p_reg <- p_reg + .theme_open_04a(base_size = 10.9) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 8, 6, 4)) +
    ggplot2::labs(title = if (is_cal_tier) "A. Foliar Allometry Trajectories (Ruler-Calibrated)" else sprintf("A. Foliar Allometry Trajectories (%s)", tier_pretty),
                  subtitle = sub_stats, x = x_size_lbl, y = y_pretty)

  # Panel B: Weighted Within-Group Allometric Slopes Forest Plot
  sub_a$.wt_a <- if ("eff_weight" %in% names(sub_a)) suppressWarnings(as.numeric(sub_a$eff_weight)) else if ("authority_weight" %in% names(sub_a)) suppressWarnings(as.numeric(sub_a$authority_weight)) else rep(1.0, nrow(sub_a))
  sub_a$.wt_a[!is.finite(sub_a$.wt_a) | sub_a$.wt_a <= 0.0] <- 1.0
  slope_rows <- lapply(active_present, function(g) {
    sg <- sub_a[sub_a$plot_group_04a == g, , drop = FALSE]
    if (nrow(sg) < 6L || stats::sd(sg$cs_x) < 1e-6) return(NULL)
    fit_g <- tryCatch(stats::lm(shape_y ~ cs_x, data = sg, weights = sg$.wt_a), error = function(e) NULL)
    if (is.null(fit_g)) return(NULL)
    sm <- tryCatch(summary(fit_g)$coefficients, error = function(e) NULL)
    if (is.null(sm) || nrow(sm) < 2L || any(!is.finite(sm[2L, 1:2]))) return(NULL)
    data.frame(group = g, n = nrow(sg), tier_lt = if (nrow(sg) >= 20L) "solid" else "dashed",
               beta = sm[2L, 1L], se = sm[2L, 2L], lo = sm[2L, 1L] - 1.96 * sm[2L, 2L], hi = sm[2L, 1L] + 1.96 * sm[2L, 2L], stringsAsFactors = FALSE)
  })
  slope_rows <- slope_rows[!vapply(slope_rows, is.null, logical(1))]
  b_x_lbl <- if (y_cand %in% c("PC1", "PC1_raw") && is_cal_tier) expression("Allometric Slope (" * Delta * " PC1 per " * log[10] * " Size [mm])") else sprintf("Allometric Slope (\u0394 %s per log10 Size)", y_pretty)
  b_scope <- if (is_sp_grp) "Within-Taxon" else "Within-Ecoregion"
  p_rhs <- if (length(slope_rows) >= 2L) {
    sdf <- do.call(rbind, slope_rows)
    sdf <- sdf[order(sdf$beta, decreasing = FALSE), , drop = FALSE]
    sdf$group <- factor(sdf$group, levels = sdf$group)
    pooled_beta <- tryCatch(stats::coef(stats::lm(shape_y ~ cs_x + plot_group_04a, data = sub_a, weights = sub_a$.wt_a))[["cs_x"]], error = function(e) NA_real_)
    y_lab_fn <- if (is_sp_grp && exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else function(x) gsub("_", " ", as.character(x))
    sub_b <- if (is.finite(pooled_beta)) sprintf("Pooled %s \u03b2 = %+.3f (dashed vermilion) | Null = 0 (dotted) | Dashed CI: n < 20", tolower(b_scope), pooled_beta) else "Per-group OLS shape-on-size slope estimates (bar = 95% CI)"
    p_f <- ggplot2::ggplot(sdf, ggplot2::aes(y = .data$group, color = .data$group)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#64748B", linewidth = 0.65)
    if (is.finite(pooled_beta)) p_f <- p_f + ggplot2::geom_vline(xintercept = pooled_beta, linetype = "dashed", color = "#D55E00", linewidth = 0.72)
    p_f +
      ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, yend = .data$group, linetype = .data$tier_lt), linewidth = 1.30, alpha = 0.88, lineend = "round", show.legend = FALSE) +
      ggplot2::geom_point(ggplot2::aes(x = .data$beta), shape = 16L, size = 3.4, color = "white", show.legend = FALSE) +
      ggplot2::geom_point(ggplot2::aes(x = .data$beta, shape = .data$group), size = 2.65, stroke = 1.15, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = pal_map[active_present], guide = "none") +
      ggplot2::scale_shape_manual(values = shp_map[active_present], guide = "none") +
      ggplot2::scale_linetype_identity() +
      ggplot2::scale_y_discrete(labels = y_lab_fn) +
      .theme_open_04a(base_size = 10.9) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 6, 6, 8)) +
      ggplot2::labs(title = sprintf("B. %s Allometric Slopes (\u03b2 \u00b1 95%% CI)", b_scope), subtitle = sub_b, x = b_x_lbl, y = NULL)
  } else {
    build_clean_1d_interval_gg(
      sub_a, val_col = "cs_x", group_col = "plot_group_04a", pal_map = pal_map[active_present], shp_map = shp_map[active_present],
      title = if (is_cal_tier) "B. Calibrated Lamina Size Distribution" else "B. Uncalibrated Lamina Size Distribution",
      subtitle = "Median, IQR & 10th to 90th percentile interval", x_lbl = x_size_lbl, sort_by_median = FALSE
    ) + .theme_open_04a(base_size = 10.9) + ggplot2::theme(legend.position = "none")
  }

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_04a <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = grp_info$leg_title, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L))
  } else NULL
  ord_key_04a <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_a, is_high_n = is_high_n, has_contours = FALSE) else NULL
  bot_strip <- if (!is.null(leg_04a) && !is.null(ord_key_04a)) (leg_04a / ord_key_04a) + patchwork::plot_layout(heights = c(max(0.82, 0.28 * n_leg_rows), 0.24)) else if (!is.null(leg_04a)) leg_04a else ord_key_04a
  bot_h <- 0.18 + 0.062 * n_leg_rows
  top_04a <- (p_reg | p_rhs) + patchwork::plot_layout(widths = c(1.18, 1.0))
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, ": Multivariate Foliar Allometry & Ontogenetic Scaling Audit", bold_all = TRUE)
  } else "Multivariate Foliar Allometry & Ontogenetic Scaling Audit"

  plate_04a <- (if (!is.null(bot_strip)) (top_04a / bot_strip) + patchwork::plot_layout(heights = c(1.0, bot_h)) else top_04a) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  dyn_h <- max(7.8, 5.6 + 0.16 * length(active_present) + 0.20 * n_leg_rows)
  save_packera_png_300(plate_04a, file.path(fdir, "fig04a_foliar_allometry_audit.png"), width = 14.8, height = dyn_h, also_copy_to = output_path)
}
