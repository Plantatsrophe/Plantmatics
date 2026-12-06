if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step04_figures.R
# Step 04 Canonical 300-DPI PNG Figures (RRPP Allometry, GMM/Student-t, CDA,
# Institutional Batch Quarantine, Multi-Organ Intervals & Sibling Confusion):
#   1. fig04a_foliar_allometry_audit.png
#   2. fig04b_gmm_cda_morphometrics.png
#   3. fig04c_ecoregion_and_batch_audit.png
#   4. fig04d_sibling_complex_confusion_and_organ_blocks.png (via step04d_diagnostic_figures.R)
# ==============================================================================

if (!exists("render_step04d_diagnostic_png", mode = "function")) {
  for (.s04d_p in c("scripts/figures/step04d_diagnostic_figures.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step04d_diagnostic_figures.R"))) {
    if (!is.na(.s04d_p) && nzchar(.s04d_p) && file.exists(.s04d_p)) { source(.s04d_p); break }
  }
}

render_step04_allometry_png <- function(sub_df, r2_size = 0.0, p_size = 1.0, r2_int = 0.0,
                                        output_path = "outputs/figures/fig04a_foliar_allometry_audit.png",
                                        p_int = 1.0, pairwise_df = NULL,
                                        r2_within = NA_real_, p_within = NA_real_,
                                        scale_tier = "verified_ruler", corrected = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(dirname(output_path), output_path) else dirname(output_path)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(sub_df, stringsAsFactors = FALSE)
  if ("morph_tier_source" %in% names(df)) { bm04a <- is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")); if (any(bm04a)) df <- df[bm04a, , drop = FALSE] }
  if (nrow(df) == 0L) return(invisible(""))
  df$plot_group <- resolve_plot_group_labels(df)
  active_groups <- sort(unique(df$plot_group[!is.na(df$plot_group) & nzchar(df$plot_group) & df$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- sort(unique(df$plot_group[!is.na(df$plot_group) & nzchar(df$plot_group)]))
  df <- df[df$plot_group %in% active_groups, , drop = FALSE]
  pal_map <- get_combinatorial_palette_r(active_groups); shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  lbl_exprs <- format_icn_label_vec(active_groups, abbreviate_genus = (length(active_groups) > 5L), counts_map = table(df$plot_group))
  names(lbl_exprs) <- active_groups

  df$cs_x <- suppressWarnings(as.numeric(df$log_centsize))
  y_cand <- if ("PC1_raw" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$PC1_raw))))) "PC1_raw" else if ("PC1" %in% names(df)) "PC1" else "solidity"
  df$shape_y <- suppressWarnings(as.numeric(df[[y_cand]]))
  sub_a <- df[is.finite(df$cs_x) & is.finite(df$shape_y), , drop = FALSE]

  tier_chr <- if (is.null(scale_tier) || length(scale_tier) == 0L || is.na(scale_tier[1L]) || !nzchar(trimws(as.character(scale_tier)[1L]))) "verified_ruler" else trimws(as.character(scale_tier)[1L])
  is_cal_tier <- identical(tier_chr, "verified_ruler")
  x_size_lbl <- if (is_cal_tier) expression(log[10]("Centroid Size [mm]")) else "log(Centroid Size) [uncalibrated]"
  within_tag <- if (is.finite(r2_within)) sprintf("Within-taxon R2 = %.3f (p = %.3g) | ", r2_within, ifelse(is.finite(p_within), p_within, 1.0)) else ""
  retained_tag <- if (isTRUE(corrected)) "allometry-adjusted retained" else "raw harmonics retained"
  sub_stats <- sprintf("%sSize R2 = %.3f (p = %.3g) | Size x Taxon R2 = %.3f (p = %.3g; %s)\nScale tier: %s | Decision: %s",
                       within_tag, ifelse(is.finite(r2_size), r2_size, 0.0), ifelse(is.finite(p_size), p_size, 1.0),
                       ifelse(is.finite(r2_int), r2_int, 0.0), ifelse(is.finite(p_int), p_int, 1.0),
                       ifelse(!is.finite(p_int) || p_int > 0.05, "homogeneous slopes", "heterogeneous slopes"),
                       tier_chr, retained_tag)

  is_high_n <- nrow(sub_a) > PACKERA_HIGH_N_THRESHOLD
  p_reg <- ggplot2::ggplot(sub_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y))
  if (is_high_n) {
    if (nrow(sub_a) >= 25L && stats::sd(sub_a$cs_x) > 1e-8 && stats::sd(sub_a$shape_y) > 1e-8) {
      p_reg <- p_reg + ggplot2::stat_density_2d(color = "#CBD5E1", linewidth = 0.28, bins = 7L, alpha = 0.65, show.legend = FALSE)
    }
    g_cnts_a <- table(sub_a$plot_group)
    big_g_a <- names(g_cnts_a)[as.integer(g_cnts_a) >= 20L]
    sm_g_a <- names(g_cnts_a)[as.integer(g_cnts_a) < 20L & as.integer(g_cnts_a) >= 4L]
    if (length(big_g_a) > 0L) {
      p_reg <- p_reg + ggplot2::geom_smooth(data = sub_a[sub_a$plot_group %in% big_g_a, , drop = FALSE], ggplot2::aes(color = .data$plot_group, fill = .data$plot_group), method = "lm", formula = y ~ x, se = TRUE, alpha = 0.11, linewidth = 0.85, show.legend = FALSE)
    }
    if (length(sm_g_a) > 0L) {
      p_reg <- p_reg + ggplot2::geom_smooth(data = sub_a[sub_a$plot_group %in% sm_g_a, , drop = FALSE], ggplot2::aes(color = .data$plot_group), method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", linewidth = 0.65, show.legend = FALSE)
    }
    cent_a <- stats::aggregate(cbind(cs_x, shape_y) ~ plot_group, data = sub_a, FUN = stats::median)
    cent_a$lbl <- abbreviate_icn_taxon(cent_a$plot_group, abbreviate_genus = TRUE)
    p_reg <- p_reg +
      ggplot2::geom_point(data = cent_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y), shape = 16L, size = 3.8, color = "white", inherit.aes = FALSE) +
      ggplot2::geom_point(data = cent_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y, color = .data$plot_group, shape = .data$plot_group), size = 3.0, stroke = 1.2, fill = NA, inherit.aes = FALSE) +
      ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
      ggplot2::scale_fill_manual(values = pal_map, guide = "none") +
      ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group")
    if (nrow(cent_a) >= 2L) p_reg <- add_centroid_repel_labels_gg(p_reg, cent_a, "cs_x", "shape_y", "lbl", color_col = "plot_group", size = 2.6)
    xlims_a <- robust_quantile_limits_r(sub_a$cs_x, probs = c(0.01, 0.99), pad_frac = 0.08)
    ylims_a <- robust_quantile_limits_r(sub_a$shape_y, probs = c(0.01, 0.99), pad_frac = 0.10)
    if (!is.null(xlims_a) && !is.null(ylims_a)) p_reg <- p_reg + ggplot2::coord_cartesian(xlim = xlims_a, ylim = ylims_a)
  } else {
    p_reg <- p_reg +
      ggplot2::geom_point(ggplot2::aes(color = .data$plot_group, shape = .data$plot_group), size = 2.3, stroke = 0.85, alpha = 0.80, fill = NA) +
      ggplot2::geom_smooth(ggplot2::aes(color = .data$plot_group), method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.78, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
      ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group")
  }
  p_reg <- p_reg + theme_packera_pub(base_size = 9.2) +
    ggplot2::labs(title = if (is_cal_tier) "A. Foliar Allometry Trajectories (Ruler-Calibrated)" else sprintf("A. Foliar Allometry Trajectories (%s)", gsub("_", " ", tier_chr)),
                  subtitle = sub_stats, x = x_size_lbl, y = sprintf("Primary Foliar Shape (%s)", y_cand))
  p_reg <- add_nomenclatural_type_layer_gg(p_reg, sub_a, "cs_x", "shape_y") + ggplot2::theme(legend.position = "none")

  # Panel B: Weighted Within-Taxon Allometric Slope Forest Plot
  sub_a$.wt_a <- if ("eff_weight" %in% names(sub_a)) suppressWarnings(as.numeric(sub_a$eff_weight)) else if ("authority_weight" %in% names(sub_a)) suppressWarnings(as.numeric(sub_a$authority_weight)) else rep(1.0, nrow(sub_a))
  sub_a$.wt_a[!is.finite(sub_a$.wt_a) | sub_a$.wt_a <= 0.0] <- 1.0
  slope_rows <- lapply(active_groups, function(g) {
    sg <- sub_a[sub_a$plot_group == g, , drop = FALSE]
    if (nrow(sg) < 6L || stats::sd(sg$cs_x) < 1e-6) return(NULL)
    fit_g <- tryCatch(stats::lm(shape_y ~ cs_x, data = sg, weights = sg$.wt_a), error = function(e) NULL)
    if (is.null(fit_g)) return(NULL)
    sm <- tryCatch(summary(fit_g)$coefficients, error = function(e) NULL)
    if (is.null(sm) || nrow(sm) < 2L || any(!is.finite(sm[2L, 1:2]))) return(NULL)
    data.frame(group = g, n = nrow(sg), beta = sm[2L, 1L], se = sm[2L, 2L],
               lo = sm[2L, 1L] - 1.96 * sm[2L, 2L], hi = sm[2L, 1L] + 1.96 * sm[2L, 2L], stringsAsFactors = FALSE)
  })
  slope_rows <- slope_rows[!vapply(slope_rows, is.null, logical(1))]
  p_rhs <- if (length(slope_rows) >= 2L) {
    sdf <- do.call(rbind, slope_rows)
    sdf <- sdf[order(sdf$beta, decreasing = FALSE), , drop = FALSE]
    sdf$group <- factor(sdf$group, levels = sdf$group)
    pooled_beta <- tryCatch(stats::coef(stats::lm(shape_y ~ cs_x + plot_group, data = sub_a, weights = sub_a$.wt_a))[["cs_x"]], error = function(e) NA_real_)
    p_f <- ggplot2::ggplot(sdf, ggplot2::aes(y = .data$group, color = .data$group)) +
      ggplot2::geom_vline(ggplot2::aes(xintercept = 0, linetype = "Null Slope (0)"), color = "#64748B", linewidth = 0.6)
    if (is.finite(pooled_beta)) p_f <- p_f + ggplot2::geom_vline(ggplot2::aes(xintercept = pooled_beta, linetype = "Pooled Within-Taxon Slope"), color = "#D55E00", linewidth = 0.65)
    p_f +
      ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, yend = .data$group), linewidth = 1.25, alpha = 0.85, lineend = "round") +
      ggplot2::geom_point(ggplot2::aes(x = .data$beta), shape = 21L, fill = "white", size = 2.6, stroke = 1.2) +
      ggplot2::scale_color_manual(values = pal_map, guide = "none") +
      ggplot2::scale_linetype_manual(values = c("Null Slope (0)" = "dotted", "Pooled Within-Taxon Slope" = "dashed"), name = NULL) +
      ggplot2::guides(linetype = ggplot2::guide_legend(override.aes = list(color = c("#64748B", "#D55E00")[seq_len(1L + is.finite(pooled_beta))]))) +
      ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE)) +
      theme_packera_pub(base_size = 9.2) + ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(
        title = "B. Within-Taxon Allometric Slopes (Beta +/- 95% CI)",
        subtitle = if (is.finite(pooled_beta)) sprintf("Pooled within-taxon slope = %+.3f (dot = estimate, bar = 95%% CI)", pooled_beta) else "Per-taxon OLS shape-on-size slope estimates",
        x = sprintf("Allometric Slope (Delta %s per log10 Size)", y_cand), y = NULL
      )
  } else {
    build_clean_1d_interval_gg(
      sub_a, val_col = "cs_x", group_col = "plot_group", pal_map = pal_map, shp_map = shp_map,
      title = if (is_cal_tier) "B. Calibrated Lamina Size Distribution" else "B. Uncalibrated Lamina Size Distribution",
      subtitle = "Median, IQR & 10-90% percentile interval", x_lbl = x_size_lbl, sort_by_median = FALSE
    )
  }

  leg_04a <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_groups, pal_map, shp_map = shp_map, counts_map = table(df$plot_group), title = "Taxon / Group", direction = "vertical")
  } else NULL
  plate_04a <- if (!is.null(leg_04a)) {
    (p_reg | leg_04a | p_rhs) + patchwork::plot_layout(widths = c(1.18, 0.38, 1.0)) +
      patchwork::plot_annotation(title = "Step 04: Multivariate Foliar Allometry & Ontogenetic Scaling Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2)))
  } else {
    (p_reg | p_rhs) + patchwork::plot_layout(widths = c(1.22, 1.0)) +
      patchwork::plot_annotation(title = "Step 04: Multivariate Foliar Allometry & Ontogenetic Scaling Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2)))
  }
  save_packera_png_300(plate_04a, file.path(fdir, "fig04a_foliar_allometry_audit.png"), width = 15.0, height = max(6.4, 4.2 + 0.24 * length(active_groups)), also_copy_to = output_path)
}

render_step04_gmm_cda_png <- function(audit_df, cda_res = NULL, gmm_res = NULL,
                                      output_path = "outputs/figures/fig04b_gmm_cda_morphometrics.png", feature_cols = NULL, manova_res = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(dirname(output_path), output_path) else dirname(output_path)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  if ("morph_tier_source" %in% names(df)) { bm04b <- is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")); if (any(bm04b)) df <- df[bm04b, , drop = FALSE] }
  if (nrow(df) == 0L) return(invisible(""))
  df$plot_group <- resolve_plot_group_labels(df, cda_res = cda_res, gmm_res = gmm_res)
  active_groups <- sort(unique(df$plot_group[!is.na(df$plot_group) & nzchar(df$plot_group) & df$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- unique(df$plot_group)
  df <- df[df$plot_group %in% active_groups, , drop = FALSE]

  pal_map <- get_combinatorial_palette_r(active_groups); shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  lbl_exprs <- format_icn_label_vec(active_groups, abbreviate_genus = (length(active_groups) > 5L), counts_map = table(df$plot_group))
  names(lbl_exprs) <- active_groups
  manova_sub <- if (!is.null(manova_res) && exists("format_manova_pillai_subtitle", mode = "function")) format_manova_pillai_subtitle(manova_res, group_pattern = "Species|Morphotype") else ""
  if (length(manova_sub) != 1L || is.na(manova_sub)) manova_sub <- ""

  # Panel A: Unsupervised GMM + Student-t ECM Consensus Selection Curve
  bic_tb <- if (!is.null(gmm_res) && is.data.frame(gmm_res$bic_table)) gmm_res$bic_table else data.frame(K = 1:3, BIC = c(-10, -8, -12), Delta_BIC_prev = c(0, 2, -4), Two_Delta_BIC = c(0, 2, -2))
  bic_tb$K_num <- suppressWarnings(as.numeric(bic_tb$K))
  bic_tb <- bic_tb[order(bic_tb$K_num), , drop = FALSE]
  bic_tb$y_val <- if ("Delta_BIC_prev" %in% names(bic_tb) && any(is.finite(suppressWarnings(as.numeric(bic_tb$Delta_BIC_prev))))) {
    suppressWarnings(as.numeric(bic_tb$Delta_BIC_prev))
  } else if ("BIC" %in% names(bic_tb) && nrow(bic_tb) >= 2L) c(0.0, diff(suppressWarnings(as.numeric(bic_tb$BIC)))) else if ("Two_Delta_BIC" %in% names(bic_tb)) suppressWarnings(as.numeric(bic_tb$Two_Delta_BIC)) else rep(0.0, nrow(bic_tb))
  bic_tb$y_val[!is.finite(bic_tb$y_val)] <- 0.0
  best_k <- if (!is.null(gmm_res) && !is.null(gmm_res$best_k) && is.finite(gmm_res$best_k)) as.integer(gmm_res$best_k) else 1L
  opt_k_raw <- if ("optimal_K_raw" %in% names(bic_tb) && any(is.finite(suppressWarnings(as.numeric(bic_tb$optimal_K_raw))))) as.integer(stats::na.omit(suppressWarnings(as.numeric(bic_tb$optimal_K_raw)))[1L]) else best_k
  opt_k_mrg <- if ("optimal_K_merged" %in% names(bic_tb) && any(is.finite(suppressWarnings(as.numeric(bic_tb$optimal_K_merged))))) as.integer(stats::na.omit(suppressWarnings(as.numeric(bic_tb$optimal_K_merged)))[1L]) else best_k
  is_stepped_down <- is.finite(opt_k_raw) && is.finite(opt_k_mrg) && (opt_k_raw > opt_k_mrg)
  idx_k2 <- which(is.finite(bic_tb$K_num) & bic_tb$K_num == 2)[1L]
  dicl_k2 <- if (!is.na(idx_k2) && "Delta_ICL_vs_Null" %in% names(bic_tb)) suppressWarnings(as.numeric(bic_tb$Delta_ICL_vs_Null[idx_k2])) else NA_real_
  boot_p2 <- if (!is.na(idx_k2) && "Boot_LRT_P_K1_vs_K2" %in% names(bic_tb)) suppressWarnings(as.numeric(bic_tb$Boot_LRT_P_K1_vs_K2[idx_k2])) else NA_real_
  st_k <- if (!is.null(gmm_res) && !is.null(gmm_res$student_t_gmm_k) && is.finite(gmm_res$student_t_gmm_k)) as.integer(gmm_res$student_t_gmm_k) else if ("student_t_gmm_k" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$student_t_gmm_k))))) as.integer(stats::na.omit(suppressWarnings(as.numeric(df$student_t_gmm_k)))[1L]) else NA_integer_
  st_bic <- if (!is.null(gmm_res) && !is.null(gmm_res$student_t_2dbic) && is.finite(gmm_res$student_t_2dbic)) as.numeric(gmm_res$student_t_2dbic) else if ("student_t_2dbic" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$student_t_2dbic))))) stats::na.omit(suppressWarnings(as.numeric(df$student_t_2dbic)))[1L] else NA_real_

  icl_bits <- c(if (is_stepped_down) sprintf("K_raw=%d->K*=%d", opt_k_raw, opt_k_mrg) else NULL,
                if (is.finite(dicl_k2)) sprintf("dICL(K=2)=%.1f", dicl_k2) else NULL,
                if (is.finite(boot_p2)) sprintf("Boot p=%.3f", boot_p2) else NULL,
                if (is.finite(st_k)) sprintf("Student-t K=%d (2dBIC=%.0f)", st_k, ifelse(is.finite(st_bic), st_bic, 0.0)) else NULL)
  bic_sub <- paste(c("Kass & Raftery 2*Delta*BIC (>=6 strong, >=10 decisive)", if (length(icl_bits) > 0L) paste(icl_bits, collapse = " | ") else NULL), collapse = "\n")

  p_bic <- ggplot2::ggplot(bic_tb, ggplot2::aes(x = .data$K_num, y = .data$y_val)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid", color = "#9CA3AF", linewidth = 0.45) +
    ggplot2::geom_hline(ggplot2::aes(yintercept = 10, color = "Decisive BIC (>=10)", linetype = "Decisive BIC (>=10)"), linewidth = 0.55) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = best_k, color = "Selected K*", linetype = "Selected K*"), linewidth = 0.7) +
    ggplot2::geom_line(ggplot2::aes(color = "Stepwise 2*Delta BIC", linetype = "Stepwise 2*Delta BIC"), linewidth = 0.85) +
    ggplot2::geom_point(shape = 1L, size = 2.6, stroke = 0.95, color = "#0072B2") +
    ggplot2::scale_x_continuous(breaks = unique(as.integer(bic_tb$K_num))) +
    ggplot2::scale_color_manual(values = c("Stepwise 2*Delta BIC" = "#1F2937", "Selected K*" = "#0072B2", "Decisive BIC (>=10)" = "#D55E00"), name = NULL) +
    ggplot2::scale_linetype_manual(values = c("Stepwise 2*Delta BIC" = "solid", "Selected K*" = "dashed", "Decisive BIC (>=10)" = "dashed"), name = NULL) +
    theme_packera_pub(base_size = 9.2) + ggplot2::theme(legend.position = "bottom") +
    ggplot2::labs(title = if (is_stepped_down) sprintf("A. Unsupervised GMM + Student-t Consensus (K_raw=%d -> K*=%d)", opt_k_raw, best_k) else sprintf("A. Unsupervised GMM + Student-t Consensus (K* = %d)", best_k),
                  subtitle = bic_sub, x = "Number of Mixture Components (K)", y = "Stepwise 2 * Delta BIC (vs. K - 1)")

  # Panel B: Adaptive High-N Shrinkage CDA Ordination + Trait Loading Vectors
  has_can1 <- "can1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$can1)))) >= 3L
  has_can2 <- "can2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$can2)))) >= 3L
  has_pc1 <- "PC1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$PC1)))) >= 3L
  has_pc2 <- "PC2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$PC2)))) >= 3L
  has_ect1 <- "ECT_PC1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$ECT_PC1)))) >= 3L
  has_ect2 <- "ECT_PC2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$ECT_PC2)))) >= 3L
  c1 <- if (has_can1) suppressWarnings(as.numeric(df$can1)) else if (has_pc1) suppressWarnings(as.numeric(df$PC1)) else if (has_ect1) suppressWarnings(as.numeric(df$ECT_PC1)) else rep(NA_real_, nrow(df))
  c2 <- if (has_can2) suppressWarnings(as.numeric(df$can2)) else if (has_pc2) suppressWarnings(as.numeric(df$PC2)) else if (has_ect2) suppressWarnings(as.numeric(df$ECT_PC2)) else rep(NA_real_, nrow(df))
  x_lbl_b <- if (has_can1) "Canonical Variate 1 (Can1)" else if (has_pc1) "Morphometric PC1" else "Topological ECT_PC1"
  y_lbl_b <- if (has_can2) "Canonical Variate 2 (Can2)" else if (has_pc2) "Morphometric PC2" else "Topological ECT_PC2"
  has_2d_can <- sum(is.finite(c1) & is.finite(c2)) >= 3L && isTRUE(stats::sd(c2, na.rm = TRUE) > 1e-6) && length(active_groups) >= 3L
  if (!has_2d_can && length(active_groups) != 2L && has_pc2 && sum(is.finite(c1) & is.finite(suppressWarnings(as.numeric(df$PC2)))) >= 3L) {
    c2 <- suppressWarnings(as.numeric(df$PC2)); y_lbl_b <- "Morphometric PC2"; has_2d_can <- TRUE
  }
  df$ord1 <- c1; df$ord2 <- c2
  loocv_val <- if (!is.null(cda_res) && "loocv_accuracy" %in% names(cda_res)) suppressWarnings(as.numeric(cda_res$loocv_accuracy[1L])) else if ("loocv_accuracy" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$loocv_accuracy))))) stats::median(suppressWarnings(as.numeric(df$loocv_accuracy)), na.rm = TRUE) else NA_real_
  sp_acc_b <- if ("morph_spatial_cv_acc" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$morph_spatial_cv_acc))))) stats::median(suppressWarnings(as.numeric(df$morph_spatial_cv_acc)), na.rm = TRUE) else NA_real_
  cda_sub <- paste(c(if (is.finite(loocv_val)) sprintf("Deme-blocked CDA = %.1f%%", 100.0 * loocv_val) else NULL,
                     if (is.finite(sp_acc_b)) sprintf("HGB+RDA Spatial CV = %.1f%%", 100.0 * sp_acc_b) else NULL,
                     if (nzchar(manova_sub)) manova_sub else NULL), collapse = " | ")
  cda_sub <- if (nzchar(cda_sub)) paste(strwrap(cda_sub, width = 70L), collapse = "\n") else "Ledoit-Wolf shrinkage CDA (density + 50% core contours + centroids)"

  p_cda <- if (length(active_groups) == 2L && sum(is.finite(df$ord1)) >= 3L && !has_2d_can) {
    sub_1d <- df[is.finite(df$ord1), , drop = FALSE]; sub_1d$.type_y <- -0.04
    p_1d <- ggplot2::ggplot(sub_1d, ggplot2::aes(x = .data$ord1, color = .data$plot_group)) +
      ggplot2::geom_density(linewidth = 0.9, fill = NA) +
      ggplot2::geom_hline(yintercept = 0, color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
      theme_packera_pub(base_size = 9.2) +
      ggplot2::labs(title = "B. Canonical Discriminant Density (G = 2)", subtitle = cda_sub, x = x_lbl_b, y = "Kernel Density")
    add_nomenclatural_type_layer_gg(p_1d, sub_1d, "ord1", ".type_y")
  } else {
    sub_2d <- df[is.finite(df$ord1) & is.finite(df$ord2), , drop = FALSE]
    p_base <- ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4)
    ad_cda <- add_adaptive_2d_layer_gg(p_base, sub_2d, "ord1", "ord2", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50)
    p_tmp <- ad_cda$plot + theme_packera_pub(base_size = 9.2) +
      ggplot2::labs(title = "B. Canonical Discriminant Morphospace", subtitle = cda_sub, x = x_lbl_b, y = y_lbl_b)
    p_tmp <- add_nomenclatural_type_layer_gg(p_tmp, sub_2d, "ord1", "ord2")
    apply_high_richness_legend_gg(p_tmp, length(active_groups))
  }

  # Panel C: Self-Mahalanobis D^2 / Open-Set Novelty Tail Audit (unique diagnostic; traits moved to fig04c)
  n_noise <- if ("is_confident_label_noise" %in% names(df)) sum(!is.na(df$is_confident_label_noise) & as.logical(df$is_confident_label_noise)) else 0L
  n_osr <- if ("open_set_novelty_p" %in% names(df)) sum(suppressWarnings(as.numeric(df$open_set_novelty_p)) < 0.01, na.rm = TRUE) else 0L
  d2_col <- intersect(c("self_morph_mahal_d2", "type_morph_mahal_d2", "min_congener_mahal_d2"), names(df))[1L]
  p_tail <- if (!is.na(d2_col) && sum(is.finite(suppressWarnings(as.numeric(df[[d2_col]])))) >= 5L) {
    d2_v <- suppressWarnings(as.numeric(df[[d2_col]]))
    ok_d2 <- is.finite(d2_v) & d2_v >= 0
    df_chi <- if ("self_morph_df" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$self_morph_df))))) stats::median(suppressWarnings(as.numeric(df$self_morph_df)), na.rm = TRUE) else 6.0
    df_chi <- max(1.0, df_chi); chi95 <- stats::qchisq(0.95, df = df_chi)
    d2_cap <- min(max(d2_v[ok_d2]), max(chi95 * 2.5, as.numeric(stats::quantile(d2_v[ok_d2], 0.98, na.rm = TRUE))))
    ggplot2::ggplot(data.frame(d2 = pmin(d2_v[ok_d2], d2_cap)), ggplot2::aes(x = .data$d2)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density), fill = "Voucher Histogram"), bins = 28L, color = "#334155", linewidth = 0.35) +
      ggplot2::geom_density(ggplot2::aes(color = "Kernel Density", linetype = "Kernel Density"), linewidth = 0.85) +
      ggplot2::geom_vline(ggplot2::aes(xintercept = chi95, color = "95% chi2 Envelope", linetype = "95% chi2 Envelope"), linewidth = 0.75) +
      ggplot2::annotate("label", x = chi95, y = Inf, vjust = 1.35, hjust = -0.05, label = sprintf("chi2_0.95 (df=%g) = %.1f", df_chi, chi95), size = 2.6, color = "#D55E00", fill = "white") +
      ggplot2::scale_fill_manual(values = c("Voucher Histogram" = "#E2E8F0"), name = NULL) +
      ggplot2::scale_color_manual(values = c("Kernel Density" = "#0072B2", "95% chi2 Envelope" = "#D55E00"), name = NULL) +
      ggplot2::scale_linetype_manual(values = c("Kernel Density" = "solid", "95% chi2 Envelope" = "dashed"), name = NULL) +
      theme_packera_pub(base_size = 9.2) + ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(title = "C. Self-Mahalanobis D^2 Envelope & OSR Tail Audit",
                    subtitle = sprintf("Outside 95%% = %d / %d | Label noise = %d | Open-set novelty (p<0.01) = %d", sum(d2_v[ok_d2] > chi95), sum(ok_d2), n_noise, n_osr),
                    x = sprintf("Squared Mahalanobis Distance (%s, capped at 98th %%ile)", gsub("_", " ", d2_col)), y = "Density")
  } else if ("gmm_uncertainty" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$gmm_uncertainty))))) {
    build_clean_1d_interval_gg(df, "gmm_uncertainty", "plot_group", pal_map, shp_map, title = "C. GMM Assignment Uncertainty by Group", subtitle = "Lower values indicate crisp unsupervised cluster membership", x_lbl = "GMM Posterior Uncertainty (1 - max P)")
  } else {
    ggplot2::ggplot() + theme_packera_pub(base_size = 9.2) + ggplot2::labs(title = "C. Morphospace Envelope Tail Audit", subtitle = "Mahalanobis distance column unavailable")
  }

  # Panel D: Taxon x Unsupervised GMM Cluster Concordance Heatmap
  cl_vec <- if ("gmm_cluster" %in% names(df)) as.character(df$gmm_cluster) else rep("1", nrow(df))
  cl_vec[is.na(cl_vec) | !nzchar(cl_vec)] <- "Unassigned"
  tab_df <- as.data.frame(table(Taxon = df$plot_group, Cluster = paste0("G", cl_vec)), stringsAsFactors = FALSE)
  tab_df$Pct <- 100.0 * tab_df$Freq / stats::ave(tab_df$Freq, tab_df$Taxon, FUN = function(x) max(sum(x), 1L))
  tab_pos <- tab_df[tab_df$Freq > 0, , drop = FALSE]
  n_cl_u <- length(unique(tab_df$Cluster))
  if (nrow(tab_pos) > 0L) tab_pos$lbl <- if (length(active_groups) >= 10L && n_cl_u <= 8L) sprintf("%d (%.0f%%)", tab_pos$Freq, tab_pos$Pct) else sprintf("%d\n(%.0f%%)", tab_pos$Freq, tab_pos$Pct)
  pt <- ggplot2::ggplot(tab_df, ggplot2::aes(x = .data$Cluster, y = .data$Taxon, fill = .data$Pct)) + ggplot2::geom_tile(color = "white", linewidth = 0.45)
  if (nrow(tab_pos) > 0L) pt <- pt + ggplot2::geom_text(data = tab_pos, ggplot2::aes(x = .data$Cluster, y = .data$Taxon, label = .data$lbl), size = if (length(active_groups) >= 12L) 2.25 else 2.6, color = ifelse(tab_pos$Pct > 50, "#111827", "white"), inherit.aes = FALSE)
  p_cont <- pt + ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 100), name = "Row %") +
    ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE)) + theme_packera_pub(base_size = 9.2) +
    ggplot2::labs(title = "D. Taxon x Unsupervised GMM Cluster Concordance", subtitle = sprintf("Selected K* = %d (Confusion matrix & organ blocks on fig04d)", best_k), x = "Unsupervised Mixture Cluster", y = NULL)

  plate_04b <- ((p_bic | p_cda) / (p_tail | p_cont)) + patchwork::plot_layout(widths = c(1.0, 1.25), heights = c(1.05, 1.05)) +
    patchwork::plot_annotation(title = "Step 04: Unsupervised Mixture Consensus & Shrinkage Discriminant Ordination", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2)))
  save_packera_png_300(plate_04b, file.path(fdir, "fig04b_gmm_cda_morphometrics.png"), width = 14.2, height = max(10.0, 6.2 + 0.26 * length(active_groups)), also_copy_to = output_path)
}

render_step04_ecoregion_batch_png <- function(audit_df, eco_cda_res = NULL, gmm_res = NULL, figures_dir = "outputs/figures",
                                              manova_res = NULL, batch_csv = NULL, output_path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- as.character(figures_dir); dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  if ("morph_tier_source" %in% names(df)) { bm04b <- is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")); if (any(bm04b)) df <- df[bm04b, , drop = FALSE] }
  if (nrow(df) == 0L) return(invisible(""))

  sp_u <- sort(unique(df$species_standardized[!is.na(df$species_standardized) & nzchar(trimws(as.character(df$species_standardized))) & df$species_standardized != "Unknown"]))
  is_focal <- length(sp_u) <= 1L

  # Panel A: Institutional Herbarium Batch-Effect Audit (ANCOVA Partial R2 across traits + quarantine threshold)
  cand_b <- unique(c(batch_csv, file.path(dirname(fdir), "reports", "institutional_batch_effect_audit.csv"),
                     file.path(dirname(fdir), "reports", "batch_variance_audit.csv"),
                     "outputs/reports/institutional_batch_effect_audit.csv", "data/tables/batch_variance_audit.csv"))
  cand_b <- cand_b[!is.na(cand_b) & nzchar(cand_b) & file.exists(cand_b)]
  batch_df <- if (length(cand_b) > 0L) tryCatch(utils::read.csv(cand_b[1L], stringsAsFactors = FALSE), error = function(e) NULL) else NULL
  bdf <- data.frame()
  p_batch <- if (!is.null(batch_df) && nrow(batch_df) > 0L) {
    if ("Term" %in% names(batch_df) && any(batch_df$Term == "institutionCode", na.rm = TRUE)) batch_df <- batch_df[!is.na(batch_df$Term) & batch_df$Term == "institutionCode", , drop = FALSE]
    f_col <- intersect(c("Response", "Feature", "Variable", "trait", "Term"), names(batch_df))[1L]
    r2_col <- intersect(c("Partial_R2_Institution", "partial_eta_sq", "R_squared", "R2_Institution", "R2", "eta_sq"), names(batch_df))[1L]
    q_col <- intersect(c("p_value_bh", "p_adj_bh", "q_value_BH", "p_adj", "q_value", "p_value", "P_value"), names(batch_df))[1L]
    if (!is.na(f_col) && !is.na(r2_col)) {
      st_col <- intersect(c("Batch_Effect_Status", "status"), names(batch_df))[1L]
      b <- data.frame(feat = as.character(batch_df[[f_col]]), r2 = suppressWarnings(as.numeric(batch_df[[r2_col]])),
                      qval = if (!is.na(q_col)) suppressWarnings(as.numeric(batch_df[[q_col]])) else rep(1.0, nrow(batch_df)),
                      is_q = if (!is.na(st_col)) grepl("Quarantined", as.character(batch_df[[st_col]]), ignore.case = TRUE) else rep(FALSE, nrow(batch_df)),
                      stringsAsFactors = FALSE)
      b <- b[is.finite(b$r2) & !is.na(b$feat) & nzchar(b$feat), , drop = FALSE]
      b <- b[!duplicated(b$feat), , drop = FALSE]
      bdf <- utils::head(b[order(b$r2, decreasing = TRUE), , drop = FALSE], 20L)
    }
    if (nrow(bdf) > 0L) {
      bdf$sig <- ifelse(bdf$is_q | (!is.na(bdf$qval) & bdf$qval < 0.05 & bdf$r2 >= 0.05), "Quarantined / Flagged", "Clean (< Threshold)")
      bdf$feat_lbl <- if (exists("format_morph_trait_labels", mode = "function")) format_morph_trait_labels(bdf$feat) else bdf$feat
      bdf$feat_lbl <- factor(bdf$feat_lbl, levels = unique(bdf$feat_lbl[order(bdf$r2)]))
      ggplot2::ggplot(bdf, ggplot2::aes(x = .data$r2, y = .data$feat_lbl, color = .data$sig)) +
        ggplot2::geom_vline(xintercept = c(0.03, 0.05), linetype = c("dotted", "dashed"), color = c("#64748B", "#D55E00"), linewidth = 0.6) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$r2, y = .data$feat_lbl, yend = .data$feat_lbl), linewidth = 0.85) +
        ggplot2::geom_point(shape = 21L, fill = "white", size = 2.6, stroke = 1.1) +
        ggplot2::scale_color_manual(values = c("Clean (< Threshold)" = "#0072B2", "Quarantined / Flagged" = "#D55E00"), name = NULL) +
        theme_packera_pub(base_size = 9.0) + ggplot2::theme(legend.position = "bottom") +
        ggplot2::labs(title = "A. Institutional Herbarium Batch Quarantine Audit",
                      subtitle = "Taxon + ecoregion ANCOVA partial R2 (dotted=3% visual, dashed=5% physical)",
                      x = "Institutional Partial R2", y = NULL)
    } else ggplot2::ggplot() + theme_packera_pub() + ggplot2::labs(title = "A. Institutional Batch Audit")
  } else {
    empty_packera_panel_gg("A. Institutional Batch-Effect Audit", "Single-institution cohort\n(institutional batch variance N/A)")
  }

  # Panel B: Top 4 Non-Duplicated Physical Size / Base / Petiole Trait Intervals (Genus) OR Clean Top-8 Ecoregion Centroids (Focal)
  p_rhs <- if (is_focal) {
    bm04c <- if ("morph_tier_source" %in% names(df)) is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
    df_e <- if (any(bm04c)) df[bm04c, , drop = FALSE] else df
    eco_v <- if ("regional_group" %in% names(df_e)) gsub("_", " ", trimws(as.character(df_e$regional_group))) else rep("Unassigned", nrow(df_e))
    eco_v[is.na(eco_v) | !nzchar(eco_v) | eco_v == "NA"] <- "Unassigned"
    df_e$eco_group <- eco_v
    eco_sub <- df_e[df_e$eco_group != "Unassigned", , drop = FALSE]
    top_er <- names(utils::head(sort(table(eco_sub$eco_group), decreasing = TRUE), 8L))
    eco_sub <- eco_sub[eco_sub$eco_group %in% top_er, , drop = FALSE]
    eco_sub$ec1 <- if ("ecoregion_can1" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ecoregion_can1))))) suppressWarnings(as.numeric(eco_sub$ecoregion_can1)) else suppressWarnings(as.numeric(eco_sub$PC1))
    eco_sub$ec2 <- if ("ecoregion_can2" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ecoregion_can2))))) suppressWarnings(as.numeric(eco_sub$ecoregion_can2)) else suppressWarnings(as.numeric(eco_sub$PC2))
    eco_sub <- eco_sub[is.finite(eco_sub$ec1) & is.finite(eco_sub$ec2), , drop = FALSE]
    if (nrow(eco_sub) >= 4L && length(unique(eco_sub$eco_group)) >= 2L) {
      pal_e <- get_combinatorial_palette_r(sort(unique(eco_sub$eco_group))); shp_e <- get_combinatorial_hollow_shapes_r(sort(unique(eco_sub$eco_group)))
      ad_e <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), eco_sub, "ec1", "ec2", "eco_group", pal_e, shp_e, contour_level = 0.50, legend_name = "EPA Ecoregion")
      apply_high_richness_legend_gg(ad_e$plot + theme_packera_pub(base_size = 9.0) +
        ggplot2::labs(title = "B. Focal EPA Level III Ecoregion Structuring (Top 8)", subtitle = "Density + 50% core contours + regional centroids", x = "Ecoregion Can1 / PC1", y = "Ecoregion Can2 / PC2"), length(unique(eco_sub$eco_group)))
    } else {
      empty_packera_panel_gg("B. Focal Ecoregion Structuring", "Insufficient multi-ecoregion samples", text_size = 3.2)
    }
  } else {
    df$plot_group <- resolve_plot_group_labels(df)
    df <- df[!is.na(df$plot_group) & nzchar(df$plot_group) & df$plot_group != "Unknown", , drop = FALSE]
    bm04c <- if ("morph_tier_source" %in% names(df)) is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
    df_nd <- df; for (bc_nd in intersect(c("blade_width_mm", "basal_cordate_index", "petiole_to_blade_ratio", "blade_length_mm", "terminal_lobe_area_frac", "margin_serration_index"), names(df_nd))) df_nd[[bc_nd]][!bm04c] <- NA_real_
    pal_sp <- get_combinatorial_palette_r(sort(unique(df_nd$plot_group))); shp_sp <- get_combinatorial_hollow_shapes_r(sort(unique(df_nd$plot_group)))
    nondup_cands <- c("blade_width_mm", "basal_cordate_index", "petiole_to_blade_ratio", "plant_height_cm", "blade_length_mm", "terminal_lobe_area_frac", "margin_serration_index", "log1p_capitulum_count")
    avail_nd <- nondup_cands[vapply(nondup_cands, function(cc) cc %in% names(df_nd) && sum(is.finite(suppressWarnings(as.numeric(df_nd[[cc]])))) >= 5L, logical(1))]
    show_nd <- utils::head(avail_nd, 4L)
    lbl_nd <- if (exists("format_morph_trait_labels", mode = "function")) format_morph_trait_labels(show_nd) else gsub("_", " ", show_nd)
    p_nd_core <- build_clean_multifacet_1d_intervals_gg(
      df_nd, var_cols = show_nd, var_labels = lbl_nd, group_col = "plot_group", pal_map = pal_sp, shp_map = shp_sp,
      title = "B. Non-Duplicated Physical Size, Base & Petiole Traits",
      subtitle = "Calibrated median, IQR & 10-90% interval (outline/ECT/vestiture on fig02c/03b)",
      x_lbl = "Trait Value", ncol = 2L
    )
    ik_leg <- if (exists("build_interval_key_legend_gg", mode = "function")) build_interval_key_legend_gg("Interval Key") else NULL
    if (!is.null(ik_leg)) (p_nd_core / ik_leg) + patchwork::plot_layout(heights = c(1.0, 0.08)) else p_nd_core
  }

  plate_04c <- (p_batch | p_rhs) + patchwork::plot_layout(widths = c(0.92, 1.25)) +
    patchwork::plot_annotation(title = "Step 04: Institutional Batch Quarantine & Multi-Organ Diagnostic Intervals", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2)))
  save_packera_png_300(plate_04c, file.path(fdir, "fig04c_ecoregion_and_batch_audit.png"), width = 14.4, height = max(7.2, 4.6 + 0.25 * max(length(sp_u), nrow(bdf))), also_copy_to = output_path)
}
