if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step04b_gmm_cda_panels.R
# Step 04 Plate 04B (`fig04b_gmm_cda_morphometrics.png`):
#   Unsupervised GMM + Student-t ECM BIC/ICL consensus, shrinkage CDA ordination,
#   unclamped Mahalanobis D^2 / Mondrian OSR tail audit, and Taxon or Ecoregion
#   x GMM concordance matrix. Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.resolve_cda_axis_pct_04b <- function(df, cda_res = NULL, grp_col = "plot_group") {
  for (k in c("var_explained", "pct_var", "prop_trace", "can_var_pct")) {
    if (is.list(cda_res) && !is.null(cda_res[[k]])) {
      v <- suppressWarnings(as.numeric(cda_res[[k]]))
      v <- v[is.finite(v) & v > 0]
      if (length(v) >= 1L) return(if (sum(v) <= 1.05) 100.0 * v else v)
    }
  }
  if (is.list(cda_res) && !is.null(cda_res$eigenvalues)) {
    ev <- suppressWarnings(as.numeric(cda_res$eigenvalues))
    ev <- ev[is.finite(ev) & ev > 0]
    if (length(ev) >= 1L) return(100.0 * ev / sum(ev))
  }
  can_cols <- grep("^can[0-9]+$", names(df), value = TRUE)
  if (length(can_cols) >= 2L && (grp_col %in% names(df))) {
    can_cols <- can_cols[order(as.integer(sub("^can", "", can_cols)))]
    bg_ss <- vapply(can_cols, function(cc) {
      xv <- suppressWarnings(as.numeric(df[[cc]])); gv <- as.character(df[[grp_col]])
      ok <- is.finite(xv) & !is.na(gv) & nzchar(gv)
      if (sum(ok) < 5L || length(unique(gv[ok])) < 2L) return(0.0)
      gm <- mean(xv[ok]); sum(tapply(xv[ok], gv[ok], function(z) length(z) * (mean(z) - gm)^2))
    }, numeric(1))
    if (sum(bg_ss) > 1e-9) return(100.0 * bg_ss / sum(bg_ss))
  }
  numeric(0)
}

render_step04_gmm_cda_png <- function(audit_df, cda_res = NULL, gmm_res = NULL,
                                      output_path = "outputs/figures/fig04b_gmm_cda_morphometrics.png", feature_cols = NULL, manova_res = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(dirname(output_path), output_path) else dirname(output_path)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  if ("morph_tier_source" %in% names(df)) {
    bm04b <- is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive"))
    if (any(bm04b)) df <- df[bm04b, , drop = FALSE]
  }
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
  manova_sub <- gsub("p = 0\\.00e\\+00", "P < 0.0001", manova_sub)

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

  icl_bits <- c(if (is_stepped_down) sprintf("K_raw = %d \u2192 K* = %d", opt_k_raw, opt_k_mrg) else NULL,
                if (is.finite(dicl_k2)) sprintf("\u0394ICL(K=2) = %.1f", dicl_k2) else NULL,
                if (is.finite(boot_p2)) format_pub_pvalue_r(boot_p2, prefix = "Boot P") else NULL,
                if (is.finite(st_k)) sprintf("Student-t K = %d (2\u0394BIC = %.0f)", st_k, ifelse(is.finite(st_bic), st_bic, 0.0)) else NULL)
  bic_sub <- paste(c("Kass & Raftery 2\u0394BIC (\u2265 6 strong, \u2265 10 decisive)", if (length(icl_bits) > 0L) paste(icl_bits, collapse = " | ") else NULL), collapse = "\n")

  p_bic <- ggplot2::ggplot(bic_tb, ggplot2::aes(x = .data$K_num, y = .data$y_val)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid", color = "#9CA3AF", linewidth = 0.45) +
    ggplot2::geom_hline(ggplot2::aes(yintercept = 10, color = "Decisive 2\u0394BIC (\u2265 10)", linetype = "Decisive 2\u0394BIC (\u2265 10)"), linewidth = 0.6) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = best_k, color = "Selected K*", linetype = "Selected K*"), linewidth = 0.75) +
    ggplot2::geom_line(ggplot2::aes(color = "Stepwise 2\u0394BIC", linetype = "Stepwise 2\u0394BIC"), linewidth = 0.9) +
    ggplot2::geom_point(shape = 1L, size = 2.7, stroke = 1.0, color = "#0072B2") +
    ggplot2::scale_x_continuous(breaks = unique(as.integer(bic_tb$K_num))) +
    ggplot2::scale_color_manual(values = c("Stepwise 2\u0394BIC" = "#1F2937", "Selected K*" = "#0072B2", "Decisive 2\u0394BIC (\u2265 10)" = "#D55E00"), name = NULL) +
    ggplot2::scale_linetype_manual(values = c("Stepwise 2\u0394BIC" = "solid", "Selected K*" = "dashed", "Decisive 2\u0394BIC (\u2265 10)" = "dashed"), name = NULL) +
    theme_packera_pub(base_size = 11.2) + ggplot2::theme(legend.position = "bottom") +
    ggplot2::labs(title = if (is_stepped_down) sprintf("A. Unsupervised GMM + Student-t Consensus (K_raw = %d \u2192 K* = %d)", opt_k_raw, best_k) else sprintf("A. Unsupervised GMM + Student-t Consensus (K* = %d)", best_k),
                  subtitle = bic_sub, x = "Number of Mixture Components (K)", y = "Stepwise 2\u0394BIC (vs. K - 1)")

  # Panel B: Adaptive High-N Shrinkage CDA Ordination
  has_can1 <- "can1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$can1)))) >= 3L
  has_can2 <- "can2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$can2)))) >= 3L
  has_pc1 <- "PC1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$PC1)))) >= 3L
  has_pc2 <- "PC2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$PC2)))) >= 3L
  has_ect1 <- "ECT_PC1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$ECT_PC1)))) >= 3L
  has_ect2 <- "ECT_PC2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$ECT_PC2)))) >= 3L
  c1 <- if (has_can1) suppressWarnings(as.numeric(df$can1)) else if (has_pc1) suppressWarnings(as.numeric(df$PC1)) else if (has_ect1) suppressWarnings(as.numeric(df$ECT_PC1)) else rep(NA_real_, nrow(df))
  c2 <- if (has_can2) suppressWarnings(as.numeric(df$can2)) else if (has_pc2) suppressWarnings(as.numeric(df$PC2)) else if (has_ect2) suppressWarnings(as.numeric(df$ECT_PC2)) else rep(NA_real_, nrow(df))
  can_pcts <- if (has_can1) .resolve_cda_axis_pct_04b(df, cda_res = cda_res, grp_col = "plot_group") else numeric(0)
  x_lbl_b <- if (has_can1) {
    if (length(can_pcts) >= 1L && is.finite(can_pcts[1L])) sprintf("Canonical Variate 1 (Can1, %.1f%%)", can_pcts[1L]) else "Canonical Variate 1 (Can1)"
  } else if (has_pc1) "Morphometric PC1" else "Topological ECT PC1"
  y_lbl_b <- if (has_can2) {
    if (length(can_pcts) >= 2L && is.finite(can_pcts[2L])) sprintf("Canonical Variate 2 (Can2, %.1f%%)", can_pcts[2L]) else "Canonical Variate 2 (Can2)"
  } else if (has_pc2) "Morphometric PC2" else "Topological ECT PC2"
  has_2d_can <- sum(is.finite(c1) & is.finite(c2)) >= 3L && isTRUE(stats::sd(c2, na.rm = TRUE) > 1e-6) && length(active_groups) >= 3L
  if (!has_2d_can && length(active_groups) != 2L && has_pc2 && sum(is.finite(c1) & is.finite(suppressWarnings(as.numeric(df$PC2)))) >= 3L) {
    c2 <- suppressWarnings(as.numeric(df$PC2)); y_lbl_b <- "Morphometric PC2"; has_2d_can <- TRUE
  }
  df$ord1 <- c1; df$ord2 <- c2
  loocv_val <- if (!is.null(cda_res) && "loocv_accuracy" %in% names(cda_res)) suppressWarnings(as.numeric(cda_res$loocv_accuracy[1L])) else if ("loocv_accuracy" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$loocv_accuracy))))) stats::median(suppressWarnings(as.numeric(df$loocv_accuracy)), na.rm = TRUE) else NA_real_
  sp_acc_b <- if ("morph_spatial_cv_acc" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$morph_spatial_cv_acc))))) stats::median(suppressWarnings(as.numeric(df$morph_spatial_cv_acc)), na.rm = TRUE) else NA_real_
  cda_bits <- c(if (is.finite(loocv_val)) sprintf("Deme-blocked CDA = %.1f%%", 100.0 * loocv_val) else NULL,
                if (is.finite(sp_acc_b)) sprintf("HGB+RDA Spatial CV = %.1f%%", 100.0 * sp_acc_b) else NULL,
                if (nzchar(manova_sub)) manova_sub else NULL)
  is_1d_g2 <- length(active_groups) == 2L && sum(is.finite(df$ord1)) >= 3L && !has_2d_can
  cda_sub <- if (length(cda_bits) > 0L) paste(strwrap(paste(cda_bits, collapse = " | "), width = 68L), collapse = "\n") else if (is_1d_g2) "1D canonical discriminant kernel density (G = 2 groups)" else "Ledoit-Wolf shrinkage CDA (density + 50% core contours + centroids)"

  ord_key_04b <- NULL
  p_cda <- if (is_1d_g2) {
    sub_1d <- df[is.finite(df$ord1), , drop = FALSE]; sub_1d$.type_y <- 0.0
    ord_key_04b <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_1d, is_high_n = FALSE) else NULL
    p_1d <- ggplot2::ggplot(sub_1d, ggplot2::aes(x = .data$ord1, color = .data$plot_group)) +
      ggplot2::geom_density(linewidth = 1.0, fill = NA) +
      ggplot2::geom_hline(yintercept = 0, color = "#9CA3AF", linewidth = 0.45) +
      ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
      theme_packera_pub(base_size = 11.2) +
      ggplot2::labs(title = "B. Canonical Discriminant Density (G = 2)", subtitle = cda_sub, x = x_lbl_b, y = "Kernel Density")
    add_nomenclatural_type_layer_gg(p_1d, sub_1d, "ord1", ".type_y")
  } else {
    sub_2d <- df[is.finite(df$ord1) & is.finite(df$ord2), , drop = FALSE]
    p_base <- ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.45) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.45)
    ad_cda <- add_adaptive_2d_layer_gg(p_base, sub_2d, "ord1", "ord2", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50, pad_frac = 0.10, overlay_types = TRUE)
    ord_key_04b <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_2d, is_high_n = ad_cda$is_high_n) else NULL
    p_tmp <- ad_cda$plot + theme_packera_pub(base_size = 11.2) +
      ggplot2::labs(title = "B. Canonical Discriminant Morphospace", subtitle = cda_sub, x = x_lbl_b, y = y_lbl_b)
    apply_high_richness_legend_gg(p_tmp, length(active_groups))
  }

  # Panel C: Unclamped Self-Mahalanobis D^2 / Mondrian OSR Tail Audit (clips viewport via coord_cartesian, never pmin!)
  n_noise <- if ("is_confident_label_noise" %in% names(df)) sum(!is.na(df$is_confident_label_noise) & as.logical(df$is_confident_label_noise)) else 0L
  n_osr <- if ("open_set_novelty_p" %in% names(df)) sum(suppressWarnings(as.numeric(df$open_set_novelty_p)) < 0.01, na.rm = TRUE) else 0L
  d2_col <- intersect(c("self_morph_mahal_d2", "type_morph_mahal_d2", "min_congener_mahal_d2"), names(df))[1L]
  p_tail <- if (!is.na(d2_col) && sum(is.finite(suppressWarnings(as.numeric(df[[d2_col]])))) >= 5L) {
    d2_v <- suppressWarnings(as.numeric(df[[d2_col]]))
    ok_d2 <- is.finite(d2_v) & d2_v >= 0
    d2_raw <- d2_v[ok_d2]
    df_chi <- if ("self_morph_df" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$self_morph_df))))) stats::median(suppressWarnings(as.numeric(df$self_morph_df)), na.rm = TRUE) else 6.0
    df_chi <- max(1.0, df_chi); chi95 <- stats::qchisq(0.95, df = df_chi)
    d2_cap <- min(max(d2_raw), max(chi95 * 2.5, as.numeric(stats::quantile(d2_raw, 0.985, na.rm = TRUE))))
    n_beyond <- sum(d2_raw > d2_cap)
    bw_d2 <- max((d2_cap / 28.0), 1e-4)
    p_t <- ggplot2::ggplot(data.frame(d2 = d2_raw), ggplot2::aes(x = .data$d2)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density), fill = "Voucher Histogram"), binwidth = bw_d2, boundary = 0, color = "#334155", linewidth = 0.35) +
      ggplot2::geom_density(ggplot2::aes(color = "Kernel Density", linetype = "Kernel Density"), linewidth = 0.9) +
      ggplot2::geom_vline(ggplot2::aes(xintercept = chi95, color = "95% \u03c7\u00b2 Envelope", linetype = "95% \u03c7\u00b2 Envelope"), linewidth = 0.8) +
      ggplot2::annotate("label", x = chi95, y = Inf, vjust = 1.35, hjust = -0.05, label = sprintf("\u03c7\u00b2(0.95, df=%g) = %.1f", df_chi, chi95), size = 3.0, color = "#D55E00", fill = "white") +
      ggplot2::coord_cartesian(xlim = c(0, d2_cap * 1.03)) +
      ggplot2::scale_fill_manual(values = c("Voucher Histogram" = "#E2E8F0"), name = NULL) +
      ggplot2::scale_color_manual(values = c("Kernel Density" = "#0072B2", "95% \u03c7\u00b2 Envelope" = "#D55E00"), name = NULL) +
      ggplot2::scale_linetype_manual(values = c("Kernel Density" = "solid", "95% \u03c7\u00b2 Envelope" = "dashed"), name = NULL) +
      theme_packera_pub(base_size = 11.2) + ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(title = "C. Self-Mahalanobis D\u00b2 Envelope & OSR Tail Audit",
                    subtitle = sprintf("Outside 95%% = %d / %d | Label noise = %d | Open-set novelty (P < 0.01) = %d", sum(d2_raw > chi95), length(d2_raw), n_noise, n_osr),
                    x = sprintf("Squared Mahalanobis Distance (%s)", humanize_trait_or_axis_label_r(d2_col)), y = "Density")
    if (n_beyond > 0L) {
      p_t <- p_t + ggplot2::annotate("label", x = d2_cap * 0.99, y = Inf, vjust = 1.35, hjust = 1.0, label = sprintf("%d tail outliers > %.1f", n_beyond, d2_cap), size = 2.9, color = "#475569", fill = "#F8FAFC")
    }
    p_t
  } else if ("gmm_uncertainty" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$gmm_uncertainty))))) {
    build_clean_1d_interval_gg(df, "gmm_uncertainty", "plot_group", pal_map, shp_map, title = "C. GMM Assignment Uncertainty by Group", subtitle = "Lower values indicate crisp unsupervised cluster membership", x_lbl = "GMM Posterior Uncertainty (1 - max P)")
  } else {
    ggplot2::ggplot() + theme_packera_pub(base_size = 11.2) + ggplot2::labs(title = "C. Morphospace Envelope Tail Audit", subtitle = "Mahalanobis distance column unavailable")
  }

  # Panel D: Taxon (or EPA Ecoregion in intraspecific Morphotype mode) x Unsupervised GMM Cluster Concordance
  cl_vec <- if ("gmm_cluster" %in% names(df)) as.character(df$gmm_cluster) else rep("1", nrow(df))
  cl_vec[is.na(cl_vec) | !nzchar(cl_vec)] <- "Unassigned"
  sp_u_d <- unique(df$species_standardized[!is.na(df$species_standardized) & nzchar(trimws(as.character(df$species_standardized))) & df$species_standardized != "Unknown"])
  is_taut_morph <- (length(sp_u_d) <= 1L) || all(grepl("^Morphotype_K[0-9]+$", active_groups))
  rg_raw <- if ("regional_group" %in% names(df)) gsub("_", " ", trimws(as.character(df$regional_group))) else rep("", nrow(df))
  rg_ok <- !is.na(rg_raw) & nzchar(rg_raw) & !(tolower(rg_raw) %in% c("na", "unknown", "unassigned"))
  use_eco_rows <- is_taut_morph && (length(unique(rg_raw[rg_ok])) >= 2L)
  if (use_eco_rows) {
    rg_use <- ifelse(rg_ok, rg_raw, "Unassigned Ecoregion")
    top_rg <- names(utils::head(sort(table(rg_use[rg_ok]), decreasing = TRUE), 8L))
    row_vec <- ifelse(rg_use %in% top_rg, rg_use, "Other Ecoregions")
    d_ttl <- "D. EPA Level III Ecoregion \u00d7 GMM Cluster Concordance"
    d_sub <- sprintf("Geographic structuring of selected K* = %d mixture components", best_k)
  } else {
    row_vec <- df$plot_group
    d_ttl <- "D. Taxon \u00d7 Unsupervised GMM Cluster Concordance"
    d_sub <- sprintf("Selected K* = %d (Confusion matrix & organ blocks on fig04d)", best_k)
  }
  tab_df <- as.data.frame(table(RowGrp = row_vec, Cluster = paste0("G", cl_vec)), stringsAsFactors = FALSE)
  tab_df$Pct <- 100.0 * tab_df$Freq / stats::ave(tab_df$Freq, tab_df$RowGrp, FUN = function(x) max(sum(x), 1L))
  tab_pos <- tab_df[tab_df$Freq > 0, , drop = FALSE]
  n_rows_d <- length(unique(tab_df$RowGrp)); n_cl_u <- length(unique(tab_df$Cluster))
  if (nrow(tab_pos) > 0L) tab_pos$lbl <- if (n_rows_d >= 10L && n_cl_u <= 8L) sprintf("%d (%.0f%%)", tab_pos$Freq, tab_pos$Pct) else sprintf("%d\n(%.0f%%)", tab_pos$Freq, tab_pos$Pct)
  pt <- ggplot2::ggplot(tab_df, ggplot2::aes(x = .data$Cluster, y = .data$RowGrp, fill = .data$Pct)) + ggplot2::geom_tile(color = "white", linewidth = 0.45)
  if (nrow(tab_pos) > 0L) pt <- pt + ggplot2::geom_text(data = tab_pos, ggplot2::aes(x = .data$Cluster, y = .data$RowGrp, label = .data$lbl), size = if (n_rows_d >= 12L) 2.75 else 3.15, color = ifelse(tab_pos$Pct > 50, "#111827", "white"), inherit.aes = FALSE)
  p_cont <- pt + ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 100), name = "Row %") +
    ggplot2::scale_y_discrete(labels = if (use_eco_rows) function(x) wrap_clean_label_r(x, width = 28L) else icn_discrete_labeller(abbreviate_genus = TRUE)) +
    theme_packera_pub(base_size = 11.2) +
    ggplot2::labs(title = d_ttl, subtitle = d_sub, x = "Unsupervised Mixture Cluster", y = NULL)

  plate_04b <- if (!is.null(ord_key_04b)) {
    ((p_bic | p_cda) / ord_key_04b / (p_tail | p_cont)) + patchwork::plot_layout(widths = c(1.0, 1.25), heights = c(1.05, 0.11, 1.05))
  } else {
    ((p_bic | p_cda) / (p_tail | p_cont)) + patchwork::plot_layout(widths = c(1.0, 1.25), heights = c(1.05, 1.05))
  }
  plate_04b <- plate_04b +
    patchwork::plot_annotation(title = "Step 04: Unsupervised Mixture Consensus & Shrinkage Discriminant Ordination",
                               theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
  save_packera_png_300(plate_04b, file.path(fdir, "fig04b_gmm_cda_morphometrics.png"), width = 14.4, height = max(10.4, 6.4 + 0.26 * max(length(active_groups), n_rows_d)), also_copy_to = output_path)
}
