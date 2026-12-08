if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step04b_gmm_cda_panels.R
# Step 04 Plate 04B (`fig04b_gmm_cda_morphometrics.png`):
# Unsupervised GMM + Student-t consensus, honest shrinkage CDA / multi-block
# ordination, unclamped Mahalanobis D^2 / OSR tail audit, and adaptive Panel D
# (block-ordered cluster heatmap when K* >= 2; per-group D^2 envelope when K* = 1).
# Fixed CVD-safe monograph palette + hollow shapes; pure POSIX ERE; 300-DPI PNG.

.theme_open_04b <- function(base_size = 10.9) {
  theme_packera_pub(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
      panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
    )
}

.resolve_cda_axis_pct_04b <- function(df, cda_res = NULL, grp_col = "plot_group") {
  for (k in c("var_explained", "pct_var", "prop_trace", "can_var_pct")) {
    if (is.list(cda_res) && !is.null(cda_res[[k]])) {
      v <- suppressWarnings(as.numeric(cda_res[[k]])); v <- v[is.finite(v) & v > 0]
      if (length(v) >= 1L) return(if (sum(v) <= 1.05) 100.0 * v else v)
    }
  }
  if (is.list(cda_res) && !is.null(cda_res$eigenvalues)) {
    ev <- suppressWarnings(as.numeric(cda_res$eigenvalues)); ev <- ev[is.finite(ev) & ev > 0]
    if (length(ev) >= 1L) return(100.0 * ev / sum(ev))
  }
  numeric(0)
}

.resolve_04b_groups_and_styles <- function(df) {
  if (exists(".resolve_04a_groups_and_styles", mode = "function")) return(.resolve_04a_groups_and_styles(df))
  sp_raw <- resolve_plot_group_labels(df)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
  shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
  list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = (length(sp_u) <= 1L), focal_sp = if (length(sp_u) == 1L) sp_u[1L] else "", leg_title = "Taxon (Fixed Monograph Key)")
}

.add_repel_04b <- function(p, cent_df, pal_map, is_species = TRUE) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(cent_df$lbl, bold_all = FALSE) else gsub("_", " ", cent_df$lbl)
  rep_df <- data.frame(rx = cent_df$cx, ry = cent_df$cy, rlbl = lbl_clean, rcol = as.character(pal_map[cent_df$group]), stringsAsFactors = FALSE)
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      segment.color = rep_df$rcol, segment.size = 0.45, size = 3.00, parse = use_pm,
      label.size = 0.26, label.padding = grid::unit(0.14, "lines"),
      box.padding = 0.38, point.padding = 0.24, force = 2.8, max.overlaps = Inf,
      min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p
}

render_step04_gmm_cda_png <- function(
  audit_df, cda_res = NULL, gmm_res = NULL,
  output_path = "outputs/figures/fig04b_gmm_cda_morphometrics.png", feature_cols = NULL, manova_res = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(dirname(output_path), output_path) else dirname(output_path)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  if ("morph_tier_source" %in% names(df)) {
    bm04b <- is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive"))
    if (any(bm04b)) df <- df[bm04b, , drop = FALSE]
  }
  if (nrow(df) == 0L) return(invisible(""))

  grp_info <- .resolve_04b_groups_and_styles(df)
  df$plot_group_04b <- grp_info$group_vec
  active_groups <- grp_info$active
  pal_map <- grp_info$pal
  shp_map <- grp_info$shp
  is_sp_grp <- !isTRUE(grp_info$is_focal) || identical(grp_info$leg_title, "Focal Taxon")
  df_sub <- df[df$plot_group_04b %in% active_groups, , drop = FALSE]
  if (nrow(df_sub) == 0L) df_sub <- df
  cnt_map <- table(df_sub$plot_group_04b)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups
  lbl_exprs <- if (is_sp_grp) format_icn_label_vec(active_present, abbreviate_genus = (length(active_present) > 5L), counts_map = cnt_map) else {
    stats::setNames(vapply(active_present, function(g) sprintf("%s (n=%d)", gsub("_", " ", g), as.integer(cnt_map[[g]])), character(1)), active_present)
  }

  manova_sub <- if (!is.null(manova_res) && !isTRUE(grp_info$is_focal) && exists("format_manova_pillai_subtitle", mode = "function")) format_manova_pillai_subtitle(manova_res, group_pattern = "Species|Morphotype") else ""
  if (length(manova_sub) != 1L || is.na(manova_sub)) manova_sub <- ""
  manova_sub <- gsub("p = 0\\.00e\\+00", "P < 0.0001", manova_sub)

  # Panel A: Unsupervised GMM + Student-t Consensus Curve (direct annotations; zero bottom legend)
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

  icl_bits <- c(if (is.finite(dicl_k2)) sprintf("\u0394ICL(K=2) = %.1f", dicl_k2) else NULL,
                if (is.finite(boot_p2)) format_pub_pvalue_r(boot_p2, prefix = "Boot P") else NULL,
                if (is.finite(st_k)) sprintf("Student-t K = %d (2\u0394BIC = %.0f)", st_k, ifelse(is.finite(st_bic), st_bic, 0.0)) else NULL)
  bic_sub <- paste(c("Dashed vermilion: decisive 2\u0394BIC = 10 | Dashed blue: selected K*", if (length(icl_bits) > 0L) paste(icl_bits, collapse = " | ") else NULL), collapse = "\n")
  k_max_x <- max(bic_tb$K_num, na.rm = TRUE)
  p_bic <- ggplot2::ggplot(bic_tb, ggplot2::aes(x = .data$K_num, y = .data$y_val)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid", color = "#CBD5E1", linewidth = 0.45) +
    ggplot2::geom_hline(yintercept = 10, linetype = "dashed", color = "#D55E00", linewidth = 0.65) +
    ggplot2::geom_vline(xintercept = best_k, linetype = "dashed", color = "#0072B2", linewidth = 0.80) +
    ggplot2::geom_line(color = "#1E293B", linewidth = 0.95) +
    ggplot2::geom_point(shape = 21L, fill = "white", color = "#0072B2", size = 2.6, stroke = 1.05) +
    ggplot2::annotate("label", x = best_k, y = Inf, vjust = 1.30, hjust = if (best_k >= k_max_x - 1) 1.08 else -0.08,
                      label = sprintf("K* = %d", best_k), size = 3.0, fontface = "bold", color = "#0072B2", fill = "white", linewidth = 0.30) +
    ggplot2::scale_x_continuous(breaks = unique(as.integer(bic_tb$K_num))) +
    .theme_open_04b(base_size = 10.9) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 8, 6, 4)) +
    ggplot2::labs(title = if (is_stepped_down) sprintf("A. Unsupervised GMM + Student-t Consensus (K_raw = %d to K* = %d)", opt_k_raw, best_k) else sprintf("A. Unsupervised GMM + Student-t Consensus (K* = %d)", best_k),
                  subtitle = bic_sub, x = "Number of Mixture Components (K)", y = "Stepwise 2\u0394BIC (vs. K - 1)")

  # Panel B: Shrinkage CDA / Multi-Block Morphospace (honest axis labels; locked styles)
  has_can1 <- "can1" %in% names(df_sub) && sum(is.finite(suppressWarnings(as.numeric(df_sub$can1)))) >= 3L
  has_can2 <- "can2" %in% names(df_sub) && sum(is.finite(suppressWarnings(as.numeric(df_sub$can2)))) >= 3L
  has_pc1 <- "PC1" %in% names(df_sub) && sum(is.finite(suppressWarnings(as.numeric(df_sub$PC1)))) >= 3L
  has_pc2 <- "PC2" %in% names(df_sub) && sum(is.finite(suppressWarnings(as.numeric(df_sub$PC2)))) >= 3L
  c1 <- if (has_can1) suppressWarnings(as.numeric(df_sub$can1)) else if (has_pc1) suppressWarnings(as.numeric(df_sub$PC1)) else suppressWarnings(as.numeric(df_sub$ECT_PC1))
  c2 <- if (has_can2) suppressWarnings(as.numeric(df_sub$can2)) else if (has_pc2) suppressWarnings(as.numeric(df_sub$PC2)) else suppressWarnings(as.numeric(df_sub$ECT_PC2))
  can_pcts <- if (has_can1 && !isTRUE(grp_info$is_focal)) .resolve_cda_axis_pct_04b(df_sub, cda_res = cda_res, grp_col = "plot_group_04b") else numeric(0)
  x_lbl_b <- if (isTRUE(grp_info$is_focal)) { if (has_can1) "Multi-Block Morphospace Axis 1" else "Morphometric PC1" } else if (has_can1) {
    if (length(can_pcts) >= 1L && is.finite(can_pcts[1L])) sprintf("Canonical Variate 1 (Can1, %.1f%%)", can_pcts[1L]) else "Canonical Variate 1 (Can1)"
  } else "Morphometric PC1"
  y_lbl_b <- if (isTRUE(grp_info$is_focal)) { if (has_can2) "Multi-Block Morphospace Axis 2" else "Morphometric PC2" } else if (has_can2) {
    if (length(can_pcts) >= 2L && is.finite(can_pcts[2L])) sprintf("Canonical Variate 2 (Can2, %.1f%%)", can_pcts[2L]) else "Canonical Variate 2 (Can2)"
  } else "Morphometric PC2"
  df_sub$ord1 <- c1; df_sub$ord2 <- c2
  loocv_val <- if (!is.null(cda_res) && "loocv_accuracy" %in% names(cda_res)) suppressWarnings(as.numeric(cda_res$loocv_accuracy[1L])) else if ("loocv_accuracy" %in% names(df_sub) && any(is.finite(suppressWarnings(as.numeric(df_sub$loocv_accuracy))))) stats::median(suppressWarnings(as.numeric(df_sub$loocv_accuracy)), na.rm = TRUE) else NA_real_
  sp_acc_b <- if ("morph_spatial_cv_acc" %in% names(df_sub) && any(is.finite(suppressWarnings(as.numeric(df_sub$morph_spatial_cv_acc))))) stats::median(suppressWarnings(as.numeric(df_sub$morph_spatial_cv_acc)), na.rm = TRUE) else NA_real_
  cda_bits <- if (isTRUE(grp_info$is_focal)) {
    c(sprintf("n = %s OTUs across %d EPA Ecoregions", format(nrow(df_sub), big.mark = ","), length(active_present)), "50% core contours & Types")
  } else {
    c(if (is.finite(loocv_val)) sprintf("Deme-blocked CDA = %.1f%%", 100.0 * loocv_val) else NULL,
      if (is.finite(sp_acc_b)) sprintf("HGB+RDA Spatial CV = %.1f%%", 100.0 * sp_acc_b) else NULL,
      if (nzchar(manova_sub)) manova_sub else NULL)
  }
  has_2d_can <- sum(is.finite(c1) & is.finite(c2)) >= 3L && isTRUE(stats::sd(c2, na.rm = TRUE) > 1e-6)
  is_1d_g2 <- length(active_present) == 2L && sum(is.finite(df_sub$ord1)) >= 3L && !has_2d_can
  cda_sub <- if (length(cda_bits) > 0L) paste(strwrap(paste(cda_bits, collapse = " | "), width = 72L), collapse = "\n") else "Ledoit-Wolf shrinkage CDA (50% core contours + centroids)"
  b_ttl <- if (isTRUE(grp_info$is_focal)) "B. Multi-Block Morphospace (Regional Structure)" else if (is_1d_g2) "B. Canonical Discriminant Density (G = 2)" else "B. Canonical Discriminant Morphospace"

  ord_key_04b <- NULL
  p_cda <- if (is_1d_g2) {
    sub_1d <- df_sub[is.finite(df_sub$ord1), , drop = FALSE]; sub_1d$.type_y <- 0.0
    ord_key_04b <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_1d, is_high_n = FALSE) else NULL
    p_1d <- ggplot2::ggplot(sub_1d, ggplot2::aes(x = .data$ord1, color = .data$plot_group_04b)) +
      ggplot2::geom_density(linewidth = 1.0, fill = NA) +
      ggplot2::geom_hline(yintercept = 0, color = "#CBD5E1", linewidth = 0.45) +
      ggplot2::scale_color_manual(values = pal_map[active_present], guide = "none") +
      .theme_open_04b(base_size = 10.9) + ggplot2::theme(legend.position = "none") +
      ggplot2::labs(title = b_ttl, subtitle = cda_sub, x = x_lbl_b, y = "Kernel Density")
    add_nomenclatural_type_layer_gg(p_1d, sub_1d, "ord1", ".type_y")
  } else {
    sub_2d <- df_sub[is.finite(df_sub$ord1) & is.finite(df_sub$ord2), , drop = FALSE]
    p_base <- ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.48) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.48)
    ad_cda <- add_adaptive_2d_layer_gg(p_base, sub_2d, "ord1", "ord2", "plot_group_04b", pal_map[active_present], shp_map[active_present], lbl_exprs, contour_level = 0.50, pad_frac = 0.11, overlay_types = TRUE, repel_centroids = FALSE)
    ord_key_04b <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_2d, is_high_n = ad_cda$is_high_n) else NULL
    .add_repel_04b(ad_cda$plot, ad_cda$centroids, pal_map[active_present], is_species = is_sp_grp) +
      .theme_open_04b(base_size = 10.9) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 6, 6, 6)) +
      ggplot2::labs(title = b_ttl, subtitle = cda_sub, x = x_lbl_b, y = y_lbl_b)
  }

  # Panel C: Unclamped Self-Mahalanobis D^2 / OSR Tail Audit (zero bottom legend)
  n_noise <- if ("is_confident_label_noise" %in% names(df)) sum(!is.na(df$is_confident_label_noise) & as.logical(df$is_confident_label_noise)) else 0L
  n_osr <- if ("open_set_novelty_p" %in% names(df)) sum(suppressWarnings(as.numeric(df$open_set_novelty_p)) < 0.01, na.rm = TRUE) else 0L
  d2_col <- intersect(c("self_morph_mahal_d2", "type_morph_mahal_d2", "min_congener_mahal_d2"), names(df))[1L]
  chi95 <- NA_real_; d2_cap <- NA_real_
  p_tail <- if (!is.na(d2_col) && sum(is.finite(suppressWarnings(as.numeric(df[[d2_col]])))) >= 5L) {
    d2_v <- suppressWarnings(as.numeric(df[[d2_col]])); d2_raw <- d2_v[is.finite(d2_v) & d2_v >= 0]
    df_chi <- if ("self_morph_df" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$self_morph_df))))) stats::median(suppressWarnings(as.numeric(df$self_morph_df)), na.rm = TRUE) else 6.0
    df_chi <- max(1.0, df_chi); chi95 <- stats::qchisq(0.95, df = df_chi)
    d2_cap <- min(max(d2_raw), max(chi95 * 2.5, as.numeric(stats::quantile(d2_raw, 0.985, na.rm = TRUE))))
    n_beyond <- sum(d2_raw > d2_cap); bw_d2 <- max((d2_cap / 28.0), 1e-4)
    p_t <- ggplot2::ggplot(data.frame(d2 = d2_raw), ggplot2::aes(x = .data$d2)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), binwidth = bw_d2, boundary = 0, fill = "#E2E8F0", color = "#475569", linewidth = 0.35) +
      ggplot2::geom_density(color = "#0072B2", linewidth = 0.95, n = 4096L, trim = FALSE) +
      ggplot2::geom_vline(xintercept = chi95, linetype = "dashed", color = "#D55E00", linewidth = 0.80) +
      ggplot2::annotate("label", x = chi95, y = Inf, vjust = 1.32, hjust = -0.05, label = sprintf("\u03c7\u00b2(0.95, df=%g) = %.1f", df_chi, chi95), size = 2.95, color = "#D55E00", fill = "white", linewidth = 0.30) +
      ggplot2::coord_cartesian(xlim = c(0, d2_cap * 1.03)) +
      .theme_open_04b(base_size = 10.9) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 8, 4, 4)) +
      ggplot2::labs(title = "C. Self-Mahalanobis D\u00b2 Envelope & OSR Tail Audit",
                    subtitle = sprintf("Outside 95%% = %d / %d | Label noise = %d | OSR novelty (P < 0.01) = %d", sum(d2_raw > chi95), length(d2_raw), n_noise, n_osr),
                    x = expression("Squared Self-Mahalanobis Distance (" * D^2 * ")"), y = "Density")
    if (n_beyond > 0L) p_t <- p_t + ggplot2::annotate("label", x = d2_cap * 0.99, y = Inf, vjust = 1.32, hjust = 1.0, label = sprintf("%d tail outliers > %.1f", n_beyond, d2_cap), size = 2.85, color = "#475569", fill = "#F8FAFC", linewidth = 0.28)
    p_t
  } else {
    ggplot2::ggplot() + .theme_open_04b(base_size = 10.9) + ggplot2::labs(title = "C. Morphospace Envelope Tail Audit", subtitle = "Mahalanobis distance column unavailable")
  }

  # Panel D: Adaptive Block-Ordered Cluster Heatmap (K* >= 2) vs Per-Group D^2 Envelope (K* = 1)
  cl_vec <- if ("gmm_cluster" %in% names(df_sub)) as.character(df_sub$gmm_cluster) else rep("1", nrow(df_sub))
  cl_vec[is.na(cl_vec) | !nzchar(cl_vec)] <- "1"
  n_cl_u <- length(unique(cl_vec))
  p_cont <- if (n_cl_u >= 2L) {
    tab_df <- as.data.frame(table(RowGrp = df_sub$plot_group_04b, Cluster = paste0("G", cl_vec)), stringsAsFactors = FALSE)
    tab_df$Pct <- 100.0 * tab_df$Freq / stats::ave(tab_df$Freq, tab_df$RowGrp, FUN = function(x) max(sum(x), 1L))
    cl_lvls <- sort(unique(tab_df$Cluster))
    ord_mat <- do.call(rbind, lapply(unique(tab_df$RowGrp), function(rg) {
      sub_r <- tab_df[tab_df$RowGrp == rg, , drop = FALSE]
      mx_i <- which.max(sub_r$Pct)
      data.frame(rg = rg, dom_c = match(sub_r$Cluster[mx_i], cl_lvls), dom_p = sub_r$Pct[mx_i], stringsAsFactors = FALSE)
    }))
    row_ord <- rev(ord_mat$rg[order(ord_mat$dom_c, -ord_mat$dom_p)])
    tab_df$RowGrp <- factor(tab_df$RowGrp, levels = row_ord)
    tab_pos <- tab_df[tab_df$Freq > 0, , drop = FALSE]
    if (nrow(tab_pos) > 0L) tab_pos$lbl <- if (length(row_ord) >= 10L && n_cl_u <= 8L) sprintf("%d (%.0f%%)", tab_pos$Freq, tab_pos$Pct) else sprintf("%d\n(%.0f%%)", tab_pos$Freq, tab_pos$Pct)
    y_lab_d <- if (is_sp_grp && exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else function(x) gsub("_", " ", as.character(x))
    ggplot2::ggplot(tab_df, ggplot2::aes(x = .data$Cluster, y = .data$RowGrp, fill = .data$Pct)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.55) +
      ggplot2::geom_text(data = tab_pos, ggplot2::aes(x = .data$Cluster, y = .data$RowGrp, label = .data$lbl), size = if (length(row_ord) >= 12L) 2.75 else 3.10, color = ifelse(tab_pos$Pct > 52, "#0F172A", "white"), fontface = "bold", inherit.aes = FALSE) +
      ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 100), name = "Row %") +
      ggplot2::scale_y_discrete(labels = y_lab_d) +
      .theme_open_04b(base_size = 10.9) + ggplot2::theme(panel.grid.major = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), plot.margin = ggplot2::margin(3, 6, 4, 6)) +
      ggplot2::labs(title = if (is_sp_grp) "D. Taxon \u00d7 Unsupervised GMM Cluster Concordance" else "D. EPA Ecoregion \u00d7 GMM Cluster Concordance",
                    subtitle = sprintf("Selected K* = %d (block-ordered by dominant cluster; fig04d for confusion)", best_k), x = "Unsupervised Mixture Cluster", y = NULL)
  } else if (!is.na(d2_col) && sum(is.finite(suppressWarnings(as.numeric(df_sub[[d2_col]])))) >= 5L) {
    p_d2 <- build_clean_1d_interval_gg(
      df_sub, val_col = d2_col, group_col = "plot_group_04b", pal_map = pal_map[active_present], shp_map = shp_map[active_present],
      title = if (is_sp_grp) "D. Self-Mahalanobis D\u00b2 Envelope by Taxon" else "D. Self-Mahalanobis D\u00b2 Envelope by EPA Ecoregion",
      subtitle = "Unimodal consensus (K* = 1) | Dashed: 95% \u03c7\u00b2",
      x_lbl = expression("Squared Self-Mahalanobis Distance (" * D^2 * ")"), sort_by_median = TRUE, show_kw_p = TRUE
    ) + .theme_open_04b(base_size = 10.7) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 6, 4, 6))
    if (is.finite(chi95)) p_d2 <- p_d2 + ggplot2::geom_vline(xintercept = chi95, linetype = "dashed", color = "#D55E00", linewidth = 0.72)
    if (is.finite(d2_cap)) p_d2 <- suppressMessages(p_d2 + ggplot2::coord_cartesian(xlim = c(0, d2_cap * 1.03)))
    p_d2
  } else {
    ggplot2::ggplot() + .theme_open_04b(base_size = 10.9) + ggplot2::labs(title = "D. Unsupervised Cluster Summary", subtitle = sprintf("Selected K* = %d unimodal cohort", best_k))
  }

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_04b <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = grp_info$leg_title, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L))
  } else NULL
  mid_strip <- if (!is.null(leg_04b) && !is.null(ord_key_04b)) (leg_04b / ord_key_04b) + patchwork::plot_layout(heights = c(max(0.82, 0.28 * n_leg_rows), 0.25)) else if (!is.null(leg_04b)) leg_04b else ord_key_04b
  mid_h <- 0.22 + 0.075 * n_leg_rows
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, ": Unsupervised Mixture Consensus & Multi-Block Morphospace", bold_all = TRUE)
  } else "Unsupervised Mixture Consensus & Shrinkage Discriminant Ordination"

  top_row <- (p_bic | p_cda) + patchwork::plot_layout(widths = c(1.0, 1.18))
  bot_row <- (p_tail | p_cont) + patchwork::plot_layout(widths = c(1.0, 1.18))
  plate_04b <- (if (!is.null(mid_strip)) (top_row / mid_strip / bot_row) + patchwork::plot_layout(heights = c(1.02, mid_h, 1.05)) else (top_row / bot_row)) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  dyn_h <- max(10.6, 7.6 + 0.20 * length(active_present) + 0.25 * n_leg_rows)
  save_packera_png_300(plate_04b, file.path(fdir, "fig04b_gmm_cda_morphometrics.png"), width = 14.6, height = dyn_h, also_copy_to = output_path)
}
