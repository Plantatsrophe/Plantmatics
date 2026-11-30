if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step04_figures.R
# Step 04 Canonical 300-DPI PNG Figures (RRPP Allometry, GMM, Shrinkage CDA,
# Supervised EPA Level III Ecoregion CDA & Institutional Batch Variance Audit):
#   1. fig04a_foliar_allometry_audit.png
#   2. fig04b_gmm_cda_morphometrics.png
#   3. fig04c_ecoregion_and_batch_audit.png
# ==============================================================================

render_step04_allometry_png <- function(sub_df, r2_size = 0.0, p_size = 1.0, r2_int = 0.0,
                                        output_path = "outputs/figures/fig04a_foliar_allometry_audit.png",
                                        p_int = 1.0, pairwise_df = NULL,
                                        r2_within = NA_real_, p_within = NA_real_,
                                        scale_tier = "verified_ruler", corrected = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(dirname(output_path), output_path) else dirname(output_path)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(sub_df, stringsAsFactors = FALSE)
  if (nrow(df) == 0L) return(invisible(""))
  df$plot_group <- resolve_plot_group_labels(df)
  active_groups <- sort(unique(df$plot_group[!is.na(df$plot_group) & nzchar(df$plot_group)]))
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
  within_tag <- if (is.finite(r2_within)) sprintf("Within-taxon R\u00b2 = %.3f (p = %.4g) | ", r2_within, ifelse(is.finite(p_within), p_within, 1.0)) else ""
  retained_tag <- if (isTRUE(corrected)) "allometry-adjusted harmonics retained" else "raw harmonics retained"
  sub_stats <- sprintf("%sRRPP Size R\u00b2 = %.3f (p = %.4g) | Size x Taxon R\u00b2 = %.3f (p = %.4g; slopes %s)\nScale tier: %s | Decision: %s",
                       within_tag, ifelse(is.finite(r2_size), r2_size, 0.0), ifelse(is.finite(p_size), p_size, 1.0),
                       ifelse(is.finite(r2_int), r2_int, 0.0), ifelse(is.finite(p_int), p_int, 1.0),
                       ifelse(!is.finite(p_int) || p_int > 0.05, "homogeneous", "heterogeneous"),
                       tier_chr, retained_tag)

  p_reg <- ggplot2::ggplot(sub_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y, color = .data$plot_group, shape = .data$plot_group)) +
    ggplot2::geom_point(size = 2.4, stroke = 0.85, alpha = 0.82) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.75, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
    ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group") +
    theme_packera_pub() +
    ggplot2::labs(title = if (is_cal_tier) "A. Foliar Allometry Trajectory (Ruler-Calibrated Cohort)" else sprintf("A. Foliar Allometry Trajectory (%s Tier)", gsub("_", " ", tier_chr)),
                  subtitle = sub_stats, x = x_size_lbl, y = sprintf("Primary Foliar Shape Score (%s)", y_cand))
  p_reg <- add_nomenclatural_type_layer_gg(p_reg, sub_a, "cs_x", "shape_y")
  if (length(active_groups) > 10L && nrow(sub_a) > 0L) {
    cent_a <- stats::aggregate(cbind(cs_x, shape_y) ~ plot_group, data = sub_a, FUN = stats::median)
    cent_a$lbl <- abbreviate_icn_taxon(cent_a$plot_group, abbreviate_genus = TRUE)
    p_reg <- add_centroid_repel_labels_gg(p_reg, cent_a, "cs_x", "shape_y", "lbl", color_col = "plot_group")
  }
  p_reg <- apply_high_richness_legend_gg(p_reg, length(active_groups))

  has_corr <- all(c("PC1_corrected", "PC2_corrected") %in% names(df)) &&
    any(is.finite(suppressWarnings(as.numeric(df$PC1_corrected)))) && any(is.finite(suppressWarnings(as.numeric(df$PC2_corrected))))
  p_rhs <- if (has_corr) {
    df$pc1_c <- suppressWarnings(as.numeric(df$PC1_corrected)); df$pc2_c <- suppressWarnings(as.numeric(df$PC2_corrected))
    sub_c <- df[is.finite(df$pc1_c) & is.finite(df$pc2_c), , drop = FALSE]
    el_g <- names(which(table(sub_c$plot_group) >= 4L))
    p_tmp <- ggplot2::ggplot(sub_c, ggplot2::aes(x = .data$pc1_c, y = .data$pc2_c, color = .data$plot_group, shape = .data$plot_group)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4)
    if (length(el_g) > 0L) p_tmp <- p_tmp + ggplot2::stat_ellipse(data = sub_c[sub_c$plot_group %in% el_g, , drop = FALSE], ggplot2::aes(color = .data$plot_group), level = 0.95, linetype = "dashed", linewidth = 0.55, show.legend = FALSE)
    p_tmp <- p_tmp + ggplot2::geom_point(size = 2.4, stroke = 0.85, alpha = 0.82, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = pal_map) + ggplot2::scale_shape_manual(values = shp_map) + theme_packera_pub() +
      ggplot2::labs(title = "B. Size-Free Allometric Residual Morphospace", subtitle = "Pooled within-taxon slope centered on authority-weighted reference mean size", x = "Allometry-Corrected PC1", y = "Allometry-Corrected PC2")
    add_nomenclatural_type_layer_gg(p_tmp, sub_c, "pc1_c", "pc2_c")
  } else {
    ggplot2::ggplot(sub_a, ggplot2::aes(x = .data$cs_x, y = .data$plot_group, color = .data$plot_group, shape = .data$plot_group)) +
      ggplot2::geom_boxplot(fill = NA, color = "#4B5563", outlier.shape = NA, width = 0.55, inherit.aes = FALSE, ggplot2::aes(x = .data$cs_x, y = .data$plot_group)) +
      ggplot2::geom_jitter(height = 0.16, width = 0, size = 2.1, stroke = 0.8, alpha = 0.82, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = pal_map) + ggplot2::scale_shape_manual(values = shp_map) +
      ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE)) + theme_packera_pub() +
      ggplot2::labs(title = if (is_cal_tier) "B. Calibrated Lamina Size Distribution by Taxon" else "B. Uncalibrated Lamina Size Distribution by Taxon", x = x_size_lbl, y = NULL)
  }

  plate_04a <- (p_reg | p_rhs) + patchwork::plot_annotation(title = "Step 04: Multivariate Foliar Allometry & Ontogenetic Scaling Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2)))
  save_packera_png_300(plate_04a, file.path(fdir, "fig04a_foliar_allometry_audit.png"), width = 13.2, height = max(5.8, 3.8 + 0.22 * length(active_groups)), also_copy_to = output_path)
}

render_step04_gmm_cda_png <- function(audit_df, cda_res = NULL, gmm_res = NULL,
                                      output_path = "outputs/figures/fig04b_gmm_cda_morphometrics.png", feature_cols = NULL, manova_res = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(dirname(output_path), output_path) else dirname(output_path)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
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

  # Panel A: Unsupervised GMM Stepwise 2*Delta*BIC Model Selection Curve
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
  ev_txt <- if ("Evidence" %in% names(bic_tb)) paste(as.character(bic_tb$Evidence), collapse = " ") else ""
  mn_txt <- if (!is.null(gmm_res) && !is.null(gmm_res$model_name)) as.character(gmm_res$model_name[1L]) else ""
  collapse_txt <- paste(ev_txt, mn_txt)
  is_merged_k1 <- (best_k == 1L) && (opt_k_raw > 1L || any(bic_tb$y_val[bic_tb$K_num >= 2] >= 10, na.rm = TRUE) || grepl("Merged|Step|ICLBoot|SeqBoot", collapse_txt, ignore.case = TRUE))
  is_stepped_down <- is.finite(opt_k_raw) && is.finite(opt_k_mrg) && (opt_k_raw > opt_k_mrg)
  idx_k2 <- which(is.finite(bic_tb$K_num) & bic_tb$K_num == 2)[1L]
  dicl_k2 <- if (!is.na(idx_k2) && "Delta_ICL_vs_Null" %in% names(bic_tb)) suppressWarnings(as.numeric(bic_tb$Delta_ICL_vs_Null[idx_k2])) else NA_real_
  boot_p2 <- if (!is.na(idx_k2) && "Boot_LRT_P_K1_vs_K2" %in% names(bic_tb)) suppressWarnings(as.numeric(bic_tb$Boot_LRT_P_K1_vs_K2[idx_k2])) else NA_real_
  seq_step_lbl <- ""
  if (is_stepped_down && "Boot_LRT_P_prev" %in% names(bic_tb)) {
    sr <- bic_tb[is.finite(bic_tb$K_num) & bic_tb$K_num >= max(2L, opt_k_mrg + 1L) & bic_tb$K_num <= opt_k_raw & is.finite(suppressWarnings(as.numeric(bic_tb$Boot_LRT_P_prev))), , drop = FALSE]
    if (nrow(sr) > 0L) seq_step_lbl <- paste(sprintf("K=%d->%d p=%.3f", as.integer(sr$K_num) - 1L, as.integer(sr$K_num), suppressWarnings(as.numeric(sr$Boot_LRT_P_prev))), collapse = "; ")
  }
  icl_bits <- c(if (is_stepped_down) sprintf("K_raw=%d -> K*=%d", opt_k_raw, opt_k_mrg) else NULL,
                if (is.finite(dicl_k2)) sprintf("dICL(K=2) = %.1f", dicl_k2) else NULL,
                if (is.finite(boot_p2)) sprintf("Boot p = %.3f", boot_p2) else NULL)
  bic_sub <- if (length(icl_bits) > 0L) {
    sprintf("Kass & Raftery 2*Delta*BIC (>= 6 strong, >= 10 decisive)\n%s", paste(icl_bits, collapse = ", "))
  } else wrap_clean_label_r("Deviance-scale Kass & Raftery threshold (stepwise 2*Delta*BIC >= 6 strong, >= 10 decisive)", width = 58L)

  p_bic <- ggplot2::ggplot(bic_tb, ggplot2::aes(x = .data$K_num, y = .data$y_val)) +
    ggplot2::geom_hline(yintercept = c(0, 6, 10), linetype = c("solid", "dotted", "dashed"), color = c("#9CA3AF", "#6B7280", "#D55E00"), linewidth = 0.45) +
    ggplot2::geom_vline(xintercept = best_k, linetype = "dashed", color = "#0072B2", linewidth = 0.7) +
    ggplot2::geom_line(color = "#1F2937", linewidth = 0.85) +
    ggplot2::geom_point(shape = 1, size = 2.6, stroke = 0.95, color = "#0072B2") +
    ggplot2::scale_x_continuous(breaks = unique(as.integer(bic_tb$K_num))) +
    theme_packera_pub() +
    ggplot2::labs(title = if (is_stepped_down) sprintf("A. Unsupervised GMM Selection (K_raw = %d -> K* = %d)", opt_k_raw, best_k) else sprintf("A. Unsupervised GMM Selection (Selected K* = %d)", best_k),
                  subtitle = bic_sub, x = "Number of Mixture Components (K)", y = "Stepwise 2 * Delta BIC (vs. K - 1)")
  if (is_merged_k1 || (is_stepped_down && opt_k_raw >= 3L)) {
    k_lbl <- if (is_stepped_down && nzchar(seq_step_lbl)) {
      sprintf("K_raw = %d -> K* = %d\nSeq Boot LRT: %s", opt_k_raw, opt_k_mrg, seq_step_lbl)
    } else if (is_merged_k1) {
      if (grepl("ICLBoot|SeqBoot", collapse_txt, ignore.case = TRUE) && !grepl("Merged", collapse_txt, ignore.case = TRUE)) sprintf("ICL / Bootstrap LRT gate\nK_raw = %d -> K* = 1 retained", max(opt_k_raw, 2L)) else sprintf("Hennig (2010) unimodal ridgeline\nK_raw = %d -> K* = 1 retained", max(opt_k_raw, 2L))
    } else sprintf("Sequential step-down\nK_raw = %d -> K* = %d", opt_k_raw, opt_k_mrg)
    p_bic <- p_bic + ggplot2::annotate("label", x = mean(range(bic_tb$K_num, na.rm = TRUE)), y = 0.55 * max(bic_tb$y_val, 12.0, na.rm = TRUE), label = k_lbl, size = 2.65, color = "#0072B2", fill = grDevices::adjustcolor("white", alpha.f = 0.92))
  }

  # Panel B: Shrinkage CDA Ordination (with ECT_PC1/ECT_PC2 fallback for multi-island or all-ECT cohorts)
  has_can1 <- "can1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$can1)))) >= 3L
  has_can2 <- "can2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$can2)))) >= 3L
  has_pc1 <- "PC1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$PC1)))) >= 3L
  has_pc2 <- "PC2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$PC2)))) >= 3L
  has_ect1 <- "ECT_PC1" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$ECT_PC1)))) >= 3L
  has_ect2 <- "ECT_PC2" %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df$ECT_PC2)))) >= 3L
  c1 <- if (has_can1) suppressWarnings(as.numeric(df$can1)) else if (has_pc1) suppressWarnings(as.numeric(df$PC1)) else if (has_ect1) suppressWarnings(as.numeric(df$ECT_PC1)) else rep(NA_real_, nrow(df))
  c2 <- if (has_can2) suppressWarnings(as.numeric(df$can2)) else if (has_pc2) suppressWarnings(as.numeric(df$PC2)) else if (has_ect2) suppressWarnings(as.numeric(df$ECT_PC2)) else rep(NA_real_, nrow(df))
  x_lbl_b <- if (has_can1) "Canonical Variate 1 (Can1)" else if (has_pc1) "Morphometric PC1" else if (has_ect1) "Topological ECT_PC1" else "Ordination Axis 1"
  y_lbl_b <- if (has_can2) "Canonical Variate 2 (Can2)" else if (has_pc2) "Morphometric PC2" else if (has_ect2) "Topological ECT_PC2" else "Ordination Axis 2"
  has_2d_can <- sum(is.finite(c1) & is.finite(c2)) >= 3L && isTRUE(stats::sd(c2, na.rm = TRUE) > 1e-6) && length(active_groups) >= 3L
  if (!has_2d_can && length(active_groups) != 2L) {
    if (has_pc2 && sum(is.finite(c1) & is.finite(suppressWarnings(as.numeric(df$PC2)))) >= 3L) {
      c2 <- suppressWarnings(as.numeric(df$PC2)); y_lbl_b <- "Morphometric PC2"; has_2d_can <- TRUE
    } else if (has_ect2 && sum(is.finite(c1) & is.finite(suppressWarnings(as.numeric(df$ECT_PC2)))) >= 3L) {
      c2 <- suppressWarnings(as.numeric(df$ECT_PC2)); y_lbl_b <- "Topological ECT_PC2"; has_2d_can <- TRUE
    }
  }
  df$ord1 <- c1; df$ord2 <- c2
  n_unproj_ect <- if (has_can1 && has_ect1) sum(!is.finite(df$ord1) & is.finite(suppressWarnings(as.numeric(df$ECT_PC1)))) else 0L

  loocv_val <- if (!is.null(cda_res) && "loocv_accuracy" %in% names(cda_res)) suppressWarnings(as.numeric(cda_res$loocv_accuracy[1L])) else if ("loocv_accuracy" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$loocv_accuracy))))) stats::median(suppressWarnings(as.numeric(df$loocv_accuracy)), na.rm = TRUE) else NA_real_
  loocv_tag_s04 <- if (is.finite(loocv_val)) sprintf("Deme-blocked CV accuracy = %.1f%%", 100.0 * loocv_val) else "Descriptive Post-GMM Ordination"
  ect_note_b <- if (n_unproj_ect > 0L) sprintf("%d multi-island ECT sheets outside EFA Can1/2", n_unproj_ect) else if (!has_can1 && !has_pc1 && has_ect1) "Topological ECT_PC1/ECT_PC2 ordination" else ""
  cda_sub_raw <- paste(c(loocv_tag_s04, if (nzchar(manova_sub)) manova_sub else NULL, if (nzchar(ect_note_b)) ect_note_b else NULL), collapse = " | ")
  cda_sub_line <- if (nzchar(cda_sub_raw)) paste(strwrap(cda_sub_raw, width = 72L), collapse = "\n") else ""

  p_cda <- if (length(active_groups) == 2L && sum(is.finite(df$ord1)) >= 3L && !has_2d_can) {
    sub_1d <- df[is.finite(df$ord1), , drop = FALSE]
    sub_1d$.type_y <- -0.04
    p_1d <- ggplot2::ggplot(sub_1d, ggplot2::aes(x = .data$ord1, color = .data$plot_group)) +
      ggplot2::geom_density(linewidth = 0.9, fill = NA) +
      ggplot2::geom_jitter(ggplot2::aes(y = -0.04, shape = .data$plot_group), height = 0.025, width = 0, size = 2.3, stroke = 0.85, alpha = 0.82) +
      ggplot2::geom_hline(yintercept = 0, color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
      ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group") +
      theme_packera_pub() +
      ggplot2::labs(title = "B. Shrinkage Canonical Discriminant Distribution (G = 2 Taxa)",
                    subtitle = if (nzchar(cda_sub_line)) cda_sub_line else "Single canonical discriminant axis (Can1) density & hollow specimen scores",
                    x = x_lbl_b, y = "Kernel Density")
    p_1d <- add_nomenclatural_type_layer_gg(p_1d, sub_1d, "ord1", ".type_y")
    apply_high_richness_legend_gg(p_1d, length(active_groups))
  } else {
    sub_2d <- df[is.finite(df$ord1) & is.finite(df$ord2), , drop = FALSE]
    el_g <- names(which(table(sub_2d$plot_group) >= 4L))
    p_tmp <- ggplot2::ggplot(sub_2d, ggplot2::aes(x = .data$ord1, y = .data$ord2)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4)
    if (length(el_g) > 0L) p_tmp <- p_tmp + ggplot2::stat_ellipse(data = sub_2d[sub_2d$plot_group %in% el_g, , drop = FALSE], ggplot2::aes(color = .data$plot_group), level = 0.95, linetype = "dashed", linewidth = 0.55, show.legend = FALSE)
    pal_map_b <- c(pal_map, "__loading__" = "#1F2937")
    p_tmp <- p_tmp +
      ggplot2::geom_point(ggplot2::aes(color = .data$plot_group, shape = .data$plot_group), size = 2.4, stroke = 0.85, alpha = 0.82) +
      ggplot2::scale_color_manual(values = pal_map_b, breaks = names(pal_map), labels = lbl_exprs, name = "Taxon / Group") +
      ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group") +
      theme_packera_pub() +
      ggplot2::labs(title = "B. Shrinkage Canonical Discriminant Biplot (Active + Passive Projection)",
                    subtitle = if (nzchar(cda_sub_line)) cda_sub_line else "Kish-N_eff Ledoit-Wolf shrinkage CDA (hollow markers; double diamond = Nomenclatural Type)",
                    x = x_lbl_b, y = y_lbl_b)

    vec_rep <- NULL
    cand_f <- unique(c(feature_cols, if ("selected_morph_features" %in% names(df)) unlist(strsplit(as.character(stats::na.omit(df$selected_morph_features)), ";")) else character(0)))
    cand_f <- intersect(trimws(cand_f), names(sub_2d))
    cand_f <- cand_f[vapply(cand_f, function(cl) sum(is.finite(suppressWarnings(as.numeric(sub_2d[[cl]])))) >= 3L, logical(1))]
    if (length(cand_f) >= 2L && nrow(sub_2d) >= 5L) {
      num_mat_2d <- do.call(cbind, lapply(cand_f, function(cl) suppressWarnings(as.numeric(sub_2d[[cl]]))))
      colnames(num_mat_2d) <- cand_f
      cor_mat <- tryCatch(suppressWarnings(stats::cor(num_mat_2d, cbind(sub_2d$ord1, sub_2d$ord2), use = "pairwise.complete.obs")), error = function(e) NULL)
      if (is.matrix(cor_mat) && ncol(cor_mat) == 2L) {
        mag <- sqrt(rowSums(cor_mat^2)); ok_v <- which(is.finite(mag) & mag > 0.18)
        if (length(ok_v) > 0L) {
          max_vec <- if (length(active_groups) > 10L) 4L else 6L
          rad_mult <- if (length(active_groups) > 10L) 0.86 else 0.72
          top_v <- ok_v[order(mag[ok_v], decreasing = TRUE)[seq_len(min(max_vec, length(ok_v)))]]
          rad_x <- rad_mult * max(abs(range(sub_2d$ord1, na.rm = TRUE))); rad_y <- rad_mult * max(abs(range(sub_2d$ord2, na.rm = TRUE)))
          vec_df <- data.frame(var_raw = rownames(cor_mat)[top_v], vx = cor_mat[top_v, 1L] * rad_x, vy = cor_mat[top_v, 2L] * rad_y, stringsAsFactors = FALSE)
          vec_df$lbl <- if (exists("format_morph_trait_labels", mode = "function")) format_morph_trait_labels(vec_df$var_raw) else if (exists("format_cda_loading_labels", mode = "function")) format_cda_loading_labels(vec_df$var_raw) else gsub("_std$", "", vec_df$var_raw)
          p_tmp <- p_tmp + ggplot2::geom_segment(data = vec_df, ggplot2::aes(x = 0, y = 0, xend = .data$vx, yend = .data$vy), arrow = grid::arrow(length = grid::unit(0.14, "cm")), color = "#374151", linewidth = 0.6, inherit.aes = FALSE)
          vec_rep <- data.frame(rx = vec_df$vx, ry = vec_df$vy, rlbl = vec_df$lbl, rcol = "__loading__", rface = "plain", stringsAsFactors = FALSE)
        }
      }
    }
    p_tmp <- add_nomenclatural_type_layer_gg(p_tmp, sub_2d, "ord1", "ord2")
    cent_rep <- NULL
    if (length(active_groups) > 10L && nrow(sub_2d) > 0L) {
      cent_c <- stats::aggregate(cbind(ord1, ord2) ~ plot_group, data = sub_2d, FUN = stats::median)
      cent_rep <- data.frame(rx = cent_c$ord1, ry = cent_c$ord2, rlbl = abbreviate_icn_taxon(cent_c$plot_group, abbreviate_genus = TRUE), rcol = cent_c$plot_group, rface = "italic", stringsAsFactors = FALSE)
    }
    all_rep <- rbind(vec_rep, cent_rep)
    if (!is.null(all_rep) && nrow(all_rep) > 0L) {
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        rep_fmls <- names(formals(ggrepel::geom_label_repel))
        rep_args <- list(data = all_rep, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl, color = .data$rcol, fontface = .data$rface), fill = grDevices::adjustcolor("white", alpha.f = 0.90), size = 2.55, show.legend = FALSE, inherit.aes = FALSE)
        if ("box.padding" %in% rep_fmls) rep_args$box.padding <- 0.32
        if ("max.overlaps" %in% rep_fmls) rep_args$max.overlaps <- 60
        p_tmp <- p_tmp + do.call(ggrepel::geom_label_repel, rep_args)
      } else {
        p_tmp <- p_tmp + ggplot2::geom_label(data = all_rep, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl, color = .data$rcol, fontface = .data$rface), fill = grDevices::adjustcolor("white", alpha.f = 0.88), size = 2.55, show.legend = FALSE, inherit.aes = FALSE)
      }
    }
    apply_high_richness_legend_gg(p_tmp, length(active_groups))
  }

  # Panel C: Dynamic Diagnostic Scale-Invariant Trait Boxplots (Top 4 by ANOVA F or Normalized IQR)
  cand_traits <- c("basal_cordate_index", "AR_inv", "radiate_head_fraction", "blade_cie_l_q85_sheet_delta", "basal_zone_cie_l_delta",
                   "abaxial_cie_l_sheet_delta", "blade_cie_l_sheet_delta", "log1p_capitulum_count",
                   "petiole_to_blade_ratio", "terminal_lobe_area_frac", "margin_serration_index", "q25_solidity", "dissection_index",
                   "ECT_PC1", "scape_to_basal_leaf_ratio")
  has_trait_data <- function(tc) tc %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df[[tc]])))) >= 3L
  avail_traits <- cand_traits[vapply(cand_traits, has_trait_data, logical(1))]
  if (length(avail_traits) == 0L) avail_traits <- c("aspect_ratio", "PC1")[vapply(c("aspect_ratio", "PC1"), has_trait_data, logical(1))]
  use_anova <- length(active_groups) >= 2L && sum(table(df$plot_group) >= 2L) >= 2L
  score_trait <- function(tc) {
    vv <- suppressWarnings(as.numeric(df[[tc]])); ok <- is.finite(vv); x <- vv[ok]
    if (length(x) < 3L) return(0.0)
    if (use_anova) {
      g <- as.character(df$plot_group[ok]); gm <- tapply(x, g, mean); gn <- as.numeric(tapply(x, g, length)); kg <- length(gm)
      if (kg >= 2L && length(x) > kg && sum(gn >= 2L) >= 1L) {
        ss_b <- sum(gn * (as.numeric(gm) - mean(x))^2); ss_w <- sum((x - as.numeric(gm)[match(g, names(gm))])^2)
        if (!is.finite(ss_b) || ss_b <= 1e-12) return(0.0)
        if (!is.finite(ss_w) || ss_w <= 1e-12) return(1e6)
        return((ss_b / (kg - 1.0)) / (ss_w / (length(x) - kg)))
      }
      return(0.0)
    }
    iqr_x <- stats::IQR(x, na.rm = TRUE); med_a <- stats::median(abs(x), na.rm = TRUE)
    if (is.finite(iqr_x)) iqr_x / max(if (is.finite(med_a)) med_a else 0.0, 0.10) else 0.0
  }
  if (length(avail_traits) > 1L) {
    t_scores <- vapply(avail_traits, score_trait, numeric(1)); t_scores[!is.finite(t_scores)] <- 0.0
    avail_traits <- avail_traits[order(t_scores, decreasing = TRUE)]
  }
  show_traits <- utils::head(avail_traits, 4L)
  p_box <- if (length(show_traits) > 0L) {
    long_df <- do.call(rbind, lapply(show_traits, function(tc) {
      vv <- suppressWarnings(as.numeric(df[[tc]])); ok_t <- is.finite(vv)
      t_lbl <- if (exists("format_morph_trait_labels", mode = "function")) format_morph_trait_labels(tc) else if (exists("format_cda_loading_labels", mode = "function")) format_cda_loading_labels(tc) else tc
      data.frame(plot_group = df$plot_group[ok_t], trait = paste(strwrap(t_lbl, width = 28L), collapse = "\n"), val = vv[ok_t], stringsAsFactors = FALSE)
    }))
    long_df$trait <- factor(long_df$trait, levels = unique(long_df$trait))
    ggplot2::ggplot(long_df, ggplot2::aes(x = .data$val, y = .data$plot_group)) +
      ggplot2::geom_boxplot(fill = NA, color = "#4B5563", outlier.shape = NA, width = 0.55, linewidth = 0.45) +
      ggplot2::geom_jitter(ggplot2::aes(color = .data$plot_group, shape = .data$plot_group), height = 0.16, width = 0, size = 1.75, stroke = 0.75, alpha = 0.78, show.legend = FALSE) +
      ggplot2::facet_wrap(~ trait, scales = "free_x", ncol = min(2L, length(show_traits))) +
      ggplot2::scale_color_manual(values = pal_map) + ggplot2::scale_shape_manual(values = shp_map) +
      ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE)) +
      theme_packera_pub(base_size = 9.4) +
      ggplot2::labs(title = "C. Diagnostic Scale-Invariant Traits", subtitle = if (use_anova) "Top 4 traits ranked by between-group ANOVA F" else "Top 4 traits ranked by normalized IQR", x = "Trait Value", y = NULL)
  } else {
    ggplot2::ggplot() + theme_packera_pub() + ggplot2::labs(title = "C. Diagnostic Traits")
  }

  # Panel D: Taxon x Unsupervised GMM Matrix or OSR / Self-Mahalanobis D^2 Tail Audit
  n_noise <- if ("is_confident_label_noise" %in% names(df)) sum(!is.na(df$is_confident_label_noise) & as.logical(df$is_confident_label_noise)) else 0L
  n_osr <- if ("open_set_novelty_p" %in% names(df)) sum(suppressWarnings(as.numeric(df$open_set_novelty_p)) < 0.01, na.rm = TRUE) else 0L
  d2_col <- intersect(c("self_morph_mahal_d2", "type_morph_d2", "open_set_min_congener_d2", "min_congener_mahal_d2"), names(df))[1L]
  p_cont <- if (length(active_groups) == 1L && best_k <= 1L && !is.na(d2_col) && sum(is.finite(suppressWarnings(as.numeric(df[[d2_col]])))) >= 5L) {
    d2_vals <- suppressWarnings(as.numeric(df[[d2_col]])); d2_vals <- d2_vals[is.finite(d2_vals) & d2_vals >= 0]
    df_chi <- if ("self_morph_df" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$self_morph_df))))) stats::median(suppressWarnings(as.numeric(df$self_morph_df)), na.rm = TRUE) else if ("open_set_df" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$open_set_df))))) stats::median(suppressWarnings(as.numeric(df$open_set_df)), na.rm = TRUE) else 6.0
    df_chi <- max(1.0, df_chi); chi95 <- stats::qchisq(0.95, df = df_chi)
    ggplot2::ggplot(data.frame(d2 = d2_vals), ggplot2::aes(x = .data$d2)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 24L, fill = "#E2E8F0", color = "#334155", linewidth = 0.4) +
      ggplot2::geom_density(color = "#0072B2", linewidth = 0.9) +
      ggplot2::geom_vline(xintercept = chi95, linetype = "dashed", color = "#D55E00", linewidth = 0.75) +
      ggplot2::annotate("label", x = chi95, y = Inf, vjust = 1.4, hjust = 0.05, label = sprintf("chi^2_0.95 (df=%g) = %.1f", df_chi, chi95), size = 2.65, color = "#D55E00", fill = "white") +
      theme_packera_pub(base_size = 9.5) +
      ggplot2::labs(title = "D. Unimodal Self-Mahalanobis D^2 & OSR Tail Audit (K* = 1)",
                    subtitle = sprintf("95%% ellipsoid outliers = %d / %d | Confident label-noise = %d | OSR (p < 0.01) = %d", sum(d2_vals > chi95), length(d2_vals), n_noise, n_osr),
                    x = sprintf("Morphometric Squared Mahalanobis Distance (%s)", gsub("_", " ", d2_col)), y = "Kernel Density")
  } else {
    cl_vec <- if ("gmm_cluster" %in% names(df)) as.character(df$gmm_cluster) else rep("1", nrow(df))
    cl_vec[is.na(cl_vec) | !nzchar(cl_vec)] <- "Unassigned"
    tab_df <- as.data.frame(table(Taxon = df$plot_group, Cluster = paste0("G", cl_vec)), stringsAsFactors = FALSE)
    tab_df$Pct <- 100.0 * tab_df$Freq / stats::ave(tab_df$Freq, tab_df$Taxon, FUN = function(x) max(sum(x), 1L))
    tab_pos <- tab_df[tab_df$Freq > 0, , drop = FALSE]
    if (nrow(tab_pos) > 0L) tab_pos$lbl <- sprintf("%d\n(%.0f%%)", tab_pos$Freq, tab_pos$Pct)
    pt <- ggplot2::ggplot(tab_df, ggplot2::aes(x = .data$Cluster, y = .data$Taxon, fill = .data$Pct)) + ggplot2::geom_tile(color = "white", linewidth = 0.5)
    if (nrow(tab_pos) > 0L) pt <- pt + ggplot2::geom_text(data = tab_pos, ggplot2::aes(x = .data$Cluster, y = .data$Taxon, label = .data$lbl), size = if (length(active_groups) > 15L) 2.2 else 2.7, color = ifelse(tab_pos$Pct > 50, "#111827", "white"), inherit.aes = FALSE)
    pt + ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 100), name = "Row %") +
      ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE)) + theme_packera_pub(base_size = 9.6) +
      ggplot2::labs(title = "D. Taxon x GMM Cluster Concordance", subtitle = sprintf("Confident label-noise flags = %d | Open-set novelty (p < 0.01) = %d", n_noise, n_osr), x = "Unsupervised Gaussian Mixture Cluster", y = NULL)
  }

  plate_04b <- ((p_bic | p_cda) / (p_box | p_cont)) + patchwork::plot_layout(widths = c(1.0, 1.25), heights = c(1.05, 1.15)) +
    patchwork::plot_annotation(title = "Step 04: Unsupervised Gaussian Mixture Clustering & Shrinkage Discriminant Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.5)))
  save_packera_png_300(plate_04b, file.path(fdir, "fig04b_gmm_cda_morphometrics.png"), width = 14.2, height = max(10.2, 6.2 + 0.28 * length(active_groups)), also_copy_to = output_path)
}

render_step04_ecoregion_batch_png <- function(audit_df, eco_cda_res = NULL, gmm_res = NULL, figures_dir = "outputs/figures",
                                              manova_res = NULL, batch_csv = NULL, output_path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- as.character(figures_dir); dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  eco_vec <- if ("regional_group" %in% names(df)) as.character(df$regional_group) else rep("Unassigned", nrow(df))
  eco_vec[is.na(eco_vec) | !nzchar(trimws(eco_vec)) | eco_vec == "NA"] <- "Unassigned"
  df$eco_group <- gsub("_", " ", eco_vec)
  eco_sub <- df[df$eco_group != "Unassigned", , drop = FALSE]
  if (nrow(eco_sub) == 0L) eco_sub <- df

  eco_lvls <- sort(unique(eco_sub$eco_group))
  pal_eco <- get_combinatorial_palette_r(eco_lvls); shp_eco <- get_combinatorial_hollow_shapes_r(eco_lvls)
  eco_manova_sub <- if (!is.null(manova_res) && exists("format_manova_pillai_subtitle", mode = "function")) format_manova_pillai_subtitle(manova_res, group_pattern = "Ecoregion|Region") else ""
  if (length(eco_manova_sub) != 1L || is.na(eco_manova_sub)) eco_manova_sub <- ""
  eco_acc <- if (!is.null(eco_cda_res) && is.list(eco_cda_res) && "loocv_accuracy" %in% names(eco_cda_res)) suppressWarnings(as.numeric(eco_cda_res$loocv_accuracy[1L])) else NA_real_
  if (!is.finite(eco_acc) && "ecoregion_loocv_accuracy" %in% names(df)) {
    fin_acc <- suppressWarnings(as.numeric(df$ecoregion_loocv_accuracy)); fin_acc <- fin_acc[is.finite(fin_acc)]
    if (length(fin_acc) > 0L) eco_acc <- fin_acc[1L]
  }
  eco_cv_tag <- if (is.finite(eco_acc)) sprintf("CV = %.1f%%", 100.0 * eco_acc) else ""
  eco_sub_1d <- paste(c(if (nzchar(eco_manova_sub)) eco_manova_sub else NULL, if (nzchar(eco_cv_tag)) eco_cv_tag else NULL), collapse = " | ")
  eco_sub_2d <- if (nzchar(eco_sub_1d)) {
    if (nzchar(eco_manova_sub)) eco_sub_1d else paste("EPA Level III ecoregion structuring", eco_cv_tag, sep = " | ")
  } else "Tests geographic/ecotypic structuring across EPA Level III ecoregions"

  has_ec1 <- "ecoregion_can1" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ecoregion_can1))))
  has_ec2 <- "ecoregion_can2" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ecoregion_can2))))
  has_epc1 <- "PC1" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$PC1))))
  has_epc2 <- "PC2" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$PC2))))
  has_eect1 <- "ECT_PC1" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ECT_PC1))))
  has_eect2 <- "ECT_PC2" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ECT_PC2))))
  eco_sub$ec1 <- if (has_ec1) suppressWarnings(as.numeric(eco_sub$ecoregion_can1)) else if (has_epc1) suppressWarnings(as.numeric(eco_sub$PC1)) else if (has_eect1) suppressWarnings(as.numeric(eco_sub$ECT_PC1)) else rep(NA_real_, nrow(eco_sub))
  eco_sub$ec2 <- if (has_ec2) suppressWarnings(as.numeric(eco_sub$ecoregion_can2)) else if (has_epc2) suppressWarnings(as.numeric(eco_sub$PC2)) else if (has_eect2) suppressWarnings(as.numeric(eco_sub$ECT_PC2)) else rep(NA_real_, nrow(eco_sub))

  p_eco <- if (length(eco_lvls) == 2L && sum(is.finite(eco_sub$ec1)) >= 3L && (!any(is.finite(eco_sub$ec2)) || isTRUE(stats::sd(eco_sub$ec2, na.rm = TRUE) < 1e-6))) {
    s1 <- eco_sub[is.finite(eco_sub$ec1), , drop = FALSE]
    p_e1 <- ggplot2::ggplot(s1, ggplot2::aes(x = .data$ec1, color = .data$eco_group)) +
      ggplot2::geom_density(linewidth = 0.9, fill = NA) +
      ggplot2::geom_jitter(ggplot2::aes(y = -0.03, shape = .data$eco_group), height = 0.02, width = 0, size = 2.2, stroke = 0.85) +
      ggplot2::scale_color_manual(values = pal_eco, name = "EPA Level III Ecoregion") +
      ggplot2::scale_shape_manual(values = shp_eco, name = "EPA Level III Ecoregion") +
      theme_packera_pub() +
      ggplot2::labs(title = "A. Supervised EPA Level III Ecoregion CDA (1D)", subtitle = if (nzchar(eco_sub_1d)) eco_sub_1d else NULL, x = "Ecoregion Can1", y = "Density")
    apply_high_richness_legend_gg(p_e1, length(eco_lvls))
  } else if (sum(is.finite(eco_sub$ec1) & is.finite(eco_sub$ec2)) >= 2L) {
    s2 <- eco_sub[is.finite(eco_sub$ec1) & is.finite(eco_sub$ec2), , drop = FALSE]
    p_t <- ggplot2::ggplot(s2, ggplot2::aes(x = .data$ec1, y = .data$ec2, color = .data$eco_group, shape = .data$eco_group)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::geom_point(size = 2.4, stroke = 0.85, alpha = 0.82) +
      ggplot2::scale_color_manual(values = pal_eco, name = "EPA Level III Ecoregion") +
      ggplot2::scale_shape_manual(values = shp_eco, name = "EPA Level III Ecoregion") +
      theme_packera_pub() +
      ggplot2::labs(title = "A. Supervised EPA Level III Ecoregion Discriminant Space", subtitle = eco_sub_2d,
                    x = if (has_ec1) "Ecoregion Canonical Variate 1" else if (has_epc1) "Morphometric PC1" else "Topological ECT_PC1",
                    y = if (has_ec2) "Ecoregion Canonical Variate 2" else if (has_epc2) "Morphometric PC2" else "Topological ECT_PC2")
    if (length(eco_lvls) > 10L && nrow(s2) > 0L) {
      tab_er <- sort(table(s2$eco_group), decreasing = TRUE)
      top_er <- utils::head(if (any(tab_er >= 5L)) names(tab_er[tab_er >= 5L]) else names(tab_er), 10L)
      cent_er <- stats::aggregate(cbind(ec1, ec2) ~ eco_group, data = s2[s2$eco_group %in% top_er, , drop = FALSE], FUN = stats::median)
      if (requireNamespace("ggrepel", quietly = TRUE) && nrow(cent_er) > 0L) {
        p_t <- p_t + ggrepel::geom_label_repel(data = cent_er, ggplot2::aes(x = .data$ec1, y = .data$ec2, label = .data$eco_group, color = .data$eco_group),
                                               fill = grDevices::adjustcolor("white", alpha.f = 0.88), size = 2.65, max.overlaps = 14L, box.padding = 0.45, force = 3.0, show.legend = FALSE, inherit.aes = FALSE)
      } else {
        p_t <- add_centroid_repel_labels_gg(p_t, cent_er, "ec1", "ec2", "eco_group", color_col = "eco_group")
      }
    }
    apply_high_richness_legend_gg(p_t, length(eco_lvls))
  } else {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient multi-ecoregion coordinates\nfor supervised ecoregion CDA", color = "#6B7280", size = 3.3) +
      theme_packera_pub() + ggplot2::labs(title = "A. Supervised EPA Level III Ecoregion Space", x = NULL, y = NULL)
  }

  # Panel B: Institutional Herbarium Batch-Effect Variance Audit
  cand_b <- unique(c(batch_csv, file.path(dirname(fdir), "reports", "institutional_batch_effect_audit.csv"),
                     file.path(dirname(fdir), "reports", "batch_variance_audit.csv"),
                     file.path(dirname(dirname(fdir)), "data", "tables", "batch_variance_audit.csv"),
                     "outputs/reports/institutional_batch_effect_audit.csv", "data/tables/batch_variance_audit.csv"))
  cand_b <- cand_b[!is.na(cand_b) & nzchar(cand_b) & file.exists(cand_b)]
  batch_df <- if (length(cand_b) > 0L) tryCatch(utils::read.csv(cand_b[1L], stringsAsFactors = FALSE), error = function(e) NULL) else NULL
  bdf <- data.frame()

  p_batch <- if (!is.null(batch_df) && nrow(batch_df) > 0L) {
    if ("Term" %in% names(batch_df) && any(batch_df$Term == "institutionCode", na.rm = TRUE)) batch_df <- batch_df[!is.na(batch_df$Term) & batch_df$Term == "institutionCode", , drop = FALSE]
    f_col <- intersect(c("Response", "Feature", "Variable", "trait", "Term"), names(batch_df))[1L]
    r2_col <- intersect(c("Partial_R2_Institution", "partial_eta_sq", "R_squared", "R2_Institution", "R2", "eta_sq"), names(batch_df))[1L]
    q_col <- intersect(c("p_value_bh", "p_adj_bh", "q_value_BH", "p_adj", "q_value", "p_value", "P_value"), names(batch_df))[1L]
    bdf <- if (!is.na(f_col) && !is.na(r2_col)) {
      b <- data.frame(feat = as.character(batch_df[[f_col]]), r2 = suppressWarnings(as.numeric(batch_df[[r2_col]])),
                      qval = if (!is.na(q_col)) suppressWarnings(as.numeric(batch_df[[q_col]])) else rep(1.0, nrow(batch_df)), stringsAsFactors = FALSE)
      b <- b[is.finite(b$r2) & !is.na(b$feat) & nzchar(b$feat), , drop = FALSE]
      b[!duplicated(b$feat), , drop = FALSE]
    } else data.frame()
    if (nrow(bdf) > 0L) {
      bdf$sig <- ifelse(!is.na(bdf$qval) & bdf$qval < 0.05 & bdf$r2 >= 0.05, "Flagged (R2 >= 0.05, q < 0.05)", "Negligible Batch Effect")
      bdf$feat_lbl <- if (exists("format_morph_trait_labels", mode = "function")) format_morph_trait_labels(bdf$feat) else bdf$feat
      bdf$feat_lbl <- factor(bdf$feat_lbl, levels = unique(bdf$feat_lbl[order(bdf$r2)]))
      ggplot2::ggplot(bdf, ggplot2::aes(x = .data$r2, y = .data$feat_lbl, color = .data$sig)) +
        ggplot2::geom_vline(xintercept = 0.05, linetype = "dashed", color = "#D55E00", linewidth = 0.65) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$r2, y = .data$feat_lbl, yend = .data$feat_lbl), linewidth = 0.75) +
        ggplot2::geom_point(shape = 1, size = 2.8, stroke = 1.0) +
        ggplot2::scale_color_manual(values = c("Negligible Batch Effect" = "#0072B2", "Flagged (R2 >= 0.05, q < 0.05)" = "#D55E00"), name = "Batch Audit") +
        theme_packera_pub() +
        ggplot2::labs(title = "B. Institutional Herbarium Batch-Effect Audit", subtitle = "Taxon- and ecoregion-controlled ANCOVA partial R\u00b2 across herbaria (dashed line = 5% threshold)", x = "Institutional Partial R\u00b2", y = NULL)
    } else {
      ggplot2::ggplot() + theme_packera_pub() + ggplot2::labs(title = "B. Institutional Batch-Effect Audit")
    }
  } else {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Single-institution cohort\n(institutional batch variance N/A)", color = "#6B7280", size = 3.4) +
      theme_packera_pub() + ggplot2::labs(title = "B. Institutional Batch-Effect Audit", x = NULL, y = NULL)
  }

  plate_04c <- (p_eco | p_batch) + patchwork::plot_annotation(title = "Step 04: Ecoregional Morphometric Structuring & Herbarium Preservation Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2)))
  save_packera_png_300(plate_04c, file.path(fdir, "fig04c_ecoregion_and_batch_audit.png"), width = 13.6, height = max(6.4, 4.4 + 0.22 * max(length(eco_lvls), nrow(bdf))), also_copy_to = output_path)
}
