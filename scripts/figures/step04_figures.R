if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step04_figures.R
# Step 04 Canonical 300-DPI PNG Figures (RRPP Allometry, GMM/Student-t, CDA,
# Institutional Batch Quarantine, Multi-Organ Intervals & Sibling Confusion):
#   1. fig04a_foliar_allometry_audit.png
#   2. fig04b_gmm_cda_morphometrics.png (via step04b_gmm_cda_panels.R)
#   3. fig04c_ecoregion_and_batch_audit.png
#   4. fig04d_sibling_complex_confusion_and_organ_blocks.png (via step04d_diagnostic_figures.R)
# ==============================================================================

for (.s04_mod in c("step04b_gmm_cda_panels.R", "step04d_diagnostic_figures.R")) {
  for (.s04_p in c(file.path("scripts/figures", .s04_mod), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s04_mod))) {
    if (!is.na(.s04_p) && nzchar(.s04_p) && file.exists(.s04_p)) { source(.s04_p); break }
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
  y_pretty <- if (y_cand == "PC1_raw") "Raw Foliar Shape PC1" else if (y_cand == "PC1") "Symmetric Foliar Shape PC1" else "Blade Solidity"
  df$shape_y <- suppressWarnings(as.numeric(df[[y_cand]]))
  sub_a <- df[is.finite(df$cs_x) & is.finite(df$shape_y), , drop = FALSE]

  tier_chr <- if (is.null(scale_tier) || length(scale_tier) == 0L || is.na(scale_tier[1L]) || !nzchar(trimws(as.character(scale_tier)[1L]))) "verified_ruler" else trimws(as.character(scale_tier)[1L])
  is_cal_tier <- identical(tier_chr, "verified_ruler")
  tier_pretty <- if (is_cal_tier) "Verified Ruler (mm)" else gsub("_", " ", tier_chr)
  x_size_lbl <- if (is_cal_tier) expression(log[10]("Centroid Size [mm]")) else "log(Centroid Size) [uncalibrated]"
  within_tag <- if (is.finite(r2_within)) sprintf("Within-taxon R\u00b2 = %.3f (%s) | ", r2_within, format_pub_pvalue_r(p_within)) else ""
  retained_tag <- if (isTRUE(corrected)) "allometry-adjusted retained" else "raw harmonics retained"
  sub_stats <- sprintf("%sSize R\u00b2 = %.3f (%s) | Size \u00d7 Taxon R\u00b2 = %.3f (%s; %s)\nScale: %s | Decision: %s | Solid + 95%% CI: n \u2265 20, Dashed: 4 \u2264 n < 20",
                       within_tag, ifelse(is.finite(r2_size), r2_size, 0.0), format_pub_pvalue_r(p_size),
                       ifelse(is.finite(r2_int), r2_int, 0.0), format_pub_pvalue_r(p_int),
                       ifelse(!is.finite(p_int) || p_int > 0.05, "homogeneous slopes", "heterogeneous slopes"),
                       tier_pretty, retained_tag)

  is_high_n <- nrow(sub_a) > PACKERA_HIGH_N_THRESHOLD
  p_reg <- ggplot2::ggplot(sub_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y))
  if (is_high_n) {
    if (nrow(sub_a) >= 25L && stats::sd(sub_a$cs_x) > 1e-8 && stats::sd(sub_a$shape_y) > 1e-8) {
      p_reg <- p_reg + ggplot2::stat_density_2d(color = "#CBD5E1", linewidth = 0.30, bins = 7L, alpha = 0.65, show.legend = FALSE)
    }
    g_cnts_a <- table(sub_a$plot_group)
    big_g_a <- names(g_cnts_a)[as.integer(g_cnts_a) >= 20L]
    sm_g_a <- names(g_cnts_a)[as.integer(g_cnts_a) < 20L & as.integer(g_cnts_a) >= 4L]
    if (length(big_g_a) > 0L) {
      p_reg <- p_reg + ggplot2::geom_smooth(data = sub_a[sub_a$plot_group %in% big_g_a, , drop = FALSE], ggplot2::aes(color = .data$plot_group, fill = .data$plot_group), method = "lm", formula = y ~ x, se = TRUE, alpha = 0.12, linewidth = 0.9, show.legend = FALSE)
    }
    if (length(sm_g_a) > 0L) {
      p_reg <- p_reg + ggplot2::geom_smooth(data = sub_a[sub_a$plot_group %in% sm_g_a, , drop = FALSE], ggplot2::aes(color = .data$plot_group), method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", linewidth = 0.7, show.legend = FALSE)
    }
    cent_a <- stats::aggregate(cbind(cs_x, shape_y) ~ plot_group, data = sub_a, FUN = stats::median)
    cent_a$lbl <- abbreviate_icn_taxon(cent_a$plot_group, abbreviate_genus = TRUE)
    p_reg <- p_reg +
      ggplot2::geom_point(data = cent_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y), shape = 16L, size = 4.0, color = "white", inherit.aes = FALSE) +
      ggplot2::geom_point(data = cent_a, ggplot2::aes(x = .data$cs_x, y = .data$shape_y, color = .data$plot_group, shape = .data$plot_group), size = 3.1, stroke = 1.2, fill = NA, inherit.aes = FALSE) +
      ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
      ggplot2::scale_fill_manual(values = pal_map, guide = "none") +
      ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group")
    p_reg <- add_nomenclatural_type_layer_gg(p_reg, sub_a, "cs_x", "shape_y")
    type_obs_a <- if (exists("extract_type_obstacles_df", mode = "function")) extract_type_obstacles_df(sub_a, "cs_x", "shape_y") else NULL
    if (nrow(cent_a) >= 2L) p_reg <- add_centroid_repel_labels_gg(p_reg, cent_a, "cs_x", "shape_y", "lbl", color_col = "plot_group", size = 3.1, obstacle_df = type_obs_a)
    xlims_a <- robust_quantile_limits_r(sub_a$cs_x, probs = c(0.01, 0.99), pad_frac = 0.10)
    ylims_a <- robust_quantile_limits_r(sub_a$shape_y, probs = c(0.01, 0.99), pad_frac = 0.11)
    if (!is.null(xlims_a) && !is.null(ylims_a)) p_reg <- p_reg + ggplot2::coord_cartesian(xlim = xlims_a, ylim = ylims_a)
  } else {
    p_reg <- p_reg +
      ggplot2::geom_point(ggplot2::aes(color = .data$plot_group, shape = .data$plot_group), size = 2.4, stroke = 0.9, alpha = 0.82, fill = NA) +
      ggplot2::geom_smooth(ggplot2::aes(color = .data$plot_group), method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.85, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = pal_map, labels = lbl_exprs, name = "Taxon / Group") +
      ggplot2::scale_shape_manual(values = shp_map, labels = lbl_exprs, name = "Taxon / Group")
    p_reg <- add_nomenclatural_type_layer_gg(p_reg, sub_a, "cs_x", "shape_y")
  }
  p_reg <- p_reg + theme_packera_pub(base_size = 11.2) +
    ggplot2::labs(title = if (is_cal_tier) "A. Foliar Allometry Trajectories (Ruler-Calibrated)" else sprintf("A. Foliar Allometry Trajectories (%s)", tier_pretty),
                  subtitle = sub_stats, x = x_size_lbl, y = y_pretty) + ggplot2::theme(legend.position = "none")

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
      ggplot2::geom_vline(ggplot2::aes(xintercept = 0, linetype = "Null Slope (0)"), color = "#64748B", linewidth = 0.65)
    if (is.finite(pooled_beta)) p_f <- p_f + ggplot2::geom_vline(ggplot2::aes(xintercept = pooled_beta, linetype = "Pooled Within-Taxon Slope"), color = "#D55E00", linewidth = 0.7)
    p_f +
      ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, yend = .data$group), linewidth = 1.35, alpha = 0.88, lineend = "round") +
      ggplot2::geom_point(ggplot2::aes(x = .data$beta), shape = 21L, fill = "white", size = 2.8, stroke = 1.25) +
      ggplot2::scale_color_manual(values = pal_map, guide = "none") +
      ggplot2::scale_linetype_manual(values = c("Null Slope (0)" = "dotted", "Pooled Within-Taxon Slope" = "dashed"), name = NULL) +
      ggplot2::guides(linetype = ggplot2::guide_legend(override.aes = list(color = c("#64748B", "#D55E00")[seq_len(1L + is.finite(pooled_beta))]))) +
      ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE)) +
      theme_packera_pub(base_size = 11.2) + ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(
        title = "B. Within-Taxon Allometric Slopes (\u03b2 \u00b1 95% CI)",
        subtitle = if (is.finite(pooled_beta)) sprintf("Pooled within-taxon slope = %+.3f (dot = estimate, bar = 95%% CI)", pooled_beta) else "Per-taxon OLS shape-on-size slope estimates",
        x = sprintf("Allometric Slope (\u0394 %s per log10 Size)", y_pretty), y = NULL
      )
  } else {
    build_clean_1d_interval_gg(
      sub_a, val_col = "cs_x", group_col = "plot_group", pal_map = pal_map, shp_map = shp_map,
      title = if (is_cal_tier) "B. Calibrated Lamina Size Distribution" else "B. Uncalibrated Lamina Size Distribution",
      subtitle = "Median, IQR & 10th to 90th percentile interval", x_lbl = x_size_lbl, sort_by_median = FALSE
    )
  }

  leg_04a <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_groups, pal_map, shp_map = shp_map, counts_map = table(df$plot_group), title = "Taxon / Group", direction = "vertical")
  } else NULL
  ord_key_04a <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_a, is_high_n = is_high_n, has_contours = FALSE) else NULL
  top_04a <- if (!is.null(leg_04a)) (p_reg | leg_04a | p_rhs) + patchwork::plot_layout(widths = c(1.18, 0.38, 1.0)) else (p_reg | p_rhs) + patchwork::plot_layout(widths = c(1.22, 1.0))
  plate_04a <- if (!is.null(ord_key_04a)) (top_04a / ord_key_04a) + patchwork::plot_layout(heights = c(1.0, 0.11)) else top_04a
  plate_04a <- plate_04a + patchwork::plot_annotation(title = "Step 04: Multivariate Foliar Allometry & Ontogenetic Scaling Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
  save_packera_png_300(plate_04a, file.path(fdir, "fig04a_foliar_allometry_audit.png"), width = 15.0, height = max(6.8, 4.5 + 0.25 * length(active_groups)), also_copy_to = output_path)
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
      raw_fl <- if (exists("format_morph_trait_labels", mode = "function")) format_morph_trait_labels(bdf$feat) else bdf$feat
      bdf$feat_lbl <- if (exists("wrap_no_orphan_units_r", mode = "function")) wrap_no_orphan_units_r(raw_fl, width = 28L) else raw_fl
      bdf$feat_lbl <- factor(bdf$feat_lbl, levels = unique(bdf$feat_lbl[order(bdf$r2)]))
      ggplot2::ggplot(bdf, ggplot2::aes(x = .data$r2, y = .data$feat_lbl, color = .data$sig)) +
        ggplot2::geom_vline(xintercept = c(0.03, 0.05), linetype = c("dotted", "dashed"), color = c("#64748B", "#D55E00"), linewidth = 0.65) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$r2, y = .data$feat_lbl, yend = .data$feat_lbl), linewidth = 0.95) +
        ggplot2::geom_point(shape = 21L, fill = "white", size = 2.8, stroke = 1.15) +
        ggplot2::scale_color_manual(values = c("Clean (< Threshold)" = "#0072B2", "Quarantined / Flagged" = "#D55E00"), name = NULL) +
        theme_packera_pub(base_size = 11.0) + ggplot2::theme(legend.position = "bottom") +
        ggplot2::labs(title = "A. Herbarium Batch Quarantine Audit",
                      subtitle = "Taxon + ecoregion ANCOVA partial R\u00b2\n(3% visual, 5% physical gates)",
                      x = "Institutional Partial R\u00b2", y = NULL)
    } else ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "A. Institutional Batch Audit")
  } else {
    empty_packera_panel_gg("A. Institutional Batch-Effect Audit", "Single-institution cohort\n(institutional batch variance N/A)")
  }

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
      ad_e <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), eco_sub, "ec1", "ec2", "eco_group", pal_e, shp_e, contour_level = 0.50, legend_name = "EPA Ecoregion", overlay_types = TRUE)
      apply_high_richness_legend_gg(ad_e$plot + theme_packera_pub(base_size = 11.0) +
        ggplot2::labs(title = "B. Focal EPA Level III Ecoregion Structuring (Top 8)", subtitle = "Density + 50% core contours + regional centroids", x = "Ecoregion Can1 / PC1", y = "Ecoregion Can2 / PC2"), length(unique(eco_sub$eco_group)))
    } else {
      empty_packera_panel_gg("B. Focal Ecoregion Structuring", "Insufficient multi-ecoregion samples", text_size = 3.6)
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
      subtitle = "Calibrated median, IQR & 10th to 90th percentile interval (outline/ECT/vestiture on fig02c/03b)",
      x_lbl = "Calibrated Trait Value", ncol = 2L
    )
    ik_leg <- if (exists("build_interval_key_legend_gg", mode = "function")) build_interval_key_legend_gg("Interval Key") else NULL
    if (!is.null(ik_leg)) (p_nd_core / ik_leg) + patchwork::plot_layout(heights = c(1.0, 0.08)) else p_nd_core
  }

  p_b_u <- if (exists("free", envir = asNamespace("patchwork"), mode = "function")) patchwork::free(p_batch, type = "label", side = "l") else p_batch
  plate_04c <- (p_b_u | p_rhs) + patchwork::plot_layout(widths = c(0.95, 1.25)) +
    patchwork::plot_annotation(title = "Step 04: Institutional Batch Quarantine & Multi-Organ Diagnostic Intervals", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
  save_packera_png_300(plate_04c, file.path(fdir, "fig04c_ecoregion_and_batch_audit.png"), width = 14.6, height = max(7.6, 4.8 + 0.25 * max(length(sp_u), nrow(bdf))), also_copy_to = output_path)
}
