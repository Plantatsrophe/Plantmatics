if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step04d_diagnostic_figures.R
# Step 04 Plate 04D (`fig04d_sibling_complex_confusion_and_organ_blocks.png`):
#   1. Panel A: Row-normalized OOF confusion matrix ordered by sibling-complex
#      similarity (genus-wide) or regional/morphotype CV confusion (focal).
#   2. Panel B: Multi-organ anatomical block discriminatory contribution
#      (EFA Outline, ECT Topology, Physical Size, Margin/Base,
#      Ontogeny/Heteroblasty, Reproductive/Corymb, Underground Habit).
#   3. Panel C: Per-species OOF Recall (HGB+RDA vs. Linear CDA) + Spatial-Block
#      vs. LOIO CV benchmark & Rare-Taxon FriedmanRDA LR rescue alerts.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.STEP04D_ORGAN_BLOCKS <- list(
  "EFA Outline" = c("PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "solidity", "aspect_ratio", "circularity", "dissection_index"),
  "ECT Topology" = c("ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4", "ECT_PC5", "ECT_PC6", "ect_lobe_complexity"),
  "Physical Size" = c("log_centsize_mm", "log_blade_width_mm", "log_blade_length_mm", "log_area_mm2", "log_petiole_length_mm", "log_petiole_width_mm", "log_plant_height_cm", "blade_width_mm", "blade_length_mm"),
  "Margin & Base" = c("basal_cordate_index", "sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm", "margin_serration_index", "terminal_lobe_area_frac", "petiole_to_blade_ratio"),
  "Ontogeny & Heteroblasty" = c("ontogeny_efa_slope_pc1", "ontogeny_ect_slope_pc1", "ontogeny_solidity_slope", "ontogeny_ar_slope", "ontogeny_mid_curvature", "heteroblasty_efa_distance", "heteroblasty_ect_distance", "within_rosette_efa_dispersion", "basal_vs_cauline_solidity_delta", "cauline_solidity_med", "auriculate_clasping_score"),
  "Capitulum & Corymb" = c("involucre_height_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "log1p_capitulum_count", "phyllary_tip_melanism_l"),
  "Underground Habit" = c("root_spread_ar", "stolon_bridge_score", "root_crown_width_mm", "root_branching_density")
)

.kw_eta2_safe_04d <- function(x, g) {
  ok <- is.finite(x) & !is.na(g) & nzchar(g)
  if (sum(ok) < 12L) return(NA_real_)
  xv <- x[ok]; gv <- factor(g[ok])
  k <- nlevels(gv); n <- length(xv)
  if (k < 2L || n <= k + 1L) return(NA_real_)
  kt <- tryCatch(stats::kruskal.test(xv ~ gv), error = function(e) NULL)
  if (is.null(kt) || !is.finite(kt$statistic)) return(NA_real_)
  max(0.0, min(1.0, (as.numeric(kt$statistic) - k + 1.0) / max(1.0, n - k)))
}

.order_confusion_taxa_04d <- function(conf_pct) {
  if (nrow(conf_pct) <= 2L) return(rownames(conf_pct))
  sym_sim <- 0.5 * (conf_pct + t(conf_pct))
  diag(sym_sim) <- 100.0
  dm_mat <- matrix(pmax(0.0, 100.0 - as.numeric(sym_sim)), nrow = nrow(sym_sim), ncol = ncol(sym_sim), dimnames = dimnames(sym_sim))
  dist_m <- stats::as.dist(dm_mat)
  hc <- tryCatch(stats::hclust(dist_m, method = "average"), error = function(e) NULL)
  if (is.null(hc)) return(rownames(conf_pct))
  rownames(conf_pct)[hc$order]
}

.read_loio_benchmark_04d <- function(fdir) {
  cands <- c(
    file.path(dirname(fdir), "reports", "morph_cv_loio_benchmark.csv"),
    "outputs/reports/morph_cv_loio_benchmark.csv"
  )
  hit <- cands[file.exists(cands)][1L]
  if (is.na(hit) || !nzchar(hit)) return(NULL)
  tryCatch(utils::read.csv(hit, stringsAsFactors = FALSE), error = function(e) NULL)
}

render_step04d_diagnostic_png <- function(
  audit_df,
  cda_res = NULL,
  figures_dir = "outputs/figures",
  output_path = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  out_png <- if (!is.null(output_path) && nzchar(output_path)) output_path else file.path(figures_dir, "fig04d_sibling_complex_confusion_and_organ_blocks.png")
  fdir <- dirname(out_png)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  if (nrow(df) == 0L) return(invisible(""))

  sp_raw <- if ("species_standardized" %in% names(df)) trimws(as.character(df$species_standardized)) else rep("Unknown", nrow(df))
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  is_multi_sp <- length(sp_u) >= 2L

  # Determine true/predicted group columns (species in genus mode; ecoregion/morphotype in focal mode)
  if (is_multi_sp) {
    df$.true_grp <- sp_raw
    has_hgb <- "hgb_predicted_taxon" %in% names(df) && any(!is.na(df$hgb_predicted_taxon) & nzchar(as.character(df$hgb_predicted_taxon)))
    pred_col <- if (has_hgb) "hgb_predicted_taxon" else if ("cda_predicted_taxon" %in% names(df)) "cda_predicted_taxon" else NULL
    df$.pred_grp <- if (!is.null(pred_col)) trimws(as.character(df[[pred_col]])) else NA_character_
    mode_lbl <- if (identical(pred_col, "hgb_predicted_taxon")) "HGB Multi-Organ (Spatial-Block OOF)" else "Ledoit-Wolf Shrinkage CDA"
    has_lin_col <- "linear_cda_predicted_taxon" %in% names(df) && any(!is.na(df$linear_cda_predicted_taxon) & nzchar(as.character(df$linear_cda_predicted_taxon)))
    if (!is.null(cda_res) && !is.null(cda_res$linear_cda_predicted_taxon) && length(cda_res$linear_cda_predicted_taxon) == nrow(df)) {
      df$.lin_pred_grp <- trimws(as.character(cda_res$linear_cda_predicted_taxon))
      lin_lbl <- "Linear Shrinkage CDA (OOF)"
    } else if (has_lin_col) {
      df$.lin_pred_grp <- trimws(as.character(df$linear_cda_predicted_taxon))
      lin_lbl <- "Linear Shrinkage CDA (OOF)"
    } else if (has_hgb && "cda_predicted_taxon" %in% names(df)) {
      df$.lin_pred_grp <- trimws(as.character(df$cda_predicted_taxon))
      lin_lbl <- "OOF HGB + LDA Ensemble"
    } else {
      df$.lin_pred_grp <- NA_character_; lin_lbl <- "Linear Shrinkage CDA (OOF)"
    }
  } else {
    g_info <- resolve_adaptive_group_col_r(df)
    df$.true_grp <- g_info$values
    pred_col <- if ("ecoregion_cda_predicted" %in% names(df) && identical(g_info$col, "regional_group")) "ecoregion_cda_predicted" else NULL
    df$.pred_grp <- if (!is.null(pred_col)) trimws(as.character(df[[pred_col]])) else df$.true_grp
    df$.lin_pred_grp <- NA_character_; lin_lbl <- "Linear Shrinkage CDA"
    mode_lbl <- sprintf("Focal Intraspecific (%s)", g_info$mode_label)
  }

  # Restrict confusion audit to active anchors when available (prevents Bronze noise inflation)
  is_bas_04d <- if ("morph_tier_source" %in% names(df)) is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
  eval_mask <- (if (any(is_bas_04d)) is_bas_04d else rep(TRUE, nrow(df))) &
    !is.na(df$.true_grp) & nzchar(df$.true_grp) & df$.true_grp != "Unknown" &
    !is.na(df$.pred_grp) & nzchar(df$.pred_grp) & df$.pred_grp != "Unknown"
  if ("is_passive" %in% names(df)) {
    act_m <- eval_mask & (!as.logical(df$is_passive) | is.na(df$is_passive))
    if (sum(act_m) >= 15L) eval_mask <- act_m
  }
  ev_df <- df[eval_mask, , drop = FALSE]
  grp_u <- sort(unique(ev_df$.true_grp))
  if (length(grp_u) > 20L) {
    grp_u <- names(utils::head(sort(table(ev_df$.true_grp), decreasing = TRUE), 18L))
    ev_df <- ev_df[ev_df$.true_grp %in% grp_u, , drop = FALSE]
  }
  pal_map <- get_combinatorial_palette_r(grp_u)

  # Panel A: Row-Normalized Sibling-Complex Confusion Matrix
  p_conf <- if (nrow(ev_df) >= 6L && length(grp_u) >= 2L) {
    cm_raw <- table(True = factor(ev_df$.true_grp, levels = grp_u), Pred = factor(ev_df$.pred_grp, levels = grp_u))
    row_tot <- pmax(1.0, rowSums(cm_raw))
    cm_pct <- sweep(as.matrix(cm_raw), 1L, row_tot, "/") * 100.0
    ord_tx <- .order_confusion_taxa_04d(cm_pct)
    cm_pct <- cm_pct[ord_tx, ord_tx, drop = FALSE]
    cm_cnt <- as.matrix(cm_raw)[ord_tx, ord_tx, drop = FALSE]
    fmt_nm <- function(v) if (is_multi_sp && exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(v, abbreviate_genus = TRUE) else gsub("_", " ", v)
    ord_short <- fmt_nm(ord_tx)
    cm_df <- expand.grid(True = ord_short, Pred = ord_short, stringsAsFactors = FALSE)
    cm_df$Pct <- as.numeric(cm_pct)
    cm_df$Cnt <- as.integer(cm_cnt)
    cm_df$is_diag <- cm_df$True == cm_df$Pred
    cm_df$lbl <- ifelse(cm_df$is_diag, sprintf("%.0f%%", cm_df$Pct), ifelse(cm_df$Pct >= 4.0, sprintf("%.0f", cm_df$Pct), ""))
    cm_df$True <- factor(cm_df$True, levels = rev(ord_short))
    cm_df$Pred <- factor(cm_df$Pred, levels = ord_short)
    ov_acc <- 100.0 * sum(diag(cm_cnt)) / max(1L, sum(cm_cnt))
    bal_acc <- mean(diag(cm_pct), na.rm = TRUE)
    txt_sz <- if (length(ord_tx) > 12L) 2.35 else 2.85
    ggplot2::ggplot(cm_df, ggplot2::aes(x = .data$Pred, y = .data$True, fill = .data$Pct)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.45) +
      ggplot2::geom_text(ggplot2::aes(label = .data$lbl, fontface = ifelse(.data$is_diag, "bold", "plain")),
                         size = txt_sz, color = ifelse(cm_df$Pct > 48.0, "white", "#111827")) +
      ggplot2::scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 100), name = "Row %") +
      theme_packera_pub(base_size = 9.0) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 38, hjust = 1, face = if (is_multi_sp) "italic" else "plain", size = 7.6),
        axis.text.y = ggplot2::element_text(face = if (is_multi_sp) "italic" else "plain", size = 7.6)
      ) +
      ggplot2::labs(
        title = "A. Sibling-Complex Ordered OOF Confusion Matrix",
        subtitle = sprintf("%s | Overall = %.1f%%, Balanced = %.1f%% (n = %d; off-diag >= 4%% shown)", mode_lbl, ov_acc, bal_acc, sum(cm_cnt)),
        x = "Predicted Taxon / Group", y = "Curated Taxon / Group"
      )
  } else {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Single-group cohort\n(cross-taxon confusion matrix N/A)", color = "#6B7280", size = 3.2) +
      theme_packera_pub(base_size = 9.2) + ggplot2::labs(title = "A. Classification Confusion Matrix", x = NULL, y = NULL)
  }

  # Panel B: Multi-Organ Anatomical Block Discriminatory Contribution (Mean & Max Kruskal-Wallis eta2)
  blk_rows <- list(); bas_blks_04d <- c("EFA Outline", "ECT Topology", "Physical Size", "Margin & Base")
  for (bnm in names(.STEP04D_ORGAN_BLOCKS)) {
    bcols <- intersect(.STEP04D_ORGAN_BLOCKS[[bnm]], names(df))
    if (length(bcols) == 0L) next
    e2s <- vapply(bcols, function(cc) {
      vv <- suppressWarnings(as.numeric(df[[cc]])); if ((bnm %in% bas_blks_04d) && !identical(cc, "log_plant_height_cm")) vv[!is_bas_04d] <- NA_real_
      .kw_eta2_safe_04d(vv, df$.true_grp)
    }, numeric(1))
    e2s <- e2s[is.finite(e2s)]
    if (length(e2s) == 0L) next
    blk_rows[[length(blk_rows) + 1L]] <- data.frame(
      block = bnm, n_traits = length(e2s), mean_eta2 = mean(e2s), max_eta2 = max(e2s),
      top_trait = names(e2s)[which.max(e2s)], stringsAsFactors = FALSE
    )
  }
  p_blk <- if (length(blk_rows) > 0L) {
    bdf <- do.call(rbind, blk_rows)
    bdf <- bdf[order(bdf$max_eta2, decreasing = FALSE), , drop = FALSE]
    bdf$block_lbl <- factor(sprintf("%s (%d)", bdf$block, bdf$n_traits), levels = sprintf("%s (%d)", bdf$block, bdf$n_traits))
    ggplot2::ggplot(bdf, ggplot2::aes(y = .data$block_lbl)) +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$max_eta2, yend = .data$block_lbl), color = "#CBD5E1", linewidth = 2.6, lineend = "round") +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$mean_eta2, yend = .data$block_lbl, color = "Block Mean eta2"), linewidth = 4.2, lineend = "round") +
      ggplot2::geom_point(ggplot2::aes(x = .data$max_eta2, color = "Strongest Single Trait"), shape = 21L, fill = "white", size = 2.6, stroke = 1.2) +
      ggplot2::geom_text(ggplot2::aes(x = .data$max_eta2 + 0.015, label = sprintf("max=%.2f", .data$max_eta2)), hjust = 0, size = 2.55, color = "#334155") +
      ggplot2::scale_color_manual(values = c("Block Mean eta2" = "#0072B2", "Strongest Single Trait" = "#D55E00"), name = NULL) +
      ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(shape = c(NA, 21L), linewidth = c(3.5, 0), fill = "white"))) +
      ggplot2::scale_x_continuous(limits = c(0, min(1.05, max(bdf$max_eta2, 0.25) * 1.28))) +
      theme_packera_pub(base_size = 9.0) + ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(
        title = "B. Multi-Organ Anatomical Block Signal",
        subtitle = "Kruskal-Wallis taxonomic effect size across anatomical organ blocks",
        x = expression("Taxonomic Effect Size (" * eta^2 * ")"), y = NULL
      )
  } else {
    ggplot2::ggplot() + theme_packera_pub(base_size = 9.2) + ggplot2::labs(title = "B. Multi-Organ Anatomical Block Signal", subtitle = "Single-group or missing multi-organ traits")
  }

  # Panel C: Per-Species OOF Recall (Hybrid HGB+RDA vs. Linear CDA) + LOIO Benchmark + Rare-Taxon LR Alerts
  bench_df <- .read_loio_benchmark_04d(fdir)
  sp_cv <- if ("morph_spatial_cv_acc" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$morph_spatial_cv_acc))))) stats::median(suppressWarnings(as.numeric(df$morph_spatial_cv_acc)), na.rm = TRUE) else NA_real_
  loio_cv <- if ("morph_loio_cv_acc" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$morph_loio_cv_acc))))) stats::median(suppressWarnings(as.numeric(df$morph_loio_cv_acc)), na.rm = TRUE) else NA_real_
  if (!is.finite(loio_cv) && !is.null(bench_df) && "cv_scheme" %in% names(bench_df)) {
    lr <- bench_df[grepl("Institution|LOIO", bench_df$cv_scheme, ignore.case = TRUE), , drop = FALSE]
    if (nrow(lr) > 0L && "overall_acc" %in% names(lr)) loio_cv <- suppressWarnings(as.numeric(lr$overall_acc[1L]))
  }
  n_rare_lr <- if ("rare_taxon_lr_alert" %in% names(df)) sum(suppressWarnings(as.integer(df$rare_taxon_lr_alert)) == 1L, na.rm = TRUE) else 0L

  p_rec <- if (nrow(ev_df) >= 6L && length(grp_u) >= 2L) {
    rec_rows <- lapply(grp_u, function(g) {
      sg <- ev_df[ev_df$.true_grp == g, , drop = FALSE]
      r_main <- 100.0 * mean(sg$.pred_grp == g, na.rm = TRUE)
      r_lin <- if (is_multi_sp && ".lin_pred_grp" %in% names(sg) && any(!is.na(sg$.lin_pred_grp))) {
        100.0 * mean(sg$.lin_pred_grp == g, na.rm = TRUE)
      } else NA_real_
      n_lr_g <- if ("rare_taxon_lr_alert" %in% names(sg)) sum(suppressWarnings(as.integer(sg$rare_taxon_lr_alert)) == 1L, na.rm = TRUE) else 0L
      data.frame(group = g, n = nrow(sg), recall_main = r_main, recall_lin = r_lin, n_lr = n_lr_g, stringsAsFactors = FALSE)
    })
    rdf <- do.call(rbind, rec_rows)
    rdf <- rdf[order(rdf$recall_main, decreasing = FALSE), , drop = FALSE]
    rdf$group <- factor(rdf$group, levels = rdf$group)
    has_lin <- any(is.finite(rdf$recall_lin))
    bench_sub <- paste(c(
      if (is.finite(sp_cv)) sprintf("Spatial-Block CV = %.1f%%", 100.0 * sp_cv) else NULL,
      if (is.finite(loio_cv)) sprintf("LOIO CV = %.1f%%", 100.0 * loio_cv) else NULL,
      sprintf("Rare-Taxon LR Alerts = %d", n_rare_lr)
    ), collapse = " | ")
    p_r <- ggplot2::ggplot(rdf, ggplot2::aes(y = .data$group))
    if (is.finite(loio_cv)) p_r <- p_r + ggplot2::geom_vline(ggplot2::aes(xintercept = 100.0 * loio_cv, linetype = "LOIO CV Mean"), color = "#64748B", linewidth = 0.6)
    main_lbl <- if (identical(pred_col, "hgb_predicted_taxon")) "HGB (Spatial-Block OOF)" else "Shrinkage CDA"
    if (has_lin) {
      p_r <- p_r +
        ggplot2::geom_segment(ggplot2::aes(x = .data$recall_lin, xend = .data$recall_main, yend = .data$group), color = "#94A3B8", linewidth = 1.1) +
        ggplot2::geom_point(ggplot2::aes(x = .data$recall_lin, shape = lin_lbl), size = 2.4, stroke = 0.9, color = "#64748B")
    } else {
      p_r <- p_r + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$recall_main, yend = .data$group), color = "#CBD5E1", linewidth = 1.4)
    }
    shp_vals <- stats::setNames(c(16L, 1L), c(main_lbl, lin_lbl))
    p_r +
      ggplot2::geom_point(ggplot2::aes(x = .data$recall_main, color = .data$group, shape = main_lbl), size = 2.8) +
      ggplot2::geom_text(ggplot2::aes(x = pmin(98.5, pmax(.data$recall_main, ifelse(is.finite(.data$recall_lin), .data$recall_lin, .data$recall_main)) + 2.8), label = ifelse(.data$n_lr > 0L, sprintf("%.0f%% (+%d LR)", .data$recall_main, .data$n_lr), sprintf("%.0f%%", .data$recall_main))),
                         hjust = 0, size = 2.45, color = "#111827") +
      ggplot2::scale_color_manual(values = pal_map, guide = "none") +
      ggplot2::scale_shape_manual(values = shp_vals, name = NULL) +
      (if (is.finite(loio_cv)) ggplot2::scale_linetype_manual(values = c("LOIO CV Mean" = "dotted"), name = NULL) else NULL) +
      ggplot2::scale_y_discrete(labels = .format_group_axis_labels_r(as.character(rdf$group))) +
      ggplot2::scale_x_continuous(limits = c(0, 114), breaks = c(0, 25, 50, 75, 100)) +
      theme_packera_pub(base_size = 9.0) +
      ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(title = "C. Per-Taxon Recall & Rare-Taxon LR Rescue", subtitle = if (nzchar(bench_sub)) bench_sub else "Out-of-fold taxonomic recall comparison", x = "Out-of-Fold Recall (%)", y = NULL)
  } else {
    ggplot2::ggplot() + theme_packera_pub(base_size = 9.2) + ggplot2::labs(title = "C. Per-Taxon Recall & Rare-Taxon LR Rescue", subtitle = "Requires >= 2 evaluated groups")
  }

  dyn_h <- max(9.6, 5.8 + 0.28 * length(grp_u))
  plate_04d <- (p_conf | (p_blk / p_rec)) + patchwork::plot_layout(widths = c(1.22, 1.0)) +
    patchwork::plot_annotation(
      title = "Step 04: Sibling-Complex Confusion, Multi-Organ Block Contribution & Spatial/LOIO Recall",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2))
    )
  save_packera_png_300(plate_04d, out_png, width = 14.8, height = dyn_h)
}
