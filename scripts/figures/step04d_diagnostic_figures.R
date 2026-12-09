if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step04d_diagnostic_figures.R
# Step 04 Plate 04D (`fig04d_sibling_complex_confusion_and_organ_blocks.png`):
#   A. Sibling-complex (or named EPA ecoregion) row-normalized OOF confusion matrix
#   B. Multi-organ anatomical block signal with strongest single-trait callouts
#   C. Per-taxon (or per-ecoregion) OOF recall with locked monograph palette,
#      zero-collision label placement, and LOIO/Spatial-Block benchmarks.
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.STEP04D_ORGAN_BLOCKS <- list(
  "EFA Outline" = c("PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "solidity", "aspect_ratio", "circularity", "dissection_index"),
  "ECT Topology" = c("ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4", "ECT_PC5", "ECT_PC6", "ect_lobe_complexity"),
  "Physical Size" = c("log_centsize_mm", "log_blade_width_mm", "log_blade_length_mm", "log_area_mm2", "log_petiole_length_mm", "log_petiole_width_mm", "log_plant_height_cm", "blade_width_mm", "blade_length_mm"),
  "Margin & Base" = c("basal_cordate_index", "sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm", "margin_serration_index", "terminal_lobe_area_frac", "petiole_to_blade_ratio"),
  "Ontogeny & Heteroblasty" = c("ontogeny_efa_slope_pc1", "ontogeny_ect_slope_pc1", "ontogeny_solidity_slope", "ontogeny_ar_slope", "ontogeny_mid_curvature", "heteroblasty_efa_distance", "heteroblasty_ect_distance", "within_rosette_efa_dispersion", "basal_vs_cauline_solidity_delta", "cauline_solidity_med", "auriculate_clasping_score"),
  "Capitulum & Corymb" = c("involucre_height_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "log1p_capitulum_count", "phyllary_tip_melanism_l"),
  "Vestiture & Indumentum" = c("vest_wool_whiteness_idx", "vest_white_wool_frac", "axil_wool_gabor_aniso", "axil_wool_glcm_contrast", "abaxial_cie_l_sheet_delta"),
  "Underground Habit" = c("root_spread_ar", "stolon_bridge_score", "root_crown_width_mm", "root_branching_density")
)

.SHORT_TRAIT_04D <- c(
  ontogeny_ect_slope_pc1 = "ECT ontogeny slope", ontogeny_efa_slope_pc1 = "EFA ontogeny slope",
  ontogeny_solidity_slope = "solidity slope", ontogeny_ar_slope = "AR slope",
  heteroblasty_ect_distance = "ECT heteroblasty", heteroblasty_efa_distance = "EFA heteroblasty",
  within_rosette_efa_dispersion = "rosette dispersion", cauline_solidity_med = "cauline solidity",
  auriculate_clasping_score = "stem clasping", ect_lobe_complexity = "ECT lobe complexity",
  aspect_ratio = "aspect ratio", solidity = "solidity", dissection_index = "dissection index",
  circularity = "circularity", involucre_height_mm = "involucre height",
  corymb_peduncle_spacing_mm = "peduncle spacing", corymb_span_mm = "corymb span",
  log1p_capitulum_count = "capitulum count", phyllary_tip_melanism_l = "phyllary melanism",
  log_blade_width_mm = "blade width", blade_width_mm = "blade width",
  log_blade_length_mm = "blade length", blade_length_mm = "blade length",
  log_petiole_width_mm = "petiole width", log_petiole_length_mm = "petiole length",
  log_centsize_mm = "centroid size", log_area_mm2 = "lamina area", log_plant_height_cm = "plant height",
  sinus_indentation_ratio = "sinus indentation", basal_cordate_index = "cordate sinus",
  tooth_freq_per_cm = "tooth density", lateral_lobe_count = "lobe count",
  margin_serration_index = "margin serration", petiole_to_blade_ratio = "petiole:blade",
  stolon_bridge_score = "stolon bridge", root_crown_width_mm = "root crown width",
  root_branching_density = "root branching", root_spread_ar = "underground clonality",
  vest_wool_whiteness_idx = "wool whiteness", vest_white_wool_frac = "white wool frac",
  axil_wool_gabor_aniso = "axil wool aniso", axil_wool_glcm_contrast = "axil wool contrast",
  abaxial_cie_l_sheet_delta = "abaxial brightness"
)

.short_top_trait_04d <- function(nm) {
  s <- trimws(as.character(nm)[1L])
  if (s %in% names(.SHORT_TRAIT_04D)) return(.SHORT_TRAIT_04D[[s]])
  if (grepl("^ECT_PC[0-9]+$", s)) return(sub("_", " ", s))
  if (grepl("^PC[0-9]+$", s)) return(paste("EFA", s))
  gsub("_", " ", s)
}

.theme_open_04d <- function(base_size = 10.8) {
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

.kw_eta2_safe_04d <- function(x, g) {
  ok <- is.finite(x) & !is.na(g) & nzchar(g)
  if (sum(ok) < 12L) return(NA_real_)
  xv <- x[ok]; gv <- factor(g[ok]); k <- nlevels(gv); n <- length(xv)
  if (k < 2L || n <= k + 1L) return(NA_real_)
  kt <- tryCatch(stats::kruskal.test(xv ~ gv), error = function(e) NULL)
  if (is.null(kt) || !is.finite(kt$statistic)) return(NA_real_)
  max(0.0, min(1.0, (as.numeric(kt$statistic) - k + 1.0) / max(1.0, n - k)))
}

.order_confusion_taxa_04d <- function(conf_pct) {
  if (nrow(conf_pct) <= 2L) return(rownames(conf_pct))
  sym_sim <- 0.5 * (conf_pct + t(conf_pct)); diag(sym_sim) <- 100.0
  dm_mat <- matrix(pmax(0.0, 100.0 - as.numeric(sym_sim)), nrow = nrow(sym_sim), ncol = ncol(sym_sim), dimnames = dimnames(sym_sim))
  hc <- tryCatch(stats::hclust(stats::as.dist(dm_mat), method = "average"), error = function(e) NULL)
  if (is.null(hc)) rownames(conf_pct) else rownames(conf_pct)[hc$order]
}

.read_loio_benchmark_04d <- function(fdir) {
  cands <- c(file.path(dirname(fdir), "reports", "morph_cv_loio_benchmark.csv"), "outputs/reports/morph_cv_loio_benchmark.csv")
  hit <- cands[file.exists(cands)][1L]
  if (is.na(hit) || !nzchar(hit)) return(NULL)
  tryCatch(utils::read.csv(hit, stringsAsFactors = FALSE), error = function(e) NULL)
}

render_step04d_diagnostic_png <- function(audit_df, cda_res = NULL, figures_dir = "outputs/figures", output_path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  out_png <- if (!is.null(output_path) && nzchar(output_path)) output_path else file.path(figures_dir, "fig04d_sibling_complex_confusion_and_organ_blocks.png")
  fdir <- dirname(out_png); dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  if (nrow(df) == 0L) return(invisible(""))

  sp_raw <- if ("species_standardized" %in% names(df)) trimws(as.character(df$species_standardized)) else rep("Unknown", nrow(df))
  is_nov_04d <- (tolower(sp_raw) == "packera sp. nov.") | (if ("concept_synonymy_status" %in% names(df)) trimws(as.character(df$concept_synonymy_status)) == "Putative_Novel_Query" else rep(FALSE, nrow(df)))
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown" & !is_nov_04d]))
  is_multi_sp <- length(sp_u) >= 2L
  focal_sp <- if (length(sp_u) == 1L) sp_u[1L] else ""

  if (is_multi_sp) {
    df$.true_grp <- sp_raw
    has_hgb <- "hgb_predicted_taxon" %in% names(df) && any(!is.na(df$hgb_predicted_taxon) & nzchar(as.character(df$hgb_predicted_taxon)))
    pred_col <- if (has_hgb) "hgb_predicted_taxon" else if ("cda_predicted_taxon" %in% names(df)) "cda_predicted_taxon" else NULL
    df$.pred_grp <- if (!is.null(pred_col)) trimws(as.character(df[[pred_col]])) else NA_character_
    mode_lbl <- if (identical(pred_col, "hgb_predicted_taxon")) "HGB Multi-Organ (Spatial-Block OOF)" else "Ledoit-Wolf Shrinkage CDA"
    has_lin_col <- "linear_cda_predicted_taxon" %in% names(df) && any(!is.na(df$linear_cda_predicted_taxon) & nzchar(as.character(df$linear_cda_predicted_taxon)))
    if (!is.null(cda_res) && !is.null(cda_res$linear_cda_predicted_taxon) && length(cda_res$linear_cda_predicted_taxon) == nrow(df)) {
      df$.lin_pred_grp <- trimws(as.character(cda_res$linear_cda_predicted_taxon)); lin_lbl <- "Linear Shrinkage CDA (OOF)"
    } else if (has_lin_col) {
      df$.lin_pred_grp <- trimws(as.character(df$linear_cda_predicted_taxon)); lin_lbl <- "Linear Shrinkage CDA (OOF)"
    } else if (has_hgb && "cda_predicted_taxon" %in% names(df)) {
      df$.lin_pred_grp <- trimws(as.character(df$cda_predicted_taxon)); lin_lbl <- "OOF HGB + LDA Ensemble"
    } else {
      df$.lin_pred_grp <- NA_character_; lin_lbl <- "Linear Shrinkage CDA (OOF)"
    }
  } else {
    rv <- if ("regional_group" %in% names(df)) trimws(as.character(df$regional_group)) else rep("", nrow(df))
    ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "nan", "none", "unknown", "unassigned"))
    rtab <- if (any(ok_r)) sort(table(rv[ok_r]), decreasing = TRUE) else integer(0)
    top_r <- utils::head(names(rtab)[rtab >= 5L], 8L)
    df$.true_grp <- ifelse(rv %in% top_r, rv, "")
    pred_col <- if ("ecoregion_cda_predicted" %in% names(df)) "ecoregion_cda_predicted" else NULL
    p_raw <- if (!is.null(pred_col)) trimws(as.character(df[[pred_col]])) else df$.true_grp
    df$.pred_grp <- ifelse(p_raw %in% top_r, p_raw, "")
    df$.lin_pred_grp <- NA_character_; lin_lbl <- "Linear Shrinkage CDA"
    mode_lbl <- "Named EPA Level III Ecoregions (OOF CDA)"
  }

  is_bas_04d <- if ("morph_tier_source" %in% names(df)) is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
  eval_mask <- (if (any(is_bas_04d)) is_bas_04d else rep(TRUE, nrow(df))) &
    (!is_nov_04d) &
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
  pal_map <- if (is_multi_sp) {
    if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(grp_u) else get_combinatorial_palette_r(grp_u)
  } else {
    if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(grp_u) else get_combinatorial_palette_r(grp_u)
  }

  # Panel A: Row-Normalized Confusion Matrix
  p_conf <- if (nrow(ev_df) >= 6L && length(grp_u) >= 2L) {
    cm_raw <- table(True = factor(ev_df$.true_grp, levels = grp_u), Pred = factor(ev_df$.pred_grp, levels = grp_u))
    cm_pct <- sweep(as.matrix(cm_raw), 1L, pmax(1.0, rowSums(cm_raw)), "/") * 100.0
    ord_tx <- .order_confusion_taxa_04d(cm_pct)
    cm_pct <- cm_pct[ord_tx, ord_tx, drop = FALSE]; cm_cnt <- as.matrix(cm_raw)[ord_tx, ord_tx, drop = FALSE]
    cm_df <- expand.grid(True = ord_tx, Pred = ord_tx, stringsAsFactors = FALSE)
    cm_df$Pct <- as.numeric(cm_pct); cm_df$Cnt <- as.integer(cm_cnt); cm_df$is_diag <- cm_df$True == cm_df$Pred
    cm_df$lbl <- ifelse(cm_df$is_diag | cm_df$Pct >= 4.0, sprintf("%.0f%%", cm_df$Pct), "")
    cm_df$True <- factor(cm_df$True, levels = rev(ord_tx)); cm_df$Pred <- factor(cm_df$Pred, levels = ord_tx)
    ov_acc <- 100.0 * sum(diag(cm_cnt)) / max(1L, sum(cm_cnt)); bal_acc <- mean(diag(cm_pct), na.rm = TRUE)
    txt_sz <- if (length(ord_tx) > 12L) 2.75 else 3.25
    ax_lbl_fn <- if (is_multi_sp) icn_discrete_labeller(abbreviate_genus = TRUE) else function(v) gsub("_", " ", v)
    ggplot2::ggplot(cm_df, ggplot2::aes(x = .data$Pred, y = .data$True, fill = .data$Pct)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.50) +
      ggplot2::geom_text(ggplot2::aes(label = .data$lbl, fontface = ifelse(.data$is_diag, "bold", "plain")), size = txt_sz, color = ifelse(cm_df$Pct >= 42.0, "white", "#0F172A")) +
      ggplot2::scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 100), name = "Row %") +
      ggplot2::scale_x_discrete(labels = ax_lbl_fn) + ggplot2::scale_y_discrete(labels = ax_lbl_fn) +
      .theme_open_04d(base_size = 10.8) +
      ggplot2::theme(panel.grid.major = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_text(angle = 36, hjust = 1, size = 9.2), axis.text.y = ggplot2::element_text(size = 9.2),
                     plot.margin = ggplot2::margin(3, 6, 4, 4)) +
      ggplot2::labs(
        title = if (is_multi_sp) "A. Sibling-Complex Ordered OOF Confusion Matrix" else "A. EPA Level III Ecoregion OOF Confusion Matrix",
        subtitle = sprintf("%s | Overall = %.1f%%, Bal. = %.1f%% (n = %d; \u2265 4%% shown)", mode_lbl, ov_acc, bal_acc, sum(cm_cnt)),
        x = if (is_multi_sp) "Predicted Taxon" else "Predicted EPA Ecoregion",
        y = if (is_multi_sp) "Curated Taxon" else "True EPA Ecoregion"
      )
  } else {
    empty_packera_panel_gg("A. Classification Confusion Matrix", "Single-group cohort\n(confusion matrix N/A)", base_size = 10.8, text_size = 3.6)
  }

  # Panel B: Multi-Organ Anatomical Block Signal (with strongest single-trait callouts)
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
    blk_rows[[length(blk_rows) + 1L]] <- data.frame(block = bnm, n_traits = length(e2s), mean_eta2 = mean(e2s), max_eta2 = max(e2s), top_trait = names(e2s)[which.max(e2s)], stringsAsFactors = FALSE)
  }
  p_blk <- if (length(blk_rows) > 0L) {
    bdf <- do.call(rbind, blk_rows); bdf <- bdf[order(bdf$max_eta2, decreasing = FALSE), , drop = FALSE]
    bdf$block_lbl <- factor(sprintf("%s (%d)", bdf$block, bdf$n_traits), levels = sprintf("%s (%d)", bdf$block, bdf$n_traits))
    bdf$top_lbl <- sprintf("%.2f (%s)", bdf$max_eta2, vapply(bdf$top_trait, .short_top_trait_04d, character(1)))
    max_e2 <- max(bdf$max_eta2, 0.20)
    dx_pad <- 0.032 * max_e2; x_hi_b <- max_e2 * 1.65
    x_brks_b <- pretty(c(0, min(1.0, max_e2 * 1.15)), n = 5L); x_brks_b <- x_brks_b[x_brks_b >= 0 & x_brks_b <= 1.0]
    ggplot2::ggplot(bdf, ggplot2::aes(y = .data$block_lbl)) +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$max_eta2, yend = .data$block_lbl), color = "#CBD5E1", linewidth = 2.6, lineend = "round") +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$mean_eta2, yend = .data$block_lbl, color = "Block Mean \u03b7\u00b2"), linewidth = 4.2, lineend = "round") +
      ggplot2::geom_point(ggplot2::aes(x = .data$max_eta2, color = "Strongest Single Trait"), shape = 21L, fill = "white", size = 2.8, stroke = 1.25) +
      ggplot2::geom_text(ggplot2::aes(x = .data$max_eta2 + dx_pad, label = .data$top_lbl), hjust = 0, size = 2.90, color = "#334155") +
      ggplot2::scale_color_manual(values = c("Block Mean \u03b7\u00b2" = "#0072B2", "Strongest Single Trait" = "#D55E00"), name = NULL) +
      ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(shape = c(NA, 21L), linewidth = c(3.5, 0), fill = "white"))) +
      ggplot2::scale_x_continuous(limits = c(0, x_hi_b), breaks = x_brks_b, expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
      .theme_open_04d(base_size = 10.6) + ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank(), plot.margin = ggplot2::margin(3, 6, 4, 6)) +
      ggplot2::labs(
        title = "B. Multi-Organ Anatomical Block Signal",
        subtitle = if (is_multi_sp) "Kruskal-Wallis taxonomic effect size across organ blocks" else "Kruskal-Wallis regional effect size across organ blocks",
        x = if (is_multi_sp) expression("Taxonomic Effect Size (" * eta^2 * ")") else expression("Regional Effect Size (" * eta^2 * ")"), y = NULL
      )
  } else {
    empty_packera_panel_gg("B. Multi-Organ Anatomical Block Signal", "Single-group cohort\n(multi-organ block contrast N/A)", base_size = 10.8, text_size = 3.5)
  }

  # Panel C: Per-Group OOF Recall (zero-collision left/right labels strictly centered on row)
  bench_df <- .read_loio_benchmark_04d(fdir)
  ev_ov_acc <- if (nrow(ev_df) >= 1L) mean(ev_df$.true_grp == ev_df$.pred_grp, na.rm = TRUE) else NA_real_
  sp_cv <- if (is_multi_sp && is.finite(ev_ov_acc)) ev_ov_acc else if (is_multi_sp && "morph_spatial_cv_acc" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$morph_spatial_cv_acc))))) stats::median(suppressWarnings(as.numeric(df$morph_spatial_cv_acc)), na.rm = TRUE) else NA_real_
  loio_cv <- if (is_multi_sp && "morph_loio_cv_acc" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$morph_loio_cv_acc))))) stats::median(suppressWarnings(as.numeric(df$morph_loio_cv_acc)), na.rm = TRUE) else NA_real_
  if (is_multi_sp && !is.finite(loio_cv) && !is.null(bench_df) && "cv_scheme" %in% names(bench_df)) {
    lr <- bench_df[grepl("Institution|LOIO", bench_df$cv_scheme, ignore.case = TRUE), , drop = FALSE]
    if (nrow(lr) > 0L && "overall_acc" %in% names(lr)) loio_cv <- suppressWarnings(as.numeric(lr$overall_acc[1L]))
  }
  n_rare_lr <- if (is_multi_sp && "rare_taxon_lr_alert" %in% names(df)) sum(suppressWarnings(as.integer(df$rare_taxon_lr_alert)) == 1L, na.rm = TRUE) else 0L

  p_rec <- if (nrow(ev_df) >= 6L && length(grp_u) >= 2L) {
    rdf <- do.call(rbind, lapply(grp_u, function(g) {
      sg <- ev_df[ev_df$.true_grp == g, , drop = FALSE]
      r_main <- 100.0 * mean(sg$.pred_grp == g, na.rm = TRUE)
      r_lin <- if (is_multi_sp && ".lin_pred_grp" %in% names(sg) && any(!is.na(sg$.lin_pred_grp))) 100.0 * mean(sg$.lin_pred_grp == g, na.rm = TRUE) else NA_real_
      n_lr_g <- if (is_multi_sp && "rare_taxon_lr_alert" %in% names(sg)) sum(suppressWarnings(as.integer(sg$rare_taxon_lr_alert)) == 1L, na.rm = TRUE) else 0L
      data.frame(group = g, n = nrow(sg), recall_main = r_main, recall_lin = r_lin, n_lr = n_lr_g, stringsAsFactors = FALSE)
    }))
    rdf <- rdf[order(rdf$recall_main, decreasing = FALSE), , drop = FALSE]
    rdf$group <- factor(rdf$group, levels = rdf$group)
    has_lin <- any(is.finite(rdf$recall_lin))
    lin_ahead <- is.finite(rdf$recall_lin) & (rdf$recall_lin > rdf$recall_main + 0.5)
    rdf$lbl_txt <- ifelse(rdf$n_lr > 0L, sprintf("%.0f%% (+%d LR)", rdf$recall_main, rdf$n_lr), sprintf("%.0f%%", rdf$recall_main))
    rdf$lbl_x <- ifelse(lin_ahead, rdf$recall_main - 2.6, pmax(rdf$recall_main, ifelse(is.finite(rdf$recall_lin), rdf$recall_lin, rdf$recall_main)) + 2.6)
    rdf$lbl_hj <- ifelse(lin_ahead, 1.0, 0.0)
    bench_sub <- if (is_multi_sp) {
      paste(c(if (is.finite(sp_cv)) sprintf("Spatial-Block CV = %.1f%%", 100.0 * sp_cv) else NULL,
              if (is.finite(loio_cv)) sprintf("LOIO CV = %.1f%% (dotted)", 100.0 * loio_cv) else NULL,
              sprintf("Rare-Taxon LR = %d", n_rare_lr)), collapse = " | ")
    } else sprintf("Named EPA ecoregions (n = %d; Shrinkage CDA OOF)", nrow(ev_df))

    p_r <- ggplot2::ggplot(rdf, ggplot2::aes(y = .data$group))
    if (is.finite(loio_cv)) p_r <- p_r + ggplot2::geom_vline(xintercept = 100.0 * loio_cv, linetype = "dotted", color = "#64748B", linewidth = 0.65)
    main_lbl <- if (identical(pred_col, "hgb_predicted_taxon")) "HGB (Spatial-Block OOF)" else "Shrinkage CDA (OOF)"
    if (has_lin) {
      p_r <- p_r +
        ggplot2::geom_segment(ggplot2::aes(x = .data$recall_lin, xend = .data$recall_main, yend = .data$group), color = "#94A3B8", linewidth = 1.15) +
        ggplot2::geom_point(ggplot2::aes(x = .data$recall_lin, shape = lin_lbl), size = 2.55, stroke = 0.95, color = "#64748B")
    } else {
      p_r <- p_r + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$recall_main, yend = .data$group), color = "#CBD5E1", linewidth = 1.5)
    }
    shp_vals <- stats::setNames(c(16L, 1L), c(main_lbl, lin_lbl))
    x_lo_c <- if (any(lin_ahead & rdf$recall_main < 25)) -18 else -2
    p_r +
      ggplot2::geom_point(ggplot2::aes(x = .data$recall_main, color = .data$group, shape = main_lbl), size = 2.95) +
      ggplot2::geom_text(ggplot2::aes(x = .data$lbl_x, label = .data$lbl_txt, hjust = .data$lbl_hj), vjust = 0.5, size = 2.90, color = "#0F172A") +
      ggplot2::scale_color_manual(values = pal_map[grp_u], guide = "none") +
      ggplot2::scale_shape_manual(values = shp_vals, name = NULL) +
      ggplot2::scale_y_discrete(labels = .format_group_axis_labels_r(as.character(rdf$group))) +
      ggplot2::scale_x_continuous(limits = c(x_lo_c, 118), breaks = c(0, 25, 50, 75, 100)) +
      .theme_open_04d(base_size = 10.6) + ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank(), plot.margin = ggplot2::margin(3, 6, 4, 6)) +
      ggplot2::labs(title = if (is_multi_sp) "C. Per-Taxon Recall & Rare-Taxon LR Rescue" else "C. Per-Ecoregion Out-of-Fold Recall",
                    subtitle = bench_sub, x = "Out-of-Fold Recall (%)", y = NULL)
  } else {
    empty_packera_panel_gg("C. Out-of-Fold Recall", "Requires \u2265 2 evaluated groups", base_size = 10.8, text_size = 3.5)
  }

  main_ttl <- if (!is_multi_sp && nzchar(focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", focal_sp, ": Regional Confusion, Multi-Organ Signal & Ecoregion Recall", bold_all = TRUE)
  } else "Sibling-Complex Confusion, Multi-Organ Block Contribution & Spatial/LOIO Recall"

  dyn_h <- max(9.6, 6.2 + 0.26 * length(grp_u))
  plate_04d <- (p_conf | (p_blk / p_rec)) + patchwork::plot_layout(widths = c(1.22, 1.0)) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  save_packera_png_300(plate_04d, out_png, width = 15.0, height = dyn_h)
}
