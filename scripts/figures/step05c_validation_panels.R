if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step05c_validation_panels.R
# Step 05 Plate 05C validation panels:
#   1. Multi-taxon Spatial-Block CV AUC lollipop with permanent monograph shapes & n.
#   2. AUC vs. Continuous Boyce Index (CBI) shaded quadrant scatter with repelled labels.
#   3. Focal Spatial-Block ROC + Boyce P/E calibration inset panel.
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_05c <- function(base_size = 10.6) {
  theme_packera_pub(base_size = base_size) + ggplot2::theme(
    panel.border = ggplot2::element_blank(),
    axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
    panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
    plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
  )
}

.resolve_05c_taxon_styles <- function(taxa_vec) {
  tx_u <- sort(unique(as.character(taxa_vec[!is.na(taxa_vec) & nzchar(taxa_vec)])))
  is_sp <- any(grepl("^Packera[[:space:]]", tx_u))
  pal <- if (is_sp && exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(tx_u) else if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(tx_u) else get_combinatorial_palette_r(tx_u)
  shp <- if (is_sp && exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(tx_u) else if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(tx_u) else get_combinatorial_hollow_shapes_r(tx_u)
  list(pal = pal, shp = shp, is_sp = is_sp)
}

build_sdm_multi_auc_lollipop_05c <- function(perf_df) {
  if (is.null(perf_df) || !is.data.frame(perf_df) || nrow(perf_df) < 2L || !("Taxon_or_Morphotype" %in% names(perf_df))) {
    return(empty_packera_panel_gg("A. Multi-Taxon Spatial-Block CV AUC", "Model performance table unavailable"))
  }
  auc_col <- intersect(c("AUC_Block_Ensemble", "auc_ensemble", "AUC_Block_MaxEnt"), names(perf_df))[1L]
  cbi_col <- intersect(c("CBI_Ensemble", "boyce_index", "CBI_MaxEnt"), names(perf_df))[1L]
  np_col <- intersect(c("N_Presences", "n_presences", "N_Occ"), names(perf_df))[1L]
  pf <- perf_df
  pf$auc_v <- if (!is.na(auc_col)) suppressWarnings(as.numeric(pf[[auc_col]])) else NA_real_
  pf$cbi_v <- if (!is.na(cbi_col)) suppressWarnings(as.numeric(pf[[cbi_col]])) else NA_real_
  pf$n_pres <- if (!is.na(np_col)) suppressWarnings(as.integer(pf[[np_col]])) else NA_integer_
  pf <- pf[is.finite(pf$auc_v), , drop = FALSE]
  if (nrow(pf) < 2L) return(empty_packera_panel_gg("A. Multi-Taxon Spatial-Block CV AUC", "Insufficient finite AUC rows"))

  pf <- pf[order(pf$auc_v, decreasing = FALSE), , drop = FALSE]
  pf$tx_chr <- as.character(pf$Taxon_or_Morphotype)
  pf$tx_id <- factor(pf$tx_chr, levels = unique(pf$tx_chr))
  st <- .resolve_05c_taxon_styles(pf$tx_chr)
  pf$lbl_txt <- vapply(seq_len(nrow(pf)), function(i) {
    a_s <- sprintf("%.2f", pf$auc_v[i])
    bits <- c(if (is.finite(pf$cbi_v[i])) sprintf("CBI %+.2f", pf$cbi_v[i]) else NULL, if (is.finite(pf$n_pres[i])) sprintf("n=%d", pf$n_pres[i]) else NULL)
    if (length(bits) > 0L) sprintf("%s (%s)", a_s, paste(bits, collapse = ", ")) else a_s
  }, character(1))
  pf$lbl_x <- ifelse(abs((pf$auc_v + 0.018) - 0.70) < 0.028, 0.725, pf$auc_v + 0.020)
  ax_fn <- if (isTRUE(st$is_sp) && exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else function(x) gsub("_", " ", as.character(x))
  ann_y <- nrow(pf) + 0.78

  ggplot2::ggplot(pf, ggplot2::aes(y = .data$tx_id)) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#D55E00", linewidth = 0.65) +
    ggplot2::annotate("text", x = 0.70, y = ann_y, label = "Useful skill (0.70)", hjust = -0.06, vjust = 0.3, size = 2.85, color = "#C2410C", fontface = "italic") +
    ggplot2::geom_segment(ggplot2::aes(x = 0.50, xend = .data$auc_v, yend = .data$tx_id), color = "#CBD5E1", linewidth = 1.35) +
    ggplot2::geom_point(ggplot2::aes(x = .data$auc_v), shape = 16L, size = 3.9, color = "white") +
    ggplot2::geom_point(ggplot2::aes(x = .data$auc_v, color = .data$tx_chr, shape = .data$tx_chr), fill = NA, size = 3.0, stroke = 1.25, show.legend = FALSE) +
    ggplot2::geom_label(ggplot2::aes(x = .data$lbl_x, label = .data$lbl_txt), hjust = 0, size = 2.80, color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.86), linewidth = 0, label.padding = grid::unit(0.06, "lines")) +
    ggplot2::scale_color_manual(values = st$pal, guide = "none") +
    ggplot2::scale_shape_manual(values = st$shp, guide = "none") +
    ggplot2::scale_y_discrete(labels = ax_fn, expand = ggplot2::expansion(add = c(0.60, 1.15))) +
    ggplot2::scale_x_continuous(limits = c(0.50, 1.32), breaks = c(0.50, 0.70, 0.85, 1.00), expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
    ggplot2::coord_cartesian(clip = "off") +
    .theme_open_05c(base_size = 10.6) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(4, 12, 4, 6)) +
    ggplot2::labs(title = "A. Multi-Taxon Spatial-Block Ensemble AUC & Boyce CBI", subtitle = "Fixed monograph taxon markers | Parentheses show Boyce CBI & presence count n", x = "Spatial-Block CV AUC", y = NULL)
}

build_sdm_auc_cbi_quadrant_05c <- function(perf_df) {
  if (is.null(perf_df) || !is.data.frame(perf_df) || nrow(perf_df) < 2L || !("Taxon_or_Morphotype" %in% names(perf_df))) {
    return(empty_packera_panel_gg("B. Discrimination (AUC) vs. Boyce CBI", "Model performance metrics unavailable"))
  }
  auc_col <- intersect(c("AUC_Block_Ensemble", "auc_ensemble", "AUC_Block_MaxEnt"), names(perf_df))[1L]
  cbi_col <- intersect(c("CBI_Ensemble", "boyce_index", "CBI_MaxEnt"), names(perf_df))[1L]
  pf <- perf_df
  pf$auc_v <- if (!is.na(auc_col)) suppressWarnings(as.numeric(pf[[auc_col]])) else NA_real_
  pf$cbi_v <- if (!is.na(cbi_col)) suppressWarnings(as.numeric(pf[[cbi_col]])) else NA_real_
  pf <- pf[is.finite(pf$auc_v) & is.finite(pf$cbi_v), , drop = FALSE]
  if (nrow(pf) < 2L) return(empty_packera_panel_gg("B. Discrimination (AUC) vs. Boyce CBI", "Boyce CBI unavailable for scatter comparison"))

  pf$tx_chr <- as.character(pf$Taxon_or_Morphotype)
  st <- .resolve_05c_taxon_styles(pf$tx_chr)
  use_pm <- isTRUE(st$is_sp) && exists("format_icn_repel_plotmath_vec", mode = "function")
  short_nm <- if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(pf$tx_chr, abbreviate_genus = TRUE) else pf$tx_chr
  pf$rlbl <- if (use_pm) format_icn_repel_plotmath_vec(short_nm, bold_all = FALSE) else gsub("_", " ", short_nm)
  pf$rcol <- as.character(st$pal[pf$tx_chr]); pf$rcol[is.na(pf$rcol)] <- "#475569"

  x_lo <- min(0.50, min(pf$auc_v) - 0.05); x_hi <- 1.05
  y_lo <- min(-0.55, min(pf$cbi_v) - 0.14); y_hi <- 1.24

  p <- ggplot2::ggplot(pf, ggplot2::aes(x = .data$auc_v, y = .data$cbi_v)) +
    ggplot2::annotate("rect", xmin = 0.70, xmax = Inf, ymin = 0.50, ymax = Inf, fill = "#ECFDF5", alpha = 0.72) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = 0.70, ymin = -Inf, ymax = Inf, fill = "#FFF7ED", alpha = 0.65) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#D55E00", linewidth = 0.62) +
    ggplot2::geom_hline(yintercept = 0.50, linetype = "dotted", color = "#009E73", linewidth = 0.62) +
    ggplot2::annotate("text", x = 1.04, y = 1.21, label = "High Skill (AUC >= 0.70 & CBI >= 0.50)", hjust = 1, vjust = 1, size = 2.78, color = "#047857", fontface = "italic") +
    ggplot2::annotate("text", x = x_lo + 0.01, y = 1.21, label = "Low Skill\n(AUC < 0.70)", hjust = 0, vjust = 1, size = 2.78, color = "#C2410C", fontface = "italic", lineheight = 0.94) +
    ggplot2::geom_point(shape = 16L, size = 4.2, color = "white", alpha = 0.92) +
    ggplot2::geom_point(ggplot2::aes(color = .data$tx_chr, shape = .data$tx_chr), size = 3.2, stroke = 1.25, fill = NA, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = st$pal, guide = "none") +
    ggplot2::scale_shape_manual(values = st$shp, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(x_lo, x_hi), breaks = seq(0.5, 1.0, by = 0.1)) +
    ggplot2::scale_y_continuous(limits = c(y_lo, y_hi), breaks = seq(-0.5, 1.0, by = 0.5)) +
    .theme_open_05c(base_size = 10.6) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(4, 10, 4, 6)) +
    ggplot2::labs(title = "B. Discrimination (AUC) vs. Boyce Calibration (CBI)", subtitle = "Shaded calibration quadrants with fixed monograph taxon markers", x = "Spatial-Block Ensemble AUC", y = "Continuous Boyce Index (CBI)")

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_label_repel(
      data = pf, mapping = ggplot2::aes(x = .data$auc_v, y = .data$cbi_v, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.92),
      segment.color = pf$rcol, segment.size = 0.45, size = 2.95, parse = use_pm,
      label.size = 0.25, label.padding = grid::unit(0.14, "lines"),
      box.padding = 0.50, point.padding = 0.36, force = 4.2, force_pull = 0.4, max.overlaps = Inf,
      ylim = c(y_lo, 1.05), min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    )
  }
  p
}

build_sdm_focal_roc_boyce_05c <- function(roc_df, boyce_df, perf_df, f_tx) {
  if (is.null(roc_df) || !is.data.frame(roc_df) || nrow(roc_df) == 0L || !all(c("fpr", "tpr") %in% names(roc_df))) {
    return(empty_packera_panel_gg("D. Spatial-Block ROC & Boyce Calibration", "ROC curves unavailable"))
  }
  p_row <- if (!is.null(perf_df) && is.data.frame(perf_df) && nrow(perf_df) > 0L) {
    if ("Taxon_or_Morphotype" %in% names(perf_df) && any(perf_df$Taxon_or_Morphotype == f_tx)) perf_df[perf_df$Taxon_or_Morphotype == f_tx, , drop = FALSE][1L, , drop = FALSE] else perf_df[1L, , drop = FALSE]
  } else NULL
  .pm <- function(cs) { if (is.null(p_row)) return(NA_real_); h <- intersect(cs, names(p_row)); if (length(h) == 0L) NA_real_ else suppressWarnings(as.numeric(p_row[[h[1L]]][1L])) }
  auc_v <- .pm(c("AUC_Block_Ensemble", "auc_ensemble", "AUC_Block_MaxEnt", "auc_maxent"))
  boy_v <- .pm(c("CBI_Ensemble", "boyce_index", "CBI_MaxEnt"))
  boyce_r <- if (!is.null(boyce_df) && is.data.frame(boyce_df) && nrow(boyce_df) >= 3L && all(c("suitability", "pe_ratio") %in% names(boyce_df))) {
    suppressWarnings(stats::cor(as.numeric(boyce_df$suitability), as.numeric(boyce_df$pe_ratio), method = "spearman", use = "complete.obs"))
  } else NA_real_
  if (!("model" %in% names(roc_df))) roc_df$model <- "Ensemble"
  sub_d <- paste(c(sprintf("Ensemble Block AUC = %s", ifelse(is.finite(auc_v), sprintf("%.3f", auc_v), "N/A")),
                   sprintf("CBI = %s", ifelse(is.finite(boy_v), sprintf("%+.3f", boy_v), "N/A"))), collapse = " | ")
  p_roc <- ggplot2::ggplot(roc_df, ggplot2::aes(x = .data$fpr, y = .data$tpr, color = .data$model, linetype = .data$model)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.55) +
    ggplot2::geom_line(linewidth = 1.05) +
    ggplot2::scale_color_manual(values = c("MaxEnt" = "#0072B2", "Spatial RF" = "#009E73", "Ensemble" = "#D55E00"), name = "SDM Engine") +
    ggplot2::scale_linetype_manual(values = c("MaxEnt" = "dashed", "Spatial RF" = "dotdash", "Ensemble" = "solid"), name = "SDM Engine") +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    .theme_open_05c(base_size = 10.6) +
    ggplot2::theme(
      legend.position = "inside", legend.position.inside = c(0.16, 0.87),
      legend.background = ggplot2::element_rect(fill = grDevices::adjustcolor("white", alpha.f = 0.90), color = "#CBD5E1", linewidth = 0.30),
      legend.title = ggplot2::element_text(face = "bold", size = 8.6), legend.text = ggplot2::element_text(size = 8.4),
      legend.key.width = grid::unit(1.1, "lines"), legend.margin = ggplot2::margin(3, 5, 3, 5),
      plot.margin = ggplot2::margin(4, 8, 4, 8)
    ) +
    ggplot2::labs(title = "D. Spatial-Block Cross-Validation & Boyce Calibration", subtitle = sub_d, x = "False Positive Rate", y = "True Positive Rate")
  p_by_in <- if (exists("build_boyce_pe_inset_gg", mode = "function")) build_boyce_pe_inset_gg(boyce_df, boyce_r) else NULL
  if (!is.null(p_by_in)) p_roc + patchwork::inset_element(p_by_in, left = 0.44, bottom = 0.05, right = 0.98, top = 0.52, align_to = "panel") else p_roc
}
