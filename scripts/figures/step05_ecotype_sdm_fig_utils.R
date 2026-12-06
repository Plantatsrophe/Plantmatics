#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step05_ecotype_sdm_fig_utils.R
# Project: Plantmatics / Packera Species Delimitation Pipeline (NCU)
# Description:
#   Helper renderers for below-species per-ecotype SDM response curves and
#   composite fig05c plate layout when K >= 2 validated ecotypes exist.
# ==============================================================================

build_sdm_response_curves_gg <- function(resp_df) {
  if (is.null(resp_df) || !is.data.frame(resp_df) || nrow(resp_df) == 0L ||
      !all(c("predictor", "x_val", "suitability") %in% names(resp_df))) {
    return(ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "C. Marginal Response Curves"))
  }
  rdf <- resp_df
  pred_raw <- unique(as.character(rdf$predictor))
  pred_pretty <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(pred_raw) else gsub("_", " ", pred_raw)
  pred_pretty <- wrap_clean_label_r(pred_pretty, width = 28L)
  lkp_p <- stats::setNames(pred_pretty, pred_raw)
  rdf$pred_lbl <- factor(unname(lkp_p[as.character(rdf$predictor)]), levels = unique(pred_pretty))

  has_lo_hi <- all(c("suitability_lo", "suitability_hi") %in% names(rdf))
  if (!has_lo_hi && ("suitability_sd" %in% names(rdf))) {
    sd_v <- suppressWarnings(as.numeric(rdf$suitability_sd))
    if (any(is.finite(sd_v) & sd_v > 0)) {
      rdf$suitability_lo <- pmax(0.0, as.numeric(rdf$suitability) - sd_v)
      rdf$suitability_hi <- pmin(1.0, as.numeric(rdf$suitability) + sd_v)
      has_lo_hi <- TRUE
    }
  }

  has_multi_eco <- ("ecotype" %in% names(rdf)) && length(unique(stats::na.omit(rdf$ecotype))) >= 2L
  if (isTRUE(has_multi_eco)) {
    u_ec <- sort(unique(as.character(rdf$ecotype)))
    pal_ec <- if (exists("get_combinatorial_palette_r", mode = "function")) get_combinatorial_palette_r(u_ec) else stats::setNames(rep(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00"), length.out = length(u_ec)), u_ec)
    p_ec <- ggplot2::ggplot(rdf, ggplot2::aes(x = .data$x_val, y = .data$suitability, color = .data$ecotype, fill = .data$ecotype))
    if (has_lo_hi) p_ec <- p_ec + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$suitability_lo, ymax = .data$suitability_hi), alpha = 0.14, color = NA, show.legend = FALSE)
    return(
      p_ec +
        ggplot2::geom_line(linewidth = 0.98, alpha = 0.94, na.rm = TRUE) +
        ggplot2::facet_wrap(~ pred_lbl, scales = "free_x", ncol = min(3L, length(unique(rdf$pred_lbl)))) +
        ggplot2::scale_color_manual(values = pal_ec, name = "Ecotype Regime") +
        ggplot2::scale_fill_manual(values = pal_ec, guide = "none") +
        ggplot2::scale_x_continuous(n.breaks = 4L) +
        ggplot2::scale_y_continuous(limits = c(0, 1)) +
        theme_packera_pub(base_size = 10.8) +
        ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(size = 9.4, lineheight = 0.92)) +
        ggplot2::guides(color = ggplot2::guide_legend(nrow = 2L)) +
        ggplot2::labs(
          title = "C. Ecotype-Specific Marginal MaxEnt (cloglog) Response Curves",
          subtitle = "Per-ecotype 5th to 95th percentile gradients holding co-predictors at median",
          x = "Environmental Predictor Gradient", y = "Predicted Suitability"
        )
    )
  }
  pal_pr <- rep(c("#0072B2", "#009E73", "#D55E00", "#CC79A7"), length.out = length(unique(rdf$pred_lbl)))
  p_sg <- ggplot2::ggplot(rdf, ggplot2::aes(x = .data$x_val, y = .data$suitability, color = .data$pred_lbl, fill = .data$pred_lbl))
  if (has_lo_hi) p_sg <- p_sg + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$suitability_lo, ymax = .data$suitability_hi), alpha = 0.15, color = NA, show.legend = FALSE)
  p_sg +
    ggplot2::geom_line(linewidth = 1.0, show.legend = FALSE, na.rm = TRUE) +
    ggplot2::facet_wrap(~ pred_lbl, scales = "free_x", ncol = min(3L, length(unique(rdf$pred_lbl)))) +
    ggplot2::scale_color_manual(values = pal_pr) +
    ggplot2::scale_fill_manual(values = pal_pr, guide = "none") +
    ggplot2::scale_x_continuous(n.breaks = 4L) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    theme_packera_pub(base_size = 11.0) +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 9.6, lineheight = 0.92)) +
    ggplot2::labs(
      title = "C. Marginal MaxEnt (cloglog) Ecological Response Curves",
      subtitle = "5th to 95th percentile gradient holding co-predictors at presence median",
      x = "Environmental Predictor Gradient", y = "Predicted Suitability"
    )
}

compose_focal_with_ecotypes_05c <- function(top_ab, p_c, p_d, p_multi_grid, n_rows_multi, out_canon, out_sdm_path) {
  if (!is.null(p_multi_grid) && is.finite(n_rows_multi) && n_rows_multi >= 1L) {
    p_eco_g <- p_multi_grid + ggplot2::labs(
      title = "E. Intraspecific Per-Ecotype Ensemble Habitat Suitability Surfaces (EPSG:5070)"
    )
    plate_05c <- (top_ab / (p_c | p_d) / p_eco_g) +
      patchwork::plot_layout(heights = c(1.12, 0.98, max(1.05, 0.85 * n_rows_multi))) +
      patchwork::plot_annotation(
        title = "Step 05: High-Resolution Focal & Intraspecific Per-Ecotype SDMs (CHELSA 1 km + SSURGO/SOLUS100)",
        theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))
      )
    return(save_packera_png_300(plate_05c, out_canon, width = 14.6, height = 10.8 + 3.1 * n_rows_multi, also_copy_to = out_sdm_path))
  }
  plate_05c <- (top_ab / (p_c | p_d)) +
    patchwork::plot_layout(heights = c(1.20, 1.00)) +
    patchwork::plot_annotation(
      title = "Step 05: Focal Ensemble Species Distribution Modeling & Spatial-Block Validation",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))
    )
  save_packera_png_300(plate_05c, out_canon, width = 14.6, height = 10.2, also_copy_to = out_sdm_path)
}
