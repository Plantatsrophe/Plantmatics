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
    return(ggplot2::ggplot() + theme_packera_pub() + ggplot2::labs(title = "C. Marginal Response Curves"))
  }
  has_multi_eco <- ("ecotype" %in% names(resp_df)) && length(unique(stats::na.omit(resp_df$ecotype))) >= 2L
  if (isTRUE(has_multi_eco)) {
    u_ec <- sort(unique(as.character(resp_df$ecotype)))
    pal_ec <- if (exists("get_combinatorial_palette_r", mode = "function")) get_combinatorial_palette_r(u_ec) else stats::setNames(rep(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00"), length.out = length(u_ec)), u_ec)
    return(
      ggplot2::ggplot(resp_df, ggplot2::aes(x = .data$x_val, y = .data$suitability, color = .data$ecotype)) +
        ggplot2::geom_line(linewidth = 0.90, alpha = 0.92, na.rm = TRUE) +
        ggplot2::facet_wrap(~ predictor, scales = "free_x", ncol = min(3L, length(unique(resp_df$predictor)))) +
        ggplot2::scale_color_manual(values = pal_ec, name = "Ecotype Regime") +
        ggplot2::scale_y_continuous(limits = c(0, 1)) +
        theme_packera_pub(base_size = 9.0) +
        ggplot2::theme(legend.position = "bottom") +
        ggplot2::guides(color = ggplot2::guide_legend(nrow = 2L)) +
        ggplot2::labs(
          title = "C. Ecotype-Specific Marginal MaxEnt (cloglog) Response Curves",
          subtitle = "Per-ecotype 5th to 95th percentile gradients (Smith et al. 2019; Chardon et al. 2020)",
          x = "Predictor Value", y = "Predicted Suitability"
        )
    )
  }
  ggplot2::ggplot(resp_df, ggplot2::aes(x = .data$x_val, y = .data$suitability, color = .data$predictor)) +
    ggplot2::geom_line(linewidth = 0.95, show.legend = FALSE, na.rm = TRUE) +
    ggplot2::facet_wrap(~ predictor, scales = "free_x", ncol = min(3L, length(unique(resp_df$predictor)))) +
    ggplot2::scale_color_manual(values = rep(c("#0072B2", "#009E73", "#D55E00", "#CC79A7"), length.out = length(unique(resp_df$predictor)))) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    theme_packera_pub(base_size = 9.2) +
    ggplot2::labs(
      title = "C. Marginal MaxEnt (cloglog) Ecological Response Curves",
      subtitle = "5th to 95th percentile gradient holding co-predictors at presence median",
      x = "Predictor Value", y = "Predicted Suitability"
    )
}

compose_focal_with_ecotypes_05c <- function(top_ab, p_c, p_d, p_multi_grid, n_rows_multi, out_canon, out_sdm_path) {
  if (!is.null(p_multi_grid) && is.finite(n_rows_multi) && n_rows_multi >= 1L) {
    p_eco_g <- p_multi_grid + ggplot2::labs(
      title = "E. Intraspecific Per-Ecotype Ensemble Habitat Suitability Surfaces (EPSG:5070)"
    )
    plate_05c <- (top_ab / (p_c | p_d) / p_eco_g) +
      patchwork::plot_layout(heights = c(1.12, 0.96, max(1.05, 0.85 * n_rows_multi))) +
      patchwork::plot_annotation(
        title = "Step 05: High-Resolution Focal & Intraspecific Per-Ecotype SDMs (CHELSA 1 km + SSURGO/SOLUS100)",
        theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.0))
      )
    return(save_packera_png_300(plate_05c, out_canon, width = 14.4, height = 10.6 + 3.1 * n_rows_multi, also_copy_to = out_sdm_path))
  }
  plate_05c <- (top_ab / (p_c | p_d)) +
    patchwork::plot_layout(heights = c(1.22, 0.98)) +
    patchwork::plot_annotation(
      title = "Step 05: Focal Ensemble Species Distribution Modeling & Spatial Block Validation",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2))
    )
  save_packera_png_300(plate_05c, out_canon, width = 14.4, height = 9.8, also_copy_to = out_sdm_path)
}
