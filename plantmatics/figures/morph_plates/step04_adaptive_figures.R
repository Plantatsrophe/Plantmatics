# ==============================================================================
# Module: plantmatics/figures/morph_plates/step04_adaptive_figures.R
# Dynamically composes a clean 300-DPI PNG publication plate containing strictly
# the panels corresponding to the user's selected Step 03/04 morphometric
# analyses (zero blank tiles). Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s04_adaptive_palette <- c(
  "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#332288", "#882255", "#44AA99", "#999933", "#661100", "#88CCEE"
)

render_step04_adaptive_plate_png <- function(
  out_png,
  selected_analyses,
  artifacts,
  focal_taxon = ""
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(FALSE))
  panels <- list()

  # Panel A: Primary Morphospace Ordination (Multi-Block MFA, Mixed FAMD/Gower, or Weighted PCA)
  if (any(c("multiblock_escofier_mfa", "mixed_famd_gower", "weighted_morphospace_pca") %in% selected_analyses) &&
      is.data.frame(artifacts$ord_df) && nrow(artifacts$ord_df) >= 3L &&
      all(c("Axis1", "Axis2", "species_standardized") %in% names(artifacts$ord_df))) {
    odf <- artifacts$ord_df
    ord_lbl <- as.character(artifacts$ord_label %||% "Morphospace Ordination")
    n_tx <- max(1L, length(unique(odf$species_standardized)))
    p_ord <- ggplot2::ggplot(odf, ggplot2::aes(x = Axis1, y = Axis2, color = species_standardized)) +
      ggplot2::geom_point(size = 2.5, shape = 21, stroke = 0.85, fill = NA) +
      ggplot2::scale_color_manual(values = rep(.s04_adaptive_palette, length.out = n_tx)) +
      ggplot2::labs(title = ord_lbl, x = "Axis 1", y = "Axis 2", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_ord
  }

  # Panel B: 2D/3D Procrustes GPA Consensus & Aligned Landmarks
  if ("procrustes_gpa_landmarks" %in% selected_analyses &&
      is.data.frame(artifacts$gpa_aligned_df) && nrow(artifacts$gpa_aligned_df) >= 9L &&
      is.data.frame(artifacts$gpa_consensus_df) && nrow(artifacts$gpa_consensus_df) >= 3L) {
    adf <- artifacts$gpa_aligned_df
    cdf <- artifacts$gpa_consensus_df
    n_tx <- max(1L, length(unique(adf$species_standardized)))
    p_gpa <- ggplot2::ggplot(adf, ggplot2::aes(x = x, y = y, color = species_standardized)) +
      ggplot2::geom_point(size = 1.4, alpha = 0.55) +
      ggplot2::geom_polygon(data = cdf, ggplot2::aes(x = x, y = y), color = "#1B2025", fill = NA, linewidth = 0.75, inherit.aes = FALSE) +
      ggplot2::geom_point(data = cdf, ggplot2::aes(x = x, y = y), color = "#1B2025", size = 2.4, inherit.aes = FALSE) +
      ggplot2::coord_equal() +
      ggplot2::scale_color_manual(values = rep(.s04_adaptive_palette, length.out = n_tx)) +
      ggplot2::labs(title = "Procrustes GPA Consensus & Landmarks", x = "Procrustes X", y = "Procrustes Y", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_gpa
  }

  # Panel C: Multivariate Size-Shape Allometry
  if ("multivariate_allometry_rrpp" %in% selected_analyses &&
      is.data.frame(artifacts$allom_plot_df) && nrow(artifacts$allom_plot_df) >= 6L) {
    aldf <- artifacts$allom_plot_df
    n_tx <- max(1L, length(unique(aldf$species_standardized)))
    p_al <- ggplot2::ggplot(aldf, ggplot2::aes(x = log_size, y = shape_pc1, color = species_standardized)) +
      ggplot2::geom_point(size = 2.3, shape = 21, stroke = 0.85, fill = NA) +
      ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.75) +
      ggplot2::scale_color_manual(values = rep(.s04_adaptive_palette, length.out = n_tx)) +
      ggplot2::labs(title = "Calibrated Size-Shape Allometry (mm)", x = "log(Physical Size)", y = "Primary Shape Axis", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_al
  }

  # Panel D: Top Diagnostic Characters for Dichotomous Keys
  if ("diagnostic_character_ranking" %in% selected_analyses &&
      is.data.frame(artifacts$diag_chars_df) && nrow(artifacts$diag_chars_df) >= 1L) {
    ddf <- utils::head(artifacts$diag_chars_df, 10L)
    ddf$character_name <- factor(ddf$character_name, levels = rev(ddf$character_name))
    p_dc <- ggplot2::ggplot(ddf, ggplot2::aes(x = character_name, y = diagnostic_score, fill = character_type)) +
      ggplot2::geom_col(width = 0.65) +
      ggplot2::coord_flip() +
      ggplot2::scale_fill_manual(values = c(continuous = "#0072B2", discrete = "#009E73")) +
      ggplot2::labs(title = "Top Diagnostic Key Characters", x = NULL, y = "Separation Score (eps2 / Cramer V)", fill = "Type") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_dc
  }

  # Panel E: Taxon Morphological Disparity
  if ("disparity_and_modularity_rv" %in% selected_analyses &&
      is.data.frame(artifacts$disparity_df) && nrow(artifacts$disparity_df) >= 1L) {
    spdf <- artifacts$disparity_df
    p_disp <- ggplot2::ggplot(spdf, ggplot2::aes(x = taxon, y = morphospace_disparity_var, fill = taxon)) +
      ggplot2::geom_col(width = 0.58) +
      ggplot2::scale_fill_manual(values = rep(.s04_adaptive_palette, length.out = max(1L, nrow(spdf)))) +
      ggplot2::labs(title = "Taxon Morphospace Disparity", x = NULL, y = "Sum of Variances", fill = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 20, hjust = 1), plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_disp
  }

  # Panel F: Unsupervised GMM BIC Profile
  if ("unsupervised_gmm_icl_lrt" %in% selected_analyses &&
      is.data.frame(artifacts$gmm_bic_df) && nrow(artifacts$gmm_bic_df) >= 2L) {
    bdf <- artifacts$gmm_bic_df[is.finite(artifacts$gmm_bic_df$BIC), , drop = FALSE]
    if (nrow(bdf) >= 2L) {
      p_gmm <- ggplot2::ggplot(bdf, ggplot2::aes(x = K, y = BIC)) +
        ggplot2::geom_line(color = "#0072B2", linewidth = 0.85) +
        ggplot2::geom_point(size = 2.6, color = "#D55E00") +
        ggplot2::labs(title = "Unsupervised GMM BIC Selection", x = "Clusters (K)", y = "BIC") +
        ggplot2::theme_minimal(base_size = 9) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
      panels[[length(panels) + 1L]] <- p_gmm
    }
  }

  if (length(panels) == 0L) return(invisible(FALSE))

  title_txt <- if (nzchar(focal_taxon)) sprintf("Plantmatics Step 04 Selected Morphometric Analyses (%s)", focal_taxon) else "Plantmatics Step 04 Selected Morphometric Analyses"
  n_pan <- length(panels)
  ncol_g <- if (n_pan == 1L) 1L else 2L
  nrow_g <- as.integer(ceiling(n_pan / ncol_g))
  combined <- if (n_pan == 1L) {
    panels[[1L]] + ggplot2::labs(subtitle = title_txt)
  } else if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(panels, ncol = ncol_g) + patchwork::plot_annotation(title = title_txt)
  } else {
    panels[[1L]]
  }

  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  w_in <- if (ncol_g == 1L) 6.8 else 11.4
  h_in <- max(4.6, 4.2 * nrow_g)
  if (exists("save_packera_png_300", mode = "function")) {
    save_packera_png_300(combined, out_png, width = w_in, height = h_in)
  } else {
    ggplot2::ggsave(out_png, plot = combined, width = w_in, height = h_in, dpi = 300, bg = "white")
  }
  invisible(file.exists(out_png))
}
