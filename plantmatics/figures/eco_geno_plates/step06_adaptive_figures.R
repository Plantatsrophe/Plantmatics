# ==============================================================================
# Module: plantmatics/figures/eco_geno_plates/step06_adaptive_figures.R
# Dynamically composes a clean 300-DPI PNG publication plate containing strictly
# the panels corresponding to the user's selected Step 06 analyses (zero blank tiles).
# Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s06_adaptive_palette <- c(
  "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#332288", "#882255", "#44AA99", "#999933", "#661100", "#88CCEE"
)

render_step06_adaptive_plate_png <- function(
  out_png,
  selected_analyses,
  artifacts,
  focal_taxon = ""
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(FALSE))
  panels <- list()

  # Panel A: Genetic PCoA Ordination
  if ("distance_pcoa_pam" %in% selected_analyses && is.data.frame(artifacts$pcoa_df) && nrow(artifacts$pcoa_df) >= 3L) {
    pdf_p <- artifacts$pcoa_df
    p_pcoa <- ggplot2::ggplot(pdf_p, ggplot2::aes(x = PCo1, y = PCo2, color = species_standardized)) +
      ggplot2::geom_point(size = 2.6, shape = 21, stroke = 0.8, fill = NA) +
      ggplot2::scale_color_manual(values = rep(.s06_adaptive_palette, length.out = max(1L, length(unique(pdf_p$species_standardized))))) +
      ggplot2::labs(title = "Genetic PCoA Ordination", x = "PCo1", y = "PCo2", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_pcoa
  }

  # Panel B: Pairwise Hudson FST Matrix Heatmap
  if ("popgen_diversity_fst" %in% selected_analyses && is.data.frame(artifacts$pairwise_fst_df) && nrow(artifacts$pairwise_fst_df) >= 1L) {
    fdf <- artifacts$pairwise_fst_df
    p_fst <- ggplot2::ggplot(fdf, ggplot2::aes(x = taxon_a, y = taxon_b, fill = hudson_fst)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.4) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", hudson_fst)), size = 2.8, color = "#1B2025") +
      ggplot2::scale_fill_gradient(low = "#F4F1EA", high = "#1F4E79", limits = c(0, 1), na.value = "#E0E0E0") +
      ggplot2::labs(title = "Pairwise Hudson FST", x = NULL, y = NULL, fill = "FST") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1), plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_fst
  }

  # Panel C: Admixture Ancestry Q Barplot
  if ("admixture_k_ibd_gate" %in% selected_analyses && is.matrix(artifacts$q_mat) && nrow(artifacts$q_mat) >= 3L && ncol(artifacts$q_mat) >= 2L) {
    qm <- artifacts$q_mat
    s_ids <- rownames(qm)
    q_long <- do.call(rbind, lapply(seq_len(ncol(qm)), function(j) {
      data.frame(sample = factor(s_ids, levels = s_ids), cluster = colnames(qm)[j], prop = as.numeric(qm[, j]), stringsAsFactors = FALSE)
    }))
    p_q <- ggplot2::ggplot(q_long, ggplot2::aes(x = sample, y = prop, fill = cluster)) +
      ggplot2::geom_col(width = 0.92) +
      ggplot2::scale_fill_manual(values = rep(.s06_adaptive_palette, length.out = ncol(qm))) +
      ggplot2::labs(title = sprintf("Ancestry Structure (K = %d)", ncol(qm)), x = "Samples", y = "Ancestry (Q)", fill = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(axis.text.x = ggplot2::element_blank(), legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_q
  }

  # Panel D: Single-Locus DNA Barcode Gap
  if ("single_locus_barcode_delim" %in% selected_analyses && is.data.frame(artifacts$taxon_gap_df) && nrow(artifacts$taxon_gap_df) >= 2L) {
    gdf <- artifacts$taxon_gap_df
    p_bg <- ggplot2::ggplot(gdf, ggplot2::aes(x = max_intraspecific_dist, y = min_interspecific_dist, color = taxon)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#7F8C99") +
      ggplot2::geom_point(size = 2.8, shape = 21, stroke = 0.9, fill = NA) +
      ggplot2::scale_color_manual(values = rep(.s06_adaptive_palette, length.out = max(1L, length(unique(gdf$taxon))))) +
      ggplot2::labs(title = "DNA Barcode Gap Audit", x = "Max Intraspecific Distance", y = "Min Interspecific Distance", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_bg
  }

  # Panel E: Hybrid Index Triangle (h vs Q12)
  if ("hybrid_triangle_h_q12" %in% selected_analyses && is.data.frame(artifacts$triangle_df) && nrow(artifacts$triangle_df) >= 3L && all(c("hybrid_index_h", "interspecific_ancestry_q12") %in% names(artifacts$triangle_df))) {
    tdf <- artifacts$triangle_df
    p_tri <- ggplot2::ggplot(tdf, ggplot2::aes(x = hybrid_index_h, y = interspecific_ancestry_q12)) +
      ggplot2::geom_segment(x = 0, y = 0, xend = 0.5, yend = 1, linetype = "dotted", color = "#7F8C99") +
      ggplot2::geom_segment(x = 0.5, y = 1, xend = 1, yend = 0, linetype = "dotted", color = "#7F8C99") +
      ggplot2::geom_point(size = 2.4, color = "#0072B2", shape = 21, stroke = 0.8, fill = NA) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(title = "Hybrid Triangle (h vs Q12)", x = "Hybrid Index (h)", y = "Interspecific Heterozygosity (Q12)") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_tri
  }

  if (length(panels) == 0L) return(invisible(FALSE))

  title_txt <- if (nzchar(focal_taxon)) sprintf("Plantmatics Step 06 Selected Genetic Analyses (%s)", focal_taxon) else "Plantmatics Step 06 Selected Genetic Analyses"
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
  w_in <- if (ncol_g == 1L) 6.5 else 11.0
  h_in <- max(4.5, 4.2 * nrow_g)
  if (exists("save_packera_png_300", mode = "function")) {
    save_packera_png_300(combined, out_png, width = w_in, height = h_in)
  } else {
    ggplot2::ggsave(out_png, plot = combined, width = w_in, height = h_in, dpi = 300, bg = "white")
  }
  invisible(file.exists(out_png))
}
