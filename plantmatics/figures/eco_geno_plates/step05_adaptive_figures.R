# ==============================================================================
# Module: plantmatics/figures/eco_geno_plates/step05_adaptive_figures.R
# Dynamically composes a clean 300-DPI PNG publication plate containing strictly
# the panels corresponding to the user's selected Step 05 ecological analyses
# (zero blank tiles). Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s05_adaptive_palette <- c(
  "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#332288", "#882255", "#44AA99", "#999933", "#661100", "#88CCEE"
)

render_step05_adaptive_plate_png <- function(
  out_png,
  selected_analyses,
  artifacts,
  focal_taxon = ""
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(FALSE))
  panels <- list()

  # Panel A: Occurrence Distribution & IUCN EOO Convex Hulls
  if (any(c("iucn_eoo_aoo_metrics", "coord_hygiene_and_thinning") %in% selected_analyses) &&
      is.data.frame(artifacts$occ_df) && nrow(artifacts$occ_df) >= 3L &&
      all(c("decimalLongitude", "decimalLatitude", "species_standardized") %in% names(artifacts$occ_df))) {
    odf <- artifacts$occ_df
    n_tx <- max(1L, length(unique(odf$species_standardized)))
    p_map <- ggplot2::ggplot(odf, ggplot2::aes(x = decimalLongitude, y = decimalLatitude, color = species_standardized))
    if (is.data.frame(artifacts$hull_df) && nrow(artifacts$hull_df) >= 3L) {
      p_map <- p_map + ggplot2::geom_polygon(
        data = artifacts$hull_df,
        ggplot2::aes(x = lon, y = lat, group = taxon, color = taxon, fill = taxon),
        alpha = 0.14, linewidth = 0.65, inherit.aes = FALSE
      )
    }
    sub_lbl <- ""
    if (is.data.frame(artifacts$iucn_df) && nrow(artifacts$iucn_df) >= 1L) {
      sub_lbl <- paste(sprintf("%s: %s (AOO %.0f km2)", artifacts$iucn_df$taxon, artifacts$iucn_df$preliminary_iucn_category, artifacts$iucn_df$aoo_km2), collapse = " | ")
    }
    p_map <- p_map +
      ggplot2::geom_point(size = 2.4, shape = 21, stroke = 0.85, fill = NA) +
      ggplot2::scale_color_manual(values = rep(.s05_adaptive_palette, length.out = n_tx)) +
      ggplot2::scale_fill_manual(values = rep(.s05_adaptive_palette, length.out = n_tx), guide = "none") +
      ggplot2::labs(title = "Occurrences & IUCN Range Geometry (EOO/AOO)", subtitle = sub_lbl, x = "Longitude", y = "Latitude", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_map
  }

  # Panel B: Ecological Niche PCA-env Ordination
  if ("niche_pca_env_ordination" %in% selected_analyses && is.data.frame(artifacts$pca_df) && nrow(artifacts$pca_df) >= 3L) {
    pdf_e <- artifacts$pca_df
    p_pca <- ggplot2::ggplot(pdf_e, ggplot2::aes(x = Eco_PC1, y = Eco_PC2, color = species_standardized)) +
      ggplot2::geom_point(size = 2.5, shape = 21, stroke = 0.85, fill = NA) +
      ggplot2::scale_color_manual(values = rep(.s05_adaptive_palette, length.out = max(1L, length(unique(pdf_e$species_standardized))))) +
      ggplot2::labs(title = "Ecological Niche PCA-env Ordination", x = "Eco PC1", y = "Eco PC2", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_pca
  }

  # Panel C: In-Situ Lab Soil Chemistry (Serpentine Ca:Mg or Soil pH)
  if ("edaphic_substrate_contingency" %in% selected_analyses && is.data.frame(artifacts$lab_soil_raw) && nrow(artifacts$lab_soil_raw) >= 3L) {
    sdf <- artifacts$lab_soil_raw
    y_col <- if ("lab_ca_mg_ratio" %in% names(sdf) && sum(is.finite(sdf$lab_ca_mg_ratio)) >= 3L) "lab_ca_mg_ratio" else if ("lab_ph" %in% names(sdf) && sum(is.finite(sdf$lab_ph)) >= 3L) "lab_ph" else NA_character_
    if (!is.na(y_col)) {
      sdf_ok <- sdf[is.finite(sdf[[y_col]]), , drop = FALSE]
      p_soil <- ggplot2::ggplot(sdf_ok, ggplot2::aes(x = species_standardized, y = .data[[y_col]], color = species_standardized)) +
        ggplot2::geom_boxplot(fill = NA, outlier.shape = NA, width = 0.48) +
        ggplot2::geom_jitter(width = 0.14, size = 2.2, shape = 21, stroke = 0.8, fill = NA) +
        ggplot2::scale_color_manual(values = rep(.s05_adaptive_palette, length.out = max(1L, length(unique(sdf_ok$species_standardized))))) +
        ggplot2::labs(title = if (y_col == "lab_ca_mg_ratio") "In-Situ Soil Ca:Mg Serpentine Audit" else "In-Situ Soil pH Profile", x = NULL, y = y_col, color = "Taxon") +
        ggplot2::theme_minimal(base_size = 9) +
        ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_text(face = "bold"))
      if (y_col == "lab_ca_mg_ratio") {
        p_soil <- p_soil + ggplot2::geom_hline(yintercept = 1.0, linetype = "dashed", color = "#D55E00")
      }
      panels[[length(panels) + 1L]] <- p_soil
    }
  }

  # Panel D: All-Biome Circular Phenology / Allochronic Overlap
  if (any(c("circular_phenology_all_biome", "allochronic_isolation_overlap") %in% selected_analyses) &&
      is.data.frame(artifacts$pheno_curve_df) && nrow(artifacts$pheno_curve_df) >= 10L) {
    cdf <- artifacts$pheno_curve_df
    ov_sub <- ""
    if (is.data.frame(artifacts$allochrony_pw_df) && nrow(artifacts$allochrony_pw_df) >= 1L) {
      ov_sub <- sprintf("Delta-4 = %.2f (shift %.0f d, p = %.3f)", artifacts$allochrony_pw_df$delta4_overlap[1L], artifacts$allochrony_pw_df$phase_shift_days[1L], artifacts$allochrony_pw_df$phase_test_p[1L])
    }
    p_ph <- ggplot2::ggplot(cdf, ggplot2::aes(x = doy, y = density, color = taxon)) +
      ggplot2::geom_line(linewidth = 0.95) +
      ggplot2::scale_color_manual(values = rep(.s05_adaptive_palette, length.out = max(1L, length(unique(cdf$taxon))))) +
      ggplot2::scale_x_continuous(breaks = c(1, 91, 182, 274, 365), labels = c("Jan", "Apr", "Jul", "Oct", "Dec")) +
      ggplot2::labs(title = "Circular Flowering Phenology & Allochrony", subtitle = ov_sub, x = "Season (Day of Year)", y = "Circular Density", color = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_ph
  }

  # Panel E: Associate-Species Community Ordination
  if ("community_biotic_indval" %in% selected_analyses && is.data.frame(artifacts$comm_ord_df) && nrow(artifacts$comm_ord_df) >= 4L) {
    odf <- artifacts$comm_ord_df
    p_com <- ggplot2::ggplot(odf, ggplot2::aes(x = Axis1, y = Axis2, color = species_standardized)) +
      ggplot2::geom_point(size = 2.6, shape = 21, stroke = 0.85, fill = NA) +
      ggplot2::scale_color_manual(values = rep(.s05_adaptive_palette, length.out = max(1L, length(unique(odf$species_standardized))))) +
      ggplot2::labs(title = "Biotic Associate Community Ordination", x = "Ordination Axis 1", y = "Ordination Axis 2", color = "Focal Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_com
  }

  # Panel F: Future CMIP6 / Paleo LGM Range-Shift Projections
  if ("climate_shift_paleo_proj" %in% selected_analyses && is.data.frame(artifacts$shift_df) && nrow(artifacts$shift_df) >= 1L) {
    shdf <- artifacts$shift_df
    p_sh <- ggplot2::ggplot(shdf, ggplot2::aes(x = scenario_label, y = net_range_change_pct, fill = taxon)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "#7F8C99") +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72), width = 0.62) +
      ggplot2::scale_fill_manual(values = rep(.s05_adaptive_palette, length.out = max(1L, length(unique(shdf$taxon))))) +
      ggplot2::labs(title = "Projected Range Change (CMIP6 / LGM)", x = NULL, y = "Net Range Change (%)", fill = "Taxon") +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1), legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"))
    panels[[length(panels) + 1L]] <- p_sh
  }

  if (length(panels) == 0L) return(invisible(FALSE))

  title_txt <- if (nzchar(focal_taxon)) sprintf("Plantmatics Step 05 Selected Ecological Analyses (%s)", focal_taxon) else "Plantmatics Step 05 Selected Ecological Analyses"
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
