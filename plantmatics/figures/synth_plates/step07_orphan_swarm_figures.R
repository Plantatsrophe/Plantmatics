#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07_orphan_swarm_figures.R
# Project: Plantmatics Integrative Morphometrics and Phylogenomics Pipeline (NCU)
# Description:
#   Renders the 300-DPI PNG Phase C1 discovery plate
#   (`Figure_Orphan_and_Swarm_Discovery.png`) displaying EPSG:5070 Albers
#   geographic locations of discovered orphaned-anomaly endemics and contact-zone
#   hybrid swarms alongside a dispersion-ratio versus parental-chord diagnostic.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("theme_packera_open", mode = "function") && file.exists("plantmatics/figures/shared/theme_plantmatics_pub.R")) {
  tryCatch(source("plantmatics/figures/shared/theme_plantmatics_pub.R"), error = function(e) NULL)
}

render_orphan_and_swarm_discovery_png <- function(ref_df, demes_df, vouchers_df, out_png) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  pal <- c(
    De_Novo_Candidate_Endemic = "#0072B2",
    Stabilized_Hybridogeneous_Swarm = "#D55E00",
    Unstabilized_Contact_Hybrid_Swarm = "#CC79A7"
  )
  shp <- c(
    De_Novo_Candidate_Endemic = 21,
    Stabilized_Hybridogeneous_Swarm = 24,
    Unstabilized_Contact_Hybrid_Swarm = 22
  )
  base_th <- if (exists("theme_packera_open", mode = "function")) theme_packera_open(base_size = 9) else ggplot2::theme_classic(base_size = 9)

  has_demes <- is.data.frame(demes_df) && nrow(demes_df) > 0L
  if (!has_demes) {
    p_empty <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No cohesive orphaned-anomaly demes met n >= 3 sheets across >= 2 gatherings", size = 3.6) +
      ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) + ggplot2::theme_void() +
      ggplot2::labs(title = "Phase C1: Orphaned-Anomaly and Contact-Zone Swarm Discovery")
    tmp_p <- sprintf("%s.%d.tmp.png", sub("\\.png$", "", out_png), Sys.getpid())
    ggplot2::ggsave(tmp_p, p_empty, width = 9.0, height = 4.2, dpi = 300, bg = "white")
    file.rename(tmp_p, out_png)
    return(invisible(out_png))
  }

  # Panel A: Geographic map of discovered demes over faint background Packera occurrences
  d_geo <- demes_df[is.finite(suppressWarnings(as.numeric(demes_df$centroid_lat))) & is.finite(suppressWarnings(as.numeric(demes_df$centroid_lon))), , drop = FALSE]
  p_a <- ggplot2::ggplot()
  if (is.data.frame(ref_df) && all(c("decimalLongitude", "decimalLatitude") %in% names(ref_df))) {
    rlon <- suppressWarnings(as.numeric(ref_df$decimalLongitude)); rlat <- suppressWarnings(as.numeric(ref_df$decimalLatitude))
    ok_r <- is.finite(rlon) & is.finite(rlat)
    if (sum(ok_r) >= 2L) {
      bg_df <- data.frame(lon = rlon[ok_r], lat = rlat[ok_r])
      if (nrow(bg_df) > 2500L) bg_df <- bg_df[seq(1L, nrow(bg_df), length.out = 2500L), , drop = FALSE]
      p_a <- p_a + ggplot2::geom_point(data = bg_df, ggplot2::aes(x = lon, y = lat), color = "#CBD5E1", size = 0.7, alpha = 0.45)
    }
  }
  if (nrow(d_geo) > 0L) {
    d_geo$centroid_lon <- as.numeric(d_geo$centroid_lon); d_geo$centroid_lat <- as.numeric(d_geo$centroid_lat)
    p_a <- p_a +
      ggplot2::geom_point(
        data = d_geo,
        ggplot2::aes(x = centroid_lon, y = centroid_lat, color = deme_classification, fill = deme_classification, shape = deme_classification, size = n_sheets),
        stroke = 0.85, alpha = 0.90
      ) +
      ggplot2::geom_text(
        data = d_geo,
        ggplot2::aes(x = centroid_lon, y = centroid_lat, label = deme_id),
        nudge_y = 0.25, size = 2.5, fontface = "bold", check_overlap = TRUE
      ) +
      ggplot2::scale_color_manual(values = pal, drop = FALSE, name = "Deme Class") +
      ggplot2::scale_fill_manual(values = pal, drop = FALSE, name = "Deme Class") +
      ggplot2::scale_shape_manual(values = shp, drop = FALSE, name = "Deme Class") +
      ggplot2::scale_size_continuous(range = c(2.6, 5.8), name = "Sheets (n)")
  }
  p_a <- p_a + ggplot2::labs(title = "A. Discovered Orphan and Contact-Zone Demes", x = "Longitude (deg)", y = "Latitude (deg)") + base_th + ggplot2::theme(legend.position = "bottom")

  # Panel B: Internal Dispersion Ratio vs. Parental Chord Orthogonal Distance
  d_b <- demes_df
  d_b$disp_plot <- ifelse(is.finite(suppressWarnings(as.numeric(d_b$dispersion_ratio))), as.numeric(d_b$dispersion_ratio), 1.0)
  d_b$orth_plot <- ifelse(is.finite(suppressWarnings(as.numeric(d_b$min_chord_orth_d))), as.numeric(d_b$min_chord_orth_d), 2.0)
  p_b <- ggplot2::ggplot(d_b, ggplot2::aes(x = disp_plot, y = orth_plot, color = deme_classification, shape = deme_classification, size = n_sheets)) +
    ggplot2::geom_vline(xintercept = 1.25, linetype = "dashed", color = "#475569", linewidth = 0.5) +
    ggplot2::geom_hline(yintercept = 1.25, linetype = "dotted", color = "#94A3B8", linewidth = 0.5) +
    ggplot2::geom_point(stroke = 0.9, alpha = 0.9) +
    ggplot2::geom_text(ggplot2::aes(label = deme_id), nudge_y = 0.08, size = 2.5, fontface = "bold", check_overlap = TRUE, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = pal, drop = FALSE, name = "Deme Class") +
    ggplot2::scale_shape_manual(values = shp, drop = FALSE, name = "Deme Class") +
    ggplot2::scale_size_continuous(range = c(2.6, 5.8), name = "Sheets (n)") +
    ggplot2::labs(
      title = "B. Deme Cohesion vs. Parental Chord Offset",
      x = "Internal Dispersion Ratio (Sigma_deme / Sigma_parent)",
      y = "Min. Orthogonal Distance to Parental Chord"
    ) + base_th + ggplot2::theme(legend.position = "none")

  comb <- if (requireNamespace("patchwork", quietly = TRUE)) {
    (p_a | p_b) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
  } else p_a

  tmp_p <- sprintf("%s.%d.tmp.png", sub("\\.png$", "", out_png), Sys.getpid())
  ggplot2::ggsave(tmp_p, comb, width = 11.5, height = 5.2, dpi = 300, bg = "white")
  file.rename(tmp_p, out_png)
  invisible(out_png)
}

main_orphan_swarm_figures <- function(args = commandArgs(trailingOnly = TRUE)) {
  get_arg <- function(flag, dflt = "") { ix <- which(args == flag); if (length(ix) >= 1L && ix[1L] < length(args)) args[ix[1L] + 1L] else dflt }
  stage_dir <- get_arg("--stage-dir")
  if (!nzchar(stage_dir)) stop("--stage-dir is required.")
  d_csv <- file.path(stage_dir, "orphan_and_swarm_demes.csv")
  v_csv <- file.path(stage_dir, "orphan_and_swarm_vouchers.csv")
  r_csv <- file.path(stage_dir, "_inputs", "ref_library.csv")
  d_df <- if (file.exists(d_csv) && file.info(d_csv)$size > 5L) utils::read.csv(d_csv, stringsAsFactors = FALSE) else data.frame()
  v_df <- if (file.exists(v_csv) && file.info(v_csv)$size > 5L) utils::read.csv(v_csv, stringsAsFactors = FALSE) else data.frame()
  r_df <- if (file.exists(r_csv) && file.info(r_csv)$size > 5L) utils::read.csv(r_csv, stringsAsFactors = FALSE) else data.frame()
  render_orphan_and_swarm_discovery_png(r_df, d_df, v_df, file.path(stage_dir, "Figure_Orphan_and_Swarm_Discovery.png"))
}

if (sys.nframe() == 0L) main_orphan_swarm_figures()
