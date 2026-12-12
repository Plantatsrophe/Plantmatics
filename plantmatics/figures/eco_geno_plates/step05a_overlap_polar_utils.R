if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/eco_geno_plates/step05a_overlap_polar_utils.R
# Helpers for Step 05 Plates 05A & 05B:
#   1. Split upper-triangle (2D PCA-env Schoener's D) / lower-triangle (5D FAMD
#      Hypervolume BC) niche overlap matrix across all group counts.
#   2. True radial polar phenology clock without Cartesian y-axis spine, with
#      concentric internal count rings and Rayleigh R-bar vector key.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

build_split_niche_overlap_matrix_05a <- function(nsum, active_groups, t1_col, t2_col, sd_col, pv_col = NA_character_) {
  part_sel <- ""
  nsum_d <- nsum
  if ("Partition" %in% names(nsum)) {
    pv_part <- trimws(as.character(nsum$Partition))
    if (any(!is.na(pv_part) & pv_part == "Edaphic_Geologic")) {
      part_sel <- "Edaphic_Geologic"
      nsum_d <- nsum[!is.na(pv_part) & pv_part == "Edaphic_Geologic", , drop = FALSE]
    } else if (any(!is.na(pv_part) & pv_part == "Joint")) {
      part_sel <- "Joint"
      nsum_d <- nsum[!is.na(pv_part) & pv_part == "Joint", , drop = FALSE]
    }
  }
  nsum_d$D_val <- suppressWarnings(as.numeric(nsum_d[[sd_col]]))
  nsum_d$p_val <- if (!is.na(pv_col) && (pv_col %in% names(nsum_d))) suppressWarnings(as.numeric(nsum_d[[pv_col]])) else rep(NA_real_, nrow(nsum_d))
  has_5d <- ("BC_5D" %in% names(nsum)) && any(is.finite(suppressWarnings(as.numeric(nsum$BC_5D))))
  nsum_d$BC5_val <- if (has_5d) suppressWarnings(as.numeric(nsum_d$BC_5D)) else rep(NA_real_, nrow(nsum_d))
  nsum$BC5_val <- if (has_5d) suppressWarnings(as.numeric(nsum$BC_5D)) else rep(NA_real_, nrow(nsum))
  v2_pct <- if ("PC1_PC2_Var_Pct" %in% names(nsum_d)) stats::median(suppressWarnings(as.numeric(nsum_d$PC1_PC2_Var_Pct)), na.rm = TRUE) else NA_real_
  vnd_pct <- if ("Var_ND_Pct" %in% names(nsum)) stats::median(suppressWarnings(as.numeric(nsum$Var_ND_Pct)), na.rm = TRUE) else NA_real_

  taxa_u <- sort(unique(c(as.character(nsum_d[[t1_col]]), as.character(nsum_d[[t2_col]]))))
  taxa_u <- taxa_u[!is.na(taxa_u) & nzchar(taxa_u)]
  if (length(active_groups) >= 2L && any(active_groups %in% taxa_u)) {
    taxa_u <- unique(c(intersect(active_groups, taxa_u), setdiff(taxa_u, active_groups)))
  }
  nt <- length(taxa_u)
  if (nt < 2L) return(empty_packera_panel_gg("D. Pairwise Niche Overlap", "Requires \u2265 2 niche groups"))

  mat_d <- matrix(NA_real_, nrow = nt, ncol = nt, dimnames = list(taxa_u, taxa_u))
  mat_p <- matrix(NA_real_, nrow = nt, ncol = nt, dimnames = list(taxa_u, taxa_u))
  mat_bc <- matrix(NA_real_, nrow = nt, ncol = nt, dimnames = list(taxa_u, taxa_u))
  for (ri in seq_len(nrow(nsum_d))) {
    a <- as.character(nsum_d[[t1_col]][ri]); b <- as.character(nsum_d[[t2_col]][ri])
    if (!(a %in% taxa_u) || !(b %in% taxa_u)) next
    dv <- nsum_d$D_val[ri]; pv <- nsum_d$p_val[ri]; bv <- nsum_d$BC5_val[ri]
    if (is.finite(dv)) { mat_d[a, b] <- dv; mat_d[b, a] <- dv }
    if (is.finite(pv)) { mat_p[a, b] <- pv; mat_p[b, a] <- pv }
    if (is.finite(bv)) { mat_bc[a, b] <- bv; mat_bc[b, a] <- bv }
  }
  if (has_5d && any(!is.finite(mat_bc[row(mat_bc) != col(mat_bc)]))) {
    for (ri in seq_len(nrow(nsum))) {
      a <- as.character(nsum[[t1_col]][ri]); b <- as.character(nsum[[t2_col]][ri]); bv <- nsum$BC5_val[ri]
      if ((a %in% taxa_u) && (b %in% taxa_u) && is.finite(bv) && !is.finite(mat_bc[a, b])) { mat_bc[a, b] <- bv; mat_bc[b, a] <- bv }
    }
  }

  # Matrix layout: row 1 at top (y = rev(taxa_u)), col 1 at left (x = taxa_u)
  # Upper-right visual triangle (col_idx > row_idx): 2D Schoener's D
  # Lower-left visual triangle (col_idx < row_idx): 5D Hypervolume BC (if has_5d, else 2D D)
  is_post_eco <- any(grepl("^Ecotype_", taxa_u))
  cells <- list()
  for (r_i in seq_len(nt)) {
    for (c_i in seq_len(nt)) {
      tx_r <- taxa_u[r_i]; tx_c <- taxa_u[c_i]
      if (r_i == c_i) {
        cells[[length(cells) + 1L]] <- data.frame(
          RowTx = tx_r, ColTx = tx_c, tri = "diag", val = NA_real_,
          lbl = if (nt <= 10L) "1.00" else "", stringsAsFactors = FALSE
        )
      } else if (c_i > r_i) {
        dv <- mat_d[r_i, c_i]; pv <- mat_p[r_i, c_i]
        star <- if (!is_post_eco && is.finite(pv) && pv < 0.05) "*" else ""
        cells[[length(cells) + 1L]] <- data.frame(
          RowTx = tx_r, ColTx = tx_c, tri = "upper_d2", val = dv,
          lbl = if (is.finite(dv)) sprintf("%.2f%s", dv, star) else "", stringsAsFactors = FALSE
        )
      } else {
        bv <- if (has_5d && is.finite(mat_bc[r_i, c_i])) mat_bc[r_i, c_i] else mat_d[r_i, c_i]
        pv <- if (!has_5d) mat_p[r_i, c_i] else NA_real_
        star <- if (!is_post_eco && !has_5d && is.finite(pv) && pv < 0.05) "*" else ""
        cells[[length(cells) + 1L]] <- data.frame(
          RowTx = tx_r, ColTx = tx_c, tri = "lower_bc5", val = bv,
          lbl = if (is.finite(bv)) sprintf("%.2f%s", bv, star) else "", stringsAsFactors = FALSE
        )
      }
    }
  }
  cdf <- do.call(rbind, cells)
  cdf$ColTx <- factor(cdf$ColTx, levels = taxa_u)
  cdf$RowTx <- factor(cdf$RowTx, levels = rev(taxa_u))

  is_ecotype <- any(grepl("^(Ecotype|Morphotype|Complex|Cluster)", taxa_u))
  ax_fn <- if (is_ecotype) {
    function(v) wrap_clean_label_r(gsub("_", " ", as.character(v)), width = 22L)
  } else {
    icn_discrete_labeller(abbreviate_genus = TRUE)
  }
  txt_sz <- if (nt > 13L) 2.55 else if (nt > 9L) 2.85 else 3.20
  p_tag <- if (part_sel == "Edaphic_Geologic") "Edaphic " else if (part_sel == "Joint") "Joint " else ""
  d_title <- if (has_5d) "D. Split Niche Overlap: 2D Schoener's D & 5D Hypervolume BC" else "D. Pairwise PCA-env Niche Overlap (Schoener's D)"
  d_sub <- if (has_5d) {
    if (is.finite(v2_pct) && is.finite(vnd_pct)) sprintf("Upper-right: %s2D PCA-env D (%.0f%% var%s) | Lower-left: 5D FAMD BC (%.0f%% var)", p_tag, v2_pct, if (is_post_eco) "; descriptive" else "; * P < 0.05", vnd_pct)
    else sprintf("Upper-right: %s2D PCA-env D%s | Lower-left: 5D Hypervolume BC", p_tag, if (is_post_eco) " (descriptive)" else " (* P < 0.05)")
  } else if (is_post_eco) {
    sprintf("Broennimann et al. (2012) %sKDE (post-clustering ecotypes; p-values suppressed)", p_tag)
  } else sprintf("Broennimann et al. (2012) %sKDE (* = background equivalency P < 0.05)", p_tag)

  diag_df <- cdf[cdf$tri == "diag", , drop = FALSE]
  off_df <- cdf[cdf$tri != "diag", , drop = FALSE]
  ggplot2::ggplot() +
    ggplot2::geom_tile(data = off_df, ggplot2::aes(x = .data$ColTx, y = .data$RowTx, fill = .data$val), color = "white", linewidth = 0.45) +
    ggplot2::geom_tile(data = diag_df, ggplot2::aes(x = .data$ColTx, y = .data$RowTx), fill = "#E2E8F0", color = "white", linewidth = 0.55) +
    ggplot2::geom_text(data = off_df, ggplot2::aes(x = .data$ColTx, y = .data$RowTx, label = .data$lbl),
                       size = txt_sz, color = ifelse(is.finite(off_df$val) & off_df$val > 0.52, "#0F172A", "white")) +
    ggplot2::geom_text(data = diag_df, ggplot2::aes(x = .data$ColTx, y = .data$RowTx, label = .data$lbl),
                       size = txt_sz * 0.92, color = "#475569", fontface = "bold") +
    ggplot2::scale_fill_viridis_c(option = "viridis", limits = c(0, 1), na.value = "#F1F5F9", name = "Overlap\n(0 to 1)") +
    ggplot2::scale_x_discrete(labels = ax_fn) +
    ggplot2::scale_y_discrete(labels = ax_fn) +
    theme_plantmatics_pub(base_size = 10.8) +
    ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold", size = 11.3, color = "#0F172A", margin = ggplot2::margin(b = 2)),
                   plot.subtitle = ggplot2::element_text(size = 9.0, color = "#475569", margin = ggplot2::margin(b = 5)),
                   axis.text.x = ggplot2::element_text(angle = 36, hjust = 1, size = 9.0), axis.text.y = ggplot2::element_text(size = 9.0)) +
    ggplot2::labs(title = d_title, subtitle = d_sub, x = NULL, y = NULL)
}

build_true_polar_anthesis_clock_05b <- function(
  sub_polar, active_groups, pal_map, shp_map,
  w_circ_mean_doy = NA_real_, delta_bic = NA_real_, ashman_d = NA_real_,
  ref_lat = NA_real_, is_species = TRUE
) {
  month_breaks <- c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335)
  month_lbls <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  w_anth <- if ("anthesis_dominance_weight" %in% names(sub_polar)) {
    wv <- suppressWarnings(as.numeric(sub_polar$anthesis_dominance_weight))
    ifelse(is.finite(wv) & wv > 0.0, wv, 1.0)
  } else rep(1.0, nrow(sub_polar))
  th_p <- 2.0 * pi * sub_polar$hop_clean / 365.25
  s_w <- sum(w_anth * sin(th_p), na.rm = TRUE); c_w <- sum(w_anth * cos(th_p), na.rm = TRUE)
  if (!is.finite(w_circ_mean_doy) && nrow(sub_polar) >= 1L && sqrt(s_w^2 + c_w^2) > 1e-8) {
    w_circ_mean_doy <- ((atan2(s_w, c_w) * (365.25 / (2.0 * pi)) - 1.0) %% 365.25) + 1.0
  }
  r_emp <- sqrt(s_w^2 + c_w^2) / max(sum(w_anth), 1e-8)
  bw_p <- 365.25 / 24.0
  max_h_all <- max(as.numeric(table(floor((sub_polar$hop_clean - 1.0) / bw_p))), 1.0)
  sp_circ <- do.call(rbind, lapply(active_groups, function(g) {
    sg <- sub_polar[sub_polar$plot_group == g, , drop = FALSE]
    if (nrow(sg) < 2L) return(NULL)
    tg <- 2.0 * pi * sg$hop_clean / 365.25
    ms <- mean(sin(tg)); mc <- mean(cos(tg)); rv <- sqrt(ms^2 + mc^2)
    mdoy <- ((atan2(ms, mc) * (365.25 / (2.0 * pi)) - 1.0) %% 365.25) + 1.0
    data.frame(group = g, doy = mdoy, r_len = rv * max_h_all * 0.94, r_bar = rv, stringsAsFactors = FALSE)
  }))

  ring_vals <- unique(pmax(1L, round(c(0.50, 1.00) * max_h_all)))
  ring_lbl_df <- data.frame(doy = rep(18.0, length(ring_vals)), y = ring_vals, lbl = sprintf("n=%d", ring_vals), stringsAsFactors = FALSE)
  p_met <- c(if (is.finite(w_circ_mean_doy)) sprintf("Mean DOY %.1f", w_circ_mean_doy) else NULL,
             if (is.finite(r_emp)) sprintf("R\u0304=%.2f", r_emp) else NULL,
             if (is.finite(delta_bic)) sprintf("\u0394BIC=%+.1f", delta_bic) else NULL,
             if (is.finite(ashman_d)) sprintf("D=%.2f", ashman_d) else NULL)
  clk_ttl <- if (is.finite(ref_lat)) sprintf("B. Hopkins-Adjusted Clock (Ref. %.1f\u00b0N)", ref_lat) else "B. Circular Anthesis Clock"
  polar_sub <- paste(c("Angle = adjusted mean DOY; radius = Rayleigh R\u0304 \u2208 [0, 1]", if (length(p_met) > 0L) paste(p_met, collapse = " | ") else NULL), collapse = "\n")

  p_polar <- ggplot2::ggplot(sub_polar, ggplot2::aes(x = .data$hop_clean)) +
    ggplot2::geom_hline(yintercept = ring_vals, linetype = "dotted", color = "#CBD5E1", linewidth = 0.45) +
    ggplot2::geom_histogram(binwidth = bw_p, boundary = 1, fill = "#CBD5E1", color = "#64748B", alpha = 0.44, linewidth = 0.30, na.rm = TRUE) +
    ggplot2::geom_label(data = ring_lbl_df, ggplot2::aes(x = .data$doy, y = .data$y, label = .data$lbl), inherit.aes = FALSE, size = 2.60, color = "#475569", fill = grDevices::adjustcolor("white", alpha.f = 0.88), linewidth = 0.15, label.padding = grid::unit(0.10, "lines"))
  if (!is.null(sp_circ) && nrow(sp_circ) > 0L) {
    p_polar <- p_polar +
      ggplot2::geom_point(data = sp_circ, ggplot2::aes(x = .data$doy, y = .data$r_len), shape = 16L, size = 3.5, color = "white", alpha = 0.90, inherit.aes = FALSE, show.legend = FALSE) +
      ggplot2::geom_point(data = sp_circ, ggplot2::aes(x = .data$doy, y = .data$r_len, color = .data$group, shape = .data$group), size = 2.8, stroke = 1.20, fill = NA, inherit.aes = FALSE, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = pal_map, guide = "none") + ggplot2::scale_shape_manual(values = shp_map, guide = "none")
  }
  p_polar + ggplot2::coord_polar(start = 0) +
    ggplot2::scale_x_continuous(limits = c(1, 366.25), breaks = month_breaks, labels = month_lbls) +
    ggplot2::scale_y_continuous(limits = c(0, max_h_all * 1.08), expand = c(0, 0)) +
    theme_plantmatics_pub(base_size = 10.8) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "#E2E8F0", linewidth = 0.35),
      plot.title.position = "plot",
      plot.title = ggplot2::element_text(face = "bold", size = 11.3, color = "#0F172A", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569", lineheight = 1.14),
      plot.margin = ggplot2::margin(4, 10, 4, 6, unit = "pt")
    ) +
    ggplot2::labs(title = clk_ttl, subtitle = polar_sub, x = NULL, y = NULL)
}
