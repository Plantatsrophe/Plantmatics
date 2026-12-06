if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step03_figures.R
# Step 03 Canonical 300-DPI PNG Figures (Momocs EFA + LM3 Radial ECT + Ontogeny):
#   1. fig03a_efa_morphospace_and_harmonics.png
#   2. fig03b_topological_ect_and_heteroblasty.png
#   3. fig03c_ontogenetic_heteroblasty_norms.png (via step03c_ontogeny_figures.R)
# ==============================================================================

if (!exists("render_step03c_ontogeny_norms_png", mode = "function")) {
  for (.s03c_p in c("scripts/figures/step03c_ontogeny_figures.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step03c_ontogeny_figures.R"))) {
    if (!is.na(.s03c_p) && nzchar(.s03c_p) && file.exists(.s03c_p)) { source(.s03c_p); break }
  }
}

.build_upright_glyph_strip_03a <- function(
  pca_use,
  axis_idx = 1L,
  obs_scores = NULL,
  probs = c(0.05, 0.25, 0.50, 0.75, 0.95),
  vertical = FALSE
) {
  if (is.null(pca_use) || is.null(pca_use$rotation) || is.null(pca_use$center) ||
      ncol(pca_use$rotation) < axis_idx || !exists("reconstruct_efa_outline", mode = "function")) {
    return(NULL)
  }
  ax_sd <- if (!is.null(pca_use$sdev) && length(pca_use$sdev) >= axis_idx && is.finite(pca_use$sdev[axis_idx]) && pca_use$sdev[axis_idx] > 1e-6) {
    pca_use$sdev[axis_idx]
  } else 0.15
  obs_fin <- suppressWarnings(as.numeric(obs_scores))
  obs_fin <- obs_fin[is.finite(obs_fin)]
  q_vals <- if (length(obs_fin) >= 5L) {
    as.numeric(stats::quantile(obs_fin, probs = probs, na.rm = TRUE, names = FALSE))
  } else {
    stats::qnorm(probs) * ax_sd
  }
  q_tags <- sprintf("P%02d", as.integer(round(100.0 * probs)))
  rot_v <- as.numeric(pca_use$rotation[, axis_idx])
  if (!is.null(pca_use$scale) && is.numeric(pca_use$scale) && length(pca_use$scale) == length(rot_v)) {
    rot_v <- rot_v * as.numeric(pca_use$scale)
  }
  polys <- list(); lbls <- list()
  for (k in seq_along(q_vals)) {
    h_rec <- as.numeric(pca_use$center) + rot_v * q_vals[k]
    names(h_rec) <- if (!is.null(names(pca_use$center))) names(pca_use$center) else rownames(pca_use$rotation)
    pts <- tryCatch(reconstruct_efa_outline(h_rec, nb_pts = 96L), error = function(e) NULL)
    if (is.null(pts) || !is.matrix(pts) || nrow(pts) < 12L) next
    pts_c <- scale(pts, center = TRUE, scale = FALSE)
    max_r <- max(sqrt(rowSums(pts_c^2)), 1e-6)
    nx <- (pts_c[, 1L] / max_r) * 0.40
    ny <- (pts_c[, 2L] / max_r) * 0.40
    cx <- if (isTRUE(vertical)) 0.0 else as.numeric(k)
    cy <- if (isTRUE(vertical)) as.numeric(k) else 0.0
    polys[[length(polys) + 1L]] <- data.frame(gid = k, x = cx + nx, y = cy + ny)
    lbls[[length(lbls) + 1L]] <- data.frame(
      x = if (isTRUE(vertical)) 0.0 else as.numeric(k),
      y = if (isTRUE(vertical)) as.numeric(k) - 0.48 else -0.49,
      txt = q_tags[k], stringsAsFactors = FALSE
    )
  }
  if (length(polys) == 0L) return(NULL)
  p_df <- do.call(rbind, polys); l_df <- do.call(rbind, lbls)
  xlims <- if (isTRUE(vertical)) c(-0.62, 0.62) else c(0.42, length(q_vals) + 0.58)
  ylims <- if (isTRUE(vertical)) c(0.32, length(q_vals) + 0.58) else c(-0.66, 0.52)
  ggplot2::ggplot(p_df, ggplot2::aes(x = .data$x, y = .data$y, group = .data$gid)) +
    ggplot2::geom_polygon(fill = "#E2E8F0", color = "#1E293B", linewidth = 0.68) +
    ggplot2::geom_text(data = l_df, mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$txt),
                       inherit.aes = FALSE, size = 3.05, color = "#334155", fontface = "bold") +
    ggplot2::coord_fixed(ratio = 1.0, xlim = xlims, ylim = ylims, expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::labs(title = if (isTRUE(vertical)) sprintf("PC%d\nQuantiles", axis_idx) else sprintf("PC%d Empirical Quantile Leaf Shapes (P05 to P95, Isotropic 1:1)", axis_idx)) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 9.4, face = "bold", hjust = 0.5, color = "#1E293B", margin = ggplot2::margin(b = 2)))
}

.build_ect_colorbar_strip_03b <- function() {
  cb_df <- data.frame(x = seq(-1.0, 1.0, length.out = 121L), y = 1.0)
  ggplot2::ggplot(cb_df, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$x)) +
    ggplot2::geom_tile(height = 0.55) +
    ggplot2::scale_fill_viridis_c(option = "viridis", limits = c(-1, 1), guide = "none") +
    ggplot2::scale_x_continuous(
      breaks = c(-1.0, -0.5, 0.0, 0.5, 1.0),
      labels = c("-1.0 (Deep Sinus)", "-0.5", "0.0", "+0.5", "+1.0 (Convex Apex)"),
      expand = c(0.02, 0.02)
    ) +
    ggplot2::labs(x = "Normalized Euler Characteristic \u03c7(r, \u03b8) Across 32 Rings \u00d7 360\u00b0 Polar Directions", y = NULL) +
    ggplot2::theme_void(base_size = 9.2) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 8.4, color = "#334155", margin = ggplot2::margin(t = 2)),
      axis.title.x = ggplot2::element_text(size = 8.8, face = "bold", color = "#1E293B", margin = ggplot2::margin(t = 3)),
      plot.margin = ggplot2::margin(2, 18, 2, 18)
    )
}

render_step03_figures_suite <- function(
  efa_df,
  specimen_df,
  harm_mat = NULL,
  pca_fit = NULL,
  figures_dir = "outputs/figures",
  output_csv_path = NULL,
  sym_pca_fit = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) {
    warning("Step 03 figures skipped: ggplot2 and patchwork are required.")
    return(invisible(character(0)))
  }
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(figures_dir, output_csv_path) else as.character(figures_dir)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  spec_df <- as.data.frame(if (!is.null(specimen_df) && nrow(specimen_df) > 0L) specimen_df else efa_df, stringsAsFactors = FALSE)
  if (is.null(spec_df) || nrow(spec_df) == 0L) return(invisible(character(0)))

  spec_df$plot_group <- resolve_plot_group_labels(spec_df)
  active_groups <- sort(unique(spec_df$plot_group[!is.na(spec_df$plot_group) & nzchar(spec_df$plot_group) & spec_df$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- unique(spec_df$plot_group)
  spec_df <- spec_df[spec_df$plot_group %in% active_groups, , drop = FALSE]
  bas_m03 <- if ("morph_tier_source" %in% names(spec_df)) is.na(spec_df$morph_tier_source) | !(trimws(as.character(spec_df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(spec_df))
  bas_spec_df <- if (any(bas_m03)) spec_df[bas_m03, , drop = FALSE] else spec_df
  bas_efa_df <- if (is.data.frame(efa_df) && "leaf_zone" %in% names(efa_df)) efa_df[is.na(efa_df$leaf_zone) | tolower(trimws(as.character(efa_df$leaf_zone))) == "basal", , drop = FALSE] else efa_df

  pal_map <- get_combinatorial_palette_r(active_groups); shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  cnt_map <- table(bas_spec_df$plot_group)
  lbl_exprs <- format_icn_label_vec(active_groups, abbreviate_genus = (length(active_groups) > 5L), counts_map = cnt_map)
  names(lbl_exprs) <- active_groups
  bas_spec_df$pc1_num <- if ("PC1" %in% names(bas_spec_df)) suppressWarnings(as.numeric(bas_spec_df$PC1)) else rep(0.0, nrow(bas_spec_df))
  bas_spec_df$pc2_num <- if ("PC2" %in% names(bas_spec_df)) suppressWarnings(as.numeric(bas_spec_df$PC2)) else rep(0.0, nrow(bas_spec_df))

  # Plate 03A: fig03a_efa_morphospace_and_harmonics.png
  fn_03a <- function() {
    spec_df <- bas_spec_df; efa_df <- bas_efa_df
    hp_prof <- attr(specimen_df, "harmonic_power_profile")
    harm_cols <- grep("^[ABCD][0-9]+$", names(spec_df), value = TRUE)
    max_h <- if (!is.null(hp_prof) && !is.null(hp_prof$power_by_h) && length(hp_prof$power_by_h) >= 6L) {
      length(hp_prof$power_by_h)
    } else if (length(harm_cols) > 0L) max(suppressWarnings(as.integer(gsub("^[ABCD]", "", harm_cols))), na.rm = TRUE) else 12L
    max_h <- max(6L, min(24L, ifelse(is.finite(max_h), max_h, 12L)))
    h_opt_val <- if ("efd_harmonic_opt" %in% names(spec_df) && any(is.finite(suppressWarnings(as.numeric(spec_df$efd_harmonic_opt))))) {
      as.integer(stats::median(suppressWarnings(as.numeric(spec_df$efd_harmonic_opt)), na.rm = TRUE))
    } else min(12L, max_h)

    if (!is.null(hp_prof) && !is.null(hp_prof$power_by_h) && length(hp_prof$power_by_h) >= max_h) {
      pow_vec <- as.numeric(hp_prof$power_by_h[seq_len(max_h)])
      cum_pow <- if (!is.null(hp_prof$cum_tot_by_h) && length(hp_prof$cum_tot_by_h) >= max_h) as.numeric(hp_prof$cum_tot_by_h[seq_len(max_h)]) else (100.0 * cumsum(pow_vec) / max(sum(pow_vec), 1e-12))
    } else {
      pow_vec <- vapply(seq_len(max_h), function(k) {
        ck <- intersect(paste0(c("A", "B", "C", "D"), k), names(spec_df))
        if (length(ck) == 0L) return(0.0)
        m_k <- as.matrix(spec_df[, ck, drop = FALSE]); storage.mode(m_k) <- "double"
        ok_r <- rowSums(is.finite(m_k)) > 0L
        if (!any(ok_r)) return(0.0)
        mean(0.5 * rowSums(m_k[ok_r, , drop = FALSE]^2, na.rm = TRUE), na.rm = TRUE)
      }, numeric(1))
      if (sum(pow_vec) <= 1e-12) pow_vec <- (1.0 / (seq_len(max_h)^2.4))
      cum_pow <- 100.0 * cumsum(pow_vec) / max(sum(pow_vec), 1e-12)
    }
    hp_df <- data.frame(harmonic = seq_len(max_h), log_pow = log10(pmax(pow_vec, 1e-9)), cum_power = cum_pow)

    asym_med <- NA_real_
    for (acol in c("bilateral_asymmetry", "asym_power_pct", "pct_asymmetry")) {
      for (src_df in list(efa_df, spec_df)) {
        if (!is.null(src_df) && is.data.frame(src_df) && (acol %in% names(src_df))) {
          av <- suppressWarnings(as.numeric(src_df[[acol]])); av <- av[is.finite(av)]
          if (length(av) > 0L) {
            m_av <- stats::median(av, na.rm = TRUE)
            if (m_av <= 1.0 && max(av, na.rm = TRUE) <= 1.0 && !grepl("power_pct", acol)) m_av <- 100.0 * m_av
            asym_med <- m_av; break
          }
        }
      }
      if (is.finite(asym_med)) break
    }
    h_cum_at_opt <- cum_pow[min(length(cum_pow), max(1L, h_opt_val))]
    h_pct_lbl <- if (is.finite(h_cum_at_opt) && h_cum_at_opt >= 99.95 && h_cum_at_opt < 99.999) sprintf("%.2f%%", h_cum_at_opt) else sprintf("%.1f%%", h_cum_at_opt)
    asym_sub <- if (is.finite(asym_med)) sprintf("H_opt = %d (%s cum. power) | Med bilateral asymmetry = %.1f%%", h_opt_val, h_pct_lbl, asym_med) else sprintf("H_opt = %d (%s cumulative Fourier power)", h_opt_val, h_pct_lbl)

    p03a_power <- ggplot2::ggplot(hp_df, ggplot2::aes(x = .data$harmonic, y = .data$log_pow)) +
      ggplot2::geom_vline(ggplot2::aes(xintercept = h_opt_val, color = "Selected H_opt Cutoff", linetype = "Selected H_opt Cutoff"), linewidth = 0.8) +
      ggplot2::geom_line(ggplot2::aes(color = "Mean Harmonic Power", linetype = "Mean Harmonic Power"), linewidth = 0.95) +
      ggplot2::geom_point(ggplot2::aes(color = "Mean Harmonic Power"), shape = 1L, size = 2.4, stroke = 0.95, show.legend = FALSE) +
      ggplot2::annotate("label", x = h_opt_val, y = max(hp_df$log_pow) - 0.18 * diff(range(hp_df$log_pow)), label = sprintf("H_opt = %d\n(%s)", h_opt_val, h_pct_lbl),
                        hjust = if (h_opt_val >= max_h - 2L) 1.05 else -0.08, size = 3.2, color = "#D55E00", fill = "white") +
      ggplot2::scale_x_continuous(breaks = pretty(c(1, max_h))) +
      ggplot2::scale_color_manual(values = c("Mean Harmonic Power" = "#0072B2", "Selected H_opt Cutoff" = "#D55E00"), name = NULL) +
      ggplot2::scale_linetype_manual(values = c("Mean Harmonic Power" = "solid", "Selected H_opt Cutoff" = "dotted"), name = NULL) +
      theme_packera_pub(base_size = 11.2) + ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(title = "B. Log-Scale Harmonic Power Decay", subtitle = asym_sub, x = "Harmonic Order (n)", y = expression(log[10] * "(Mean Harmonic Power)"))

    # Panel A: Adaptive High-N Symmetric EFA PCA + Empirical Quantile Margin Leaf Glyphs
    pca_use <- if (!is.null(sym_pca_fit)) sym_pca_fit else pca_fit
    pc_cols <- grep("^PC[0-9]+$", names(spec_df), value = TRUE)
    pc_cols <- pc_cols[order(as.integer(sub("^PC", "", pc_cols)))]
    var_pcts <- if (!is.null(pca_use) && !is.null(pca_use$sdev)) {
      (pca_use$sdev^2) / max(sum(pca_use$sdev^2), 1e-12) * 100.0
    } else if (length(pc_cols) >= 2L) {
      vv <- vapply(pc_cols, function(cl) stats::var(suppressWarnings(as.numeric(spec_df[[cl]])), na.rm = TRUE), numeric(1))
      vv / max(sum(vv, na.rm = TRUE), 1e-12) * 100.0
    } else c(50.0, 25.0)

    n_multi_island <- if ("ECT_PC1" %in% names(spec_df)) sum(!is.finite(spec_df$pc1_num) & is.finite(suppressWarnings(as.numeric(spec_df$ECT_PC1)))) else 0L
    pc_sub <- spec_df[is.finite(spec_df$pc1_num) & is.finite(spec_df$pc2_num), , drop = FALSE]

    p03a_base <- ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.45) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.45)
    ad_pc <- add_adaptive_2d_layer_gg(p03a_base, pc_sub, "pc1_num", "pc2_num", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50, pad_frac = 0.10, overlay_types = TRUE)
    sub_03a_b <- if (isTRUE(ad_pc$is_high_n)) {
      "Density backdrop + 50% core contours + species centroids + Types (1 to 99% bounds)"
    } else "Authority-anchored PCA (hollow markers + 85% ellipses + Types)"
    if (n_multi_island > 0L) sub_03a_b <- paste0(sub_03a_b, sprintf(" | %d multi-island OTUs in fig03b", n_multi_island))
    p03a_pca <- ad_pc$plot + theme_packera_pub(base_size = 11.4) +
      ggplot2::labs(
        title = "A. Symmetric Elliptic Fourier Morphospace", subtitle = sub_03a_b,
        x = sprintf("Symmetric EFA PC1 (%.1f%%)", ifelse(length(var_pcts) >= 1L, var_pcts[1L], 0.0)),
        y = sprintf("Symmetric EFA PC2 (%.1f%%)", ifelse(length(var_pcts) >= 2L, var_pcts[2L], 0.0))
      )
    p03a_pca <- apply_high_richness_legend_gg(p03a_pca, length(active_groups))

    # Empirical quantile inverse-Fourier margin glyph strips along PC1 (top) and PC2 (right)
    g_pc1 <- .build_upright_glyph_strip_03a(pca_use, axis_idx = 1L, obs_scores = pc_sub$pc1_num, vertical = FALSE)
    g_pc2 <- .build_upright_glyph_strip_03a(pca_use, axis_idx = 2L, obs_scores = pc_sub$pc2_num, vertical = TRUE)
    p03a_top <- if (!is.null(g_pc1) && !is.null(g_pc2)) {
      patchwork::wrap_plots(g_pc1, patchwork::plot_spacer(), p03a_pca, g_pc2, ncol = 2L, widths = c(1.0, 0.24), heights = c(0.27, 1.0))
    } else p03a_pca

    # Panel C: Dynamic Retained PCs Scree
    k_show <- min(length(var_pcts), max(5L, if ("efd_k95_pcs" %in% names(spec_df) && any(is.finite(suppressWarnings(as.numeric(spec_df$efd_k95_pcs))))) as.integer(max(suppressWarnings(as.numeric(spec_df$efd_k95_pcs)), na.rm = TRUE)) else length(pc_cols)))
    k_show <- max(2L, min(15L, k_show))
    scree_df <- data.frame(
      pc_idx = seq_len(k_show), pc_lbl = factor(paste0("PC", seq_len(k_show)), levels = paste0("PC", seq_len(k_show))),
      pct_var = var_pcts[seq_len(k_show)], cum_var = cumsum(var_pcts[seq_len(k_show)])
    )
    scree_df$bar_vjust <- ifelse(scree_df$pct_var >= 24, 1.45, -0.35)
    p03a_scree <- ggplot2::ggplot(scree_df, ggplot2::aes(x = .data$pc_lbl, y = .data$pct_var)) +
      ggplot2::geom_col(ggplot2::aes(fill = "Individual Axis Variance (%)"), color = "#374151", width = 0.65, linewidth = 0.5) +
      ggplot2::geom_line(ggplot2::aes(x = .data$pc_idx, y = .data$cum_var, color = "Cumulative Variance (%)"), linewidth = 0.9) +
      ggplot2::geom_point(ggplot2::aes(x = .data$pc_idx, y = .data$cum_var, color = "Cumulative Variance (%)"), shape = 2L, size = 2.4, stroke = 0.9) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", .data$pct_var), vjust = .data$bar_vjust), size = 3.0, color = "#1F2937") +
      ggplot2::scale_fill_manual(values = c("Individual Axis Variance (%)" = "#E5E7EB"), name = NULL) +
      ggplot2::scale_color_manual(values = c("Cumulative Variance (%)" = "#009E73"), name = NULL) +
      ggplot2::scale_y_continuous(limits = c(0, 108), expand = ggplot2::expansion(mult = c(0, 0.03))) +
      theme_packera_pub(base_size = 11.2) +
      ggplot2::theme(legend.position = "bottom", axis.text.x = ggplot2::element_text(angle = if (k_show > 8L) 35 else 0, hjust = if (k_show > 8L) 1 else 0.5)) +
      ggplot2::labs(
        title = sprintf("C. Dynamic Subspace Variance Spectrum (PC1 to PC%d)", k_show),
        subtitle = sprintf("PC1 = %.1f%% | Cumulative PC1 to PC%d = %.1f%%", scree_df$pct_var[1L], k_show, max(scree_df$cum_var, na.rm = TRUE)),
        x = "Principal Component Axis", y = "Variance Explained (%)"
      )

    ord_key_03a <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(pc_sub, is_high_n = ad_pc$is_high_n) else NULL
    plate_03a <- if (!is.null(ord_key_03a)) {
      (p03a_top / ord_key_03a / (p03a_power | p03a_scree)) + patchwork::plot_layout(heights = c(1.58, 0.11, 0.95))
    } else {
      (p03a_top / (p03a_power | p03a_scree)) + patchwork::plot_layout(heights = c(1.58, 0.95))
    }
    plate_03a <- plate_03a +
      patchwork::plot_annotation(title = "Step 03: Elliptic Fourier Harmonic Calibration & Upright Leaf Morphospace",
                                 theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
    save_packera_png_300(plate_03a, file.path(fdir, "fig03a_efa_morphospace_and_harmonics.png"), width = 14.0, height = 11.6)
  }

  # Plate 03B: fig03b_topological_ect_and_heteroblasty.png
  fn_03b <- function() {
    spec_df <- bas_spec_df; efa_df <- bas_efa_df
    spec_df$ect1 <- if ("ECT_PC1" %in% names(spec_df)) suppressWarnings(as.numeric(spec_df$ECT_PC1)) else spec_df$pc1_num
    spec_df$ect2 <- if ("ECT_PC2" %in% names(spec_df)) suppressWarnings(as.numeric(spec_df$ECT_PC2)) else spec_df$pc2_num
    ect_sub <- spec_df[is.finite(spec_df$ect1) & is.finite(spec_df$ect2), , drop = FALSE]
    ect_vexp <- suppressWarnings(as.numeric(if (!is.null(attr(specimen_df, "ect_basal_var_exp"))) attr(specimen_df, "ect_basal_var_exp") else attr(efa_df, "ect_basal_var_exp")))
    x_ect_lbl <- if (length(ect_vexp) >= 1L && is.finite(ect_vexp[1L])) sprintf("Basal Topological ECT PC1 (%.1f%%)", ect_vexp[1L]) else "Basal Topological ECT PC1"
    y_ect_lbl <- if (length(ect_vexp) >= 2L && is.finite(ect_vexp[2L])) sprintf("Basal Topological ECT PC2 (%.1f%%)", ect_vexp[2L]) else "Basal Topological ECT PC2"

    p03b_base <- ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.45) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.45)
    ad_ect <- add_adaptive_2d_layer_gg(p03b_base, ect_sub, "ect1", "ect2", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50, pad_frac = 0.12, overlay_types = TRUE)
    p03b_ord <- ad_ect$plot + theme_packera_pub(base_size = 11.4) +
      ggplot2::labs(
        title = "A. Topological Euler Characteristic Transform (ECT) Space",
        subtitle = if (isTRUE(ad_ect$is_high_n)) "32 \u00d7 360\u00b0 directional thresholds (density + 50% core contours + centroids)" else "32 \u00d7 360\u00b0 polar directional thresholds (hollow markers + 85% ellipses)",
        x = x_ect_lbl, y = y_ect_lbl
      ) + ggplot2::theme(legend.position = "none")

    # Panel B: Sole home of Native LeafMachine3 Radial ECT Medoids (ordered by ECT_PC1 median)
    lm3_man <- resolve_lm3_exemplar_manifest_r(fdir, zone = "basal")
    gallery_plots <- list(); man_names <- character(0)
    if (length(lm3_man) > 0L) {
      norm_key <- function(v) gsub("[[:space:]_]+", " ", tolower(gsub("\\.", "", trimws(as.character(v)))))
      ag_norm <- norm_key(active_groups)
      man_names <- names(lm3_man)[norm_key(names(lm3_man)) %in% ag_norm]
      if (length(man_names) == 0L) man_names <- names(lm3_man)
      if (nrow(ect_sub) > 0L && length(man_names) > 1L) {
        med_e1 <- tapply(ect_sub$ect1, norm_key(ect_sub$plot_group), stats::median, na.rm = TRUE)
        mk_n <- norm_key(man_names)
        ord_m <- order(ifelse(mk_n %in% names(med_e1), as.numeric(med_e1[mk_n]), 0.0))
        man_names <- man_names[ord_m]
      }
      for (m_tx in man_names) {
        grob_e <- read_png_raster_grob_safe(lm3_man[[m_tx]]$image_path)
        if (!is.null(grob_e)) {
          m_short <- abbreviate_icn_taxon(m_tx, abbreviate_genus = TRUE)
          t_expr <- if (exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("", m_short, "", bold_all = FALSE) else m_short
          gallery_plots[[length(gallery_plots) + 1L]] <- ggplot2::ggplot() +
            ggplot2::annotation_custom(grob_e, xmin = 0, xmax = 1, ymin = 0, ymax = 1) +
            ggplot2::coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
            ggplot2::theme_void() +
            ggplot2::labs(title = t_expr) +
            ggplot2::theme(plot.title = ggplot2::element_text(size = 7.3, hjust = 0.5, margin = ggplot2::margin(b = 1)), plot.margin = ggplot2::margin(2, 6, 2, 6))
        }
      }
    }
    p03b_gal <- if (length(gallery_plots) > 0L) {
      g_hdr <- ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = "B. Native LeafMachine3 Radial ECT Medoids (Ordered by ECT PC1)") +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11.8, hjust = 0, margin = ggplot2::margin(b = 2)))
      cb_ect <- .build_ect_colorbar_strip_03b()
      patchwork::wrap_plots(g_hdr, patchwork::wrap_plots(gallery_plots, ncol = min(5L, max(2L, ceiling(sqrt(length(gallery_plots)))))), cb_ect, ncol = 1L, heights = c(0.10, 1.0, 0.16))
    } else {
      spec_df$dis_num <- if ("dissection_index" %in% names(spec_df)) suppressWarnings(as.numeric(spec_df$dissection_index)) else (1.0 - suppressWarnings(as.numeric(spec_df$solidity)))
      d_sub <- spec_df[is.finite(spec_df$ect1) & is.finite(spec_df$dis_num), , drop = FALSE]
      ad_d <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), d_sub, "dis_num", "ect1", "plot_group", pal_map, shp_map, lbl_exprs, repel_centroids = FALSE)
      ad_d$plot + theme_packera_pub(base_size = 11.2) + ggplot2::theme(legend.position = "none") +
        ggplot2::labs(title = "B. Topological ECT PC1 vs. Foliar Dissection Index", x = "Perimeter Dissection Ratio", y = "Basal ECT PC1")
    }

    # Panel C: Clean 1D interval plot of ECT Lobe Complexity
    lobe_col <- if ("ect_lobe_complexity" %in% names(spec_df) && any(is.finite(suppressWarnings(as.numeric(spec_df$ect_lobe_complexity))))) "ect_lobe_complexity" else if ("dissection_index" %in% names(spec_df)) "dissection_index" else "solidity"
    p03b_lobe <- build_clean_1d_interval_gg(
      spec_df, val_col = lobe_col, group_col = "plot_group", pal_map = pal_map, shp_map = shp_map,
      title = "C. Foliar Lobe & Sinus Complexity", subtitle = "Median, IQR (thick bar) & 10th to 90th percentile interval",
      x_lbl = if (lobe_col == "ect_lobe_complexity") "Topological ECT Lobe Complexity" else "Lamina Dissection Index",
      sort_by_median = TRUE
    )

    # Panel D: Within-Rosette Foliar Shape Dispersion
    disp_col <- if ("within_rosette_efa_dispersion" %in% names(spec_df) && any(is.finite(suppressWarnings(as.numeric(spec_df$within_rosette_efa_dispersion))))) {
      "within_rosette_efa_dispersion"
    } else if ("foliar_variance" %in% names(spec_df) && any(is.finite(suppressWarnings(as.numeric(spec_df$foliar_variance))))) {
      "foliar_variance"
    } else if ("basal_vs_cauline_solidity_delta" %in% names(spec_df)) "basal_vs_cauline_solidity_delta" else ""
    p03b_disp <- if (nzchar(disp_col)) {
      build_clean_1d_interval_gg(
        spec_df, val_col = disp_col, group_col = "plot_group", pal_map = pal_map, shp_map = shp_map,
        title = "D. Within-Rosette Foliar Shape Dispersion", subtitle = "Intraplant morphological spread (basal-to-cauline norms on fig03c)",
        x_lbl = if (disp_col == "within_rosette_efa_dispersion") "Within-Rosette EFA Dispersion" else humanize_trait_or_axis_label_r(disp_col),
        sort_by_median = TRUE
      )
    } else {
      empty_packera_panel_gg("D. Within-Rosette Dispersion", "Single-leaf rosette cohort\n(dispersion N/A)")
    }

    leg_03b <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
      build_shared_taxon_legend_gg(active_groups, pal_map, shp_map = shp_map, counts_map = cnt_map, title = "Taxon / Group (Shared: Panels A, C & D)", direction = "horizontal")
    } else NULL
    ord_key_03b <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(ect_sub, is_high_n = ad_ect$is_high_n) else NULL
    mid_leg_03b <- if (!is.null(leg_03b) && !is.null(ord_key_03b)) (leg_03b / ord_key_03b) + patchwork::plot_layout(heights = c(1.0, 0.30)) else leg_03b
    leg_h_03b <- 0.26 + 0.055 * ceiling(length(active_groups) / 4.0)
    dyn_h_03b <- max(12.8, 8.0 + 0.32 * length(active_groups))
    plate_03b <- if (!is.null(mid_leg_03b)) {
      ((p03b_ord | p03b_gal) / mid_leg_03b / (p03b_lobe | p03b_disp)) + patchwork::plot_layout(heights = c(1.04, leg_h_03b, 1.0)) +
        patchwork::plot_annotation(title = "Step 03: Topological Euler Characteristic Transform (ECT) & Within-Rosette Variation",
                                   theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
    } else {
      ((p03b_ord | p03b_gal) / (p03b_lobe | p03b_disp)) +
        patchwork::plot_annotation(title = "Step 03: Topological Euler Characteristic Transform (ECT) & Within-Rosette Variation",
                                   theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
    }
    save_packera_png_300(plate_03b, file.path(fdir, "fig03b_topological_ect_and_heteroblasty.png"), width = 14.2, height = dyn_h_03b)
  }

  fn_03c <- function() {
    if (exists("render_step03c_ontogeny_norms_png", mode = "function")) {
      render_step03c_ontogeny_norms_png(efa_df = efa_df, specimen_df = spec_df, figures_dir = fdir)
    } else ""
  }

  skip_03 <- if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(env_plantmatics_or_packera("PLANTMATICS_SKIP_FIGURES", "PACKERA_SKIP_FIGURES")), "1")
  nw_03 <- if (sink.number() == 0L && !skip_03 && exists("packera_mclapply", mode = "function") && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(3L, 3L) else 1L
  paths_03 <- if (nw_03 >= 2L) packera_mclapply(list(fn_03a, fn_03b, fn_03c), function(fn) fn(), mc.cores = min(3L, nw_03)) else list(fn_03a(), fn_03b(), fn_03c())
  invisible(as.character(unlist(paths_03, use.names = FALSE)))
}
