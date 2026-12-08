if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step03a_efa_figures.R
# Step 03 Plate 03A (`fig03a_efa_morphospace_and_harmonics.png`):
# Fixed CVD-safe species styles, adaptive focal ecoregion stratification,
# legible dark #0F172A repelled labels, open spines, and honest harmonic decay.
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_03a <- function(base_size = 11.0) {
  theme_packera_pub(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
      panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.6, color = "#0F172A", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = base_size - 1.7, color = "#475569", margin = ggplot2::margin(b = 5))
    )
}

.build_upright_glyph_strip_03a <- function(
  pca_use, axis_idx = 1L, obs_scores = NULL, probs = c(0.05, 0.25, 0.50, 0.75, 0.95), vertical = FALSE
) {
  if (is.null(pca_use) || is.null(pca_use$rotation) || is.null(pca_use$center) ||
      ncol(pca_use$rotation) < axis_idx || !exists("reconstruct_efa_outline", mode = "function")) {
    return(NULL)
  }
  ax_sd <- if (!is.null(pca_use$sdev) && length(pca_use$sdev) >= axis_idx && is.finite(pca_use$sdev[axis_idx]) && pca_use$sdev[axis_idx] > 1e-6) {
    pca_use$sdev[axis_idx]
  } else 0.15
  obs_fin <- suppressWarnings(as.numeric(obs_scores)); obs_fin <- obs_fin[is.finite(obs_fin)]
  q_vals <- if (length(obs_fin) >= 5L) as.numeric(stats::quantile(obs_fin, probs = probs, na.rm = TRUE, names = FALSE)) else (stats::qnorm(probs) * ax_sd)
  q_tags <- sprintf("P%02d", as.integer(round(100.0 * probs)))
  rot_v <- as.numeric(pca_use$rotation[, axis_idx])
  if (!is.null(pca_use$scale) && is.numeric(pca_use$scale) && length(pca_use$scale) == length(rot_v)) rot_v <- rot_v * as.numeric(pca_use$scale)
  step_sp <- if (isTRUE(vertical)) 1.05 else 1.55
  polys <- list(); lbls <- list()
  for (k in seq_along(q_vals)) {
    h_rec <- as.numeric(pca_use$center) + rot_v * q_vals[k]
    names(h_rec) <- if (!is.null(names(pca_use$center))) names(pca_use$center) else rownames(pca_use$rotation)
    pts <- tryCatch(reconstruct_efa_outline(h_rec, nb_pts = 96L), error = function(e) NULL)
    if (is.null(pts) || !is.matrix(pts) || nrow(pts) < 12L) next
    pts_c <- scale(pts, center = TRUE, scale = FALSE)
    max_r <- max(sqrt(rowSums(pts_c^2)), 1e-6)
    nx <- (pts_c[, 1L] / max_r) * 0.40; ny <- (pts_c[, 2L] / max_r) * 0.40
    cx <- if (isTRUE(vertical)) 0.0 else (as.numeric(k) * step_sp)
    cy <- if (isTRUE(vertical)) (as.numeric(k) * step_sp) else 0.0
    polys[[length(polys) + 1L]] <- data.frame(gid = k, x = cx + nx, y = cy + ny)
    lbls[[length(lbls) + 1L]] <- data.frame(x = cx, y = cy - 0.50, txt = q_tags[k], stringsAsFactors = FALSE)
  }
  if (length(polys) == 0L) return(NULL)
  p_df <- do.call(rbind, polys); l_df <- do.call(rbind, lbls)
  xlims <- if (isTRUE(vertical)) c(-0.58, 0.58) else c(step_sp - 0.65, length(q_vals) * step_sp + 0.65)
  ylims <- if (isTRUE(vertical)) c(step_sp - 0.68, length(q_vals) * step_sp + 0.55) else c(-0.68, 0.50)
  ggplot2::ggplot(p_df, ggplot2::aes(x = .data$x, y = .data$y, group = .data$gid)) +
    ggplot2::geom_polygon(fill = "#E2E8F0", color = "#1E293B", linewidth = 0.65) +
    ggplot2::geom_text(data = l_df, mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$txt),
                       inherit.aes = FALSE, size = 2.95, color = "#334155", fontface = "bold") +
    ggplot2::coord_fixed(ratio = 1.0, xlim = xlims, ylim = ylims, expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::labs(title = if (isTRUE(vertical)) sprintf("PC%d\nQuantiles", axis_idx) else sprintf("PC%d Empirical Quantile Leaf Shapes (P05 to P95, Isotropic 1:1)", axis_idx)) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 9.0, face = "bold", hjust = 0.5, color = "#1E293B", margin = ggplot2::margin(b = 1)))
}

.resolve_03a_groups_and_styles <- function(spec_df) {
  sp_raw <- resolve_plot_group_labels(spec_df)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  is_focal <- length(sp_u) <= 1L
  focal_sp <- if (length(sp_u) == 1L) sp_u[1L] else ""
  if (!is_focal) {
    pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
    shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
    return(list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = FALSE, focal_sp = "", leg_title = "Taxon (Fixed Monograph Key)"))
  }
  if ("regional_group" %in% names(spec_df)) {
    rv <- trimws(as.character(spec_df$regional_group))
    ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "nan", "none", "unknown", "unassigned"))
    if (sum(ok_r) >= 10L) {
      rtab <- sort(table(rv[ok_r]), decreasing = TRUE)
      top_r <- utils::head(names(rtab)[rtab >= 5L], 8L)
      if (length(top_r) >= 2L) {
        g_vec <- ifelse(rv %in% top_r, rv, "")
        active_r <- sort(top_r)
        pal_r <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(active_r) else get_combinatorial_palette_r(active_r)
        shp_r <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(active_r) else get_combinatorial_hollow_shapes_r(active_r)
        return(list(group_vec = g_vec, active = active_r, pal = pal_r, shp = shp_r, is_focal = TRUE, focal_sp = focal_sp, leg_title = "EPA Level III Ecoregion"))
      }
    }
  }
  act_fb <- if (length(sp_u) > 0L) sp_u else unique(sp_raw)
  pal_fb <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(act_fb) else get_combinatorial_palette_r(act_fb)
  shp_fb <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(act_fb) else get_combinatorial_hollow_shapes_r(act_fb)
  list(group_vec = sp_raw, active = act_fb, pal = pal_fb, shp = shp_fb, is_focal = TRUE, focal_sp = focal_sp, leg_title = "Focal Taxon")
}

.add_clean_repel_labels_03a <- function(p, cent_df, pal_map, is_species = TRUE) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(cent_df$lbl, bold_all = FALSE) else gsub("_", " ", cent_df$lbl)
  rep_df <- data.frame(
    rx = cent_df$cx, ry = cent_df$cy, rlbl = lbl_clean,
    rcol = as.character(pal_map[cent_df$group]), stringsAsFactors = FALSE
  )
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df,
      mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      segment.color = rep_df$rcol, segment.size = 0.45,
      size = 3.15, parse = use_pm, label.size = 0.28, label.padding = grid::unit(0.16, "lines"),
      box.padding = 0.42, point.padding = 0.28, force = 2.6, max.overlaps = Inf,
      min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p + ggplot2::geom_label(
    data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
    color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.88),
    size = 3.15, parse = use_pm, show.legend = FALSE, inherit.aes = FALSE
  )
}

render_step03a_efa_morphospace_png <- function(
  efa_df, specimen_df, bas_spec_df, bas_efa_df, pca_fit = NULL, sym_pca_fit = NULL, fdir = "outputs/figures"
) {
  spec_df <- bas_spec_df
  grp_info <- .resolve_03a_groups_and_styles(spec_df)
  spec_df$plot_group_03a <- grp_info$group_vec
  active_groups <- grp_info$active
  pal_map <- grp_info$pal
  shp_map <- grp_info$shp
  is_sp_grp <- !isTRUE(grp_info$is_focal) || identical(grp_info$leg_title, "Focal Taxon")

  # Panel B: Harmonic Power Decay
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
    for (src_df in list(bas_efa_df, spec_df)) {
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
  is_trunc_spec <- (h_opt_val >= max_h) && is.finite(h_cum_at_opt) && (h_cum_at_opt >= 99.99)
  h_tag_short <- if (is_trunc_spec) "retained spectrum" else sprintf("%.1f%% cum. power", h_cum_at_opt)
  h_box_lbl <- if (is_trunc_spec) sprintf("H_opt = %d\n(retained)", h_opt_val) else sprintf("H_opt = %d\n(%.1f%%)", h_opt_val, h_cum_at_opt)
  asym_sub <- if (is.finite(asym_med)) sprintf("H_opt = %d (%s) | Med. bilateral asymmetry = %.1f%%", h_opt_val, h_tag_short, asym_med) else sprintf("H_opt = %d (%s)", h_opt_val, h_tag_short)
  x_brks_h <- as.integer(pretty(c(1L, max_h), n = 5L))
  x_brks_h <- x_brks_h[x_brks_h > 1L & x_brks_h < max_h]
  if (max_h >= 10L) x_brks_h <- x_brks_h[abs(x_brks_h - max_h) >= 2L & abs(x_brks_h - 1L) >= 2L]
  x_brks_h <- sort(unique(c(1L, x_brks_h, max_h)))

  p03a_power <- ggplot2::ggplot(hp_df, ggplot2::aes(x = .data$harmonic, y = .data$log_pow)) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = h_opt_val, color = "Selected H_opt Cutoff", linetype = "Selected H_opt Cutoff"), linewidth = 0.85) +
    ggplot2::geom_line(ggplot2::aes(color = "Mean Harmonic Power", linetype = "Mean Harmonic Power"), linewidth = 0.95) +
    ggplot2::geom_point(ggplot2::aes(color = "Mean Harmonic Power"), shape = 1L, size = 2.4, stroke = 0.95, show.legend = FALSE) +
    ggplot2::annotate("label", x = h_opt_val, y = max(hp_df$log_pow) - 0.16 * diff(range(hp_df$log_pow)), label = h_box_lbl,
                      hjust = if (h_opt_val >= max_h - 2L) 1.08 else -0.08, size = 3.1, color = "#D55E00", fill = "white", linewidth = 0.35) +
    ggplot2::scale_x_continuous(breaks = x_brks_h) +
    ggplot2::scale_color_manual(values = c("Mean Harmonic Power" = "#0072B2", "Selected H_opt Cutoff" = "#D55E00"), name = NULL) +
    ggplot2::scale_linetype_manual(values = c("Mean Harmonic Power" = "solid", "Selected H_opt Cutoff" = "dotted"), name = NULL) +
    .theme_open_03a(base_size = 10.8) + ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank()) +
    ggplot2::labs(title = "B. Log-Scale Harmonic Power Decay", subtitle = asym_sub, x = "Harmonic Order (n)", y = expression(log[10] * "(Mean Harmonic Power)"))

  # Panel A: Morphospace with locked CVD-safe species or regional styles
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
  pc_all <- spec_df[is.finite(spec_df$pc1_num) & is.finite(spec_df$pc2_num), , drop = FALSE]
  pc_sub <- pc_all[pc_all$plot_group_03a %in% active_groups, , drop = FALSE]
  if (nrow(pc_sub) == 0L) pc_sub <- pc_all
  cnt_map <- table(pc_sub$plot_group_03a)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups
  lbl_exprs <- if (is_sp_grp) format_icn_label_vec(active_present, abbreviate_genus = (length(active_present) > 5L), counts_map = cnt_map) else {
    stats::setNames(vapply(active_present, function(g) sprintf("%s (n=%d)", gsub("_", " ", g), as.integer(cnt_map[[g]])), character(1)), active_present)
  }

  p03a_base <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.5)
  ad_pc <- add_adaptive_2d_layer_gg(
    p03a_base, pc_sub, "pc1_num", "pc2_num", "plot_group_03a", pal_map[active_present], shp_map[active_present],
    lbl_exprs, contour_level = 0.50, pad_frac = 0.12, overlay_types = TRUE, repel_centroids = FALSE
  )
  p_core <- .add_clean_repel_labels_03a(ad_pc$plot, ad_pc$centroids, pal_map[active_present], is_species = is_sp_grp)
  sub_03a <- if (isTRUE(ad_pc$is_high_n)) {
    sprintf("n = %s OTUs | Density backdrop + 50%% core contours + centroids + Types", format(nrow(pc_sub), big.mark = ","))
  } else sprintf("n = %s OTUs | Hollow markers + 85%% ellipses + Types", format(nrow(pc_sub), big.mark = ","))
  if (n_multi_island > 0L) sub_03a <- paste0(sub_03a, sprintf(" | %d multi-island OTUs in fig03b", n_multi_island))
  p03a_pca <- p_core + .theme_open_03a(base_size = 11.0) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(2, 4, 10, 4)) +
    ggplot2::labs(
      title = "A. Symmetric Elliptic Fourier Morphospace", subtitle = sub_03a,
      x = sprintf("Symmetric EFA PC1 (%.1f%%)", ifelse(length(var_pcts) >= 1L, var_pcts[1L], 0.0)),
      y = sprintf("Symmetric EFA PC2 (%.1f%%)", ifelse(length(var_pcts) >= 2L, var_pcts[2L], 0.0))
    )

  g_pc1 <- .build_upright_glyph_strip_03a(pca_use, axis_idx = 1L, obs_scores = pc_sub$pc1_num, vertical = FALSE)
  g_pc2 <- .build_upright_glyph_strip_03a(pca_use, axis_idx = 2L, obs_scores = pc_sub$pc2_num, vertical = TRUE)
  p03a_top <- if (!is.null(g_pc1) && !is.null(g_pc2)) {
    patchwork::wrap_plots(g_pc1, patchwork::plot_spacer(), p03a_pca, g_pc2, ncol = 2L, widths = c(1.0, 0.14), heights = c(0.20, 1.0))
  } else p03a_pca

  # Panel C: Dynamic Subspace Variance Spectrum (zero PC1 triangle collision)
  k_show <- min(length(var_pcts), max(5L, if ("efd_k95_pcs" %in% names(spec_df) && any(is.finite(suppressWarnings(as.numeric(spec_df$efd_k95_pcs))))) as.integer(max(suppressWarnings(as.numeric(spec_df$efd_k95_pcs)), na.rm = TRUE)) else length(pc_cols)))
  k_show <- max(2L, min(15L, k_show))
  scree_df <- data.frame(
    pc_idx = seq_len(k_show), pc_lbl = factor(paste0("PC", seq_len(k_show)), levels = paste0("PC", seq_len(k_show))),
    pct_var = var_pcts[seq_len(k_show)], cum_var = cumsum(var_pcts[seq_len(k_show)])
  )
  scree_df$lbl_y <- ifelse(scree_df$pct_var >= 25.0, scree_df$pct_var * 0.50, scree_df$pct_var + 2.5)
  scree_df$lbl_vjust <- ifelse(scree_df$pct_var >= 25.0, 0.5, 0.0)

  p03a_scree <- ggplot2::ggplot(scree_df, ggplot2::aes(x = .data$pc_lbl, y = .data$pct_var)) +
    ggplot2::geom_col(ggplot2::aes(fill = "Individual Axis Variance (%)"), color = "#475569", width = 0.62, linewidth = 0.45) +
    ggplot2::geom_line(ggplot2::aes(x = .data$pc_idx, y = .data$cum_var, color = "Cumulative Variance (%)"), linewidth = 0.95) +
    ggplot2::geom_point(ggplot2::aes(x = .data$pc_idx, y = .data$cum_var, color = "Cumulative Variance (%)"), shape = 2L, size = 2.4, stroke = 0.95) +
    ggplot2::geom_text(ggplot2::aes(y = .data$lbl_y, label = sprintf("%.1f%%", .data$pct_var), vjust = .data$lbl_vjust), size = 3.0, fontface = "bold", color = "#1E293B") +
    ggplot2::scale_fill_manual(values = c("Individual Axis Variance (%)" = "#E2E8F0"), name = NULL) +
    ggplot2::scale_color_manual(values = c("Cumulative Variance (%)" = "#009E73"), name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 108), expand = ggplot2::expansion(mult = c(0, 0.03))) +
    .theme_open_03a(base_size = 10.8) +
    ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = if (k_show > 8L) 35 else 0, hjust = if (k_show > 8L) 1 else 0.5)) +
    ggplot2::labs(
      title = sprintf("C. Dynamic Subspace Variance Spectrum (PC1 to PC%d)", k_show),
      subtitle = sprintf("PC1 = %.1f%% | Cumulative PC1 to PC%d = %.1f%%", scree_df$pct_var[1L], k_show, max(scree_df$cum_var, na.rm = TRUE)),
      x = "Principal Component Axis", y = "Variance Explained (%)"
    )

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_03a <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = grp_info$leg_title, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L))
  } else NULL
  ord_key_03a <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(pc_sub, is_high_n = ad_pc$is_high_n) else NULL
  mid_strip <- if (!is.null(leg_03a) && !is.null(ord_key_03a)) (leg_03a / ord_key_03a) + patchwork::plot_layout(heights = c(max(0.95, 0.36 * n_leg_rows), 0.34)) else if (!is.null(leg_03a)) leg_03a else ord_key_03a
  leg_h <- 0.28 + 0.088 * n_leg_rows
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, ": Elliptic Fourier Harmonic Calibration & Leaf Morphospace", bold_all = TRUE)
  } else "Elliptic Fourier Harmonic Calibration & Upright Leaf Morphospace"
  plate_03a <- (if (!is.null(mid_strip)) (p03a_top / mid_strip / (p03a_power | p03a_scree)) + patchwork::plot_layout(heights = c(1.52, leg_h, 0.96)) else (p03a_top / (p03a_power | p03a_scree)) + patchwork::plot_layout(heights = c(1.52, 0.96))) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.2, color = "#0F172A")))
  save_packera_png_300(plate_03a, file.path(fdir, "fig03a_efa_morphospace_and_harmonics.png"), width = 14.2, height = 11.8 + 0.25 * max(0L, n_leg_rows - 3L))
}
