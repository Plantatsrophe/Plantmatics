if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07_diagnosability_single_fig.R
# Single-Lineage (Uniform_Single_Species, G = 1) 5-Panel ((A | B | C) / (D | E))
# 300-DPI PNG Stage 6 Cohesion & Species Profile Plate:
#   Panel A: Projected EPSG:5070 Geographic Range & Type Localities
#   Panel B: Intraspecific Morphospace Cohesion (adaptive high-N density + % PC var)
#   Panel C: Characteristic Ecological & Edaphic Envelope (adaptive high-N density)
#   Panel D: Core Herbarium Diagnostic Trait Dispersion (unclamped IQR/|Med| %)
#   Panel E: Adaptive Genomic & Cytological Support across Tiers 1 to 4
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.select_single_lineage_eco_axes <- function(df) {
  n_tot <- nrow(df)
  if (n_tot < 4L) return(character(0))
  ed_ok <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, n_tot)
  ed_pat <- "soil|bedrock|lithic|wetland|ilr_|topo_|elev|ultramafic|carbonate"

  has_fin <- function(cl) {
    if (!(cl %in% names(df))) return(0L)
    v <- suppressWarnings(as.numeric(df[[cl]]))
    m <- if (grepl(ed_pat, cl, ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    vv <- v[m & is.finite(v)]
    if (length(vv) < 5L) 0L else length(vv)
  }

  if (has_fin("soil_ca_mg_molar_ratio") >= 8L && has_fin("soil_ultramafic_ni_cr_index") >= 8L) {
    ca_mg <- suppressWarnings(as.numeric(df$soil_ca_mg_molar_ratio[ed_ok]))
    ni_cr <- suppressWarnings(as.numeric(df$soil_ultramafic_ni_cr_index[ed_ok]))
    ok_u <- is.finite(ca_mg) & is.finite(ni_cr)
    if (sum(ok_u) >= 8L && stats::median(ca_mg[ok_u]) <= 1.0 && stats::median(ni_cr[ok_u]) >= 3.7 &&
        stats::sd(ca_mg[ok_u]) > 1e-6 && stats::sd(ni_cr[ok_u]) > 1e-6) {
      return(c("soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index"))
    }
  }

  cands <- intersect(c("fine_soil_ph", "lithic_outcrop_index", "fine_soil_sand", "bio5_max_temp_warmest_month", "bio12_precip_annual", "bio5_max_temp_warmest", "maritime_continentality_idx", "elevation_m", "fine_soil_clay", "wetland_seepage_index"), names(df))
  valid_c <- character(0)
  for (cl in cands) {
    v <- suppressWarnings(as.numeric(df[[cl]]))
    m <- if (grepl(ed_pat, cl, ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    vv <- v[m & is.finite(v)]
    if (length(vv) >= 6L && stats::sd(vv) > 1e-6) valid_c <- c(valid_c, cl)
  }
  if (length(valid_c) < 2L) return(valid_c)

  ax1 <- valid_c[1L]; v1 <- suppressWarnings(as.numeric(df[[ax1]]))
  for (cl in valid_c[-1L]) {
    v2 <- suppressWarnings(as.numeric(df[[cl]])); ok <- is.finite(v1) & is.finite(v2)
    if (sum(ok) < 6L) next
    r_val <- suppressWarnings(stats::cor(v1[ok], v2[ok], method = "spearman"))
    if (!is.finite(r_val) || abs(r_val) <= 0.75) return(c(ax1, cl))
  }
  valid_c[1:2]
}

.axis_lbl_with_var_s06 <- function(df, col_nm) {
  if (grepl("^PC[0-9]+$", col_nm)) {
    pc_cols <- grep("^PC[0-9]+$", names(df), value = TRUE)
    vv <- vapply(pc_cols, function(cc) stats::var(suppressWarnings(as.numeric(df[[cc]])), na.rm = TRUE), numeric(1))
    if (sum(vv, na.rm = TRUE) > 1e-12 && (col_nm %in% names(vv)) && is.finite(vv[[col_nm]])) {
      return(sprintf("Morphometric %s (%.1f%%)", col_nm, 100.0 * vv[[col_nm]] / sum(vv, na.rm = TRUE)))
    }
  }
  .pretty_s06_axis_label(col_nm)
}

render_single_lineage_cohesion_png <- function(df, focal_taxon, out_png, src_dir = "") {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function")) return(invisible(NULL))
  n_tot <- nrow(df)
  if (n_tot < 3L) return(invisible(NULL))

  tier_v <- if ("determiner_tier" %in% names(df)) trimws(as.character(df$determiner_tier)) else rep("Tier_2_Silver", n_tot)
  is_type_v <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, n_tot)
  n_types <- sum(is_type_v, na.rm = TRUE)
  auth_grp <- ifelse(is_type_v, "Type Control", ifelse(tier_v == "Tier_1_Gold", "Tier 1 Gold", ifelse(tier_v == "Tier_2_Silver", "Tier 2 Silver", "Tier 3 Bronze")))
  auth_lvls <- intersect(c("Type Control", "Tier 1 Gold", "Tier 2 Silver", "Tier 3 Bronze"), unique(auth_grp))
  auth_pal <- c("Type Control" = "#332288", "Tier 1 Gold" = "#0072B2", "Tier 2 Silver" = "#009E73", "Tier 3 Bronze" = "#64748B")[auth_lvls]
  auth_shp <- c("Type Control" = 5L, "Tier 1 Gold" = 0L, "Tier 2 Silver" = 2L, "Tier 3 Bronze" = 1L)[auth_lvls]
  open_th <- if (exists(".open_theme_s06", mode = "function")) .open_theme_s06(10.4) else theme_plantmatics_pub(base_size = 10.4)

  p_map <- if (exists(".build_stage06_map_panel_gg", mode = "function")) {
    .build_stage06_map_panel_gg(df, auth_grp, auth_lvls, auth_pal, auth_shp, title_txt = "A. Geographic Range & Type Localities")
  } else empty_packera_panel_gg("A. Geographic Range & Type Localities", "Map helper unavailable.", base_size = 10.4, text_size = 3.4)

  # Panel B: Intraspecific Morphospace Cohesion
  p1 <- NULL
  m_pairs <- list(c("PC1", "PC2"), c("ECT_PC1", "PC1"), c("blade_length_mm", "blade_width_mm"), c("aspect_ratio", "dissection_index"))
  for (mp in m_pairs) {
    if (!all(mp %in% names(df))) next
    xv <- suppressWarnings(as.numeric(df[[mp[1L]]])); yv <- suppressWarnings(as.numeric(df[[mp[2L]]]))
    ok_a <- is.finite(xv) & is.finite(yv)
    if (sum(ok_a) >= 4L && stats::sd(xv[ok_a]) > 1e-6 && stats::sd(yv[ok_a]) > 1e-6) {
      df_a <- df[ok_a, , drop = FALSE]; df_a$mx <- xv[ok_a]; df_a$my <- yv[ok_a]; df_a$auth <- factor(auth_grp[ok_a], levels = auth_lvls)
      is_hi <- nrow(df_a) > 400L
      pts_a <- if (is_hi && nrow(df_a) > 700L) df_a[unique(c(which(df_a$auth == "Type Control"), round(seq(1L, nrow(df_a), length.out = 650L)))), , drop = FALSE] else df_a
      p1 <- ggplot2::ggplot(df_a, ggplot2::aes(x = .data$mx, y = .data$my))
      if (is_hi) p1 <- p1 + ggplot2::stat_density_2d(color = "#CBD5E1", linewidth = 0.32, bins = 7L, alpha = 0.72)
      p1 <- p1 +
        ggplot2::geom_point(data = pts_a, ggplot2::aes(color = .data$auth, shape = .data$auth), size = if (is_hi) 1.6 else 2.2, stroke = if (is_hi) 0.62 else 0.85, alpha = if (is_hi) 0.42 else 0.88) +
        ggplot2::scale_color_manual(values = auth_pal, name = "Voucher Authority") +
        ggplot2::scale_shape_manual(values = auth_shp, name = "Voucher Authority") +
        ggplot2::labs(title = "B. Intraspecific Morphospace Cohesion", subtitle = sprintf("G = 1 (n = %d OTUs, %d %s) | Dashed = 75%% contour", n_tot, n_types, ifelse(n_types == 1L, "type", "types")), x = .axis_lbl_with_var_s06(df, mp[1L]), y = .axis_lbl_with_var_s06(df, mp[2L])) +
        open_th
      if (nrow(df_a) >= 8L) p1 <- p1 + ggplot2::stat_ellipse(color = "#0072B2", level = 0.75, linewidth = 0.85, linetype = "dashed")
      if (exists("add_nomenclatural_type_layer_gg", mode = "function")) p1 <- add_nomenclatural_type_layer_gg(p1, df_a, "mx", "my")
      break
    }
  }
  if (is.null(p1)) p1 <- empty_packera_panel_gg("B. Intraspecific Morphospace Cohesion", sprintf("Uniform Single Species (G = 1; n = %d OTUs)\nInsufficient bivariate morphometric coverage.", n_tot), base_size = 10.4, text_size = 3.4)

  # Panel C: Characteristic Ecological & Edaphic Envelope
  p2 <- NULL; eco_ax <- .select_single_lineage_eco_axes(df)
  if (length(eco_ax) >= 2L) {
    ed_ok <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, n_tot)
    ed_pat <- "soil|bedrock|lithic|wetland|ilr_|topo_|elev|ultramafic|carbonate"
    m1 <- if (grepl(ed_pat, eco_ax[1L], ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    m2 <- if (grepl(ed_pat, eco_ax[2L], ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    xv <- suppressWarnings(as.numeric(df[[eco_ax[1L]]])); yv <- suppressWarnings(as.numeric(df[[eco_ax[2L]]]))
    ok_b <- m1 & m2 & is.finite(xv) & is.finite(yv)
    if (sum(ok_b) >= 5L) {
      df_b <- df[ok_b, , drop = FALSE]; df_b$ex <- xv[ok_b]; df_b$ey <- yv[ok_b]; df_b$auth <- factor(auth_grp[ok_b], levels = auth_lvls)
      is_hi_b <- nrow(df_b) > 400L
      pts_b <- if (is_hi_b && nrow(df_b) > 700L) df_b[unique(c(which(df_b$auth == "Type Control"), round(seq(1L, nrow(df_b), length.out = 650L)))), , drop = FALSE] else df_b
      mx <- stats::median(df_b$ex); my <- stats::median(df_b$ey)
      sub_b <- sprintf("X (n = %d): %s (med = %.2f)\nY: %s (med = %.2f)", nrow(df_b), .pretty_s06_axis_label(eco_ax[1L]), mx, .pretty_s06_axis_label(eco_ax[2L]), my)
      p2 <- ggplot2::ggplot(df_b, ggplot2::aes(x = .data$ex, y = .data$ey))
      if (is_hi_b) p2 <- p2 + ggplot2::stat_density_2d(color = "#CBD5E1", linewidth = 0.32, bins = 7L, alpha = 0.72)
      p2 <- p2 +
        ggplot2::geom_vline(xintercept = mx, linetype = "dotted", color = "#777777", linewidth = 0.5) +
        ggplot2::geom_hline(yintercept = my, linetype = "dotted", color = "#777777", linewidth = 0.5) +
        ggplot2::geom_point(data = pts_b, ggplot2::aes(color = .data$auth, shape = .data$auth), size = if (is_hi_b) 1.6 else 2.25, stroke = if (is_hi_b) 0.62 else 0.88, alpha = if (is_hi_b) 0.42 else 0.88) +
        ggplot2::scale_color_manual(values = auth_pal, guide = "none") + ggplot2::scale_shape_manual(values = auth_shp, guide = "none") +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.08)) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.08)) +
        ggplot2::labs(title = "C. Ecological & Edaphic Niche Envelope", subtitle = sub_b, x = .pretty_s06_axis_label(eco_ax[1L]), y = .pretty_s06_axis_label(eco_ax[2L])) +
        open_th
      if (exists("add_nomenclatural_type_layer_gg", mode = "function")) p2 <- add_nomenclatural_type_layer_gg(p2, df_b, "ex", "ey", show_uncertain_coord = FALSE)
    }
  }
  if (is.null(p2)) p2 <- empty_packera_panel_gg("C. Ecological & Edaphic Niche Envelope", "Insufficient finite georeferenced ecological coverage\nfor bivariate niche envelope panel.", base_size = 10.4, text_size = 3.4)

  # Panel D: Within-Species Robust Dispersion (unclamped IQR / |Median| %) + Physical Median [Q25 to Q75]
  p3 <- NULL
  trait_pool <- intersect(c("blade_length_mm", "blade_width_mm", "aspect_ratio", "dissection_index", "petiole_to_blade_ratio", "margin_serration_index", "basal_cordate_index", "terminal_lobe_area_frac", "involucre_height_mm", "petiole_length_mm"), names(df))
  t_rows <- list()
  for (tr in trait_pool) {
    vv <- suppressWarnings(as.numeric(df[[tr]])); vv <- vv[is.finite(vv)]
    if (length(vv) < 4L || stats::sd(vv) <= 1e-6) next
    qs <- as.numeric(stats::quantile(vv, c(0.10, 0.25, 0.50, 0.75, 0.90), na.rm = TRUE))
    rcvd <- 100.0 * (qs[4L] - qs[2L]) / max(abs(qs[3L]), stats::sd(vv), 1e-4)
    fmt_v <- function(x) if (abs(x) >= 10) sprintf("%.1f", x) else if (abs(x) >= 0.1) sprintf("%.2f", x) else sprintf("%.3f", x)
    lbl_val <- sprintf("Med %s [%s to %s]", fmt_v(qs[3L]), fmt_v(qs[2L]), fmt_v(qs[4L]))
    t_rows[[length(t_rows) + 1L]] <- data.frame(trait = .pretty_s06_axis_label(tr), rcv = rcvd, lbl = lbl_val, stringsAsFactors = FALSE)
    if (length(t_rows) >= 6L) break
  }
  if (length(t_rows) >= 1L) {
    df_c <- do.call(rbind, t_rows); df_c$trait <- factor(df_c$trait, levels = rev(df_c$trait))
    xmax_c <- max(60.0, max(df_c$rcv) * 1.72)
    p3 <- ggplot2::ggplot(df_c, ggplot2::aes(y = .data$trait)) +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$rcv, yend = .data$trait), color = "#0072B2", linewidth = 2.6, alpha = 0.45, lineend = "round") +
      ggplot2::geom_point(ggplot2::aes(x = .data$rcv), shape = 21L, fill = "white", size = 2.8, stroke = 1.15, color = "#0072B2") +
      ggplot2::geom_text(ggplot2::aes(x = .data$rcv + 0.028 * xmax_c, label = .data$lbl), hjust = 0, size = 2.9, color = "#1E293B") +
      ggplot2::scale_x_continuous(limits = c(0, xmax_c), breaks = pretty(c(0, max(df_c$rcv) * 1.05)), expand = c(0, 0)) +
      ggplot2::labs(title = "D. Core Herbarium Trait Dispersion", subtitle = "Relative spread (100 \u00d7 IQR / |Med|); text = Median [Q25 to Q75]", x = "Relative Interquartile Dispersion (%)", y = NULL) +
      open_th
  } else p3 <- empty_packera_panel_gg("D. Core Herbarium Trait Dispersion", "Insufficient herbarium trait measurements\nfor diagnostic profile panel.", base_size = 10.4, text_size = 3.4)

  p4 <- .build_panel_d_genomic_cytology(df, rep(focal_taxon, n_tot), c(focal_taxon), c("#0072B2"), focal_taxon, src_dir = src_dir, panel_pfx = "E.")
  main_ttl <- if (exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("Intraspecific Cohesion & Species Profile: ", focal_taxon, " (G = 1)", bold_all = TRUE) else sprintf("Intraspecific Cohesion & Species Profile: %s (G = 1)", focal_taxon)
  comb <- if (requireNamespace("patchwork", quietly = TRUE)) {
    top_r <- (p_map | p1 | p2) + patchwork::plot_layout(widths = c(1.06, 1.0, 1.0))
    bot_r <- (p3 | p4) + patchwork::plot_layout(widths = c(1.08, 1.0))
    (top_r / bot_r) + patchwork::plot_layout(heights = c(1.06, 0.96), guides = "collect") +
      patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4, color = "#0F172A"))) &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 9.4, margin = ggplot2::margin(r = 8)))
  } else p1
  save_packera_png_300(comb, out_png, width = 16.0, height = 10.6, dpi = 300L)
}
