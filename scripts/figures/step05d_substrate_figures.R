if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step05d_substrate_figures.R
# Step 05 Plate 05D (`fig05d_geochemistry_lithology_and_substrate_niche.png`):
#   1. Panel A: Soil Geochemistry Space (log10 Ca:Mg molar ratio vs. Ultramafic
#      Ni/Cr index, fallback pH vs. Carbonate C%) with centroid quarantine.
#   2. Panel B: USGS SGMC Bedrock Lithology Fidelity Heatmap strictly over
#      mapped US bedrock vouchers (n_mapped / n_total per row).
#   3. Panel C: Pure-ggplot2 USDA Soil Texture Ternary Triangle with edge ticks.
#   4. Panel D: Xeric Lithic Outcrop vs. Hydro-Edaphic Wetland Seepage Niche.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.s05d_clean_micro_df <- function(df) {
  d <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(d) == 0L) return(d)
  is_c <- if ("is_centroid_or_inst_coord" %in% names(d)) {
    v <- d$is_centroid_or_inst_coord
    if (is.logical(v)) !is.na(v) & v else tolower(trimws(as.character(v))) %in% c("true", "1", "t", "yes")
  } else rep(FALSE, nrow(d))
  is_t <- if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(d) != "None" else rep(FALSE, nrow(d))
  out <- d[!(is_c & !is_t), , drop = FALSE]
  if (nrow(out) >= 5L) out else d
}

.build_ternary_soil_panel_05d <- function(sub, grp_col, pal_map, shp_map, is_focal) {
  s_col <- intersect(c("fine_soil_sand", "soil_sand", "solus_sand_pct", "ssurgo_sand_pct"), names(sub))[1L]
  c_col <- intersect(c("fine_soil_clay", "soil_clay", "solus_clay_pct", "ssurgo_clay_pct"), names(sub))[1L]
  z_col <- intersect(c("soil_silt_pct", "soil_silt", "solus_silt_pct"), names(sub))[1L]
  if (is.na(s_col) || is.na(c_col)) {
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "0 to 15 cm Soil Sand/Silt/Clay\nlayers unavailable in cohort", color = "#6B7280", size = 3.6) +
      theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "C. Rhizosphere Soil Texture Ternary (0 to 15 cm)", x = NULL, y = NULL))
  }
  sa <- suppressWarnings(as.numeric(sub[[s_col]]))
  cl <- suppressWarnings(as.numeric(sub[[c_col]]))
  si <- if (!is.na(z_col)) suppressWarnings(as.numeric(sub[[z_col]])) else pmax(0.0, 100.0 - sa - cl)
  ok <- is.finite(sa) & is.finite(cl) & is.finite(si) & (sa + cl + si > 1.0)
  if (sum(ok) < 4L) {
    return(ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "C. Rhizosphere Soil Texture Ternary (0 to 15 cm)", subtitle = "Insufficient finite soil texture observations"))
  }
  tot <- sa[ok] + cl[ok] + si[ok]
  p_sa <- sa[ok] / tot; p_si <- si[ok] / tot
  h_tri <- sqrt(3.0) / 2.0
  tdf <- data.frame(tx = p_sa + 0.5 * p_si, ty = h_tri * p_si, group = as.character(sub[[grp_col]][ok]), stringsAsFactors = FALSE)
  tri_border <- data.frame(x = c(0.0, 1.0, 0.5, 0.0), y = c(0.0, 0.0, h_tri, 0.0))
  grid_segs <- do.call(rbind, lapply(c(0.2, 0.4, 0.6, 0.8), function(f) {
    rbind(
      data.frame(x = 0.5 * f, y = h_tri * f, xend = 1.0 - 0.5 * f, yend = h_tri * f),
      data.frame(x = f, y = 0.0, xend = 0.5 * f, yend = h_tri * f),
      data.frame(x = f, y = 0.0, xend = 0.5 + 0.5 * f, yend = h_tri * (1.0 - f))
    )
  }))
  tick_lbls <- do.call(rbind, lapply(c(0.2, 0.4, 0.6, 0.8), function(f) {
    pct_s <- sprintf("%d%%", as.integer(round(100 * f)))
    rbind(
      data.frame(x = f, y = -0.028, lbl = pct_s, hj = 0.5),
      data.frame(x = 1.0 - 0.5 * f + 0.024, y = h_tri * f, lbl = pct_s, hj = 0.0),
      data.frame(x = 0.5 * (1.0 - f) - 0.024, y = h_tri * (1.0 - f), lbl = pct_s, hj = 1.0)
    )
  }))
  cent <- stats::aggregate(cbind(tx, ty) ~ group, data = tdf, FUN = stats::median)
  cent$lbl <- if (!is_focal && any(grepl("^Packera[[:space:]]", cent$group)) && exists("abbreviate_icn_taxon", mode = "function")) {
    abbreviate_icn_taxon(cent$group, abbreviate_genus = TRUE)
  } else gsub("_", " ", cent$group)

  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = tri_border, ggplot2::aes(x = .data$x, y = .data$y), fill = "#FAFAF8", color = "#334155", linewidth = 0.70) +
    ggplot2::geom_segment(data = grid_segs, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend), color = "#CBD5E1", linewidth = 0.32, linetype = "dotted") +
    ggplot2::geom_text(data = tick_lbls, ggplot2::aes(x = .data$x, y = .data$y, label = .data$lbl, hjust = .data$hj), size = 2.45, color = "#64748B")
  if (nrow(tdf) > PACKERA_HIGH_N_THRESHOLD) {
    bg_i <- if (nrow(tdf) > 2200L) unique(round(seq(1L, nrow(tdf), length.out = 2200L))) else seq_len(nrow(tdf))
    p <- p + ggplot2::geom_point(data = tdf[bg_i, , drop = FALSE], ggplot2::aes(x = .data$tx, y = .data$ty, color = .data$group), shape = 1L, size = 0.90, alpha = 0.14, show.legend = FALSE)
    el_g <- unique(tdf$group)[vapply(unique(tdf$group), function(g) { sg <- tdf[tdf$group == g, , drop = FALSE]; safe_has_2d_cov_r(sg$tx, sg$ty, min_n = 8L) }, logical(1))]
    if (length(el_g) > 0L) p <- p + ggplot2::stat_ellipse(data = tdf[tdf$group %in% el_g, , drop = FALSE], ggplot2::aes(x = .data$tx, y = .data$ty, color = .data$group), level = 0.50, linewidth = 0.78, alpha = 0.85, show.legend = FALSE)
    p <- p +
      ggplot2::geom_point(data = cent, ggplot2::aes(x = .data$tx, y = .data$ty), shape = 16L, size = 4.0, color = "white", alpha = 0.92) +
      ggplot2::geom_point(data = cent, ggplot2::aes(x = .data$tx, y = .data$ty, color = .data$group, shape = .data$group), size = 3.0, stroke = 1.2, fill = NA, show.legend = FALSE)
  } else {
    p <- p + ggplot2::geom_point(data = tdf, ggplot2::aes(x = .data$tx, y = .data$ty, color = .data$group, shape = .data$group), size = 2.1, stroke = 0.85, alpha = 0.82, fill = NA, show.legend = FALSE)
  }
  p <- p +
    ggplot2::scale_color_manual(values = pal_map, guide = "none") + ggplot2::scale_shape_manual(values = shp_map, guide = "none") +
    ggplot2::annotate("text", x = 0.0, y = -0.068, label = "100% Clay", hjust = 0.5, size = 3.25, fontface = "bold", color = "#1E293B") +
    ggplot2::annotate("text", x = 1.0, y = -0.068, label = "100% Sand", hjust = 0.5, size = 3.25, fontface = "bold", color = "#1E293B") +
    ggplot2::annotate("text", x = 0.50, y = h_tri + 0.056, label = "100% Silt", hjust = 0.5, size = 3.25, fontface = "bold", color = "#1E293B") +
    ggplot2::coord_fixed(ratio = 1.0, xlim = c(-0.14, 1.14), ylim = c(-0.11, h_tri + 0.11), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.0, hjust = 0), plot.subtitle = ggplot2::element_text(size = 9.8, color = "#4B5563", hjust = 0), plot.margin = ggplot2::margin(6, 6, 6, 6)) +
    ggplot2::labs(title = "C. Rhizosphere Soil Texture Ternary (0 to 15 cm)", subtitle = sprintf("USDA Sand-Silt-Clay space (n = %d; edge ticks = Sand bottom, Silt right, Clay left)", nrow(tdf)))
  if (nrow(cent) >= 2L && exists("add_centroid_repel_labels_gg", mode = "function")) p <- add_centroid_repel_labels_gg(p, cent, "tx", "ty", "lbl", color_col = "group", size = 3.0)
  p
}

render_step05d_substrate_niche_png <- function(df, figures_dir = "outputs/figures", output_path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  out_png <- if (!is.null(output_path) && nzchar(output_path)) output_path else file.path(figures_dir, "fig05d_geochemistry_lithology_and_substrate_niche.png")
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)

  sub <- .s05d_clean_micro_df(df); if (nrow(sub) == 0L) return(invisible(""))
  grp_info <- resolve_adaptive_group_col_r(sub); sub$plot_group <- grp_info$values
  active_groups <- sort(unique(sub$plot_group[!is.na(sub$plot_group) & nzchar(sub$plot_group) & sub$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- unique(sub$plot_group)
  sub <- sub[sub$plot_group %in% active_groups, , drop = FALSE]
  pal_map <- get_combinatorial_palette_r(active_groups); shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  lbl_exprs <- .build_group_legend_exprs_r(active_groups, counts_map = table(sub$plot_group))

  has_camg <- "soil_ca_mg_molar_ratio" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$soil_ca_mg_molar_ratio))) & suppressWarnings(as.numeric(sub$soil_ca_mg_molar_ratio)) > 0) >= 8L
  has_nicr <- "soil_ultramafic_ni_cr_index" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$soil_ultramafic_ni_cr_index)))) >= 8L
  if (has_camg && has_nicr) {
    cm_v <- suppressWarnings(as.numeric(sub$soil_ca_mg_molar_ratio))
    sub$.gx <- ifelse(is.finite(cm_v) & cm_v > 0, log10(cm_v), NA_real_)
    sub$.gy <- suppressWarnings(as.numeric(sub$soil_ultramafic_ni_cr_index))
    gx_lbl <- expression(log[10]("Soil Ca:Mg Molar Ratio [DS-801]")); gy_lbl <- "Ultramafic Ni/Cr Geochemical Index [DS-801]"
    g_sub <- "Serpentine / ultramafic (low Ca:Mg, high Ni/Cr) vs. calcareous substrates"
  } else {
    ph_c <- intersect(c("fine_soil_ph", "soil_ph", "polaris_ph_30m"), names(sub))[1L]
    bd_c <- intersect(c("soil_carbonate_c_pct", "fine_bedrock_depth_cm", "fine_soil_cec"), names(sub))[1L]
    sub$.gx <- if (!is.na(ph_c)) suppressWarnings(as.numeric(sub[[ph_c]])) else rep(NA_real_, nrow(sub))
    sub$.gy <- if (!is.na(bd_c)) suppressWarnings(as.numeric(sub[[bd_c]])) else rep(NA_real_, nrow(sub))
    gx_lbl <- if (!is.na(ph_c) && exists("format_predictor_labels", mode = "function")) format_predictor_labels(ph_c) else "Fine Soil pH (0 to 15 cm)"
    gy_lbl <- if (!is.na(bd_c) && exists("format_predictor_labels", mode = "function")) format_predictor_labels(bd_c) else "Soil Geochemistry Y"
    g_sub <- "Centroid-quarantined rhizosphere pedology space"
  }
  geo_ok <- sub[is.finite(sub$.gx) & is.finite(sub$.gy), , drop = FALSE]
  p_geochem <- if (nrow(geo_ok) >= 4L) {
    ad_g <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), geo_ok, ".gx", ".gy", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50, pad_frac = 0.10, overlay_types = TRUE, show_uncertain_coord = FALSE)
    ad_g$plot + theme_packera_pub(base_size = 11.0) + ggplot2::theme(legend.position = "none") +
      ggplot2::labs(title = "A. Soil Geochemistry & Ultramafic/Calcareous Niche", subtitle = g_sub, x = gx_lbl, y = gy_lbl)
  } else empty_packera_panel_gg("A. Soil Geochemistry Niche", "USGS DS-801 geochemistry layers\nnot populated in cohort", base_size = 11.0, text_size = 3.6)

  # Panel B: USGS SGMC Bedrock Lithology Fidelity strictly over mapped US bedrock records (excludes unmapped / non-US from denominator!)
  lith_col <- intersect(c("sgmc_lithology_class", "outcrop_class", "taxsuborder"), names(sub))[1L]
  p_lith <- if (!is.na(lith_col)) {
    lv <- gsub("_", " ", trimws(as.character(sub[[lith_col]])))
    is_mapped_us <- !is.na(lv) & nzchar(lv) & !grepl("^(na|none|unknown|unknown lithology|outside us|unassigned|water)$", tolower(lv))
    tot_by_g <- table(sub$plot_group); map_by_g <- table(sub$plot_group[is_mapped_us])
    keep_g <- active_groups[vapply(active_groups, function(g) as.integer(if (g %in% names(map_by_g)) map_by_g[[g]] else 0L) >= 3L, logical(1))]
    omit_g <- setdiff(active_groups, keep_g)
    if (sum(is_mapped_us) >= 6L && length(keep_g) >= 1L) {
      dl <- data.frame(group = sub$plot_group[is_mapped_us], lith = lv[is_mapped_us], stringsAsFactors = FALSE)
      dl <- dl[dl$group %in% keep_g, , drop = FALSE]
      top_l <- names(utils::head(sort(table(dl$lith), decreasing = TRUE), 8L))
      dl$lith_grp <- ifelse(dl$lith %in% top_l, dl$lith, "Other US Lithology")
      ltab <- as.data.frame(table(Group = factor(dl$group, levels = keep_g), Lith = dl$lith_grp), stringsAsFactors = FALSE)
      ltab$Pct <- 100.0 * ltab$Freq / stats::ave(ltab$Freq, ltab$Group, FUN = function(x) max(sum(x), 1L))
      ltab$lbl <- ifelse(ltab$Pct >= 8.0, sprintf("%.0f%%", ltab$Pct), "")
      ltab$Lith <- factor(ltab$Lith, levels = c(top_l, intersect("Other US Lithology", unique(ltab$Lith))))
      cnt_map_us <- stats::setNames(sprintf("%d/%d", as.integer(map_by_g[keep_g]), as.integer(tot_by_g[keep_g])), keep_g)
      y_lab_fn <- function(vals) {
        vc <- as.character(vals)
        if (!isTRUE(grp_info$is_focal) && any(grepl("^Packera[[:space:]]", vc))) {
          as.expression(lapply(vc, function(x) format_icn_title_expr("", abbreviate_icn_taxon(x, abbreviate_genus = TRUE), sprintf(" (%s)", cnt_map_us[[x]]), bold_all = FALSE)))
        } else paste0(gsub("_", " ", vc), " (", unname(cnt_map_us[vc]), ")")
      }
      omit_note <- if (length(omit_g) > 0L) sprintf(" | <3 US: %s", paste(abbreviate_icn_taxon(utils::head(omit_g, 3L), abbreviate_genus = TRUE), collapse = ", ")) else ""
      ggplot2::ggplot(ltab, ggplot2::aes(x = .data$Lith, y = .data$Group, fill = .data$Pct)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.45) +
        ggplot2::geom_text(ggplot2::aes(label = .data$lbl), size = 2.95, color = ifelse(ltab$Pct > 45.0, "white", "#111827")) +
        ggplot2::scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 100), name = "US Mapped\nRow %") +
        ggplot2::scale_y_discrete(labels = y_lab_fn) +
        theme_packera_pub(base_size = 10.8) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 32, hjust = 1, size = 9.0), axis.text.y = ggplot2::element_text(size = 9.2)) +
        ggplot2::labs(title = "B. USGS SGMC Bedrock Lithology Fidelity (US-Mapped Share)",
                      subtitle = sprintf("Row %% over US sheets (n_US/n_tot; \u22658%% shown%s)", omit_note), x = NULL, y = NULL)
    } else ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "B. USGS SGMC Bedrock Lithology Fidelity", subtitle = "Insufficient mapped US lithology assignments (\u2265 3 sheets required)")
  } else empty_packera_panel_gg("B. Bedrock Lithology Fidelity", "SGMC bedrock lithology\nnot populated in cohort", base_size = 11.0, text_size = 3.6)

  p_tern <- .build_ternary_soil_panel_05d(sub, "plot_group", pal_map, shp_map, isTRUE(grp_info$is_focal))

  has_lith_i <- "lithic_outcrop_index" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$lithic_outcrop_index)))) >= 4L
  has_wet_i <- "wetland_seepage_index" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$wetland_seepage_index)))) >= 4L
  p_hydro <- if (has_lith_i && has_wet_i) {
    sub$.lx <- suppressWarnings(as.numeric(sub$lithic_outcrop_index)); sub$.wy <- suppressWarnings(as.numeric(sub$wetland_seepage_index))
    hw_ok <- sub[is.finite(sub$.lx) & is.finite(sub$.wy), , drop = FALSE]
    ad_h <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), hw_ok, ".lx", ".wy", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50, pad_frac = 0.10, overlay_types = TRUE, show_uncertain_coord = FALSE)
    ad_h$plot + theme_packera_pub(base_size = 11.0) + ggplot2::theme(legend.position = "none") +
      ggplot2::labs(title = "D. Xeric Rock-Outcrop vs. Wetland Seepage Niche", subtitle = "Centroid-quarantined microhabitat axis (centroids + 50% core contours)", x = "Lithic Outcrop Index (0-1)", y = "Wetland Seepage Index (0-1, NWI/TWI)")
  } else empty_packera_panel_gg("D. Rock-Outcrop vs. Wetland Seepage Niche", "Lithic outcrop / wetland seepage\nindices unavailable in cohort", base_size = 11.0, text_size = 3.6)

  leg_05d <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_groups, pal_map, shp_map = shp_map, counts_map = table(sub$plot_group), title = "Taxon / Group (Shared: Panels A, C & D)", direction = "horizontal")
  } else NULL
  has_pw_free <- exists("free", envir = asNamespace("patchwork"), mode = "function")
  p_left_top <- if (has_pw_free) patchwork::free(p_geochem, type = "label", side = "l") else p_geochem
  p_left_bot <- if (has_pw_free) patchwork::free(p_tern, type = "label", side = "l") else p_tern
  dyn_h <- max(11.6, 7.8 + 0.26 * length(active_groups))
  leg_h_05d <- max(0.24, 0.14 + 0.055 * ceiling(length(active_groups) / 2.0))
  plate_05d <- if (!is.null(leg_05d)) ((p_left_top | p_lith) / leg_05d / (p_left_bot | p_hydro)) + patchwork::plot_layout(heights = c(1.05, leg_h_05d, 1.02)) else ((p_left_top | p_lith) / (p_left_bot | p_hydro))
  plate_05d <- plate_05d + patchwork::plot_annotation(
    title = if (isTRUE(grp_info$is_focal)) sprintf("Step 05: Intraspecific Geochemistry, Bedrock Lithology & Substrate Niche (%s)", grp_info$mode_label) else "Step 05: Fine-Grain Geochemistry, Bedrock Lithology, Soil Texture & Wetland Specialization",
    theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))
  )
  save_packera_png_300(plate_05d, out_png, width = 14.8, height = dyn_h)
}

build_sdm_auc_cbi_scatter_gg <- function(perf_df) {
  if (is.null(perf_df) || !is.data.frame(perf_df) || nrow(perf_df) < 2L || !("Taxon_or_Morphotype" %in% names(perf_df))) {
    return(ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "B. SDM Spatial-Block Calibration Summary", subtitle = "Model performance metrics unavailable"))
  }
  auc_col <- intersect(c("AUC_Block_Ensemble", "auc_ensemble", "AUC_Block_MaxEnt"), names(perf_df))[1L]
  cbi_col <- intersect(c("CBI_Ensemble", "boyce_index", "CBI_MaxEnt"), names(perf_df))[1L]
  pf <- perf_df
  pf$auc_v <- if (!is.na(auc_col)) suppressWarnings(as.numeric(pf[[auc_col]])) else NA_real_
  pf$cbi_v <- if (!is.na(cbi_col)) suppressWarnings(as.numeric(pf[[cbi_col]])) else NA_real_
  pf <- pf[is.finite(pf$auc_v) & is.finite(pf$cbi_v), , drop = FALSE]
  if (nrow(pf) < 2L) return(ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "B. Multi-Taxon SDM Calibration", subtitle = "Boyce CBI unavailable for scatter comparison"))
  pf$tier <- ifelse(pf$auc_v >= 0.70 & pf$cbi_v >= 0.50, "High Skill (AUC \u2265 0.70 & CBI \u2265 0.50)", ifelse(pf$auc_v >= 0.70, "Moderate Calibration (AUC \u2265 0.70)", "Low Discrimination (AUC < 0.70)"))
  pf$lbl <- if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(pf$Taxon_or_Morphotype, abbreviate_genus = TRUE) else pf$Taxon_or_Morphotype
  p <- ggplot2::ggplot(pf, ggplot2::aes(x = .data$auc_v, y = .data$cbi_v, color = .data$tier, shape = .data$tier)) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#D55E00", linewidth = 0.60) +
    ggplot2::geom_hline(yintercept = 0.50, linetype = "dotted", color = "#009E73", linewidth = 0.60) +
    ggplot2::geom_point(size = 3.0, stroke = 1.05, fill = NA) +
    ggplot2::scale_color_manual(values = c("High Skill (AUC \u2265 0.70 & CBI \u2265 0.50)" = "#009E73", "Moderate Calibration (AUC \u2265 0.70)" = "#0072B2", "Low Discrimination (AUC < 0.70)" = "#D55E00"), name = "Validation Tier") +
    ggplot2::scale_shape_manual(values = c("High Skill (AUC \u2265 0.70 & CBI \u2265 0.50)" = 1L, "Moderate Calibration (AUC \u2265 0.70)" = 2L, "Low Discrimination (AUC < 0.70)" = 5L), name = "Validation Tier") +
    ggplot2::scale_x_continuous(limits = c(min(0.55, min(pf$auc_v) - 0.04), 1.05)) +
    ggplot2::scale_y_continuous(limits = c(min(-0.35, min(pf$cbi_v) - 0.10), 1.10)) +
    theme_packera_pub(base_size = 10.8) + ggplot2::theme(legend.position = "bottom") +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 2L), shape = ggplot2::guide_legend(nrow = 2L)) +
    ggplot2::labs(title = "B. Discrimination (AUC) vs. Boyce Calibration (CBI)", subtitle = "Spatial-block cross-validation quality across modeled taxa", x = "Spatial-Block Ensemble AUC", y = "Continuous Boyce Index (CBI)")
  if (exists("add_centroid_repel_labels_gg", mode = "function")) p <- add_centroid_repel_labels_gg(p, pf, "auc_v", "cbi_v", "lbl", color_col = "tier", size = 2.95)
  p
}
