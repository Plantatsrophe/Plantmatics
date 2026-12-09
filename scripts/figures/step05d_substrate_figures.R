if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step05d_substrate_figures.R
# Step 05 Plate 05D (`fig05d_geochemistry_lithology_and_substrate_niche.png`):
#   A. Soil Geochemistry (DS-801 log10 Ca:Mg vs. Ultramafic Ni/Cr index)
#   B. USGS SGMC Bedrock Lithology Fidelity (US-mapped row shares)
#   C. USDA Soil Texture Ternary (0 to 15 cm Sand-Silt-Clay)
#   D. Xeric Lithic Outcrop vs. Wetland Seepage Niche (bounded [0, 1])
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_05d <- function(base_size = 10.6) {
  theme_packera_pub(base_size = base_size) + ggplot2::theme(
    panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45), panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
    plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
  )
}

.s05d_clean_micro_df <- function(df) {
  d <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(d) == 0L) return(d)
  is_c <- if ("is_centroid_or_inst_coord" %in% names(d)) {
    v <- d$is_centroid_or_inst_coord
    if (is.logical(v)) !is.na(v) & v else tolower(trimws(as.character(v))) %in% c("true", "1", "t", "yes")
  } else rep(FALSE, nrow(d))
  is_t <- if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(d) != "None" else rep(FALSE, nrow(d))
  is_nov <- (if ("species_standardized" %in% names(d)) tolower(trimws(as.character(d$species_standardized))) == "packera sp. nov." else rep(FALSE, nrow(d))) | (if ("concept_synonymy_status" %in% names(d)) trimws(as.character(d$concept_synonymy_status)) == "Putative_Novel_Query" else rep(FALSE, nrow(d)))
  is_nov[is.na(is_nov)] <- FALSE
  out <- d[!(is_c & !is_t) & !is_nov, , drop = FALSE]
  if (nrow(out) >= 5L) out else d[!is_nov, , drop = FALSE]
}

.resolve_05d_groups_and_styles <- function(sub) {
  sp_raw <- resolve_plot_group_labels(sub)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  is_focal <- length(sp_u) <= 1L
  focal_sp <- if (length(sp_u) == 1L) sp_u[1L] else ""
  if (!is_focal) {
    pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
    shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
    return(list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = FALSE, focal_sp = "", leg_title = "Taxon (Fixed Monograph Key)", is_sp_grp = TRUE))
  }
  for (ecol in c("stream_b_ecotype_regime", "ecotype_regime", "analysis_group")) {
    if (ecol %in% names(sub)) {
      ev <- trimws(as.character(sub[[ecol]]))
      eu <- sort(unique(ev[!is.na(ev) & nzchar(ev) & grepl("^(Ecotype|Morphotype)_", ev)]))
      if (length(eu) >= 2L) {
        pal_e <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(eu) else get_combinatorial_palette_r(eu)
        shp_e <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(eu) else get_combinatorial_hollow_shapes_r(eu)
        return(list(group_vec = ifelse(ev %in% eu, ev, ""), active = eu, pal = pal_e, shp = shp_e, is_focal = TRUE, focal_sp = focal_sp, leg_title = "Ecotype / Morphotype", is_sp_grp = FALSE))
      }
    }
  }
  if ("regional_group" %in% names(sub)) {
    rv <- trimws(as.character(sub$regional_group))
    ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "nan", "none", "unknown", "unassigned"))
    if (sum(ok_r) >= 10L) {
      rtab <- sort(table(rv[ok_r]), decreasing = TRUE)
      min_r <- if (sum(rtab >= 5L) >= 2L) 5L else 3L
      top_r <- sort(utils::head(names(rtab)[rtab >= min_r], 8L))
      if (length(top_r) >= 2L) {
        pal_r <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(top_r) else get_combinatorial_palette_r(top_r)
        shp_r <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(top_r) else get_combinatorial_hollow_shapes_r(top_r)
        return(list(group_vec = ifelse(rv %in% top_r, rv, ""), active = top_r, pal = pal_r, shp = shp_r, is_focal = TRUE, focal_sp = focal_sp, leg_title = "EPA Level III Ecoregion", is_sp_grp = FALSE))
      }
    }
  }
  act_fb <- if (length(sp_u) > 0L) sp_u else unique(sp_raw)
  pal_fb <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(act_fb) else get_combinatorial_palette_r(act_fb)
  shp_fb <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(act_fb) else get_combinatorial_hollow_shapes_r(act_fb)
  list(group_vec = sp_raw, active = act_fb, pal = pal_fb, shp = shp_fb, is_focal = TRUE, focal_sp = focal_sp, leg_title = "Focal Taxon", is_sp_grp = TRUE)
}

.add_repel_05d <- function(p, cent_df, pal_map, is_species = TRUE, sz = 2.95) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(cent_df$lbl, bold_all = FALSE) else gsub("_", " ", cent_df$lbl)
  rep_df <- data.frame(rx = cent_df$cx, ry = cent_df$cy, rlbl = lbl_clean, rcol = as.character(pal_map[cent_df$group]), stringsAsFactors = FALSE)
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      segment.color = rep_df$rcol, segment.size = 0.45, size = sz, parse = use_pm,
      label.size = 0.25, label.padding = grid::unit(0.13, "lines"),
      box.padding = 0.40, point.padding = 0.26, force = 3.2, max.overlaps = Inf,
      min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p
}

.overlay_small_centroids_05d <- function(p, cent_df) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  p +
    ggplot2::geom_point(data = cent_df, ggplot2::aes(x = .data$cx, y = .data$cy), shape = 16L, size = 4.2, color = "white", alpha = 0.92, inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::geom_point(data = cent_df, ggplot2::aes(x = .data$cx, y = .data$cy, color = .data$group, shape = .data$group), size = 3.2, stroke = 1.25, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
}

.wrap_lith_lbl_05d <- function(x) {
  vapply(as.character(x), function(s) {
    w <- strsplit(trimws(gsub("_", " ", s)), "[[:space:]]+")[[1L]]
    if (length(w) <= 1L) return(s)
    if (length(w) == 2L) return(paste(w[1L], w[2L], sep = "\n"))
    paste(paste(w[1:(length(w) - 1L)], collapse = " "), w[length(w)], sep = "\n")
  }, character(1), USE.NAMES = FALSE)
}

.build_ternary_soil_panel_05d <- function(sub, grp_col, pal_map, shp_map, is_sp_grp) {
  s_col <- intersect(c("fine_soil_sand", "soil_sand", "solus_sand_pct", "ssurgo_sand_pct"), names(sub))[1L]
  c_col <- intersect(c("fine_soil_clay", "soil_clay", "solus_clay_pct", "ssurgo_clay_pct"), names(sub))[1L]
  z_col <- intersect(c("soil_silt_pct", "soil_silt", "solus_silt_pct"), names(sub))[1L]
  if (is.na(s_col) || is.na(c_col)) return(empty_packera_panel_gg("C. Rhizosphere Soil Texture Ternary (0 to 15 cm)", "0 to 15 cm Soil Sand/Silt/Clay\nlayers unavailable in cohort", base_size = 10.6, text_size = 3.5))
  sa <- suppressWarnings(as.numeric(sub[[s_col]])); cl <- suppressWarnings(as.numeric(sub[[c_col]]))
  si <- if (!is.na(z_col)) suppressWarnings(as.numeric(sub[[z_col]])) else pmax(0.0, 100.0 - sa - cl)
  ok <- is.finite(sa) & is.finite(cl) & is.finite(si) & (sa + cl + si > 1.0)
  if (sum(ok) < 4L) return(empty_packera_panel_gg("C. Rhizosphere Soil Texture Ternary (0 to 15 cm)", "Insufficient finite soil texture observations", base_size = 10.6, text_size = 3.5))

  tot <- sa[ok] + cl[ok] + si[ok]; p_sa <- sa[ok] / tot; p_si <- si[ok] / tot; h_tri <- sqrt(3.0) / 2.0
  tdf <- data.frame(tx = p_sa + 0.5 * p_si, ty = h_tri * p_si, group = as.character(sub[[grp_col]][ok]), stringsAsFactors = FALSE)
  tri_border <- data.frame(x = c(0.0, 1.0, 0.5, 0.0), y = c(0.0, 0.0, h_tri, 0.0))
  grid_segs <- do.call(rbind, lapply(c(0.2, 0.4, 0.6, 0.8), function(f) {
    rbind(data.frame(x = 0.5 * f, y = h_tri * f, xend = 1.0 - 0.5 * f, yend = h_tri * f),
          data.frame(x = f, y = 0.0, xend = 0.5 * f, yend = h_tri * f),
          data.frame(x = f, y = 0.0, xend = 0.5 + 0.5 * f, yend = h_tri * (1.0 - f)))
  }))
  tick_lbls <- do.call(rbind, lapply(c(0.2, 0.4, 0.6, 0.8), function(f) {
    ps <- sprintf("%d%%", as.integer(round(100 * f)))
    rbind(data.frame(x = f, y = -0.030, lbl = ps, hj = 0.5), data.frame(x = 1.0 - 0.5 * f + 0.026, y = h_tri * f, lbl = ps, hj = 0.0), data.frame(x = 0.5 * (1.0 - f) - 0.026, y = h_tri * (1.0 - f), lbl = ps, hj = 1.0))
  }))
  cent <- stats::aggregate(cbind(tx, ty) ~ group, data = tdf, FUN = stats::median)
  names(cent) <- c("group", "cx", "cy")
  cent$lbl <- if (isTRUE(is_sp_grp) && exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(cent$group, abbreviate_genus = TRUE) else gsub("_", " ", cent$group)

  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = tri_border, ggplot2::aes(x = .data$x, y = .data$y), fill = "#FAFAF8", color = "#334155", linewidth = 0.70) +
    ggplot2::geom_segment(data = grid_segs, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend), color = "#CBD5E1", linewidth = 0.32, linetype = "dotted") +
    ggplot2::geom_text(data = tick_lbls, ggplot2::aes(x = .data$x, y = .data$y, label = .data$lbl, hjust = .data$hj), size = 2.45, color = "#64748B")
  if (nrow(tdf) > PACKERA_HIGH_N_THRESHOLD) {
    bg_i <- if (nrow(tdf) > 2200L) unique(round(seq(1L, nrow(tdf), length.out = 2200L))) else seq_len(nrow(tdf))
    p <- p + ggplot2::geom_point(data = tdf[bg_i, , drop = FALSE], ggplot2::aes(x = .data$tx, y = .data$ty, color = .data$group), shape = 1L, size = 0.90, alpha = 0.14, show.legend = FALSE)
    el_g <- unique(tdf$group)[vapply(unique(tdf$group), function(g) { sg <- tdf[tdf$group == g, , drop = FALSE]; safe_has_2d_cov_r(sg$tx, sg$ty, min_n = 8L) }, logical(1))]
    if (length(el_g) > 0L) p <- p + ggplot2::stat_ellipse(data = tdf[tdf$group %in% el_g, , drop = FALSE], ggplot2::aes(x = .data$tx, y = .data$ty, color = .data$group), level = 0.50, linewidth = 0.78, alpha = 0.85, show.legend = FALSE)
  } else {
    p <- p + ggplot2::geom_point(data = tdf, ggplot2::aes(x = .data$tx, y = .data$ty, color = .data$group, shape = .data$group), size = 1.9, stroke = 0.72, alpha = 0.55, fill = NA, show.legend = FALSE)
  }
  p <- .overlay_small_centroids_05d(p, cent) +
    ggplot2::scale_color_manual(values = pal_map, guide = "none") + ggplot2::scale_shape_manual(values = shp_map, guide = "none") +
    ggplot2::annotate("text", x = 0.0, y = -0.072, label = "100% Clay", hjust = 0.5, size = 3.15, fontface = "bold", color = "#0F172A") +
    ggplot2::annotate("text", x = 1.0, y = -0.072, label = "100% Sand", hjust = 0.5, size = 3.15, fontface = "bold", color = "#0F172A") +
    ggplot2::annotate("text", x = 0.50, y = h_tri + 0.056, label = "100% Silt", hjust = 0.5, size = 3.15, fontface = "bold", color = "#0F172A") +
    ggplot2::coord_fixed(ratio = 1.0, xlim = c(-0.22, 1.22), ylim = c(-0.12, h_tri + 0.11), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A", hjust = 0, margin = ggplot2::margin(b = 2)),
                   plot.subtitle = ggplot2::element_text(size = 8.8, color = "#475569", lineheight = 1.12, hjust = 0, margin = ggplot2::margin(b = 4)),
                   plot.margin = ggplot2::margin(4, 14, 4, 4)) +
    ggplot2::labs(title = "C. Rhizosphere Soil Texture Ternary (0 to 15 cm)",
                  subtitle = sprintf("USDA Sand-Silt-Clay (n = %s)\nTicks: Sand bottom, Silt right, Clay left", format(nrow(tdf), big.mark = ",")))
  .add_repel_05d(p, cent, pal_map, is_species = is_sp_grp, sz = 2.85)
}

render_step05d_substrate_niche_png <- function(df, figures_dir = "outputs/figures", output_path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  out_png <- if (!is.null(output_path) && nzchar(output_path)) output_path else file.path(figures_dir, "fig05d_geochemistry_lithology_and_substrate_niche.png")
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)

  sub_raw <- .s05d_clean_micro_df(df); if (nrow(sub_raw) == 0L) return(invisible(""))
  grp_info <- .resolve_05d_groups_and_styles(sub_raw)
  sub_raw$plot_group <- grp_info$group_vec
  active_groups <- grp_info$active; pal_map <- grp_info$pal; shp_map <- grp_info$shp
  is_sp_grp <- isTRUE(grp_info$is_sp_grp)
  sub <- sub_raw[sub_raw$plot_group %in% active_groups, , drop = FALSE]
  if (nrow(sub) == 0L) sub <- sub_raw
  cnt_map <- table(sub$plot_group)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups
  lbl_exprs <- if (is_sp_grp) format_icn_label_vec(active_present, abbreviate_genus = (length(active_present) > 5L), counts_map = cnt_map) else {
    stats::setNames(vapply(active_present, function(g) sprintf("%s (n=%d)", gsub("_", " ", g), as.integer(cnt_map[[g]])), character(1)), active_present)
  }

  has_camg <- "soil_ca_mg_molar_ratio" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$soil_ca_mg_molar_ratio))) & suppressWarnings(as.numeric(sub$soil_ca_mg_molar_ratio)) > 0) >= 8L
  has_nicr <- "soil_ultramafic_ni_cr_index" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$soil_ultramafic_ni_cr_index)))) >= 8L
  if (has_camg && has_nicr) {
    cm_v <- suppressWarnings(as.numeric(sub$soil_ca_mg_molar_ratio))
    ni_v <- suppressWarnings(as.numeric(sub$soil_ultramafic_ni_cr_index))
    lith_lo <- if ("sgmc_lithology_class" %in% names(sub)) tolower(trimws(as.character(sub$sgmc_lithology_class))) else rep("", nrow(sub))
    disc_ds <- (grepl("ultramafic|serpentine", lith_lo) & is.finite(cm_v) & cm_v >= 1.0) | (grepl("carbonate|calcareous", lith_lo) & is.finite(cm_v) & cm_v < 0.5)
    n_disc <- sum(disc_ds, na.rm = TRUE)
    cm_v[disc_ds] <- NA_real_; ni_v[disc_ds] <- NA_real_
    sub$.gx <- ifelse(is.finite(cm_v) & cm_v > 0, log10(cm_v), NA_real_); sub$.gy <- ni_v
    gx_lbl <- expression(log[10]("Soil Ca:Mg Molar Ratio [DS-801]")); gy_lbl <- "Ultramafic Ni/Cr Geochemical Index [DS-801]"
    n_red <- if ("is_sensitive_locality" %in% names(sub)) sum(tolower(trimws(as.character(sub$is_sensitive_locality))) %in% c("true", "1", "t", "yes")) else 0L
    g_sub <- sprintf("Serpentine vs. calcareous (n=%d georef%s%s)", sum(is.finite(sub$.gx) & is.finite(sub$.gy)), if (n_disc > 0L) sprintf("; %d SGMC-discordant DS-801 masked", n_disc) else "", if (n_red > 0L) sprintf("; %d SERNEC redacted", n_red) else "")
  } else {
    ph_c <- intersect(c("fine_soil_ph", "soil_ph", "polaris_ph_30m"), names(sub))[1L]
    bd_c <- intersect(c("soil_carbonate_c_pct", "fine_bedrock_depth_cm", "fine_soil_cec"), names(sub))[1L]
    sub$.gx <- if (!is.na(ph_c)) suppressWarnings(as.numeric(sub[[ph_c]])) else rep(NA_real_, nrow(sub))
    sub$.gy <- if (!is.na(bd_c)) suppressWarnings(as.numeric(sub[[bd_c]])) else rep(NA_real_, nrow(sub))
    gx_lbl <- if (!is.na(ph_c) && exists("format_predictor_labels", mode = "function")) format_predictor_labels(ph_c) else "Fine Soil pH (0 to 15 cm)"
    gy_lbl <- if (!is.na(bd_c) && exists("format_predictor_labels", mode = "function")) format_predictor_labels(bd_c) else "Soil Geochemistry Y"
    g_sub <- "Centroid-quarantined rhizosphere pedology space"
  }
  geo_ok <- sub[is.finite(sub$.gx) & is.finite(sub$.gy), , drop = FALSE]; ord_key_05d <- NULL
  p_geochem <- if (nrow(geo_ok) >= 4L) {
    ad_g <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), geo_ok, ".gx", ".gy", "plot_group", pal_map[active_present], shp_map[active_present], lbl_exprs, contour_level = 0.50, pad_frac = 0.11, overlay_types = TRUE, show_uncertain_coord = FALSE, repel_centroids = FALSE, show_small_ellipses = FALSE)
    if (!isTRUE(ad_g$is_high_n)) ad_g$plot <- .overlay_small_centroids_05d(ad_g$plot, ad_g$centroids)
    ord_key_05d <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(geo_ok, is_high_n = ad_g$is_high_n, show_uncertain_coord = FALSE) else NULL
    .add_repel_05d(ad_g$plot, ad_g$centroids, pal_map[active_present], is_species = is_sp_grp) +
      .theme_open_05d(base_size = 10.6) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(4, 8, 4, 4)) +
      ggplot2::labs(title = "A. Soil Geochemistry & Ultramafic/Calcareous Niche", subtitle = g_sub, x = gx_lbl, y = gy_lbl)
  } else empty_packera_panel_gg("A. Soil Geochemistry Niche", "USGS DS-801 geochemistry layers\nnot populated in cohort", base_size = 10.6, text_size = 3.5)

  lith_col <- intersect(c("sgmc_lithology_class", "outcrop_class", "taxsuborder"), names(sub))[1L]
  p_lith <- if (!is.na(lith_col)) {
    lv <- gsub("_", " ", trimws(as.character(sub[[lith_col]])))
    is_mapped_us <- !is.na(lv) & nzchar(lv) & !grepl("^(na|none|unknown|unknown lithology|outside us|unassigned|water)$", tolower(lv))
    tot_by_g <- table(sub$plot_group); map_by_g <- table(sub$plot_group[is_mapped_us])
    keep_g <- active_present[vapply(active_present, function(g) as.integer(if (g %in% names(map_by_g)) map_by_g[[g]] else 0L) >= 3L, logical(1))]
    omit_g <- setdiff(active_present, keep_g)
    if (sum(is_mapped_us) >= 6L && length(keep_g) >= 1L) {
      dl <- data.frame(group = sub$plot_group[is_mapped_us], lith = lv[is_mapped_us], stringsAsFactors = FALSE)
      dl <- dl[dl$group %in% keep_g, , drop = FALSE]
      top_l <- names(utils::head(sort(table(dl$lith), decreasing = TRUE), 8L))
      dl$lith_grp <- ifelse(dl$lith %in% top_l, dl$lith, "Other US Lithology")
      ltab <- as.data.frame(table(Group = factor(dl$group, levels = keep_g), Lith = dl$lith_grp), stringsAsFactors = FALSE)
      ltab$Pct <- 100.0 * ltab$Freq / stats::ave(ltab$Freq, ltab$Group, FUN = function(x) max(sum(x), 1L))
      ltab$lbl <- ifelse(ltab$Pct >= 8.0, sprintf("%.0f%%", ltab$Pct), "")
      l_lvls <- c(top_l, intersect("Other US Lithology", unique(ltab$Lith)))
      ltab$Lith <- factor(.wrap_lith_lbl_05d(ltab$Lith), levels = .wrap_lith_lbl_05d(l_lvls))
      cnt_map_us <- stats::setNames(sprintf("%d/%d", as.integer(map_by_g[keep_g]), as.integer(tot_by_g[keep_g])), keep_g)
      y_lab_fn <- function(vals) {
        vc <- as.character(vals)
        if (is_sp_grp && any(grepl("^Packera[[:space:]]", vc))) as.expression(lapply(vc, function(x) format_icn_title_expr("", abbreviate_icn_taxon(x, abbreviate_genus = TRUE), sprintf(" (%s)", cnt_map_us[[x]]), bold_all = FALSE))) else paste0(gsub("_", " ", vc), " (", unname(cnt_map_us[vc]), ")")
      }
      omit_note <- if (length(omit_g) > 0L) sprintf(" | <3 US: %s", paste(if (is_sp_grp) abbreviate_icn_taxon(utils::head(omit_g, 3L), abbreviate_genus = TRUE) else gsub("_", " ", utils::head(omit_g, 3L)), collapse = ", ")) else ""
      ggplot2::ggplot(ltab, ggplot2::aes(x = .data$Lith, y = .data$Group, fill = .data$Pct)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.50) +
        ggplot2::geom_text(ggplot2::aes(label = .data$lbl), size = 2.90, color = ifelse(ltab$Pct > 45.0, "white", "#0F172A")) +
        ggplot2::scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 100), name = "US Mapped\nRow %") +
        ggplot2::scale_y_discrete(labels = y_lab_fn) + theme_packera_pub(base_size = 10.6) +
        ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                       axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5, size = 8.1, lineheight = 0.92), axis.text.y = ggplot2::element_text(size = 9.0),
                       plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A", margin = ggplot2::margin(b = 2)),
                       plot.subtitle = ggplot2::element_text(size = 8.8, color = "#475569", margin = ggplot2::margin(b = 5)),
                       plot.margin = ggplot2::margin(4, 4, 4, 8)) +
        ggplot2::labs(title = "B. USGS SGMC Bedrock Lithology Fidelity (US-Mapped Share)", subtitle = sprintf("Row %% over US sheets (n_US/n_tot; >=8%% shown%s)", omit_note), x = NULL, y = NULL)
    } else empty_packera_panel_gg("B. USGS SGMC Bedrock Lithology Fidelity", "Insufficient mapped US lithology assignments (>= 3 sheets required)", base_size = 10.6, text_size = 3.5)
  } else empty_packera_panel_gg("B. Bedrock Lithology Fidelity", "SGMC bedrock lithology\nnot populated in cohort", base_size = 10.6, text_size = 3.5)

  p_tern <- .build_ternary_soil_panel_05d(sub, "plot_group", pal_map[active_present], shp_map[active_present], is_sp_grp)

  has_lith_i <- "lithic_outcrop_index" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$lithic_outcrop_index)))) >= 4L
  has_wet_i <- "wetland_seepage_index" %in% names(sub) && sum(is.finite(suppressWarnings(as.numeric(sub$wetland_seepage_index)))) >= 4L
  p_hydro <- if (has_lith_i && has_wet_i) {
    sub$.lx <- suppressWarnings(as.numeric(sub$lithic_outcrop_index)); sub$.wy <- suppressWarnings(as.numeric(sub$wetland_seepage_index))
    hw_ok <- sub[is.finite(sub$.lx) & is.finite(sub$.wy), , drop = FALSE]
    ad_h <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), hw_ok, ".lx", ".wy", "plot_group", pal_map[active_present], shp_map[active_present], lbl_exprs, contour_level = 0.50, pad_frac = 0.06, overlay_types = TRUE, show_uncertain_coord = FALSE, repel_centroids = FALSE, show_small_ellipses = FALSE, clip_axes = FALSE)
    if (!isTRUE(ad_h$is_high_n)) ad_h$plot <- .overlay_small_centroids_05d(ad_h$plot, ad_h$centroids)
    sub_h <- if (isTRUE(ad_h$is_high_n)) "Centroid-quarantined microhabitat (50% core contours + centroids + Types)" else "Centroid-quarantined microhabitat (hollow markers + centroids + Types)"
    .add_repel_05d(ad_h$plot, ad_h$centroids, pal_map[active_present], is_species = is_sp_grp) +
      ggplot2::scale_x_continuous(breaks = seq(0, 1, by = 0.25)) + ggplot2::scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
      ggplot2::coord_cartesian(xlim = c(-0.04, 1.04), ylim = c(-0.04, 1.04)) +
      .theme_open_05d(base_size = 10.6) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(4, 6, 4, 10)) +
      ggplot2::labs(title = "D. Xeric Rock-Outcrop vs. Wetland Seepage Niche", subtitle = sub_h, x = "Lithic Outcrop Index (0 to 1)", y = "Wetland Seepage Index (0 to 1, NWI/TWI)")
  } else empty_packera_panel_gg("D. Rock-Outcrop vs. Wetland Seepage Niche", "Lithic outcrop / wetland seepage\nindices unavailable in cohort", base_size = 10.6, text_size = 3.5)

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_05d <- if (exists("build_shared_taxon_legend_gg", mode = "function")) build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = grp_info$leg_title, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L)) else NULL
  mid_05d <- if (!is.null(leg_05d) && !is.null(ord_key_05d)) (leg_05d / ord_key_05d) + patchwork::plot_layout(heights = c(max(0.84, 0.30 * n_leg_rows), 0.28)) else if (!is.null(leg_05d)) leg_05d else ord_key_05d
  has_pw_free <- exists("free", envir = asNamespace("patchwork"), mode = "function")
  p_left_top <- if (has_pw_free) patchwork::free(p_geochem, type = "label", side = "lb") else p_geochem
  p_left_bot <- if (has_pw_free) patchwork::free(p_tern, type = "label", side = "l") else p_tern
  leg_h_05d <- 0.24 + 0.080 * n_leg_rows
  dyn_h <- max(12.2, 8.2 + 0.26 * length(active_present) + 0.22 * max(0L, n_leg_rows - 3L))
  top_row <- (p_left_top | p_lith) + patchwork::plot_layout(widths = c(0.95, 1.05))
  bot_row <- (p_left_bot | p_hydro) + patchwork::plot_layout(widths = c(0.88, 1.12))
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, ": Fine-Grain Geochemistry, Bedrock Lithology & Substrate Niche", bold_all = TRUE)
  } else "Fine-Grain Geochemistry, Bedrock Lithology, Soil Texture & Wetland Specialization"

  plate_05d <- (if (!is.null(mid_05d)) (top_row / mid_05d / bot_row) + patchwork::plot_layout(heights = c(1.06, leg_h_05d, 1.04)) else (top_row / bot_row)) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  save_packera_png_300(plate_05d, out_png, width = 14.8, height = dyn_h)
}

build_sdm_auc_cbi_scatter_gg <- function(perf_df) if (exists("build_sdm_auc_cbi_quadrant_05c", mode = "function")) build_sdm_auc_cbi_quadrant_05c(perf_df) else empty_packera_panel_gg("B. SDM Calibration", "Unavailable")
