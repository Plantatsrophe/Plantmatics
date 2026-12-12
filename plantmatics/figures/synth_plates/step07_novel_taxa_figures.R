if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07_novel_taxa_figures.R
# 300-DPI PNG-only 4-Panel Publication Plate for Independent Putative Novel Taxa
# Evaluation (`Figure_Novel_Taxa_Consensus_Evaluation.png`):
#   Panel A: Genus Morphospace (locked monograph palette + repelled labels)
#   Panel B: Regional Zoomed EPSG:5070 Albers Map + De-Stacked Diamonds + Inset
#   Panel C: Priority-Ordered 4-Stream Consensus Grid + ICN Parent/Sister Call
#   Panel D: Adaptive Phylogenomic Divergence (shaded gdi or n=1 pairwise dxy)
# Pure POSIX ERE compliant; zero double-ring Type confusion on sp. nov.
# ==============================================================================

if (!exists("theme_plantmatics_pub", mode = "function") || !exists("save_packera_png_300", mode = "function")) {
  for (.tp_n in c("plantmatics/figures/shared/theme_plantmatics_pub.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "theme_plantmatics_pub.R"))) {
    if (!is.na(.tp_n) && nzchar(.tp_n) && file.exists(.tp_n)) { source(.tp_n); break }
  }
}
if (!exists("build_global_projected_basemap_gg", mode = "function") && file.exists("plantmatics/figures/shared/basemap_global_adaptive.R")) {
  tryCatch(source("plantmatics/figures/shared/basemap_global_adaptive.R"), error = function(e) NULL)
}

.NOVEL_STREAM_PALETTE <- c("DIVERGENT" = "#6D28D9", "PARTIAL" = "#E69F00", "NESTED" = "#0072B2", "HYBRID" = "#D55E00", "MISSING" = "#F1F5F9")
.NOVEL_RANK_SHORT <- c("Recommended_New_Species" = "New Species", "Candidate_New_Species_Pending_DNA" = "Sp. (Pending DNA)", "Candidate_Allopolyploid_Species" = "Allopolyploid Sp.", "Recommended_Hybrid_or_Allopolyploid" = "Hybrid", "Putative_Triploid_Clone_or_Hybrid" = "Triploid Clone", "Recommended_Infraspecific_Variety" = "Variety (var. nov.)", "Conspecific_Synonym" = "Conspecific", "Indeterminate_Pending_Sampling" = "Indeterminate", "Provisional_Single_Stream_Pending_Evidence" = "Provisional (UCS)")
.NOVEL_RANK_PRIO <- c("Recommended_New_Species" = 9L, "Candidate_New_Species_Pending_DNA" = 8L, "Candidate_Allopolyploid_Species" = 7L, "Recommended_Hybrid_or_Allopolyploid" = 6L, "Putative_Triploid_Clone_or_Hybrid" = 5L, "Recommended_Infraspecific_Variety" = 4L, "Conspecific_Synonym" = 3L, "Indeterminate_Pending_Sampling" = 2L, "Provisional_Single_Stream_Pending_Evidence" = 1L)
.NOVEL_RANK_PALETTE <- c("New Species" = "#5B21B6", "Sp. (Pending DNA)" = "#7C3AED", "Allopolyploid Sp." = "#9D174D", "Hybrid" = "#B91C1C", "Triploid Clone" = "#BE123C", "Variety (var. nov.)" = "#0F766E", "Conspecific" = "#1E3A8A", "Indeterminate" = "#475569", "Provisional (UCS)" = "#9A3412")

.open_theme_nov <- function(base_size = 10.4) {
  theme_plantmatics_pub(base_size = base_size) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55))
}
.esc_pm_nov <- function(x) gsub('"', '\\"', gsub("\\\\", "\\\\\\\\", as.character(x), fixed = TRUE), fixed = TRUE)

.darken_for_text_nov <- function(hex_vec) {
  vapply(as.character(hex_vec), function(hx) {
    rgb_v <- tryCatch(grDevices::col2rgb(hx)[, 1L] / 255.0, error = function(e) c(0.1, 0.1, 0.1))
    lum <- 0.2126 * rgb_v[1L] + 0.7152 * rgb_v[2L] + 0.0722 * rgb_v[3L]
    if (lum > 0.44) { rgb_d <- pmax(0, pmin(1, rgb_v * (0.42 / lum))); return(grDevices::rgb(rgb_d[1L], rgb_d[2L], rgb_d[3L])) }
    hx
  }, character(1L), USE.NAMES = FALSE)
}

.order_novel_entities <- function(ent_df) {
  pr <- unname(.NOVEL_RANK_PRIO[as.character(ent_df$recommended_rank)]); pr[is.na(pr)] <- 1L
  nd <- if ("n_divergent_streams" %in% names(ent_df)) suppressWarnings(as.integer(ent_df$n_divergent_streams)) else rep(0L, nrow(ent_df))
  ne <- if ("n_evaluable_streams" %in% names(ent_df)) suppressWarnings(as.integer(ent_df$n_evaluable_streams)) else rep(0L, nrow(ent_df))
  nd[is.na(nd)] <- 0L; ne[is.na(ne)] <- 0L
  ent_df[order(-pr, -nd, -ne, as.character(ent_df$novel_entity_id)), , drop = FALSE]
}

.pick_morph_axes_nov <- function(df) {
  num_c <- function(cn) if (cn %in% names(df)) suppressWarnings(as.numeric(df[[cn]])) else rep(NA_real_, nrow(df))
  for (pr in list(list(x = "can1", y = "can2", xl = "Canonical Variate 1 (Can1)", yl = "Canonical Variate 2 (Can2)"), list(x = "PC1", y = "PC2", xl = "Morphometric EFA PC1", yl = "Morphometric EFA PC2"), list(x = "ECT_PC1", y = "ECT_PC2", xl = "Topological ECT PC1", yl = "Topological ECT PC2"))) {
    xv <- num_c(pr$x); yv <- num_c(pr$y)
    if (sum(is.finite(xv) & is.finite(yv)) >= 10L && isTRUE(stats::sd(xv, na.rm = TRUE) > 1e-6) && isTRUE(stats::sd(yv, na.rm = TRUE) > 1e-6)) return(list(x_col = pr$x, y_col = pr$y, mx = xv, my = yv, xl = pr$xl, yl = pr$yl))
  }
  list(x_col = "", y_col = "", mx = rep(NA_real_, nrow(df)), my = rep(NA_real_, nrow(df)), xl = "Morphospace Axis 1", yl = "Morphospace Axis 2")
}

.build_novel_panel_a_morph <- function(ref_df, nov_v_df, ent_df) {
  if (is.null(ref_df) || nrow(ref_df) < 5L) return(empty_packera_panel_gg("A. Candidate Morphospace vs. Congeners", "Insufficient reference morphometrics"))
  ax_r <- .pick_morph_axes_nov(ref_df); ref_df$mx <- ax_r$mx; ref_df$my <- ax_r$my
  ref_ok <- ref_df[is.finite(ref_df$mx) & is.finite(ref_df$my), , drop = FALSE]
  if (nrow(ref_ok) < 5L) return(empty_packera_panel_gg("A. Candidate Morphospace vs. Congeners", "No finite morphospace coordinates"))
  raw_f <- unique(c(as.character(ent_df$target_parent_or_sister), as.character(ent_df$morph_nearest_taxon), as.character(ent_df$reference_hint)))
  focus_sp <- intersect(unique(unlist(strsplit(raw_f[!is.na(raw_f) & nzchar(raw_f)], " x ", fixed = TRUE))), unique(as.character(ref_ok$species_standardized)))
  if (length(focus_sp) < 2L) focus_sp <- utils::head(names(sort(table(ref_ok$species_standardized), decreasing = TRUE)), 6L) else if (length(focus_sp) > 8L) focus_sp <- utils::head(focus_sp, 8L)

  nov_v_df$mx <- if (nzchar(ax_r$x_col) && (ax_r$x_col %in% names(nov_v_df))) suppressWarnings(as.numeric(nov_v_df[[ax_r$x_col]])) else rep(NA_real_, nrow(nov_v_df))
  nov_v_df$my <- if (nzchar(ax_r$y_col) && (ax_r$y_col %in% names(nov_v_df))) suppressWarnings(as.numeric(nov_v_df[[ax_r$y_col]])) else rep(NA_real_, nrow(nov_v_df))
  nov_ok <- nov_v_df[is.finite(nov_v_df$mx) & is.finite(nov_v_df$my), , drop = FALSE]
  nov_cent <- if (nrow(nov_ok) > 0L) do.call(rbind, lapply(split(nov_ok, nov_ok$novel_entity_id), function(dd) {
    if (nrow(dd) > 1L && ("morph_tier_source" %in% names(dd))) {
      mts_d <- tolower(trimws(as.character(dd$morph_tier_source))); bas_d <- is.na(mts_d) | !nzchar(mts_d) | !(mts_d %in% c("cauline_only_fallback", "transitional_passive"))
      if (any(bas_d)) dd <- dd[bas_d, , drop = FALSE]
    }
    data.frame(novel_entity_id = dd$novel_entity_id[1L], mx = stats::median(dd$mx, na.rm = TRUE), my = stats::median(dd$my, na.rm = TRUE), rank_short = unname(.NOVEL_RANK_SHORT[as.character(dd$recommended_rank[1L])]), stringsAsFactors = FALSE)
  })) else data.frame()
  if (nrow(nov_cent) > 0L) nov_cent$rank_short[is.na(nov_cent$rank_short)] <- "Provisional (UCS)"

  n_miss_m <- sum(ent_df$stream_morphology == "MISSING", na.rm = TRUE)
  pal_sp <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(focus_sp) else get_combinatorial_palette_r(focus_sp)
  pal_txt <- stats::setNames(.darken_for_text_nov(pal_sp), names(pal_sp))
  ref_foc <- ref_ok[ref_ok$species_standardized %in% focus_sp, , drop = FALSE]
  cent_sp <- do.call(rbind, lapply(focus_sp, function(tx) {
    dd <- ref_foc[ref_foc$species_standardized == tx, , drop = FALSE]; if (nrow(dd) == 0L) return(NULL)
    data.frame(grp_key = tx, mx = stats::median(dd$mx, na.rm = TRUE), my = stats::median(dd$my, na.rm = TRUE), lbl = abbreviate_icn_taxon(tx, abbreviate_genus = TRUE), stringsAsFactors = FALSE)
  }))

  p <- ggplot2::ggplot() + ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4) + ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4)
  if (nrow(ref_ok) >= 20L) p <- p + ggplot2::stat_density_2d(data = ref_ok, ggplot2::aes(x = .data$mx, y = .data$my), color = "#E2E8F0", linewidth = 0.32, bins = 6L, alpha = 0.75)
  for (tx in focus_sp) {
    dd <- ref_foc[ref_foc$species_standardized == tx, , drop = FALSE]
    if (nrow(dd) >= 8L && stats::sd(dd$mx) > 1e-6 && stats::sd(dd$my) > 1e-6) p <- p + ggplot2::stat_ellipse(data = dd, ggplot2::aes(x = .data$mx, y = .data$my), level = 0.50, type = "norm", color = pal_sp[[tx]], linewidth = 0.85, alpha = 0.88)
  }
  if (!is.null(cent_sp) && nrow(cent_sp) > 0L) p <- p + ggplot2::geom_point(data = cent_sp, ggplot2::aes(x = .data$mx, y = .data$my), color = pal_sp[cent_sp$grp_key], shape = 16L, size = 2.3, alpha = 0.90, show.legend = FALSE)
  ent_ranks_u <- unique(unname(.NOVEL_RANK_SHORT[as.character(ent_df$recommended_rank)]))
  ent_ranks_u[is.na(ent_ranks_u)] <- "Provisional (UCS)"
  ent_ranks_u <- intersect(names(.NOVEL_RANK_PALETTE), ent_ranks_u)
  rk_stub <- data.frame(mx = NA_real_, my = NA_real_, rank_short = factor(ent_ranks_u, levels = ent_ranks_u))
  if (nrow(nov_cent) > 0L) p <- p +
    ggplot2::geom_point(data = rk_stub, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$rank_short), shape = 23L, size = 3.8, stroke = 0.9, color = "#0F172A", na.rm = TRUE, show.legend = TRUE) +
    ggplot2::geom_point(data = nov_cent, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$rank_short), shape = 23L, size = 4.0, stroke = 0.95, color = "#0F172A", show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = .NOVEL_RANK_PALETTE, limits = ent_ranks_u, drop = FALSE, name = "Candidate Rank") +
    ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(shape = 23L, size = 3.6, color = "#0F172A")))
  joint_lbl <- rbind(if (!is.null(cent_sp) && nrow(cent_sp) > 0L) cent_sp[, c("grp_key", "mx", "my", "lbl"), drop = FALSE] else data.frame(), if (nrow(nov_cent) > 0L) data.frame(grp_key = nov_cent$novel_entity_id, mx = nov_cent$mx, my = nov_cent$my, lbl = nov_cent$novel_entity_id, stringsAsFactors = FALSE) else data.frame())
  joint_pal <- c(pal_txt, stats::setNames(rep("#0F172A", nrow(nov_cent)), nov_cent$novel_entity_id))
  if (nrow(joint_lbl) > 0L) p <- add_centroid_repel_labels_gg(p + ggplot2::scale_color_manual(values = joint_pal, guide = "none"), joint_lbl, "mx", "my", "lbl", color_col = "grp_key", size = 2.95)
  sub_a <- sprintf("50%% core ellipses of nearest congeners | Diamonds = novel entities (%d missing morphology)", as.integer(n_miss_m))
  p + .open_theme_nov(base_size = 10.4) + ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(size = 9.2, face = "bold"), legend.text = ggplot2::element_text(size = 8.9)) +
    ggplot2::labs(title = "A. Candidate Novel Taxa vs. Congener Morphospace", subtitle = sub_a, x = ax_r$xl, y = ax_r$yl)
}

.destack_map_points_nov <- function(e_proj, min_sep_m = 42000) {
  if (nrow(e_proj) < 2L) return(e_proj)
  mx <- as.numeric(e_proj$map_x); my <- as.numeric(e_proj$map_y); done <- logical(nrow(e_proj))
  for (i in seq_len(nrow(e_proj))) {
    if (done[i]) next
    grp <- which(!done & sqrt((mx - mx[i])^2 + (my - my[i])^2) < min_sep_m)
    if (length(grp) >= 2L) {
      ang <- seq(0, 2 * pi, length.out = length(grp) + 1L)[seq_along(grp)] + pi / 6
      mx[grp] <- mean(mx[grp]) + (min_sep_m * 0.72) * cos(ang); my[grp] <- mean(my[grp]) + (min_sep_m * 0.72) * sin(ang); done[grp] <- TRUE
    }
  }
  e_proj$map_x <- mx; e_proj$map_y <- my; e_proj
}

.build_novel_panel_b_map <- function(ref_df, ent_df) {
  lon_c <- if ("decimalLongitude" %in% names(ref_df)) "decimalLongitude" else "longitude"
  lat_c <- if ("decimalLatitude" %in% names(ref_df)) "decimalLatitude" else "latitude"
  ent_ok <- ent_df[is.finite(ent_df$decimalLatitude) & is.finite(ent_df$decimalLongitude), , drop = FALSE]
  if (nrow(ent_ok) == 0L) return(empty_packera_panel_gg("B. Candidate Entity Distribution", "No georeferenced candidate entities"))
  sis_taxa <- unique(unlist(strsplit(as.character(ent_ok$target_parent_or_sister), " x ", fixed = TRUE)))
  ref_map <- if (all(c(lon_c, lat_c) %in% names(ref_df))) {
    rf <- filter_map_occurrences_r(ref_df, lon_col = lon_c, lat_col = lat_c)$clean_df
    if (length(sis_taxa) > 0L) rf[rf$species_standardized %in% sis_taxa, , drop = FALSE] else rf
  } else data.frame()

  cand_lon_r <- range(ent_ok$decimalLongitude, na.rm = TRUE); cand_lat_r <- range(ent_ok$decimalLatitude, na.rm = TRUE)
  is_na_region <- (cand_lon_r[1L] >= -170.0 && cand_lon_r[2L] <= -50.0 && cand_lat_r[1L] >= 14.0 && cand_lat_r[2L] <= 75.0)
  if (is_na_region) {
    pad_lon <- max(5.6, 0.85 * diff(cand_lon_r)); pad_lat <- max(2.6, 0.42 * diff(cand_lat_r))
    vp_lon <- c(max(-105.0, cand_lon_r[1L] - pad_lon), min(-66.0, cand_lon_r[2L] + pad_lon))
    vp_lat <- c(max(25.0, cand_lat_r[1L] - pad_lat), min(49.0, cand_lat_r[2L] + pad_lat))
    m_ctx <- build_na_projected_basemap_gg(vp_lon, vp_lat); pm <- m_ctx$plot
    crs_sub <- "EPSG:5070 Albers"
  } else {
    m_ctx <- build_global_projected_basemap_gg(ent_ok$decimalLongitude, ent_ok$decimalLatitude); pm <- m_ctx$plot
    vp_lon <- m_ctx$crs_spec$xlim_ll; vp_lat <- m_ctx$crs_spec$ylim_ll
    crs_sub <- m_ctx$crs_spec$crs_label
  }
  proj_fn <- if (!is_na_region && exists("project_global_lonlat_points_r", mode = "function")) project_global_lonlat_points_r else project_lonlat_points_r
  if (nrow(ref_map) > 0L) {
    rlon <- suppressWarnings(as.numeric(ref_map[[lon_c]])); rlat <- suppressWarnings(as.numeric(ref_map[[lat_c]]))
    ref_vp <- ref_map[is.finite(rlon) & is.finite(rlat) & rlon >= (vp_lon[1L] - 2.0) & rlon <= (vp_lon[2L] + 2.0) & rlat >= (vp_lat[1L] - 2.0) & rlat <= (vp_lat[2L] + 2.0), , drop = FALSE]
    if (nrow(ref_vp) > 0L) {
      r_proj <- proj_fn(ref_vp, m_ctx, lon_col = lon_c, lat_col = lat_c)
      if (nrow(r_proj) > 1200L) r_proj <- r_proj[unique(round(seq(1L, nrow(r_proj), length.out = 1200L))), , drop = FALSE]
      pm <- pm + ggplot2::geom_point(data = r_proj, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 16L, size = 1.15, alpha = 0.28, color = "#64748B", inherit.aes = FALSE, show.legend = FALSE)
    }
  }
  e_proj <- .destack_map_points_nov(proj_fn(ent_ok, m_ctx, lon_col = "decimalLongitude", lat_col = "decimalLatitude"))
  e_proj$rank_short <- unname(.NOVEL_RANK_SHORT[as.character(e_proj$recommended_rank)]); e_proj$rank_short[is.na(e_proj$rank_short)] <- "Provisional (UCS)"
  e_proj$map_lbl <- ifelse(!is.na(e_proj$sympatric_context_flag) & as.logical(e_proj$sympatric_context_flag), paste0(e_proj$novel_entity_id, "*"), e_proj$novel_entity_id)
  pm <- pm +
    ggplot2::geom_point(data = e_proj, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 23L, size = 5.0, fill = "white", color = "white", alpha = 0.82, inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::geom_point(data = e_proj, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$rank_short), shape = 23L, size = 3.8, stroke = 0.92, color = "#0F172A", inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = .NOVEL_RANK_PALETTE)
  pm <- add_centroid_repel_labels_gg(pm, e_proj, "map_x", "map_y", "map_lbl", size = 2.85)
  p_out <- pm + theme_plantmatics_pub(base_size = 10.4) + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA)) +
    ggplot2::labs(title = "B. Candidate Localities & Sister Ranges", subtitle = sprintf("%s | Grey = sisters | * syntopic \u2264 5 km", crs_sub), x = NULL, y = NULL)
  p_out
}

.format_parent_tile_pm_nov <- function(rank_chr, target_chr) {
  tx_pm <- function(s) {
    s <- trimws(as.character(s)); if (is.na(s) || !nzchar(s) || s == "Unresolved_Congener") return('bold("Unresolved")')
    if (grepl(" x ", s, fixed = TRUE)) {
      pts <- vapply(strsplit(s, " x ", fixed = TRUE)[[1L]], function(z) sprintf('bolditalic("%s")', .esc_pm_nov(abbreviate_icn_taxon(trimws(z), abbreviate_genus = TRUE))), character(1L))
      return(sprintf('paste(%s)', paste(pts, collapse = ', bold(" \u00d7 "), ')))
    }
    sprintf('bolditalic("%s")', .esc_pm_nov(abbreviate_icn_taxon(s, abbreviate_genus = TRUE)))
  }
  vapply(seq_along(rank_chr), function(i) {
    rk <- as.character(rank_chr[i]); tp <- tx_pm(target_chr[i])
    if (identical(rk, "Recommended_Infraspecific_Variety")) return(sprintf('atop(%s, bold("var. nov."))', tp))
    if (identical(rk, "Recommended_Hybrid_or_Allopolyploid")) return(sprintf('atop(bold("Hybrid:"), %s)', tp))
    if (identical(rk, "Candidate_Allopolyploid_Species")) return(sprintf('atop(bold("Allopolyploid:"), %s)', tp))
    if (identical(rk, "Recommended_New_Species")) return(sprintf('atop(bold("New Species"), paste(bold("(sis: "), %s, bold(")")))', tp))
    if (identical(rk, "Candidate_New_Species_Pending_DNA")) return(sprintf('atop(bold("Cand. New Sp."), paste(bold("(cf. "), %s, bold(")")))', tp))
    if (identical(rk, "Putative_Triploid_Clone_or_Hybrid")) return(sprintf('atop(bold("Triploid Clone"), paste(bold("(cf. "), %s, bold(")")))', tp))
    if (identical(rk, "Conspecific_Synonym")) return(sprintf('atop(bold("Conspecific:"), %s)', tp))
    if (identical(rk, "Indeterminate_Pending_Sampling")) return(sprintf('atop(bold("Indeterminate"), paste(bold("(cf. "), %s, bold(")")))', tp))
    sprintf('atop(bold("Provisional"), paste(bold("(cf. "), %s, bold(")")))', tp)
  }, character(1L))
}

.build_novel_panel_c_grid <- function(ent_df) {
  if (is.null(ent_df) || nrow(ent_df) == 0L) return(empty_packera_panel_gg("C. 4-Stream Evidence Consensus Grid", "No candidate entities"))
  ent_df$row_lbl <- sprintf("%s (n=%d; %s)", ent_df$novel_entity_id, as.integer(ent_df$n_vouchers), as.character(ent_df$consensus_fraction))
  row_order <- rev(ent_df$row_lbl)
  col_specs <- list(c("1. Morph", "stream_morphology"), c("2. Eco", "stream_ecology"), c("3. Pheno", "stream_phenology"), c("4. Geno", "stream_phylogenomics"))
  tiles <- do.call(rbind, lapply(seq_along(col_specs), function(ci) {
    cs <- col_specs[[ci]]; vals <- as.character(ent_df[[cs[2L]]]); vals[is.na(vals) | !nzchar(vals)] <- "MISSING"
    short_txt <- ifelse(vals == "MISSING", "MISS", ifelse(vals == "DIVERGENT", "DIV", ifelse(vals == "HYBRID", "HYB", substr(vals, 1L, 4L))))
    data.frame(row_lbl = ent_df$row_lbl, x_pos = as.numeric(ci), tile_w = 0.92, status = vals, txt = short_txt, stringsAsFactors = FALSE)
  }))
  r_short <- unname(.NOVEL_RANK_SHORT[as.character(ent_df$recommended_rank)]); r_short[is.na(r_short)] <- "Provisional (UCS)"
  rank_tiles <- data.frame(row_lbl = ent_df$row_lbl, x_pos = 5.75, tile_w = 2.20, status = r_short, pm_txt = .format_parent_tile_pm_nov(ent_df$recommended_rank, ent_df$target_parent_or_sister), stringsAsFactors = FALSE)
  tiles$row_lbl <- factor(tiles$row_lbl, levels = row_order); rank_tiles$row_lbl <- factor(rank_tiles$row_lbl, levels = row_order)
  all_t <- rbind(tiles[, c("row_lbl", "x_pos", "tile_w", "status")], rank_tiles[, c("row_lbl", "x_pos", "tile_w", "status")])
  tiles$tcol <- ifelse(tiles$status == "MISSING", "#64748B", ifelse(tiles$status == "PARTIAL", "#0F172A", "#FFFFFF"))

  ggplot2::ggplot(all_t, ggplot2::aes(x = .data$x_pos, y = .data$row_lbl, fill = .data$status)) +
    ggplot2::geom_tile(ggplot2::aes(width = .data$tile_w), height = 0.88, color = "white", linewidth = 0.70) +
    ggplot2::geom_vline(xintercept = 4.56, color = "#0F172A", linewidth = 0.85) +
    ggplot2::geom_text(data = tiles, ggplot2::aes(x = .data$x_pos, y = .data$row_lbl, label = .data$txt, color = .data$tcol), size = 2.85, fontface = "bold", inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::geom_text(data = rank_tiles, ggplot2::aes(x = .data$x_pos, y = .data$row_lbl, label = .data$pm_txt), color = "#FFFFFF", size = 3.25, parse = TRUE, lineheight = 0.86, inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_x_continuous(breaks = c(1, 2, 3, 4, 5.75), labels = c("1. Morph", "2. Eco", "3. Pheno", "4. Geno", "5. Taxonomic Call & Parent/Sister"), expand = ggplot2::expansion(mult = c(0.02, 0.03))) +
    ggplot2::scale_fill_manual(values = c(.NOVEL_STREAM_PALETTE, .NOVEL_RANK_PALETTE), breaks = names(.NOVEL_STREAM_PALETTE), name = "Stream Verdict") +
    theme_plantmatics_pub(base_size = 10.4) +
    ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(size = 8.4), legend.position = "bottom", legend.title = ggplot2::element_text(size = 9.2, face = "bold"), legend.text = ggplot2::element_text(size = 8.9)) +
    ggplot2::labs(title = "C. Dynamic-Denominator 4-Stream Consensus & Parent/Sister Call", subtitle = "Scores divide strictly by evaluable streams (grey MISS = unmeasured, not NESTED); Col 5 names parent/sister", x = NULL, y = NULL)
}

.build_novel_panel_d_geno <- function(ent_df) {
  if (is.null(ent_df) || nrow(ent_df) == 0L) return(empty_packera_panel_gg("D. Phylogenomic & Cytotype Diagnostics", "No candidate entities"))
  d <- ent_df
  g_dir <- suppressWarnings(as.numeric(d$coalescent_gdi)); g_prx <- suppressWarnings(as.numeric(d$sister_theta_gdi_proxy))
  g_dxy <- if ("geno_d_xy" %in% names(d)) suppressWarnings(as.numeric(d$geno_d_xy)) else rep(NA_real_, nrow(d))
  has_seq <- as.character(d$stream_phylogenomics) != "MISSING"
  d$plot_gdi <- ifelse(is.finite(g_dir), g_dir, g_prx); d$entity_f <- factor(d$novel_entity_id, levels = rev(d$novel_entity_id))
  q12_n <- suppressWarnings(as.numeric(d$interspecific_ancestry_q12)); q12_s <- ifelse(is.finite(q12_n), sprintf("Q12=%.2f", q12_n), "Q12=NA")
  gsis_raw <- ifelse(!is.na(d$geno_sister_taxon) & nzchar(as.character(d$geno_sister_taxon)), abbreviate_icn_taxon(as.character(d$geno_sister_taxon), abbreviate_genus = TRUE), "")
  cy_s <- ifelse(!is.na(d$entity_cytotype) & nzchar(as.character(d$entity_cytotype)), sprintf("%s vs %s", d$entity_cytotype, ifelse(!is.na(d$sister_cytotype) & nzchar(as.character(d$sister_cytotype)), d$sister_cytotype, "?")), ifelse(!is.na(d$sister_cytotype) & nzchar(as.character(d$sister_cytotype)), sprintf("Cyto NA [ref %s]", d$sister_cytotype), "Cyto NA"))
  make_pm_anno <- function(pre_v, sis_v, tail_v) vapply(seq_along(pre_v), function(i) if (nzchar(sis_v[i])) sprintf('paste("%s vs ", italic("%s"), " (%s)")', .esc_pm_nov(pre_v[i]), .esc_pm_nov(sis_v[i]), .esc_pm_nov(tail_v[i])) else sprintf('"%s (%s)"', .esc_pm_nov(pre_v[i]), .esc_pm_nov(tail_v[i])), character(1L))

  if (!any(is.finite(d$plot_gdi)) && any(is.finite(g_dxy))) {
    d$dxy_v <- g_dxy; d$metric_grp <- factor(ifelse(is.finite(g_dxy), "Sequenced n = 1 (dxy; gdi pending)", "Unsequenced"), levels = c("Sequenced n = 1 (dxy; gdi pending)", "Unsequenced"))
    max_x <- max(g_dxy, na.rm = TRUE); seq_d <- d[is.finite(d$dxy_v), , drop = FALSE]; unq_d <- d[!is.finite(d$dxy_v), , drop = FALSE]
    if (nrow(seq_d) > 0L) { ii <- which(is.finite(d$dxy_v)); seq_d$pm <- make_pm_anno(sprintf("%.4f", seq_d$dxy_v), gsis_raw[ii], paste(q12_s[ii], cy_s[ii], sep = " | ")) }
    if (nrow(unq_d) > 0L) unq_d$lbl <- sprintf("Unsequenced | %s", cy_s[!is.finite(d$dxy_v)])
    p <- ggplot2::ggplot(d, ggplot2::aes(y = .data$entity_f))
    if (nrow(seq_d) > 0L) p <- p + ggplot2::geom_col(data = seq_d, ggplot2::aes(x = .data$dxy_v, fill = .data$metric_grp), width = 0.54, color = "#0F172A", linewidth = 0.35) + ggplot2::geom_text(data = seq_d, ggplot2::aes(x = .data$dxy_v + 0.03 * max_x, label = .data$pm), parse = TRUE, hjust = 0, size = 2.8, color = "#0F172A")
    if (nrow(unq_d) > 0L) p <- p + ggplot2::geom_label(data = unq_d, ggplot2::aes(x = 0.02 * max_x, label = .data$lbl, fill = .data$metric_grp), hjust = 0, size = 2.75, color = "#475569", linewidth = 0.30, key_glyph = "rect")
    return(p + ggplot2::scale_y_discrete(limits = levels(d$entity_f)) +
      ggplot2::scale_x_continuous(limits = c(0, max_x * 2.75), breaks = pretty(c(0, max_x * 1.15), n = 4L), expand = c(0.01, 0)) +
      ggplot2::scale_fill_manual(values = c("Sequenced n = 1 (dxy; gdi pending)" = "#0D9488", "Unsequenced" = "#F1F5F9"), drop = FALSE, name = "Genomic Status") +
      .open_theme_nov(base_size = 10.4) + ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(size = 9.2, face = "bold"), legend.text = ggplot2::element_text(size = 8.9)) +
      ggplot2::labs(title = "D. Phylogenomic Divergence & Cytotype Contrast", subtitle = "Coalescent gdi pending n \u2265 2 per entity | Showing nextRAD pairwise dxy, Q12 & cytotype", x = expression(paste("Pairwise nextRAD Divergence (", italic(d)[xy], ")")), y = NULL))
  }

  d$gdi_kind <- ifelse(is.finite(g_dir), "BPP / MSC gdi (n \u2265 2)", ifelse(is.finite(g_prx), "Sister-\u03b8 proxy (n = 1)", ifelse(has_seq, "Sequenced (n = 1; pending n \u2265 2)", "Unsequenced")))
  fin_d <- d[is.finite(d$plot_gdi), , drop = FALSE]; pend_d <- d[!is.finite(d$plot_gdi), , drop = FALSE]
  if (nrow(fin_d) > 0L) { ii <- which(is.finite(d$plot_gdi)); fin_d$pm <- make_pm_anno(sprintf("%.2f", fin_d$plot_gdi), gsis_raw[ii], paste(q12_s[ii], cy_s[ii], sep = " | ")) }
  if (nrow(pend_d) > 0L) { ip <- which(!is.finite(d$plot_gdi)); dxy_p <- ifelse(is.finite(g_dxy[ip]), sprintf("dxy=%.4f, ", g_dxy[ip]), ""); pend_d$anno <- ifelse(!has_seq[ip], sprintf("Unsequenced | %s", cy_s[ip]), sprintf("Pending n \u2265 2 (%s%s | %s)", dxy_p, q12_s[ip], cy_s[ip])) }
  p <- ggplot2::ggplot(d, ggplot2::aes(y = .data$entity_f)) +
    ggplot2::annotate("rect", xmin = 0.0, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = "#FEE2E2", alpha = 0.36) +
    ggplot2::annotate("rect", xmin = 0.20, xmax = 0.70, ymin = -Inf, ymax = Inf, fill = "#F1F5F9", alpha = 0.45) +
    ggplot2::annotate("rect", xmin = 0.70, xmax = 1.05, ymin = -Inf, ymax = Inf, fill = "#DCFCE7", alpha = 0.36) +
    ggplot2::geom_vline(xintercept = 0.20, linetype = "dashed", color = "#DC2626", linewidth = 0.55) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#059669", linewidth = 0.60)
  if (nrow(fin_d) > 0L) p <- p + ggplot2::geom_col(data = fin_d, ggplot2::aes(x = .data$plot_gdi, fill = .data$gdi_kind), width = 0.54, color = "#0F172A", linewidth = 0.32) + ggplot2::geom_text(data = fin_d, ggplot2::aes(x = .data$plot_gdi + 0.025, label = .data$pm), parse = TRUE, hjust = 0, size = 2.75, color = "#0F172A")
  if (nrow(pend_d) > 0L) p <- p + ggplot2::geom_label(data = pend_d, ggplot2::aes(x = 0.02, label = .data$anno, fill = .data$gdi_kind), hjust = 0, size = 2.65, color = "#0F172A", alpha = 0.94, linewidth = 0.32, key_glyph = "rect")
  p + ggplot2::scale_y_discrete(limits = levels(d$entity_f)) +
    ggplot2::scale_x_continuous(limits = c(0, 1.85), breaks = c(0, 0.20, 0.50, 0.70, 1.0)) +
    ggplot2::scale_fill_manual(values = c("BPP / MSC gdi (n \u2265 2)" = "#6D28D9", "Sister-\u03b8 proxy (n = 1)" = "#0D9488", "Sequenced (n = 1; pending n \u2265 2)" = "#FEF3C7", "Unsequenced" = "#F1F5F9"), name = "Divergence Metric") +
    .open_theme_nov(base_size = 10.4) + ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(size = 9.2, face = "bold"), legend.text = ggplot2::element_text(size = 8.8)) +
    ggplot2::labs(title = "D. Phylogenomic Divergence (gdi) & Cytotype Contrast", subtitle = "Zones: < 0.20 Conspecific | 0.20 to 0.70 Ambiguous | > 0.70 Distinct", x = "Genealogical Divergence Index (gdi or Sister-\u03b8 Proxy)", y = NULL)
}

render_novel_taxa_consensus_plate_png <- function(ref_df, nov_v_df, ent_df, out_png = "Figure_Novel_Taxa_Consensus_Evaluation.png", target_genus = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  if (is.null(ent_df) || !is.data.frame(ent_df) || nrow(ent_df) == 0L) return(invisible(""))
  ent_df <- .order_novel_entities(ent_df)
  eff_gen <- if (!is.null(target_genus) && nzchar(trimws(as.character(target_genus)))) {
    trimws(as.character(target_genus))
  } else if ("target_genus" %in% names(ent_df) && any(nzchar(trimws(as.character(ent_df$target_genus))), na.rm = TRUE)) {
    trimws(as.character(ent_df$target_genus[which(nzchar(trimws(as.character(ent_df$target_genus))))[1L]]))
  } else "Packera"
  pA <- .build_novel_panel_a_morph(ref_df, nov_v_df, ent_df); pB <- .build_novel_panel_b_map(ref_df, ent_df)
  pC <- .build_novel_panel_c_grid(ent_df); pD <- .build_novel_panel_d_geno(ent_df)
  has_pw_free <- exists("free", envir = asNamespace("patchwork"), mode = "function")
  pA_u <- if (has_pw_free) patchwork::free(pA, type = "panel", side = "l") else pA
  n_ent <- nrow(ent_df); n_v <- sum(as.integer(ent_df$n_vouchers), na.rm = TRUE)
  hdr_t <- bquote(bold(paste("Independent Putative Novel Taxa Evaluation (", bolditalic(.(eff_gen)), " sp. nov.; ", .(sprintf("N = %d Entities, %d Vouchers)", n_ent, n_v)))))
  plate <- (((pA_u | pB) + patchwork::plot_layout(widths = c(1.22, 1.0))) / ((pC | pD) + patchwork::plot_layout(widths = c(1.16, 1.0)))) +
    patchwork::plot_layout(heights = c(1.12, max(0.96, 0.56 + 0.08 * n_ent))) +
    patchwork::plot_annotation(title = hdr_t, subtitle = "Evaluated independently against purified congeners | Candidate vouchers are NOT published nomenclatural types (zero double-rings)",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.2), plot.subtitle = ggplot2::element_text(size = 10.0, color = "#374151")))
  save_packera_png_300(plate, out_png, width = 15.4, height = max(11.0, 7.8 + 0.38 * n_ent))
}
