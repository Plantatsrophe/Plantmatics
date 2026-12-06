# ==============================================================================
# Module: scripts/figures/step06_tier_figures.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Adaptive 300-DPI PNG-only 3-plate figure suite for Step 06 Tiers 2 to 4.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

for (.p6t in c("theme_packera_pub.R", "step06_tree_tanglegram_utils.R")) {
  for (.d6t in c("scripts/figures", "../figures", dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))))) {
    if (!is.na(.d6t) && nzchar(.d6t) && file.exists(file.path(.d6t, .p6t))) { source(file.path(.d6t, .p6t)); break }
  }
}

.tier_empty <- function(title_txt, msg_txt, sub_txt = NULL) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg_txt, size = 3.6, color = "#334155") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_packera_pub(base_size = 10.8) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = NULL, y = NULL)
}

.tier_tip_expr <- function(raw_lbl, focal_tx = "") {
  cl <- gsub("'", "", trimws(gsub("_", " ", as.character(raw_lbl))))
  is_f <- nzchar(focal_tx) && tolower(cl) == tolower(trimws(gsub("_", " ", focal_tx)))
  if (exists("promote_display_nothospecies_r", mode = "function")) cl <- promote_display_nothospecies_r(cl)
  tag <- if (is_f) " [FOCAL]" else ""
  if (grepl("^Packera[[:space:]]+\u00d7[[:space:]]*", cl)) {
    ep <- sub("^Packera[[:space:]]+\u00d7[[:space:]]*", "", cl)
    return(sprintf("paste(italic('P.'), ' \u00d7', italic('%s'), '%s')", ep, tag))
  }
  if (grepl("^Packera[[:space:]]+", cl)) {
    sh <- sub("^Packera[[:space:]]+", "P. ", cl)
    sprintf("paste(italic('%s'), '%s')", sh, tag)
  } else sprintf("'%s%s'", cl, tag)
}

.tier_phylo_gg <- function(tr, title_txt, sub_txt = NULL, xlab_txt = "Substitutions / Site", focal_tx = "", show_support = TRUE) {
  if (is.null(tr) || !inherits(tr, "phylo") || length(tr$tip.label) < 3L || !requireNamespace("ape", quietly = TRUE)) {
    return(.tier_empty(title_txt, "Fewer than 3 non-rogue tips staged for phylogeny", sub_txt))
  }
  tr_w <- if (exists(".midpoint_root_phylo_safe", mode = "function")) .midpoint_root_phylo_safe(tr) else tr
  tr_u <- ape::ladderize(tr_w, right = FALSE)
  nt <- length(tr_u$tip.label); tot <- nt + tr_u$Nnode; ord <- ape::reorder.phylo(tr_u, order = "cladewise")
  dx <- if (!is.null(tr_u$edge.length)) ape::node.depth.edgelength(tr_u) else {
    d <- numeric(tot); for (ei in seq_len(nrow(ord$edge))) d[ord$edge[ei, 2L]] <- d[ord$edge[ei, 1L]] + 1.0; d
  }
  yp <- numeric(tot); yp[ord$edge[ord$edge[, 2L] <= nt, 2L]] <- seq_len(nt)
  po <- ape::reorder.phylo(tr_u, order = "postorder"); pp <- unique(po$edge[, 1L])
  for (nd in pp) yp[nd] <- mean(yp[po$edge[po$edge[, 1L] == nd, 2L]])
  hs <- data.frame(x = dx[ord$edge[, 1L]], xend = dx[ord$edge[, 2L]], y = yp[ord$edge[, 2L]], yend = yp[ord$edge[, 2L]])
  vs <- do.call(rbind, lapply(pp, function(nd) { ch <- po$edge[po$edge[, 1L] == nd, 2L]; data.frame(x = dx[nd], xend = dx[nd], y = min(yp[ch]), yend = max(yp[ch])) }))
  tx_c <- trimws(gsub("_", " ", tr_u$tip.label))
  tdf <- data.frame(tip = tr_u$tip.label, taxon = tx_c, x = dx[seq_len(nt)], y = yp[seq_len(nt)],
                    expr = vapply(tx_c, .tier_tip_expr, character(1), focal_tx = focal_tx), stringsAsFactors = FALSE)
  mx <- max(c(tdf$x, 1e-4), na.rm = TRUE)
  unit_s <- if (grepl("Ma", xlab_txt)) "Ma" else "subst./site"
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = hs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_segment(data = vs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_point(data = tdf, ggplot2::aes(x = .data$x, y = .data$y, color = .data$taxon, shape = .data$taxon), size = 2.7, fill = NA, stroke = 0.95) +
    ggplot2::geom_text(data = tdf, ggplot2::aes(x = .data$x + 0.025 * mx, y = .data$y, label = .data$expr), parse = TRUE, hjust = 0, size = if (nt > 24L) 2.55 else 2.95, color = "#0F172A") +
    ggplot2::scale_color_manual(values = get_combinatorial_palette_r(tdf$taxon)) +
    ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(tdf$taxon)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.54))) +
    ggplot2::scale_y_continuous(limits = c(-0.2, nt + 0.6), expand = c(0.02, 0.02)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = NULL, y = NULL) +
    theme_packera_pub(base_size = 10.6) + ggplot2::theme(legend.position = "none")
  if (exists("add_phylo_support_and_scalebar_gg", mode = "function")) {
    p <- add_phylo_support_and_scalebar_gg(p, tr_u, dx, yp, nt, tot, mx, show_support = show_support, unit_lbl = unit_s)
  }
  p
}

.tier_pcoa_gg <- function(pco_df, title_txt, sub_txt = NULL) {
  if (!is.data.frame(pco_df) || nrow(pco_df) < 3L) return(.tier_empty(title_txt, "Insufficient distance pairs for ordination", sub_txt))
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()
  e1 <- if ("eig1" %in% names(pco_df)) sprintf("PCo1 (%.1f%%)", pco_df$eig1[1L]) else "PCo1"
  e2 <- if ("eig2" %in% names(pco_df)) sprintf("PCo2 (%.1f%%)", pco_df$eig2[1L]) else "PCo2"
  ggplot2::ggplot(pco_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2, color = .data$taxon, shape = .data$taxon)) +
    ggplot2::geom_point(size = 3.1, fill = NA, stroke = 1.1) +
    ggplot2::scale_color_manual(values = get_combinatorial_palette_r(pco_df$taxon), labels = lab_fn, name = "Taxon") +
    ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(pco_df$taxon), labels = lab_fn, name = "Taxon") +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = e1, y = e2) +
    theme_packera_pub(base_size = 10.6) + ggplot2::theme(legend.position = "right")
}

.tier_gdi_gg <- function(gdi_df, title_txt, sub_txt) {
  if (!is.data.frame(gdi_df) || nrow(gdi_df) == 0L || !any(is.finite(gdi_df$coalescent_gdi))) {
    return(.tier_empty(title_txt, "Coalescent gdi below multi-locus sample threshold", sub_txt))
  }
  gd <- gdi_df[is.finite(gdi_df$coalescent_gdi), , drop = FALSE]
  gd$taxon <- factor(gd$taxon, levels = gd$taxon[order(gd$coalescent_gdi)])
  gd$cls_clean <- gsub("_", " ", as.character(gd$gdi_classification))
  cls <- sort(unique(gd$cls_clean))
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()
  ggplot2::ggplot(gd, ggplot2::aes(x = .data$coalescent_gdi, y = .data$taxon, color = .data$cls_clean, shape = .data$cls_clean)) +
    ggplot2::annotate("rect", xmin = 0.0, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = "#FEE2E2", alpha = 0.36) +
    ggplot2::annotate("rect", xmin = 0.20, xmax = 0.70, ymin = -Inf, ymax = Inf, fill = "#F1F5F9", alpha = 0.45) +
    ggplot2::annotate("rect", xmin = 0.70, xmax = 1.02, ymin = -Inf, ymax = Inf, fill = "#DCFCE7", alpha = 0.36) +
    ggplot2::geom_vline(xintercept = 0.20, linetype = "dashed", color = "#DC2626", linewidth = 0.65) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#059669", linewidth = 0.65) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$gdi_ci_low, xend = .data$gdi_ci_high, y = .data$taxon, yend = .data$taxon), linewidth = 0.85) +
    ggplot2::geom_point(size = 3.1, stroke = 1.15, fill = NA) +
    ggplot2::scale_color_manual(values = get_combinatorial_palette_r(cls), name = "MSC Gate") +
    ggplot2::scale_shape_manual(values = stats::setNames(rep(c(1L, 2L, 5L, 0L), length.out = length(cls)), cls), name = "MSC Gate") +
    ggplot2::scale_y_discrete(labels = lab_fn) + ggplot2::scale_x_continuous(limits = c(0, 1.02), expand = c(0.01, 0.01)) +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = "Genealogical Divergence Index (gdi \u00b1 95% CI)", y = NULL) +
    theme_packera_pub(base_size = 10.6) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9.2))
}

.tier_cytology_gg <- function(cyto_rec, cyto_sum, active_taxa, title_txt) {
  df <- if (is.data.frame(cyto_rec) && nrow(cyto_rec) > 0L) cyto_rec else data.frame()
  if (nrow(df) > 0L && "sporophytic_2n" %in% names(df)) {
    df$val2n <- suppressWarnings(as.numeric(df$sporophytic_2n)); df <- df[is.finite(df$val2n), , drop = FALSE]
  } else df <- data.frame()
  if (nrow(df) == 0L && is.data.frame(cyto_sum) && nrow(cyto_sum) > 0L) {
    v2 <- suppressWarnings(as.numeric(cyto_sum$modal_sporophytic_2n)); ok <- is.finite(v2)
    if (any(ok)) df <- data.frame(species_standardized = cyto_sum$species_standardized[ok], val2n = v2[ok], ploidy_level = paste0(cyto_sum$modal_ploidy_level[ok], "x"), stringsAsFactors = FALSE)
  }
  if (nrow(df) == 0L) return(.tier_empty(title_txt, "No CCDB/ICNA chromosome counts staged in SQLite"))
  if (length(active_taxa) > 0L && any(df$species_standardized %in% active_taxa)) df <- df[df$species_standardized %in% active_taxa, , drop = FALSE]
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()
  pl_raw <- if ("ploidy_level" %in% names(df)) trimws(as.character(df$ploidy_level)) else as.character(round(df$val2n / 23))
  df$pl_lbl <- ifelse(grepl("^[0-9]+$", pl_raw), paste0(pl_raw, "x"), pl_raw)
  yr_2n <- range(df$val2n, na.rm = TRUE)
  yl_2n <- if (diff(yr_2n) < 2) c(yr_2n[1L] - 2, yr_2n[2L] + 2) else NULL
  ggplot2::ggplot(df, ggplot2::aes(x = .data$species_standardized, y = .data$val2n, color = .data$pl_lbl, shape = .data$pl_lbl)) +
    ggplot2::geom_point(size = 3.0, fill = NA, stroke = 1.05, position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 42L)) +
    ggplot2::scale_color_manual(values = get_combinatorial_palette_r(unique(df$pl_lbl)), name = "Ploidy") +
    ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(unique(df$pl_lbl)), name = "Ploidy") +
    ggplot2::scale_x_discrete(labels = lab_fn) +
    ggplot2::scale_y_continuous(limits = yl_2n, breaks = function(lim) unique(round(pretty(lim)))) +
    ggplot2::labs(title = title_txt, subtitle = sprintf("CCDB/ICNA SQLite records (n = %d)", nrow(df)), x = NULL, y = "Sporophytic Count (2n)") +
    theme_packera_pub(base_size = 10.6) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1, size = 9.0))
}

.tier_geo_map_gg <- function(geo_df, title_txt, sub_txt = NULL, color_col = "taxon") {
  if (!is.data.frame(geo_df) || nrow(geo_df) == 0L || !all(c("decimalLongitude", "decimalLatitude") %in% names(geo_df))) return(.tier_empty(title_txt, "Zero georeferenced coordinates staged", sub_txt))
  if (exists("filter_map_occurrences_r", mode = "function")) geo_df <- filter_map_occurrences_r(geo_df, lon_col = "decimalLongitude", lat_col = "decimalLatitude")$clean_df
  if (nrow(geo_df) == 0L) return(.tier_empty(title_txt, "Zero clean non-centroid coordinates staged", sub_txt))
  geo_df$lon <- suppressWarnings(as.numeric(geo_df$decimalLongitude)); geo_df$lat <- suppressWarnings(as.numeric(geo_df$decimalLatitude))
  geo_df <- geo_df[is.finite(geo_df$lon) & is.finite(geo_df$lat), , drop = FALSE]
  if (nrow(geo_df) == 0L) return(.tier_empty(title_txt, "Zero finite lon/lat points", sub_txt))
  grp <- if (color_col %in% names(geo_df)) gsub("_", " ", as.character(geo_df[[color_col]])) else rep("Voucher", nrow(geo_df))
  grp[is.na(grp) | !nzchar(grp)] <- "Unassigned"; geo_df$grp_col <- grp
  pal <- get_combinatorial_palette_r(unique(grp)); sh <- get_combinatorial_hollow_shapes_r(unique(grp))
  leg_nm <- humanize_trait_or_axis_label_r(color_col)
  if (exists("build_na_projected_basemap_gg", mode = "function") && exists("project_lonlat_points_r", mode = "function")) {
    ctx <- build_na_projected_basemap_gg(geo_df$lon, geo_df$lat, target_crs = 5070L)
    pts <- project_lonlat_points_r(geo_df, ctx, lon_col = "lon", lat_col = "lat")
    return(ctx$plot + ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$grp_col, shape = .data$grp_col), size = 2.8, fill = NA, stroke = 1.05, inherit.aes = FALSE) +
      ggplot2::scale_color_manual(values = pal, name = leg_nm) + ggplot2::scale_shape_manual(values = sh, name = leg_nm) +
      ggplot2::labs(title = title_txt, subtitle = sub_txt) + theme_packera_pub(base_size = 10.6) + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA)))
  }
  ggplot2::ggplot(geo_df, ggplot2::aes(x = .data$lon, y = .data$lat, color = .data$grp_col, shape = .data$grp_col)) +
    ggplot2::geom_point(size = 2.8, fill = NA, stroke = 1.05) + ggplot2::scale_color_manual(values = pal, name = leg_nm) + ggplot2::scale_shape_manual(values = sh, name = leg_nm) +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = "Longitude (\u00b0E)", y = "Latitude (\u00b0N)") + theme_packera_pub(base_size = 10.6)
}

.tier_phytop_gg <- function(conc_df, title_txt) {
  if (!is.data.frame(conc_df) || !all(c("public_phytop_ils_index", "public_phytop_ih_index") %in% names(conc_df))) return(.tier_empty(title_txt, "PhyTop ILS/IH conflict tables not staged"))
  ils <- suppressWarnings(as.numeric(conc_df$public_phytop_ils_index)); ih <- suppressWarnings(as.numeric(conc_df$public_phytop_ih_index))
  ok <- is.finite(ils) & is.finite(ih)
  if (!any(ok)) return(.tier_empty(title_txt, "No finite PhyTop ILS/IH indices matched"))
  df <- data.frame(taxon = conc_df$taxon[ok], ils = ils[ok], ih = ih[ok], lbl = abbreviate_icn_taxon(conc_df$taxon[ok], abbreviate_genus = TRUE), stringsAsFactors = FALSE)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$ils, y = .data$ih, color = .data$taxon, shape = .data$taxon)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#94A3B8") +
    ggplot2::geom_point(size = 3.1, fill = NA, stroke = 1.1) +
    ggplot2::scale_color_manual(values = get_combinatorial_palette_r(df$taxon), labels = icn_discrete_labeller(abbreviate_genus = TRUE), name = "Taxon") +
    ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(df$taxon), labels = icn_discrete_labeller(abbreviate_genus = TRUE), name = "Taxon") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.16)) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::labs(title = title_txt, x = "PhyTop ILS Index", y = "PhyTop Introgression Index (IH)") + theme_packera_pub(base_size = 10.6)
  if (nrow(df) <= 12L) p <- add_centroid_repel_labels_gg(p + ggplot2::theme(legend.position = "none"), df, "ils", "ih", "lbl", color_col = "taxon", size = 2.9)
  p
}

.run_tier_plate_jobs <- function(jobs) {
  if (exists("load_canonical_na_sf", mode = "function")) tryCatch(load_canonical_na_sf(5070L), error = function(e) NULL)
  nw <- if (exists("packera_mclapply", mode = "function") && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(length(jobs), length(jobs)) else 1L
  if (nw >= 2L) packera_mclapply(jobs, function(fn) fn(), mc.cores = nw) else lapply(jobs, function(fn) fn())
}

.render_tier2_plates <- function(fig_a, fig_b, fig_c, p, db_path, run_id) {
  foc <- p$focal_taxon %||% ""
  lab_icn <- icn_discrete_labeller(abbreviate_genus = TRUE)
  fn_a <- function() {
    has_pcoa <- is.data.frame(p$pco_df) && nrow(p$pco_df) >= 3L
    p6a_b <- .tier_phylo_gg(p$tree_primary, if (has_pcoa) "B. Pruned ASTRAL Nuclear Backbone (LPP)" else "A. Pruned ASTRAL Nuclear Backbone (LPP & Scale Bar)", sub_txt = "Filled black nodes \u2265 0.95 LPP | Slate nodes \u2265 0.70 LPP", focal_tx = foc)
    rf_sub <- if (is.finite(p$rf_norm)) sprintf("Nuclear-Plastome RF_norm = %.3f", p$rf_norm) else "Plastome reference topology"
    p6a_c <- .tier_phylo_gg(p$tree_secondary, if (has_pcoa) "C. Mirrored 111-Taxon Plastome Topology" else "B. Mirrored 111-Taxon Plastome Topology", sub_txt = rf_sub, focal_tx = foc)
    tile_df <- if (is.data.frame(p$concordance_df) && nrow(p$concordance_df) > 0L) {
      cdf <- p$concordance_df
      rbind(data.frame(taxon = cdf$taxon, stream = "Monophyletic Outgroup Sister", call = cdf$mo_nearest_sister, stringsAsFactors = FALSE),
            data.frame(taxon = cdf$taxon, stream = "ASTRAL-Pro3 Sister", call = cdf$astralpro_nearest_sister, stringsAsFactors = FALSE))
    } else data.frame()
    d_hdr <- if (has_pcoa) "D. Multi-Tree Sister & Cross-Modal Concordance" else "C. Multi-Tree Sister & Cross-Modal Concordance"
    p6a_d <- if (nrow(tile_df) > 0L) {
      tile_df$call[is.na(tile_df$call) | !nzchar(tile_df$call)] <- "Unlinked"
      ggplot2::ggplot(tile_df, ggplot2::aes(x = .data$stream, y = .data$taxon, fill = .data$call)) + ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) +
        ggplot2::scale_fill_manual(values = c(get_combinatorial_palette_r(setdiff(unique(tile_df$call), "Unlinked")), Unlinked = "#E2E8F0"), labels = lab_icn, name = "Nearest Sister") +
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = d_hdr, x = NULL, y = NULL) + theme_packera_pub(base_size = 10.6)
    } else .tier_empty(d_hdr, "No concordance rows")
    lay_a <- if (has_pcoa) ((.tier_pcoa_gg(p$pco_df, "A. Hyb-Seq Supermatrix Ordination (PCoA)") | p6a_b) / (p6a_c | p6a_d)) else ((p6a_b | p6a_c) / p6a_d) + patchwork::plot_layout(heights = c(1.25, 0.85))
    save_packera_png_300(lay_a + patchwork::plot_annotation(title = "Step 06 [Tier 2 - Public Hyb-Seq]: Phylogenomic Concordance & Backbone Topology", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_a, width = 15.2, height = 11.0, dpi = 300L)
  }
  fn_b <- function() {
    p6b_a <- .tier_phytop_gg(p$concordance_df, "A. PhyTop Conflict (ILS vs. Introgression)")
    p6b_b <- if (is.data.frame(p$svdq_df) && nrow(p$svdq_df) > 0L) {
      sd <- utils::head(p$svdq_df, 18L)
      ggplot2::ggplot(sd, ggplot2::aes(x = stats::reorder(.data$quartet_id, .data$quartet_support), y = .data$quartet_support)) +
        ggplot2::geom_point(shape = 1L, size = 3.0, stroke = 1.05, fill = NA, color = "#0072B2") +
        ggplot2::coord_flip() + ggplot2::labs(title = "B. SVDquartets Topology Support", x = "Quartet", y = "Quartet Support") + theme_packera_pub(base_size = 10.4)
    } else .tier_empty("B. SVDquartets Topology Support", "Fewer than 4 taxa for quartet scoring")
    p6b_c <- .tier_gdi_gg(p$gdi_df, "C. Hyb-Seq Coalescent Delimitation (gdi)", "Conspecific < 0.20 | Ambiguous 0.20 to 0.70 | Distinct > 0.70")
    p6b_d <- .tier_phylo_gg(p$reltime_tree, "D. Pruned RelTime Divergence Chronogram", xlab_txt = "Relative Divergence Time (Ma)", focal_tx = foc, show_support = FALSE)
    save_packera_png_300((p6b_a | p6b_b) / (p6b_c | p6b_d) + patchwork::plot_annotation(title = "Step 06 [Tier 2 - Public Hyb-Seq]: Reticulation, gdi & Divergence Timing", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_b, width = 15.2, height = 10.6, dpi = 300L)
  }
  fn_c <- function() {
    p6c_a <- if (is.data.frame(p$completeness_df) && nrow(p$completeness_df) > 0L) {
      ggplot2::ggplot(p$completeness_df, ggplot2::aes(x = .data$site_completeness, y = .data$informative_density, color = .data$taxon, shape = .data$taxon)) +
        ggplot2::geom_point(size = 3.0, fill = NA, stroke = 1.05) + ggplot2::scale_color_manual(values = get_combinatorial_palette_r(p$completeness_df$taxon)) +
        ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(p$completeness_df$taxon)) +
        ggplot2::labs(title = "A. Supermatrix Completeness vs. Informative Density", x = "Site Completeness", y = "Informative Density") + theme_packera_pub(base_size = 10.6) + ggplot2::theme(legend.position = "none")
    } else .tier_empty("A. Supermatrix Completeness", "Tree-derived Hyb-Seq supermatrix active")
    p6c_b <- if (is.data.frame(p$concordance_df) && nrow(p$concordance_df) > 0L) {
      cdf <- p$concordance_df
      m_df <- rbind(data.frame(taxon = cdf$taxon, tree = "Monophyletic Outgroup", present = ifelse(as.numeric(cdf$in_mo_backbone) > 0, "Present", "Absent"), stringsAsFactors = FALSE),
                    data.frame(taxon = cdf$taxon, tree = "ASTRAL-Pro3", present = ifelse(as.numeric(cdf$in_astralpro_backbone) > 0, "Present", "Absent"), stringsAsFactors = FALSE))
      ggplot2::ggplot(m_df, ggplot2::aes(x = .data$tree, y = .data$taxon, fill = .data$present)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) + ggplot2::scale_fill_manual(values = c("Absent" = "#E2E8F0", "Present" = "#009E73"), name = "Backbone") +
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "B. Nuclear-Plastome Cophylogeny Coverage", x = NULL, y = NULL) + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("B. Nuclear-Plastome Cophylogeny Coverage", "No concordance table")
    p6c_c <- if (is.data.frame(p$concordance_df) && any(is.finite(p$concordance_df$mo_astralpro_jaccard))) {
      jc <- p$concordance_df[is.finite(p$concordance_df$mo_astralpro_jaccard), , drop = FALSE]
      ggplot2::ggplot(jc, ggplot2::aes(x = stats::reorder(.data$taxon, .data$mo_astralpro_jaccard), y = .data$mo_astralpro_jaccard)) +
        ggplot2::geom_col(fill = "#0072B2", width = 0.65) + ggplot2::scale_x_discrete(labels = lab_icn) + ggplot2::coord_flip() +
        ggplot2::labs(title = "C. Multi-ASTRAL Neighbor Jaccard Stability", x = NULL, y = "Jaccard Similarity") + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("C. Multi-ASTRAL Neighbor Jaccard Stability", "Single nuclear backbone tree")
    p6c_d <- .tier_cytology_gg(p$cyto_records_df, p$cyto_summary_df, p$active_taxa, "D. CCDB/ICNA Sporophytic 2n & Ploidy Audit")
    save_packera_png_300((p6c_a | p6c_b) / (p6c_c | p6c_d) + patchwork::plot_annotation(title = "Step 06 [Tier 2 - Public Hyb-Seq]: Completeness, Cophylogeny & Cytotype Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_c, width = 15.2, height = 10.6, dpi = 300L)
  }
  .run_tier_plate_jobs(list(fn_a, fn_b, fn_c))
}

.render_tier3_plates <- function(fig_a, fig_b, fig_c, p, db_path, run_id) {
  foc <- p$focal_taxon %||% ""; lab_icn <- icn_discrete_labeller(abbreviate_genus = TRUE)
  fn_a <- function() {
    p6a_a <- .tier_pcoa_gg(p$pco_df, "A. Multi-Locus Pairwise Divergence PCoA")
    p6a_b <- .tier_phylo_gg(p$tree_primary, "B. Rooted nrITS/ETS BIONJ Gene Tree (B = 200)", focal_tx = foc)
    p6a_c <- .tier_phylo_gg(p$tree_secondary, "C. Plastid / waxy BIONJ Gene Tree (B = 200)", focal_tx = foc)
    p6a_d <- if (is.data.frame(p$monophyly_df) && nrow(p$monophyly_df) > 0L) {
      md <- p$monophyly_df; md$st <- gsub("_", " ", as.character(md$monophyly_status))
      ggplot2::ggplot(md, ggplot2::aes(x = .data$locus, y = .data$taxon, fill = .data$st)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(md$st)), name = "Monophyly") +
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "D. Locus Coverage & Monophyly Status", x = "Locus", y = NULL) + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("D. Locus Coverage & Monophyly Status", "No locus coverage table")
    save_packera_png_300((p6a_a | p6a_b) / (p6a_c | p6a_d) + patchwork::plot_annotation(title = "Step 06 [Tier 3 - Public Multi-Locus]: Gene Trees & Divergence PCoA", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_a, width = 15.2, height = 11.0, dpi = 300L)
  }
  fn_b <- function() {
    p6b_a <- if (is.data.frame(p$barcode_df) && nrow(p$barcode_df) > 0L) {
      ggplot2::ggplot(p$barcode_df, ggplot2::aes(x = .data$intra_pi, y = .data$min_inter_dxy, color = .data$locus, shape = .data$locus)) +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#94A3B8") +
        ggplot2::geom_point(size = 3.1, fill = NA, stroke = 1.05) + ggplot2::scale_color_manual(values = get_combinatorial_palette_r(unique(p$barcode_df$locus))) +
        ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(unique(p$barcode_df$locus))) +
        ggplot2::labs(title = "A. Barcode-Gap (Max Intra \u03c0 vs. Min Inter d_XY)", x = "Max Intraspecific \u03c0", y = "Min Interspecific d_XY") + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("A. Barcode-Gap Plot", "Insufficient pairwise distances")
    p6b_b <- if (is.data.frame(p$dxy_df) && nrow(p$dxy_df) > 0L) {
      ggplot2::ggplot(p$dxy_df, ggplot2::aes(x = .data$taxon_a, y = .data$taxon_b, fill = .data$mean_dxy)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.4) + ggplot2::scale_fill_gradient(low = "#F8FAFC", high = "#B91C1C", name = "d_XY") +
        ggplot2::scale_x_discrete(labels = lab_icn) + ggplot2::scale_y_discrete(labels = lab_icn) +
        ggplot2::labs(title = "B. Pairwise Taxon Mean Divergence (d_XY)", x = NULL, y = NULL) + theme_packera_pub(base_size = 10.4) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
    } else .tier_empty("B. Pairwise Taxon Mean d_XY", "Insufficient taxon pairs")
    p6b_c <- if (is.data.frame(p$barcode_df) && nrow(p$barcode_df) > 0L) {
      ggplot2::ggplot(p$barcode_df, ggplot2::aes(x = .data$locus, y = .data$exclusivity_rate, fill = .data$taxon)) +
        ggplot2::geom_col(position = "dodge") + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(p$barcode_df$taxon)), labels = lab_icn, name = "Taxon") +
        ggplot2::labs(title = "C. Per-Locus Sequence Exclusivity", x = "Locus", y = "Exclusivity") + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("C. Per-Locus Exclusivity", "No barcode summary")
    p6b_d <- .tier_geo_map_gg(p$geo_df, "D. Herbarium & Sequenced Cohort Geography")
    save_packera_png_300((p6b_a | p6b_b) / (p6b_c | p6b_d) + patchwork::plot_annotation(title = "Step 06 [Tier 3 - Public Multi-Locus]: Barcode Gap, d_XY & Geographic Scope", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_b, width = 15.2, height = 10.6, dpi = 300L)
  }
  fn_c <- function() {
    p6c_a <- if (is.data.frame(p$placement_df) && nrow(p$placement_df) > 0L) {
      ggplot2::ggplot(p$placement_df, ggplot2::aes(x = .data$n_shared_11mers, y = .data$kmer_containment, color = .data$locus, shape = .data$locus)) +
        ggplot2::geom_vline(xintercept = 80, linetype = "dashed", color = "#4B5563", linewidth = 0.55) +
        ggplot2::geom_hline(yintercept = 0.80, linetype = "dashed", color = "#009E73", linewidth = 0.55) +
        ggplot2::geom_hline(yintercept = 0.85, linetype = "dotted", color = "#0072B2", linewidth = 0.6) +
        ggplot2::geom_point(size = 3.0, fill = NA, stroke = 1.05) + ggplot2::scale_color_manual(values = get_combinatorial_palette_r(unique(p$placement_df$locus)), name = "Locus") +
        ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(unique(p$placement_df$locus)), name = "Locus") +
        ggplot2::labs(title = "A. 11-mer Containment QC & Rogue Audit", subtitle = "Gates: \u2265 80 11-mers | \u2265 0.80 cpDNA (dashed) / \u2265 0.85 ITS+waxy (dotted)", x = "Shared 11-mers", y = "11-mer Containment") + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("A. 11-mer Containment QC", "No placement rows")
    p6c_b <- if (is.data.frame(p$monophyly_df) && nrow(p$monophyly_df) > 0L) {
      md <- p$monophyly_df; md$st <- gsub("_", " ", as.character(md$monophyly_status))
      ggplot2::ggplot(md, ggplot2::aes(x = .data$locus, y = .data$taxon, fill = .data$st)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(md$st)), name = "Clade") +
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "B. Multi-Locus Clade Concordance", x = "Locus", y = NULL) + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("B. Multi-Locus Clade Concordance", "Single locus only")
    p6c_c <- if (is.data.frame(p$model_sel_df) && nrow(p$model_sel_df) > 0L && "bic_weight" %in% names(p$model_sel_df)) {
      ms <- p$model_sel_df
      ms$mod_lbl <- if ("model_name" %in% names(ms)) as.character(ms$model_name) else if ("model" %in% names(ms)) as.character(ms$model) else "JC69"
      ms$aln_lbl <- if ("alignment_name" %in% names(ms)) as.character(ms$alignment_name) else if ("alignment" %in% names(ms)) as.character(ms$alignment) else "Locus"
      ggplot2::ggplot(ms, ggplot2::aes(x = .data$mod_lbl, y = as.numeric(.data$bic_weight), fill = .data$aln_lbl)) +
        ggplot2::geom_col(position = "dodge") + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(ms$aln_lbl)), name = "Locus") +
        ggplot2::labs(title = "C. BIC Nucleotide Model Weights", x = "Substitution Model", y = "BIC Weight") + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("C. BIC Nucleotide Model Weights", "Model selection table unavailable")
    p6c_d <- .tier_cytology_gg(p$cyto_records_df, p$cyto_summary_df, p$active_taxa, "D. CCDB/ICNA Sporophytic 2n & Ploidy Audit")
    save_packera_png_300((p6c_a | p6c_b) / (p6c_c | p6c_d) + patchwork::plot_annotation(title = "Step 06 [Tier 3 - Public Multi-Locus]: QC, Model Weights & Cytotype Audit", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_c, width = 15.2, height = 10.6, dpi = 300L)
  }
  .run_tier_plate_jobs(list(fn_a, fn_b, fn_c))
}

.render_tier4_plates <- function(fig_a, fig_b, fig_c, p, db_path, run_id) {
  foc <- trimws(as.character(p$focal_taxon %||% "")); lab_icn <- icn_discrete_labeller(abbreviate_genus = TRUE)
  t4_hdr <- function(sfx) if (nzchar(foc) && exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("Step 06 [Tier 4 - Cytology & Gap]: ", foc, paste0(" (", sfx, ")"), bold_all = TRUE) else paste0("Step 06 [Tier 4 - Cytology & Sampling Gap]: ", sfx)
  fn_a <- function() {
    t4_p_a <- if (nzchar(foc) && exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("A. Neighbor Nuclear Backbone (Unsequenced: ", foc, ")", bold_all = TRUE) else sprintf("A. Neighbor Nuclear Backbone (Unsequenced: %s)", foc)
    p6a_a <- .tier_phylo_gg(p$tree_primary, t4_p_a, focal_tx = foc)
    p6a_b <- .tier_phylo_gg(p$tree_secondary, "B. Neighbor Plastome / Reference Topology", focal_tx = foc)
    p6a_c <- if (is.data.frame(p$gap_recs_df) && nrow(p$gap_recs_df) > 0L) {
      top_g <- utils::head(p$gap_recs_df, 12L); top_g$dt <- gsub("_", " ", as.character(top_g$determiner_tier))
      ggplot2::ggplot(top_g, ggplot2::aes(x = stats::reorder(.data$catalogNumber, .data$priority_score), y = .data$priority_score, fill = .data$dt)) +
        ggplot2::geom_col() + ggplot2::coord_flip() + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(top_g$dt)), name = "Authority Tier") +
        ggplot2::labs(title = "C. Top Ranked DNA Extraction Candidates (\u2265 1995)", x = "Voucher Barcode", y = "Priority Score") + theme_packera_pub(base_size = 10.4)
    } else .tier_empty("C. Top DNA Extraction Candidates", "No candidate vouchers \u2265 1995")
    p6a_d <- if (is.data.frame(p$coverage_matrix_df) && nrow(p$coverage_matrix_df) > 0L) {
      cm <- p$coverage_matrix_df; cm$mod_lbl <- gsub("_", " ", as.character(cm$modality))
      ggplot2::ggplot(cm, ggplot2::aes(x = .data$mod_lbl, y = .data$taxon, fill = .data$present_frac)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.4) + ggplot2::scale_fill_gradient(low = "#F1F5F9", high = "#0072B2", limits = c(0, 1), name = "Coverage") +
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "D. Complex Modality Coverage Matrix", x = "Modality", y = NULL) + theme_packera_pub(base_size = 10.4)
    } else .tier_empty("D. Complex Modality Coverage", "No coverage rows")
    save_packera_png_300((p6a_a | p6a_b) / (p6a_c | p6a_d) + patchwork::plot_annotation(title = t4_hdr("Extraction Priorities & Backbone Context"), theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_a, width = 15.2, height = 11.0, dpi = 300L)
  }
  fn_b <- function() {
    p6b_a <- .tier_phytop_gg(p$concordance_df, "A. Neighbor-Complex PhyTop Reticulation Context")
    p6b_b <- if (is.data.frame(p$morph_eco_dist_df) && nrow(p$morph_eco_dist_df) > 0L) {
      ggplot2::ggplot(p$morph_eco_dist_df, ggplot2::aes(x = .data$morph_dist, y = .data$eco_dist, color = .data$taxon, shape = .data$taxon)) +
        ggplot2::geom_point(size = 3.1, fill = NA, stroke = 1.1) + ggplot2::scale_color_manual(values = get_combinatorial_palette_r(p$morph_eco_dist_df$taxon), labels = lab_icn, name = "Taxon") +
        ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(p$morph_eco_dist_df$taxon), labels = lab_icn, name = "Taxon") +
        ggplot2::labs(title = "B. Step 04/05 Morphological vs. Ecological Affinity", x = "Morphometric Distance", y = "Edaphic Distance") + theme_packera_pub(base_size = 10.6)
    } else .tier_empty("B. Morphological vs. Ecological Affinity", "Step 04/05 tables unavailable")
    p6b_c <- .tier_geo_map_gg(p$gap_recs_df, "C. Recommended DNA-Sampling Vouchers Map", color_col = "determiner_tier")
    p6b_d <- if (is.data.frame(p$gap_recs_df) && nrow(p$gap_recs_df) > 0L && "institutionCode" %in% names(p$gap_recs_df)) {
      gr <- p$gap_recs_df; gr$dt <- gsub("_", " ", as.character(gr$determiner_tier))
      ggplot2::ggplot(gr, ggplot2::aes(x = .data$institutionCode, fill = .data$dt)) +
        ggplot2::geom_bar() + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(gr$dt)), name = "Authority Tier") +
        ggplot2::labs(title = "D. Herbarium Sampling Coverage", x = "Herbarium", y = "Candidate Sheets") + theme_packera_pub(base_size = 10.4)
    } else .tier_empty("D. Herbarium Sampling Coverage", "No candidate vouchers")
    save_packera_png_300((p6b_a | p6b_b) / (p6b_c | p6b_d) + patchwork::plot_annotation(title = t4_hdr("Phenotypic Affinity & Sampling Map"), theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_b, width = 15.2, height = 10.6, dpi = 300L)
  }
  fn_c <- function() {
    p6c_a <- .tier_cytology_gg(p$cyto_records_df, p$cyto_summary_df, p$active_taxa, "A. Complex Sporophytic 2n Distribution")
    p6c_b <- if (is.data.frame(p$cyto_records_df) && nrow(p$cyto_records_df) > 0L && "cytology_linkage_tier" %in% names(p$cyto_records_df)) {
      cr <- if (length(p$active_taxa) > 0L && any(p$cyto_records_df$species_standardized %in% p$active_taxa)) p$cyto_records_df[p$cyto_records_df$species_standardized %in% p$active_taxa, , drop = FALSE] else p$cyto_records_df
      cr$lt <- sub("^([C][0-9])[[:space:]]+", "\\1\n", gsub("_", " ", as.character(cr$cytology_linkage_tier)))
      tx_tab <- sort(table(cr$species_standardized), decreasing = TRUE)
      cr$tx_disp <- if (length(tx_tab) > 12L) ifelse(cr$species_standardized %in% names(tx_tab)[1:10], cr$species_standardized, "Other Packera spp.") else cr$species_standardized
      ggplot2::ggplot(cr, ggplot2::aes(x = .data$lt, fill = .data$tx_disp)) +
        ggplot2::geom_bar(width = 0.65) + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(cr$tx_disp)), labels = lab_icn, name = "Taxon") +
        ggplot2::labs(title = "B. C1/C2 Cytovoucher Linkage Summary", x = "Linkage Tier", y = "Records") + theme_packera_pub(base_size = 10.4) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8.6, lineheight = 0.92))
    } else .tier_empty("B. C1/C2 Cytovoucher Linkage Summary", "No cytovoucher linkage records")
    p6c_c <- .tier_geo_map_gg(p$cyto_records_df, "C. Georeferenced Cytotype Map (2x to 8x)", color_col = "ploidy_level")
    p6c_d <- if (is.data.frame(p$cyto_summary_df) && nrow(p$cyto_summary_df) >= 2L) {
      cs <- p$cyto_summary_df[p$cyto_summary_df$species_standardized %in% p$active_taxa, , drop = FALSE]
      if (nrow(cs) < 2L) cs <- utils::head(p$cyto_summary_df, 8L)
      mat_df <- expand.grid(tx_a = cs$species_standardized, tx_b = cs$species_standardized, stringsAsFactors = FALSE)
      pl_m <- stats::setNames(suppressWarnings(as.numeric(cs$modal_ploidy_level)), cs$species_standardized)
      mat_df$barrier <- ifelse(is.finite(pl_m[mat_df$tx_a]) & is.finite(pl_m[mat_df$tx_b]) & pl_m[mat_df$tx_a] != pl_m[mat_df$tx_b], "Ploidy Barrier", "Compatible")
      ggplot2::ggplot(mat_df, ggplot2::aes(x = .data$tx_a, y = .data$tx_b, fill = .data$barrier)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.4) + ggplot2::scale_fill_manual(values = c("Ploidy Barrier" = "#D55E00", "Compatible" = "#009E73"), name = "Cytotype") +
        ggplot2::scale_x_discrete(labels = lab_icn) + ggplot2::scale_y_discrete(labels = lab_icn) +
        ggplot2::labs(title = "D. Cytotype Reproductive Barrier Matrix", x = NULL, y = NULL) + theme_packera_pub(base_size = 10.2) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
    } else .tier_empty("D. Cytotype Reproductive Barrier Matrix", "Fewer than 2 taxa with modal ploidy")
    save_packera_png_300((p6c_a | p6c_b) / (p6c_c | p6c_d) + patchwork::plot_annotation(title = t4_hdr("Cytotype Barriers & Voucher Audit"), theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4))), fig_c, width = 15.2, height = 10.6, dpi = 300L)
  }
  .run_tier_plate_jobs(list(fn_a, fn_b, fn_c))
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L || (length(a) == 1L && is.na(a))) b else a

render_step06_tier_plates_png <- function(active_tier, fig_a, fig_b, fig_c, tier_payload, db_path = "", run_id = "canonical") {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PACKERA_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  for (fp in c(fig_a, fig_b, fig_c)) if (nzchar(fp)) dir.create(dirname(fp), recursive = TRUE, showWarnings = FALSE)
  if (identical(active_tier, "Tier_2_Public_HybSeq")) .render_tier2_plates(fig_a, fig_b, fig_c, tier_payload, db_path, run_id)
  else if (identical(active_tier, "Tier_3_Public_MultiLocus")) .render_tier3_plates(fig_a, fig_b, fig_c, tier_payload, db_path, run_id)
  else .render_tier4_plates(fig_a, fig_b, fig_c, tier_payload, db_path, run_id)
  invisible(list(fig_a = fig_a, fig_b = fig_b, fig_c = fig_c))
}
