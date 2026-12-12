# ==============================================================================
# Module: plantmatics/figures/eco_geno_plates/step06_tier_figures.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Adaptive 300-DPI PNG-only 3-plate figure suite for Step 06 Tiers 2 to 4.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists("pm_source", mode = "function") && file.exists("plantmatics/core/r_bridge/pm_source.R")) source("plantmatics/core/r_bridge/pm_source.R")
for (.p6t in c("theme_plantmatics_pub.R", "step06_tree_tanglegram_utils.R", "step06_reticulation_figures.R")) {
  if (exists("pm_source", mode = "function")) { pm_source(.p6t, optional = TRUE); next }
  for (.d6t in c("plantmatics/figures/shared", "plantmatics/figures/eco_geno_plates", dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))))) {
    if (!is.na(.d6t) && nzchar(.d6t) && file.exists(file.path(.d6t, .p6t))) { source(file.path(.d6t, .p6t)); break }
  }
}

.tier_empty <- function(title_txt, msg_txt, sub_txt = NULL) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg_txt, size = 3.6, color = "#334155") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_plantmatics_pub(base_size = 10.8) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = NULL, y = NULL)
}

.tier_plt_ttl <- function(pfx, foc, sfx, fb) {
  if (nzchar(foc) && exists("format_icn_title_expr", mode = "function")) format_icn_title_expr(pfx, foc, sfx, bold_all = TRUE) else fb
}
.tier_save <- function(plt, ttl, out_p, h = 11.2) {
  save_packera_png_300(plt + patchwork::plot_annotation(title = ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A"))), out_p, width = 15.2, height = h, dpi = 300L)
}
.tier_fixed_styles <- function(tx_vec) {
  u <- sort(unique(as.character(tx_vec[!is.na(tx_vec) & nzchar(tx_vec)])))
  sp <- u[grepl("^Packera[[:space:]]", u)]
  oth <- setdiff(u, sp)
  pal_sp <- if (length(sp) > 0L && exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp) else get_combinatorial_palette_r(sp)
  shp_sp <- if (length(sp) > 0L && exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp) else get_combinatorial_hollow_shapes_r(sp)
  pal_o <- if (length(oth) > 0L) stats::setNames(rep("#475569", length(oth)), oth) else character(0)
  shp_o <- if (length(oth) > 0L) stats::setNames(rep(1L, length(oth)), oth) else integer(0)
  list(pal = c(pal_sp, pal_o), shp = c(shp_sp, shp_o))
}

.tier_tip_expr <- function(raw_lbl, focal_tx = "") {
  cl <- gsub("'", "", trimws(gsub("_", " ", as.character(raw_lbl))))
  is_f <- nzchar(focal_tx) && tolower(cl) == tolower(trimws(gsub("_", " ", focal_tx)))
  if (exists("promote_display_nothospecies_r", mode = "function")) cl <- promote_display_nothospecies_r(cl)
  if (grepl("^Packera[[:space:]]+\u00d7[[:space:]]*", cl)) {
    ep <- sub("^Packera[[:space:]]+\u00d7[[:space:]]*", "", cl)
    return(if (is_f) sprintf("paste(bolditalic('P.'), ' \u00d7', bolditalic('%s'), bold(' [FOCAL]'))", ep) else sprintf("paste(italic('P.'), ' \u00d7', italic('%s'))", ep))
  }
  if (grepl("^Packera[[:space:]]+", cl)) {
    sh <- sub("^Packera[[:space:]]+", "P. ", cl)
    if (is_f) sprintf("paste(bolditalic('%s'), bold(' [FOCAL]'))", sh) else sprintf("italic('%s')", sh)
  } else if (grepl("^[A-Z][a-z]+[[:space:]]+[a-z][a-z-]+$", cl)) {
    if (is_f) sprintf("paste(bolditalic('%s'), bold(' [FOCAL]'))", cl) else sprintf("italic('%s')", cl)
  } else if (is_f) sprintf("bold('%s [FOCAL]')", cl) else sprintf("'%s'", cl)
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
  is_f_vec <- nzchar(focal_tx) & tolower(tx_c) == tolower(trimws(gsub("_", " ", focal_tx)))
  tdf <- data.frame(tip = tr_u$tip.label, taxon = tx_c, x = dx[seq_len(nt)], y = yp[seq_len(nt)], is_foc = is_f_vec,
                    expr = vapply(tx_c, .tier_tip_expr, character(1), focal_tx = focal_tx), stringsAsFactors = FALSE)
  st_t <- .tier_fixed_styles(tdf$taxon)
  mx <- max(c(tdf$x, 1e-4), na.rm = TRUE)
  unit_s <- if (grepl("Ma", xlab_txt)) "Ma" else if (grepl("CU|Coalescent", xlab_txt) || grepl("ASTRAL|Nuclear Backbone", paste(deparse(title_txt), collapse = " "))) "CU" else "subst./site"
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = hs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_segment(data = vs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_point(data = tdf, ggplot2::aes(x = .data$x, y = .data$y), shape = 16L, size = ifelse(tdf$is_foc, 4.4, 3.2), color = "white", alpha = 0.92) +
    ggplot2::geom_point(data = tdf, ggplot2::aes(x = .data$x, y = .data$y, color = .data$taxon, shape = .data$taxon), size = ifelse(tdf$is_foc, 3.5, 2.65), fill = NA, stroke = ifelse(tdf$is_foc, 1.35, 1.05)) +
    ggplot2::geom_text(data = tdf, ggplot2::aes(x = .data$x + 0.025 * mx, y = .data$y, label = .data$expr), parse = TRUE, hjust = 0, size = if (nt > 24L) 2.55 else 2.95, color = "#0F172A") +
    ggplot2::scale_color_manual(values = st_t$pal) + ggplot2::scale_shape_manual(values = st_t$shp) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.54))) +
    ggplot2::scale_y_continuous(limits = c(-0.2, nt + 0.6), expand = c(0.02, 0.02)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = NULL, y = NULL) +
    theme_plantmatics_pub(base_size = 10.6) + ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.8, color = "#475569"))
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
  st_p <- .tier_fixed_styles(pco_df$taxon)
  ggplot2::ggplot(pco_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2, color = .data$taxon, shape = .data$taxon)) +
    ggplot2::geom_point(size = 3.1, fill = NA, stroke = 1.2) +
    ggplot2::scale_color_manual(values = st_p$pal, labels = lab_fn, name = "Taxon (Fixed Key)") +
    ggplot2::scale_shape_manual(values = st_p$shp, labels = lab_fn, name = "Taxon (Fixed Key)") +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = e1, y = e2) +
    theme_plantmatics_pub(base_size = 10.6) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55), legend.position = "right")
}

.tier_gdi_gg <- function(gdi_df, title_txt, sub_txt = NULL, diag_lines = NULL) {
  .render_gdi_panel_06b(gdi_df, title_txt, empty_msg = "MSC gdi gated: single-tip Hyb-Seq backbone (n = 1/taxon)", diag_lines = diag_lines)
}

.tier_ploidy_styles <- function() {
  list(pal = c("2x" = "#0072B2", "3x" = "#D55E00", "4x" = "#009E73", "5x" = "#332288", "6x" = "#CC79A7", "8x" = "#E69F00", "Aneuploid" = "#64748B"),
       shp = c("2x" = 1L, "3x" = 2L, "4x" = 5L, "5x" = 4L, "6x" = 0L, "8x" = 6L, "Aneuploid" = 3L))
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
  pl_num <- if ("ploidy_level" %in% names(df)) suppressWarnings(as.integer(sub("x$", "", trimws(as.character(df$ploidy_level))))) else rep(NA_integer_, nrow(df))
  est_p <- round(df$val2n / 23.0)
  df$pl_lbl <- ifelse(is.finite(pl_num) & pl_num >= 2L, paste0(pl_num, "x"), ifelse(abs(df$val2n - est_p * 23.0) <= 4.0 & est_p %in% c(2, 3, 4, 6, 8), paste0(est_p, "x"), "Aneuploid"))
  st_pl <- .tier_ploidy_styles()
  lvls_p <- c(intersect(names(st_pl$pal), unique(df$pl_lbl)), setdiff(sort(unique(df$pl_lbl)), names(st_pl$pal)))
  df$pl_lbl <- factor(df$pl_lbl, levels = lvls_p)
  yr_2n <- range(df$val2n, na.rm = TRUE); yl_2n <- if (diff(yr_2n) < 2) c(yr_2n[1L] - 2, yr_2n[2L] + 2) else NULL
  ref_2n <- c(46, 92, 138, 184); ref_2n <- ref_2n[ref_2n >= yr_2n[1L] - 10 & ref_2n <= yr_2n[2L] + 10]
  p_cy <- ggplot2::ggplot(df, ggplot2::aes(x = .data$species_standardized, y = .data$val2n, color = .data$pl_lbl, shape = .data$pl_lbl))
  if (length(ref_2n) > 0L) p_cy <- p_cy + ggplot2::geom_hline(yintercept = ref_2n, linetype = "dotted", color = "#CBD5E1", linewidth = 0.50)
  p_cy +
    ggplot2::geom_point(size = 2.9, fill = NA, stroke = 1.15, position = ggplot2::position_jitter(width = 0.14, height = 0, seed = 42L)) +
    ggplot2::scale_color_manual(values = st_pl$pal[lvls_p], name = "Ploidy") +
    ggplot2::scale_shape_manual(values = st_pl$shp[lvls_p], name = "Ploidy") +
    ggplot2::scale_x_discrete(labels = lab_fn) +
    ggplot2::scale_y_continuous(limits = yl_2n, breaks = function(lim) unique(round(pretty(lim)))) +
    ggplot2::labs(title = title_txt, subtitle = sprintf("CCDB/ICNA SQLite records (n = %d; dotted lines = euploid 2n = 46, 92, 138, 184)", nrow(df)), x = NULL, y = "Sporophytic Count (2n)") +
    .theme_open_06b(base_size = 10.4) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 28, hjust = 1, size = 8.6))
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
  if (identical(color_col, "determiner_tier")) {
    pal <- c("Tier 1 Gold" = "#0072B2", "Tier 2 Silver" = "#D55E00", "Tier 3 Bronze" = "#64748B", "Unassigned" = "#94A3B8")
    sh <- c("Tier 1 Gold" = 1L, "Tier 2 Silver" = 2L, "Tier 3 Bronze" = 0L, "Unassigned" = 5L)
    leg_nm <- "Authority Tier"; lab_m <- ggplot2::waiver()
  } else if (identical(color_col, "taxon")) {
    st_m <- .tier_fixed_styles(unique(grp)); pal <- st_m$pal; sh <- st_m$shp; leg_nm <- "Taxon (Fixed Key)"
    lab_m <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()
  } else if (identical(color_col, "ploidy_level")) {
    st_pl <- .tier_ploidy_styles(); u_g <- intersect(names(st_pl$pal), unique(grp))
    pal <- st_pl$pal[u_g]; sh <- st_pl$shp[u_g]; leg_nm <- "Modal Ploidy"; lab_m <- ggplot2::waiver()
  } else {
    pal <- get_combinatorial_palette_r(unique(grp)); sh <- get_combinatorial_hollow_shapes_r(unique(grp))
    leg_nm <- humanize_trait_or_axis_label_r(color_col); lab_m <- ggplot2::waiver()
  }
  is_tight <- nrow(geo_df) >= 2L && max(diff(range(geo_df$lon)), diff(range(geo_df$lat))) < 0.25
  if (exists("build_na_projected_basemap_gg", mode = "function") && exists("project_lonlat_points_r", mode = "function")) {
    ctx <- build_na_projected_basemap_gg(geo_df$lon, geo_df$lat, target_crs = 5070L)
    pts <- project_lonlat_points_r(geo_df, ctx, lon_col = "lon", lat_col = "lat")
    pm <- ctx$plot +
      ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 16L, size = 4.0, color = "white", alpha = 0.85, inherit.aes = FALSE) +
      ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$grp_col, shape = .data$grp_col), size = 3.1, fill = NA, stroke = 1.20, inherit.aes = FALSE) +
      ggplot2::scale_color_manual(values = pal, labels = lab_m, name = leg_nm) + ggplot2::scale_shape_manual(values = sh, labels = lab_m, name = leg_nm) +
      ggplot2::labs(title = title_txt, subtitle = sub_txt) + theme_plantmatics_pub(base_size = 10.4) +
      ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA), plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569"))
    if (is_tight) {
      st_lbl <- if ("stateProvince" %in% names(geo_df) && any(nzchar(trimws(as.character(geo_df$stateProvince))))) paste0(trimws(as.character(geo_df$stateProvince[nzchar(trimws(as.character(geo_df$stateProvince)))][1L])), " locality") else "Single locality cluster"
      cx <- mean(pts$map_x, na.rm = TRUE); cy <- mean(pts$map_y, na.rm = TRUE)
      pm <- pm + ggplot2::annotate("label", x = cx, y = cy, label = sprintf("%s (n = %d sheets)", st_lbl, nrow(pts)), vjust = -1.15, size = 2.75, fontface = "bold", color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90), linewidth = 0.25)
    }
    return(pm)
  }
  ggplot2::ggplot(geo_df, ggplot2::aes(x = .data$lon, y = .data$lat, color = .data$grp_col, shape = .data$grp_col)) +
    ggplot2::geom_point(size = 2.9, fill = NA, stroke = 1.15) + ggplot2::scale_color_manual(values = pal, labels = lab_m, name = leg_nm) + ggplot2::scale_shape_manual(values = sh, labels = lab_m, name = leg_nm) +
    ggplot2::labs(title = title_txt, subtitle = sub_txt, x = "Longitude (\u00b0E)", y = "Latitude (\u00b0N)") + theme_plantmatics_pub(base_size = 10.4)
}

# Graphics devices (ragg/Cairo/grid) are non-fork-safe (.agents/rules/multithreading.md Section 2); render plates serially.
.run_tier_plate_jobs <- function(jobs) {
  if (exists("load_canonical_na_sf", mode = "function")) tryCatch(load_canonical_na_sf(5070L), error = function(e) NULL)
  lapply(jobs, function(fn) fn())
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
      mo_c <- ifelse(is.na(cdf$mo_nearest_sister) | !nzchar(trimws(as.character(cdf$mo_nearest_sister))), "Unlinked", trimws(as.character(cdf$mo_nearest_sister)))
      ap_c <- ifelse(is.na(cdf$astralpro_nearest_sister) | !nzchar(trimws(as.character(cdf$astralpro_nearest_sister))), "Unlinked", trimws(as.character(cdf$astralpro_nearest_sister)))
      st_row <- ifelse(mo_c == "Unlinked" & ap_c == "Unlinked", "Unlinked", ifelse(mo_c == ap_c, "Concordant Sister", "Discordant Sister"))
      rbind(data.frame(taxon = cdf$taxon, stream = "ASTRAL-Pro3 Sister", call = ap_c, status = ifelse(ap_c == "Unlinked", "Unlinked", st_row), stringsAsFactors = FALSE),
            data.frame(taxon = cdf$taxon, stream = "Monophyletic Outgroup Sister", call = mo_c, status = ifelse(mo_c == "Unlinked", "Unlinked", st_row), stringsAsFactors = FALSE))
    } else data.frame()
    d_hdr <- if (has_pcoa) "D. Multi-Tree Sister & Cross-Modal Concordance" else "C. Multi-Tree Sister & Cross-Modal Concordance"
    p6a_d <- if (nrow(tile_df) > 0L) {
      tx_all <- unique(as.character(tile_df$taxon))
      tx_ord <- c(sort(tx_all[grepl("^Packera[[:space:]]", tx_all)]), sort(tx_all[!grepl("^Packera[[:space:]]", tx_all)]))
      tile_df$taxon <- factor(tile_df$taxon, levels = rev(tx_ord))
      tile_df$lbl_c <- ifelse(tile_df$call == "Unlinked", "\u2014", gsub("([[:space:]])x([a-z])", "\\1\u00d7\\2", abbreviate_icn_taxon(tile_df$call, abbreviate_genus = TRUE)))
      tile_df$expr_c <- ifelse(tile_df$call == "Unlinked", "'\u2014'", format_icn_repel_plotmath_vec(tile_df$lbl_c, bold_all = FALSE))
      n_conc <- sum(tile_df$status == "Concordant Sister") / 2L; n_disc <- sum(tile_df$status == "Discordant Sister") / 2L
      ggplot2::ggplot(tile_df, ggplot2::aes(x = .data$stream, y = .data$taxon, fill = .data$status)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.55) +
        ggplot2::geom_text(ggplot2::aes(label = .data$expr_c), parse = TRUE, size = 2.85, color = "#0F172A") +
        ggplot2::scale_fill_manual(values = c("Concordant Sister" = "#CCFBF1", "Discordant Sister" = "#FEF3C7", "Unlinked" = "#F1F5F9"), name = "Backbone Agreement") +
        ggplot2::scale_y_discrete(labels = lab_icn) +
        ggplot2::labs(title = d_hdr, subtitle = sprintf("Direct nearest-sister calls across ASTRAL-Pro3 & Monophyletic Outgroup (%d concordant | %d discordant)", as.integer(n_conc), as.integer(n_disc)), x = NULL, y = NULL) +
        theme_plantmatics_pub(base_size = 10.4) +
        ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), legend.position = "bottom",
                       plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.8, color = "#475569"))
    } else .tier_empty(d_hdr, "No concordance rows")
    lay_a <- if (has_pcoa) ((.tier_pcoa_gg(p$pco_df, "A. Hyb-Seq Supermatrix Ordination (PCoA)") | p6a_b) / (p6a_c | p6a_d)) else ((p6a_b | p6a_c) / p6a_d) + patchwork::plot_layout(heights = c(1.18, 0.96))
    .tier_save(lay_a, .tier_plt_ttl("[Tier 2 - Public Hyb-Seq] ", foc, ": Phylogenomic Concordance & Backbone Topology", "[Tier 2 - Public Hyb-Seq] Phylogenomic Concordance & Backbone Topology"), fig_a, 11.4)
  }
  fn_b <- function() {
    p6b_a <- .tier_phytop_gg(p$concordance_df, "A. PhyTop Conflict (ILS vs. Introgression)", focal_tx = foc)
    p6b_b <- .tier_quartet_gg(p$svdq_df, focal_tx = foc)
    d_lines <- c(
      if (is.data.frame(p$svdq_df) && nrow(p$svdq_df) > 0L && "quartet_support" %in% names(p$svdq_df)) sprintf("Observed Hyb-Seq quartets: n = %d | Median qCF1 = %.3f", nrow(p$svdq_df), stats::median(suppressWarnings(as.numeric(p$svdq_df$quartet_support)), na.rm = TRUE)),
      if (is.data.frame(p$concordance_df) && "public_phytop_ils_index" %in% names(p$concordance_df)) sprintf("Backbone PhyTop median ILS = %.3f | Median IH = %.3f", stats::median(suppressWarnings(as.numeric(p$concordance_df$public_phytop_ils_index)), na.rm = TRUE), stats::median(suppressWarnings(as.numeric(p$concordance_df$public_phytop_ih_index)), na.rm = TRUE))
    )
    p6b_c <- .tier_gdi_gg(p$gdi_df, "C. Hyb-Seq Coalescent Delimitation (gdi)", diag_lines = d_lines)
    p6b_d <- .tier_phylo_gg(p$reltime_tree, "D. Pruned RelTime Divergence Chronogram", sub_txt = "Relative divergence time scale (Ma); fixed monograph taxon symbols", xlab_txt = "Relative Divergence Time (Ma)", focal_tx = foc, show_support = FALSE)
    .tier_save((p6b_a | p6b_b) / (p6b_c | p6b_d), .tier_plt_ttl("[Tier 2 - Public Hyb-Seq] ", foc, ": Reticulation, Quartet Support & Divergence Timing", "[Tier 2 - Public Hyb-Seq] Reticulation, Quartet Support & Divergence Timing"), fig_b)
  }
  fn_c <- function() {
    p6c_a <- if (is.data.frame(p$completeness_df) && nrow(p$completeness_df) > 0L) {
      st_c2 <- .tier_fixed_styles(p$completeness_df$taxon)
      ggplot2::ggplot(p$completeness_df, ggplot2::aes(x = .data$site_completeness, y = .data$informative_density, color = .data$taxon, shape = .data$taxon)) +
        ggplot2::geom_point(size = 3.1, fill = NA, stroke = 1.2) + ggplot2::scale_color_manual(values = st_c2$pal) + ggplot2::scale_shape_manual(values = st_c2$shp) +
        ggplot2::labs(title = "A. Supermatrix Completeness vs. Informative Density", x = "Site Completeness", y = "Informative Density") + .theme_open_06b(base_size = 10.4) + ggplot2::theme(legend.position = "none")
    } else if (is.data.frame(p$svdq_df) && nrow(p$svdq_df) > 0L && all(c("quartet_id", "n_gene_trees") %in% names(p$svdq_df))) {
      gt_rows <- do.call(rbind, lapply(seq_len(nrow(p$svdq_df)), function(i) data.frame(taxon = trimws(strsplit(as.character(p$svdq_df$quartet_id[i]), ";")[[1L]]), n_gt = suppressWarnings(as.numeric(p$svdq_df$n_gene_trees[i])), stringsAsFactors = FALSE)))
      gt_agg <- stats::aggregate(n_gt ~ taxon, data = gt_rows[is.finite(gt_rows$n_gt), , drop = FALSE], FUN = mean)
      st_gt <- .tier_fixed_styles(gt_agg$taxon)
      ggplot2::ggplot(gt_agg, ggplot2::aes(x = stats::reorder(.data$taxon, .data$n_gt), y = .data$n_gt, fill = .data$taxon)) +
        ggplot2::geom_col(width = 0.68, show.legend = FALSE) + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f", .data$n_gt)), hjust = -0.22, size = 2.75, fontface = "bold", color = "#0F172A") +
        ggplot2::coord_flip() + ggplot2::scale_fill_manual(values = st_gt$pal) + ggplot2::scale_x_discrete(labels = lab_icn) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
        ggplot2::labs(title = "A. Hyb-Seq Gene-Tree Recovery (ParaLoss-1272)", subtitle = "Mean shared gene trees per taxon across empirical quartets", x = NULL, y = "Mean Gene Trees per Quartet") + .theme_open_06b(base_size = 10.4)
    } else .tier_empty("A. Hyb-Seq Locus Completeness", "Tree-derived Hyb-Seq backbone active (no concatenated FASTA)")
    p6c_b <- if (is.data.frame(p$concordance_df) && nrow(p$concordance_df) > 0L) {
      cdf <- p$concordance_df
      pl_tips <- if (!is.null(p$tree_secondary) && inherits(p$tree_secondary, "phylo")) tolower(trimws(gsub("_", " ", p$tree_secondary$tip.label))) else character(0)
      m_df <- rbind(data.frame(taxon = cdf$taxon, tree = "Monophyletic Outgroup", present = ifelse(as.logical(cdf$in_mo_backbone), "Present", "Absent"), stringsAsFactors = FALSE),
                    data.frame(taxon = cdf$taxon, tree = "ASTRAL-Pro3", present = ifelse(as.logical(cdf$in_astralpro_backbone), "Present", "Absent"), stringsAsFactors = FALSE),
                    data.frame(taxon = cdf$taxon, tree = "Plastome 111", present = ifelse(tolower(trimws(cdf$taxon)) %in% pl_tips, "Present", "Absent"), stringsAsFactors = FALSE))
      tx_c <- unique(as.character(m_df$taxon))
      m_df$taxon <- factor(m_df$taxon, levels = rev(c(sort(tx_c[grepl("^Packera[[:space:]]", tx_c)]), sort(tx_c[!grepl("^Packera[[:space:]]", tx_c)]))))
      m_df$sym <- ifelse(m_df$present == "Present", "\u2713", "\u2014")
      ggplot2::ggplot(m_df, ggplot2::aes(x = .data$tree, y = .data$taxon, fill = .data$present)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.50) + ggplot2::geom_text(ggplot2::aes(label = .data$sym), size = 3.0, fontface = "bold", color = ifelse(m_df$present == "Present", "white", "#94A3B8")) +
        ggplot2::scale_fill_manual(values = c("Absent" = "#F1F5F9", "Present" = "#009E73"), name = "Backbone") +
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "B. Nuclear & Plastome Cophylogeny Coverage", subtitle = "Taxon representation across nuclear backbones & 111-taxon plastome", x = NULL, y = NULL) +
        theme_plantmatics_pub(base_size = 10.4) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569"))
    } else .tier_empty("B. Nuclear & Plastome Cophylogeny Coverage", "No concordance table")
    p6c_c <- if (is.data.frame(p$concordance_df) && any(is.finite(p$concordance_df$mo_astralpro_jaccard))) {
      jc <- p$concordance_df[is.finite(p$concordance_df$mo_astralpro_jaccard), , drop = FALSE]
      jc$is_foc <- nzchar(foc) & tolower(trimws(jc$taxon)) == tolower(trimws(foc))
      ggplot2::ggplot(jc, ggplot2::aes(x = stats::reorder(.data$taxon, .data$mo_astralpro_jaccard), y = .data$mo_astralpro_jaccard, fill = .data$is_foc)) +
        ggplot2::geom_col(width = 0.68, show.legend = FALSE) + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$mo_astralpro_jaccard)), hjust = -0.20, size = 2.75, fontface = "bold", color = "#0F172A") +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#009E73", "FALSE" = "#0072B2")) + ggplot2::scale_x_discrete(labels = lab_icn) +
        ggplot2::scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, by = 0.25), expand = c(0, 0)) + ggplot2::coord_flip() +
        ggplot2::labs(title = "C. Multi-ASTRAL Neighbor Jaccard Stability", subtitle = if (any(jc$is_foc)) "Nearest-neighbor agreement (MO vs. ASTRAL-Pro3; teal = focal taxon)" else "Nearest-neighbor agreement between MO & ASTRAL-Pro3 backbones", x = NULL, y = "Jaccard Similarity") + .theme_open_06b(base_size = 10.4)
    } else .tier_empty("C. Multi-ASTRAL Neighbor Jaccard Stability", "Single nuclear backbone tree")
    p6c_d <- .tier_cytology_gg(p$cyto_records_df, p$cyto_summary_df, p$active_taxa, "D. CCDB/ICNA Sporophytic 2n & Ploidy Audit")
    .tier_save((p6c_a | p6c_b) / (p6c_c | p6c_d), .tier_plt_ttl("[Tier 2 - Public Hyb-Seq] ", foc, ": Locus Recovery, Cophylogeny & Cytotype Audit", "[Tier 2 - Public Hyb-Seq] Locus Recovery, Cophylogeny & Cytotype Audit"), fig_c)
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
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "D. Locus Coverage & Monophyly Status", x = "Locus", y = NULL) + theme_plantmatics_pub(base_size = 10.6)
    } else .tier_empty("D. Locus Coverage & Monophyly Status", "No locus coverage table")
    .tier_save((p6a_a | p6a_b) / (p6a_c | p6a_d), .tier_plt_ttl("[Tier 3 - Public Multi-Locus] ", foc, ": Gene Trees & Divergence PCoA", "[Tier 3 - Public Multi-Locus] Gene Trees & Divergence PCoA"), fig_a, 11.0)
  }
  fn_b <- function() {
    p6b_a <- if (is.data.frame(p$barcode_df) && nrow(p$barcode_df) > 0L) {
      ggplot2::ggplot(p$barcode_df, ggplot2::aes(x = .data$intra_pi, y = .data$min_inter_dxy, color = .data$locus, shape = .data$locus)) +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#94A3B8") +
        ggplot2::geom_point(size = 3.1, fill = NA, stroke = 1.15) + ggplot2::scale_color_manual(values = get_combinatorial_palette_r(unique(p$barcode_df$locus)), name = "Locus") +
        ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(unique(p$barcode_df$locus)), name = "Locus") +
        ggplot2::labs(title = "A. Barcode-Gap (Max Intra \u03c0 vs. Min Inter d_XY)", x = "Max Intraspecific \u03c0", y = "Min Interspecific d_XY") + .theme_open_06b(base_size = 10.4)
    } else .tier_empty("A. Barcode-Gap Plot", "Insufficient pairwise distances")
    p6b_b <- if (is.data.frame(p$dxy_df) && nrow(p$dxy_df) > 0L) {
      dx <- p$dxy_df; dx$lbl <- sprintf("%.3f", as.numeric(dx$mean_dxy))
      ggplot2::ggplot(dx, ggplot2::aes(x = .data$taxon_a, y = .data$taxon_b, fill = .data$mean_dxy)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) + ggplot2::geom_text(ggplot2::aes(label = .data$lbl), size = 2.6, color = ifelse(dx$mean_dxy > 0.5 * max(dx$mean_dxy, na.rm = TRUE), "white", "#0F172A")) +
        ggplot2::scale_fill_gradient(low = "#F8FAFC", high = "#0072B2", name = "d_XY") +
        ggplot2::scale_x_discrete(labels = lab_icn) + ggplot2::scale_y_discrete(labels = lab_icn) +
        ggplot2::labs(title = "B. Pairwise Taxon Mean Divergence (d_XY)", x = NULL, y = NULL) + theme_plantmatics_pub(base_size = 10.4) +
        ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
    } else .tier_empty("B. Pairwise Taxon Mean d_XY", "Insufficient taxon pairs")
    p6b_c <- if (is.data.frame(p$barcode_df) && nrow(p$barcode_df) > 0L) {
      st_b3 <- .tier_fixed_styles(p$barcode_df$taxon)
      ggplot2::ggplot(p$barcode_df, ggplot2::aes(x = .data$locus, y = .data$exclusivity_rate, fill = .data$taxon)) +
        ggplot2::geom_col(position = "dodge") + ggplot2::scale_fill_manual(values = st_b3$pal, labels = lab_icn, name = "Taxon (Fixed Key)") +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.10))) +
        ggplot2::labs(title = "C. Per-Locus Sequence Exclusivity", x = "Locus", y = "Exclusivity") + .theme_open_06b(base_size = 10.4)
    } else .tier_empty("C. Per-Locus Exclusivity", "No barcode summary")
    p6b_d <- .tier_geo_map_gg(p$geo_df, "D. Herbarium & Sequenced Cohort Geography", color_col = "taxon")
    .tier_save((p6b_a | p6b_b) / (p6b_c | p6b_d), .tier_plt_ttl("[Tier 3 - Public Multi-Locus] ", foc, ": Barcode Gap, d_XY & Geographic Scope", "[Tier 3 - Public Multi-Locus] Barcode Gap, d_XY & Geographic Scope"), fig_b, 11.0)
  }
  fn_c <- function() {
    p6c_a <- if (is.data.frame(p$placement_df) && nrow(p$placement_df) > 0L) {
      ggplot2::ggplot(p$placement_df, ggplot2::aes(x = .data$n_shared_11mers, y = .data$kmer_containment, color = .data$locus, shape = .data$locus)) +
        ggplot2::geom_vline(xintercept = 80, linetype = "dashed", color = "#4B5563", linewidth = 0.55) +
        ggplot2::geom_hline(yintercept = 0.80, linetype = "dashed", color = "#009E73", linewidth = 0.55) +
        ggplot2::geom_hline(yintercept = 0.85, linetype = "dotted", color = "#0072B2", linewidth = 0.6) +
        ggplot2::geom_point(size = 3.0, fill = NA, stroke = 1.05) + ggplot2::scale_color_manual(values = get_combinatorial_palette_r(unique(p$placement_df$locus)), name = "Locus") +
        ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(unique(p$placement_df$locus)), name = "Locus") +
        ggplot2::labs(title = "A. 11-mer Containment QC & Rogue Audit", subtitle = "Gates: \u2265 80 11-mers | \u2265 0.80 cpDNA (dashed) / \u2265 0.85 ITS+waxy (dotted)", x = "Shared 11-mers", y = "11-mer Containment") + .theme_open_06b(base_size = 10.4)
    } else .tier_empty("A. 11-mer Containment QC", "No placement rows")
    p6c_b <- if (is.data.frame(p$monophyly_df) && nrow(p$monophyly_df) > 0L) {
      md <- p$monophyly_df; md$st <- gsub("_", " ", as.character(md$monophyly_status))
      ggplot2::ggplot(md, ggplot2::aes(x = .data$locus, y = .data$taxon, fill = .data$st)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(md$st)), name = "Clade") +
        ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "B. Multi-Locus Clade Concordance", x = "Locus", y = NULL) + theme_plantmatics_pub(base_size = 10.4) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank())
    } else .tier_empty("B. Multi-Locus Clade Concordance", "Single locus only")
    p6c_c <- if (is.data.frame(p$model_sel_df) && nrow(p$model_sel_df) > 0L && "bic_weight" %in% names(p$model_sel_df)) {
      ms <- p$model_sel_df
      ms$mod_lbl <- if ("model_name" %in% names(ms)) as.character(ms$model_name) else if ("model" %in% names(ms)) as.character(ms$model) else "JC69"
      ms$aln_lbl <- if ("alignment_name" %in% names(ms)) as.character(ms$alignment_name) else if ("alignment" %in% names(ms)) as.character(ms$alignment) else "Locus"
      ggplot2::ggplot(ms, ggplot2::aes(x = .data$mod_lbl, y = as.numeric(.data$bic_weight), fill = .data$aln_lbl)) +
        ggplot2::geom_col(position = "dodge") + ggplot2::scale_fill_manual(values = get_combinatorial_palette_r(unique(ms$aln_lbl)), name = "Locus") +
        ggplot2::labs(title = "C. BIC Nucleotide Model Weights", x = "Substitution Model", y = "BIC Weight") + .theme_open_06b(base_size = 10.4)
    } else .tier_empty("C. BIC Nucleotide Model Weights", "Model selection table unavailable")
    p6c_d <- .tier_cytology_gg(p$cyto_records_df, p$cyto_summary_df, p$active_taxa, "D. CCDB/ICNA Sporophytic 2n & Ploidy Audit")
    .tier_save((p6c_a | p6c_b) / (p6c_c | p6c_d), .tier_plt_ttl("[Tier 3 - Public Multi-Locus] ", foc, ": QC, Model Weights & Cytotype Audit", "[Tier 3 - Public Multi-Locus] QC, Model Weights & Cytotype Audit"), fig_c, 11.0)
  }
  .run_tier_plate_jobs(list(fn_a, fn_b, fn_c))
}

.render_tier4_plates <- function(fig_a, fig_b, fig_c, p, db_path, run_id) {
  foc <- trimws(as.character(p$focal_taxon %||% "")); lab_icn <- icn_discrete_labeller(abbreviate_genus = TRUE)
  fn_a <- function() {
    t4_p_a <- .tier_plt_ttl("A. Neighbor Nuclear Backbone (Absent from Backbone: ", foc, ")", sprintf("A. Neighbor Nuclear Backbone (Absent from Backbone: %s)", foc))
    p6a_a <- .tier_phylo_gg(p$tree_primary, t4_p_a, xlab_txt = "Coalescent Units (CU)", focal_tx = foc)
    p6a_b <- .tier_phylo_gg(p$tree_secondary, "B. Neighbor Plastome / Reference Topology", focal_tx = foc)
    p6a_c <- if (is.data.frame(p$gap_recs_df) && nrow(p$gap_recs_df) > 0L) {
      top_g <- utils::head(p$gap_recs_df, 12L); top_g$dt <- gsub("_", " ", as.character(top_g$determiner_tier))
      ggplot2::ggplot(top_g, ggplot2::aes(x = stats::reorder(.data$catalogNumber, .data$priority_score), y = .data$priority_score, fill = .data$dt)) +
        ggplot2::geom_col(width = if (nrow(top_g) <= 5L) 0.56 else 0.72) + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f", .data$priority_score)), hjust = -0.20, size = 2.95, fontface = "bold", color = "#0F172A") +
        ggplot2::coord_flip() + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.14))) +
        ggplot2::scale_fill_manual(values = c("Tier 1 Gold" = "#0072B2", "Tier 2 Silver" = "#D55E00", "Tier 3 Bronze" = "#94A3B8"), name = "Authority Tier") +
        ggplot2::labs(title = "C. Top Ranked DNA Extraction Candidates (>= 1995)", x = "Voucher Barcode", y = "Priority Score") +
        theme_plantmatics_pub(base_size = 10.4) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55), plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"))
    } else .tier_empty("C. Top DNA Extraction Candidates", "No candidate vouchers >= 1995")
    p6a_d <- if (is.data.frame(p$coverage_matrix_df) && nrow(p$coverage_matrix_df) > 0L) {
      cm <- p$coverage_matrix_df; cm$mod_lbl <- gsub("_", " ", as.character(cm$modality)); pv <- suppressWarnings(as.numeric(cm$present_frac))
      tx_cm <- unique(as.character(cm$taxon))
      cm$taxon <- factor(cm$taxon, levels = rev(c(sort(tx_cm[grepl("^Packera[[:space:]]", tx_cm)]), sort(tx_cm[!grepl("^Packera[[:space:]]", tx_cm)]))))
      is_bin <- all(is.finite(pv) & (abs(pv) < 1e-6 | abs(pv - 1.0) < 1e-6))
      if (is_bin) {
        cm$st <- ifelse(pv >= 0.5, "Present", "Missing"); cm$sym <- ifelse(pv >= 0.5, "\u2713", "\u2014")
        ggplot2::ggplot(cm, ggplot2::aes(x = .data$mod_lbl, y = .data$taxon, fill = .data$st)) +
          ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.50) +
          ggplot2::geom_text(ggplot2::aes(label = .data$sym), size = 3.2, fontface = "bold", color = ifelse(cm$st == "Present", "white", "#94A3B8")) +
          ggplot2::scale_fill_manual(values = c("Present" = "#0072B2", "Missing" = "#F1F5F9"), name = "Data Staged") +
          ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "D. Complex Modality Coverage Matrix", x = "Modality", y = NULL) +
          theme_plantmatics_pub(base_size = 10.4) + ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"))
      } else {
        ggplot2::ggplot(cm, ggplot2::aes(x = .data$mod_lbl, y = .data$taxon, fill = .data$present_frac)) +
          ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) + ggplot2::scale_fill_gradient(low = "#F1F5F9", high = "#0072B2", limits = c(0, 1), name = "Coverage") +
          ggplot2::scale_y_discrete(labels = lab_icn) + ggplot2::labs(title = "D. Complex Modality Coverage Matrix", x = "Modality", y = NULL) +
          theme_plantmatics_pub(base_size = 10.4) + ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.line = ggplot2::element_blank())
      }
    } else .tier_empty("D. Complex Modality Coverage", "No coverage rows")
    .tier_save((p6a_a | p6a_b) / (p6a_c | p6a_d), .tier_plt_ttl("[Tier 4 - Cytology & Gap] ", foc, ": Extraction Priorities & Backbone Context", "[Tier 4 - Cytology & Sampling Gap] Extraction Priorities & Backbone Context"), fig_a, 11.0)
  }
  fn_b <- function() {
    p6b_a <- .tier_phytop_gg(p$concordance_df, "A. Neighbor-Complex PhyTop Reticulation Context", focal_tx = foc)
    p6b_b <- .tier_morph_eco_gg(p$morph_eco_dist_df, "B. Step 04/05 Morphological vs. Ecological Affinity", focal_tx = foc)
    p6b_c <- .tier_geo_map_gg(p$gap_recs_df, "C. Recommended DNA-Sampling Vouchers Map", sub_txt = "Priority vouchers >= 1995 screened for clean coordinates", color_col = "determiner_tier")
    p6b_d <- if (is.data.frame(p$gap_recs_df) && nrow(p$gap_recs_df) > 0L && "institutionCode" %in% names(p$gap_recs_df)) {
      gr <- p$gap_recs_df; gr$dt <- gsub("_", " ", as.character(gr$determiner_tier))
      tot_i <- stats::aggregate(list(n = rep(1L, nrow(gr))), by = list(institutionCode = gr$institutionCode), FUN = sum)
      ggplot2::ggplot(gr, ggplot2::aes(x = .data$institutionCode, fill = .data$dt)) +
        ggplot2::geom_bar(width = 0.66) +
        ggplot2::geom_text(data = tot_i, ggplot2::aes(x = .data$institutionCode, y = .data$n, label = .data$n), vjust = -0.38, size = 3.0, fontface = "bold", color = "#0F172A", inherit.aes = FALSE) +
        ggplot2::scale_fill_manual(values = c("Tier 1 Gold" = "#0072B2", "Tier 2 Silver" = "#D55E00", "Tier 3 Bronze" = "#94A3B8"), name = "Authority Tier") +
        ggplot2::scale_y_continuous(breaks = function(lim) seq(0L, ceiling(max(lim, na.rm = TRUE)), by = max(1L, floor(max(lim, na.rm = TRUE) / 5))), expand = ggplot2::expansion(mult = c(0, 0.16))) +
        ggplot2::labs(title = "D. Herbarium Sampling Coverage", subtitle = sprintf("Total priority DNA candidates: n = %d sheets across %d herbaria", nrow(gr), nrow(tot_i)), x = "Herbarium", y = "Candidate Sheets") +
        .theme_open_06b(base_size = 10.4)
    } else .tier_empty("D. Herbarium Sampling Coverage", "No candidate vouchers")
    .tier_save((p6b_a | p6b_b) / (p6b_c | p6b_d), .tier_plt_ttl("[Tier 4 - Cytology & Gap] ", foc, ": Phenotypic Affinity & DNA-Sampling Map", "[Tier 4 - Cytology & Gap] Phenotypic Affinity & DNA-Sampling Map"), fig_b)
  }
  fn_c <- function() {
    p6c_a <- .tier_cytology_gg(p$cyto_records_df, p$cyto_summary_df, p$active_taxa, "A. Complex Sporophytic 2n Distribution")
    p6c_b <- if (is.data.frame(p$cyto_records_df) && nrow(p$cyto_records_df) > 0L && "cytology_linkage_tier" %in% names(p$cyto_records_df)) {
      cr <- if (length(p$active_taxa) > 0L && any(p$cyto_records_df$species_standardized %in% p$active_taxa)) p$cyto_records_df[p$cyto_records_df$species_standardized %in% p$active_taxa, , drop = FALSE] else p$cyto_records_df
      cr$lt <- gsub("MultiCytotype", "Multi-Cytotype", sub("^([C][0-9])[[:space:]]+", "\\1 ", gsub("_", " ", as.character(cr$cytology_linkage_tier))))
      tx_tab <- sort(table(cr$species_standardized), decreasing = TRUE)
      top_tx <- sort(names(tx_tab)[seq_len(min(8L, length(tx_tab)))])
      cr$tx_disp <- factor(ifelse(cr$species_standardized %in% top_tx, cr$species_standardized, "Other Complex Taxa"), levels = c(top_tx, "Other Complex Taxa"))
      tot_lt <- stats::aggregate(list(n = rep(1L, nrow(cr))), by = list(lt = cr$lt), FUN = sum)
      st_b4 <- .tier_fixed_styles(top_tx); pal_b4 <- c(st_b4$pal, "Other Complex Taxa" = "#94A3B8")
      lab_b4 <- function(x) as.expression(lapply(as.character(x), function(v) if (v == "Other Complex Taxa") "Other Complex Taxa" else lab_icn(v)[[1L]]))
      ggplot2::ggplot(cr, ggplot2::aes(x = .data$lt, fill = .data$tx_disp)) +
        ggplot2::geom_bar(width = 0.62) + ggplot2::geom_text(data = tot_lt, ggplot2::aes(x = .data$lt, y = .data$n, label = .data$n), hjust = -0.22, size = 2.95, fontface = "bold", color = "#0F172A", inherit.aes = FALSE) +
        ggplot2::coord_flip() + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
        ggplot2::scale_fill_manual(values = pal_b4, labels = lab_b4, name = "Complex Taxon") +
        ggplot2::labs(title = "B. C1/C2 Cytovoucher Linkage Summary", subtitle = sprintf("Scoped to complex taxa (n = %d CCDB/ICNA counts)", nrow(cr)), x = NULL, y = "Cytology Records") +
        .theme_open_06b(base_size = 10.4) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.6))
    } else .tier_empty("B. C1/C2 Cytovoucher Linkage Summary", "No cytovoucher linkage records")
    has_direct_geo <- is.data.frame(p$cyto_records_df) && all(c("decimalLatitude", "decimalLongitude") %in% names(p$cyto_records_df)) && any(is.finite(suppressWarnings(as.numeric(p$cyto_records_df$decimalLatitude))))
    geo_cy <- if (has_direct_geo) p$cyto_records_df else p$cyto_geo_df
    p6c_c <- .tier_geo_map_gg(geo_cy, if (has_direct_geo) "C. Georeferenced Cytotype Map (2x to 8x)" else "C. Complex Modal-Cytotype Geography (CCDB/ICNA)", sub_txt = if (has_direct_geo) NULL else "Species modal ploidy projected across complex vouchers", color_col = "ploidy_level")
    p6c_d <- if (is.data.frame(p$cyto_summary_df) && nrow(p$cyto_summary_df) >= 2L) {
      cs <- p$cyto_summary_df[p$cyto_summary_df$species_standardized %in% p$active_taxa, , drop = FALSE]
      if (nrow(cs) < 2L) cs <- utils::head(p$cyto_summary_df, 8L)
      tx_b <- sort(unique(c(cs$species_standardized, if (nzchar(foc)) foc else character(0))))
      pl_m <- stats::setNames(suppressWarnings(as.integer(cs$modal_ploidy_level)), cs$species_standardized)
      mat_df <- expand.grid(tx_a = tx_b, tx_b = tx_b, stringsAsFactors = FALSE)
      pa <- pl_m[mat_df$tx_a]; pb <- pl_m[mat_df$tx_b]
      mat_df$barrier <- ifelse(!is.finite(pa) | !is.finite(pb), "No CCDB Count", ifelse(pa != pb, "Ploidy Barrier", "Compatible"))
      mat_df$cell_s <- ifelse(mat_df$tx_a == mat_df$tx_b, ifelse(is.finite(pa), paste0(pa, "x"), "\u2014"), ifelse(mat_df$barrier == "No CCDB Count", "\u2014", ifelse(mat_df$barrier == "Ploidy Barrier", "\u00d7", "")))
      mat_df$tx_a <- factor(mat_df$tx_a, levels = tx_b); mat_df$tx_b <- factor(mat_df$tx_b, levels = rev(tx_b))
      ggplot2::ggplot(mat_df, ggplot2::aes(x = .data$tx_a, y = .data$tx_b, fill = .data$barrier)) +
        ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.45) +
        ggplot2::geom_text(ggplot2::aes(label = .data$cell_s), size = 2.65, fontface = ifelse(mat_df$tx_a == mat_df$tx_b, "bold", "plain"), color = ifelse(mat_df$barrier == "No CCDB Count", "#94A3B8", "#0F172A")) +
        ggplot2::scale_fill_manual(values = c("Compatible" = "#CCFBF1", "Ploidy Barrier" = "#FFEDD5", "No CCDB Count" = "#F1F5F9"), name = "Cytotype") +
        ggplot2::scale_x_discrete(labels = lab_icn) + ggplot2::scale_y_discrete(labels = lab_icn) +
        ggplot2::labs(title = "D. Cytotype Reproductive Barrier Matrix", subtitle = "Diagonal shows modal ploidy; \u00d7 marks inter-cytotype barrier", x = NULL, y = NULL) +
        theme_plantmatics_pub(base_size = 10.2) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 32, hjust = 1, size = 8.4), axis.text.y = ggplot2::element_text(size = 8.4), plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569"))
    } else .tier_empty("D. Cytotype Reproductive Barrier Matrix", "Fewer than 2 taxa with modal ploidy")
    .tier_save((p6c_a | p6c_b) / (p6c_c | p6c_d), .tier_plt_ttl("[Tier 4 - Cytology & Gap] ", foc, ": Cytotype Barriers & Voucher Audit", "[Tier 4 - Cytology & Gap] Cytotype Barriers & Voucher Audit"), fig_c)
  }
  .run_tier_plate_jobs(list(fn_a, fn_b, fn_c))
}

if (!exists("%||%", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")

render_step06_tier_plates_png <- function(active_tier, fig_a, fig_b, fig_c, tier_payload, db_path = "", run_id = "canonical") {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  for (fp in c(fig_a, fig_b, fig_c)) if (nzchar(fp)) dir.create(dirname(fp), recursive = TRUE, showWarnings = FALSE)
  if (identical(active_tier, "Tier_2_Public_HybSeq")) .render_tier2_plates(fig_a, fig_b, fig_c, tier_payload, db_path, run_id)
  else if (identical(active_tier, "Tier_3_Public_MultiLocus")) .render_tier3_plates(fig_a, fig_b, fig_c, tier_payload, db_path, run_id)
  else .render_tier4_plates(fig_a, fig_b, fig_c, tier_payload, db_path, run_id)
  invisible(list(fig_a = fig_a, fig_b = fig_b, fig_c = fig_c))
}
