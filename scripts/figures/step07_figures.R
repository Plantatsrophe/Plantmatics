# ==============================================================================
# Module: scripts/figures/step07_figures.R
# Step 07 Canonical 300-DPI PNG Figures (5-Stage Integrative Taxonomic Synthesis
# & Unsupervised Leiden / Metric Ward.D2 Taxon-Complex Delimitation):
#   1. fig07a_integrative_taxonomic_synthesis.png
#   2. fig07b_taxon_complex_delimitation_network.png
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists("render_step07b_complex_network_png", mode = "function") || !exists("render_step07c_curation_type_audit_png", mode = "function")) {
  for (.s7f in c("step07a_montage_utils.R", "step07b_network_figures.R", "step07c_curation_figures.R")) {
    for (.p7 in c(file.path("scripts/figures", .s7f), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s7f))) {
      if (!is.na(.p7) && nzchar(.p7) && file.exists(.p7)) { source(.p7); break }
    }
  }
}

PACKERA_TREATMENT_PALETTE <- c(
  "Confirmed_Species" = "#0072B2", "Confirmed_Type_Control" = "#332288", "Subspecies_Ecotype" = "#009E73", "Ecophenotypic_Plasticity" = "#56B4E9", "Hybrid_Introgressant" = "#E69F00", "Putative_Cryptic_Species" = "#CC79A7",
  "Type_Synonymy_Candidate" = "#882255", "Misidentification_Reassign" = "#D55E00", "Candidate_Novel_Species_CCS" = "#7C3AED", "Unconfirmed_Candidate_Species_UCS" = "#D97706", "Recommended_New_Species" = "#6D28D9", "Recommended_Infraspecific_Variety" = "#0D9488", "Conspecific_Morphological_Match" = "#475569"
)
PACKERA_TREATMENT_HOLLOW_SHAPES <- c(
  "Confirmed_Species" = 1L, "Confirmed_Type_Control" = 5L, "Subspecies_Ecotype" = 2L, "Ecophenotypic_Plasticity" = 0L, "Hybrid_Introgressant" = 5L, "Putative_Cryptic_Species" = 6L,
  "Type_Synonymy_Candidate" = 2L, "Misidentification_Reassign" = 6L, "Candidate_Novel_Species_CCS" = 8L, "Unconfirmed_Candidate_Species_UCS" = 0L, "Recommended_New_Species" = 8L, "Recommended_Infraspecific_Variety" = 2L, "Conspecific_Morphological_Match" = 1L
)

.is_placeholder_taxon_07 <- function(x) { xv <- trimws(as.character(x)); is.na(xv) | !nzchar(xv) | grepl("^(Unknown|Packera[[:space:]]+sp\\.?([[:space:]]+nov\\.?)?)$", xv, ignore.case = TRUE) }

.build_cytology_fig_subtitle <- function(df, exclude_placeholders = TRUE) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return("")
  if (isTRUE(exclude_placeholders)) {
    keep_c <- (if ("species_standardized" %in% names(df)) !.is_placeholder_taxon_07(df$species_standardized) else rep(TRUE, nrow(df))) & (if ("concept_synonymy_status" %in% names(df)) (is.na(df$concept_synonymy_status) | trimws(as.character(df$concept_synonymy_status)) != "Putative_Novel_Query") else TRUE)
    if (any(keep_c)) df <- df[keep_c, , drop = FALSE] else return("")
  }
  vp_x <- if ("voucher_ploidy_level" %in% names(df)) suppressWarnings(as.integer(df$voucher_ploidy_level)) else rep(NA_integer_, nrow(df))
  vp_2n <- if ("voucher_sporophytic_2n" %in% names(df)) suppressWarnings(as.integer(df$voucher_sporophytic_2n)) else rep(NA_integer_, nrow(df))
  tx_cy <- if ("taxon_reported_cytotypes" %in% names(df)) trimws(as.character(df$taxon_reported_cytotypes)) else rep("", nrow(df))
  tx_cy[is.na(tx_cy) | tx_cy %in% c("NA", "NULL", "None")] <- ""
  has_x <- is.finite(vp_x) & vp_x > 0L
  has_2n <- is.finite(vp_2n) & vp_2n > 0L
  has_tx <- nzchar(tx_cy)
  if (!any(has_x) && !any(has_tx)) return("")
  n_cyto_v <- sum(has_x | has_2n)
  n_bar <- if ("cytotype_reproductive_barrier_pass" %in% names(df)) {
    sum(!is.na(df$cytotype_reproductive_barrier_pass) & suppressWarnings(as.integer(df$cytotype_reproductive_barrier_pass)) == 1L)
  } else 0L
  u_2n <- sort(unique(vp_2n[has_2n]))
  u_x <- sort(unique(vp_x[has_x]))
  lbl_x <- if (length(u_x) > 0L) paste0(paste(utils::head(u_x, 3L), collapse = "/"), "x") else paste(utils::head(unique(tx_cy[has_tx]), 2L), collapse = "; ")
  lbl_ploidy <- if (length(u_2n) > 0L) sprintf("2n=%s | %s", paste(utils::head(u_2n, 3L), collapse = "/"), lbl_x) else lbl_x
  sprintf("[%s; %d cytovoucher(s), %d barrier(s)]", lbl_ploidy, n_cyto_v, n_bar)
}

render_step07a_integrative_synthesis_png <- function(
  df,
  out_plot_path = "outputs/figures/fig07a_integrative_taxonomic_synthesis.png",
  cda_summary = NULL,
  focal_taxon = "",
  render_fig07c = TRUE
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) {
    return(invisible(""))
  }
  fdir <- if (!is.null(out_plot_path) && nzchar(out_plot_path)) dirname(out_plot_path) else "outputs/figures"
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  tdf <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(tdf) == 0L) return(invisible(""))
  sp_u_06 <- unique(stats::na.omit(as.character(tdf$species_standardized)))
  sp_u_06 <- sp_u_06[!.is_placeholder_taxon_07(sp_u_06)]
  grp_col_06 <- if (length(sp_u_06) < 2L && "ecotype_regime" %in% names(tdf) && length(unique(stats::na.omit(tdf$ecotype_regime[grepl("^Ecotype_", as.character(tdf$ecotype_regime))]))) >= 2L) {
    "ecotype_regime"
  } else if (length(sp_u_06) >= 2L) {
    "species_standardized"
  } else NULL
  tdf$plot_group <- resolve_plot_group_labels(tdf, group_col = grp_col_06)
  active_taxa <- sort(unique(tdf$plot_group[!is.na(tdf$plot_group) & nzchar(tdf$plot_group) & tdf$plot_group != "Unknown"]))
  if (length(active_taxa) == 0L) active_taxa <- unique(tdf$plot_group)

  sub_call <- if ("taxonomic_treatment_subtype" %in% names(tdf)) as.character(tdf$taxonomic_treatment_subtype) else if ("taxonomic_status_call" %in% names(tdf)) as.character(tdf$taxonomic_status_call) else rep("Confirmed_Species", nrow(tdf))
  sub_call[is.na(sub_call) | !nzchar(trimws(sub_call))] <- "Confirmed_Species"
  sub_call[!(sub_call %in% names(PACKERA_TREATMENT_PALETTE))] <- "Confirmed_Species"
  tdf$treatment_call <- factor(sub_call, levels = intersect(names(PACKERA_TREATMENT_PALETTE), unique(sub_call)))

  # Panel A: 2D Integrative Morphospace Stratified by 5-Stage Decision Calls
  .num_m <- function(cn) if (cn %in% names(tdf)) suppressWarnings(as.numeric(tdf[[cn]])) else rep(NA_real_, nrow(tdf))
  can1_v <- .num_m("can1"); pc1_v <- .num_m("PC1"); ect1_v <- .num_m("ECT_PC1")
  can2_v <- .num_m("can2"); pc2_v <- .num_m("PC2"); ect2_v <- .num_m("ECT_PC2")
  has_can1 <- any(is.finite(can1_v)); has_pc1 <- any(is.finite(pc1_v)); has_ect1 <- any(is.finite(ect1_v))
  has_can2 <- any(is.finite(can2_v)) && isTRUE(stats::sd(can2_v, na.rm = TRUE) > 1e-6)
  has_pc2 <- any(is.finite(pc2_v)); has_ect2 <- any(is.finite(ect2_v))
  if (has_can1) {
    x1 <- can1_v; x_lbl <- "Canonical Variate 1 (Can1)"
  } else if (has_pc1) {
    x1 <- pc1_v; x_lbl <- "Morphometric PC1"
  } else if (has_ect1) {
    x1 <- ect1_v; x_lbl <- "ECT PC1 (Topological)"
  } else {
    x1 <- rep(0.0, nrow(tdf)); x_lbl <- "Morphometric PC1"
  }
  fb_x_ect <- !is.finite(x1) & is.finite(ect1_v)
  if (any(fb_x_ect)) {
    x1[fb_x_ect] <- ect1_v[fb_x_ect]
    if (x_lbl != "ECT PC1 (Topological)") x_lbl <- paste0(x_lbl, " / ECT PC1")
  }
  if (has_can2) {
    x2 <- can2_v; y_lbl <- "Canonical Variate 2 (Can2)"
  } else if (has_pc2) {
    x2 <- pc2_v; y_lbl <- "Morphometric PC2"
  } else if (has_ect2) {
    x2 <- ect2_v; y_lbl <- "ECT PC2 (Topological)"
  } else {
    x2 <- rep(0.0, nrow(tdf)); y_lbl <- "Morphometric PC2"
  }
  fb_y_ect <- !is.finite(x2) & is.finite(ect2_v)
  if (any(fb_y_ect)) {
    x2[fb_y_ect] <- ect2_v[fb_y_ect]
    if (y_lbl != "ECT PC2 (Topological)") y_lbl <- paste0(y_lbl, " / ECT PC2")
  }
  tdf$mx <- x1; tdf$my <- x2; tdf$.is_ect_fb <- fb_x_ect | fb_y_ect
  sub_m <- tdf[is.finite(tdf$mx) & is.finite(tdf$my), , drop = FALSE]

  is_high_n_07 <- nrow(sub_m) > PACKERA_HIGH_N_THRESHOLD
  bg_calls_07 <- c("Confirmed_Species")
  fill_shp_07 <- if (exists("PACKERA_TREATMENT_FILLED_SHAPES")) PACKERA_TREATMENT_FILLED_SHAPES else PACKERA_TREATMENT_HOLLOW_SHAPES
  use_montage_07 <- (length(active_taxa) >= 3L) && (nrow(sub_m) > 150L) && exists("build_step07a_morph_montage_gg", mode = "function")
  mont_a <- if (isTRUE(use_montage_07)) build_step07a_morph_montage_gg(sub_m, active_taxa, x_lbl, y_lbl) else NULL
  has_multi_grp_a <- is.null(mont_a) && (length(active_taxa) >= 2L)
  if (!is.null(mont_a)) {
    p_morph <- mont_a$plot
  } else if (is_high_n_07) {
    bg_m <- sub_m[as.character(sub_m$treatment_call) %in% bg_calls_07, , drop = FALSE]
    fg_m <- sub_m[!(as.character(sub_m$treatment_call) %in% bg_calls_07), , drop = FALSE]
    bg_th <- if (nrow(bg_m) > 2200L) bg_m[unique(round(seq(1L, nrow(bg_m), length.out = 2200L))), , drop = FALSE] else bg_m
    p_morph <- ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4)
    if (nrow(bg_m) >= 25L && stats::sd(bg_m$mx) > 1e-8 && stats::sd(bg_m$my) > 1e-8) {
      p_morph <- p_morph + ggplot2::stat_density_2d(data = bg_m, ggplot2::aes(x = .data$mx, y = .data$my), color = "#CBD5E1", linewidth = 0.30, bins = 7L, alpha = 0.72, inherit.aes = FALSE)
    }
    if (nrow(bg_th) > 0L) p_morph <- p_morph + ggplot2::geom_point(data = bg_th, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.25, stroke = 0.25, color = "#1E3A5F", alpha = 0.26, inherit.aes = FALSE, show.legend = FALSE)
    if (nrow(fg_m) > 0L) p_morph <- p_morph + ggplot2::geom_point(data = fg_m, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 2.2, stroke = 0.42, alpha = 0.90, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
    xlims_m <- robust_quantile_limits_r(sub_m$mx, probs = c(0.01, 0.99), pad_frac = 0.08)
    ylims_m <- robust_quantile_limits_r(sub_m$my, probs = c(0.01, 0.99), pad_frac = 0.08)
    if (!is.null(xlims_m) && !is.null(ylims_m)) p_morph <- p_morph + ggplot2::coord_cartesian(xlim = xlims_m, ylim = ylims_m)
    sub_a_txt <- if (has_multi_grp_a) "Soft backdrop = Confirmed Species; 50% contours & badges = groups\nFilled colored symbols = all non-confirmed calls & Types" else "Soft backdrop = Confirmed Species; filled colored symbols = all non-confirmed calls & Types"
    p_morph <- p_morph + ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE, drop = FALSE) + ggplot2::scale_shape_manual(values = fill_shp_07, drop = FALSE) +
      theme_packera_pub(base_size = 9.4) + ggplot2::theme(legend.position = "none") + ggplot2::labs(title = "A. Integrative Morphospace & Non-Confirmed Calls", subtitle = sub_a_txt, x = x_lbl, y = y_lbl)
  } else {
    is_cf_s <- as.character(sub_m$treatment_call) == "Confirmed_Species"
    p_morph <- ggplot2::ggplot() +
      ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#9CA3AF", linewidth = 0.4)
    if (any(is_cf_s)) p_morph <- p_morph + ggplot2::geom_point(data = sub_m[is_cf_s, , drop = FALSE], ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 2.0, stroke = 0.35, color = "#1E3A5F", alpha = 0.42, show.legend = FALSE)
    if (any(!is_cf_s)) p_morph <- p_morph + ggplot2::geom_point(data = sub_m[!is_cf_s, , drop = FALSE], ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 2.6, stroke = 0.48, color = "#111827", alpha = 0.92, show.legend = FALSE)
    sub_a_sm <- if (has_multi_grp_a) "50% contours & badges = groups\nFilled symbols = non-confirmed calls (double-ringed = Types)" else "Filled colored symbols encode non-confirmed 5-stage calls (double-ringed = Types)"
    p_morph <- p_morph + ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE, drop = FALSE) + ggplot2::scale_shape_manual(values = fill_shp_07, drop = FALSE) +
      theme_packera_pub(base_size = 9.6) + ggplot2::theme(legend.position = "none") + ggplot2::labs(title = "A. Integrative Morphospace & Nomenclatural Type Baseline", subtitle = sub_a_sm, x = x_lbl, y = y_lbl)
  }
  if (is.null(mont_a) && nrow(sub_m) > 0L && exists("add_nomenclatural_type_layer_gg", mode = "function")) {
    p_morph <- add_nomenclatural_type_layer_gg(p_morph, sub_m, x_col = "mx", y_col = "my", show_uncertain_coord = FALSE)
  }
  if (has_multi_grp_a && exists("overlay_step07a_group_contours_gg", mode = "function")) {
    p_morph <- overlay_step07a_group_contours_gg(p_morph, sub_m, active_taxa)
  }

  # Panel B: Projected North American Geographic Contact Zones & Triage Map
  lon_col <- if ("decimalLongitude" %in% names(tdf)) "decimalLongitude" else "longitude"
  lat_col <- if ("decimalLatitude" %in% names(tdf)) "decimalLatitude" else "latitude"
  map_filt <- if (exists("filter_map_occurrences_r", mode = "function") && all(c(lon_col, lat_col) %in% names(tdf))) {
    filter_map_occurrences_r(tdf, lon_col = lon_col, lat_col = lat_col)
  } else {
    c_mask <- .is_step07_centroid_coord(tdf)
    list(clean_df = tdf[!c_mask, , drop = FALSE], uncertain_type_df = tdf[0L, , drop = FALSE], n_quarantined_non_type = sum(c_mask))
  }
  tdf_map <- map_filt$clean_df
  unc_type_df <- map_filt$uncertain_type_df
  n_quar_nt <- if (is.null(map_filt$n_quarantined_non_type)) 0L else as.integer(map_filt$n_quarantined_non_type)
  all_map_df <- if (nrow(unc_type_df) > 0L) rbind(tdf_map, unc_type_df) else tdf_map
  mont_b <- NULL
  p_map <- if (nrow(all_map_df) > 0L && all(c(lon_col, lat_col) %in% names(all_map_df))) {
    m_ctx <- build_na_projected_basemap_gg(all_map_df[[lon_col]], all_map_df[[lat_col]])
    pts_g <- if (nrow(tdf_map) > 0L) project_lonlat_points_r(tdf_map, m_ctx, lon_col = lon_col, lat_col = lat_col) else tdf_map[0L, , drop = FALSE]
    pts_unc <- if (nrow(unc_type_df) > 0L) project_lonlat_points_r(unc_type_df, m_ctx, lon_col = lon_col, lat_col = lat_col) else unc_type_df[0L, , drop = FALSE]
    if (isTRUE(use_montage_07) && exists("build_step07a_map_montage_gg", mode = "function")) {
      ms_m <- "EPSG:5070 Albers Equal Area (grey = full range, amber + = DNA, double-ring = Types)"
      if (is.finite(n_quar_nt) && n_quar_nt > 0L) ms_m <- sprintf("%s | %d centroid/inst. excluded", ms_m, n_quar_nt)
      mont_b <- build_step07a_map_montage_gg(pts_g, pts_unc, m_ctx, active_taxa, map_sub = ms_m)
    } else if (is.null(mont_a) && (length(active_taxa) >= 2L) && exists("build_step07a_map_montage_gg", mode = "function")) {
      ms_d <- "EPSG:5070 Albers (grey = full range; amber + = DNA; double-ring = Types)"
      if (is.finite(n_quar_nt) && n_quar_nt > 0L) ms_d <- sprintf("%s\n%d centroid/inst. non-types excluded", ms_d, n_quar_nt)
      mont_b <- build_step07a_map_montage_gg(pts_g, pts_unc, m_ctx, active_taxa, map_sub = ms_d, ncol_max = 2L, min_groups = 2L, inline_duo = TRUE)
    }
    if (!is.null(mont_b)) {
      mont_b$plot
    } else {
    pm <- m_ctx$plot
    has_halo_anchors <- FALSE
    if (nrow(pts_g) > 0L) {
      g_halo_tiers <- c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Conditional_Deme_Hull")
      c_halo_tiers <- c("C1_Direct_Cytovoucher", "C2_Exsiccatae_Cytoduplicate")
      gl_g <- if ("geno_linkage_tier" %in% names(pts_g)) trimws(as.character(pts_g$geno_linkage_tier)) else if ("linkage_tier" %in% names(pts_g)) trimws(as.character(pts_g$linkage_tier)) else rep("", nrow(pts_g))
      gp_g <- if ("genomic_propagation_tier" %in% names(pts_g)) trimws(as.character(pts_g$genomic_propagation_tier)) else rep("", nrow(pts_g))
      cy_g <- if ("cytology_linkage_tier" %in% names(pts_g)) trimws(as.character(pts_g$cytology_linkage_tier)) else rep("", nrow(pts_g))
      geno_halo_pts <- pts_g[(!is.na(gl_g) & gl_g %in% g_halo_tiers) | (!is.na(gp_g) & gp_g %in% g_halo_tiers), , drop = FALSE]
      cyto_halo_pts <- pts_g[!is.na(cy_g) & cy_g %in% c_halo_tiers, , drop = FALSE]
      has_halo_anchors <- (nrow(geno_halo_pts) > 0L) || (nrow(cyto_halo_pts) > 0L)
      if (nrow(geno_halo_pts) > 0L) pm <- pm + ggplot2::geom_point(data = geno_halo_pts, ggplot2::aes(x = .data$map_x, y = .data$map_y), inherit.aes = FALSE, shape = 3L, size = 2.6, stroke = 0.75, color = "#B45309", show.legend = FALSE)
      if (nrow(cyto_halo_pts) > 0L) pm <- pm + ggplot2::geom_point(data = cyto_halo_pts, ggplot2::aes(x = .data$map_x, y = .data$map_y), inherit.aes = FALSE, shape = 5L, fill = NA, size = 4.0, stroke = 0.7, color = "#1E293B", show.legend = FALSE)
      bg_g <- pts_g[as.character(pts_g$treatment_call) %in% bg_calls_07, , drop = FALSE]
      fg_g <- pts_g[!(as.character(pts_g$treatment_call) %in% bg_calls_07), , drop = FALSE]
      if (nrow(bg_g) > 2500L) bg_g <- bg_g[unique(round(seq(1L, nrow(bg_g), length.out = 2500L))), , drop = FALSE]
      if (nrow(bg_g) > 0L) pm <- pm + ggplot2::geom_point(data = bg_g, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = if (nrow(pts_g) > PACKERA_HIGH_N_THRESHOLD) 1.35 else 2.0, stroke = 0.25, color = "#1E3A5F", alpha = if (nrow(pts_g) > PACKERA_HIGH_N_THRESHOLD) 0.28 else 0.45, inherit.aes = FALSE, show.legend = FALSE)
      if (nrow(fg_g) > 0L) {
        rare_m <- c("Hybrid_Introgressant", "Putative_Cryptic_Species", "Type_Synonymy_Candidate", "Misidentification_Reassign", "Confirmed_Type_Control")
        fg_sub <- fg_g[!(as.character(fg_g$treatment_call) %in% rare_m), , drop = FALSE]
        fg_top <- fg_g[as.character(fg_g$treatment_call) %in% rare_m, , drop = FALSE]
        if (nrow(fg_sub) > 0L) pm <- pm + ggplot2::geom_point(data = fg_sub, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = 2.35, stroke = 0.42, alpha = 0.90, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
        if (nrow(fg_top) > 0L) pm <- pm + ggplot2::geom_point(data = fg_top, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = 2.65, stroke = 0.48, alpha = 0.95, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
      }
      pm <- pm + ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE, drop = FALSE) + ggplot2::scale_shape_manual(values = fill_shp_07, drop = FALSE) + ggplot2::theme(legend.position = "none")
    }
    pts_type_all <- if (nrow(pts_g) > 0L && nrow(pts_unc) > 0L) rbind(pts_g, pts_unc) else if (nrow(pts_unc) > 0L) pts_unc else pts_g
    if (nrow(pts_type_all) > 0L && exists("add_nomenclatural_type_layer_gg", mode = "function")) {
      pm <- add_nomenclatural_type_layer_gg(pm, pts_type_all, x_col = "map_x", y_col = "map_y", show_uncertain_coord = TRUE)
    }
    map_sub <- if (has_halo_anchors) "EPSG:5070 Albers (amber + = G1/G2 DNA, <> = C1/C2 2n)" else "NAD83 / Conus Albers Equal Area (EPSG:5070)"
    if (is.finite(n_quar_nt) && n_quar_nt > 0L) map_sub <- sprintf("%s\n%d centroid/inst. non-types excluded", map_sub, n_quar_nt)
    pm + ggplot2::labs(title = "B. Geographic Contact Zones, Anomalies & Type Localities", subtitle = map_sub)
    }
  } else {
    ggplot2::ggplot() + theme_packera_pub() + ggplot2::labs(title = "B. Geographic Contact Zones")
  }

  # Panel C: 5-Stage Taxonomic Treatment Proportions by Taxon
  tdf_c <- tdf[tdf$plot_group %in% active_taxa, , drop = FALSE]
  cnt_tx <- table(tdf_c$plot_group)
  bar_df <- as.data.frame(table(plot_group = tdf_c$plot_group, treatment_call = tdf_c$treatment_call), stringsAsFactors = FALSE)
  bar_df$treatment_call <- factor(bar_df$treatment_call, levels = names(PACKERA_TREATMENT_PALETTE))
  bar_df <- bar_df[is.finite(bar_df$Freq) & bar_df$Freq > 0 & !is.na(bar_df$plot_group) & nzchar(as.character(bar_df$plot_group)) & !is.na(bar_df$treatment_call), , drop = FALSE]

  p_treat <- ggplot2::ggplot(bar_df, ggplot2::aes(x = .data$Freq, y = .data$plot_group, fill = .data$treatment_call)) +
    ggplot2::geom_col(position = ggplot2::position_fill(reverse = TRUE), color = "white", linewidth = 0.25, na.rm = TRUE) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE, counts_map = cnt_tx)) +
    ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE, labels = function(x) gsub("_", " ", x), name = "5-Stage Call", drop = TRUE) +
    theme_packera_pub(base_size = 9.5) + ggplot2::theme(legend.position = "none") +
    ggplot2::labs(title = "C. Hierarchical 5-Stage Treatment Outcomes", subtitle = "Proportion of specimens per taxon across integrative categories", x = "Proportion of Evaluated Specimens (%)", y = NULL)

  # Panel D: Independent Multi-Evidence Wettstein Concordance Matrix
  w_m <- if ("w_morph_kappa" %in% names(tdf) && any(is.finite(suppressWarnings(as.numeric(tdf$w_morph_kappa))))) stats::median(suppressWarnings(as.numeric(tdf$w_morph_kappa)), na.rm = TRUE) else 0.50
  w_e <- if ("w_edaphic_kappa" %in% names(tdf) && any(is.finite(suppressWarnings(as.numeric(tdf$w_edaphic_kappa))))) stats::median(suppressWarnings(as.numeric(tdf$w_edaphic_kappa)), na.rm = TRUE) else 0.30
  w_p <- if ("w_pheno_kappa" %in% names(tdf) && any(is.finite(suppressWarnings(as.numeric(tdf$w_pheno_kappa))))) stats::median(suppressWarnings(as.numeric(tdf$w_pheno_kappa)), na.rm = TRUE) else 0.20
  wg_raw <- if ("w_geno_kappa" %in% names(tdf)) suppressWarnings(as.numeric(tdf$w_geno_kappa)) else numeric(0)
  wg_pos <- wg_raw[is.finite(wg_raw) & wg_raw > 0.0]
  w_g <- if (length(wg_pos) > 0L) mean(wg_pos) else if (any(is.finite(wg_raw))) mean(wg_raw[is.finite(wg_raw)]) else NA_real_

  active_geno_tiers <- c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Population_Voucher_Proxy", "G2_Conditional_Deme_Hull")
  .active_geno_mask_07 <- function(d) {
    if (!("geno_predicted_taxon" %in% names(d))) return(rep(FALSE, nrow(d)))
    gp_v <- trimws(as.character(d$geno_predicted_taxon))
    gl_v <- if ("geno_linkage_tier" %in% names(d)) trimws(as.character(d$geno_linkage_tier)) else if ("linkage_tier" %in% names(d)) trimws(as.character(d$linkage_tier)) else rep("", nrow(d))
    pt_v <- if ("genomic_propagation_tier" %in% names(d)) trimws(as.character(d$genomic_propagation_tier)) else rep("", nrow(d))
    !is.na(gp_v) & nzchar(gp_v) & gp_v != "Unknown" & ((!is.na(gl_v) & gl_v %in% active_geno_tiers) | (!is.na(pt_v) & pt_v %in% active_geno_tiers))
  }
  has_geno_stream <- any(.active_geno_mask_07(tdf))

  wett_rows <- lapply(active_taxa, function(tx) {
    sub_tx <- tdf[tdf$plot_group == tx, , drop = FALSE]
    n_tx <- max(1L, nrow(sub_tx))
    is_single_sp_06 <- length(sp_u_06) < 2L
    # Independent stream 1: Shrinkage CDA (multi-taxon) or Self/Type Morphospace Cohesion (single-taxon)
    c_pred <- if ("cda_predicted_taxon" %in% names(sub_tx)) as.character(sub_tx$cda_predicted_taxon) else rep(NA_character_, n_tx)
    m_ok <- !is.na(c_pred) & nzchar(c_pred)
    if (is_single_sp_06 || (any(m_ok) && all(grepl("^(Morphotype_K|Ecotype_)", c_pred[m_ok])))) {
      mo_raw <- if ("morphometric_outlier_flag" %in% names(sub_tx)) as.logical(sub_tx$morphometric_outlier_flag) else rep(NA, n_tx)
      sd2 <- if ("self_morph_mahal_d2" %in% names(sub_tx)) suppressWarnings(as.numeric(sub_tx$self_morph_mahal_d2)) else rep(NA_real_, n_tx)
      if (!any(is.finite(sd2)) && !any(!is.na(mo_raw))) { pct_morph <- NA_real_ } else {
        mo_f <- ifelse(is.na(mo_raw), FALSE, mo_raw)
        sdf <- if ("self_morph_df" %in% names(sub_tx)) suppressWarnings(as.numeric(sub_tx$self_morph_df)) else rep(6.0, n_tx); sdf[!is.finite(sdf) | sdf < 1.0] <- 6.0
        pct_morph <- 100.0 * mean(!mo_f & ifelse(is.finite(sd2), sd2 <= stats::qchisq(0.95, df = sdf), !mo_f), na.rm = TRUE)
      }
    } else { pct_morph <- if (any(m_ok)) 100.0 * mean(c_pred[m_ok] == sub_tx$species_standardized[m_ok], na.rm = TRUE) else NA_real_ }

    # Independent stream 2: Spatial RF / Edaphic niche concordance (against Ecotype_* in single-species multi-regime mode)
    r_pred <- if ("rf_predicted_taxon" %in% names(sub_tx)) as.character(sub_tx$rf_predicted_taxon) else if ("edaphic_best_fit_taxon" %in% names(sub_tx)) as.character(sub_tx$edaphic_best_fit_taxon) else rep(NA_character_, n_tx)
    ez_v <- if ("edaphic_z_score" %in% names(sub_tx)) suppressWarnings(as.numeric(sub_tx$edaphic_z_score)) else rep(NA_real_, n_tx)
    if (is_single_sp_06) {
      er_ref <- if ("ecotype_regime" %in% names(sub_tx)) as.character(sub_tx$ecotype_regime) else if ("analysis_group" %in% names(sub_tx)) as.character(sub_tx$analysis_group) else as.character(sub_tx$species_standardized)
      has_multi_er <- any(grepl("^Ecotype_", er_ref), na.rm = TRUE)
      if (has_multi_er && any(!is.na(r_pred) & nzchar(r_pred))) {
        e_ok <- !is.na(r_pred) & nzchar(r_pred) & !is.na(er_ref) & nzchar(er_ref)
        pct_eco <- if (any(e_ok)) 100.0 * mean(r_pred[e_ok] == er_ref[e_ok], na.rm = TRUE) else NA_real_
      } else if (any(is.finite(ez_v))) {
        pct_eco <- 100.0 * mean(ez_v[is.finite(ez_v)] <= 2.5, na.rm = TRUE)
      } else {
        pct_eco <- NA_real_
      }
    } else {
      e_ok <- !is.na(r_pred) & nzchar(r_pred)
      pct_eco <- if (any(e_ok)) 100.0 * mean(r_pred[e_ok] == sub_tx$species_standardized[e_ok], na.rm = TRUE) else NA_real_
    }

    # Independent stream 3: Topological ECT & Open-Set Recognition (OSR) in-distribution support
    osr_p <- if ("open_set_novelty_p" %in% names(sub_tx)) suppressWarnings(as.numeric(sub_tx$open_set_novelty_p)) else rep(NA_real_, n_tx)
    out_f <- if ("morphometric_outlier_flag" %in% names(sub_tx)) as.logical(sub_tx$morphometric_outlier_flag) else rep(NA, n_tx)
    pct_ect_osr <- if (any(is.finite(osr_p))) 100.0 * mean(osr_p >= 0.05, na.rm = TRUE) else if (any(!is.na(out_f))) 100.0 * mean(!out_f, na.rm = TRUE) else pct_morph

    # Independent stream 4: Circular Hopkins phenological synchrony (|delta_doy_resid| <= 21 d)
    dd_r <- if ("delta_doy_resid" %in% names(sub_tx)) suppressWarnings(as.numeric(sub_tx$delta_doy_resid)) else if ("delta_doy" %in% names(sub_tx)) suppressWarnings(as.numeric(sub_tx$delta_doy)) else rep(NA_real_, n_tx)
    pct_pheno <- if (any(is.finite(dd_r))) 100.0 * mean(abs(dd_r) <= 21.0, na.rm = TRUE) else NA_real_

    # Independent stream 5/6: Mean probabilistic_consensus_score (scaled 0-100) + optional active Genomic stream
    pcs_v <- if ("probabilistic_consensus_score" %in% names(sub_tx)) suppressWarnings(as.numeric(sub_tx$probabilistic_consensus_score)) else rep(NA_real_, n_tx)
    pct_cons <- if (any(is.finite(pcs_v))) 100.0 * mean(pmin(1.0, pmax(0.0, pcs_v)), na.rm = TRUE) else 100.0 * mean(sub_tx$treatment_call %in% c("Confirmed_Species", "Confirmed_Type_Control"))

    if (has_geno_stream) {
      g_ok <- .active_geno_mask_07(sub_tx)
      pct_geno <- if (any(g_ok)) {
        if (is_single_sp_06) {
          adm_sub <- if ("is_geno_admixed" %in% names(sub_tx)) (!is.na(sub_tx$is_geno_admixed) & toupper(trimws(as.character(sub_tx$is_geno_admixed))) %in% c("TRUE", "1", "T", "YES")) else rep(FALSE, n_tx)
          100.0 * mean(!adm_sub[g_ok], na.rm = TRUE)
        } else {
          100.0 * mean(trimws(as.character(sub_tx$geno_predicted_taxon[g_ok])) == trimws(as.character(sub_tx$species_standardized[g_ok])), na.rm = TRUE)
        }
      } else NA_real_
      stream_lvls <- c("1. Leaf Morphometrics", "2. Ecological & Edaphic", "3. Topological ECT & OSR", "4. Circular Phenology", "5. Genomic & Lineage", "6. Consensus Score")
      score_vec <- c(pct_morph, pct_eco, pct_ect_osr, pct_pheno, pct_geno, pct_cons)
    } else {
      stream_lvls <- c("1. Leaf Morphometrics", "2. Ecological & Edaphic", "3. Topological ECT & OSR", "4. Circular Phenology", "5. Consensus Score")
      score_vec <- c(pct_morph, pct_eco, pct_ect_osr, pct_pheno, pct_cons)
    }

    data.frame(plot_group = tx, stream = factor(stream_lvls, levels = stream_lvls), score = score_vec, stringsAsFactors = FALSE)
  })
  wett_df <- do.call(rbind, wett_rows)
  wett_df$lbl <- ifelse(is.finite(wett_df$score), sprintf("%.0f%%", wett_df$score), "N/A")
  wett_sub <- if (has_geno_stream) sprintf("OOF \u03ba weights: Morph = %.2f | Edaphic = %.2f | Phenology = %.2f | Genomic = %s", w_m, w_e, w_p, ifelse(is.finite(w_g), sprintf("%.2f", w_g), "N/A")) else sprintf("OOF \u03ba weights: Morph = %.2f | Edaphic = %.2f | Phenology = %.2f", w_m, w_e, w_p)

  p_wett <- ggplot2::ggplot(wett_df, ggplot2::aes(x = .data$stream, y = .data$plot_group, fill = .data$score)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = .data$lbl), size = if (length(active_taxa) > 15L) 2.2 else 2.75, color = ifelse(!is.finite(wett_df$score) | wett_df$score > 45, "#111827", "white")) +
    ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0, 100), na.value = "#F3F4F6", name = "Support %") +
    ggplot2::scale_y_discrete(labels = icn_discrete_labeller(abbreviate_genus = TRUE)) +
    theme_packera_pub(base_size = 9.4) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)) +
    ggplot2::labs(title = "D. Multi-Evidence Wettstein Concordance Grid", subtitle = wett_sub, x = NULL, y = NULL)

  dyn_h_06a <- max(10.2, 6.2 + 0.28 * length(active_taxa))
  ft_07 <- trimws(as.character(focal_taxon))
  use_icn_t <- exists("format_icn_title_expr", mode = "function")
  hdr_title <- if (length(active_taxa) >= 2L && nzchar(ft_07)) {
    if (use_icn_t) format_icn_title_expr("Step 07: Integrative Species Delimitation (", ft_07, sprintf(" Focus, N = %d Taxa)", length(active_taxa)), bold_all = TRUE)
    else sprintf("Step 07: Integrative Species Delimitation Across Packera Complexes (%s Focus, N = %d Taxa)", ft_07, length(active_taxa))
  } else if (nzchar(ft_07)) {
    if (use_icn_t) format_icn_title_expr("Step 07: Integrative Species Delimitation & Curatorial Synthesis (", ft_07, ")", bold_all = TRUE)
    else sprintf("Step 07: Integrative Species Delimitation & Curatorial Synthesis (%s)", ft_07)
  } else if (length(active_taxa) == 1L) {
    if (use_icn_t) format_icn_title_expr("Step 07: Integrative Species Delimitation & Curatorial Synthesis (", active_taxa[1L], ")", bold_all = TRUE)
    else sprintf("Step 07: Integrative Species Delimitation & Curatorial Synthesis (%s)", active_taxa[1L])
  } else {
    bquote(bold("Step 07: Integrative Species Delimitation Across " ~ italic("Packera") ~ .(sprintf("Complexes (N = %d Taxa)", length(active_taxa)))))
  }
  prop_tier_v <- if ("genomic_propagation_tier" %in% names(df)) trimws(as.character(df$genomic_propagation_tier)) else rep(NA_character_, nrow(df))
  t0_tx_v <- if ("tier0_calibrated_taxon" %in% names(df)) trimws(as.character(df$tier0_calibrated_taxon)) else rep(NA_character_, nrow(df))
  t0_abs_v <- if ("tier0_abstention_flag" %in% names(df)) suppressWarnings(as.integer(df$tier0_abstention_flag)) else rep(NA_integer_, nrow(df))
  cl_gdi_v <- if ("cluster_propagated_gdi" %in% names(df)) suppressWarnings(as.numeric(df$cluster_propagated_gdi)) else rep(NA_real_, nrow(df))
  n_exs_dup <- sum(!is.na(prop_tier_v) & prop_tier_v == "G1_Exsiccatae_Isoduplicate")
  n_deme_hull <- sum(!is.na(prop_tier_v) & prop_tier_v == "G2_Conditional_Deme_Hull")
  n_t0_cal <- sum(!is.na(t0_tx_v) & nzchar(t0_tx_v) & t0_tx_v != "Sensu_Lato_DNA_Required" & !is.na(t0_abs_v) & t0_abs_v == 0L)
  n_cl_gdi <- sum(is.finite(cl_gdi_v))
  n_dna_abst <- sum(!is.na(t0_abs_v) & t0_abs_v == 1L)
  has_prop_fig <- (n_exs_dup + n_deme_hull + n_t0_cal + n_cl_gdi + n_dna_abst) > 0L
  cyto_sub_07a <- .build_cytology_fig_subtitle(df, exclude_placeholders = TRUE)
  has_sub_07a <- has_prop_fig || nzchar(cyto_sub_07a)

  shared_leg_07 <- if (exists("build_step07a_shared_call_legend_gg", mode = "function")) build_step07a_shared_call_legend_gg(levels(tdf$treatment_call), show_type_note = TRUE) else NULL
  is_montage_lay <- !is.null(mont_a) && !is.null(mont_b)
  is_duo_map <- !is_montage_lay && !is.null(mont_b)
  ra <- if (!is.null(mont_a)) mont_a$n_rows else 2L; rb <- if (!is.null(mont_b)) mont_b$n_rows else 2L
  top_pair <- if (is_duo_map) (p_morph | p_map) + patchwork::plot_layout(widths = c(0.90, 1.16)) else (p_morph | p_map)
  bot_pair <- if (is_duo_map) (p_treat | p_wett) + patchwork::plot_layout(widths = c(0.90, 1.16)) else (p_treat | p_wett)
  body_06a <- if (is_montage_lay && !is.null(shared_leg_07)) {
    (p_morph / shared_leg_07 / p_map / (p_treat | p_wett)) + patchwork::plot_layout(heights = c(0.46 * ra + 0.30, 0.24, 0.52 * rb + 0.35, 1.45))
  } else if (is_montage_lay) {
    (p_morph / p_map / (p_treat | p_wett)) + patchwork::plot_layout(heights = c(0.46 * ra + 0.30, 0.52 * rb + 0.35, 1.45))
  } else if (!is.null(shared_leg_07)) {
    (top_pair / shared_leg_07 / bot_pair) + patchwork::plot_layout(heights = c(1.14, 0.16, 1.04))
  } else (top_pair / bot_pair) + patchwork::plot_layout(heights = c(1.14, 1.04))
  sub_parts <- c(if (has_prop_fig) sprintf("[Exs-Dup: %d | Deme-Hull: %d | Tier0-Cal: %d | Cluster-gdi: %d | DNA-Abstain: %d]", n_exs_dup, n_deme_hull, n_t0_cal, n_cl_gdi, n_dna_abst), if (nzchar(cyto_sub_07a)) cyto_sub_07a)
  plate_06a <- body_06a + patchwork::plot_annotation(title = hdr_title, subtitle = if (length(sub_parts) > 0L) paste(sub_parts, collapse = " ") else NULL, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.5), plot.subtitle = ggplot2::element_text(size = 9.0, color = "#374151")))
  canon_07a <- file.path(fdir, "fig07a_integrative_taxonomic_synthesis.png")
  extra_targets <- if (!is.null(out_plot_path) && nzchar(out_plot_path) && !grepl("Figure_Integrative_", basename(out_plot_path))) c(out_plot_path) else character(0)
  w_07a <- if (is_montage_lay) 15.6 else if (is_duo_map) 15.4 else 14.4
  h_07a <- if (is_montage_lay) max(14.8, 6.4 + 2.05 * ra + 2.15 * rb) else dyn_h_06a + 0.6
  res_07a <- save_packera_png_300(plate_06a, canon_07a, width = w_07a, height = h_07a, also_copy_to = extra_targets)
  if (isTRUE(render_fig07c) && exists("render_step07c_curation_type_audit_png", mode = "function")) tryCatch(render_step07c_curation_type_audit_png(df = df, figures_dir = fdir, focal_taxon = focal_taxon), error = function(e) warning("fig07c render note: ", e$message))
  invisible(res_07a)
}
