if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step05_figures.R
# Step 05 Canonical 300-DPI PNG Figures (Spatial Block-CV RF, PCA-env Niche,
# Circular Hopkins Phenology, Equal-Area SDMs & Geochemistry/Substrate Niche):
#   1. fig05a_ecological_niche_and_rf_importance.png
#   2. fig05b_hopkins_circular_phenology.png
#   3. fig05c_sdm_suitability_and_distribution_map.png (via step05_sdm_figures.R)
#   4. fig05d_geochemistry_lithology_and_substrate_niche.png (via step05d_substrate_figures.R)
# ==============================================================================

for (.s05_hlp in c("step05a_overlap_polar_utils.R", "step05c_boyce_inset_utils.R")) {
  for (.cand_h in c(file.path("scripts/figures", .s05_hlp), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s05_hlp))) {
    if (!is.na(.cand_h) && nzchar(.cand_h) && file.exists(.cand_h)) { source(.cand_h); break }
  }
}

.classify_env_domain <- function(var_names) {
  vapply(as.character(var_names), function(v) {
    vl <- tolower(v)
    if (grepl("^bio[0-9]+|temp|precip|clim|summer_moisture|maritime_continentality", vl)) return("Climatic (CHELSA / WorldClim)")
    if (grepl("wetland_seepage|nwi_wetland|nwpl_|hydric|seepage", vl)) return("Hydro-Edaphic (NWI/TWI)")
    if (grepl("elev|slope|aspect|tpi|tri|hli|twi|topo|dem", vl)) return("Topographic (3DEP)")
    "Fine-Scale Edaphic & Lithic"
  }, character(1), USE.NAMES = FALSE)
}

.step05_fig_bool01 <- function(x, n) {
  if (exists("coerce_bool_vec_r", mode = "function")) return(coerce_bool_vec_r(x, n = n))
  if (is.null(x) || length(x) == 0L) return(rep(FALSE, n))
  if (length(x) != n) x <- rep_len(x, n)
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x) || is.integer(x)) return(!is.na(x) & is.finite(x) & x != 0)
  tolower(trimws(as.character(x))) %in% c("true", "1", "t", "yes")
}

.is_micro_scale_axis <- function(vn) {
  grepl("^(lithic_outcrop_index|wetland_seepage_index|fine_soil_|fine_bedrock_|fine_cfvo|topo_)", as.character(vn)[1L])
}

.is_inbound_reassigned_05 <- function(d) {
  n_d <- if (is.data.frame(d)) nrow(d) else 0L
  if (n_d == 0L) return(logical(0))
  m1 <- if ("is_reassigned_inbound" %in% names(d)) .step05_fig_bool01(d$is_reassigned_inbound, n_d) else rep(FALSE, n_d)
  m2 <- if ("determiner_tier" %in% names(d)) !is.na(d$determiner_tier) & trimws(as.character(d$determiner_tier)) == "Reassigned_Passive" else rep(FALSE, n_d)
  m1 | m2
}

render_step05a_ecological_niche_png <- function(
  df, srf_res = NULL, niche_res = NULL,
  out_plot_path = "outputs/figures/fig05a_ecological_niche_and_rf_importance.png",
  render_fig05d = TRUE
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (!is.null(out_plot_path) && nzchar(out_plot_path)) dirname(out_plot_path) else "outputs/figures"
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  vdf <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(vdf) == 0L) return(invisible(""))
  grp_col <- if ("analysis_group" %in% names(vdf) && any(!is.na(vdf$analysis_group) & nzchar(trimws(as.character(vdf$analysis_group))))) "analysis_group"
    else if ("ecotype_regime" %in% names(vdf) && any(!is.na(vdf$ecotype_regime) & nzchar(trimws(as.character(vdf$ecotype_regime))))) "ecotype_regime" else NULL
  vdf$plot_group <- resolve_plot_group_labels(vdf, group_col = grp_col)
  active_groups <- sort(unique(vdf$plot_group[!is.na(vdf$plot_group) & nzchar(vdf$plot_group) & vdf$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- unique(vdf$plot_group)
  vdf <- vdf[vdf$plot_group %in% active_groups, , drop = FALSE]

  pal_map <- get_combinatorial_palette_r(active_groups); shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  lbl_exprs <- format_icn_label_vec(active_groups, abbreviate_genus = (length(active_groups) > 5L), counts_map = table(vdf$plot_group))
  names(lbl_exprs) <- active_groups

  # Panel A: Spatial Block-CV RF Predictor Importance
  imp_df <- data.frame()
  if (!is.null(srf_res) && !is.null(srf_res$importance)) {
    imp_raw <- srf_res$importance
    if (is.data.frame(imp_raw)) {
      vn_hit <- intersect(c("variable", "Variable", "Predictor", "predictor", "Feature", "feature"), names(imp_raw))
      vn <- if (length(vn_hit) > 0L) imp_raw[[vn_hit[1L]]] else rownames(imp_raw)
      iv_hit <- intersect(c("importance", "Importance", "MeanDecreaseAccuracy", "IncNodePurity", "MeanDecreaseGini"), names(imp_raw))
      iv <- if (length(iv_hit) > 0L) imp_raw[[iv_hit[1L]]] else {
        nc <- which(vapply(imp_raw, is.numeric, logical(1))); if (length(nc) > 0L) imp_raw[[nc[1L]]] else rep(NA_real_, nrow(imp_raw))
      }
      imp_df <- data.frame(var = as.character(vn), imp = suppressWarnings(as.numeric(iv)), stringsAsFactors = FALSE)
    } else if (is.numeric(imp_raw) && !is.null(names(imp_raw))) {
      imp_df <- data.frame(var = names(imp_raw), imp = as.numeric(imp_raw), stringsAsFactors = FALSE)
    }
  }
  prio_env <- c("lithic_outcrop_index", "wetland_seepage_index", "fine_soil_ph", "fine_bedrock_depth_cm", "topo_tpi_30m", "bio1_temp_mean", "bio12_precip_annual")
  imp_df <- imp_df[!grepl("^MEM[0-9]+$", imp_df$var) & is.finite(imp_df$imp), , drop = FALSE]
  if (nrow(imp_df) == 0L) {
    env_cands <- intersect(c(prio_env, "soil_ph", "elevation_m"), names(vdf))
    if (length(env_cands) > 0L) {
      imp_df <- data.frame(var = env_cands, imp = vapply(env_cands, function(cc) stats::sd(suppressWarnings(as.numeric(vdf[[cc]])), na.rm = TRUE), numeric(1)), stringsAsFactors = FALSE)
      imp_df <- imp_df[is.finite(imp_df$imp), , drop = FALSE]
    }
  }
  imp_df <- imp_df[is.finite(imp_df$imp) & !is.na(imp_df$var) & nzchar(as.character(imp_df$var)), , drop = FALSE]
  p_imp <- if (nrow(imp_df) > 0L) {
    imp_df <- imp_df[order(imp_df$imp, decreasing = TRUE), , drop = FALSE]
    imp_top <- utils::head(imp_df, 14L); imp_top$domain <- .classify_env_domain(imp_top$var)
    pretty_lbl <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(imp_top$var) else gsub("_", " ", imp_top$var)
    wrapped_lbl <- wrap_no_orphan_units_r(pretty_lbl, width = 38L)
    imp_top$lbl <- factor(wrapped_lbl, levels = rev(unique(wrapped_lbl)))
    cv_acc <- if ("spatial_block_cv_acc" %in% names(vdf) && any(is.finite(suppressWarnings(as.numeric(vdf$spatial_block_cv_acc))))) stats::median(suppressWarnings(as.numeric(vdf$spatial_block_cv_acc)), na.rm = TRUE) else NA_real_
    end_acc <- if (is.list(srf_res) && !is.null(srf_res$Endemic_WithinRange_CV_Acc) && is.finite(suppressWarnings(as.numeric(srf_res$Endemic_WithinRange_CV_Acc[1L])))) as.numeric(srf_res$Endemic_WithinRange_CV_Acc[1L]) else NA_real_
    sub_imp <- if (is.finite(cv_acc) && is.finite(end_acc)) sprintf("Macro CV = %.1f%% | Narrow-endemic within-range CV = %.1f%%", 100.0 * cv_acc, 100.0 * end_acc) else if (is.finite(cv_acc)) sprintf("Spatial-block CV accuracy = %.1f%% (non-MEM predictors)", 100.0 * cv_acc) else "VIF-pruned climatic, hydro-edaphic, lithic & topographic predictors"
    ggplot2::ggplot(imp_top, ggplot2::aes(x = .data$imp, y = .data$lbl, fill = .data$domain)) +
      ggplot2::geom_col(alpha = 0.88, color = "#374151", linewidth = 0.35, na.rm = TRUE) +
      ggplot2::scale_fill_manual(
        values = c("Climatic (CHELSA / WorldClim)" = "#56B4E9", "Fine-Scale Edaphic & Lithic" = "#D55E00", "Hydro-Edaphic (NWI/TWI)" = "#0072B2", "Topographic (3DEP)" = "#009E73"),
        name = NULL
      ) +
      theme_packera_pub(base_size = 10.8) +
      ggplot2::theme(legend.position = "bottom", axis.text.y = ggplot2::element_text(size = 8.6, lineheight = 0.84), legend.text = ggplot2::element_text(size = 8.8), legend.margin = ggplot2::margin(0, 0, 2, 0)) +
      ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2L)) +
      ggplot2::labs(title = "A. Spatial Block-CV Random Forest Importance", subtitle = sub_imp, x = "Permutation / Impurity Variable Importance", y = NULL)
  } else ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "A. Spatial RF Predictor Importance")

  # Panel B: Adaptive High-N 2D Ecological Niche Space (Top-2 Non-MEM RF Predictors)
  cand_num_env <- if (nrow(imp_df) >= 2L) intersect(imp_df$var, names(vdf)) else character(0)
  if (length(cand_num_env) < 2L) {
    fb_rx <- grep("^(lithic_outcrop|wetland_seepage|fine_|ilr_texture_|soil_|bio[0-9]+|solus_|topo_)", names(vdf), value = TRUE)
    fb_env <- unique(c(intersect(prio_env, names(vdf)), fb_rx))
    fb_env <- fb_env[!grepl("_buffer($|_)", fb_env)]
    fb_env <- fb_env[vapply(fb_env, function(cc) sum(is.finite(suppressWarnings(as.numeric(vdf[[cc]])))) >= 3L, logical(1))]
    cand_num_env <- unique(c(cand_num_env, fb_env))
  }
  used_panel_b <- character(0); ord_key_05a <- NULL
  p_niche <- if (length(cand_num_env) >= 2L) {
    vx_nm <- cand_num_env[1L]; vy_nm <- cand_num_env[2L]; used_panel_b <- c(vx_nm, vy_nm)
    vdf$ex <- suppressWarnings(as.numeric(vdf[[vx_nm]])); vdf$ey <- suppressWarnings(as.numeric(vdf[[vy_nm]]))
    sub_e <- vdf[is.finite(vdf$ex) & is.finite(vdf$ey), , drop = FALSE]
    if ((.is_micro_scale_axis(vx_nm) || .is_micro_scale_axis(vy_nm)) && nrow(sub_e) > 0L) {
      is_cent_b <- if ("is_centroid_or_inst_coord" %in% names(sub_e)) .step05_fig_bool01(sub_e$is_centroid_or_inst_coord, nrow(sub_e)) else rep(FALSE, nrow(sub_e))
      is_tp_b <- if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(sub_e) != "None" else rep(FALSE, nrow(sub_e))
      sub_e <- sub_e[!(is_cent_b & !is_tp_b), , drop = FALSE]
    }
    xl_lbl <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(vx_nm) else vx_nm
    yl_lbl <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(vy_nm) else vy_nm
    ad_n <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), sub_e, "ex", "ey", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50, pad_frac = 0.10, overlay_types = TRUE, show_uncertain_coord = FALSE)
    inb_e <- sub_e[.is_inbound_reassigned_05(sub_e), , drop = FALSE]
    if (nrow(inb_e) > 0L) ad_n$plot <- ad_n$plot + ggplot2::geom_point(data = inb_e, ggplot2::aes(x = .data$ex, y = .data$ey), shape = 5L, fill = NA, size = 3.0, stroke = 0.80, color = "#0E7490", inherit.aes = FALSE, show.legend = FALSE)
    ord_key_05a <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_e, is_high_n = ad_n$is_high_n, show_uncertain_coord = FALSE) else NULL
    sub_b_05a <- if (isTRUE(ad_n$is_high_n)) "Density backdrop + 50% core contours + species centroids + Types" else "Uncertainty-gated occurrences (hollow markers + 85% ellipses)"
    if (nrow(inb_e) > 0L) sub_b_05a <- paste0(sub_b_05a, sprintf(" [+%d inbound reassigned]", nrow(inb_e)))
    ad_n$plot + theme_packera_pub(base_size = 11.2) +
      ggplot2::labs(title = "B. Realized Ecological Niche Space (Top-2 RF Predictors)",
                    subtitle = sub_b_05a,
                    x = xl_lbl, y = yl_lbl) + ggplot2::theme(legend.position = "none")
  } else ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "B. Ecological Niche Space")

  # Panel C: Top-2 Non-Duplicated Fine-Scale Edaphic/Lithic Predictors (+ 200 cm SOLUS100 ceiling indicator)
  edaph_prio <- setdiff(intersect(c("fine_soil_ph", "fine_bedrock_depth_cm", "lithic_outcrop_index", "wetland_seepage_index", "topo_tpi_30m", "fine_soil_cec", "soil_ph", "elevation_m"), names(vdf)), used_panel_b)
  rem_env <- setdiff(cand_num_env, used_panel_b)
  box_pool <- unique(c(edaph_prio, rem_env))
  box_pool <- box_pool[vapply(box_pool, function(cc) sum(is.finite(suppressWarnings(as.numeric(vdf[[cc]])))) >= 3L, logical(1))]
  box_vars <- utils::head(if (length(box_pool) > 0L) box_pool else cand_num_env, 2L)
  is_post_sel_grp <- any(grepl("^(Ecotype|Morphotype)_", active_groups))
  if (is_post_sel_grp) kw_p <- NA_real_
  box_lbls <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(box_vars) else gsub("_", " ", box_vars)
  has_bd_ceil <- "fine_bedrock_depth_cm" %in% box_vars
  sub_05c_txt <- if (has_bd_ceil) "Median, IQR & 10th to 90th interval (200 cm dashed = SOLUS100 depth ceiling)" else "Median, IQR (thick bar) & 10th to 90th interval (geochemistry & lithology on fig05d)"
  p_edaph <- build_clean_multifacet_1d_intervals_gg(
    vdf, var_cols = box_vars, var_labels = box_lbls, group_col = "plot_group", pal_map = pal_map, shp_map = shp_map,
    title = "C. Rhizosphere Edaphic & Lithic Divergence (Distinct from Panel B)",
    subtitle = sub_05c_txt,
    x_lbl = "Extracted Raster Value (0 to 15 cm / 3DEP)", ncol = max(1L, length(box_vars)), show_kw_p = !is_post_sel_grp
  )
  if (has_bd_ceil && !is.null(p_edaph$data) && ("facet_var" %in% names(p_edaph$data))) {
    bd_idx <- which(box_vars == "fine_bedrock_depth_cm")[1L]
    bd_facet <- levels(p_edaph$data$facet_var)[bd_idx]
    if (!is.na(bd_facet)) {
      ceil_df <- data.frame(facet_var = factor(bd_facet, levels = levels(p_edaph$data$facet_var)), xint = 200.0)
      p_edaph <- p_edaph + ggplot2::geom_vline(data = ceil_df, ggplot2::aes(xintercept = .data$xint), linetype = "dashed", color = "#D55E00", linewidth = 0.65, inherit.aes = FALSE)
    }
  }

  # Panel D: Split Upper (2D Schoener's D) / Lower (5D Hypervolume BC) Matrix (or IBE Partial RDA in K=1 mode)
  nsum <- if (!is.null(niche_res) && is.data.frame(niche_res$summary)) niche_res$summary else data.frame()
  ibe_df <- if (!is.null(srf_res) && is.data.frame(srf_res$ibe_summary)) srf_res$ibe_summary else data.frame()
  t1_col <- intersect(c("Taxon1", "Taxon_1"), names(nsum))[1L]; t2_col <- intersect(c("Taxon2", "Taxon_2"), names(nsum))[1L]
  sd_col <- intersect(c("Schoener_D", "Schoeners_D", "Warren_D"), names(nsum))[1L]; pv_col <- intersect(c("p_value_D", "Equivalency_p_value", "p_value"), names(nsum))[1L]
  n_pairs_taxa <- if (nrow(nsum) > 0L && !is.na(t1_col) && !is.na(t2_col)) length(unique(stats::na.omit(c(as.character(nsum[[t1_col]]), as.character(nsum[[t2_col]]))))) else 0L
  is_single_niche <- (length(active_groups) < 2L) || (n_pairs_taxa < 2L)
  p_schoener <- if (!is_single_niche && nrow(nsum) > 0L && !is.na(sd_col)) {
    build_split_niche_overlap_matrix_05a(nsum, active_groups, t1_col, t2_col, sd_col, pv_col)
  } else if (nrow(ibe_df) > 0L && all(c("Modality", "Pure_Edaphic_AdjR2", "Pure_Climate_AdjR2", "Pure_Space_MEM_AdjR2") %in% names(ibe_df))) {
    ibe_long <- rbind(
      data.frame(Modality = as.character(ibe_df$Modality), Partition = "Pure Edaphic [A|B,C]", AdjR2 = pmax(0.0, suppressWarnings(as.numeric(ibe_df$Pure_Edaphic_AdjR2))), stringsAsFactors = FALSE),
      data.frame(Modality = as.character(ibe_df$Modality), Partition = "Pure Climate [B|A,C]", AdjR2 = pmax(0.0, suppressWarnings(as.numeric(ibe_df$Pure_Climate_AdjR2))), stringsAsFactors = FALSE),
      data.frame(Modality = as.character(ibe_df$Modality), Partition = "Pure Space MEM [C|A,B]", AdjR2 = pmax(0.0, suppressWarnings(as.numeric(ibe_df$Pure_Space_MEM_AdjR2))), stringsAsFactors = FALSE)
    )
    ibe_long$Modality_lbl <- gsub("_", " ", ibe_long$Modality)
    ggplot2::ggplot(ibe_long[is.finite(ibe_long$AdjR2), , drop = FALSE], ggplot2::aes(x = .data$AdjR2, y = .data$Partition, fill = .data$Partition)) +
      ggplot2::geom_col(alpha = 0.88, show.legend = FALSE, na.rm = TRUE) + ggplot2::facet_wrap(~ Modality_lbl, ncol = 1L) +
      ggplot2::scale_fill_manual(values = c("Pure Edaphic [A|B,C]" = "#009E73", "Pure Climate [B|A,C]" = "#0072B2", "Pure Space MEM [C|A,B]" = "#D55E00")) +
      theme_packera_pub(base_size = 11.0) +
      ggplot2::labs(title = "D. Isolation-by-Environment (IBE) vs. IBD Partial RDA", subtitle = "Unimodal (K = 1) partial RDA variance partitioning", x = expression("Partial Adjusted " * italic(R)^2), y = NULL)
  } else {
    empty_packera_panel_gg("D. Niche Overlap / IBE Partitioning", "Single-niche unimodal envelope (K = 1)", text_size = 3.6)
  }

  leg_05a <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_groups, pal_map, shp_map = shp_map, counts_map = table(vdf$plot_group), title = "Taxon / Group (Shared: Panels B & C)", direction = "horizontal")
  } else NULL
  mid_05a <- if (!is.null(leg_05a) && !is.null(ord_key_05a)) (leg_05a / ord_key_05a) + patchwork::plot_layout(heights = c(1.0, 0.30)) else leg_05a
  leg_h_05a <- 0.26 + 0.055 * ceiling(length(active_groups) / 4.0)
  dyn_h_05a <- max(13.0, 8.2 + 0.32 * length(active_groups))
  n_inb_05a <- sum(.is_inbound_reassigned_05(vdf))
  sub_05a_top <- if (n_inb_05a > 0L) sprintf("[+%d inbound reassigned; hollow teal \u25c7]", n_inb_05a) else NULL
  plate_05a <- if (!is.null(mid_05a)) {
    ((p_imp | p_niche) / mid_05a / (p_edaph | p_schoener)) + patchwork::plot_layout(heights = c(1.04, leg_h_05a, 1.02)) +
      patchwork::plot_annotation(title = "Step 05: Spatial Block-CV Niche Modeling, Rhizosphere Pedology & Niche Overlap", subtitle = sub_05a_top, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.0, color = "#0E7490")))
  } else {
    ((p_imp | p_niche) / (p_edaph | p_schoener)) +
      patchwork::plot_annotation(title = "Step 05: Spatial Block-CV Niche Modeling, Rhizosphere Pedology & Niche Overlap", subtitle = sub_05a_top, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.0, color = "#0E7490")))
  }
  res_05a <- save_packera_png_300(plate_05a, file.path(fdir, "fig05a_ecological_niche_and_rf_importance.png"), width = 14.6, height = dyn_h_05a, also_copy_to = out_plot_path)
  if (isTRUE(render_fig05d) && exists("render_step05d_substrate_niche_png", mode = "function")) {
    tryCatch(render_step05d_substrate_niche_png(df = df, figures_dir = fdir), error = function(e) warning("fig05d render note: ", e$message))
  }
  invisible(res_05a)
}

render_step05b_hopkins_phenology_png <- function(
  df, baseline_info = NULL, out_pheno_path = "outputs/figures/fig05b_hopkins_circular_phenology.png",
  pheno_summary = NULL, bimod_info = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (!is.null(out_pheno_path) && nzchar(out_pheno_path)) dirname(out_pheno_path) else "outputs/figures"
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  vdf <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(vdf) == 0L) return(invisible(""))
  grp_col_ph <- if ("analysis_group" %in% names(vdf) && any(!is.na(vdf$analysis_group) & nzchar(trimws(as.character(vdf$analysis_group))))) "analysis_group" else NULL
  vdf$plot_group <- resolve_plot_group_labels(vdf, group_col = grp_col_ph)
  vdf$doy_num <- suppressWarnings(as.numeric(vdf$doy))
  vdf$lat_num <- if ("decimalLatitude" %in% names(vdf)) suppressWarnings(as.numeric(vdf$decimalLatitude)) else suppressWarnings(as.numeric(vdf$latitude))
  vdf$hop_doy <- if ("hopkins_adjusted_doy" %in% names(vdf)) suppressWarnings(as.numeric(vdf$hopkins_adjusted_doy)) else vdf$doy_num
  vdf$ddoy <- rep(NA_real_, nrow(vdf))
  for (.dc in c("hopkins_adjusted_doy_resid", "delta_doy_resid", "delta_doy")) {
    if (.dc %in% names(vdf)) { dv <- suppressWarnings(as.numeric(vdf[[.dc]])); md <- !is.finite(vdf$ddoy) & is.finite(dv); if (any(md)) vdf$ddoy[md] <- dv[md] }
  }

  is_anth <- if ("anthesis_filter_status" %in% names(vdf)) {
    afs_l <- tolower(trimws(as.character(vdf$anthesis_filter_status)))
    grepl("anthesis|verified|retained|pass", afs_l) & !grepl("late_fruiting_senescent_excluded|excluded", afs_l)
  } else if ("is_verified_anthesis" %in% names(vdf)) .step05_fig_bool01(vdf$is_verified_anthesis, nrow(vdf)) else rep(TRUE, nrow(vdf))
  is_late_ex <- rep(FALSE, nrow(vdf))
  for (.sc in intersect(c("anthesis_filter_status", "phenophase_status"), names(vdf))) {
    is_late_ex <- is_late_ex | (!is.na(vdf[[.sc]]) & trimws(as.character(vdf[[.sc]])) == "Late_Fruiting_Senescent_Excluded")
  }
  ok_adw <- if ("anthesis_dominance_weight" %in% names(vdf)) { adw_v <- suppressWarnings(as.numeric(vdf$anthesis_dominance_weight)); is.na(adw_v) | (adw_v >= 0.20) } else rep(TRUE, nrow(vdf))
  ok_doy <- is.finite(vdf$doy_num) & vdf$doy_num >= 1 & vdf$doy_num <= 366
  sub_p <- vdf[is_anth & !is_late_ex & ok_adw & ok_doy, , drop = FALSE]
  if (nrow(sub_p) == 0L) sub_p <- vdf[!is_late_ex & ok_adw & ok_doy, , drop = FALSE]
  if (nrow(sub_p) == 0L) return(invisible(""))

  active_groups <- sort(unique(sub_p$plot_group[!is.na(sub_p$plot_group) & nzchar(sub_p$plot_group) & sub_p$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- sort(unique(sub_p$plot_group[!is.na(sub_p$plot_group) & nzchar(sub_p$plot_group)]))
  sub_p <- sub_p[sub_p$plot_group %in% active_groups, , drop = FALSE]
  pal_map <- get_combinatorial_palette_r(active_groups); shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  lbl_exprs <- format_icn_label_vec(active_groups, abbreviate_genus = (length(active_groups) > 5L), counts_map = table(sub_p$plot_group))
  names(lbl_exprs) <- active_groups

  sub_lat <- sub_p[is.finite(sub_p$lat_num) & sub_p$lat_num >= 15.0 & sub_p$lat_num <= 72.0, , drop = FALSE]
  .pick_scalar <- function(obj, keys) {
    if (!is.list(obj)) return(NA_real_)
    hit <- names(obj)[tolower(names(obj)) %in% tolower(keys)]
    if (length(hit) > 0L) { vv <- suppressWarnings(as.numeric(obj[[hit[1L]]])); vv <- vv[is.finite(vv)]; if (length(vv) > 0L) return(vv[1L]) }
    NA_real_
  }
  b_lat <- .pick_scalar(baseline_info, c("slope", "slope_lat"))
  b_yr <- .pick_scalar(baseline_info, c("slope_year", "b_year"))
  sel_mod <- if (is.list(baseline_info) && !is.null(baseline_info$selected_model) && nzchar(trimws(as.character(baseline_info$selected_model)[1L]))) trimws(as.character(baseline_info$selected_model)[1L]) else ""
  n_inb_05b <- sum(.is_inbound_reassigned_05(sub_p))
  hop_sub <- paste(c(sprintf("Verified anthesis N = %d", nrow(sub_p)), if (n_inb_05b > 0L) sprintf("[+%d inbound reassigned]", n_inb_05b) else NULL, if (nzchar(sel_mod)) gsub("_", " ", sel_mod) else NULL,
                     if (is.finite(b_lat)) sprintf("Slope = %+.2f d/\u00b0N", b_lat) else NULL, if (is.finite(b_yr)) sprintf("Secular = %+.3f d/yr", b_yr) else NULL), collapse = " | ")

  p_lat <- if (nrow(sub_lat) >= 2L) {
    ad_l <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), sub_lat, "lat_num", "doy_num", "plot_group", pal_map, shp_map, lbl_exprs, contour_level = 0.50, show_small_ellipses = FALSE, pad_frac = 0.10, overlay_types = TRUE, show_uncertain_coord = FALSE)
    ad_l$plot +
      ggplot2::geom_smooth(data = sub_lat, mapping = ggplot2::aes(x = .data$lat_num, y = .data$doy_num), method = "lm", formula = y ~ x,
                           color = "#111827", fill = "#94A3B8", linetype = "dashed", linewidth = 0.95, alpha = 0.18, inherit.aes = FALSE) +
      theme_packera_pub(base_size = 11.2) +
      ggplot2::labs(title = "A. Anthesis Day-of-Year vs. Latitude (Hopkins Baseline)", subtitle = hop_sub, x = "Latitude (\u00b0N, North American Range)", y = "Observed Anthesis DOY") +
      ggplot2::theme(legend.position = "none")
  } else ggplot2::ggplot() + theme_packera_pub(base_size = 11.0) + ggplot2::labs(title = "A. Anthesis DOY vs. Latitude", subtitle = "Insufficient georeferenced latitudes")

  # Panel B: True Radial Polar Anthesis Clock (without Cartesian vertical y-axis)
  sub_p$hop_clean <- ifelse(is.finite(sub_p$hop_doy), ((sub_p$hop_doy - 1.0) %% 365.25) + 1.0, sub_p$doy_num)
  sub_polar <- sub_p[is.finite(sub_p$hop_clean) & sub_p$hop_clean >= 1.0 & sub_p$hop_clean <= 366.25, , drop = FALSE]
  w_circ_mean_doy <- .pick_scalar(baseline_info, c("anthesis_weighted_circ_mean_doy", "weighted_circ_mean_doy"))
  delta_bic <- NA_real_; ashman_d <- NA_real_
  for (.src in list(bimod_info, pheno_summary, baseline_info, vdf)) {
    if (!is.finite(delta_bic)) delta_bic <- .pick_scalar(.src, c("allochronic_bimodality_delta_bic", "Allochronic_Bimodality_Delta_BIC"))
    if (!is.finite(ashman_d)) ashman_d <- .pick_scalar(.src, c("ashman_d", "Ashman_D", "Allochronic_Ashman_D"))
  }
  p_polar <- build_true_polar_anthesis_clock_05b(
    sub_polar, active_groups, pal_map, shp_map,
    w_circ_mean_doy = w_circ_mean_doy, delta_bic = delta_bic, ashman_d = ashman_d
  )

  # Panel C: Clean 1D Interval Residuals (Delta DOY) with +/-21-day Isolation Window
  if (!any(is.finite(sub_p$ddoy))) sub_p$ddoy <- sub_p$hop_clean - stats::median(sub_p$hop_clean, na.rm = TRUE)
  p_resid <- build_clean_1d_interval_gg(
    sub_p, val_col = "ddoy", group_col = "plot_group", pal_map = pal_map, shp_map = shp_map,
    title = expression(bold("C. Circular Phenological Residuals (" * Delta * "DOY)")),
    subtitle = "Median, IQR & 10th to 90th percentile interval relative to Hopkins latitude expectation",
    x_lbl = expression("Hopkins-Adjusted Anthesis Residual " * Delta * "DOY (days)"), sort_by_median = TRUE
  ) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = 0, linetype = "Hopkins Baseline (0 d)"), color = "#9CA3AF", linewidth = 0.6) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = -21, linetype = "\u00b121-Day Allochronic Window"), color = "#D55E00", linewidth = 0.6) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = 21, linetype = "\u00b121-Day Allochronic Window"), color = "#D55E00", linewidth = 0.6) +
    ggplot2::scale_linetype_manual(values = c("\u00b121-Day Allochronic Window" = "dashed", "Hopkins Baseline (0 d)" = "dotted"), name = NULL) +
    ggplot2::guides(linetype = ggplot2::guide_legend(override.aes = list(color = c("#D55E00", "#9CA3AF")))) +
    ggplot2::theme(legend.position = "bottom")

  leg_05b <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_groups, pal_map, shp_map = shp_map, counts_map = table(sub_p$plot_group), title = "Taxon / Group (Shared: Panels A, B & C)", direction = "horizontal")
  } else NULL
  dyn_h_05b <- max(10.8, 7.0 + 0.25 * length(active_groups))
  plate_05b <- if (!is.null(leg_05b)) {
    ((p_lat | p_polar) / leg_05b / p_resid) + patchwork::plot_layout(heights = c(1.12, 0.32, 0.98)) +
      patchwork::plot_annotation(title = "Step 05: Circular Anthesis Phenology & Hopkins Bioclimatic Isolation", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
  } else {
    ((p_lat | p_polar) / p_resid) + patchwork::plot_layout(heights = c(1.15, 0.95)) +
      patchwork::plot_annotation(title = "Step 05: Circular Anthesis Phenology & Hopkins Bioclimatic Isolation", theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4)))
  }
  save_packera_png_300(plate_05b, file.path(fdir, "fig05b_hopkins_circular_phenology.png"), width = 14.4, height = dyn_h_05b, also_copy_to = out_pheno_path)
}

if (!exists("render_step05c_sdm_suitability_png", mode = "function") || !exists("render_step05d_substrate_niche_png", mode = "function")) {
  for (.s05_sub in c("step05_ecotype_sdm_fig_utils.R", "step05_sdm_figures.R", "step05d_substrate_figures.R")) {
    for (.cand_p in c(file.path("scripts/figures", .s05_sub), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s05_sub))) {
      if (!is.na(.cand_p) && nzchar(.cand_p) && file.exists(.cand_p)) { source(.cand_p); break }
    }
  }
}
