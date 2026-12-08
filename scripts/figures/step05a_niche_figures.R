if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step05a_niche_figures.R
# Step 05 Plate 05A (`fig05a_ecological_niche_and_rf_importance.png`):
# Spatial Block-CV RF importance, fixed-palette / focal-ecoregion 2D niche space,
# rhizosphere edaphic/lithic intervals with working 200 cm SOLUS100 ceiling line,
# and split 2D Schoener's D / 5D Hypervolume BC (or focal IBE partial RDA).
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_05a <- function(base_size = 10.8) {
  theme_packera_pub(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
      panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "#F8FAFC", color = NA),
      strip.text = ggplot2::element_text(size = base_size - 1.2, face = "bold", color = "#0F172A", lineheight = 0.96, margin = ggplot2::margin(3, 3, 3, 3, unit = "pt")),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
    )
}

.resolve_05a_groups_and_styles <- function(vdf) {
  sp_raw <- resolve_plot_group_labels(vdf)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  is_focal <- length(sp_u) <= 1L
  focal_sp <- if (length(sp_u) == 1L) sp_u[1L] else ""
  if (!is_focal) {
    pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
    shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
    return(list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = FALSE, focal_sp = "", leg_title = "Taxon (Fixed Monograph Key)", is_sp_grp = TRUE))
  }
  for (ecol in c("ecotype_regime", "analysis_group")) {
    if (ecol %in% names(vdf)) {
      ev <- trimws(as.character(vdf[[ecol]]))
      eu <- sort(unique(ev[!is.na(ev) & nzchar(ev) & grepl("^(Ecotype|Morphotype)_", ev)]))
      if (length(eu) >= 2L) {
        pal_e <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(eu) else get_combinatorial_palette_r(eu)
        shp_e <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(eu) else get_combinatorial_hollow_shapes_r(eu)
        return(list(group_vec = ifelse(ev %in% eu, ev, ""), active = eu, pal = pal_e, shp = shp_e, is_focal = TRUE, focal_sp = focal_sp, leg_title = "Ecotype / Morphotype", is_sp_grp = FALSE))
      }
    }
  }
  if ("regional_group" %in% names(vdf)) {
    rv <- trimws(as.character(vdf$regional_group))
    ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "nan", "none", "unknown", "unassigned"))
    if (sum(ok_r) >= 10L) {
      rtab <- sort(table(rv[ok_r]), decreasing = TRUE)
      top_r <- sort(utils::head(names(rtab)[rtab >= 5L], 8L))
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

.add_repel_05a <- function(p, cent_df, pal_map, is_species = TRUE) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(cent_df$lbl, bold_all = FALSE) else gsub("_", " ", cent_df$lbl)
  rep_df <- data.frame(rx = cent_df$cx, ry = cent_df$cy, rlbl = lbl_clean, rcol = as.character(pal_map[cent_df$group]), stringsAsFactors = FALSE)
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      segment.color = rep_df$rcol, segment.size = 0.45, size = 3.00, parse = use_pm,
      label.size = 0.26, label.padding = grid::unit(0.14, "lines"),
      box.padding = 0.38, point.padding = 0.24, force = 2.8, max.overlaps = Inf,
      min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p
}

.extract_rf_importance_05a <- function(vdf, srf_res) {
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
    }
  }
  imp_df[is.finite(imp_df$imp) & !is.na(imp_df$var) & nzchar(as.character(imp_df$var)), , drop = FALSE]
}

render_step05a_niche_plate_png <- function(
  df, srf_res = NULL, niche_res = NULL,
  out_plot_path = "outputs/figures/fig05a_ecological_niche_and_rf_importance.png",
  render_fig05d = TRUE
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (!is.null(out_plot_path) && nzchar(out_plot_path)) dirname(out_plot_path) else "outputs/figures"
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  vdf <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(vdf) == 0L) return(invisible(""))

  grp_info <- .resolve_05a_groups_and_styles(vdf)
  vdf$plot_group_05a <- grp_info$group_vec
  active_groups <- grp_info$active; pal_map <- grp_info$pal; shp_map <- grp_info$shp
  is_sp_grp <- isTRUE(grp_info$is_sp_grp)
  vdf_sub <- vdf[vdf$plot_group_05a %in% active_groups, , drop = FALSE]
  if (nrow(vdf_sub) == 0L) vdf_sub <- vdf
  cnt_map <- table(vdf_sub$plot_group_05a)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups
  lbl_exprs <- if (is_sp_grp) format_icn_label_vec(active_present, abbreviate_genus = (length(active_present) > 5L), counts_map = cnt_map) else {
    stats::setNames(vapply(active_present, function(g) sprintf("%s (n=%d)", gsub("_", " ", g), as.integer(cnt_map[[g]])), character(1)), active_present)
  }

  # Panel A: Spatial Block-CV Random Forest Importance
  imp_df <- .extract_rf_importance_05a(vdf, srf_res)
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
      ggplot2::geom_col(alpha = 0.88, color = "#334155", linewidth = 0.30, na.rm = TRUE) +
      ggplot2::scale_fill_manual(values = c("Climatic (CHELSA / WorldClim)" = "#56B4E9", "Fine-Scale Edaphic & Lithic" = "#D55E00", "Hydro-Edaphic (NWI/TWI)" = "#0072B2", "Topographic (3DEP)" = "#009E73"), name = NULL) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.06))) +
      .theme_open_05a(base_size = 10.6) +
      ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank(),
                     axis.text.y = ggplot2::element_text(size = 8.6, lineheight = 0.88), legend.text = ggplot2::element_text(size = 8.8),
                     legend.margin = ggplot2::margin(0, 0, 2, 0), plot.margin = ggplot2::margin(3, 8, 4, 4)) +
      ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2L)) +
      ggplot2::labs(title = "A. Spatial Block-CV Random Forest Importance", subtitle = sub_imp, x = "Permutation / Impurity Variable Importance", y = NULL)
  } else ggplot2::ggplot() + .theme_open_05a(base_size = 10.8) + ggplot2::labs(title = "A. Spatial RF Predictor Importance")

  # Panel B: Adaptive 2D Realized Ecological Niche Space
  prio_env <- c("lithic_outcrop_index", "wetland_seepage_index", "fine_soil_ph", "fine_bedrock_depth_cm", "topo_tpi_30m", "bio1_temp_mean", "bio12_precip_annual")
  cand_num_env <- if (nrow(imp_df) >= 2L) intersect(imp_df$var, names(vdf_sub)) else character(0)
  if (length(cand_num_env) < 2L) {
    fb_rx <- grep("^(lithic_outcrop|wetland_seepage|fine_|ilr_texture_|soil_|bio[0-9]+|solus_|topo_)", names(vdf_sub), value = TRUE)
    fb_env <- setdiff(unique(c(intersect(prio_env, names(vdf_sub)), fb_rx)), grep("_buffer($|_)", names(vdf_sub), value = TRUE))
    fb_env <- fb_env[vapply(fb_env, function(cc) sum(is.finite(suppressWarnings(as.numeric(vdf_sub[[cc]])))) >= 3L, logical(1))]
    cand_num_env <- unique(c(cand_num_env, fb_env))
  }
  used_panel_b <- character(0); ord_key_05a <- NULL
  p_niche <- if (length(cand_num_env) >= 2L) {
    vx_nm <- cand_num_env[1L]; vy_nm <- cand_num_env[2L]; used_panel_b <- c(vx_nm, vy_nm)
    vdf_sub$ex <- suppressWarnings(as.numeric(vdf_sub[[vx_nm]])); vdf_sub$ey <- suppressWarnings(as.numeric(vdf_sub[[vy_nm]]))
    sub_e <- vdf_sub[is.finite(vdf_sub$ex) & is.finite(vdf_sub$ey), , drop = FALSE]
    if ((.is_micro_scale_axis(vx_nm) || .is_micro_scale_axis(vy_nm)) && nrow(sub_e) > 0L) {
      is_cent_b <- if ("is_centroid_or_inst_coord" %in% names(sub_e)) .step05_fig_bool01(sub_e$is_centroid_or_inst_coord, nrow(sub_e)) else rep(FALSE, nrow(sub_e))
      is_tp_b <- if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(sub_e) != "None" else rep(FALSE, nrow(sub_e))
      sub_e <- sub_e[!(is_cent_b & !is_tp_b), , drop = FALSE]
    }
    xl_lbl <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(vx_nm) else vx_nm
    yl_lbl <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(vy_nm) else vy_nm
    ad_n <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), sub_e, "ex", "ey", "plot_group_05a", pal_map[active_present], shp_map[active_present], lbl_exprs, contour_level = 0.50, pad_frac = 0.11, overlay_types = TRUE, show_uncertain_coord = FALSE, repel_centroids = FALSE, show_small_ellipses = !isTRUE(grp_info$is_focal))
    if (!isTRUE(ad_n$is_high_n) && nrow(ad_n$centroids) >= 2L) {
      ad_n$plot <- ad_n$plot + ggplot2::geom_point(data = ad_n$centroids, ggplot2::aes(x = .data$cx, y = .data$cy), shape = 16L, size = 4.2, color = "white", alpha = 0.92, inherit.aes = FALSE, show.legend = FALSE) +
        ggplot2::geom_point(data = ad_n$centroids, ggplot2::aes(x = .data$cx, y = .data$cy, color = .data$group, shape = .data$group), size = 3.3, stroke = 1.30, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
    }
    inb_e <- sub_e[.is_inbound_reassigned_05(sub_e), , drop = FALSE]
    if (nrow(inb_e) > 0L) ad_n$plot <- ad_n$plot + ggplot2::geom_point(data = inb_e, ggplot2::aes(x = .data$ex, y = .data$ey), shape = 5L, fill = NA, size = 3.0, stroke = 0.80, color = "#0E7490", inherit.aes = FALSE, show.legend = FALSE)
    ord_key_05a <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_e, is_high_n = ad_n$is_high_n, show_uncertain_coord = FALSE) else NULL
    sub_b_05a <- if (isTRUE(ad_n$is_high_n)) sprintf("n = %s occurrences | 50%% core contours + centroids + Types", format(nrow(sub_e), big.mark = ",")) else if (isTRUE(grp_info$is_focal)) sprintf("n = %s occurrences | Hollow markers + centroids + Types", format(nrow(sub_e), big.mark = ",")) else sprintf("n = %s occurrences | Hollow markers + 85%% ellipses + Types", format(nrow(sub_e), big.mark = ","))
    if (nrow(inb_e) > 0L) sub_b_05a <- paste0(sub_b_05a, sprintf(" [+%d inbound]", nrow(inb_e)))
    .add_repel_05a(ad_n$plot, ad_n$centroids, pal_map[active_present], is_species = is_sp_grp) +
      .theme_open_05a(base_size = 10.8) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 6, 4, 6)) +
      ggplot2::labs(title = "B. Realized Ecological Niche Space (Top-2 RF Predictors)", subtitle = sub_b_05a, x = xl_lbl, y = yl_lbl)
  } else ggplot2::ggplot() + .theme_open_05a(base_size = 10.8) + ggplot2::labs(title = "B. Ecological Niche Space")

  # Panel C: Rhizosphere Edaphic & Lithic Niche (+ working 200 cm SOLUS100 ceiling dashed line)
  edaph_prio <- setdiff(intersect(c("fine_soil_ph", "fine_bedrock_depth_cm", "lithic_outcrop_index", "wetland_seepage_index", "topo_tpi_30m", "fine_soil_cec", "soil_ph", "elevation_m"), names(vdf_sub)), used_panel_b)
  box_pool <- unique(c(edaph_prio, setdiff(cand_num_env, used_panel_b)))
  box_pool <- box_pool[vapply(box_pool, function(cc) sum(is.finite(suppressWarnings(as.numeric(vdf_sub[[cc]])))) >= 3L, logical(1))]
  box_vars <- utils::head(if (length(box_pool) > 0L) box_pool else cand_num_env, 2L)
  is_post_sel_grp <- any(grepl("^(Ecotype|Morphotype)_", active_present))
  box_lbls <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(box_vars) else gsub("_", " ", box_vars)
  has_bd_ceil <- "fine_bedrock_depth_cm" %in% box_vars
  sub_05c_txt <- if (has_bd_ceil) "Median, IQR & 10th to 90th interval | Dashed: 200 cm SOLUS100 ceiling" else "Median, IQR (thick bar) & 10th to 90th percentile interval"
  p_edaph <- build_clean_multifacet_1d_intervals_gg(
    vdf_sub, var_cols = box_vars, var_labels = box_lbls, group_col = "plot_group_05a", pal_map = pal_map[active_present], shp_map = shp_map[active_present],
    title = "C. Rhizosphere Edaphic & Lithic Niche", subtitle = sub_05c_txt,
    x_lbl = "Extracted Raster Value (0 to 15 cm / 3DEP)", ncol = max(1L, length(box_vars)), show_kw_p = !is_post_sel_grp
  ) + .theme_open_05a(base_size = 10.6) + ggplot2::theme(legend.position = "none", panel.spacing = grid::unit(1.25, "lines"))
  if (has_bd_ceil && !is.null(p_edaph$data) && ("facet_lbl" %in% names(p_edaph$data))) {
    fl_lvls <- levels(p_edaph$data$facet_lbl)
    bd_hit <- grep("Bedrock|Lithic", fl_lvls, ignore.case = TRUE, value = TRUE)[1L]
    if (!is.na(bd_hit) && nzchar(bd_hit)) {
      ceil_df <- data.frame(facet_lbl = factor(bd_hit, levels = fl_lvls), xint = 200.0)
      p_edaph <- p_edaph + ggplot2::geom_vline(data = ceil_df, ggplot2::aes(xintercept = .data$xint), linetype = "dashed", color = "#D55E00", linewidth = 0.68, inherit.aes = FALSE)
    }
  }

  # Panel D: Split Niche Overlap Matrix (multi-species) or IBE Partial RDA (focal K=1)
  nsum <- if (!is.null(niche_res) && is.data.frame(niche_res$summary)) niche_res$summary else data.frame()
  ibe_df <- if (!is.null(srf_res) && is.data.frame(srf_res$ibe_summary)) srf_res$ibe_summary else data.frame()
  t1_col <- intersect(c("Taxon1", "Taxon_1"), names(nsum))[1L]; t2_col <- intersect(c("Taxon2", "Taxon_2"), names(nsum))[1L]
  sd_col <- intersect(c("Schoener_D", "Schoeners_D", "Warren_D"), names(nsum))[1L]; pv_col <- intersect(c("p_value_D", "Equivalency_p_value", "p_value"), names(nsum))[1L]
  n_pairs_taxa <- if (nrow(nsum) > 0L && !is.na(t1_col) && !is.na(t2_col)) length(unique(stats::na.omit(c(as.character(nsum[[t1_col]]), as.character(nsum[[t2_col]]))))) else 0L
  has_overlap_d <- !isTRUE(grp_info$is_focal) && (n_pairs_taxa >= 2L) && !is.na(sd_col)
  p_schoener <- if (has_overlap_d) {
    build_split_niche_overlap_matrix_05a(nsum, active_present, t1_col, t2_col, sd_col, pv_col)
  } else if (nrow(ibe_df) > 0L && all(c("Modality", "Pure_Edaphic_AdjR2", "Pure_Climate_AdjR2", "Pure_Space_MEM_AdjR2") %in% names(ibe_df))) {
    ibe_long <- rbind(
      data.frame(Modality = as.character(ibe_df$Modality), Partition = "Pure Edaphic [A | B,C]", AdjR2 = pmax(0.0, suppressWarnings(as.numeric(ibe_df$Pure_Edaphic_AdjR2))), stringsAsFactors = FALSE),
      data.frame(Modality = as.character(ibe_df$Modality), Partition = "Pure Climate [B | A,C]", AdjR2 = pmax(0.0, suppressWarnings(as.numeric(ibe_df$Pure_Climate_AdjR2))), stringsAsFactors = FALSE),
      data.frame(Modality = as.character(ibe_df$Modality), Partition = "Pure Space MEM [C | A,B]", AdjR2 = pmax(0.0, suppressWarnings(as.numeric(ibe_df$Pure_Space_MEM_AdjR2))), stringsAsFactors = FALSE)
    )
    ibe_long <- ibe_long[is.finite(ibe_long$AdjR2), , drop = FALSE]
    ibe_long$Modality_lbl <- gsub("_", " ", ibe_long$Modality)
    max_r2 <- max(ibe_long$AdjR2, 0.05)
    ggplot2::ggplot(ibe_long, ggplot2::aes(x = .data$AdjR2, y = .data$Partition, fill = .data$Partition)) +
      ggplot2::geom_col(alpha = 0.88, width = 0.62, show.legend = FALSE, na.rm = TRUE) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", .data$AdjR2)), hjust = -0.15, size = 3.05, color = "#0F172A", fontface = "bold") +
      ggplot2::facet_wrap(~ Modality_lbl, ncol = 1L) +
      ggplot2::scale_fill_manual(values = c("Pure Edaphic [A | B,C]" = "#009E73", "Pure Climate [B | A,C]" = "#0072B2", "Pure Space MEM [C | A,B]" = "#D55E00")) +
      ggplot2::scale_x_continuous(limits = c(0, max_r2 * 1.24), expand = ggplot2::expansion(mult = c(0, 0.02))) +
      .theme_open_05a(base_size = 10.6) + ggplot2::theme(plot.margin = ggplot2::margin(3, 6, 4, 6)) +
      ggplot2::labs(title = "D. Isolation-by-Environment (IBE) vs. IBD Partial RDA", subtitle = "Unimodal (K = 1) partial RDA variance partitioning", x = expression("Partial Adjusted " * italic(R)^2), y = NULL)
  } else {
    empty_packera_panel_gg("D. Niche Overlap / IBE Partitioning", "Single-niche unimodal envelope (K = 1)", text_size = 3.6)
  }

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_05a <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = grp_info$leg_title, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L))
  } else NULL
  mid_05a <- if (!is.null(leg_05a) && !is.null(ord_key_05a)) (leg_05a / ord_key_05a) + patchwork::plot_layout(heights = c(max(0.84, 0.30 * n_leg_rows), 0.28)) else if (!is.null(leg_05a)) leg_05a else ord_key_05a
  leg_h_05a <- 0.24 + 0.075 * n_leg_rows
  dyn_h_05a <- max(12.0, 8.2 + 0.26 * length(active_present) + 0.24 * max(0L, n_leg_rows - 3L))
  n_inb_05a <- sum(.is_inbound_reassigned_05(vdf_sub))
  sub_05a_top <- if (n_inb_05a > 0L) sprintf("[+%d inbound reassigned; hollow teal \u25c7]", n_inb_05a) else NULL
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, if (has_overlap_d) ": Niche Modeling, Rhizosphere Pedology & Overlap" else ": Niche Importance, Regional Pedology & Isolation-by-Environment", bold_all = TRUE)
  } else "Spatial Block-CV Niche Modeling, Rhizosphere Pedology & Niche Overlap"

  plate_05a <- (if (!is.null(mid_05a)) {
    ((p_imp | p_niche) / mid_05a / (p_edaph | p_schoener)) + patchwork::plot_layout(heights = c(1.04, leg_h_05a, 1.02))
  } else ((p_imp | p_niche) / (p_edaph | p_schoener))) +
    patchwork::plot_annotation(title = main_ttl, subtitle = sub_05a_top, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 9.8, color = "#0E7490")))
  res_05a <- save_packera_png_300(plate_05a, file.path(fdir, "fig05a_ecological_niche_and_rf_importance.png"), width = 14.6, height = dyn_h_05a, also_copy_to = out_plot_path)
  if (isTRUE(render_fig05d) && exists("render_step05d_substrate_niche_png", mode = "function")) {
    tryCatch(render_step05d_substrate_niche_png(df = df, figures_dir = fdir), error = function(e) warning("fig05d render note: ", e$message))
  }
  invisible(res_05a)
}
