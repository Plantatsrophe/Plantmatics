if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step04c_batch_ecoregion_figures.R
# Step 04 Plate 04C (`fig04c_ecoregion_and_batch_audit.png`):
# 3-tier institutional batch quarantine audit with humanized trait labels,
# paired with fixed-palette calibrated multi-organ intervals (multi-species)
# or CVD-safe EPA Level III Ecoregion CDA ordination (focal single-species).
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_04c <- function(base_size = 10.8) {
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

.BATCH_LABEL_MAP_04C <- c(
  phyllary_tip_melanism_a = "Phyllary Tip Melanism (CIE a*)",
  phyllary_tip_melanism_l = "Phyllary Tip Melanism (CIE L*)",
  phyllary_tip_melanism_b = "Phyllary Tip Melanism (CIE b*)",
  ontogeny_ect_slope_pc1 = "Ontogeny ECT Slope (PC1)",
  ontogeny_efa_slope_pc1 = "Ontogeny EFA Slope (PC1)",
  ontogeny_solidity_slope = "Ontogeny Solidity Slope",
  bas_blade_wid_iqr = "Basal Blade Width IQR (mm)",
  bas_blade_wid_q75 = "Basal Blade Width Q75 (mm)",
  bas_bci_max = "Basal Cordate Sinus Max",
  root_spread_ar = "Underground Clonality Index",
  rosette_ECT1_iqr = "Rosette ECT PC1 IQR",
  tooth_freq_per_cm = "Margin Tooth Density (teeth/cm)",
  involucre_height_mm = "Involucre Height (mm)",
  involucre_width_mm = "Involucre Width (mm)",
  corymb_peduncle_spacing_mm = "Corymb Peduncle Spacing (mm)",
  corymb_span_mm = "Corymb Span (mm)",
  corymb_flatness_ratio = "Corymb Flatness Ratio",
  root_branching_density = "Root Branching Density",
  root_crown_width_mm = "Root Crown Width (mm)",
  stolon_bridge_score = "Stolon Bridge Score",
  sinus_indentation_ratio = "Sinus Indentation Ratio",
  lateral_lobe_count = "Lateral Lobe Count",
  log_blade_length_mm = "Log Blade Length (mm)",
  log_blade_width_mm = "Log Blade Width (mm)",
  log_petiole_length_mm = "Log Petiole Length (mm)",
  log_petiole_width_mm = "Log Petiole Width (mm)",
  log_plant_height_cm = "Log Plant Height (cm)",
  log_total_basal_leaf_length_mm = "Log Total Basal Leaf Length (mm)",
  log_rosette_span_mm = "Log Rosette Span (mm)",
  log_area_mm2 = "Log Lamina Area (mm\u00b2)",
  log_centsize_mm = "Log Centroid Size (mm)",
  Cauline_ECT_PC1 = "Cauline ECT PC1",
  Cauline_ECT_PC2 = "Cauline ECT PC2",
  cauline_ect_lobe_complexity = "Cauline ECT Lobe Complexity",
  blade_width_mm = "Lamina Width (mm)",
  blade_length_mm = "Lamina Length (mm)",
  plant_height_cm = "Plant Height (cm)"
)

.humanize_batch_feat_04c <- function(feats) {
  vapply(as.character(feats), function(f) {
    base_f <- sub("_(std|scaled)$", "", trimws(f))
    if (base_f %in% names(.BATCH_LABEL_MAP_04C)) return(.BATCH_LABEL_MAP_04C[[base_f]])
    if (grepl("^abs_[a-d][0-9]+_med$", base_f, ignore.case = TRUE)) {
      return(sprintf("EFA Harmonic |%s| Median", sub("^abs_([a-d][0-9]+)_med$", "\\1", tolower(base_f))))
    }
    lbl <- if (exists("format_morph_trait_labels", mode = "function")) format_morph_trait_labels(base_f)[1L] else tools::toTitleCase(gsub("_", " ", base_f))
    lbl <- sub("^log[[:space:]]+", "Log ", lbl)
    lbl <- gsub("[[:space:]]+Pc([0-9]+)$", " (PC\\1)", lbl)
    lbl
  }, character(1), USE.NAMES = FALSE)
}

.build_batch_panel_04c <- function(batch_csv, fdir) {
  cand_b <- unique(c(batch_csv, file.path(dirname(fdir), "reports", "institutional_batch_effect_audit.csv"),
                     file.path(dirname(fdir), "reports", "batch_variance_audit.csv"),
                     "outputs/reports/institutional_batch_effect_audit.csv", "data/tables/batch_variance_audit.csv"))
  cand_b <- cand_b[!is.na(cand_b) & nzchar(cand_b) & file.exists(cand_b)]
  batch_df <- if (length(cand_b) > 0L) tryCatch(utils::read.csv(cand_b[1L], stringsAsFactors = FALSE), error = function(e) NULL) else NULL
  if (is.null(batch_df) || nrow(batch_df) == 0L) {
    return(list(plot = empty_packera_panel_gg("A. Institutional Batch-Effect Audit", "Single-institution cohort\n(institutional batch variance N/A)"), n_rows = 0L))
  }
  if ("Term" %in% names(batch_df) && any(batch_df$Term == "institutionCode", na.rm = TRUE)) {
    batch_df <- batch_df[!is.na(batch_df$Term) & batch_df$Term == "institutionCode", , drop = FALSE]
  }
  f_col <- intersect(c("Response", "Feature", "Variable", "trait", "Term"), names(batch_df))[1L]
  r2_col <- intersect(c("Partial_R2_Institution", "partial_eta_sq", "R_squared", "R2_Institution", "R2", "eta_sq"), names(batch_df))[1L]
  q_col <- intersect(c("p_value_bh", "p_adj_bh", "q_value_BH", "p_adj", "q_value", "p_value", "P_value"), names(batch_df))[1L]
  st_col <- intersect(c("Batch_Effect_Status", "status"), names(batch_df))[1L]
  if (is.na(f_col) || is.na(r2_col)) {
    return(list(plot = ggplot2::ggplot() + .theme_open_04c() + ggplot2::labs(title = "A. Herbarium Batch Quarantine Audit"), n_rows = 0L))
  }
  b <- data.frame(
    feat = as.character(batch_df[[f_col]]),
    r2 = suppressWarnings(as.numeric(batch_df[[r2_col]])),
    qval = if (!is.na(q_col)) suppressWarnings(as.numeric(batch_df[[q_col]])) else rep(1.0, nrow(batch_df)),
    st_raw = if (!is.na(st_col)) as.character(batch_df[[st_col]]) else rep("", nrow(batch_df)),
    stringsAsFactors = FALSE
  )
  b <- b[is.finite(b$r2) & !is.na(b$feat) & nzchar(b$feat), , drop = FALSE]
  b <- b[!duplicated(b$feat), , drop = FALSE]
  if (nrow(b) == 0L) {
    return(list(plot = ggplot2::ggplot() + .theme_open_04c() + ggplot2::labs(title = "A. Herbarium Batch Quarantine Audit"), n_rows = 0L))
  }
  is_q_all <- grepl("Quarantined", b$st_raw, ignore.case = TRUE) | (!nzchar(trimws(b$st_raw)) & !is.na(b$qval) & b$qval < 0.05 & b$r2 >= 0.05)
  n_tot_b <- nrow(b); n_q_b <- sum(is_q_all)
  b$sig <- ifelse(is_q_all, "Quarantined (q_BH < 0.05)",
                  ifelse(grepl("q_BH", b$st_raw, ignore.case = TRUE) | b$r2 >= 0.05, "Pass (q_BH \u2265 0.05)", "Pass (< Gate)"))
  bdf <- utils::head(b[order(b$r2, decreasing = TRUE), , drop = FALSE], 20L)
  raw_fl <- .humanize_batch_feat_04c(bdf$feat)
  bdf$feat_lbl <- if (exists("wrap_no_orphan_units_r", mode = "function")) wrap_no_orphan_units_r(raw_fl, width = 30L) else raw_fl
  bdf$feat_lbl <- factor(bdf$feat_lbl, levels = unique(bdf$feat_lbl[order(bdf$r2)]))

  st_cols <- c("Pass (< Gate)" = "#0072B2", "Pass (q_BH \u2265 0.05)" = "#56B4E9", "Quarantined (q_BH < 0.05)" = "#D55E00")
  st_pres <- intersect(names(st_cols), unique(bdf$sig))
  p <- ggplot2::ggplot(bdf, ggplot2::aes(x = .data$r2, y = .data$feat_lbl, color = .data$sig)) +
    ggplot2::geom_vline(xintercept = 0.03, linetype = "dotted", color = "#64748B", linewidth = 0.60) +
    ggplot2::geom_vline(xintercept = 0.05, linetype = "dashed", color = "#D55E00", linewidth = 0.65) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$r2, y = .data$feat_lbl, yend = .data$feat_lbl), linewidth = 0.92) +
    ggplot2::geom_point(shape = 21L, fill = "white", size = 2.7, stroke = 1.15) +
    ggplot2::scale_color_manual(values = st_cols[st_pres], breaks = st_pres, name = NULL) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = if (length(st_pres) >= 3L) 2L else 1L, byrow = TRUE)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.06))) +
    .theme_open_04c(base_size = 10.6) +
    ggplot2::theme(legend.position = "bottom", legend.box.background = ggplot2::element_blank(),
                   legend.text = ggplot2::element_text(size = 9.0), plot.margin = ggplot2::margin(3, 8, 4, 4)) +
    ggplot2::labs(
      title = "A. Herbarium Batch Quarantine Audit",
      subtitle = sprintf("Top %d of %d traits (%d quarantined, %d retained)\nGates: 3%% visual (dotted), 5%% physical (dashed)", nrow(bdf), n_tot_b, n_q_b, n_tot_b - n_q_b),
      x = "Institutional Partial R\u00b2", y = NULL
    )
  list(plot = p, n_rows = nrow(bdf))
}

.build_focal_ecoregion_panel_04c <- function(df, eco_cda_res, manova_res, fdir) {
  rv <- if ("regional_group" %in% names(df)) trimws(as.character(df$regional_group)) else rep("", nrow(df))
  ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "nan", "none", "unknown", "unassigned"))
  if (sum(ok_r) < 10L) return(empty_packera_panel_gg("B. EPA Level III Ecoregion Structuring", "Insufficient multi-ecoregion samples", text_size = 3.6))
  rtab <- sort(table(rv[ok_r]), decreasing = TRUE)
  top_r <- sort(utils::head(names(rtab)[rtab >= 5L], 8L))
  if (length(top_r) < 2L) return(empty_packera_panel_gg("B. EPA Level III Ecoregion Structuring", "Insufficient multi-ecoregion samples", text_size = 3.6))

  eco_sub <- df[rv %in% top_r, , drop = FALSE]
  eco_sub$eco_group <- trimws(as.character(eco_sub$regional_group))
  has_ec1 <- "ecoregion_can1" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ecoregion_can1))))
  has_ec2 <- "ecoregion_can2" %in% names(eco_sub) && any(is.finite(suppressWarnings(as.numeric(eco_sub$ecoregion_can2))))
  eco_sub$ec1 <- if (has_ec1) suppressWarnings(as.numeric(eco_sub$ecoregion_can1)) else suppressWarnings(as.numeric(eco_sub$PC1))
  eco_sub$ec2 <- if (has_ec2) suppressWarnings(as.numeric(eco_sub$ecoregion_can2)) else suppressWarnings(as.numeric(eco_sub$PC2))
  eco_sub <- eco_sub[is.finite(eco_sub$ec1) & is.finite(eco_sub$ec2), , drop = FALSE]
  if (nrow(eco_sub) < 4L) return(empty_packera_panel_gg("B. EPA Level III Ecoregion Structuring", "Insufficient finite ecoregion coordinates", text_size = 3.6))

  cnt_e <- table(eco_sub$eco_group)
  act_e <- top_r[top_r %in% names(cnt_e)]
  pal_e <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(act_e) else get_combinatorial_palette_r(act_e)
  shp_e <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(act_e) else get_combinatorial_hollow_shapes_r(act_e)
  lbl_e <- stats::setNames(vapply(act_e, function(g) sprintf("%s (n=%d)", gsub("_", " ", g), as.integer(cnt_e[[g]])), character(1)), act_e)

  loocv_e <- if (is.list(eco_cda_res) && !is.null(eco_cda_res$loocv_accuracy) && is.finite(eco_cda_res$loocv_accuracy)) as.numeric(eco_cda_res$loocv_accuracy) else if ("ecoregion_loocv_accuracy" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$ecoregion_loocv_accuracy))))) stats::median(suppressWarnings(as.numeric(df$ecoregion_loocv_accuracy)), na.rm = TRUE) else NA_real_
  sum_e <- if (is.list(eco_cda_res) && is.data.frame(eco_cda_res$summary_df) && nrow(eco_cda_res$summary_df) > 0L) eco_cda_res$summary_df else {
    sp_e <- file.path(dirname(fdir), "reports", "ecoregion_supervised_cda_summary.csv")
    if (file.exists(sp_e)) tryCatch(utils::read.csv(sp_e, stringsAsFactors = FALSE), error = function(e) NULL) else NULL
  }
  perm_r2 <- if (!is.null(sum_e) && "permanova_r2" %in% names(sum_e)) suppressWarnings(as.numeric(sum_e$permanova_r2[1L])) else NA_real_
  perm_p <- if (!is.null(sum_e) && "permanova_p_value" %in% names(sum_e)) suppressWarnings(as.numeric(sum_e$permanova_p_value[1L])) else NA_real_
  mv_sub <- if (!is.null(manova_res) && exists("format_manova_pillai_subtitle", mode = "function")) format_manova_pillai_subtitle(manova_res, group_pattern = "Ecoregion|regional_group") else ""
  if (length(mv_sub) != 1L || is.na(mv_sub)) mv_sub <- ""
  mv_sub <- gsub("p = 0\\.00e\\+00", "P < 0.0001", sub("^Omnibus MANOVA:[[:space:]]*", "", mv_sub))

  sub_bits <- c(if (is.finite(loocv_e)) sprintf("Ecoregion CDA LOOCV = %.1f%%", 100.0 * loocv_e) else NULL,
                if (is.finite(perm_r2) && is.finite(perm_p)) sprintf("PERMANOVA R\u00b2 = %.3f (%s)", perm_r2, format_pub_pvalue_r(perm_p)) else NULL,
                if (nzchar(mv_sub)) mv_sub else NULL)
  eco_sub_txt <- if (length(sub_bits) > 0L) paste(strwrap(paste(sub_bits, collapse = " | "), width = 76L), collapse = "\n") else "Density + 50% core contours + regional centroids + Types"

  p_base <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.48) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.48)
  ad_e <- add_adaptive_2d_layer_gg(p_base, eco_sub, "ec1", "ec2", "eco_group", pal_e[act_e], shp_e[act_e], lbl_e, contour_level = 0.50, pad_frac = 0.14, overlay_types = TRUE, repel_centroids = FALSE)
  p_ord <- if (exists(".add_repel_04b", mode = "function")) .add_repel_04b(ad_e$plot, ad_e$centroids, pal_e[act_e], is_species = FALSE) else ad_e$plot
  p_ord <- p_ord + .theme_open_04c(base_size = 10.8) +
    ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(3, 6, 6, 8)) +
    ggplot2::labs(title = sprintf("B. EPA Level III Ecoregion Structuring (Top %d)", length(act_e)), subtitle = eco_sub_txt,
                  x = if (has_ec1) "EPA Ecoregion Canonical Variate 1 (Can1)" else "Morphometric PC1",
                  y = if (has_ec2) "EPA Ecoregion Canonical Variate 2 (Can2)" else "Morphometric PC2")

  n_lr <- max(1L, as.integer(ceiling(length(act_e) / 2L)))
  leg_e <- if (exists("build_shared_taxon_legend_gg", mode = "function")) build_shared_taxon_legend_gg(act_e, pal_e[act_e], shp_map = shp_e[act_e], counts_map = cnt_e, title = "EPA Level III Ecoregion", direction = "horizontal", nrow = n_lr, abbreviate_genus = FALSE) else NULL
  okey_e <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(eco_sub, is_high_n = ad_e$is_high_n) else NULL
  bot_e <- if (!is.null(leg_e) && !is.null(okey_e)) (leg_e / okey_e) + patchwork::plot_layout(heights = c(max(0.86, 0.34 * n_lr), 0.28)) else if (!is.null(leg_e)) leg_e else okey_e
  if (!is.null(bot_e)) (p_ord / bot_e) + patchwork::plot_layout(heights = c(1.0, 0.22 + 0.095 * n_lr)) else p_ord
}

render_step04c_batch_ecoregion_png <- function(
  audit_df, eco_cda_res = NULL, gmm_res = NULL, figures_dir = "outputs/figures",
  manova_res = NULL, batch_csv = NULL, output_path = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- as.character(figures_dir); dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  df <- as.data.frame(audit_df, stringsAsFactors = FALSE)
  if ("morph_tier_source" %in% names(df)) {
    bm04c <- is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive"))
    if (any(bm04c)) df <- df[bm04c, , drop = FALSE]
  }
  if (nrow(df) == 0L) return(invisible(""))

  sp_u <- sort(unique(df$species_standardized[!is.na(df$species_standardized) & nzchar(trimws(as.character(df$species_standardized))) & df$species_standardized != "Unknown"]))
  is_focal <- length(sp_u) <= 1L
  focal_sp <- if (length(sp_u) == 1L) sp_u[1L] else ""

  b_res <- .build_batch_panel_04c(batch_csv, fdir)
  p_batch <- b_res$plot
  p_rhs <- if (is_focal) {
    .build_focal_ecoregion_panel_04c(df, eco_cda_res, manova_res, fdir)
  } else {
    df$plot_group <- resolve_plot_group_labels(df)
    df <- df[!is.na(df$plot_group) & nzchar(df$plot_group) & df$plot_group != "Unknown", , drop = FALSE]
    act_sp <- sort(unique(df$plot_group))
    pal_sp <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(act_sp) else get_combinatorial_palette_r(act_sp)
    shp_sp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(act_sp) else get_combinatorial_hollow_shapes_r(act_sp)
    nondup_cands <- c("blade_width_mm", "basal_cordate_index", "petiole_to_blade_ratio", "plant_height_cm", "blade_length_mm", "terminal_lobe_area_frac", "margin_serration_index", "log1p_capitulum_count")
    avail_nd <- nondup_cands[vapply(nondup_cands, function(cc) cc %in% names(df) && sum(is.finite(suppressWarnings(as.numeric(df[[cc]])))) >= 5L, logical(1))]
    show_nd <- utils::head(avail_nd, 4L)
    lbl_nd <- .humanize_batch_feat_04c(show_nd)
    p_nd_core <- build_clean_multifacet_1d_intervals_gg(
      df, var_cols = show_nd, var_labels = lbl_nd, group_col = "plot_group", pal_map = pal_sp[act_sp], shp_map = shp_sp[act_sp],
      title = "B. Calibrated Physical Size, Base & Petiole Architecture",
      subtitle = "Median, IQR (thick bar) & 10th to 90th percentile interval across taxa",
      x_lbl = "Calibrated Trait Value", ncol = 2L, show_kw_p = TRUE
    ) + .theme_open_04c(base_size = 10.6) + ggplot2::theme(legend.position = "none")
    ik_leg <- if (exists("build_interval_key_legend_gg", mode = "function")) build_interval_key_legend_gg("Interval Key") else NULL
    if (!is.null(ik_leg)) (p_nd_core / ik_leg) + patchwork::plot_layout(heights = c(1.0, 0.08)) else p_nd_core
  }

  main_ttl <- if (is_focal && nzchar(focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", focal_sp, ": Institutional Batch Quarantine & EPA Ecoregion Structuring", bold_all = TRUE)
  } else "Institutional Batch Quarantine & Physical Trait Architecture"

  p_b_u <- if (exists("free", envir = asNamespace("patchwork"), mode = "function")) patchwork::free(p_batch, type = "label", side = "l") else p_batch
  plate_04c <- (p_b_u | p_rhs) + patchwork::plot_layout(widths = if (is_focal) c(0.92, 1.32) else c(0.92, 1.28)) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  dyn_h <- max(8.2, 5.2 + 0.22 * max(length(sp_u), b_res$n_rows))
  save_packera_png_300(plate_04c, file.path(fdir, "fig04c_ecoregion_and_batch_audit.png"), width = 14.8, height = dyn_h, also_copy_to = output_path)
}
